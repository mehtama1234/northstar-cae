#pragma once

#include "../oracle/cae_v11_oracle.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct J2Plasticity2DStats {
    int ndof = 0;
    int n_free_dofs = 0;
    int half_bandwidth = 0;
    int load_steps = 0;
    int total_newton_iters = 0;
    int max_step_newton_iters = 0;
    double final_residual_inf = 0.0;
    double max_von_mises_MPa = 0.0;
    double max_eq_plastic_strain = 0.0;
    double max_disp_mm = 0.0;
    double elapsed_ms = 0.0;
    bool converged = false;
};

struct J2SweepCaseResult {
    double pressure_MPa = 0.0;
    double sigma_y0_MPa = 0.0;
    double H_MPa = 0.0;
    double max_von_mises_MPa = 0.0;
    double max_eq_plastic_strain = 0.0;
    double plastic_radius_fem_mm = 0.0;
    double plastic_radius_exact_mm = 0.0;
    double plastic_radius_rel_err = 0.0;
    double equilibrium_res_inf = 0.0;
    double max_yield_violation = 0.0;
    int total_newton_iters = 0;
    bool oracle_pass = false;
};

struct J2SweepStats {
    int n_cases = 0;
    int passed_cases = 0;
    double max_eq_res = 0.0;
    double max_yield_violation = 0.0;
    double max_plastic_radius_rel_err = 0.0;
    double elapsed_ms = 0.0;
    std::vector<J2SweepCaseResult> cases;
};

namespace detail_j2 {

// Banded symmetric positive-definite Cholesky (upper band row-major, stride = bw + 1)
inline bool banded_cholesky_solve(
    int n,
    int bw,
    std::vector<double>& U,
    const std::vector<double>& rhs,
    std::vector<double>& x) {
    const std::size_t stride = static_cast<std::size_t>(bw + 1);
    double* __restrict Up = U.data();

    for (int r = 0; r < n; ++r) {
        double* __restrict row_r = Up + static_cast<std::size_t>(r) * stride;
        const double diag = row_r[0];
        if (!(diag > 0.0) || !std::isfinite(diag)) {
            return false;
        }
        const double root = std::sqrt(diag);
        row_r[0] = root;
        const double inv_root = 1.0 / root;
        const int c_max = std::min(n - 1, r + bw);
        const int len_r = c_max - r;
        for (int off = 1; off <= len_r; ++off) {
            row_r[off] *= inv_root;
        }
        for (int i = r + 1; i <= c_max; ++i) {
            const double mult = row_r[i - r];
            if (mult == 0.0) continue;
            double* __restrict row_i = Up + static_cast<std::size_t>(i) * stride;
            const double* __restrict src = row_r + (i - r);
            const int len_i = c_max - i + 1;
            for (int k = 0; k < len_i; ++k) {
                row_i[k] -= mult * src[k];
            }
        }
    }

    // Forward solve U^T y = rhs
    x.assign(static_cast<std::size_t>(n), 0.0);
    std::vector<double> y(rhs.begin(), rhs.end());
    for (int r = 0; r < n; ++r) {
        const double* __restrict row_r = Up + static_cast<std::size_t>(r) * stride;
        const double yr = y[static_cast<std::size_t>(r)] / row_r[0];
        y[static_cast<std::size_t>(r)] = yr;
        const int c_max = std::min(n - 1, r + bw);
        for (int c = r + 1; c <= c_max; ++c) {
            y[static_cast<std::size_t>(c)] -= row_r[c - r] * yr;
        }
    }

    // Back solve U x = y
    for (int r = n - 1; r >= 0; --r) {
        const double* __restrict row_r = Up + static_cast<std::size_t>(r) * stride;
        double sum = y[static_cast<std::size_t>(r)];
        const int c_max = std::min(n - 1, r + bw);
        for (int c = r + 1; c <= c_max; ++c) {
            sum -= row_r[c - r] * x[static_cast<std::size_t>(c)];
        }
        x[static_cast<std::size_t>(r)] = sum / row_r[0];
    }
    return true;
}

// Radial return mapping for plane-strain von Mises J2 plasticity with linear isotropic hardening.
// Given committed state prev_state and total plane-strain eps_tot = (exx, eyy, gxy) (eps_zz = 0),
// computes trial-updated state out_state and 3x3 consistent algorithmic tangent C_alg (Voigt: xx, yy, xy).
inline void j2_radial_return(
    const oracle::J2GaussState& prev_state,
    const double eps_tot[3],
    double K_bulk,
    double lam,
    double mu,
    double sigma_y0,
    double H,
    oracle::J2GaussState& out_state,
    double C_alg[3][3]) noexcept {
    // Elastic trial strain: eps^e_tr = eps_tot - eps^p_n
    const double ee_xx = eps_tot[0] - prev_state.ep[0];
    const double ee_yy = eps_tot[1] - prev_state.ep[1];
    const double ee_zz = 0.0        - prev_state.ep[2];
    const double ge_xy = eps_tot[2] - prev_state.ep[3];
    const double tr_ee = ee_xx + ee_yy + ee_zz;

    // Trial stress
    const double st_xx = lam * tr_ee + 2.0 * mu * ee_xx;
    const double st_yy = lam * tr_ee + 2.0 * mu * ee_yy;
    const double st_zz = lam * tr_ee + 2.0 * mu * ee_zz;
    const double st_xy = mu * ge_xy;

    const double pm = (st_xx + st_yy + st_zz) / 3.0;
    const double s_xx = st_xx - pm;
    const double s_yy = st_yy - pm;
    const double s_zz = st_zz - pm;
    const double s_xy = st_xy;

    const double s_norm2 = s_xx * s_xx + s_yy * s_yy + s_zz * s_zz + 2.0 * s_xy * s_xy;
    const double q_tr = std::sqrt(1.5 * s_norm2);
    const double sy_n = sigma_y0 + H * prev_state.eq_plastic_strain;
    const double f_tr = q_tr - sy_n;

    if (f_tr <= 0.0 || q_tr <= 1.0e-30) {
        // Purely elastic step
        out_state.stress = {st_xx, st_yy, st_zz, st_xy};
        out_state.ep = prev_state.ep;
        out_state.eq_plastic_strain = prev_state.eq_plastic_strain;
        out_state.delta_gamma = 0.0;

        C_alg[0][0] = lam + 2.0 * mu;
        C_alg[0][1] = lam;
        C_alg[0][2] = 0.0;
        C_alg[1][0] = lam;
        C_alg[1][1] = lam + 2.0 * mu;
        C_alg[1][2] = 0.0;
        C_alg[2][0] = 0.0;
        C_alg[2][1] = 0.0;
        C_alg[2][2] = mu;
        return;
    }

    // Plastic return step
    const double dgam = f_tr / (3.0 * mu + H);
    const double factor = 1.5 * dgam / q_tr;
    const double theta = 1.0 - 3.0 * mu * dgam / q_tr;
    const double theta_bar = theta - H / (3.0 * mu + H);

    // Update plastic strain (exact trace = 0 since s_xx + s_yy + s_zz = 0)
    out_state.ep[0] = prev_state.ep[0] + factor * s_xx;
    out_state.ep[1] = prev_state.ep[1] + factor * s_yy;
    out_state.ep[2] = -(out_state.ep[0] + out_state.ep[1]);
    out_state.ep[3] = prev_state.ep[3] + 2.0 * factor * s_xy;
    out_state.eq_plastic_strain = prev_state.eq_plastic_strain + dgam;
    out_state.delta_gamma = dgam;

    // Stress directly from Hooke's law on updated elastic strain (exact constitutive identity)
    const double u_ee_xx = eps_tot[0] - out_state.ep[0];
    const double u_ee_yy = eps_tot[1] - out_state.ep[1];
    const double u_ee_zz = 0.0        - out_state.ep[2];
    const double u_ge_xy = eps_tot[2] - out_state.ep[3];
    const double u_tr_ee = u_ee_xx + u_ee_yy + u_ee_zz;
    out_state.stress[0] = lam * u_tr_ee + 2.0 * mu * u_ee_xx;
    out_state.stress[1] = lam * u_tr_ee + 2.0 * mu * u_ee_yy;
    out_state.stress[2] = lam * u_tr_ee + 2.0 * mu * u_ee_zz;
    out_state.stress[3] = mu * u_ge_xy;

    // Consistent algorithmic tangent C_alg = K (1x1) + 2*mu*theta*I_dev - 2*mu*theta_bar*(n x n)
    const double inv_snorm = 1.0 / std::sqrt(s_norm2);
    const double n_v[3] = {s_xx * inv_snorm, s_yy * inv_snorm, s_xy * inv_snorm};

    const double c_diag = K_bulk + (4.0 / 3.0) * mu * theta;
    const double c_off  = K_bulk - (2.0 / 3.0) * mu * theta;
    const double c_shr  = mu * theta;
    const double coeff  = 2.0 * mu * theta_bar;

    C_alg[0][0] = c_diag - coeff * n_v[0] * n_v[0];
    C_alg[0][1] = c_off  - coeff * n_v[0] * n_v[1];
    C_alg[0][2] = 0.0    - coeff * n_v[0] * n_v[2];

    C_alg[1][0] = C_alg[0][1];
    C_alg[1][1] = c_diag - coeff * n_v[1] * n_v[1];
    C_alg[1][2] = 0.0    - coeff * n_v[1] * n_v[2];

    C_alg[2][0] = C_alg[0][2];
    C_alg[2][1] = C_alg[1][2];
    C_alg[2][2] = c_shr  - coeff * n_v[2] * n_v[2];
}

} // namespace detail_j2

// Solve 2D plane-strain von Mises J2 elasto-plasticity via incremental load-stepping
// Newton-Raphson with exact consistent algorithmic tangent and banded Cholesky.
inline J2Plasticity2DStats solve_v25_j2_plasticity_2d(
    const oracle::J2Plasticity2DProblem& prob,
    std::vector<double>& u,
    std::vector<oracle::J2GaussState>& gp_states,
    int n_load_steps = 12,
    double tol = 1.0e-11,
    int max_newton_per_step = 25) {
    const auto t0 = std::chrono::steady_clock::now();
    J2Plasticity2DStats st;

    const int ndof = prob.ndof();
    const int n_elems = prob.n_elems;
    const std::size_t n_gps = static_cast<std::size_t>(n_elems) * 4;
    st.ndof = ndof;
    st.load_steps = std::max(1, n_load_steps);

    u.assign(static_cast<std::size_t>(ndof), 0.0);
    gp_states.assign(n_gps, oracle::J2GaussState{});

    // Build free-DOF map
    std::vector<int> dof_to_free(static_cast<std::size_t>(ndof), -1);
    std::vector<uint8_t> is_fixed(static_cast<std::size_t>(ndof), 0);
    std::vector<double> fixed_val(static_cast<std::size_t>(ndof), 0.0);
    for (const auto& bc : prob.fixed_dofs) {
        is_fixed[static_cast<std::size_t>(bc.first)] = 1;
        fixed_val[static_cast<std::size_t>(bc.first)] = bc.second;
    }
    int n_free = 0;
    for (int d = 0; d < ndof; ++d) {
        if (!is_fixed[static_cast<std::size_t>(d)]) {
            dof_to_free[static_cast<std::size_t>(d)] = n_free++;
        }
    }
    st.n_free_dofs = n_free;

    // Precompute Q4 B-bar kinematics and free-DOF half-bandwidth
    std::vector<oracle::Q4BBarData> elem_bbar(static_cast<std::size_t>(n_elems));
    int bw = 0;
    for (int e = 0; e < n_elems; ++e) {
        const auto& en = prob.elem_nodes[static_cast<std::size_t>(e)];
        double ex[4], ey[4];
        int min_f = n_free;
        int max_f = -1;
        for (int a = 0; a < 4; ++a) {
            ex[a] = prob.node_x[static_cast<std::size_t>(en[a])];
            ey[a] = prob.node_y[static_cast<std::size_t>(en[a])];
            for (int c = 0; c < 2; ++c) {
                const int fd = dof_to_free[static_cast<std::size_t>(2 * en[a] + c)];
                if (fd >= 0) {
                    min_f = std::min(min_f, fd);
                    max_f = std::max(max_f, fd);
                }
            }
        }
        if (max_f >= min_f) {
            bw = std::max(bw, max_f - min_f);
        }
        elem_bbar[static_cast<std::size_t>(e)] = oracle::compute_q4_bbar(ex, ey, prob.thickness);
    }
    st.half_bandwidth = bw;

    const std::size_t stride = static_cast<std::size_t>(bw + 1);
    std::vector<double> K_band(static_cast<std::size_t>(n_free) * stride, 0.0);
    std::vector<double> f_int(static_cast<std::size_t>(ndof), 0.0);
    std::vector<double> rhs_free(static_cast<std::size_t>(n_free), 0.0);
    std::vector<double> du_free(static_cast<std::size_t>(n_free), 0.0);
    std::vector<oracle::J2GaussState> trial_gps(n_gps);

    const double K_bulk = prob.bulk_K();
    const double lam = prob.lambda();
    const double mu = prob.mu();

    double f_ext_inf = 1.0;
    for (int d = 0; d < ndof; ++d) {
        if (!is_fixed[static_cast<std::size_t>(d)]) {
            f_ext_inf = std::max(f_ext_inf, std::abs(prob.f_ext[static_cast<std::size_t>(d)]));
        }
    }
    const double tol_eff = std::min(5.0e-11, std::max(tol, 1.0e-13 * f_ext_inf));

    bool all_steps_ok = true;
    double last_res = 0.0;

    for (int step = 1; step <= st.load_steps; ++step) {
        const double load_frac = static_cast<double>(step) / static_cast<double>(st.load_steps);
        // Apply scaled prescribed Dirichlet BCs
        for (const auto& bc : prob.fixed_dofs) {
            u[static_cast<std::size_t>(bc.first)] = load_frac * bc.second;
        }

        bool step_conv = false;
        int iter_used = 0;
        for (int it = 0; it < max_newton_per_step; ++it) {
            std::fill(K_band.begin(), K_band.end(), 0.0);
            std::fill(f_int.begin(), f_int.end(), 0.0);

            // Assemble consistent tangent and internal force from committed gp_states
            for (int e = 0; e < n_elems; ++e) {
                const auto& en = prob.elem_nodes[static_cast<std::size_t>(e)];
                const auto& bb = elem_bbar[static_cast<std::size_t>(e)];
                double ue[8];
                int fdofs[8];
                for (int a = 0; a < 4; ++a) {
                    const int d0 = 2 * en[a];
                    const int d1 = d0 + 1;
                    ue[2 * a + 0] = u[static_cast<std::size_t>(d0)];
                    ue[2 * a + 1] = u[static_cast<std::size_t>(d1)];
                    fdofs[2 * a + 0] = dof_to_free[static_cast<std::size_t>(d0)];
                    fdofs[2 * a + 1] = dof_to_free[static_cast<std::size_t>(d1)];
                }

                double fe[8] = {};
                double ke[8][8] = {};

                for (int g = 0; g < 4; ++g) {
                    const std::size_t gidx = static_cast<std::size_t>(e) * 4 + static_cast<std::size_t>(g);
                    double eps[3] = {0.0, 0.0, 0.0};
                    for (int c = 0; c < 3; ++c) {
                        double s = 0.0;
                        for (int d = 0; d < 8; ++d) {
                            s += bb.Bbar[g][c][d] * ue[d];
                        }
                        eps[c] = s;
                    }

                    double C_alg[3][3];
                    detail_j2::j2_radial_return(
                        gp_states[gidx], eps, K_bulk, lam, mu, prob.sigma_y0, prob.H,
                        trial_gps[gidx], C_alg);

                    const double wJ = bb.wJ[g];
                    const double s2d[3] = {
                        trial_gps[gidx].stress[0],
                        trial_gps[gidx].stress[1],
                        trial_gps[gidx].stress[3]
                    };

                    // fe += wJ * Bbar^T * s2d
                    // ke += wJ * Bbar^T * C_alg * Bbar
                    double CB[3][8];
                    for (int d = 0; d < 8; ++d) {
                        const double b0 = bb.Bbar[g][0][d];
                        const double b1 = bb.Bbar[g][1][d];
                        const double b2 = bb.Bbar[g][2][d];
                        fe[d] += wJ * (b0 * s2d[0] + b1 * s2d[1] + b2 * s2d[2]);
                        CB[0][d] = wJ * (C_alg[0][0] * b0 + C_alg[0][1] * b1 + C_alg[0][2] * b2);
                        CB[1][d] = wJ * (C_alg[1][0] * b0 + C_alg[1][1] * b1 + C_alg[1][2] * b2);
                        CB[2][d] = wJ * (C_alg[2][0] * b0 + C_alg[2][1] * b1 + C_alg[2][2] * b2);
                    }
                    for (int r = 0; r < 8; ++r) {
                        const double b0 = bb.Bbar[g][0][r];
                        const double b1 = bb.Bbar[g][1][r];
                        const double b2 = bb.Bbar[g][2][r];
                        for (int c = r; c < 8; ++c) {
                            ke[r][c] += b0 * CB[0][c] + b1 * CB[1][c] + b2 * CB[2][c];
                        }
                    }
                }

                // Scatter fe and upper triangle of ke into global structures
                for (int r = 0; r < 8; ++r) {
                    const int gd = (r % 2 == 0) ? (2 * en[r / 2]) : (2 * en[r / 2] + 1);
                    f_int[static_cast<std::size_t>(gd)] += fe[r];
                    const int fr = fdofs[r];
                    if (fr < 0) continue;
                    for (int c = r; c < 8; ++c) {
                        const int fc = fdofs[c];
                        if (fc < 0) continue;
                        const double val = ke[r][c];
                        if (fr <= fc) {
                            K_band[static_cast<std::size_t>(fr) * stride + static_cast<std::size_t>(fc - fr)] += val;
                        } else {
                            K_band[static_cast<std::size_t>(fc) * stride + static_cast<std::size_t>(fr - fc)] += val;
                        }
                    }
                }
            }

            // Compute residual on free DOFs: rhs = load_frac * f_ext - f_int
            double res_inf = 0.0;
            for (int d = 0; d < ndof; ++d) {
                const int fd = dof_to_free[static_cast<std::size_t>(d)];
                if (fd >= 0) {
                    const double r = load_frac * prob.f_ext[static_cast<std::size_t>(d)] -
                                     f_int[static_cast<std::size_t>(d)];
                    rhs_free[static_cast<std::size_t>(fd)] = r;
                    res_inf = std::max(res_inf, std::abs(r));
                }
            }
            last_res = res_inf;
            if (res_inf < tol_eff) {
                step_conv = true;
                iter_used = it;
                break;
            }

            // Solve K_band * du = rhs_free
            if (!detail_j2::banded_cholesky_solve(n_free, bw, K_band, rhs_free, du_free)) {
                all_steps_ok = false;
                break;
            }

            for (int d = 0; d < ndof; ++d) {
                const int fd = dof_to_free[static_cast<std::size_t>(d)];
                if (fd >= 0) {
                    u[static_cast<std::size_t>(d)] += du_free[static_cast<std::size_t>(fd)];
                }
            }
            ++st.total_newton_iters;
            iter_used = it + 1;
        }

        st.max_step_newton_iters = std::max(st.max_step_newton_iters, iter_used);
        if (!step_conv) {
            all_steps_ok = false;
            break;
        }
        // Commit converged Gauss-point internal variables
        gp_states = trial_gps;
    }

    st.converged = all_steps_ok;
    st.final_residual_inf = last_res;
    for (double v : u) {
        st.max_disp_mm = std::max(st.max_disp_mm, std::abs(v));
    }
    for (const auto& gs : gp_states) {
        st.max_von_mises_MPa = std::max(st.max_von_mises_MPa, oracle::von_mises_stress_4(gs.stress));
        st.max_eq_plastic_strain = std::max(st.max_eq_plastic_strain, gs.eq_plastic_strain);
    }

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

// 16-case parametric yield/pressure sweep on thick-walled cylinder (scalar vs OpenMP)
inline J2SweepStats solve_v25_parametric_sweep(
    int nr,
    int ntheta,
    int n_cases,
    bool use_openmp,
    int n_load_steps = 12) {
    const auto t0 = std::chrono::steady_clock::now();
    J2SweepStats sw;
    sw.n_cases = n_cases;
    sw.cases.resize(static_cast<std::size_t>(n_cases));

    auto run_case = [&](int c) {
        // Sweep across yield stress sigma_y0 in {220, 250, 280, 310} MPa and
        // 4 pressure ratios p / p_lim in {0.72, 0.78, 0.84, 0.89}
        static constexpr double kSy[4] = {220.0, 250.0, 280.0, 310.0};
        static constexpr double kFrac[4] = {0.72, 0.78, 0.84, 0.89};
        const double sy = kSy[(c / 4) % 4];
        const double frac = kFrac[c % 4];
        const double plim = oracle::lame_hill_limit_pressure(100.0, 200.0, sy);
        const double p_MPa = frac * plim;

        const auto prob = oracle::make_thick_cylinder_j2_2d(
            nr, ntheta, 100.0, 200.0, p_MPa, 210000.0, 0.30, sy, 0.0);
        std::vector<double> u;
        std::vector<oracle::J2GaussState> gps;
        const auto st = solve_v25_j2_plasticity_2d(prob, u, gps, n_load_steps, 1.0e-11, 25);
        const auto ver = oracle::verify_j2_plasticity_2d(prob, u, gps);

        J2SweepCaseResult r;
        r.pressure_MPa = p_MPa;
        r.sigma_y0_MPa = sy;
        r.H_MPa = 0.0;
        r.max_von_mises_MPa = ver.max_von_mises_MPa;
        r.max_eq_plastic_strain = ver.max_eq_plastic_strain;
        r.plastic_radius_fem_mm = ver.plastic_radius_fem_mm;
        r.plastic_radius_exact_mm = ver.plastic_radius_exact_mm;
        r.plastic_radius_rel_err = ver.plastic_radius_rel_err;
        r.equilibrium_res_inf = ver.equilibrium_res_inf;
        r.max_yield_violation = ver.max_yield_violation;
        r.total_newton_iters = st.total_newton_iters;
        r.oracle_pass = ver.passed;
        sw.cases[static_cast<std::size_t>(c)] = r;
    };

    if (use_openmp) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int c = 0; c < n_cases; ++c) {
            run_case(c);
        }
    } else {
        for (int c = 0; c < n_cases; ++c) {
            run_case(c);
        }
    }

    for (const auto& r : sw.cases) {
        if (r.oracle_pass) ++sw.passed_cases;
        sw.max_eq_res = std::max(sw.max_eq_res, r.equilibrium_res_inf);
        sw.max_yield_violation = std::max(sw.max_yield_violation, r.max_yield_violation);
        sw.max_plastic_radius_rel_err = std::max(sw.max_plastic_radius_rel_err, r.plastic_radius_rel_err);
    }

    const auto t1 = std::chrono::steady_clock::now();
    sw.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return sw;
}

} // namespace northstar::solvers
