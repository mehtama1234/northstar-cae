#pragma once

#include "../oracle/cae_v9_oracle.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct Fracture2DStats {
    int ndof = 0;
    int half_bandwidth = 0;
    double a_over_W = 0.0;
    std::array<double, 3> J_rings = {0.0, 0.0, 0.0};
    double J_mean = 0.0;
    double J_path_spread = 0.0;
    double KI_MPa_sqrt_m = 0.0;
    double KI_exact_MPa_sqrt_m = 0.0;
    double KI_rel_err = 0.0;
    double safety_factor = 0.0;
    double a_crit_m = 0.0;
    double paris_cycles = 0.0;
    double elapsed_ms = 0.0;
};

struct FractureSweepStats {
    int n_cases = 0;
    int passed_cases = 0;
    double max_eq_res = 0.0;
    double max_path_spread = 0.0;
    double max_ki_rel_err = 0.0;
    double elapsed_ms = 0.0;
    std::vector<Fracture2DStats> cases;
};

namespace detail_frac2d {

inline double integrate_paris_cycles_solver(
    double a0,
    double a_crit,
    double delta_sigma_Pa,
    double W,
    double paris_C,
    double paris_m) noexcept {
    if (a0 <= 0.0 || a_crit <= a0 || a_crit >= W ||
        delta_sigma_Pa <= 0.0 || paris_C <= 0.0 || paris_m <= 0.0) {
        return 0.0;
    }
    // 128-panel 5-point Gauss-Legendre quadrature (640 evals, < 1e-13 accuracy)
    static constexpr double gp[5] = {
        -0.90617984593866399280,
        -0.53846931010568309104,
         0.0,
         0.53846931010568309104,
         0.90617984593866399280
    };
    static constexpr double gw[5] = {
        0.23692688505618908751,
        0.47862867049936646804,
        0.56888888888888888889,
        0.47862867049936646804,
        0.23692688505618908751
    };
    const int n_panels = 128;
    const double da = (a_crit - a0) / static_cast<double>(n_panels);
    double total = 0.0;
    for (int p = 0; p < n_panels; ++p) {
        const double aa = a0 + static_cast<double>(p) * da;
        const double ab = aa + da;
        const double mid = 0.5 * (aa + ab);
        const double half = 0.5 * (ab - aa);
        for (int q = 0; q < 5; ++q) {
            const double a_cur = mid + half * gp[q];
            const double dK_MPa =
                northstar::oracle::exact_tada_sent_KI_Pa(delta_sigma_Pa, a_cur, W) * 1.0e-6;
            total += half * gw[q] / (paris_C * std::pow(dK_MPa, paris_m));
        }
    }
    return total;
}

inline bool banded_cholesky_solve(
    int n,
    int bw,
    std::vector<double>& U,
    const std::vector<double>& f,
    std::vector<double>& u) {
    const std::size_t stride = static_cast<std::size_t>(bw + 1);
    double* __restrict Up = U.data();

    // Factor K = U^T U in place (upper-band row-major storage)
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

    // Forward substitution: U^T y = f
    std::vector<double> y = f;
    for (int r = 0; r < n; ++r) {
        const double* __restrict row_r = Up + static_cast<std::size_t>(r) * stride;
        const double yr = y[static_cast<std::size_t>(r)] / row_r[0];
        y[static_cast<std::size_t>(r)] = yr;
        const int c_max = std::min(n - 1, r + bw);
        for (int c = r + 1; c <= c_max; ++c) {
            y[static_cast<std::size_t>(c)] -= row_r[c - r] * yr;
        }
    }

    // Backward substitution: U u = y
    u.assign(static_cast<std::size_t>(n), 0.0);
    for (int r = n - 1; r >= 0; --r) {
        const double* __restrict row_r = Up + static_cast<std::size_t>(r) * stride;
        double sum = y[static_cast<std::size_t>(r)];
        const int c_max = std::min(n - 1, r + bw);
        for (int c = r + 1; c <= c_max; ++c) {
            sum -= row_r[c - r] * u[static_cast<std::size_t>(c)];
        }
        u[static_cast<std::size_t>(r)] = sum / row_r[0];
    }
    return true;
}

} // namespace detail_frac2d

[[nodiscard]] inline Fracture2DStats solve_v22_fracture_2d(
    const northstar::oracle::Fracture2DProblem& prob,
    std::vector<double>& u) {
    const auto t0 = std::chrono::steady_clock::now();

    const int ndof = prob.ndof();
    const int bw = 2 * (prob.nx + 1) + 3;
    const std::size_t stride = static_cast<std::size_t>(bw + 1);
    std::vector<double> U(static_cast<std::size_t>(ndof) * stride, 0.0);

    double D[3][3];
    northstar::oracle::plane_strain_D(prob.E, prob.nu, D);
    double Ke[8][8];

    // Assemble symmetric upper-band stiffness matrix
    for (int ey = 0; ey < prob.ny; ++ey) {
        const double dy = prob.y_nodes[static_cast<std::size_t>(ey + 1)] -
                          prob.y_nodes[static_cast<std::size_t>(ey)];
        for (int ex = 0; ex < prob.nx; ++ex) {
            const double dx = prob.x_nodes[static_cast<std::size_t>(ex + 1)] -
                              prob.x_nodes[static_cast<std::size_t>(ex)];
            northstar::oracle::q4_rect_stiffness(dx, dy, D, Ke);
            const int nids[4] = {
                prob.node_id(ex,     ey),
                prob.node_id(ex + 1, ey),
                prob.node_id(ex + 1, ey + 1),
                prob.node_id(ex,     ey + 1)
            };
            int dofs[8];
            for (int a = 0; a < 4; ++a) {
                dofs[2 * a]     = 2 * nids[a];
                dofs[2 * a + 1] = 2 * nids[a] + 1;
            }
            for (int r = 0; r < 8; ++r) {
                const int gr = dofs[r];
                if (prob.is_dof_fixed(gr)) continue;
                for (int c = 0; c < 8; ++c) {
                    const int gc = dofs[c];
                    if (gc < gr || prob.is_dof_fixed(gc)) continue;
                    U[static_cast<std::size_t>(gr) * stride + static_cast<std::size_t>(gc - gr)] +=
                        Ke[r][c];
                }
            }
        }
    }

    std::vector<double> f = northstar::oracle::assemble_sent_rhs(prob);
    for (int d = 0; d < ndof; ++d) {
        if (prob.is_dof_fixed(d)) {
            U[static_cast<std::size_t>(d) * stride + 0] = 1.0;
            f[static_cast<std::size_t>(d)] = 0.0;
        }
    }

    (void)detail_frac2d::banded_cholesky_solve(ndof, bw, U, f, u);

    // Compute 3-ring Eshelby domain J-integral
    Fracture2DStats st;
    st.ndof = ndof;
    st.half_bandwidth = bw;
    st.a_over_W = prob.a / prob.W;
    for (int r = 0; r < 3; ++r) {
        st.J_rings[static_cast<std::size_t>(r)] =
            northstar::oracle::evaluate_domain_J_ring(
                prob, u, prob.ring_radii[static_cast<std::size_t>(r)]);
    }
    st.J_mean = (st.J_rings[0] + st.J_rings[1] + st.J_rings[2]) / 3.0;
    const double j_min = std::min({st.J_rings[0], st.J_rings[1], st.J_rings[2]});
    const double j_max = std::max({st.J_rings[0], st.J_rings[1], st.J_rings[2]});
    st.J_path_spread = (st.J_mean > 0.0) ? ((j_max - j_min) / st.J_mean) : 0.0;

    st.KI_MPa_sqrt_m =
        (st.J_mean > 0.0) ? (std::sqrt(prob.effective_modulus() * st.J_mean) * 1.0e-6) : 0.0;
    st.KI_exact_MPa_sqrt_m =
        northstar::oracle::exact_tada_sent_KI_Pa(prob.sigma_0, prob.a, prob.W) * 1.0e-6;
    st.KI_rel_err = (st.KI_exact_MPa_sqrt_m > 0.0)
                        ? std::abs(st.KI_MPa_sqrt_m - st.KI_exact_MPa_sqrt_m) /
                              st.KI_exact_MPa_sqrt_m
                        : 0.0;
    st.safety_factor = (st.KI_MPa_sqrt_m > 0.0)
                           ? ((prob.K_IC * 1.0e-6) / st.KI_MPa_sqrt_m)
                           : 0.0;
    st.a_crit_m = northstar::oracle::exact_critical_crack_length(
        prob.sigma_0, prob.W, prob.K_IC);
    st.paris_cycles = detail_frac2d::integrate_paris_cycles_solver(
        prob.a, st.a_crit_m, prob.sigma_0, prob.W, prob.paris_C, prob.paris_m);

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

[[nodiscard]] inline FractureSweepStats run_v22_crack_sweep(
    const std::vector<double>& a_over_W_list,
    int nx,
    int ny,
    bool use_openmp,
    double sigma_0 = 25.0e6,
    double K_IC = 60.0e6) {
    const auto t0 = std::chrono::steady_clock::now();
    const int n_cases = static_cast<int>(a_over_W_list.size());
    FractureSweepStats sw;
    sw.n_cases = n_cases;
    sw.cases.resize(static_cast<std::size_t>(n_cases));

    std::vector<int> pass_flags(static_cast<std::size_t>(n_cases), 0);
    std::vector<double> eq_res(static_cast<std::size_t>(n_cases), 0.0);
    std::vector<double> path_sp(static_cast<std::size_t>(n_cases), 0.0);
    std::vector<double> ki_err(static_cast<std::size_t>(n_cases), 0.0);

#pragma omp parallel for schedule(static) if(use_openmp)
    for (int idx = 0; idx < n_cases; ++idx) {
        const auto prob = northstar::oracle::make_sent_fracture_2d(
            a_over_W_list[static_cast<std::size_t>(idx)], nx, ny, 1.0, 2.0, sigma_0,
            210.0e9, 0.30, K_IC);
        std::vector<double> u;
        const auto st = solve_v22_fracture_2d(prob, u);
        const auto ver = northstar::oracle::verify_fracture_2d(
            prob, u, st.J_rings, st.KI_MPa_sqrt_m, st.paris_cycles);
        sw.cases[static_cast<std::size_t>(idx)] = st;
        pass_flags[static_cast<std::size_t>(idx)] = ver.passed ? 1 : 0;
        eq_res[static_cast<std::size_t>(idx)] = ver.equilibrium_rel_res_inf;
        path_sp[static_cast<std::size_t>(idx)] = ver.J_path_spread;
        ki_err[static_cast<std::size_t>(idx)] = ver.KI_rel_err;
    }

    for (int idx = 0; idx < n_cases; ++idx) {
        sw.passed_cases += pass_flags[static_cast<std::size_t>(idx)];
        sw.max_eq_res = std::max(sw.max_eq_res, eq_res[static_cast<std::size_t>(idx)]);
        sw.max_path_spread = std::max(sw.max_path_spread, path_sp[static_cast<std::size_t>(idx)]);
        sw.max_ki_rel_err = std::max(sw.max_ki_rel_err, ki_err[static_cast<std::size_t>(idx)]);
    }
    const auto t1 = std::chrono::steady_clock::now();
    sw.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return sw;
}

} // namespace northstar::solvers
