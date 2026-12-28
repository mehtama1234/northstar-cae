#pragma once

#include "../oracle/pde_oracle.hpp"
#include "v2_avx2_multigrid.hpp"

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

// ============================================================================
// (a) AI GPU Cold-Plate Thermal Topology Optimizer (SIMP + Adjoint + OC)
// ============================================================================

struct ThermalTopoOptResult {
    int nx = 0;
    int ny = 0;
    int iterations = 0;
    double elapsed_ms = 0.0;
    double target_vol_frac = 0.40;
    double final_vol_frac = 0.0;

    double initial_compliance = 0.0;
    double final_compliance = 0.0;
    double compliance_reduction_pct = 0.0;

    double initial_T_max = 0.0;
    double final_T_max = 0.0;
    double T_max_drop_K = 0.0;

    oracle::ThermalVerificationResult oracle_check{};
    oracle::SensitivityVerificationResult fd_sensitivity_check{};

    std::vector<double> rho; // optimized copper density [0, 1], size nx*ny
    std::vector<double> T;   // final temperature field (deg C), size nx*ny
};

inline oracle::ThermalProblem build_thermal_topo_problem(
    int nx,
    int ny,
    const std::vector<double>& rho,
    double k_min = 15.0,
    double k_cu = 390.0,
    double penal = 3.0) {
    oracle::ThermalProblem prob = oracle::make_ai_gpu_coldplate(nx, ny);
    const double dx = prob.dx();
    const double dy = prob.dy();

    // Liquid coolant manifold channels along perimeter & outer cooling zone;
    // central die area has lower direct convection so copper spreader trees
    // must conduct heat out to the cold liquid manifolds.
    for (int j = 0; j < ny; ++j) {
        const double y = static_cast<double>(j) * dy / prob.Ly;
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(i) * dx / prob.Lx;
            const std::size_t id = prob.idx(i, j);
            const bool manifold = (x <= 0.14 || x >= 0.86 || y <= 0.14 || y >= 0.86);
            prob.h_conv[id] = manifold ? 5500.0 : 900.0;
            const double re = rho[id];
            prob.k[id] = k_min + (k_cu - k_min) * std::pow(re, penal);
        }
    }
    return prob;
}

// Exact analytical self-adjoint thermal compliance sensitivity dJ/drho_m
inline std::vector<double> compute_thermal_adjoint_sensitivity(
    const oracle::ThermalProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& T,
    double k_min,
    double k_cu,
    double penal) {
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    std::vector<double> dJ(n, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double t = prob.thickness;

    for (int j = 0; j < prob.ny; ++j) {
        const double wy = prob.wy(j);
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double re = rho[id];
            const double km = prob.k[id];
            const double dk_drho = penal * (k_cu - k_min) * std::pow(re, penal - 1.0);
            const double wx = prob.wx(i);
            const double Tm = T[id];

            double dG_quad = 0.0;
            auto accum_edge = [&](std::size_t nb, double geom_factor) {
                const double kn = prob.k[nb];
                const double denom = km + kn;
                const double dkface_dkm = (denom > 0.0) ? (2.0 * kn * kn / (denom * denom)) : 0.0;
                const double dG_drho = dkface_dkm * dk_drho * geom_factor;
                const double dT = Tm - T[nb];
                dG_quad += dG_drho * dT * dT;
            };

            if (i > 0) accum_edge(prob.idx(i - 1, j), t * (wy * dy) / dx);
            if (i + 1 < prob.nx) accum_edge(prob.idx(i + 1, j), t * (wy * dy) / dx);
            if (j > 0) accum_edge(prob.idx(i, j - 1), t * (wx * dx) / dy);
            if (j + 1 < prob.ny) accum_edge(prob.idx(i, j + 1), t * (wx * dx) / dy);

            // dJ/drho_m = -theta^T (dA/drho_m) theta
            dJ[id] = -dG_quad;
        }
    }
    return dJ;
}

inline ThermalTopoOptResult run_thermal_coldplate_topo_opt(
    int nx = 65,
    int ny = 65,
    double vol_frac = 0.40,
    int max_iters = 45,
    double r_min = 2.0) {
    const auto t0 = std::chrono::steady_clock::now();

    constexpr double k_min = 15.0;
    constexpr double k_cu = 390.0;
    constexpr double penal = 3.0;
    constexpr double rho_min = 1e-3;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    std::vector<double> rho(n, vol_frac);
    std::vector<double> T(n, 25.0);

    // Precompute area weights for exact FVM volume fraction constraint
    oracle::ThermalProblem init_prob = build_thermal_topo_problem(nx, ny, rho, k_min, k_cu, penal);
    std::vector<double> weights(n, 0.0);
    double total_area = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double dA = init_prob.dA(i, j);
            weights[init_prob.idx(i, j)] = dA;
            total_area += dA;
        }
    }

    // Evaluate uniform baseline
    solve_v2_avx2_multigrid(init_prob, T, 1e-12, 60, true);
    const auto init_ver = oracle::verify_thermal_pde(init_prob, T);

    // Check analytical sensitivity vs central FD at the initial design
    const auto init_dJ = compute_thermal_adjoint_sensitivity(init_prob, rho, T, k_min, k_cu, penal);
    std::vector<std::size_t> fd_samples = {
        init_prob.idx(nx / 4, ny / 4),
        init_prob.idx(nx / 2, ny / 2),
        init_prob.idx(nx / 3, ny / 2),
        init_prob.idx(3 * nx / 4, 2 * ny / 3),
    };
    auto eval_thermal_J = [&](const std::vector<double>& r_vec) {
        auto p = build_thermal_topo_problem(nx, ny, r_vec, k_min, k_cu, penal);
        std::vector<double> T_loc;
        solve_v2_avx2_multigrid(p, T_loc, 1e-13, 80, true);
        const auto v = oracle::verify_thermal_pde(p, T_loc);
        return v.thermal_compliance;
    };
    const auto fd_check =
        oracle::verify_adjoint_sensitivity_fd(rho, init_dJ, fd_samples, eval_thermal_J, 1e-5, 1e-5);

    // Precompute Sigmund sensitivity filter kernel offsets
    const int ir = static_cast<int>(std::ceil(r_min));
    struct FilterTap {
        int di;
        int dj;
        double w;
    };
    std::vector<FilterTap> taps;
    for (int dj = -ir; dj <= ir; ++dj) {
        for (int di = -ir; di <= ir; ++di) {
            const double dist = std::sqrt(static_cast<double>(di * di + dj * dj));
            if (dist < r_min) {
                taps.push_back({di, dj, r_min - dist});
            }
        }
    }

    std::vector<double> dc_filt(n, 0.0);
    std::vector<double> rho_new(n, vol_frac);
    int iters_done = 0;

    for (int iter = 1; iter <= max_iters; ++iter) {
        iters_done = iter;
        auto prob = build_thermal_topo_problem(nx, ny, rho, k_min, k_cu, penal);
        solve_v2_avx2_multigrid(prob, T, 1e-12, 60, true);

        const auto dc = compute_thermal_adjoint_sensitivity(prob, rho, T, k_min, k_cu, penal);

        // Sigmund mesh-independent sensitivity filter
        #pragma omp parallel for schedule(static) if (ny >= 200)
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = prob.idx(i, j);
                double sum_num = 0.0;
                double sum_den = 0.0;
                for (const auto& tap : taps) {
                    const int ni = i + tap.di;
                    const int nj = j + tap.dj;
                    if (ni >= 0 && ni < nx && nj >= 0 && nj < ny) {
                        const std::size_t nid = prob.idx(ni, nj);
                        sum_num += tap.w * rho[nid] * dc[nid];
                        sum_den += tap.w;
                    }
                }
                dc_filt[id] = sum_num / (std::max(rho[id], 1e-6) * std::max(sum_den, 1e-12));
            }
        }

        // Optimality Criteria (OC) update with bisection on Lagrange multiplier
        double l1 = 0.0;
        double l2 = 1e9;
        const double move = 0.2;
        while ((l2 - l1) / (l1 + l2 + 1e-30) > 1e-7) {
            const double lmid = 0.5 * (l1 + l2);
            double vol_sum = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                const double sens = std::max(0.0, -dc_filt[k]);
                const double be = std::sqrt(sens / std::max(lmid * weights[k], 1e-30));
                const double cand = std::clamp(
                    rho[k] * be,
                    std::max(rho_min, rho[k] - move),
                    std::min(1.0, rho[k] + move));
                rho_new[k] = cand;
                vol_sum += cand * weights[k];
            }
            if (vol_sum / total_area > vol_frac) {
                l1 = lmid;
            } else {
                l2 = lmid;
            }
        }

        double max_change = 0.0;
        for (std::size_t k = 0; k < n; ++k) {
            max_change = std::max(max_change, std::abs(rho_new[k] - rho[k]));
        }
        rho.swap(rho_new);
        if (max_change < 1e-3 && iter >= 15) {
            break;
        }
    }

    // Final exact solve & oracle verification
    auto final_prob = build_thermal_topo_problem(nx, ny, rho, k_min, k_cu, penal);
    solve_v2_avx2_multigrid(final_prob, T, 1e-13, 80, true);
    const auto final_ver = oracle::verify_thermal_pde(final_prob, T);

    double final_vol = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        final_vol += rho[k] * weights[k];
    }
    final_vol /= total_area;

    const auto t1 = std::chrono::steady_clock::now();

    ThermalTopoOptResult res{};
    res.nx = nx;
    res.ny = ny;
    res.iterations = iters_done;
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.target_vol_frac = vol_frac;
    res.final_vol_frac = final_vol;
    res.initial_compliance = init_ver.thermal_compliance;
    res.final_compliance = final_ver.thermal_compliance;
    res.compliance_reduction_pct =
        100.0 * (init_ver.thermal_compliance - final_ver.thermal_compliance) /
        std::max(init_ver.thermal_compliance, 1e-30);
    res.initial_T_max = init_ver.T_max;
    res.final_T_max = final_ver.T_max;
    res.T_max_drop_K = init_ver.T_max - final_ver.T_max;
    res.oracle_check = final_ver;
    res.fd_sensitivity_check = fd_check;
    res.rho = std::move(rho);
    res.T = std::move(T);
    return res;
}

// ============================================================================
// (b) Structural MBB Beam 2D Elasticity Topology Optimizer (Q4 FEM + SSOR-PCG + OC)
// ============================================================================

struct StructuralTopoOptResult {
    int nelx = 0;
    int nely = 0;
    int iterations = 0;
    double elapsed_ms = 0.0;
    double target_vol_frac = 0.50;
    double final_vol_frac = 0.0;

    double initial_compliance = 0.0;
    double final_compliance = 0.0;
    double compliance_reduction_pct = 0.0;

    double initial_max_von_mises = 0.0;
    double final_max_von_mises = 0.0;

    double grayness_index = 0.0;      // 4 * mean(rho*(1-rho)), 0 = crisp binary
    double checkerboard_index = 0.0;  // alternating 2x2 pattern energy
    double overhang_45deg_ok_pct = 0.0; // % of solid elements supported below within 45 deg

    oracle::ElasticityVerificationResult oracle_check{};
    oracle::SensitivityVerificationResult fd_sensitivity_check{};

    std::vector<double> rho; // optimized element density [0, 1], size nelx*nely
    std::vector<double> u;   // final displacement field, size ndof
};

namespace detail {

// Structured-mesh CSR matrix for 2D Q4 elasticity (max 18 nonzeros per row)
struct ElasticityCSR {
    int ndof = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<int> diag_pos;
    std::vector<double> val;

    void build_pattern(const oracle::ElasticityProblem& prob) {
        ndof = prob.ndof();
        row_ptr.assign(static_cast<std::size_t>(ndof + 1), 0);
        diag_pos.assign(static_cast<std::size_t>(ndof), 0);
        col_idx.clear();

        const int nnx = prob.nnx();
        const int nny = prob.nny();

        for (int iy = 0; iy < nny; ++iy) {
            for (int ix = 0; ix < nnx; ++ix) {
                const int nid = prob.node_id(ix, iy);
                std::vector<int> nb_cols;
                nb_cols.reserve(18);
                for (int dy = -1; dy <= 1; ++dy) {
                    const int ny_i = iy + dy;
                    if (ny_i < 0 || ny_i >= nny) continue;
                    for (int dx = -1; dx <= 1; ++dx) {
                        const int nx_i = ix + dx;
                        if (nx_i < 0 || nx_i >= nnx) continue;
                        const int nb = prob.node_id(nx_i, ny_i);
                        nb_cols.push_back(2 * nb);
                        nb_cols.push_back(2 * nb + 1);
                    }
                }
                std::sort(nb_cols.begin(), nb_cols.end());

                for (int comp = 0; comp < 2; ++comp) {
                    const int dof = 2 * nid + comp;
                    row_ptr[static_cast<std::size_t>(dof)] = static_cast<int>(col_idx.size());
                    for (int c : nb_cols) {
                        if (c == dof) {
                            diag_pos[static_cast<std::size_t>(dof)] = static_cast<int>(col_idx.size());
                        }
                        col_idx.push_back(c);
                    }
                }
            }
        }
        row_ptr[static_cast<std::size_t>(ndof)] = static_cast<int>(col_idx.size());
        val.assign(col_idx.size(), 0.0);
    }

    void assemble(
        const oracle::ElasticityProblem& prob,
        const std::vector<double>& rho,
        const std::array<std::array<double, 8>, 8>& KE) {
        std::fill(val.begin(), val.end(), 0.0);

        for (int ey = 0; ey < prob.nely; ++ey) {
            for (int ex = 0; ex < prob.nelx; ++ex) {
                const double re = rho[static_cast<std::size_t>(prob.elem_id(ex, ey))];
                const double Ee = prob.Emin + (prob.E0 - prob.Emin) * std::pow(re, prob.penal);
                const auto dofs = prob.elem_dofs(ex, ey);
                for (int a = 0; a < 8; ++a) {
                    const int ra = dofs[a];
                    const int r_begin = row_ptr[static_cast<std::size_t>(ra)];
                    const int r_end = row_ptr[static_cast<std::size_t>(ra + 1)];
                    for (int b = 0; b < 8; ++b) {
                        const int cb = dofs[b];
                        // Small row (<= 18 entries): linear scan is L1-resident and branch-predictable
                        for (int p = r_begin; p < r_end; ++p) {
                            if (col_idx[static_cast<std::size_t>(p)] == cb) {
                                val[static_cast<std::size_t>(p)] += Ee * KE[a][b];
                                break;
                            }
                        }
                    }
                }
            }
        }

        // Apply Dirichlet BCs symmetrically: zero row & column of fixed DOFs, set diag = 1.0
        for (int r = 0; r < ndof; ++r) {
            const int r_begin = row_ptr[static_cast<std::size_t>(r)];
            const int r_end = row_ptr[static_cast<std::size_t>(r + 1)];
            if (prob.fixed_dof[static_cast<std::size_t>(r)] != 0) {
                for (int p = r_begin; p < r_end; ++p) {
                    val[static_cast<std::size_t>(p)] = 0.0;
                }
                val[static_cast<std::size_t>(diag_pos[static_cast<std::size_t>(r)])] = 1.0;
            } else {
                for (int p = r_begin; p < r_end; ++p) {
                    const int c = col_idx[static_cast<std::size_t>(p)];
                    if (prob.fixed_dof[static_cast<std::size_t>(c)] != 0) {
                        val[static_cast<std::size_t>(p)] = 0.0;
                    }
                }
            }
        }
    }

    void spmv(const std::vector<double>& x, std::vector<double>& y) const {
        y.resize(static_cast<std::size_t>(ndof));
        #pragma omp parallel for schedule(static) if (ndof >= 1024)
        for (int r = 0; r < ndof; ++r) {
            const int r_begin = row_ptr[static_cast<std::size_t>(r)];
            const int r_end = row_ptr[static_cast<std::size_t>(r + 1)];
            double s = 0.0;
            for (int p = r_begin; p < r_end; ++p) {
                s += val[static_cast<std::size_t>(p)] * x[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])];
            }
            y[static_cast<std::size_t>(r)] = s;
        }
    }

    // Symmetric Gauss-Seidel (SSOR) preconditioner: solves M * z = r
    void apply_ssor(const std::vector<double>& r, std::vector<double>& z, double omega = 1.15) const {
        z.assign(static_cast<std::size_t>(ndof), 0.0);
        // Forward sweep: (D/w + L) * y = r
        for (int i = 0; i < ndof; ++i) {
            const int r_begin = row_ptr[static_cast<std::size_t>(i)];
            const int dpos = diag_pos[static_cast<std::size_t>(i)];
            double sum = r[static_cast<std::size_t>(i)];
            for (int p = r_begin; p < dpos; ++p) {
                sum -= val[static_cast<std::size_t>(p)] * z[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])];
            }
            z[static_cast<std::size_t>(i)] = omega * sum / val[static_cast<std::size_t>(dpos)];
        }
        // Scale by (2 - w)/w * D (symmetric factor; constant (2-w)/w is absorbed by CG)
        for (int i = 0; i < ndof; ++i) {
            z[static_cast<std::size_t>(i)] *= val[static_cast<std::size_t>(diag_pos[static_cast<std::size_t>(i)])];
        }
        // Backward sweep: (D/w + U) * z = D * y
        for (int i = ndof - 1; i >= 0; --i) {
            const int dpos = diag_pos[static_cast<std::size_t>(i)];
            const int r_end = row_ptr[static_cast<std::size_t>(i + 1)];
            double sum = z[static_cast<std::size_t>(i)];
            for (int p = dpos + 1; p < r_end; ++p) {
                sum -= val[static_cast<std::size_t>(p)] * z[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])];
            }
            z[static_cast<std::size_t>(i)] = omega * sum / val[static_cast<std::size_t>(dpos)];
        }
    }
};

// SSOR-Preconditioned Conjugate Gradient solving K * u = f to ||Ku - f||_inf < tol
inline int solve_elasticity_pcg(
    const ElasticityCSR& K,
    const oracle::ElasticityProblem& prob,
    std::vector<double>& u,
    double tol = 1e-11,
    int max_iters = 5000) {
    const std::size_t n = static_cast<std::size_t>(K.ndof);
    if (u.size() != n) {
        u.assign(n, 0.0);
    }
    std::vector<double> rhs(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        if (prob.fixed_dof[i] != 0) {
            u[i] = 0.0;
            rhs[i] = 0.0;
        } else {
            rhs[i] = prob.f[i];
        }
    }

    std::vector<double> Ku(n, 0.0);
    std::vector<double> r(n, 0.0);
    std::vector<double> z(n, 0.0);
    std::vector<double> p(n, 0.0);
    std::vector<double> Ap(n, 0.0);

    K.spmv(u, Ku);
    double r_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        r[i] = rhs[i] - Ku[i];
        r_inf = std::max(r_inf, std::abs(r[i]));
    }
    if (r_inf < tol) {
        return 0;
    }

    K.apply_ssor(r, z);
    p = z;
    double rz = 0.0;
    for (std::size_t i = 0; i < n; ++i) rz += r[i] * z[i];

    int it = 0;
    for (it = 1; it <= max_iters; ++it) {
        K.spmv(p, Ap);
        double pAp = 0.0;
        for (std::size_t i = 0; i < n; ++i) pAp += p[i] * Ap[i];
        if (pAp <= 1e-30) break;

        const double alpha = rz / pAp;
        r_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            u[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            r_inf = std::max(r_inf, std::abs(r[i]));
        }

        if (r_inf < tol) {
            // Verify true residual ||K*u - rhs||_inf to guard against CG drift
            K.spmv(u, Ku);
            double true_inf = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                r[i] = rhs[i] - Ku[i];
                true_inf = std::max(true_inf, std::abs(r[i]));
            }
            if (true_inf < tol) {
                break;
            }
            // Restart CG cleanly with exact residual
            K.apply_ssor(r, z);
            p = z;
            rz = 0.0;
            for (std::size_t i = 0; i < n; ++i) rz += r[i] * z[i];
            continue;
        }

        K.apply_ssor(r, z);
        double rz_new = 0.0;
        for (std::size_t i = 0; i < n; ++i) rz_new += r[i] * z[i];
        const double beta = rz_new / std::max(rz, 1e-30);
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }

    for (std::size_t i = 0; i < n; ++i) {
        if (prob.fixed_dof[i] != 0) u[i] = 0.0;
    }
    return it;
}

} // namespace detail

inline StructuralTopoOptResult run_mbb_structural_topo_opt(
    int nelx = 60,
    int nely = 20,
    double vol_frac = 0.50,
    int max_iters = 70,
    double r_min = 1.8) {
    const auto t0 = std::chrono::steady_clock::now();

    const oracle::ElasticityProblem prob = oracle::make_mbb_beam(nelx, nely, vol_frac);
    const auto KE = oracle::q4_unit_stiffness(prob.nu);
    const std::size_t nelem = static_cast<std::size_t>(prob.nelem());
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    constexpr double rho_min = 1e-3;

    detail::ElasticityCSR K{};
    K.build_pattern(prob);

    std::vector<double> rho(nelem, vol_frac);
    std::vector<double> u(ndof, 0.0);

    // Solve uniform baseline
    K.assemble(prob, rho, KE);
    detail::solve_elasticity_pcg(K, prob, u, 1e-12, 5000);
    const auto init_ver = oracle::verify_elasticity_fem(prob, rho, u);

    auto compute_dc = [&](const std::vector<double>& r_vec, const std::vector<double>& u_vec) {
        std::vector<double> dc(nelem, 0.0);
        for (int ey = 0; ey < nely; ++ey) {
            for (int ex = 0; ex < nelx; ++ex) {
                const int eid = prob.elem_id(ex, ey);
                const auto dofs = prob.elem_dofs(ex, ey);
                double ueKu = 0.0;
                for (int a = 0; a < 8; ++a) {
                    double s = 0.0;
                    for (int b = 0; b < 8; ++b) {
                        s += KE[a][b] * u_vec[static_cast<std::size_t>(dofs[b])];
                    }
                    ueKu += u_vec[static_cast<std::size_t>(dofs[a])] * s;
                }
                const double re = r_vec[static_cast<std::size_t>(eid)];
                dc[static_cast<std::size_t>(eid)] =
                    -prob.penal * (prob.E0 - prob.Emin) * std::pow(re, prob.penal - 1.0) * ueKu;
            }
        }
        return dc;
    };

    // Finite-difference sensitivity verification against frozen oracle
    const auto init_dc = compute_dc(rho, u);
    std::vector<std::size_t> fd_samples = {
        static_cast<std::size_t>(prob.elem_id(0, nely - 1)),
        static_cast<std::size_t>(prob.elem_id(nelx / 3, nely / 2)),
        static_cast<std::size_t>(prob.elem_id(nelx / 2, 0)),
        static_cast<std::size_t>(prob.elem_id(nelx - 1, 0)),
    };
    auto eval_elast_C = [&](const std::vector<double>& r_vec) {
        K.assemble(prob, r_vec, KE);
        std::vector<double> u_loc = u;
        detail::solve_elasticity_pcg(K, prob, u_loc, 1e-13, 5000);
        double c = 0.0;
        for (std::size_t i = 0; i < ndof; ++i) c += prob.f[i] * u_loc[i];
        return c;
    };
    const auto fd_check =
        oracle::verify_adjoint_sensitivity_fd(rho, init_dc, fd_samples, eval_elast_C, 1e-5, 1e-5);

    // Precompute mesh-independent sensitivity filter taps
    const int ir = static_cast<int>(std::ceil(r_min));
    struct FilterTap {
        int dx;
        int dy;
        double w;
    };
    std::vector<FilterTap> taps;
    for (int dy = -ir; dy <= ir; ++dy) {
        for (int dx = -ir; dx <= ir; ++dx) {
            const double dist = std::sqrt(static_cast<double>(dx * dx + dy * dy));
            if (dist < r_min) {
                taps.push_back({dx, dy, r_min - dist});
            }
        }
    }

    std::vector<double> dc_filt(nelem, 0.0);
    std::vector<double> rho_new(nelem, vol_frac);
    int iters_done = 0;

    for (int iter = 1; iter <= max_iters; ++iter) {
        iters_done = iter;
        K.assemble(prob, rho, KE);
        detail::solve_elasticity_pcg(K, prob, u, 1e-11, 5000);

        const auto dc = compute_dc(rho, u);

        // Sigmund sensitivity filter (suppresses checkerboard instabilities)
        for (int ey = 0; ey < nely; ++ey) {
            for (int ex = 0; ex < nelx; ++ex) {
                const std::size_t eid = static_cast<std::size_t>(prob.elem_id(ex, ey));
                double sum_num = 0.0;
                double sum_den = 0.0;
                for (const auto& tap : taps) {
                    const int nx_e = ex + tap.dx;
                    const int ny_e = ey + tap.dy;
                    if (nx_e >= 0 && nx_e < nelx && ny_e >= 0 && ny_e < nely) {
                        const std::size_t nid = static_cast<std::size_t>(prob.elem_id(nx_e, ny_e));
                        sum_num += tap.w * rho[nid] * dc[nid];
                        sum_den += tap.w;
                    }
                }
                dc_filt[eid] = sum_num / (std::max(rho[eid], 1e-6) * std::max(sum_den, 1e-12));
            }
        }

        // Optimality Criteria (OC) update
        double l1 = 0.0;
        double l2 = 1e9;
        const double move = 0.2;
        while ((l2 - l1) / (l1 + l2 + 1e-30) > 1e-5) {
            const double lmid = 0.5 * (l1 + l2);
            double vol_sum = 0.0;
            for (std::size_t e = 0; e < nelem; ++e) {
                const double sens = std::max(0.0, -dc_filt[e]);
                const double be = std::sqrt(sens / std::max(lmid, 1e-30));
                const double cand = std::clamp(
                    rho[e] * be,
                    std::max(rho_min, rho[e] - move),
                    std::min(1.0, rho[e] + move));
                rho_new[e] = cand;
                vol_sum += cand;
            }
            if (vol_sum / static_cast<double>(nelem) > vol_frac) {
                l1 = lmid;
            } else {
                l2 = lmid;
            }
        }

        double max_change = 0.0;
        for (std::size_t e = 0; e < nelem; ++e) {
            max_change = std::max(max_change, std::abs(rho_new[e] - rho[e]));
        }
        rho.swap(rho_new);
        if (max_change < 1e-3 && iter >= 20) {
            break;
        }
    }

    // Final exact FEM solve & frozen oracle check
    K.assemble(prob, rho, KE);
    detail::solve_elasticity_pcg(K, prob, u, 1e-12, 8000);
    const auto final_ver = oracle::verify_elasticity_fem(prob, rho, u);

    // Manufacturability diagnostics: grayness, checkerboard index, 45-deg overhang check
    double gray_sum = 0.0;
    for (double re : rho) gray_sum += 4.0 * re * (1.0 - re);
    const double grayness = gray_sum / static_cast<double>(nelem);

    double cb_sum = 0.0;
    int cb_cnt = 0;
    for (int ey = 0; ey + 1 < nely; ++ey) {
        for (int ex = 0; ex + 1 < nelx; ++ex) {
            const double r00 = rho[static_cast<std::size_t>(prob.elem_id(ex, ey))];
            const double r10 = rho[static_cast<std::size_t>(prob.elem_id(ex + 1, ey))];
            const double r01 = rho[static_cast<std::size_t>(prob.elem_id(ex, ey + 1))];
            const double r11 = rho[static_cast<std::size_t>(prob.elem_id(ex + 1, ey + 1))];
            const double pat = 0.25 * std::abs((r00 + r11) - (r10 + r01));
            cb_sum += pat;
            ++cb_cnt;
        }
    }
    const double checkerboard = (cb_cnt > 0) ? (cb_sum / static_cast<double>(cb_cnt)) : 0.0;

    int solid_cnt = 0;
    int overhang_ok_cnt = 0;
    for (int ey = 0; ey < nely; ++ey) {
        for (int ex = 0; ex < nelx; ++ex) {
            if (rho[static_cast<std::size_t>(prob.elem_id(ex, ey))] >= 0.5) {
                ++solid_cnt;
                if (ey == 0) {
                    ++overhang_ok_cnt;
                } else {
                    bool supported = false;
                    for (int dx = -1; dx <= 1; ++dx) {
                        const int sx = ex + dx;
                        if (sx >= 0 && sx < nelx &&
                            rho[static_cast<std::size_t>(prob.elem_id(sx, ey - 1))] >= 0.5) {
                            supported = true;
                            break;
                        }
                    }
                    if (supported) ++overhang_ok_cnt;
                }
            }
        }
    }
    const double overhang_pct =
        (solid_cnt > 0) ? (100.0 * static_cast<double>(overhang_ok_cnt) / static_cast<double>(solid_cnt)) : 100.0;

    const auto t1 = std::chrono::steady_clock::now();

    StructuralTopoOptResult res{};
    res.nelx = nelx;
    res.nely = nely;
    res.iterations = iters_done;
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.target_vol_frac = vol_frac;
    res.final_vol_frac = final_ver.volume_fraction;
    res.initial_compliance = init_ver.compliance;
    res.final_compliance = final_ver.compliance;
    res.compliance_reduction_pct =
        100.0 * (init_ver.compliance - final_ver.compliance) / std::max(init_ver.compliance, 1e-30);
    res.initial_max_von_mises = init_ver.max_von_mises;
    res.final_max_von_mises = final_ver.max_von_mises;
    res.grayness_index = grayness;
    res.checkerboard_index = checkerboard;
    res.overhang_45deg_ok_pct = overhang_pct;
    res.oracle_check = final_ver;
    res.fd_sensitivity_check = fd_check;
    res.rho = std::move(rho);
    res.u = std::move(u);
    return res;
}

} // namespace northstar::solvers
