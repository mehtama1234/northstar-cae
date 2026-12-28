#pragma once

#include "v1_avx2_rb_sor.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

namespace detail {

inline std::vector<double> dense_solve_small(std::vector<std::vector<double>> A, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        double maxv = std::abs(A[k][k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(A[i][k]) > maxv) {
                maxv = std::abs(A[i][k]);
                piv = i;
            }
        }
        if (piv != k) {
            std::swap(A[k], A[piv]);
            std::swap(b[k], b[piv]);
        }
        const double diag = A[k][k];
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = A[i][k] / diag;
            A[i][k] = 0.0;
            for (std::size_t j = k + 1; j < n; ++j) {
                A[i][j] -= factor * A[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    std::vector<double> x(n, 0.0);
    for (std::size_t ii = n; ii-- > 0;) {
        double s = b[ii];
        for (std::size_t j = ii + 1; j < n; ++j) {
            s -= A[ii][j] * x[j];
        }
        x[ii] = s / A[ii][ii];
    }
    return x;
}

// Variational full-weighting restriction R = P^T (strictly conserves integrated FVM flux)
inline void restrict_full_weighting_pt(
    const std::vector<double>& fine,
    int nxf,
    int nyf,
    std::vector<double>& coarse,
    int nxc,
    int nyc,
    bool use_omp) {
    coarse.assign(static_cast<std::size_t>(nxc) * static_cast<std::size_t>(nyc), 0.0);

    #pragma omp parallel for schedule(static) if (use_omp && nyc >= 200)
    for (int jc = 0; jc < nyc; ++jc) {
        const int jf = 2 * jc;
        for (int ic = 0; ic < nxc; ++ic) {
            const int ifx = 2 * ic;
            double sum = fine[static_cast<std::size_t>(jf) * static_cast<std::size_t>(nxf) +
                              static_cast<std::size_t>(ifx)];
            if (ifx > 0) {
                sum += 0.5 * fine[static_cast<std::size_t>(jf) * static_cast<std::size_t>(nxf) +
                                  static_cast<std::size_t>(ifx - 1)];
            }
            if (ifx + 1 < nxf) {
                sum += 0.5 * fine[static_cast<std::size_t>(jf) * static_cast<std::size_t>(nxf) +
                                  static_cast<std::size_t>(ifx + 1)];
            }
            if (jf > 0) {
                const std::size_t row_s = static_cast<std::size_t>(jf - 1) * static_cast<std::size_t>(nxf);
                sum += 0.5 * fine[row_s + static_cast<std::size_t>(ifx)];
                if (ifx > 0) sum += 0.25 * fine[row_s + static_cast<std::size_t>(ifx - 1)];
                if (ifx + 1 < nxf) sum += 0.25 * fine[row_s + static_cast<std::size_t>(ifx + 1)];
            }
            if (jf + 1 < nyf) {
                const std::size_t row_n = static_cast<std::size_t>(jf + 1) * static_cast<std::size_t>(nxf);
                sum += 0.5 * fine[row_n + static_cast<std::size_t>(ifx)];
                if (ifx > 0) sum += 0.25 * fine[row_n + static_cast<std::size_t>(ifx - 1)];
                if (ifx + 1 < nxf) sum += 0.25 * fine[row_n + static_cast<std::size_t>(ifx + 1)];
            }
            coarse[static_cast<std::size_t>(jc) * static_cast<std::size_t>(nxc) +
                   static_cast<std::size_t>(ic)] = sum;
        }
    }
}

// Bilinear prolongation P: add (or assign) coarse grid correction into fine RedBlackGrid
inline void prolongate_add_to_rb(
    const std::vector<double>& coarse,
    int nxc,
    int nyc,
    RedBlackGrid& fine_rb,
    bool overwrite,
    bool use_omp) {
    const int nyf = fine_rb.ny;

    #pragma omp parallel for schedule(static) if (use_omp && nyf >= 200)
    for (int jf = 0; jf < nyf; ++jf) {
        const int jc = jf / 2;
        const bool y_odd = (jf & 1) != 0;
        const int jc1 = std::min(jc + 1, nyc - 1);
        const std::size_t row0 = static_cast<std::size_t>(jc) * static_cast<std::size_t>(nxc);
        const std::size_t row1 = static_cast<std::size_t>(jc1) * static_cast<std::size_t>(nxc);

        for (int c = 0; c < 2; ++c) {
            const int start = (jf ^ c) & 1;
            const int cnt = fine_rb.row_count(jf, c);
            double* __restrict__ tc = fine_rb.T[c].data();
            const std::size_t base = fine_rb.slot(jf, 0);

            for (int k = 0; k < cnt; ++k) {
                const int ifx = start + 2 * k;
                const int ic = ifx / 2;
                const bool x_odd = (ifx & 1) != 0;
                const int ic1 = std::min(ic + 1, nxc - 1);

                double val = 0.0;
                if (!x_odd && !y_odd) {
                    val = coarse[row0 + static_cast<std::size_t>(ic)];
                } else if (x_odd && !y_odd) {
                    val = 0.5 * (coarse[row0 + static_cast<std::size_t>(ic)] +
                                 coarse[row0 + static_cast<std::size_t>(ic1)]);
                } else if (!x_odd && y_odd) {
                    val = 0.5 * (coarse[row0 + static_cast<std::size_t>(ic)] +
                                 coarse[row1 + static_cast<std::size_t>(ic)]);
                } else {
                    val = 0.25 * (coarse[row0 + static_cast<std::size_t>(ic)] +
                                  coarse[row0 + static_cast<std::size_t>(ic1)] +
                                  coarse[row1 + static_cast<std::size_t>(ic)] +
                                  coarse[row1 + static_cast<std::size_t>(ic1)]);
                }

                if (overwrite) {
                    tc[base + static_cast<std::size_t>(k)] = val;
                } else {
                    tc[base + static_cast<std::size_t>(k)] += val;
                }
            }
        }
    }
}

inline oracle::ThermalProblem coarsen_problem(const oracle::ThermalProblem& fine) {
    oracle::ThermalProblem coarse{};
    coarse.nx = (fine.nx + 1) / 2;
    coarse.ny = (fine.ny + 1) / 2;
    coarse.Lx = fine.Lx;
    coarse.Ly = fine.Ly;
    coarse.thickness = fine.thickness;
    coarse.T_coolant = fine.T_coolant;

    const std::size_t nc = static_cast<std::size_t>(coarse.nx) * static_cast<std::size_t>(coarse.ny);
    coarse.k.assign(nc, 0.0);
    coarse.h_conv.assign(nc, 0.0);
    coarse.q_gpu.assign(nc, 0.0);

    // Full-weighting average of k and h_conv to preserve effective coarse conductance
    for (int jc = 0; jc < coarse.ny; ++jc) {
        const int jf = 2 * jc;
        for (int ic = 0; ic < coarse.nx; ++ic) {
            const int ifx = 2 * ic;
            double wsum = 0.0;
            double ksum = 0.0;
            double hsum = 0.0;

            auto accum = [&](int i, int j, double w) {
                if (i >= 0 && i < fine.nx && j >= 0 && j < fine.ny) {
                    const std::size_t fid = fine.idx(i, j);
                    wsum += w;
                    ksum += w * fine.k[fid];
                    hsum += w * fine.h_conv[fid];
                }
            };
            accum(ifx, jf, 1.0);
            accum(ifx - 1, jf, 0.5);
            accum(ifx + 1, jf, 0.5);
            accum(ifx, jf - 1, 0.5);
            accum(ifx, jf + 1, 0.5);
            accum(ifx - 1, jf - 1, 0.25);
            accum(ifx + 1, jf - 1, 0.25);
            accum(ifx - 1, jf + 1, 0.25);
            accum(ifx + 1, jf + 1, 0.25);

            const std::size_t cid = coarse.idx(ic, jc);
            coarse.k[cid] = ksum / wsum;
            coarse.h_conv[cid] = hsum / wsum;
        }
    }
    return coarse;
}

} // namespace detail

struct MultigridHierarchy {
    struct Level {
        int nx = 0;
        int ny = 0;
        RedBlackGrid rb;
        std::vector<double> r_flat;
        std::vector<double> u_flat;
    };

    std::vector<Level> levels;
    std::vector<std::vector<double>> coarse_A; // exact dense matrix for coarsest level

    void build(const oracle::ThermalProblem& finest) {
        levels.clear();
        oracle::ThermalProblem cur = finest;

        while (true) {
            Level lvl{};
            lvl.nx = cur.nx;
            lvl.ny = cur.ny;
            const ThermalStencil st = ThermalStencil::build(cur);
            lvl.rb.init_from_stencil(st);
            const std::size_t n = static_cast<std::size_t>(cur.nx) * static_cast<std::size_t>(cur.ny);
            lvl.r_flat.resize(n);
            lvl.u_flat.resize(n);
            levels.push_back(std::move(lvl));

            if ((cur.nx - 1) % 2 != 0 || (cur.ny - 1) % 2 != 0 || cur.nx <= 5 || cur.ny <= 5) {
                // Build exact dense matrix for coarsest grid
                const ThermalStencil cst = ThermalStencil::build(cur);
                coarse_A.assign(n, std::vector<double>(n, 0.0));
                for (int j = 0; j < cur.ny; ++j) {
                    for (int i = 0; i < cur.nx; ++i) {
                        const std::size_t id = cur.idx(i, j);
                        coarse_A[id][id] = cst.aP[id];
                        if (i > 0) coarse_A[id][id - 1] = -cst.aW[id];
                        if (i + 1 < cur.nx) coarse_A[id][id + 1] = -cst.aE[id];
                        if (j > 0) coarse_A[id][id - static_cast<std::size_t>(cur.nx)] = -cst.aS[id];
                        if (j + 1 < cur.ny) coarse_A[id][id + static_cast<std::size_t>(cur.nx)] = -cst.aN[id];
                    }
                }
                break;
            }
            cur = detail::coarsen_problem(cur);
        }
    }

    void solve_coarsest(std::size_t lvl_idx) {
        auto& lvl = levels[lvl_idx];
        const std::size_t n = static_cast<std::size_t>(lvl.nx) * static_cast<std::size_t>(lvl.ny);
        std::vector<double> rhs_flat(n, 0.0);
        for (int j = 0; j < lvl.ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(lvl.nx);
            for (int c = 0; c < 2; ++c) {
                const int start = (j ^ c) & 1;
                const int cnt = lvl.rb.row_count(j, c);
                for (int k = 0; k < cnt; ++k) {
                    const int i = start + 2 * k;
                    rhs_flat[row + static_cast<std::size_t>(i)] = lvl.rb.rhs[c][lvl.rb.slot(j, k)];
                }
            }
        }
        lvl.u_flat = detail::dense_solve_small(coarse_A, std::move(rhs_flat));
        lvl.rb.load_T(lvl.u_flat);
    }

    void v_cycle(std::size_t lvl_idx, int nu1, int nu2, bool use_omp) {
        if (lvl_idx + 1 == levels.size()) {
            solve_coarsest(lvl_idx);
            return;
        }
        auto& fine = levels[lvl_idx];
        auto& coarse = levels[lvl_idx + 1];

        // Pre-smoothing: AVX2+FMA Red-Black Gauss-Seidel
        for (int s = 0; s < nu1; ++s) {
            fine.rb.rb_sweep(1.0, use_omp);
        }

        // Compute residual r = rhs - A*T and restrict via variational P^T
        fine.rb.compute_residual_flat(fine.r_flat, use_omp);
        detail::restrict_full_weighting_pt(
            fine.r_flat, fine.nx, fine.ny, coarse.r_flat, coarse.nx, coarse.ny, use_omp);

        // Coarse grid error equation: A_c * e_c = R * r_f
        coarse.rb.load_rhs(coarse.r_flat);
        coarse.rb.zero_T();
        v_cycle(lvl_idx + 1, nu1, nu2, use_omp);

        // Prolongate correction e_c and add to fine solution
        coarse.rb.store_T(coarse.u_flat);
        detail::prolongate_add_to_rb(coarse.u_flat, coarse.nx, coarse.ny, fine.rb, false, use_omp);

        // Post-smoothing: AVX2+FMA Red-Black Gauss-Seidel
        for (int s = 0; s < nu2; ++s) {
            fine.rb.rb_sweep(1.0, use_omp);
        }
    }

    // Full Multigrid (FMG) nested iteration for an accurate initial guess
    void fmg_init(int nu1, int nu2, bool use_omp) {
        if (levels.size() <= 1) {
            solve_coarsest(0);
            return;
        }
        // Restrict finest RHS all the way down to coarsest level
        {
            auto& f0 = levels[0];
            f0.u_flat.resize(static_cast<std::size_t>(f0.nx) * static_cast<std::size_t>(f0.ny));
            for (int j = 0; j < f0.ny; ++j) {
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(f0.nx);
                for (int c = 0; c < 2; ++c) {
                    const int start = (j ^ c) & 1;
                    const int cnt = f0.rb.row_count(j, c);
                    for (int k = 0; k < cnt; ++k) {
                        const int i = start + 2 * k;
                        f0.u_flat[row + static_cast<std::size_t>(i)] = f0.rb.rhs[c][f0.rb.slot(j, k)];
                    }
                }
            }
        }
        std::vector<std::vector<double>> fmg_rhs(levels.size());
        fmg_rhs[0] = levels[0].u_flat;
        for (std::size_t l = 0; l + 1 < levels.size(); ++l) {
            detail::restrict_full_weighting_pt(
                fmg_rhs[l], levels[l].nx, levels[l].ny,
                fmg_rhs[l + 1], levels[l + 1].nx, levels[l + 1].ny, use_omp);
        }

        // Exact solve on coarsest level
        const std::size_t coarsest = levels.size() - 1;
        levels[coarsest].rb.load_rhs(fmg_rhs[coarsest]);
        solve_coarsest(coarsest);

        // Ascend from coarsest to finest with 1 V-cycle per level
        for (std::size_t l = coarsest; l-- > 0;) {
            levels[l + 1].rb.store_T(levels[l + 1].u_flat);
            levels[l].rb.load_rhs(fmg_rhs[l]);
            detail::prolongate_add_to_rb(
                levels[l + 1].u_flat, levels[l + 1].nx, levels[l + 1].ny, levels[l].rb, true, use_omp);
            v_cycle(l, nu1, nu2, use_omp);
        }
    }
};

// v2: AVX2+FMA+OpenMP Full Geometric Multigrid (FMG + V-cycles)
inline ThermalSolveStats solve_v2_avx2_multigrid(
    const oracle::ThermalProblem& prob,
    std::vector<double>& T,
    double tol = 1e-12,
    int max_vcycles = 60,
    bool use_omp = true) {
    const auto t0 = std::chrono::steady_clock::now();

    MultigridHierarchy mg{};
    mg.build(prob);

    constexpr int nu1 = 2;
    constexpr int nu2 = 2;

    mg.fmg_init(nu1, nu2, use_omp);

    double q_in_scale = 0.0;
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            q_in_scale += std::abs(prob.q_gpu[prob.idx(i, j)] * prob.dA(i, j));
        }
    }
    const double flux_tol = 5e-12 * std::max(q_in_scale, 1.0);

    ThermalSolveStats stats{};
    auto [r_inf, flux_err] = mg.levels[0].rb.residual_stats(use_omp);
    stats.iterations = 1;
    stats.final_residual_inf = r_inf;

    if (r_inf < tol && flux_err < flux_tol) {
        stats.converged = true;
    } else {
        for (int cyc = 2; cyc <= max_vcycles; ++cyc) {
            mg.v_cycle(0, nu1, nu2, use_omp);
            std::tie(r_inf, flux_err) = mg.levels[0].rb.residual_stats(use_omp);
            stats.iterations = cyc;
            stats.final_residual_inf = r_inf;
            if (r_inf < tol && flux_err < flux_tol) {
                stats.converged = true;
                break;
            }
        }
    }

    mg.levels[0].rb.store_T(T);
    const auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

} // namespace northstar::solvers
