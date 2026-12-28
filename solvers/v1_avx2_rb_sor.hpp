#pragma once

#include "v0_scalar_sor.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

// Contiguous Red-Black split storage with 1-cell ghost halo on all 4 sides
// Enables branchless 4-wide FP64 AVX2+FMA inner loops and OpenMP row parallelism.
struct RedBlackGrid {
    int nx = 0;
    int ny = 0;
    int half_stride = 0;
    int row_stride = 0; // padded stride per row in each color array

    // color 0 = Red ((i+j)&1 == 0), color 1 = Black ((i+j)&1 == 1)
    std::vector<double> T[2];
    std::vector<double> aW[2];
    std::vector<double> aE[2];
    std::vector<double> aS[2];
    std::vector<double> aN[2];
    std::vector<double> aP[2];
    std::vector<double> inv_aP[2];
    std::vector<double> rhs[2];

    [[nodiscard]] inline int row_count(int j, int color) const noexcept {
        const int start = (j ^ color) & 1;
        return (nx - start + 1) / 2;
    }

    [[nodiscard]] inline std::size_t slot(int j, int k) const noexcept {
        return static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(row_stride) +
               static_cast<std::size_t>(k + 1);
    }

    void init_from_stencil(const ThermalStencil& st) {
        nx = st.nx;
        ny = st.ny;
        half_stride = (nx + 1) / 2;
        // +2 for left/right ghost cells, rounded up to multiple of 4 for clean alignment
        row_stride = ((half_stride + 2 + 3) / 4) * 4;
        const std::size_t total = static_cast<std::size_t>(ny + 2) * static_cast<std::size_t>(row_stride);

        for (int c = 0; c < 2; ++c) {
            T[c].assign(total, 0.0);
            aW[c].assign(total, 0.0);
            aE[c].assign(total, 0.0);
            aS[c].assign(total, 0.0);
            aN[c].assign(total, 0.0);
            aP[c].assign(total, 1.0);
            inv_aP[c].assign(total, 0.0);
            rhs[c].assign(total, 0.0);
        }

        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int c = 0; c < 2; ++c) {
                const int start = (j ^ c) & 1;
                const int cnt = row_count(j, c);
                for (int k = 0; k < cnt; ++k) {
                    const int i = start + 2 * k;
                    const std::size_t src = row + static_cast<std::size_t>(i);
                    const std::size_t dst = slot(j, k);
                    aW[c][dst] = st.aW[src];
                    aE[c][dst] = st.aE[src];
                    aS[c][dst] = st.aS[src];
                    aN[c][dst] = st.aN[src];
                    aP[c][dst] = st.aP[src];
                    inv_aP[c][dst] = st.inv_aP[src];
                    rhs[c][dst] = st.rhs[src];
                }
            }
        }
    }

    void load_T(const std::vector<double>& T_flat) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int c = 0; c < 2; ++c) {
                const int start = (j ^ c) & 1;
                const int cnt = row_count(j, c);
                for (int k = 0; k < cnt; ++k) {
                    const int i = start + 2 * k;
                    T[c][slot(j, k)] = T_flat[row + static_cast<std::size_t>(i)];
                }
            }
        }
    }

    void store_T(std::vector<double>& T_flat) const {
        T_flat.resize(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int c = 0; c < 2; ++c) {
                const int start = (j ^ c) & 1;
                const int cnt = row_count(j, c);
                for (int k = 0; k < cnt; ++k) {
                    const int i = start + 2 * k;
                    T_flat[row + static_cast<std::size_t>(i)] = T[c][slot(j, k)];
                }
            }
        }
    }

    void load_rhs(const std::vector<double>& rhs_flat) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int c = 0; c < 2; ++c) {
                const int start = (j ^ c) & 1;
                const int cnt = row_count(j, c);
                for (int k = 0; k < cnt; ++k) {
                    const int i = start + 2 * k;
                    rhs[c][slot(j, k)] = rhs_flat[row + static_cast<std::size_t>(i)];
                }
            }
        }
    }

    void zero_T() {
        std::fill(T[0].begin(), T[0].end(), 0.0);
        std::fill(T[1].begin(), T[1].end(), 0.0);
    }

    // One Red-Black SOR sweep (omega == 1.0 gives exact Red-Black Gauss-Seidel)
    void sweep_color(int c, double omega, bool use_omp) {
        const int oc = 1 - c;
        const double one_m_omega = 1.0 - omega;
        const bool is_gs = (std::abs(omega - 1.0) < 1e-15);

        double* __restrict__ tc = T[c].data();
        const double* __restrict__ toc = T[oc].data();
        const double* __restrict__ pW = aW[c].data();
        const double* __restrict__ pE = aE[c].data();
        const double* __restrict__ pS = aS[c].data();
        const double* __restrict__ pN = aN[c].data();
        const double* __restrict__ pInv = inv_aP[c].data();
        const double* __restrict__ pRhs = rhs[c].data();

        const int rs = row_stride;

        #pragma omp parallel for schedule(static) if (use_omp && ny >= 200)
        for (int j = 0; j < ny; ++j) {
            const int start = (j ^ c) & 1;
            const int cnt = (nx - start + 1) / 2;
            const std::size_t base = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(rs) + 1;
            const std::size_t w_base = base - 1 + static_cast<std::size_t>(start);
            const std::size_t e_base = base + static_cast<std::size_t>(start);
            const std::size_t s_base = base - static_cast<std::size_t>(rs);
            const std::size_t n_base = base + static_cast<std::size_t>(rs);

            int k = 0;
#if defined(__AVX2__)
            const __m256d v_omega = _mm256_set1_pd(omega);
            const __m256d v_1mo = _mm256_set1_pd(one_m_omega);
            for (; k + 4 <= cnt; k += 4) {
                const std::size_t idx = base + static_cast<std::size_t>(k);
                __m256d acc = _mm256_loadu_pd(pRhs + idx);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(pW + idx), _mm256_loadu_pd(toc + w_base + k), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(pE + idx), _mm256_loadu_pd(toc + e_base + k), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(pS + idx), _mm256_loadu_pd(toc + s_base + k), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(pN + idx), _mm256_loadu_pd(toc + n_base + k), acc);
                __m256d t_gs = _mm256_mul_pd(acc, _mm256_loadu_pd(pInv + idx));
                if (is_gs) {
                    _mm256_storeu_pd(tc + idx, t_gs);
                } else {
                    __m256d t_old = _mm256_loadu_pd(tc + idx);
                    __m256d t_new = _mm256_fmadd_pd(v_omega, t_gs, _mm256_mul_pd(v_1mo, t_old));
                    _mm256_storeu_pd(tc + idx, t_new);
                }
            }
#endif
            for (; k < cnt; ++k) {
                const std::size_t idx = base + static_cast<std::size_t>(k);
                double acc = pRhs[idx];
                acc += pW[idx] * toc[w_base + static_cast<std::size_t>(k)];
                acc += pE[idx] * toc[e_base + static_cast<std::size_t>(k)];
                acc += pS[idx] * toc[s_base + static_cast<std::size_t>(k)];
                acc += pN[idx] * toc[n_base + static_cast<std::size_t>(k)];
                const double t_gs = acc * pInv[idx];
                tc[idx] = is_gs ? t_gs : (one_m_omega * tc[idx] + omega * t_gs);
            }
        }
    }

    void rb_sweep(double omega, bool use_omp = true) {
        sweep_color(0, omega, use_omp);
        sweep_color(1, omega, use_omp);
    }

    // Compute exact infinity norm of residual ||A*T - rhs||_inf and |sum(r)| in parallel
    [[nodiscard]] std::pair<double, double> residual_stats(bool use_omp = true) const noexcept {
        double max_r = 0.0;
        double sum_r = 0.0;
        const int rs = row_stride;

        for (int c = 0; c < 2; ++c) {
            const int oc = 1 - c;
            const double* __restrict__ tc = T[c].data();
            const double* __restrict__ toc = T[oc].data();
            const double* __restrict__ pW = aW[c].data();
            const double* __restrict__ pE = aE[c].data();
            const double* __restrict__ pS = aS[c].data();
            const double* __restrict__ pN = aN[c].data();
            const double* __restrict__ pP = aP[c].data();
            const double* __restrict__ pRhs = rhs[c].data();

            double color_max = 0.0;
            double color_sum = 0.0;
            #pragma omp parallel for reduction(max : color_max) reduction(+ : color_sum) schedule(static) if (use_omp && ny >= 200)
            for (int j = 0; j < ny; ++j) {
                const int start = (j ^ c) & 1;
                const int cnt = (nx - start + 1) / 2;
                const std::size_t base = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(rs) + 1;
                const std::size_t w_base = base - 1 + static_cast<std::size_t>(start);
                const std::size_t e_base = base + static_cast<std::size_t>(start);
                const std::size_t s_base = base - static_cast<std::size_t>(rs);
                const std::size_t n_base = base + static_cast<std::size_t>(rs);

                double row_max = 0.0;
                double row_sum = 0.0;
                for (int k = 0; k < cnt; ++k) {
                    const std::size_t idx = base + static_cast<std::size_t>(k);
                    double nb = pW[idx] * toc[w_base + static_cast<std::size_t>(k)] +
                                pE[idx] * toc[e_base + static_cast<std::size_t>(k)] +
                                pS[idx] * toc[s_base + static_cast<std::size_t>(k)] +
                                pN[idx] * toc[n_base + static_cast<std::size_t>(k)];
                    const double r = (pP[idx] * tc[idx] - nb) - pRhs[idx];
                    row_max = std::max(row_max, std::abs(r));
                    row_sum += r;
                }
                color_max = std::max(color_max, row_max);
                color_sum += row_sum;
            }
            max_r = std::max(max_r, color_max);
            sum_r += color_sum;
        }
        return {max_r, std::abs(sum_r)};
    }

    [[nodiscard]] double residual_inf(bool use_omp = true) const noexcept {
        return residual_stats(use_omp).first;
    }

    // Compute residual r = rhs - A*T into flat vector (for Multigrid restriction)
    void compute_residual_flat(std::vector<double>& r_flat, bool use_omp = true) const {
        r_flat.resize(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const int rs = row_stride;

        #pragma omp parallel for schedule(static) if (use_omp && ny >= 200)
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int c = 0; c < 2; ++c) {
                const int oc = 1 - c;
                const int start = (j ^ c) & 1;
                const int cnt = (nx - start + 1) / 2;
                const std::size_t base = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(rs) + 1;
                const std::size_t w_base = base - 1 + static_cast<std::size_t>(start);
                const std::size_t e_base = base + static_cast<std::size_t>(start);
                const std::size_t s_base = base - static_cast<std::size_t>(rs);
                const std::size_t n_base = base + static_cast<std::size_t>(rs);

                const double* __restrict__ tc = T[c].data();
                const double* __restrict__ toc = T[oc].data();
                const double* __restrict__ pW = aW[c].data();
                const double* __restrict__ pE = aE[c].data();
                const double* __restrict__ pS = aS[c].data();
                const double* __restrict__ pN = aN[c].data();
                const double* __restrict__ pP = aP[c].data();
                const double* __restrict__ pRhs = rhs[c].data();

                for (int k = 0; k < cnt; ++k) {
                    const std::size_t idx = base + static_cast<std::size_t>(k);
                    const double nb = pW[idx] * toc[w_base + static_cast<std::size_t>(k)] +
                                      pE[idx] * toc[e_base + static_cast<std::size_t>(k)] +
                                      pS[idx] * toc[s_base + static_cast<std::size_t>(k)] +
                                      pN[idx] * toc[n_base + static_cast<std::size_t>(k)];
                    const int i = start + 2 * k;
                    r_flat[row + static_cast<std::size_t>(i)] = pRhs[idx] - (pP[idx] * tc[idx] - nb);
                }
            }
        }
    }
};

// v1: AVX2+FMA vectorized Red-Black SOR + OpenMP 4-thread solver
inline ThermalSolveStats solve_v1_avx2_rb_sor(
    const oracle::ThermalProblem& prob,
    std::vector<double>& T,
    double tol = 1e-12,
    int max_iters = 50000,
    double omega_override = -1.0) {
    const auto t0 = std::chrono::steady_clock::now();
    const ThermalStencil st = ThermalStencil::build(prob);
    RedBlackGrid rb{};
    rb.init_from_stencil(st);

    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (T.size() != n) {
        T.assign(n, prob.T_coolant);
    }
    rb.load_T(T);

    const double n_eff = static_cast<double>(std::max(prob.nx, prob.ny) - 1);
    const double omega = (omega_override > 0.0)
                             ? omega_override
                             : std::min(1.982, 2.0 / (1.0 + 4.2 / n_eff));

    double q_in_scale = 0.0;
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            q_in_scale += std::abs(prob.q_gpu[prob.idx(i, j)] * prob.dA(i, j));
        }
    }
    const double flux_tol = 5e-12 * std::max(q_in_scale, 1.0);

    ThermalSolveStats stats{};
    const int check_stride = 25;
    const bool use_omp = (prob.ny >= 200);

    for (int iter = 1; iter <= max_iters; ++iter) {
        rb.rb_sweep(omega, use_omp);
        if (iter % check_stride == 0 || iter == max_iters) {
            auto [r_inf, flux_err] = rb.residual_stats(use_omp);
            if (r_inf < 2.5 * tol && flux_err < 2.5 * flux_tol) {
                rb.rb_sweep(1.0, use_omp);
                rb.rb_sweep(1.0, use_omp);
                std::tie(r_inf, flux_err) = rb.residual_stats(use_omp);
            }
            stats.iterations = iter;
            stats.final_residual_inf = r_inf;
            if (r_inf < tol && flux_err < flux_tol) {
                stats.converged = true;
                break;
            }
        }
    }

    rb.store_T(T);
    const auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

} // namespace northstar::solvers
