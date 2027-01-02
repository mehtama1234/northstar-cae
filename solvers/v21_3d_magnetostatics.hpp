#pragma once

#include "../oracle/cae_v9_oracle.hpp"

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

struct Mag3DStats {
    int iterations = 0;
    double elapsed_ms = 0.0;
    double final_rel_res = 0.0;
    double energy_J = 0.0;
    double energy_B = 0.0;
    double inductance_H = 0.0;
    double B_max_T = 0.0;
    double Bz_center_T = 0.0;
};

namespace detail_mag3d {

inline double max_abs_vec(const std::vector<double>& v) noexcept {
    double m = 0.0;
    for (double x : v) m = std::max(m, std::abs(x));
    return m;
}

inline double compute_component_max_res(
    const std::vector<double>& A,
    const std::vector<double>& J,
    int nx, int ny, int nz,
    int comp,
    double inv_hx2, double inv_hy2, double inv_hz2) noexcept {
    const int i_lo = (comp == 0) ? 0 : 1;
    const int i_hi = nx - 1;
    const int j_lo = (comp == 1) ? 0 : 1;
    const int j_hi = ny - 1;
    const int k_lo = (comp == 2) ? 0 : 1;
    const int k_hi = nz - 1;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    double max_r = 0.0;
    for (int k = k_lo; k < k_hi; ++k) {
        const std::size_t k_off = static_cast<std::size_t>(k) * s_k;
        for (int j = j_lo; j < j_hi; ++j) {
            const std::size_t row = k_off + static_cast<std::size_t>(j) * s_j;
            for (int i = i_lo; i < i_hi; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                const double c = A[id];
                const double xm = (comp == 0 && i == 0) ? c : A[id - 1];
                const double xp = (comp == 0 && i == nx - 2) ? c : A[id + 1];
                const double ym = (comp == 1 && j == 0) ? c : A[id - s_j];
                const double yp = (comp == 1 && j == ny - 2) ? c : A[id + s_j];
                const double zm = (comp == 2 && k == 0) ? c : A[id - s_k];
                const double zp = (comp == 2 && k == nz - 2) ? c : A[id + s_k];
                const double lhs = -((xm - 2.0 * c + xp) * inv_hx2 +
                                     (ym - 2.0 * c + yp) * inv_hy2 +
                                     (zm - 2.0 * c + zp) * inv_hz2);
                const double r = std::abs(lhs - northstar::oracle::kMu0 * J[id]);
                if (r > max_r) max_r = r;
            }
        }
    }
    return max_r;
}

inline int solve_component_scalar_gs(
    std::vector<double>& A,
    const std::vector<double>& J,
    int nx, int ny, int nz,
    int comp,
    double inv_hx2, double inv_hy2, double inv_hz2,
    double tol_abs,
    int max_iters) {
    const int i_lo = (comp == 0) ? 0 : 1;
    const int i_hi = nx - 1;
    const int j_lo = (comp == 1) ? 0 : 1;
    const int j_hi = ny - 1;
    const int k_lo = (comp == 2) ? 0 : 1;
    const int k_hi = nz - 1;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    const double diag_int = 2.0 * (inv_hx2 + inv_hy2 + inv_hz2);
    const double mu0 = northstar::oracle::kMu0;

    int iter = 0;
    for (; iter < max_iters; ++iter) {
        for (int k = k_lo; k < k_hi; ++k) {
            const std::size_t k_off = static_cast<std::size_t>(k) * s_k;
            const bool k_neu_lo = (comp == 2 && k == 0);
            const bool k_neu_hi = (comp == 2 && k == nz - 2);
            const double d_k = (k_neu_lo || k_neu_hi) ? inv_hz2 : 2.0 * inv_hz2;
            for (int j = j_lo; j < j_hi; ++j) {
                const std::size_t row = k_off + static_cast<std::size_t>(j) * s_j;
                const bool j_neu_lo = (comp == 1 && j == 0);
                const bool j_neu_hi = (comp == 1 && j == ny - 2);
                const double d_jk = d_k + ((j_neu_lo || j_neu_hi) ? inv_hy2 : 2.0 * inv_hy2);
                for (int i = i_lo; i < i_hi; ++i) {
                    const std::size_t id = row + static_cast<std::size_t>(i);
                    const bool i_neu_lo = (comp == 0 && i == 0);
                    const bool i_neu_hi = (comp == 0 && i == nx - 2);
                    const double diag = (i_neu_lo || i_neu_hi)
                                            ? (d_jk + inv_hx2)
                                            : ((j_neu_lo || j_neu_hi || k_neu_lo || k_neu_hi)
                                                   ? (d_jk + 2.0 * inv_hx2)
                                                   : diag_int);
                    const double sx = (i_neu_lo ? 0.0 : A[id - 1]) +
                                      (i_neu_hi ? 0.0 : A[id + 1]);
                    const double sy = (j_neu_lo ? 0.0 : A[id - s_j]) +
                                      (j_neu_hi ? 0.0 : A[id + s_j]);
                    const double sz = (k_neu_lo ? 0.0 : A[id - s_k]) +
                                      (k_neu_hi ? 0.0 : A[id + s_k]);
                    A[id] = (sx * inv_hx2 + sy * inv_hy2 + sz * inv_hz2 + mu0 * J[id]) / diag;
                }
            }
        }
        if ((iter + 1) % 16 == 0 || iter + 1 == max_iters) {
            const double r = compute_component_max_res(
                A, J, nx, ny, nz, comp, inv_hx2, inv_hy2, inv_hz2);
            if (r <= tol_abs) {
                return iter + 1;
            }
        }
    }
    return iter;
}

inline int solve_component_avx2_rbsor(
    std::vector<double>& A,
    const std::vector<double>& J,
    int nx, int ny, int nz,
    int comp,
    double inv_hx2, double inv_hy2, double inv_hz2,
    double omega,
    double tol_abs,
    int max_iters,
    bool use_inner_omp) {
    const int i_lo = (comp == 0) ? 0 : 1;
    const int i_hi = nx - 1;
    const int j_lo = (comp == 1) ? 0 : 1;
    const int j_hi = ny - 1;
    const int k_lo = (comp == 2) ? 0 : 1;
    const int k_hi = nz - 1;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    const double mu0 = northstar::oracle::kMu0;
    const double one_m_w = 1.0 - omega;

    // Precompute rhs = mu0 * J for cache-friendly AVX2 loads
    std::vector<double> rhs(J.size(), 0.0);
    for (std::size_t idx = 0; idx < J.size(); ++idx) {
        rhs[idx] = mu0 * J[idx];
    }

    int final_iter = max_iters;
    bool converged = false;

#if defined(__AVX2__)
    const __m256d v_hx2 = _mm256_set1_pd(inv_hx2);
    const __m256d v_hy2 = _mm256_set1_pd(inv_hy2);
    const __m256d v_hz2 = _mm256_set1_pd(inv_hz2);
    const __m256d v_1mw = _mm256_set1_pd(one_m_w);
#endif

    double* __restrict Ap = A.data();
    const double* __restrict Rp = rhs.data();

#pragma omp parallel if(use_inner_omp)
    {
        for (int iter = 0; iter < max_iters; ++iter) {
            if (converged) break;

            for (int color = 0; color < 2; ++color) {
#pragma omp for schedule(static)
                for (int k = k_lo; k < k_hi; ++k) {
                    const std::size_t k_off = static_cast<std::size_t>(k) * s_k;
                    const bool k_neu_lo = (comp == 2 && k == 0);
                    const bool k_neu_hi = (comp == 2 && k == nz - 2);
                    const double d_k = (k_neu_lo || k_neu_hi) ? inv_hz2 : 2.0 * inv_hz2;

                    for (int j = j_lo; j < j_hi; ++j) {
                        const std::size_t row = k_off + static_cast<std::size_t>(j) * s_j;
                        const bool j_neu_lo = (comp == 1 && j == 0);
                        const bool j_neu_hi = (comp == 1 && j == ny - 2);
                        const double d_jk =
                            d_k + ((j_neu_lo || j_neu_hi) ? inv_hy2 : 2.0 * inv_hy2);
                        const double w_inv_diag = omega / (d_jk + 2.0 * inv_hx2);

                        // Handle Neumann x-boundary i = 0 for comp == 0 separately
                        int i = i_lo;
                        if (comp == 0 && i == 0) {
                            if (((0 + j + k) & 1) == color) {
                                const std::size_t id = row;
                                const double diag0 = d_jk + inv_hx2;
                                const double sy = (j_neu_lo ? 0.0 : Ap[id - s_j]) +
                                                  (j_neu_hi ? 0.0 : Ap[id + s_j]);
                                const double sz = (k_neu_lo ? 0.0 : Ap[id - s_k]) +
                                                  (k_neu_hi ? 0.0 : Ap[id + s_k]);
                                const double gs =
                                    (Ap[id + 1] * inv_hx2 + sy * inv_hy2 + sz * inv_hz2 + Rp[id]) /
                                    diag0;
                                Ap[id] = one_m_w * Ap[id] + omega * gs;
                            }
                            i = 1;
                        }

                        // Interior i loop: [1, i_vec_end) where both i-1 and i+1 exist
                        const int i_int_hi = (comp == 0) ? (nx - 2) : (nx - 1);
#if defined(__AVX2__)
                        if (!j_neu_lo && !j_neu_hi && !k_neu_lo && !k_neu_hi) {
                            const __m256d v_w_inv_d = _mm256_set1_pd(w_inv_diag);
                            const bool even_start = (((i + j + k) & 1) == color);
                            for (; i + 4 <= i_int_hi; i += 4) {
                                const std::size_t id = row + static_cast<std::size_t>(i);
                                const __m256d v_cur = _mm256_loadu_pd(Ap + id);
                                const __m256d v_sx = _mm256_add_pd(
                                    _mm256_loadu_pd(Ap + id - 1),
                                    _mm256_loadu_pd(Ap + id + 1));
                                const __m256d v_sy = _mm256_add_pd(
                                    _mm256_loadu_pd(Ap + id - s_j),
                                    _mm256_loadu_pd(Ap + id + s_j));
                                const __m256d v_sz = _mm256_add_pd(
                                    _mm256_loadu_pd(Ap + id - s_k),
                                    _mm256_loadu_pd(Ap + id + s_k));
                                __m256d v_sum = _mm256_loadu_pd(Rp + id);
                                v_sum = _mm256_fmadd_pd(v_sx, v_hx2, v_sum);
                                v_sum = _mm256_fmadd_pd(v_sy, v_hy2, v_sum);
                                v_sum = _mm256_fmadd_pd(v_sz, v_hz2, v_sum);
                                const __m256d v_new =
                                    _mm256_fmadd_pd(v_sum, v_w_inv_d, _mm256_mul_pd(v_1mw, v_cur));
                                const __m256d v_out = even_start
                                                          ? _mm256_blend_pd(v_cur, v_new, 0x5)
                                                          : _mm256_blend_pd(v_cur, v_new, 0xA);
                                _mm256_storeu_pd(Ap + id, v_out);
                            }
                        }
#endif
                        // Scalar tail for interior i
                        for (; i < i_int_hi; ++i) {
                            if (((i + j + k) & 1) != color) continue;
                            const std::size_t id = row + static_cast<std::size_t>(i);
                            const double sx = Ap[id - 1] + Ap[id + 1];
                            const double sy = (j_neu_lo ? 0.0 : Ap[id - s_j]) +
                                              (j_neu_hi ? 0.0 : Ap[id + s_j]);
                            const double sz = (k_neu_lo ? 0.0 : Ap[id - s_k]) +
                                              (k_neu_hi ? 0.0 : Ap[id + s_k]);
                            const double sum =
                                sx * inv_hx2 + sy * inv_hy2 + sz * inv_hz2 + Rp[id];
                            Ap[id] = one_m_w * Ap[id] + w_inv_diag * sum;
                        }

                        // Handle Neumann x-boundary i = nx - 2 for comp == 0
                        if (comp == 0 && i_int_hi < i_hi) {
                            const int ilast = nx - 2;
                            if (((ilast + j + k) & 1) == color) {
                                const std::size_t id = row + static_cast<std::size_t>(ilast);
                                const double diag_last = d_jk + inv_hx2;
                                const double sy = (j_neu_lo ? 0.0 : Ap[id - s_j]) +
                                                  (j_neu_hi ? 0.0 : Ap[id + s_j]);
                                const double sz = (k_neu_lo ? 0.0 : Ap[id - s_k]) +
                                                  (k_neu_hi ? 0.0 : Ap[id + s_k]);
                                const double gs =
                                    (Ap[id - 1] * inv_hx2 + sy * inv_hy2 + sz * inv_hz2 + Rp[id]) /
                                    diag_last;
                                Ap[id] = one_m_w * Ap[id] + omega * gs;
                            }
                        }
                    }
                }
            }

            if ((iter + 1) % 16 == 0 || iter + 1 == max_iters) {
#pragma omp single
                {
                    const double r = compute_component_max_res(
                        A, J, nx, ny, nz, comp, inv_hx2, inv_hy2, inv_hz2);
                    if (r <= tol_abs) {
                        converged = true;
                        final_iter = iter + 1;
                    }
                }
            }
        }
    }
    return final_iter;
}

} // namespace detail_mag3d

[[nodiscard]] inline Mag3DStats solve_v0_mag3d_scalar_gs(
    const northstar::oracle::Magnetostatics3DProblem& prob,
    std::vector<double>& Ax,
    std::vector<double>& Ay,
    std::vector<double>& Az,
    std::vector<double>& Bx,
    std::vector<double>& By,
    std::vector<double>& Bz,
    double rel_tol = 1e-11,
    int max_iters = 50000) {
    const auto t0 = std::chrono::steady_clock::now();
    const std::size_t n = static_cast<std::size_t>(prob.nx) *
                          static_cast<std::size_t>(prob.ny) *
                          static_cast<std::size_t>(prob.nz);
    Ax.assign(n, 0.0);
    Ay.assign(n, 0.0);
    Az.assign(n, 0.0);

    const double inv_hx2 = 1.0 / (prob.hx() * prob.hx());
    const double inv_hy2 = 1.0 / (prob.hy() * prob.hy());
    const double inv_hz2 = 1.0 / (prob.hz() * prob.hz());
    const double max_rhs = northstar::oracle::kMu0 *
                           std::max({detail_mag3d::max_abs_vec(prob.Jx),
                                     detail_mag3d::max_abs_vec(prob.Jy),
                                     detail_mag3d::max_abs_vec(prob.Jz)});
    const double tol_abs = rel_tol * std::max(max_rhs, 1e-30);

    int total_iters = 0;
    if (detail_mag3d::max_abs_vec(prob.Jx) > 0.0) {
        total_iters = std::max(total_iters,
                               detail_mag3d::solve_component_scalar_gs(
                                   Ax, prob.Jx, prob.nx, prob.ny, prob.nz, 0,
                                   inv_hx2, inv_hy2, inv_hz2, tol_abs, max_iters));
    }
    if (detail_mag3d::max_abs_vec(prob.Jy) > 0.0) {
        total_iters = std::max(total_iters,
                               detail_mag3d::solve_component_scalar_gs(
                                   Ay, prob.Jy, prob.nx, prob.ny, prob.nz, 1,
                                   inv_hx2, inv_hy2, inv_hz2, tol_abs, max_iters));
    }
    if (detail_mag3d::max_abs_vec(prob.Jz) > 0.0) {
        total_iters = std::max(total_iters,
                               detail_mag3d::solve_component_scalar_gs(
                                   Az, prob.Jz, prob.nx, prob.ny, prob.nz, 2,
                                   inv_hx2, inv_hy2, inv_hz2, tol_abs, max_iters));
    }

    northstar::oracle::compute_curl_B_3d(prob, Ax, Ay, Az, Bx, By, Bz);
    const auto t1 = std::chrono::steady_clock::now();

    const auto ver = northstar::oracle::verify_magnetostatics_3d(prob, Ax, Ay, Az, Bx, By, Bz);
    Mag3DStats st;
    st.iterations = total_iters;
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.final_rel_res = ver.poisson_rel_res_inf;
    st.energy_J = ver.energy_J;
    st.energy_B = ver.energy_B;
    st.inductance_H = ver.inductance_H;
    st.B_max_T = ver.B_max_T;
    st.Bz_center_T = ver.Bz_center_T;
    return st;
}

[[nodiscard]] inline Mag3DStats solve_v21_mag3d_avx2_rbsor(
    const northstar::oracle::Magnetostatics3DProblem& prob,
    std::vector<double>& Ax,
    std::vector<double>& Ay,
    std::vector<double>& Az,
    std::vector<double>& Bx,
    std::vector<double>& By,
    std::vector<double>& Bz,
    double rel_tol = 1e-11,
    int max_iters = 10000) {
    const auto t0 = std::chrono::steady_clock::now();
    const std::size_t n = static_cast<std::size_t>(prob.nx) *
                          static_cast<std::size_t>(prob.ny) *
                          static_cast<std::size_t>(prob.nz);
    Ax.assign(n, 0.0);
    Ay.assign(n, 0.0);
    Az.assign(n, 0.0);

    const double inv_hx2 = 1.0 / (prob.hx() * prob.hx());
    const double inv_hy2 = 1.0 / (prob.hy() * prob.hy());
    const double inv_hz2 = 1.0 / (prob.hz() * prob.hz());
    const double max_jx = detail_mag3d::max_abs_vec(prob.Jx);
    const double max_jy = detail_mag3d::max_abs_vec(prob.Jy);
    const double max_jz = detail_mag3d::max_abs_vec(prob.Jz);
    const double max_rhs = northstar::oracle::kMu0 * std::max({max_jx, max_jy, max_jz});
    const double tol_abs = rel_tol * std::max(max_rhs, 1e-30);

    // Optimal 3D SOR relaxation parameter for spectral radius cos(pi / N_max)
    const int n_max = std::max({prob.nx, prob.ny, prob.nz});
    const double omega = 2.0 / (1.0 + std::sin(northstar::oracle::kV9Pi / static_cast<double>(n_max)));

    // For grids <= 32768 cells, parallelize across the 3 independent vector-potential
    // components (Ax, Ay, Az) with zero per-iteration barrier overhead; for larger grids,
    // parallelize across k-slices inside each component.
    const bool large_grid = (n > 32768);
    int iters[3] = {0, 0, 0};
    std::vector<double>* A_ptrs[3] = {&Ax, &Ay, &Az};
    const std::vector<double>* J_ptrs[3] = {&prob.Jx, &prob.Jy, &prob.Jz};
    const bool active[3] = {max_jx > 0.0, max_jy > 0.0, max_jz > 0.0};

#pragma omp parallel for schedule(static, 1) if(!large_grid)
    for (int comp = 0; comp < 3; ++comp) {
        if (active[comp]) {
            iters[comp] = detail_mag3d::solve_component_avx2_rbsor(
                *A_ptrs[comp], *J_ptrs[comp], prob.nx, prob.ny, prob.nz, comp,
                inv_hx2, inv_hy2, inv_hz2, omega, tol_abs, max_iters, large_grid);
        }
    }
    const int total_iters = std::max({iters[0], iters[1], iters[2]});

    northstar::oracle::compute_curl_B_3d(prob, Ax, Ay, Az, Bx, By, Bz);
    const auto t1 = std::chrono::steady_clock::now();

    const auto ver = northstar::oracle::verify_magnetostatics_3d(prob, Ax, Ay, Az, Bx, By, Bz);
    Mag3DStats st;
    st.iterations = total_iters;
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.final_rel_res = ver.poisson_rel_res_inf;
    st.energy_J = ver.energy_J;
    st.energy_B = ver.energy_B;
    st.inductance_H = ver.inductance_H;
    st.B_max_T = ver.B_max_T;
    st.Bz_center_T = ver.Bz_center_T;
    return st;
}

} // namespace northstar::solvers
