#pragma once

#include "../oracle/cae_v10_oracle.hpp"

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

struct NatConv2DStats {
    int outer_iters = 0;
    double elapsed_ms = 0.0;
    double poisson_res_inf = 0.0;
    double vorticity_res_inf = 0.0;
    double energy_res_inf = 0.0;
    double nu_hot = 0.0;
    double nu_cold = 0.0;
    double nu_avg = 0.0;
    double psi_max_abs = 0.0;
    bool converged = false;
};

namespace detail_natconv {

inline void init_fields(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    std::vector<double>& psi,
    std::vector<double>& omega,
    std::vector<double>& theta) {
    const std::size_t N = prob.n_nodes();
    psi.assign(N, 0.0);
    omega.assign(N, 0.0);
    theta.assign(N, 0.0);
    const double hx = prob.hx();
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            theta[prob.idx(i, j)] = 1.0 - static_cast<double>(i) * hx;
        }
    }
}

inline void update_wall_vorticity(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    const std::vector<double>& psi,
    std::vector<double>& omega,
    double alpha_bc) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double inv_hx2 = 1.0 / (prob.hx() * prob.hx());
    const double inv_hy2 = 1.0 / (prob.hy() * prob.hy());
    const double one_m = 1.0 - alpha_bc;

    for (int j = 1; j < ny - 1; ++j) {
        const std::size_t il = prob.idx(0, j);
        const std::size_t il1 = prob.idx(1, j);
        const double wl = -3.0 * psi[il1] * inv_hx2 - 0.5 * omega[il1];
        omega[il] = one_m * omega[il] + alpha_bc * wl;

        const std::size_t ir = prob.idx(nx - 1, j);
        const std::size_t ir1 = prob.idx(nx - 2, j);
        const double wr = -3.0 * psi[ir1] * inv_hx2 - 0.5 * omega[ir1];
        omega[ir] = one_m * omega[ir] + alpha_bc * wr;
    }
    for (int i = 1; i < nx - 1; ++i) {
        const std::size_t ib = prob.idx(i, 0);
        const std::size_t ib1 = prob.idx(i, 1);
        const double wb = -3.0 * psi[ib1] * inv_hy2 - 0.5 * omega[ib1];
        omega[ib] = one_m * omega[ib] + alpha_bc * wb;

        const std::size_t it = prob.idx(i, ny - 1);
        const std::size_t it1 = prob.idx(i, ny - 2);
        const double wt = -3.0 * psi[it1] * inv_hy2 - 0.5 * omega[it1];
        omega[it] = one_m * omega[it] + alpha_bc * wt;
    }
}

inline void update_adiabatic_walls(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    std::vector<double>& theta,
    double alpha_t) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double inv_hx2 = 1.0 / (prob.hx() * prob.hx());
    const double inv_hy2 = 1.0 / (prob.hy() * prob.hy());
    const double denom = 2.0 * (inv_hx2 + inv_hy2);
    const double inv_denom = 1.0 / denom;
    const double one_m = 1.0 - alpha_t;

    // 2nd-order mirror-ghost adiabatic update (Red-Black safe on 1D wall)
    for (int color = 0; color < 2; ++color) {
        for (int i = 1 + color; i < nx - 1; i += 2) {
            const std::size_t ib = prob.idx(i, 0);
            const double tb_gs =
                ((theta[ib - 1] + theta[ib + 1]) * inv_hx2 +
                 2.0 * theta[prob.idx(i, 1)] * inv_hy2) *
                inv_denom;
            theta[ib] = one_m * theta[ib] + alpha_t * tb_gs;

            const std::size_t it = prob.idx(i, ny - 1);
            const double tt_gs =
                ((theta[it - 1] + theta[it + 1]) * inv_hx2 +
                 2.0 * theta[prob.idx(i, ny - 2)] * inv_hy2) *
                inv_denom;
            theta[it] = one_m * theta[it] + alpha_t * tt_gs;
        }
    }
}

inline void compute_residuals(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    const std::vector<double>& psi,
    const std::vector<double>& omega,
    const std::vector<double>& theta,
    double& poisson_res,
    double& vort_rel_res,
    double& energy_res) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double inv_hx2 = 1.0 / (hx * hx);
    const double inv_hy2 = 1.0 / (hy * hy);
    const double inv_2hx = 0.5 / hx;
    const double inv_2hy = 0.5 / hy;

    poisson_res = 0.0;
    double vort_abs = 0.0;
    double vort_scale = 1.0;
    energy_res = 0.0;

    for (int i = 1; i < nx - 1; ++i) {
        const double tb = theta[prob.idx(i, 0)];
        const double rb = (theta[prob.idx(i - 1, 0)] - 2.0 * tb + theta[prob.idx(i + 1, 0)]) * inv_hx2 +
                          2.0 * (theta[prob.idx(i, 1)] - tb) * inv_hy2;
        energy_res = std::max(energy_res, std::abs(rb));

        const double tt = theta[prob.idx(i, ny - 1)];
        const double rt = (theta[prob.idx(i - 1, ny - 1)] - 2.0 * tt + theta[prob.idx(i + 1, ny - 1)]) * inv_hx2 +
                          2.0 * (theta[prob.idx(i, ny - 2)] - tt) * inv_hy2;
        energy_res = std::max(energy_res, std::abs(rt));
    }

    for (int j = 1; j < ny - 1; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t c = row + static_cast<std::size_t>(i);
            const std::size_t xm = c - 1;
            const std::size_t xp = c + 1;
            const std::size_t ym = c - static_cast<std::size_t>(nx);
            const std::size_t yp = c + static_cast<std::size_t>(nx);

            const double lap_p = (psi[xm] - 2.0 * psi[c] + psi[xp]) * inv_hx2 +
                                 (psi[ym] - 2.0 * psi[c] + psi[yp]) * inv_hy2;
            poisson_res = std::max(poisson_res, std::abs(lap_p + omega[c]));

            const double u = (psi[yp] - psi[ym]) * inv_2hy;
            const double v = -(psi[xp] - psi[xm]) * inv_2hx;

            const double lap_w = (omega[xm] - 2.0 * omega[c] + omega[xp]) * inv_hx2 +
                                 (omega[ym] - 2.0 * omega[c] + omega[yp]) * inv_hy2;
            const double dw_dx = (omega[xp] - omega[xm]) * inv_2hx;
            const double dw_dy = (omega[yp] - omega[ym]) * inv_2hy;
            const double dth_dx = (theta[xp] - theta[xm]) * inv_2hx;
            const double buoy = prob.Ra * prob.Pr * dth_dx;
            const double rw = prob.Pr * lap_w - u * dw_dx - v * dw_dy + buoy;
            vort_abs = std::max(vort_abs, std::abs(rw));
            vort_scale = std::max(vort_scale, std::abs(buoy));

            const double lap_t = (theta[xm] - 2.0 * theta[c] + theta[xp]) * inv_hx2 +
                                 (theta[ym] - 2.0 * theta[c] + theta[yp]) * inv_hy2;
            const double dt_dy = (theta[yp] - theta[ym]) * inv_2hy;
            const double rt = lap_t - u * dth_dx - v * dt_dy;
            energy_res = std::max(energy_res, std::abs(rt));
        }
    }
    vort_rel_res = vort_abs / vort_scale;
}

inline void pick_relaxation(
    double Ra,
    int nx,
    double& w_psi,
    double& w_omega,
    double& w_theta,
    double& w_bc,
    int& psi_sweeps) noexcept {
    const double h = 1.0 / static_cast<double>(nx - 1);
    const double w_opt = 2.0 / (1.0 + std::sin(northstar::oracle::kV10Pi * h));
    w_psi = std::min(1.88, w_opt);
    psi_sweeps = 1;
    if (Ra <= 2.0e3) {
        w_omega = 1.25;
        w_theta = 1.45;
        w_bc = 0.70;
    } else if (Ra <= 2.0e4) {
        w_omega = 0.90;
        w_theta = 1.45;
        w_bc = 0.55;
    } else {
        w_omega = 0.65;
        w_theta = 1.00;
        w_bc = 0.35;
        psi_sweeps = 2;
    }
}

} // namespace detail_natconv

// ============================================================================
// v0 Scalar Gauss-Seidel Baseline (single-threaded, no SIMD)
// ============================================================================
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((noinline, optimize("no-tree-vectorize")))
#endif
inline NatConv2DStats solve_v23_natural_convection_scalar(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    std::vector<double>& psi,
    std::vector<double>& omega,
    std::vector<double>& theta,
    double tol = 1.0e-10,
    int max_outer_iters = 40000) {
    const auto t0 = std::chrono::steady_clock::now();
    detail_natconv::init_fields(prob, psi, omega, theta);

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double inv_hx2 = 1.0 / (hx * hx);
    const double inv_hy2 = 1.0 / (hy * hy);
    const double inv_denom = 1.0 / (2.0 * (inv_hx2 + inv_hy2));
    const double inv_2hx = 0.5 / hx;
    const double inv_2hy = 0.5 / hy;
    const double inv_Pr = 1.0 / prob.Pr;
    const double Ra = prob.Ra;

    double w_psi = 1.0, w_omega = 1.0, w_theta = 1.0, w_bc = 0.5;
    int psi_sweeps = 4;
    detail_natconv::pick_relaxation(prob.Ra, nx, w_psi, w_omega, w_theta, w_bc, psi_sweeps);
    // Scalar baseline uses plain Gauss-Seidel (w_psi_gs = 1.0) for Poisson
    const double w_psi_gs = 1.0;

    NatConv2DStats st;
    for (int iter = 1; iter <= max_outer_iters; ++iter) {
        // 1. Streamfunction Poisson sweeps
        for (int s = 0; s < psi_sweeps; ++s) {
            for (int j = 1; j < ny - 1; ++j) {
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                for (int i = 1; i < nx - 1; ++i) {
                    const std::size_t c = row + static_cast<std::size_t>(i);
                    const double gs =
                        ((psi[c - 1] + psi[c + 1]) * inv_hx2 +
                         (psi[c - static_cast<std::size_t>(nx)] + psi[c + static_cast<std::size_t>(nx)]) * inv_hy2 +
                         omega[c]) *
                        inv_denom;
                    psi[c] = (1.0 - w_psi_gs) * psi[c] + w_psi_gs * gs;
                }
            }
        }

        // 2. Wall vorticity (Woods 2nd-order)
        detail_natconv::update_wall_vorticity(prob, psi, omega, w_bc);

        // 3. Vorticity transport sweep
        for (int j = 1; j < ny - 1; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t ym = c - static_cast<std::size_t>(nx);
                const std::size_t yp = c + static_cast<std::size_t>(nx);
                const double u = (psi[yp] - psi[ym]) * inv_2hy;
                const double v = -(psi[c + 1] - psi[c - 1]) * inv_2hx;
                const double adv =
                    u * (omega[c + 1] - omega[c - 1]) * inv_2hx +
                    v * (omega[yp] - omega[ym]) * inv_2hy;
                const double buoy = Ra * (theta[c + 1] - theta[c - 1]) * inv_2hx;
                const double gs =
                    ((omega[c - 1] + omega[c + 1]) * inv_hx2 +
                     (omega[ym] + omega[yp]) * inv_hy2 -
                     adv * inv_Pr + buoy) *
                    inv_denom;
                omega[c] = (1.0 - w_omega) * omega[c] + w_omega * gs;
            }
        }

        // 4. Energy transport sweep
        for (int j = 1; j < ny - 1; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t ym = c - static_cast<std::size_t>(nx);
                const std::size_t yp = c + static_cast<std::size_t>(nx);
                const double u = (psi[yp] - psi[ym]) * inv_2hy;
                const double v = -(psi[c + 1] - psi[c - 1]) * inv_2hx;
                const double adv =
                    u * (theta[c + 1] - theta[c - 1]) * inv_2hx +
                    v * (theta[yp] - theta[ym]) * inv_2hy;
                const double gs =
                    ((theta[c - 1] + theta[c + 1]) * inv_hx2 +
                     (theta[ym] + theta[yp]) * inv_hy2 - adv) *
                    inv_denom;
                theta[c] = (1.0 - w_theta) * theta[c] + w_theta * gs;
            }
        }

        // 5. Adiabatic top/bottom walls
        detail_natconv::update_adiabatic_walls(prob, theta, w_theta);

        if (iter % 100 == 0 || iter == max_outer_iters) {
            double p_res = 0.0, w_res = 0.0, t_res = 0.0;
            detail_natconv::compute_residuals(prob, psi, omega, theta, p_res, w_res, t_res);
            st.outer_iters = iter;
            st.poisson_res_inf = p_res;
            st.vorticity_res_inf = w_res;
            st.energy_res_inf = t_res;
            if (p_res < tol && w_res < tol && t_res < tol) {
                st.converged = true;
                break;
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const auto ver = northstar::oracle::verify_natural_convection_2d(prob, psi, omega, theta);
    st.nu_hot = ver.nu_hot;
    st.nu_cold = ver.nu_cold;
    st.nu_avg = ver.nu_avg;
    st.psi_max_abs = ver.psi_max_abs;
    return st;
}

// ============================================================================
// v23 AVX2+FMA+OpenMP Red-Black SOR Natural-Convection Solver
// ============================================================================
inline NatConv2DStats solve_v23_natural_convection_avx2(
    const northstar::oracle::NaturalConvection2DProblem& prob,
    std::vector<double>& psi,
    std::vector<double>& omega,
    std::vector<double>& theta,
    double tol = 1.0e-10,
    int max_outer_iters = 40000) {
    const auto t0 = std::chrono::steady_clock::now();
    detail_natconv::init_fields(prob, psi, omega, theta);

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double inv_hx2 = 1.0 / (hx * hx);
    const double inv_hy2 = 1.0 / (hy * hy);
    const double inv_denom = 1.0 / (2.0 * (inv_hx2 + inv_hy2));
    const double inv_2hx = 0.5 / hx;
    const double inv_2hy = 0.5 / hy;
    const double inv_Pr = 1.0 / prob.Pr;
    const double Ra = prob.Ra;

    double w_psi = 1.0, w_omega = 1.0, w_theta = 1.0, w_bc = 0.5;
    int psi_sweeps = 4;
    detail_natconv::pick_relaxation(prob.Ra, nx, w_psi, w_omega, w_theta, w_bc, psi_sweeps);
    const double om_psi = 1.0 - w_psi;
    const double om_w = 1.0 - w_omega;
    const double om_t = 1.0 - w_theta;

    double* __restrict p_ptr = psi.data();
    double* __restrict w_ptr = omega.data();
    double* __restrict t_ptr = theta.data();

    std::vector<double> u_buf(prob.n_nodes(), 0.0);
    std::vector<double> v_buf(prob.n_nodes(), 0.0);
    double* __restrict u_ptr = u_buf.data();
    double* __restrict v_ptr = v_buf.data();

    const int check_stride = 100;
    NatConv2DStats st;

    for (int base_iter = 0; base_iter < max_outer_iters; base_iter += check_stride) {
        const int chunk = std::min(check_stride, max_outer_iters - base_iter);

#if defined(_OPENMP)
        #pragma omp parallel if (nx * ny >= 8192)
#endif
        {
#if defined(__AVX2__)
            const __m256d v_ihx2 = _mm256_set1_pd(inv_hx2);
            const __m256d v_ihy2 = _mm256_set1_pd(inv_hy2);
            const __m256d v_iden = _mm256_set1_pd(inv_denom);
            const __m256d v_i2hx = _mm256_set1_pd(inv_2hx);
            const __m256d v_i2hy = _mm256_set1_pd(inv_2hy);
            const __m256d v_iPr = _mm256_set1_pd(inv_Pr);
            const __m256d v_Ra = _mm256_set1_pd(Ra);
            const __m256d v_wp = _mm256_set1_pd(w_psi);
            const __m256d v_omp = _mm256_set1_pd(om_psi);
            const __m256d v_ww = _mm256_set1_pd(w_omega);
            const __m256d v_omw = _mm256_set1_pd(om_w);
            const __m256d v_wt = _mm256_set1_pd(w_theta);
            const __m256d v_omt = _mm256_set1_pd(om_t);
#endif
            for (int it = 0; it < chunk; ++it) {
                // 1. Streamfunction Poisson: AVX2+OpenMP Red-Black SOR
                for (int s = 0; s < psi_sweeps; ++s) {
                    for (int color = 0; color < 2; ++color) {
#if defined(_OPENMP)
                        #pragma omp for schedule(static)
#endif
                        for (int j = 1; j < ny - 1; ++j) {
                            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                            const int parity = (j + color) & 1;
                            int i = 1;
#if defined(__AVX2__)
                            for (; i + 3 < nx - 1; i += 4) {
                                const std::size_t c = row + static_cast<std::size_t>(i);
                                const __m256d xm = _mm256_loadu_pd(p_ptr + c - 1);
                                const __m256d xp = _mm256_loadu_pd(p_ptr + c + 1);
                                const __m256d ym = _mm256_loadu_pd(p_ptr + c - nx);
                                const __m256d yp = _mm256_loadu_pd(p_ptr + c + nx);
                                const __m256d wc = _mm256_loadu_pd(w_ptr + c);
                                const __m256d oldp = _mm256_loadu_pd(p_ptr + c);

                                __m256d rhs = _mm256_fmadd_pd(_mm256_add_pd(xm, xp), v_ihx2, wc);
                                rhs = _mm256_fmadd_pd(_mm256_add_pd(ym, yp), v_ihy2, rhs);
                                const __m256d gs = _mm256_mul_pd(rhs, v_iden);
                                const __m256d upd = _mm256_fmadd_pd(v_wp, gs, _mm256_mul_pd(v_omp, oldp));
                                const __m256d out = (parity == 1)
                                                        ? _mm256_blend_pd(oldp, upd, 0b0101)
                                                        : _mm256_blend_pd(oldp, upd, 0b1010);
                                _mm256_storeu_pd(p_ptr + c, out);
                            }
#endif
                            for (; i < nx - 1; ++i) {
                                if ((i & 1) == parity) {
                                    const std::size_t c = row + static_cast<std::size_t>(i);
                                    const double gs =
                                        ((p_ptr[c - 1] + p_ptr[c + 1]) * inv_hx2 +
                                         (p_ptr[c - nx] + p_ptr[c + nx]) * inv_hy2 +
                                         w_ptr[c]) *
                                        inv_denom;
                                    p_ptr[c] = om_psi * p_ptr[c] + w_psi * gs;
                                }
                            }
                        }
                    }
                }

                // 2. Wall vorticity (Woods 2nd-order) + precompute u = dpsi/dy, v = -dpsi/dx once
#if defined(_OPENMP)
                #pragma omp single nowait
#endif
                {
                    detail_natconv::update_wall_vorticity(prob, psi, omega, w_bc);
                }

#if defined(_OPENMP)
                #pragma omp for schedule(static)
#endif
                for (int j = 1; j < ny - 1; ++j) {
                    const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                    int i = 1;
#if defined(__AVX2__)
                    for (; i + 3 < nx - 1; i += 4) {
                        const std::size_t c = row + static_cast<std::size_t>(i);
                        const __m256d u = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(p_ptr + c + nx), _mm256_loadu_pd(p_ptr + c - nx)), v_i2hy);
                        const __m256d v = _mm256_mul_pd(_mm256_sub_pd(_mm256_loadu_pd(p_ptr + c - 1), _mm256_loadu_pd(p_ptr + c + 1)), v_i2hx);
                        _mm256_storeu_pd(u_ptr + c, u);
                        _mm256_storeu_pd(v_ptr + c, v);
                    }
#endif
                    for (; i < nx - 1; ++i) {
                        const std::size_t c = row + static_cast<std::size_t>(i);
                        u_ptr[c] = (p_ptr[c + nx] - p_ptr[c - nx]) * inv_2hy;
                        v_ptr[c] = -(p_ptr[c + 1] - p_ptr[c - 1]) * inv_2hx;
                    }
                }

                // 3. Vorticity transport: AVX2+OpenMP Red-Black SOR
                for (int color = 0; color < 2; ++color) {
#if defined(_OPENMP)
                    #pragma omp for schedule(static)
#endif
                    for (int j = 1; j < ny - 1; ++j) {
                        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                        const int parity = (j + color) & 1;
                        int i = 1;
#if defined(__AVX2__)
                        for (; i + 3 < nx - 1; i += 4) {
                            const std::size_t c = row + static_cast<std::size_t>(i);
                            const __m256d u = _mm256_loadu_pd(u_ptr + c);
                            const __m256d v = _mm256_loadu_pd(v_ptr + c);

                            const __m256d wxm = _mm256_loadu_pd(w_ptr + c - 1);
                            const __m256d wxp = _mm256_loadu_pd(w_ptr + c + 1);
                            const __m256d wym = _mm256_loadu_pd(w_ptr + c - nx);
                            const __m256d wyp = _mm256_loadu_pd(w_ptr + c + nx);
                            const __m256d oldw = _mm256_loadu_pd(w_ptr + c);

                            const __m256d txm = _mm256_loadu_pd(t_ptr + c - 1);
                            const __m256d txp = _mm256_loadu_pd(t_ptr + c + 1);

                            const __m256d dw_dx = _mm256_mul_pd(_mm256_sub_pd(wxp, wxm), v_i2hx);
                            const __m256d dw_dy = _mm256_mul_pd(_mm256_sub_pd(wyp, wym), v_i2hy);
                            const __m256d adv = _mm256_fmadd_pd(u, dw_dx, _mm256_mul_pd(v, dw_dy));
                            const __m256d buoy = _mm256_mul_pd(v_Ra, _mm256_mul_pd(_mm256_sub_pd(txp, txm), v_i2hx));

                            __m256d rhs = _mm256_fmadd_pd(_mm256_add_pd(wxm, wxp), v_ihx2, buoy);
                            rhs = _mm256_fmadd_pd(_mm256_add_pd(wym, wyp), v_ihy2, rhs);
                            rhs = _mm256_fnmadd_pd(adv, v_iPr, rhs);
                            const __m256d gs = _mm256_mul_pd(rhs, v_iden);
                            const __m256d upd = _mm256_fmadd_pd(v_ww, gs, _mm256_mul_pd(v_omw, oldw));
                            const __m256d out = (parity == 1)
                                                    ? _mm256_blend_pd(oldw, upd, 0b0101)
                                                    : _mm256_blend_pd(oldw, upd, 0b1010);
                            _mm256_storeu_pd(w_ptr + c, out);
                        }
#endif
                        for (; i < nx - 1; ++i) {
                            if ((i & 1) == parity) {
                                const std::size_t c = row + static_cast<std::size_t>(i);
                                const double adv =
                                    u_ptr[c] * (w_ptr[c + 1] - w_ptr[c - 1]) * inv_2hx +
                                    v_ptr[c] * (w_ptr[c + nx] - w_ptr[c - nx]) * inv_2hy;
                                const double buoy = Ra * (t_ptr[c + 1] - t_ptr[c - 1]) * inv_2hx;
                                const double gs =
                                    ((w_ptr[c - 1] + w_ptr[c + 1]) * inv_hx2 +
                                     (w_ptr[c - nx] + w_ptr[c + nx]) * inv_hy2 -
                                     adv * inv_Pr + buoy) *
                                    inv_denom;
                                w_ptr[c] = om_w * w_ptr[c] + w_omega * gs;
                            }
                        }
                    }
                }

                // 4. Energy transport: AVX2+OpenMP Red-Black SOR
                for (int color = 0; color < 2; ++color) {
#if defined(_OPENMP)
                    #pragma omp for schedule(static)
#endif
                    for (int j = 1; j < ny - 1; ++j) {
                        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                        const int parity = (j + color) & 1;
                        int i = 1;
#if defined(__AVX2__)
                        for (; i + 3 < nx - 1; i += 4) {
                            const std::size_t c = row + static_cast<std::size_t>(i);
                            const __m256d u = _mm256_loadu_pd(u_ptr + c);
                            const __m256d v = _mm256_loadu_pd(v_ptr + c);

                            const __m256d txm = _mm256_loadu_pd(t_ptr + c - 1);
                            const __m256d txp = _mm256_loadu_pd(t_ptr + c + 1);
                            const __m256d tym = _mm256_loadu_pd(t_ptr + c - nx);
                            const __m256d typ = _mm256_loadu_pd(t_ptr + c + nx);
                            const __m256d oldt = _mm256_loadu_pd(t_ptr + c);

                            const __m256d dt_dx = _mm256_mul_pd(_mm256_sub_pd(txp, txm), v_i2hx);
                            const __m256d dt_dy = _mm256_mul_pd(_mm256_sub_pd(typ, tym), v_i2hy);
                            const __m256d adv = _mm256_fmadd_pd(u, dt_dx, _mm256_mul_pd(v, dt_dy));

                            __m256d rhs = _mm256_mul_pd(_mm256_add_pd(txm, txp), v_ihx2);
                            rhs = _mm256_fmadd_pd(_mm256_add_pd(tym, typ), v_ihy2, rhs);
                            rhs = _mm256_sub_pd(rhs, adv);
                            const __m256d gs = _mm256_mul_pd(rhs, v_iden);
                            const __m256d upd = _mm256_fmadd_pd(v_wt, gs, _mm256_mul_pd(v_omt, oldt));
                            const __m256d out = (parity == 1)
                                                    ? _mm256_blend_pd(oldt, upd, 0b0101)
                                                    : _mm256_blend_pd(oldt, upd, 0b1010);
                            _mm256_storeu_pd(t_ptr + c, out);
                        }
#endif
                        for (; i < nx - 1; ++i) {
                            if ((i & 1) == parity) {
                                const std::size_t c = row + static_cast<std::size_t>(i);
                                const double adv =
                                    u_ptr[c] * (t_ptr[c + 1] - t_ptr[c - 1]) * inv_2hx +
                                    v_ptr[c] * (t_ptr[c + nx] - t_ptr[c - nx]) * inv_2hy;
                                const double gs =
                                    ((t_ptr[c - 1] + t_ptr[c + 1]) * inv_hx2 +
                                     (t_ptr[c - nx] + t_ptr[c + nx]) * inv_hy2 - adv) *
                                    inv_denom;
                                t_ptr[c] = om_t * t_ptr[c] + w_theta * gs;
                            }
                        }
                    }
                }

                // 5. Adiabatic top/bottom walls
#if defined(_OPENMP)
                #pragma omp single
#endif
                {
                    detail_natconv::update_adiabatic_walls(prob, theta, w_theta);
                }
            }
        }

        double p_res = 0.0, w_res = 0.0, t_res = 0.0;
        detail_natconv::compute_residuals(prob, psi, omega, theta, p_res, w_res, t_res);
        st.outer_iters = base_iter + chunk;
        st.poisson_res_inf = p_res;
        st.vorticity_res_inf = w_res;
        st.energy_res_inf = t_res;
        if (p_res < tol && w_res < tol && t_res < tol) {
            st.converged = true;
            break;
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const auto ver = northstar::oracle::verify_natural_convection_2d(prob, psi, omega, theta);
    st.nu_hot = ver.nu_hot;
    st.nu_cold = ver.nu_cold;
    st.nu_avg = ver.nu_avg;
    st.psi_max_abs = ver.psi_max_abs;
    return st;
}

} // namespace northstar::solvers
