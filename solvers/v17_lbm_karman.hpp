#pragma once

#include "../oracle/cae_v7_oracle.hpp"

#include <immintrin.h>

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

struct LbmSolveStats {
    double elapsed_ms = 0.0;
    double mlups = 0.0; // Million Lattice Updates Per Second
    int steps = 0;
};

namespace detail_lbm {

// D2Q9 lattice constants
// 0:(0,0), 1:(+1,0), 2:(0,+1), 3:(-1,0), 4:(0,-1), 5:(+1,+1), 6:(-1,+1), 7:(-1,-1), 8:(+1,-1)
inline constexpr int kCx[9]  = {0, 1, 0, -1, 0, 1, -1, -1, 1};
inline constexpr int kCy[9]  = {0, 0, 1, 0, -1, 1, 1, -1, -1};
inline constexpr int kOpp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};
inline constexpr double kW[9] = {
    4.0 / 9.0,
    1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0
};

struct BoundaryLink {
    int fluid_idx;
    int solid_idx;
    int q;
    int opp;
    double cx;
    double cy;
};

inline void init_equilibrium_cell(double rho, double ux, double uy, double f[9]) noexcept {
    const double u2 = ux * ux + uy * uy;
    const double base = 1.0 - 1.5 * u2;
    f[0] = (4.0 / 9.0) * rho * base;
    for (int q = 1; q < 9; ++q) {
        const double cu = static_cast<double>(kCx[q]) * ux + static_cast<double>(kCy[q]) * uy;
        f[q] = kW[q] * rho * (base + 3.0 * cu + 4.5 * cu * cu);
    }
}

inline void trt_collide_scalar(
    double& f0, double& f1, double& f2, double& f3, double& f4,
    double& f5, double& f6, double& f7, double& f8,
    double omega_p, double omega_m, double Fx) noexcept {
    const double rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8;
    const double inv_rho = 1.0 / rho;
    const double ux = ((f1 - f3) + (f5 - f6 - f7 + f8) + 0.5 * Fx) * inv_rho;
    const double uy = ((f2 - f4) + (f5 + f6 - f7 - f8)) * inv_rho;
    const double u2 = ux * ux + uy * uy;
    const double c1 = 1.0 - 1.5 * u2;

    const double cp = 1.0 - 0.5 * omega_p;
    const double cm = 1.0 - 0.5 * omega_m;

    // Pair (1, 3)
    {
        const double fp = 0.5 * (f1 + f3);
        const double fm = 0.5 * (f1 - f3);
        const double feqp = (1.0 / 9.0) * rho * (c1 + 4.5 * ux * ux);
        const double feqm = (1.0 / 3.0) * rho * ux;
        const double dp = omega_p * (fp - feqp) - cp * ((2.0 / 3.0) * ux * Fx);
        const double dm = omega_m * (fm - feqm) - cm * ((1.0 / 3.0) * Fx);
        f1 -= (dp + dm);
        f3 -= (dp - dm);
    }
    // Pair (2, 4)
    {
        const double fp = 0.5 * (f2 + f4);
        const double fm = 0.5 * (f2 - f4);
        const double feqp = (1.0 / 9.0) * rho * (c1 + 4.5 * uy * uy);
        const double feqm = (1.0 / 3.0) * rho * uy;
        const double dp = omega_p * (fp - feqp) - cp * (-(1.0 / 3.0) * ux * Fx);
        const double dm = omega_m * (fm - feqm);
        f2 -= (dp + dm);
        f4 -= (dp - dm);
    }
    // Pair (5, 7)
    {
        const double up = ux + uy;
        const double fp = 0.5 * (f5 + f7);
        const double fm = 0.5 * (f5 - f7);
        const double feqp = (1.0 / 36.0) * rho * (c1 + 4.5 * up * up);
        const double feqm = (1.0 / 12.0) * rho * up;
        const double dp = omega_p * (fp - feqp) - cp * (((1.0 / 6.0) * ux + 0.25 * uy) * Fx);
        const double dm = omega_m * (fm - feqm) - cm * ((1.0 / 12.0) * Fx);
        f5 -= (dp + dm);
        f7 -= (dp - dm);
    }
    // Pair (6, 8)
    {
        const double um = -ux + uy;
        const double fp = 0.5 * (f6 + f8);
        const double fm = 0.5 * (f6 - f8);
        const double feqp = (1.0 / 36.0) * rho * (c1 + 4.5 * um * um);
        const double feqm = (1.0 / 12.0) * rho * um;
        const double dp = omega_p * (fp - feqp) - cp * (((1.0 / 6.0) * ux - 0.25 * uy) * Fx);
        const double dm = omega_m * (fm - feqm) - cm * (-(1.0 / 12.0) * Fx);
        f6 -= (dp + dm);
        f8 -= (dp - dm);
    }
    // Exact discrete mass conservation: f0 = rho - sum_{q=1..8} f_q
    f0 = rho - ((f1 + f3) + (f2 + f4) + (f5 + f7) + (f6 + f8));
}

#if defined(__AVX2__)
inline void trt_collide_avx2(
    __m256d& f0, __m256d& f1, __m256d& f2, __m256d& f3, __m256d& f4,
    __m256d& f5, __m256d& f6, __m256d& f7, __m256d& f8,
    __m256d v_wp, __m256d v_wm, __m256d v_Fx, __m256d v_cpFx, __m256d v_cmFx) noexcept {
    const __m256d v_half = _mm256_set1_pd(0.5);
    const __m256d v_one  = _mm256_set1_pd(1.0);
    const __m256d v_1p5  = _mm256_set1_pd(1.5);
    const __m256d v_4p5  = _mm256_set1_pd(4.5);
    const __m256d v_ws   = _mm256_set1_pd(1.0 / 9.0);
    const __m256d v_wd   = _mm256_set1_pd(1.0 / 36.0);
    const __m256d v_1d3  = _mm256_set1_pd(1.0 / 3.0);
    const __m256d v_2d3  = _mm256_set1_pd(2.0 / 3.0);
    const __m256d v_1d6  = _mm256_set1_pd(1.0 / 6.0);
    const __m256d v_1d12 = _mm256_set1_pd(1.0 / 12.0);
    const __m256d v_0p25 = _mm256_set1_pd(0.25);

    const __m256d s13 = _mm256_add_pd(f1, f3);
    const __m256d d13 = _mm256_sub_pd(f1, f3);
    const __m256d s24 = _mm256_add_pd(f2, f4);
    const __m256d d24 = _mm256_sub_pd(f2, f4);
    const __m256d s57 = _mm256_add_pd(f5, f7);
    const __m256d d57 = _mm256_sub_pd(f5, f7);
    const __m256d s68 = _mm256_add_pd(f6, f8);
    const __m256d d68 = _mm256_sub_pd(f6, f8);

    const __m256d rho = _mm256_add_pd(
        _mm256_add_pd(f0, _mm256_add_pd(s13, s24)),
        _mm256_add_pd(s57, s68));
    const __m256d inv_rho = _mm256_div_pd(v_one, rho);

    const __m256d jx = _mm256_fmadd_pd(v_half, v_Fx,
        _mm256_add_pd(d13, _mm256_sub_pd(d57, d68)));
    const __m256d jy = _mm256_add_pd(d24, _mm256_add_pd(d57, d68));
    const __m256d ux = _mm256_mul_pd(jx, inv_rho);
    const __m256d uy = _mm256_mul_pd(jy, inv_rho);

    const __m256d u2 = _mm256_fmadd_pd(ux, ux, _mm256_mul_pd(uy, uy));
    const __m256d c1 = _mm256_fnmadd_pd(v_1p5, u2, v_one);

    const __m256d rho_ws = _mm256_mul_pd(v_ws, rho);
    const __m256d rho_wd = _mm256_mul_pd(v_wd, rho);
    const __m256d rho_1d3 = _mm256_mul_pd(v_1d3, rho);
    const __m256d rho_1d12 = _mm256_mul_pd(v_1d12, rho);

    // Pair (1, 3)
    {
        const __m256d fp = _mm256_mul_pd(v_half, s13);
        const __m256d fm = _mm256_mul_pd(v_half, d13);
        const __m256d feqp = _mm256_mul_pd(rho_ws, _mm256_fmadd_pd(v_4p5, _mm256_mul_pd(ux, ux), c1));
        const __m256d feqm = _mm256_mul_pd(rho_1d3, ux);
        const __m256d dp = _mm256_fnmadd_pd(_mm256_mul_pd(v_2d3, ux), v_cpFx,
                                            _mm256_mul_pd(v_wp, _mm256_sub_pd(fp, feqp)));
        const __m256d dm = _mm256_fnmadd_pd(v_1d3, v_cmFx,
                                            _mm256_mul_pd(v_wm, _mm256_sub_pd(fm, feqm)));
        f1 = _mm256_sub_pd(f1, _mm256_add_pd(dp, dm));
        f3 = _mm256_sub_pd(f3, _mm256_sub_pd(dp, dm));
    }
    // Pair (2, 4)
    {
        const __m256d fp = _mm256_mul_pd(v_half, s24);
        const __m256d fm = _mm256_mul_pd(v_half, d24);
        const __m256d feqp = _mm256_mul_pd(rho_ws, _mm256_fmadd_pd(v_4p5, _mm256_mul_pd(uy, uy), c1));
        const __m256d feqm = _mm256_mul_pd(rho_1d3, uy);
        const __m256d dp = _mm256_fmadd_pd(_mm256_mul_pd(v_1d3, ux), v_cpFx,
                                           _mm256_mul_pd(v_wp, _mm256_sub_pd(fp, feqp)));
        const __m256d dm = _mm256_mul_pd(v_wm, _mm256_sub_pd(fm, feqm));
        f2 = _mm256_sub_pd(f2, _mm256_add_pd(dp, dm));
        f4 = _mm256_sub_pd(f4, _mm256_sub_pd(dp, dm));
    }
    // Pair (5, 7)
    {
        const __m256d up = _mm256_add_pd(ux, uy);
        const __m256d fp = _mm256_mul_pd(v_half, s57);
        const __m256d fm = _mm256_mul_pd(v_half, d57);
        const __m256d feqp = _mm256_mul_pd(rho_wd, _mm256_fmadd_pd(v_4p5, _mm256_mul_pd(up, up), c1));
        const __m256d feqm = _mm256_mul_pd(rho_1d12, up);
        const __m256d s_coeff = _mm256_fmadd_pd(v_0p25, uy, _mm256_mul_pd(v_1d6, ux));
        const __m256d dp = _mm256_fnmadd_pd(s_coeff, v_cpFx,
                                            _mm256_mul_pd(v_wp, _mm256_sub_pd(fp, feqp)));
        const __m256d dm = _mm256_fnmadd_pd(v_1d12, v_cmFx,
                                            _mm256_mul_pd(v_wm, _mm256_sub_pd(fm, feqm)));
        f5 = _mm256_sub_pd(f5, _mm256_add_pd(dp, dm));
        f7 = _mm256_sub_pd(f7, _mm256_sub_pd(dp, dm));
    }
    // Pair (6, 8)
    {
        const __m256d um = _mm256_sub_pd(uy, ux);
        const __m256d fp = _mm256_mul_pd(v_half, s68);
        const __m256d fm = _mm256_mul_pd(v_half, d68);
        const __m256d feqp = _mm256_mul_pd(rho_wd, _mm256_fmadd_pd(v_4p5, _mm256_mul_pd(um, um), c1));
        const __m256d feqm = _mm256_mul_pd(rho_1d12, um);
        const __m256d s_coeff = _mm256_fnmadd_pd(v_0p25, uy, _mm256_mul_pd(v_1d6, ux));
        const __m256d dp = _mm256_fnmadd_pd(s_coeff, v_cpFx,
                                            _mm256_mul_pd(v_wp, _mm256_sub_pd(fp, feqp)));
        const __m256d dm = _mm256_fmadd_pd(v_1d12, v_cmFx,
                                           _mm256_mul_pd(v_wm, _mm256_sub_pd(fm, feqm)));
        f6 = _mm256_sub_pd(f6, _mm256_add_pd(dp, dm));
        f8 = _mm256_sub_pd(f8, _mm256_sub_pd(dp, dm));
    }
    // Exact discrete mass conservation: f0 = rho - sum_{q=1..8} f_q
    const __m256d sum_rest = _mm256_add_pd(
        _mm256_add_pd(_mm256_add_pd(f1, f3), _mm256_add_pd(f2, f4)),
        _mm256_add_pd(_mm256_add_pd(f5, f7), _mm256_add_pd(f6, f8)));
    f0 = _mm256_sub_pd(rho, sum_rest);
}
#endif

} // namespace detail_lbm

// ============================================================================
// Baseline v0: Scalar AoS D2Q9 TRT Poiseuille Channel Flow
// ============================================================================
inline LbmSolveStats solve_v0_lbm_poiseuille_scalar_aos(
    const oracle::LbmPoiseuilleProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& ux_out,
    std::vector<double>& uy_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    const double tau_p = prob.tau();
    const double omega_p = 1.0 / tau_p;
    // Magic parameter Lambda = 3/16 gives exact half-way bounce-back wall placement
    const double tau_m = 0.5 + (3.0 / 16.0) / (tau_p - 0.5);
    const double omega_m = 1.0 / tau_m;
    const double Fx = prob.body_force_x();

    struct Cell { double f[9]; };
    std::vector<Cell> src(n), dst(n);
    for (std::size_t k = 0; k < n; ++k) {
        detail_lbm::init_equilibrium_cell(prob.rho0, 0.0, 0.0, src[k].f);
    }

    const auto t0 = std::chrono::steady_clock::now();
    for (int step = 0; step < prob.steps; ++step) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int iw = (i == 0) ? (nx - 1) : (i - 1);
                const int ie = (i == nx - 1) ? 0 : (i + 1);
                const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i);
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);

                double f0 = src[idx].f[0];
                double f1 = src[row + static_cast<std::size_t>(iw)].f[1];
                double f3 = src[row + static_cast<std::size_t>(ie)].f[3];
                double f2, f5, f6;
                if (j > 0) {
                    const std::size_t row_s = static_cast<std::size_t>(j - 1) * static_cast<std::size_t>(nx);
                    f2 = src[row_s + static_cast<std::size_t>(i)].f[2];
                    f5 = src[row_s + static_cast<std::size_t>(iw)].f[5];
                    f6 = src[row_s + static_cast<std::size_t>(ie)].f[6];
                } else {
                    f2 = src[idx].f[4];
                    f5 = src[idx].f[7];
                    f6 = src[idx].f[8];
                }
                double f4, f7, f8;
                if (j < ny - 1) {
                    const std::size_t row_n = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(nx);
                    f4 = src[row_n + static_cast<std::size_t>(i)].f[4];
                    f7 = src[row_n + static_cast<std::size_t>(ie)].f[7];
                    f8 = src[row_n + static_cast<std::size_t>(iw)].f[8];
                } else {
                    f4 = src[idx].f[2];
                    f7 = src[idx].f[5];
                    f8 = src[idx].f[6];
                }

                detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, Fx);

                dst[idx].f[0] = f0; dst[idx].f[1] = f1; dst[idx].f[2] = f2;
                dst[idx].f[3] = f3; dst[idx].f[4] = f4; dst[idx].f[5] = f5;
                dst[idx].f[6] = f6; dst[idx].f[7] = f7; dst[idx].f[8] = f8;
            }
        }
        src.swap(dst);
    }
    const auto t1 = std::chrono::steady_clock::now();

    rho_out.resize(n);
    ux_out.resize(n);
    uy_out.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        const auto& f = src[k].f;
        const double r = f[0] + f[1] + f[2] + f[3] + f[4] + f[5] + f[6] + f[7] + f[8];
        rho_out[k] = r;
        ux_out[k] = ((f[1] - f[3]) + (f[5] - f[6] - f[7] + f[8]) - 0.5 * Fx) / r;
        uy_out[k] = ((f[2] - f[4]) + (f[5] + f[6] - f[7] - f[8])) / r;
    }

    LbmSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = prob.steps;
    st.mlups = (static_cast<double>(n) * static_cast<double>(prob.steps)) / (st.elapsed_ms * 1e3);
    return st;
}

// ============================================================================
// Optimized v17: SoA AVX2 + FMA + OpenMP D2Q9 TRT Poiseuille Channel Flow
// ============================================================================
inline LbmSolveStats solve_v17_lbm_poiseuille_avx2_omp(
    const oracle::LbmPoiseuilleProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& ux_out,
    std::vector<double>& uy_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int stride = nx + 2; // 1 periodic halo column on left (0) and right (nx+1)
    const std::size_t n_padded = static_cast<std::size_t>(ny) * static_cast<std::size_t>(stride);
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double tau_p = prob.tau();
    const double omega_p = 1.0 / tau_p;
    const double tau_m = 0.5 + (3.0 / 16.0) / (tau_p - 0.5);
    const double omega_m = 1.0 / tau_m;
    const double Fx = prob.body_force_x();

    std::array<std::vector<double>, 9> src, dst;
    for (int q = 0; q < 9; ++q) {
        src[q].assign(n_padded, detail_lbm::kW[q] * prob.rho0);
        dst[q].assign(n_padded, detail_lbm::kW[q] * prob.rho0);
    }

#if defined(__AVX2__)
    const __m256d v_wp   = _mm256_set1_pd(omega_p);
    const __m256d v_wm   = _mm256_set1_pd(omega_m);
    const __m256d v_Fx   = _mm256_set1_pd(Fx);
    const __m256d v_cpFx = _mm256_set1_pd((1.0 - 0.5 * omega_p) * Fx);
    const __m256d v_cmFx = _mm256_set1_pd((1.0 - 0.5 * omega_m) * Fx);
#endif

    const auto t0 = std::chrono::steady_clock::now();
    for (int step = 0; step < prob.steps; ++step) {
        // Fill x-periodic halo columns
        for (int q = 1; q < 9; ++q) {
            double* sq = src[q].data();
            for (int j = 0; j < ny; ++j) {
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
                sq[row] = sq[row + static_cast<std::size_t>(nx)];
                sq[row + static_cast<std::size_t>(nx + 1)] = sq[row + 1];
            }
        }

        const double* s0 = src[0].data(); const double* s1 = src[1].data();
        const double* s2 = src[2].data(); const double* s3 = src[3].data();
        const double* s4 = src[4].data(); const double* s5 = src[5].data();
        const double* s6 = src[6].data(); const double* s7 = src[7].data();
        const double* s8 = src[8].data();

        double* d0 = dst[0].data(); double* d1 = dst[1].data();
        double* d2 = dst[2].data(); double* d3 = dst[3].data();
        double* d4 = dst[4].data(); double* d5 = dst[5].data();
        double* d6 = dst[6].data(); double* d7 = dst[7].data();
        double* d8 = dst[8].data();

        // Interior rows: 100% branchless AVX2 + OpenMP
#if defined(_OPENMP)
        #pragma omp parallel for schedule(static) if(n >= 8192)
#endif
        for (int j = 1; j < ny - 1; ++j) {
            const std::size_t row   = static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
            const std::size_t row_s = static_cast<std::size_t>(j - 1) * static_cast<std::size_t>(stride);
            const std::size_t row_n = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(stride);

            int i = 1;
#if defined(__AVX2__)
            for (; i + 3 <= nx; i += 4) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t cs = row_s + static_cast<std::size_t>(i);
                const std::size_t cn = row_n + static_cast<std::size_t>(i);

                __m256d f0 = _mm256_loadu_pd(s0 + c);
                __m256d f1 = _mm256_loadu_pd(s1 + c - 1);
                __m256d f2 = _mm256_loadu_pd(s2 + cs);
                __m256d f3 = _mm256_loadu_pd(s3 + c + 1);
                __m256d f4 = _mm256_loadu_pd(s4 + cn);
                __m256d f5 = _mm256_loadu_pd(s5 + cs - 1);
                __m256d f6 = _mm256_loadu_pd(s6 + cs + 1);
                __m256d f7 = _mm256_loadu_pd(s7 + cn + 1);
                __m256d f8 = _mm256_loadu_pd(s8 + cn - 1);

                detail_lbm::trt_collide_avx2(f0, f1, f2, f3, f4, f5, f6, f7, f8,
                                             v_wp, v_wm, v_Fx, v_cpFx, v_cmFx);

                _mm256_storeu_pd(d0 + c, f0);
                _mm256_storeu_pd(d1 + c, f1);
                _mm256_storeu_pd(d2 + c, f2);
                _mm256_storeu_pd(d3 + c, f3);
                _mm256_storeu_pd(d4 + c, f4);
                _mm256_storeu_pd(d5 + c, f5);
                _mm256_storeu_pd(d6 + c, f6);
                _mm256_storeu_pd(d7 + c, f7);
                _mm256_storeu_pd(d8 + c, f8);
            }
#endif
            for (; i <= nx; ++i) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t cs = row_s + static_cast<std::size_t>(i);
                const std::size_t cn = row_n + static_cast<std::size_t>(i);
                double f0 = s0[c], f1 = s1[c - 1], f2 = s2[cs], f3 = s3[c + 1], f4 = s4[cn];
                double f5 = s5[cs - 1], f6 = s6[cs + 1], f7 = s7[cn + 1], f8 = s8[cn - 1];
                detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, Fx);
                d0[c] = f0; d1[c] = f1; d2[c] = f2; d3[c] = f3; d4[c] = f4;
                d5[c] = f5; d6[c] = f6; d7[c] = f7; d8[c] = f8;
            }
        }

        // Bottom wall row (j = 0): half-way bounce-back on f2, f5, f6
        {
            const std::size_t row = 0;
            const std::size_t row_n = static_cast<std::size_t>(stride);
            for (int i = 1; i <= nx; ++i) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t cn = row_n + static_cast<std::size_t>(i);
                double f0 = s0[c], f1 = s1[c - 1], f3 = s3[c + 1];
                double f2 = s4[c], f5 = s7[c], f6 = s8[c];
                double f4 = s4[cn], f7 = s7[cn + 1], f8 = s8[cn - 1];
                detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, Fx);
                d0[c] = f0; d1[c] = f1; d2[c] = f2; d3[c] = f3; d4[c] = f4;
                d5[c] = f5; d6[c] = f6; d7[c] = f7; d8[c] = f8;
            }
        }
        // Top wall row (j = ny - 1): half-way bounce-back on f4, f7, f8
        {
            const std::size_t row = static_cast<std::size_t>(ny - 1) * static_cast<std::size_t>(stride);
            const std::size_t row_s = static_cast<std::size_t>(ny - 2) * static_cast<std::size_t>(stride);
            for (int i = 1; i <= nx; ++i) {
                const std::size_t c = row + static_cast<std::size_t>(i);
                const std::size_t cs = row_s + static_cast<std::size_t>(i);
                double f0 = s0[c], f1 = s1[c - 1], f3 = s3[c + 1];
                double f2 = s2[cs], f5 = s5[cs - 1], f6 = s6[cs + 1];
                double f4 = s2[c], f7 = s5[c], f8 = s6[c];
                detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, Fx);
                d0[c] = f0; d1[c] = f1; d2[c] = f2; d3[c] = f3; d4[c] = f4;
                d5[c] = f5; d6[c] = f6; d7[c] = f7; d8[c] = f8;
            }
        }

        src.swap(dst);
    }
    const auto t1 = std::chrono::steady_clock::now();

    rho_out.resize(n);
    ux_out.resize(n);
    uy_out.resize(n);
    for (int j = 0; j < ny; ++j) {
        const std::size_t row_p = static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
        const std::size_t row_o = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        for (int i = 0; i < nx; ++i) {
            const std::size_t c = row_p + static_cast<std::size_t>(i + 1);
            const double r = src[0][c] + src[1][c] + src[2][c] + src[3][c] + src[4][c] +
                             src[5][c] + src[6][c] + src[7][c] + src[8][c];
            rho_out[row_o + static_cast<std::size_t>(i)] = r;
            ux_out[row_o + static_cast<std::size_t>(i)] =
                ((src[1][c] - src[3][c]) + (src[5][c] - src[6][c] - src[7][c] + src[8][c]) - 0.5 * Fx) / r;
            uy_out[row_o + static_cast<std::size_t>(i)] =
                ((src[2][c] - src[4][c]) + (src[5][c] + src[6][c] - src[7][c] - src[8][c])) / r;
        }
    }

    LbmSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = prob.steps;
    st.mlups = (static_cast<double>(n) * static_cast<double>(prob.steps)) / (st.elapsed_ms * 1e3);
    return st;
}

// ============================================================================
// Baseline v0: Scalar AoS D2Q9 TRT Karman Vortex Street (Re=100 Cylinder)
// ============================================================================
inline LbmSolveStats solve_v0_lbm_karman_scalar_aos(
    const oracle::LbmKarmanProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& ux_out,
    std::vector<double>& uy_out,
    std::vector<double>& cd_history,
    std::vector<double>& cl_history) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    const double tau_p = prob.tau();
    const double omega_p = 1.0 / tau_p;
    // TRT Lambda = 1/4 for optimal stability at Re=100
    const double tau_m = 0.5 + 0.25 / (tau_p - 0.5);
    const double omega_m = 1.0 / tau_m;
    const double U0 = prob.u_inlet;
    const double rho0 = prob.rho0;
    const double force_norm = 0.5 * rho0 * U0 * U0 * prob.diameter;

    std::vector<uint8_t> solid(n, 0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (prob.is_solid(i, j)) {
                solid[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i)] = 1;
            }
        }
    }

    std::vector<detail_lbm::BoundaryLink> links;
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const int idx = j * nx + i;
            if (solid[static_cast<std::size_t>(idx)]) continue;
            for (int q = 1; q < 9; ++q) {
                const int ni = i + detail_lbm::kCx[q];
                const int nj = (j + detail_lbm::kCy[q] + ny) % ny;
                if (ni >= 0 && ni < nx) {
                    const int nidx = nj * nx + ni;
                    if (solid[static_cast<std::size_t>(nidx)]) {
                        links.push_back({idx, nidx, q, detail_lbm::kOpp[q],
                                         static_cast<double>(detail_lbm::kCx[q]),
                                         static_cast<double>(detail_lbm::kCy[q])});
                    }
                }
            }
        }
    }

    struct Cell { double f[9]; };
    std::vector<Cell> src(n), dst(n);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i);
            if (solid[idx]) {
                detail_lbm::init_equilibrium_cell(rho0, 0.0, 0.0, src[idx].f);
            } else {
                detail_lbm::init_equilibrium_cell(rho0, U0, 0.0, src[idx].f);
            }
        }
    }

    cd_history.resize(static_cast<std::size_t>(prob.steps));
    cl_history.resize(static_cast<std::size_t>(prob.steps));

    const auto t0 = std::chrono::steady_clock::now();
    for (int step = 0; step < prob.steps; ++step) {
        // Momentum exchange + pre-populate bounce-back on solid neighbor slots
        double fx_sum = 0.0;
        double fy_sum = 0.0;
        for (const auto& lk : links) {
            const double fq = src[static_cast<std::size_t>(lk.fluid_idx)].f[lk.q];
            fx_sum += 2.0 * lk.cx * fq;
            fy_sum += 2.0 * lk.cy * fq;
            src[static_cast<std::size_t>(lk.solid_idx)].f[lk.opp] = fq;
        }
        cd_history[static_cast<std::size_t>(step)] = fx_sum / force_norm;
        cl_history[static_cast<std::size_t>(step)] = fy_sum / force_norm;

        // Interior pull-stream + TRT collide
        for (int j = 0; j < ny; ++j) {
            const int js = (j == 0) ? (ny - 1) : (j - 1);
            const int jn = (j == ny - 1) ? 0 : (j + 1);
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            const std::size_t row_s = static_cast<std::size_t>(js) * static_cast<std::size_t>(nx);
            const std::size_t row_n = static_cast<std::size_t>(jn) * static_cast<std::size_t>(nx);

            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t idx = row + static_cast<std::size_t>(i);
                if (solid[idx]) continue;

                double f0 = src[idx].f[0];
                double f1 = src[row + static_cast<std::size_t>(i - 1)].f[1];
                double f2 = src[row_s + static_cast<std::size_t>(i)].f[2];
                double f3 = src[row + static_cast<std::size_t>(i + 1)].f[3];
                double f4 = src[row_n + static_cast<std::size_t>(i)].f[4];
                double f5 = src[row_s + static_cast<std::size_t>(i - 1)].f[5];
                double f6 = src[row_s + static_cast<std::size_t>(i + 1)].f[6];
                double f7 = src[row_n + static_cast<std::size_t>(i + 1)].f[7];
                double f8 = src[row_n + static_cast<std::size_t>(i - 1)].f[8];

                detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);

                dst[idx].f[0] = f0; dst[idx].f[1] = f1; dst[idx].f[2] = f2;
                dst[idx].f[3] = f3; dst[idx].f[4] = f4; dst[idx].f[5] = f5;
                dst[idx].f[6] = f6; dst[idx].f[7] = f7; dst[idx].f[8] = f8;
            }
        }

        // Inlet (i = 0): Zou-He velocity BC (ux = U0, uy = 0) + TRT collide
        for (int j = 0; j < ny; ++j) {
            const int js = (j == 0) ? (ny - 1) : (j - 1);
            const int jn = (j == ny - 1) ? 0 : (j + 1);
            const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            const std::size_t idx_s = static_cast<std::size_t>(js) * static_cast<std::size_t>(nx);
            const std::size_t idx_n = static_cast<std::size_t>(jn) * static_cast<std::size_t>(nx);

            double f0 = src[idx].f[0];
            double f2 = src[idx_s].f[2];
            double f3 = src[idx + 1].f[3];
            double f4 = src[idx_n].f[4];
            double f6 = src[idx_s + 1].f[6];
            double f7 = src[idx_n + 1].f[7];

            const double rho_in = (f0 + f2 + f4 + 2.0 * (f3 + f6 + f7)) / (1.0 - U0);
            double f1 = f3 + (2.0 / 3.0) * rho_in * U0;
            double f5 = f7 - 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * U0;
            double f8 = f6 + 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * U0;

            detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);
            dst[idx].f[0] = f0; dst[idx].f[1] = f1; dst[idx].f[2] = f2;
            dst[idx].f[3] = f3; dst[idx].f[4] = f4; dst[idx].f[5] = f5;
            dst[idx].f[6] = f6; dst[idx].f[7] = f7; dst[idx].f[8] = f8;
        }

        // Outlet (i = nx - 1): Zou-He pressure BC (rho = rho0, uy = 0) + TRT collide
        for (int j = 0; j < ny; ++j) {
            const int js = (j == 0) ? (ny - 1) : (j - 1);
            const int jn = (j == ny - 1) ? 0 : (j + 1);
            const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(nx - 1);
            const std::size_t idx_s = static_cast<std::size_t>(js) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(nx - 1);
            const std::size_t idx_n = static_cast<std::size_t>(jn) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(nx - 1);

            double f0 = src[idx].f[0];
            double f1 = src[idx - 1].f[1];
            double f2 = src[idx_s].f[2];
            double f4 = src[idx_n].f[4];
            double f5 = src[idx_s - 1].f[5];
            double f8 = src[idx_n - 1].f[8];

            const double u_out = -1.0 + (f0 + f2 + f4 + 2.0 * (f1 + f5 + f8)) / rho0;
            double f3 = f1 - (2.0 / 3.0) * rho0 * u_out;
            double f7 = f5 + 0.5 * (f2 - f4) - (1.0 / 6.0) * rho0 * u_out;
            double f6 = f8 - 0.5 * (f2 - f4) - (1.0 / 6.0) * rho0 * u_out;

            detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);
            dst[idx].f[0] = f0; dst[idx].f[1] = f1; dst[idx].f[2] = f2;
            dst[idx].f[3] = f3; dst[idx].f[4] = f4; dst[idx].f[5] = f5;
            dst[idx].f[6] = f6; dst[idx].f[7] = f7; dst[idx].f[8] = f8;
        }

        src.swap(dst);
    }
    const auto t1 = std::chrono::steady_clock::now();

    rho_out.resize(n);
    ux_out.resize(n);
    uy_out.resize(n);
    for (std::size_t k = 0; k < n; ++k) {
        if (solid[k]) {
            rho_out[k] = rho0;
            ux_out[k] = 0.0;
            uy_out[k] = 0.0;
        } else {
            const auto& f = src[k].f;
            const double r = f[0] + f[1] + f[2] + f[3] + f[4] + f[5] + f[6] + f[7] + f[8];
            rho_out[k] = r;
            ux_out[k] = ((f[1] - f[3]) + (f[5] - f[6] - f[7] + f[8])) / r;
            uy_out[k] = ((f[2] - f[4]) + (f[5] + f[6] - f[7] - f[8])) / r;
        }
    }

    LbmSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = prob.steps;
    st.mlups = (static_cast<double>(n) * static_cast<double>(prob.steps)) / (st.elapsed_ms * 1e3);
    return st;
}

// ============================================================================
// Optimized v17: SoA AVX2 + FMA + OpenMP D2Q9 TRT Karman Vortex Street
// ============================================================================
inline LbmSolveStats solve_v17_lbm_karman_avx2_omp(
    const oracle::LbmKarmanProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& ux_out,
    std::vector<double>& uy_out,
    std::vector<double>& cd_history,
    std::vector<double>& cl_history) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    const double tau_p = prob.tau();
    const double omega_p = 1.0 / tau_p;
    const double tau_m = 0.5 + 0.25 / (tau_p - 0.5);
    const double omega_m = 1.0 / tau_m;
    const double U0 = prob.u_inlet;
    const double rho0 = prob.rho0;
    const double force_norm = 0.5 * rho0 * U0 * U0 * prob.diameter;

    std::vector<uint8_t> solid(n, 0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (prob.is_solid(i, j)) {
                solid[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i)] = 1;
            }
        }
    }

    std::vector<detail_lbm::BoundaryLink> links;
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const int idx = j * nx + i;
            if (solid[static_cast<std::size_t>(idx)]) continue;
            for (int q = 1; q < 9; ++q) {
                const int ni = i + detail_lbm::kCx[q];
                const int nj = (j + detail_lbm::kCy[q] + ny) % ny;
                if (ni >= 0 && ni < nx) {
                    const int nidx = nj * nx + ni;
                    if (solid[static_cast<std::size_t>(nidx)]) {
                        links.push_back({idx, nidx, q, detail_lbm::kOpp[q],
                                         static_cast<double>(detail_lbm::kCx[q]),
                                         static_cast<double>(detail_lbm::kCy[q])});
                    }
                }
            }
        }
    }

    // SoA with 2 periodic y-halo rows: row 0 = copy of j=ny-1, rows 1..ny = fluid, row ny+1 = copy of j=0
    const std::size_t n_soa = static_cast<std::size_t>(ny + 2) * static_cast<std::size_t>(nx);
    std::array<std::vector<double>, 9> src, dst;
    double feq_fluid[9], feq_solid[9];
    detail_lbm::init_equilibrium_cell(rho0, U0, 0.0, feq_fluid);
    detail_lbm::init_equilibrium_cell(rho0, 0.0, 0.0, feq_solid);

    for (int q = 0; q < 9; ++q) {
        src[q].assign(n_soa, feq_fluid[q]);
        dst[q].assign(n_soa, feq_fluid[q]);
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t idx_f = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i);
                const std::size_t idx_s = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i);
                src[q][idx_s] = solid[idx_f] ? feq_solid[q] : feq_fluid[q];
            }
        }
    }

    // Remap links to padded SoA indices (row shifted by +1)
    std::vector<detail_lbm::BoundaryLink> soa_links;
    soa_links.reserve(links.size());
    for (const auto& lk : links) {
        const int fj = lk.fluid_idx / nx;
        const int fi = lk.fluid_idx % nx;
        const int sj = lk.solid_idx / nx;
        const int si = lk.solid_idx % nx;
        soa_links.push_back({(fj + 1) * nx + fi, (sj + 1) * nx + si, lk.q, lk.opp, lk.cx, lk.cy});
    }

    cd_history.resize(static_cast<std::size_t>(prob.steps));
    cl_history.resize(static_cast<std::size_t>(prob.steps));

#if defined(__AVX2__)
    const __m256d v_wp   = _mm256_set1_pd(omega_p);
    const __m256d v_wm   = _mm256_set1_pd(omega_m);
    const __m256d v_zero = _mm256_setzero_pd();
#endif

    const auto t0 = std::chrono::steady_clock::now();
#if defined(_OPENMP)
    #pragma omp parallel if(n >= 12000)
#endif
    {
        for (int step = 0; step < prob.steps; ++step) {
            auto& cur_src = ((step & 1) == 0) ? src : dst;
            auto& cur_dst = ((step & 1) == 0) ? dst : src;

#if defined(_OPENMP)
            #pragma omp single
#endif
            {
                // 1. Momentum exchange + bounce-back injection into solid neighbor slots
                double fx_sum = 0.0;
                double fy_sum = 0.0;
                for (const auto& lk : soa_links) {
                    const double fq = cur_src[static_cast<std::size_t>(lk.q)][static_cast<std::size_t>(lk.fluid_idx)];
                    fx_sum += 2.0 * lk.cx * fq;
                    fy_sum += 2.0 * lk.cy * fq;
                    cur_src[static_cast<std::size_t>(lk.opp)][static_cast<std::size_t>(lk.solid_idx)] = fq;
                }
                cd_history[static_cast<std::size_t>(step)] = fx_sum / force_norm;
                cl_history[static_cast<std::size_t>(step)] = fy_sum / force_norm;

                // 2. Periodic y-halo rows (only directions with cy != 0)
                for (int q : {2, 5, 6}) {
                    std::copy_n(cur_src[q].data() + static_cast<std::size_t>(ny) * static_cast<std::size_t>(nx),
                                static_cast<std::size_t>(nx), cur_src[q].data());
                }
                for (int q : {4, 7, 8}) {
                    std::copy_n(cur_src[q].data() + static_cast<std::size_t>(nx),
                                static_cast<std::size_t>(nx),
                                cur_src[q].data() + static_cast<std::size_t>(ny + 1) * static_cast<std::size_t>(nx));
                }
            } // implicit barrier after single

            const double* s0 = cur_src[0].data(); const double* s1 = cur_src[1].data();
            const double* s2 = cur_src[2].data(); const double* s3 = cur_src[3].data();
            const double* s4 = cur_src[4].data(); const double* s5 = cur_src[5].data();
            const double* s6 = cur_src[6].data(); const double* s7 = cur_src[7].data();
            const double* s8 = cur_src[8].data();

            double* d0 = cur_dst[0].data(); double* d1 = cur_dst[1].data();
            double* d2 = cur_dst[2].data(); double* d3 = cur_dst[3].data();
            double* d4 = cur_dst[4].data(); double* d5 = cur_dst[5].data();
            double* d6 = cur_dst[6].data(); double* d7 = cur_dst[7].data();
            double* d8 = cur_dst[8].data();

            // 3. Branchless AVX2 + OpenMP pull-stream + TRT collide across all rows
#if defined(_OPENMP)
            #pragma omp for schedule(static)
#endif
            for (int j = 0; j < ny; ++j) {
                const std::size_t row   = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(nx);
                const std::size_t row_s = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                const std::size_t row_n = static_cast<std::size_t>(j + 2) * static_cast<std::size_t>(nx);

                int i = 1;
#if defined(__AVX2__)
                for (; i + 3 < nx - 1; i += 4) {
                    const std::size_t c  = row + static_cast<std::size_t>(i);
                    const std::size_t cs = row_s + static_cast<std::size_t>(i);
                    const std::size_t cn = row_n + static_cast<std::size_t>(i);

                    __m256d f0 = _mm256_loadu_pd(s0 + c);
                    __m256d f1 = _mm256_loadu_pd(s1 + c - 1);
                    __m256d f2 = _mm256_loadu_pd(s2 + cs);
                    __m256d f3 = _mm256_loadu_pd(s3 + c + 1);
                    __m256d f4 = _mm256_loadu_pd(s4 + cn);
                    __m256d f5 = _mm256_loadu_pd(s5 + cs - 1);
                    __m256d f6 = _mm256_loadu_pd(s6 + cs + 1);
                    __m256d f7 = _mm256_loadu_pd(s7 + cn + 1);
                    __m256d f8 = _mm256_loadu_pd(s8 + cn - 1);

                    detail_lbm::trt_collide_avx2(f0, f1, f2, f3, f4, f5, f6, f7, f8,
                                                 v_wp, v_wm, v_zero, v_zero, v_zero);

                    _mm256_storeu_pd(d0 + c, f0);
                    _mm256_storeu_pd(d1 + c, f1);
                    _mm256_storeu_pd(d2 + c, f2);
                    _mm256_storeu_pd(d3 + c, f3);
                    _mm256_storeu_pd(d4 + c, f4);
                    _mm256_storeu_pd(d5 + c, f5);
                    _mm256_storeu_pd(d6 + c, f6);
                    _mm256_storeu_pd(d7 + c, f7);
                    _mm256_storeu_pd(d8 + c, f8);
                }
#endif
                for (; i < nx - 1; ++i) {
                    const std::size_t c  = row + static_cast<std::size_t>(i);
                    const std::size_t cs = row_s + static_cast<std::size_t>(i);
                    const std::size_t cn = row_n + static_cast<std::size_t>(i);
                    double f0 = s0[c], f1 = s1[c - 1], f2 = s2[cs], f3 = s3[c + 1], f4 = s4[cn];
                    double f5 = s5[cs - 1], f6 = s6[cs + 1], f7 = s7[cn + 1], f8 = s8[cn - 1];
                    detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);
                    d0[c] = f0; d1[c] = f1; d2[c] = f2; d3[c] = f3; d4[c] = f4;
                    d5[c] = f5; d6[c] = f6; d7[c] = f7; d8[c] = f8;
                }

                // Inlet (i = 0): Zou-He velocity BC (ux = U0, uy = 0)
                {
                    double f0 = s0[row];
                    double f2 = s2[row_s];
                    double f3 = s3[row + 1];
                    double f4 = s4[row_n];
                    double f6 = s6[row_s + 1];
                    double f7 = s7[row_n + 1];
                    const double rho_in = (f0 + f2 + f4 + 2.0 * (f3 + f6 + f7)) / (1.0 - U0);
                    double f1 = f3 + (2.0 / 3.0) * rho_in * U0;
                    double f5 = f7 - 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * U0;
                    double f8 = f6 + 0.5 * (f2 - f4) + (1.0 / 6.0) * rho_in * U0;
                    detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);
                    d0[row] = f0; d1[row] = f1; d2[row] = f2; d3[row] = f3; d4[row] = f4;
                    d5[row] = f5; d6[row] = f6; d7[row] = f7; d8[row] = f8;
                }

                // Outlet (i = nx - 1): Zou-He pressure BC (rho = rho0, uy = 0)
                {
                    const std::size_t ce  = row + static_cast<std::size_t>(nx - 1);
                    const std::size_t ces = row_s + static_cast<std::size_t>(nx - 1);
                    const std::size_t cen = row_n + static_cast<std::size_t>(nx - 1);
                    double f0 = s0[ce];
                    double f1 = s1[ce - 1];
                    double f2 = s2[ces];
                    double f4 = s4[cen];
                    double f5 = s5[ces - 1];
                    double f8 = s8[cen - 1];
                    const double u_out = -1.0 + (f0 + f2 + f4 + 2.0 * (f1 + f5 + f8)) / rho0;
                    double f3 = f1 - (2.0 / 3.0) * rho0 * u_out;
                    double f7 = f5 + 0.5 * (f2 - f4) - (1.0 / 6.0) * rho0 * u_out;
                    double f6 = f8 - 0.5 * (f2 - f4) - (1.0 / 6.0) * rho0 * u_out;
                    detail_lbm::trt_collide_scalar(f0, f1, f2, f3, f4, f5, f6, f7, f8, omega_p, omega_m, 0.0);
                    d0[ce] = f0; d1[ce] = f1; d2[ce] = f2; d3[ce] = f3; d4[ce] = f4;
                    d5[ce] = f5; d6[ce] = f6; d7[ce] = f7; d8[ce] = f8;
                }
            } // implicit barrier after omp for
        }
    }
    const auto t1 = std::chrono::steady_clock::now();
    if ((prob.steps & 1) != 0) {
        src.swap(dst);
    }

    rho_out.resize(n);
    ux_out.resize(n);
    uy_out.resize(n);
    for (int j = 0; j < ny; ++j) {
        const std::size_t row_s = static_cast<std::size_t>(j + 1) * static_cast<std::size_t>(nx);
        const std::size_t row_o = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        for (int i = 0; i < nx; ++i) {
            const std::size_t o = row_o + static_cast<std::size_t>(i);
            if (solid[o]) {
                rho_out[o] = rho0;
                ux_out[o] = 0.0;
                uy_out[o] = 0.0;
            } else {
                const std::size_t c = row_s + static_cast<std::size_t>(i);
                const double r = src[0][c] + src[1][c] + src[2][c] + src[3][c] + src[4][c] +
                                 src[5][c] + src[6][c] + src[7][c] + src[8][c];
                rho_out[o] = r;
                ux_out[o] = ((src[1][c] - src[3][c]) + (src[5][c] - src[6][c] - src[7][c] + src[8][c])) / r;
                uy_out[o] = ((src[2][c] - src[4][c]) + (src[5][c] + src[6][c] - src[7][c] - src[8][c])) / r;
            }
        }
    }

    LbmSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = prob.steps;
    st.mlups = (static_cast<double>(n) * static_cast<double>(prob.steps)) / (st.elapsed_ms * 1e3);
    return st;
}

} // namespace northstar::solvers
