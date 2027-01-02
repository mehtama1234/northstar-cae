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

struct Elasto3DStats {
    int steps = 0;
    double elapsed_ms = 0.0;
    double mcells_per_sec = 0.0;
    double energy_initial = 0.0;
    double energy_final = 0.0;
    double energy_max_rel_drift = 0.0;
    std::vector<double> energy_history;
};

namespace detail_elasto3d {

// Initialize a fully 3D localized Gaussian velocity wave packet (excites all 9 fields)
inline void init_3d_wave_packet(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& f) {
    const std::size_t N = prob.n_cells();
    f.resize(N, 0.0);
    const double cx = 0.5 * static_cast<double>(prob.nx);
    const double cy = 0.5 * static_cast<double>(prob.ny);
    const double cz = 0.5 * static_cast<double>(prob.nz);
    const double inv_2w2 = 1.0 / (2.0 * 2.5 * 2.5);

    for (int k = 0; k < prob.nz; ++k) {
        const double dz = static_cast<double>(k) - cz;
        for (int j = 0; j < prob.ny; ++j) {
            const double dy = static_cast<double>(j) - cy;
            for (int i = 0; i < prob.nx; ++i) {
                const double dx = static_cast<double>(i) - cx;
                const double r2 = dx * dx + dy * dy + dz * dz;
                const double g = std::exp(-r2 * inv_2w2);
                const std::size_t id = prob.idx(i, j, k);
                f.vx[id] = 1.0 * g;
                f.vy[id] = 0.6 * g * std::sin(0.35 * dx);
                f.vz[id] = -0.5 * g * std::sin(0.35 * dy);
            }
        }
    }
}

// One scalar Virieux velocity update: v^{n+1/2} = v^{n-1/2} + (dt/rho) * D(sigma^n)
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((noinline, optimize("no-tree-vectorize")))
#endif
inline void step_velocity_scalar(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& f,
    double c_v) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* __restrict sxx = f.sxx.data();
    const double* __restrict syy = f.syy.data();
    const double* __restrict szz = f.szz.data();
    const double* __restrict sxy = f.sxy.data();
    const double* __restrict sxz = f.sxz.data();
    const double* __restrict syz = f.syz.data();
    double* __restrict vx = f.vx.data();
    double* __restrict vy = f.vy.data();
    double* __restrict vz = f.vz.data();

    for (int k = 0; k < nz; ++k) {
        const std::size_t k0 = static_cast<std::size_t>(k) * s_k;
        const std::size_t km = static_cast<std::size_t>((k == 0) ? nz - 1 : k - 1) * s_k;
        const std::size_t kp = static_cast<std::size_t>((k == nz - 1) ? 0 : k + 1) * s_k;

        for (int j = 0; j < ny; ++j) {
            const std::size_t j0 = static_cast<std::size_t>(j) * s_j;
            const std::size_t jm = static_cast<std::size_t>((j == 0) ? ny - 1 : j - 1) * s_j;
            const std::size_t jp = static_cast<std::size_t>((j == ny - 1) ? 0 : j + 1) * s_j;

            const std::size_t row = k0 + j0;
            const std::size_t row_jm = k0 + jm;
            const std::size_t row_jp = k0 + jp;
            const std::size_t row_km = km + j0;
            const std::size_t row_kp = kp + j0;

            for (int i = 0; i < nx; ++i) {
                const int im = (i == 0) ? nx - 1 : i - 1;
                const int ip = (i == nx - 1) ? 0 : i + 1;
                const std::size_t c = row + static_cast<std::size_t>(i);

                const double dsxx_dx = sxx[row + static_cast<std::size_t>(ip)] - sxx[c];
                const double dsxy_dy = sxy[c] - sxy[row_jm + static_cast<std::size_t>(i)];
                const double dsxz_dz = sxz[c] - sxz[row_km + static_cast<std::size_t>(i)];
                vx[c] += c_v * (dsxx_dx + dsxy_dy + dsxz_dz);

                const double dsxy_dx = sxy[c] - sxy[row + static_cast<std::size_t>(im)];
                const double dsyy_dy = syy[row_jp + static_cast<std::size_t>(i)] - syy[c];
                const double dsyz_dz = syz[c] - syz[row_km + static_cast<std::size_t>(i)];
                vy[c] += c_v * (dsxy_dx + dsyy_dy + dsyz_dz);

                const double dsxz_dx = sxz[c] - sxz[row + static_cast<std::size_t>(im)];
                const double dsyz_dy = syz[c] - syz[row_jm + static_cast<std::size_t>(i)];
                const double dszz_dz = szz[row_kp + static_cast<std::size_t>(i)] - szz[c];
                vz[c] += c_v * (dsxz_dx + dsyz_dy + dszz_dz);
            }
        }
    }
}

// One scalar Virieux stress update: sigma^{n+1} = sigma^n + dt * C * E(v^{n+1/2})
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((noinline, optimize("no-tree-vectorize")))
#endif
inline void step_stress_scalar(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& f,
    double c_l2m,
    double c_lam,
    double c_mu) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* __restrict vx = f.vx.data();
    const double* __restrict vy = f.vy.data();
    const double* __restrict vz = f.vz.data();
    double* __restrict sxx = f.sxx.data();
    double* __restrict syy = f.syy.data();
    double* __restrict szz = f.szz.data();
    double* __restrict sxy = f.sxy.data();
    double* __restrict sxz = f.sxz.data();
    double* __restrict syz = f.syz.data();

    for (int k = 0; k < nz; ++k) {
        const std::size_t k0 = static_cast<std::size_t>(k) * s_k;
        const std::size_t km = static_cast<std::size_t>((k == 0) ? nz - 1 : k - 1) * s_k;
        const std::size_t kp = static_cast<std::size_t>((k == nz - 1) ? 0 : k + 1) * s_k;

        for (int j = 0; j < ny; ++j) {
            const std::size_t j0 = static_cast<std::size_t>(j) * s_j;
            const std::size_t jm = static_cast<std::size_t>((j == 0) ? ny - 1 : j - 1) * s_j;
            const std::size_t jp = static_cast<std::size_t>((j == ny - 1) ? 0 : j + 1) * s_j;

            const std::size_t row = k0 + j0;
            const std::size_t row_jm = k0 + jm;
            const std::size_t row_jp = k0 + jp;
            const std::size_t row_km = km + j0;
            const std::size_t row_kp = kp + j0;

            for (int i = 0; i < nx; ++i) {
                const int im = (i == 0) ? nx - 1 : i - 1;
                const int ip = (i == nx - 1) ? 0 : i + 1;
                const std::size_t c = row + static_cast<std::size_t>(i);

                const double dvx_dx = vx[c] - vx[row + static_cast<std::size_t>(im)];
                const double dvy_dy = vy[c] - vy[row_jm + static_cast<std::size_t>(i)];
                const double dvz_dz = vz[c] - vz[row_km + static_cast<std::size_t>(i)];

                sxx[c] += c_l2m * dvx_dx + c_lam * (dvy_dy + dvz_dz);
                syy[c] += c_l2m * dvy_dy + c_lam * (dvx_dx + dvz_dz);
                szz[c] += c_l2m * dvz_dz + c_lam * (dvx_dx + dvy_dy);

                const double dvx_dy = vx[row_jp + static_cast<std::size_t>(i)] - vx[c];
                const double dvy_dx = vy[row + static_cast<std::size_t>(ip)] - vy[c];
                sxy[c] += c_mu * (dvx_dy + dvy_dx);

                const double dvx_dz = vx[row_kp + static_cast<std::size_t>(i)] - vx[c];
                const double dvz_dx = vz[row + static_cast<std::size_t>(ip)] - vz[c];
                sxz[c] += c_mu * (dvx_dz + dvz_dx);

                const double dvy_dz = vy[row_kp + static_cast<std::size_t>(i)] - vy[c];
                const double dvz_dy = vz[row_jp + static_cast<std::size_t>(i)] - vz[c];
                syz[c] += c_mu * (dvy_dz + dvz_dy);
            }
        }
    }
}

// AVX2+FMA+OpenMP velocity step (must be invoked inside an omp parallel region)
inline void step_velocity_avx2_in_parallel(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& f,
    double c_v) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* __restrict sxx = f.sxx.data();
    const double* __restrict syy = f.syy.data();
    const double* __restrict szz = f.szz.data();
    const double* __restrict sxy = f.sxy.data();
    const double* __restrict sxz = f.sxz.data();
    const double* __restrict syz = f.syz.data();
    double* __restrict vx = f.vx.data();
    double* __restrict vy = f.vy.data();
    double* __restrict vz = f.vz.data();

#if defined(__AVX2__)
    const __m256d v_cv = _mm256_set1_pd(c_v);
#endif

#if defined(_OPENMP)
    #pragma omp for schedule(static)
#endif
    for (int k = 0; k < nz; ++k) {
        const std::size_t k0 = static_cast<std::size_t>(k) * s_k;
        const std::size_t km = static_cast<std::size_t>((k == 0) ? nz - 1 : k - 1) * s_k;
        const std::size_t kp = static_cast<std::size_t>((k == nz - 1) ? 0 : k + 1) * s_k;

        for (int j = 0; j < ny; ++j) {
            const std::size_t j0 = static_cast<std::size_t>(j) * s_j;
            const std::size_t jm = static_cast<std::size_t>((j == 0) ? ny - 1 : j - 1) * s_j;
            const std::size_t jp = static_cast<std::size_t>((j == ny - 1) ? 0 : j + 1) * s_j;

            const std::size_t row = k0 + j0;
            const std::size_t row_jm = k0 + jm;
            const std::size_t row_jp = k0 + jp;
            const std::size_t row_km = km + j0;
            const std::size_t row_kp = kp + j0;

            // i = 0 (periodic wrap im = nx - 1)
            {
                const std::size_t c = row;
                const std::size_t im = row + static_cast<std::size_t>(nx - 1);
                vx[c] += c_v * ((sxx[row + 1] - sxx[c]) + (sxy[c] - sxy[row_jm]) + (sxz[c] - sxz[row_km]));
                vy[c] += c_v * ((sxy[c] - sxy[im]) + (syy[row_jp] - syy[c]) + (syz[c] - syz[row_km]));
                vz[c] += c_v * ((sxz[c] - sxz[im]) + (syz[c] - syz[row_jm]) + (szz[row_kp] - szz[c]));
            }

            int i = 1;
#if defined(__AVX2__)
            for (; i + 3 < nx - 1; i += 4) {
                const std::size_t u = static_cast<std::size_t>(i);
                const std::size_t c = row + u;

                const __m256d sxx_c = _mm256_loadu_pd(sxx + c);
                const __m256d sxx_p = _mm256_loadu_pd(sxx + c + 1);
                const __m256d sxy_c = _mm256_loadu_pd(sxy + c);
                const __m256d sxy_jm = _mm256_loadu_pd(sxy + row_jm + u);
                const __m256d sxz_c = _mm256_loadu_pd(sxz + c);
                const __m256d sxz_km = _mm256_loadu_pd(sxz + row_km + u);
                const __m256d sum_x = _mm256_add_pd(
                    _mm256_add_pd(_mm256_sub_pd(sxx_p, sxx_c), _mm256_sub_pd(sxy_c, sxy_jm)),
                    _mm256_sub_pd(sxz_c, sxz_km));
                _mm256_storeu_pd(vx + c, _mm256_fmadd_pd(v_cv, sum_x, _mm256_loadu_pd(vx + c)));

                const __m256d sxy_im = _mm256_loadu_pd(sxy + c - 1);
                const __m256d syy_c = _mm256_loadu_pd(syy + c);
                const __m256d syy_jp = _mm256_loadu_pd(syy + row_jp + u);
                const __m256d syz_c = _mm256_loadu_pd(syz + c);
                const __m256d syz_km = _mm256_loadu_pd(syz + row_km + u);
                const __m256d sum_y = _mm256_add_pd(
                    _mm256_add_pd(_mm256_sub_pd(sxy_c, sxy_im), _mm256_sub_pd(syy_jp, syy_c)),
                    _mm256_sub_pd(syz_c, syz_km));
                _mm256_storeu_pd(vy + c, _mm256_fmadd_pd(v_cv, sum_y, _mm256_loadu_pd(vy + c)));

                const __m256d sxz_im = _mm256_loadu_pd(sxz + c - 1);
                const __m256d syz_jm = _mm256_loadu_pd(syz + row_jm + u);
                const __m256d szz_c = _mm256_loadu_pd(szz + c);
                const __m256d szz_kp = _mm256_loadu_pd(szz + row_kp + u);
                const __m256d sum_z = _mm256_add_pd(
                    _mm256_add_pd(_mm256_sub_pd(sxz_c, sxz_im), _mm256_sub_pd(syz_c, syz_jm)),
                    _mm256_sub_pd(szz_kp, szz_c));
                _mm256_storeu_pd(vz + c, _mm256_fmadd_pd(v_cv, sum_z, _mm256_loadu_pd(vz + c)));
            }
#endif
            for (; i < nx - 1; ++i) {
                const std::size_t u = static_cast<std::size_t>(i);
                const std::size_t c = row + u;
                vx[c] += c_v * ((sxx[c + 1] - sxx[c]) + (sxy[c] - sxy[row_jm + u]) + (sxz[c] - sxz[row_km + u]));
                vy[c] += c_v * ((sxy[c] - sxy[c - 1]) + (syy[row_jp + u] - syy[c]) + (syz[c] - syz[row_km + u]));
                vz[c] += c_v * ((sxz[c] - sxz[c - 1]) + (syz[c] - syz[row_jm + u]) + (szz[row_kp + u] - szz[c]));
            }
            {
                const std::size_t u = static_cast<std::size_t>(nx - 1);
                const std::size_t c = row + u;
                vx[c] += c_v * ((sxx[row] - sxx[c]) + (sxy[c] - sxy[row_jm + u]) + (sxz[c] - sxz[row_km + u]));
                vy[c] += c_v * ((sxy[c] - sxy[c - 1]) + (syy[row_jp + u] - syy[c]) + (syz[c] - syz[row_km + u]));
                vz[c] += c_v * ((sxz[c] - sxz[c - 1]) + (syz[c] - syz[row_jm + u]) + (szz[row_kp + u] - szz[c]));
            }
        }
    }
}

// AVX2+FMA+OpenMP stress step (must be invoked inside an omp parallel region)
inline void step_stress_avx2_in_parallel(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& f,
    double c_l2m,
    double c_lam,
    double c_mu) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t s_j = static_cast<std::size_t>(nx);
    const std::size_t s_k = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* __restrict vx = f.vx.data();
    const double* __restrict vy = f.vy.data();
    const double* __restrict vz = f.vz.data();
    double* __restrict sxx = f.sxx.data();
    double* __restrict syy = f.syy.data();
    double* __restrict szz = f.szz.data();
    double* __restrict sxy = f.sxy.data();
    double* __restrict sxz = f.sxz.data();
    double* __restrict syz = f.syz.data();

#if defined(__AVX2__)
    const __m256d v_l2m = _mm256_set1_pd(c_l2m);
    const __m256d v_lam = _mm256_set1_pd(c_lam);
    const __m256d v_mu = _mm256_set1_pd(c_mu);
#endif

#if defined(_OPENMP)
    #pragma omp for schedule(static)
#endif
    for (int k = 0; k < nz; ++k) {
        const std::size_t k0 = static_cast<std::size_t>(k) * s_k;
        const std::size_t km = static_cast<std::size_t>((k == 0) ? nz - 1 : k - 1) * s_k;
        const std::size_t kp = static_cast<std::size_t>((k == nz - 1) ? 0 : k + 1) * s_k;

        for (int j = 0; j < ny; ++j) {
            const std::size_t j0 = static_cast<std::size_t>(j) * s_j;
            const std::size_t jm = static_cast<std::size_t>((j == 0) ? ny - 1 : j - 1) * s_j;
            const std::size_t jp = static_cast<std::size_t>((j == ny - 1) ? 0 : j + 1) * s_j;

            const std::size_t row = k0 + j0;
            const std::size_t row_jm = k0 + jm;
            const std::size_t row_jp = k0 + jp;
            const std::size_t row_km = km + j0;
            const std::size_t row_kp = kp + j0;

            // i = 0
            {
                const std::size_t c = row;
                const std::size_t im = row + static_cast<std::size_t>(nx - 1);
                const double dvx_dx = vx[c] - vx[im];
                const double dvy_dy = vy[c] - vy[row_jm];
                const double dvz_dz = vz[c] - vz[row_km];
                sxx[c] += c_l2m * dvx_dx + c_lam * (dvy_dy + dvz_dz);
                syy[c] += c_l2m * dvy_dy + c_lam * (dvx_dx + dvz_dz);
                szz[c] += c_l2m * dvz_dz + c_lam * (dvx_dx + dvy_dy);
                sxy[c] += c_mu * ((vx[row_jp] - vx[c]) + (vy[row + 1] - vy[c]));
                sxz[c] += c_mu * ((vx[row_kp] - vx[c]) + (vz[row + 1] - vz[c]));
                syz[c] += c_mu * ((vy[row_kp] - vy[c]) + (vz[row_jp] - vz[c]));
            }

            int i = 1;
#if defined(__AVX2__)
            for (; i + 3 < nx - 1; i += 4) {
                const std::size_t u = static_cast<std::size_t>(i);
                const std::size_t c = row + u;

                const __m256d vx_c = _mm256_loadu_pd(vx + c);
                const __m256d vy_c = _mm256_loadu_pd(vy + c);
                const __m256d vz_c = _mm256_loadu_pd(vz + c);

                const __m256d dvx_dx = _mm256_sub_pd(vx_c, _mm256_loadu_pd(vx + c - 1));
                const __m256d dvy_dy = _mm256_sub_pd(vy_c, _mm256_loadu_pd(vy + row_jm + u));
                const __m256d dvz_dz = _mm256_sub_pd(vz_c, _mm256_loadu_pd(vz + row_km + u));

                _mm256_storeu_pd(
                    sxx + c,
                    _mm256_fmadd_pd(v_lam, _mm256_add_pd(dvy_dy, dvz_dz),
                                    _mm256_fmadd_pd(v_l2m, dvx_dx, _mm256_loadu_pd(sxx + c))));
                _mm256_storeu_pd(
                    syy + c,
                    _mm256_fmadd_pd(v_lam, _mm256_add_pd(dvx_dx, dvz_dz),
                                    _mm256_fmadd_pd(v_l2m, dvy_dy, _mm256_loadu_pd(syy + c))));
                _mm256_storeu_pd(
                    szz + c,
                    _mm256_fmadd_pd(v_lam, _mm256_add_pd(dvx_dx, dvy_dy),
                                    _mm256_fmadd_pd(v_l2m, dvz_dz, _mm256_loadu_pd(szz + c))));

                const __m256d dvx_dy = _mm256_sub_pd(_mm256_loadu_pd(vx + row_jp + u), vx_c);
                const __m256d dvy_dx = _mm256_sub_pd(_mm256_loadu_pd(vy + c + 1), vy_c);
                _mm256_storeu_pd(sxy + c, _mm256_fmadd_pd(v_mu, _mm256_add_pd(dvx_dy, dvy_dx), _mm256_loadu_pd(sxy + c)));

                const __m256d dvx_dz = _mm256_sub_pd(_mm256_loadu_pd(vx + row_kp + u), vx_c);
                const __m256d dvz_dx = _mm256_sub_pd(_mm256_loadu_pd(vz + c + 1), vz_c);
                _mm256_storeu_pd(sxz + c, _mm256_fmadd_pd(v_mu, _mm256_add_pd(dvx_dz, dvz_dx), _mm256_loadu_pd(sxz + c)));

                const __m256d dvy_dz = _mm256_sub_pd(_mm256_loadu_pd(vy + row_kp + u), vy_c);
                const __m256d dvz_dy = _mm256_sub_pd(_mm256_loadu_pd(vz + row_jp + u), vz_c);
                _mm256_storeu_pd(syz + c, _mm256_fmadd_pd(v_mu, _mm256_add_pd(dvy_dz, dvz_dy), _mm256_loadu_pd(syz + c)));
            }
#endif
            for (; i < nx - 1; ++i) {
                const std::size_t u = static_cast<std::size_t>(i);
                const std::size_t c = row + u;
                const double dvx_dx = vx[c] - vx[c - 1];
                const double dvy_dy = vy[c] - vy[row_jm + u];
                const double dvz_dz = vz[c] - vz[row_km + u];
                sxx[c] += c_l2m * dvx_dx + c_lam * (dvy_dy + dvz_dz);
                syy[c] += c_l2m * dvy_dy + c_lam * (dvx_dx + dvz_dz);
                szz[c] += c_l2m * dvz_dz + c_lam * (dvx_dx + dvy_dy);
                sxy[c] += c_mu * ((vx[row_jp + u] - vx[c]) + (vy[c + 1] - vy[c]));
                sxz[c] += c_mu * ((vx[row_kp + u] - vx[c]) + (vz[c + 1] - vz[c]));
                syz[c] += c_mu * ((vy[row_kp + u] - vy[c]) + (vz[row_jp + u] - vz[c]));
            }
            {
                const std::size_t u = static_cast<std::size_t>(nx - 1);
                const std::size_t c = row + u;
                const double dvx_dx = vx[c] - vx[c - 1];
                const double dvy_dy = vy[c] - vy[row_jm + u];
                const double dvz_dz = vz[c] - vz[row_km + u];
                sxx[c] += c_l2m * dvx_dx + c_lam * (dvy_dy + dvz_dz);
                syy[c] += c_l2m * dvy_dy + c_lam * (dvx_dx + dvz_dz);
                szz[c] += c_l2m * dvz_dz + c_lam * (dvx_dx + dvy_dy);
                sxy[c] += c_mu * ((vx[row_jp + u] - vx[c]) + (vy[row] - vy[c]));
                sxz[c] += c_mu * ((vx[row_kp + u] - vx[c]) + (vz[row] - vz[c]));
                syz[c] += c_mu * ((vy[row_kp + u] - vy[c]) + (vz[row_jp + u] - vz[c]));
            }
        }
    }
}

// Parabolic 3-point sub-timestep peak time interpolation
inline double peak_time_parabolic(const std::vector<double>& trace, double dt) noexcept {
    if (trace.size() < 3) return 0.0;
    std::size_t best = 1;
    double best_val = trace[1];
    for (std::size_t n = 1; n + 1 < trace.size(); ++n) {
        if (trace[n] > best_val) {
            best_val = trace[n];
            best = n;
        }
    }
    const double ym = trace[best - 1];
    const double y0 = trace[best];
    const double yp = trace[best + 1];
    const double denom = ym - 2.0 * y0 + yp;
    double delta = 0.0;
    if (std::abs(denom) > 1.0e-30) {
        delta = 0.5 * (ym - yp) / denom;
        delta = std::clamp(delta, -0.5, 0.5);
    }
    return (static_cast<double>(best) + delta) * dt;
}

} // namespace detail_elasto3d

// ============================================================================
// v0 Scalar 3D Virieux Leapfrog Baseline (single-threaded, no SIMD)
// ============================================================================
inline Elasto3DStats solve_v24_elastodynamics_scalar(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& fields,
    int steps = 200,
    bool record_energy = true) {
    detail_elasto3d::init_3d_wave_packet(prob, fields);
    const double dt = prob.dt();
    const double inv_h = 1.0 / prob.h;
    const double c_v = dt * inv_h / prob.rho;
    const double lam = prob.lambda();
    const double mu = prob.mu();
    const double c_l2m = dt * inv_h * (lam + 2.0 * mu);
    const double c_lam = dt * inv_h * lam;
    const double c_mu = dt * inv_h * mu;

    Elasto3DStats st;
    st.steps = steps;
    northstar::oracle::Elastodynamics3DFields stress_prev;

    const auto t0 = std::chrono::steady_clock::now();
    for (int n = 0; n < steps; ++n) {
        detail_elasto3d::step_velocity_scalar(prob, fields, c_v);
        const bool sample_e = record_energy && (n == 0 || n == steps - 1 || (n % 20 == 0));
        if (sample_e) {
            stress_prev = fields;
        }
        detail_elasto3d::step_stress_scalar(prob, fields, c_l2m, c_lam, c_mu);
        if (sample_e) {
            const double E = northstar::oracle::compute_elastodynamic_symplectic_energy(
                prob, fields, stress_prev, fields);
            st.energy_history.push_back(E);
        }
    }
    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.mcells_per_sec =
        (static_cast<double>(prob.n_cells()) * static_cast<double>(steps)) / (st.elapsed_ms * 1.0e3);

    if (!st.energy_history.empty()) {
        st.energy_initial = st.energy_history.front();
        st.energy_final = st.energy_history.back();
        double max_d = 0.0;
        for (double e : st.energy_history) {
            max_d = std::max(max_d, std::abs(e - st.energy_initial) / st.energy_initial);
        }
        st.energy_max_rel_drift = max_d;
    }
    return st;
}

// ============================================================================
// v24 AVX2+FMA+OpenMP 3D Virieux Leapfrog Solver
// ============================================================================
inline Elasto3DStats solve_v24_elastodynamics_avx2(
    const northstar::oracle::Elastodynamics3DProblem& prob,
    northstar::oracle::Elastodynamics3DFields& fields,
    int steps = 200,
    bool record_energy = true) {
    detail_elasto3d::init_3d_wave_packet(prob, fields);
    const double dt = prob.dt();
    const double inv_h = 1.0 / prob.h;
    const double c_v = dt * inv_h / prob.rho;
    const double lam = prob.lambda();
    const double mu = prob.mu();
    const double c_l2m = dt * inv_h * (lam + 2.0 * mu);
    const double c_lam = dt * inv_h * lam;
    const double c_mu = dt * inv_h * mu;

    Elasto3DStats st;
    st.steps = steps;
    northstar::oracle::Elastodynamics3DFields stress_prev;

    const auto t0 = std::chrono::steady_clock::now();
#if defined(_OPENMP)
    const int max_t = omp_get_max_threads();
    const int n_threads = (prob.n_cells() <= 131072) ? std::min(2, max_t) : max_t;
#endif
    if (!record_energy) {
        // Pure persistent parallel region for maximum throughput
#if defined(_OPENMP)
        #pragma omp parallel num_threads(n_threads)
#endif
        {
            for (int n = 0; n < steps; ++n) {
                detail_elasto3d::step_velocity_avx2_in_parallel(prob, fields, c_v);
                detail_elasto3d::step_stress_avx2_in_parallel(prob, fields, c_l2m, c_lam, c_mu);
            }
        }
    } else {
        // Sample at step 0, mid-step, and final step while keeping interior steps in a persistent parallel region
        const auto run_sampled_step = [&]() {
#if defined(_OPENMP)
            #pragma omp parallel num_threads(n_threads)
#endif
            {
                detail_elasto3d::step_velocity_avx2_in_parallel(prob, fields, c_v);
            }
            stress_prev = fields;
#if defined(_OPENMP)
            #pragma omp parallel num_threads(n_threads)
#endif
            {
                detail_elasto3d::step_stress_avx2_in_parallel(prob, fields, c_l2m, c_lam, c_mu);
            }
            st.energy_history.push_back(
                northstar::oracle::compute_elastodynamic_symplectic_energy(
                    prob, fields, stress_prev, fields));
        };
        const auto run_fast_steps = [&](int count) {
            if (count <= 0) return;
#if defined(_OPENMP)
            #pragma omp parallel num_threads(n_threads)
#endif
            {
                for (int n = 0; n < count; ++n) {
                    detail_elasto3d::step_velocity_avx2_in_parallel(prob, fields, c_v);
                    detail_elasto3d::step_stress_avx2_in_parallel(prob, fields, c_l2m, c_lam, c_mu);
                }
            }
        };

        if (steps == 1) {
            run_sampled_step();
        } else if (steps == 2) {
            run_sampled_step();
            run_sampled_step();
        } else {
            const int mid = steps / 2;
            run_sampled_step();                 // step 0
            run_fast_steps(mid - 1);            // steps 1 .. mid-1
            run_sampled_step();                 // step mid
            run_fast_steps(steps - 2 - mid);    // steps mid+1 .. steps-2
            run_sampled_step();                 // step steps-1
        }
    }
    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.mcells_per_sec =
        (static_cast<double>(prob.n_cells()) * static_cast<double>(steps)) / (st.elapsed_ms * 1.0e3);

    if (!st.energy_history.empty()) {
        st.energy_initial = st.energy_history.front();
        st.energy_final = st.energy_history.back();
        double max_d = 0.0;
        for (double e : st.energy_history) {
            max_d = std::max(max_d, std::abs(e - st.energy_initial) / st.energy_initial);
        }
        st.energy_max_rel_drift = max_d;
    }
    return st;
}

// ============================================================================
// Measure P-wave and S-wave speeds directly in the 3D staggered-grid wavefield
// using two-receiver cross-arrival with parabolic sub-timestep interpolation
// ============================================================================
struct WaveSpeedMeasurement {
    double c_P_measured = 0.0;
    double c_S_measured = 0.0;
    double c_P_exact = 0.0;
    double c_S_exact = 0.0;
    double c_P_rel_err = 0.0;
    double c_S_rel_err = 0.0;
};

inline WaveSpeedMeasurement measure_v24_wave_speeds(
    const northstar::oracle::Elastodynamics3DProblem& prob) {
    WaveSpeedMeasurement wm;
    wm.c_P_exact = prob.c_P();
    wm.c_S_exact = prob.c_S();

    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const double dt = prob.dt();
    const double inv_h = 1.0 / prob.h;
    const double c_v = dt * inv_h / prob.rho;
    const double lam = prob.lambda();
    const double mu = prob.mu();
    const double c_l2m = dt * inv_h * (lam + 2.0 * mu);
    const double c_lam = dt * inv_h * lam;
    const double c_mu = dt * inv_h * mu;

    // Unidirectional +x wave pulses (impedance-matched) prevent any left-going wrap interference
    const int i0 = nx / 8;
    const int ir1 = i0 + nx / 4;
    const int ir2 = i0 + (5 * nx) / 8;
    const double dist = static_cast<double>(ir2 - ir1) * prob.h;
    const int jm = ny / 2;
    const int km = nz / 2;
    const double w = 2.2;
    const double inv_2w2 = 1.0 / (2.0 * w * w);

    // 1. Unidirectional Longitudinal P-wave along +x:
    //    vx at (i+1/2, t=-dt/2), sxx = -rho*cP*vx at (i, t=0)
    {
        northstar::oracle::Elastodynamics3DFields f;
        f.resize(prob.n_cells(), 0.0);
        const double z_p = prob.rho * wm.c_P_exact;
        const double ratio_lat = lam / (lam + 2.0 * mu);
        for (int k = 0; k < nz; ++k) {
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    const double x_v = static_cast<double>(i) + 0.5 - static_cast<double>(i0);
                    const double x_s = static_cast<double>(i) - static_cast<double>(i0) - 0.5 * prob.cfl;
                    const std::size_t id = prob.idx(i, j, k);
                    f.vx[id] = std::exp(-x_v * x_v * inv_2w2);
                    const double sxx0 = -z_p * std::exp(-x_s * x_s * inv_2w2);
                    f.sxx[id] = sxx0;
                    f.syy[id] = ratio_lat * sxx0;
                    f.szz[id] = ratio_lat * sxx0;
                }
            }
        }
        const int n_steps = static_cast<int>(std::ceil((static_cast<double>(ir2 - i0 + 4) * prob.h) / (wm.c_P_exact * dt)));
        std::vector<double> tr1(static_cast<std::size_t>(n_steps), 0.0);
        std::vector<double> tr2(static_cast<std::size_t>(n_steps), 0.0);
        const std::size_t id1 = prob.idx(ir1, jm, km);
        const std::size_t id2 = prob.idx(ir2, jm, km);
#if defined(_OPENMP)
        #pragma omp parallel
#endif
        {
            for (int n = 0; n < n_steps; ++n) {
                detail_elasto3d::step_velocity_avx2_in_parallel(prob, f, c_v);
#if defined(_OPENMP)
                #pragma omp single
#endif
                {
                    tr1[static_cast<std::size_t>(n)] = f.vx[id1];
                    tr2[static_cast<std::size_t>(n)] = f.vx[id2];
                }
                detail_elasto3d::step_stress_avx2_in_parallel(prob, f, c_l2m, c_lam, c_mu);
            }
        }
        const double t1 = detail_elasto3d::peak_time_parabolic(tr1, dt);
        const double t2 = detail_elasto3d::peak_time_parabolic(tr2, dt);
        wm.c_P_measured = (t2 > t1) ? (dist / (t2 - t1)) : 0.0;
    }

    // 2. Unidirectional Transverse Shear S-wave along +x:
    //    vy at (i, t=-dt/2), sxy = -rho*cS*vy at (i+1/2, t=0)
    {
        northstar::oracle::Elastodynamics3DFields f;
        f.resize(prob.n_cells(), 0.0);
        const double z_s = prob.rho * wm.c_S_exact;
        const double cfl_s = wm.c_S_exact * dt / prob.h;
        for (int k = 0; k < nz; ++k) {
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    const double x_v = static_cast<double>(i) - static_cast<double>(i0);
                    const double x_s = static_cast<double>(i) + 0.5 - static_cast<double>(i0) - 0.5 * cfl_s;
                    const std::size_t id = prob.idx(i, j, k);
                    f.vy[id] = std::exp(-x_v * x_v * inv_2w2);
                    f.sxy[id] = -z_s * std::exp(-x_s * x_s * inv_2w2);
                }
            }
        }
        const int n_steps = static_cast<int>(std::ceil((static_cast<double>(ir2 - i0 + 4) * prob.h) / (wm.c_S_exact * dt)));
        std::vector<double> tr1(static_cast<std::size_t>(n_steps), 0.0);
        std::vector<double> tr2(static_cast<std::size_t>(n_steps), 0.0);
        const std::size_t id1 = prob.idx(ir1, jm, km);
        const std::size_t id2 = prob.idx(ir2, jm, km);
#if defined(_OPENMP)
        #pragma omp parallel
#endif
        {
            for (int n = 0; n < n_steps; ++n) {
                detail_elasto3d::step_velocity_avx2_in_parallel(prob, f, c_v);
#if defined(_OPENMP)
                #pragma omp single
#endif
                {
                    tr1[static_cast<std::size_t>(n)] = f.vy[id1];
                    tr2[static_cast<std::size_t>(n)] = f.vy[id2];
                }
                detail_elasto3d::step_stress_avx2_in_parallel(prob, f, c_l2m, c_lam, c_mu);
            }
        }
        const double t1 = detail_elasto3d::peak_time_parabolic(tr1, dt);
        const double t2 = detail_elasto3d::peak_time_parabolic(tr2, dt);
        wm.c_S_measured = (t2 > t1) ? (dist / (t2 - t1)) : 0.0;
    }

    wm.c_P_rel_err = std::abs(wm.c_P_measured - wm.c_P_exact) / wm.c_P_exact;
    wm.c_S_rel_err = std::abs(wm.c_S_measured - wm.c_S_exact) / wm.c_S_exact;
    return wm;
}

} // namespace northstar::solvers
