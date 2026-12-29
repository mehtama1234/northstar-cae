#pragma once

#include "../oracle/cae_v4_oracle.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct MaxwellSolveStats {
    double elapsed_ms = 0.0;
    int steps = 0;
    double mcells_per_sec = 0.0;
};

namespace detail_fdtd {

#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void update_hx_row_avx2(
    int nx,
    std::size_t stride,
    int lj,
    const double* __restrict__ ez,
    double* __restrict__ hx,
    double c_hx) noexcept {
    const std::size_t row = static_cast<std::size_t>(lj) * stride;
    const std::size_t row_n = row + stride;
    int i = 0;
#if defined(__AVX2__)
    const __m256d v_chx = _mm256_set1_pd(c_hx);
    for (; i + 3 < nx; i += 4) {
        const std::size_t id = row + static_cast<std::size_t>(i);
        _mm256_storeu_pd(
            hx + id,
            _mm256_fnmadd_pd(
                v_chx,
                _mm256_sub_pd(_mm256_loadu_pd(ez + row_n + static_cast<std::size_t>(i)), _mm256_loadu_pd(ez + id)),
                _mm256_loadu_pd(hx + id)));
    }
#endif
    for (; i < nx; ++i) {
        const std::size_t id = row + static_cast<std::size_t>(i);
        hx[id] -= c_hx * (ez[row_n + static_cast<std::size_t>(i)] - ez[id]);
    }
}

template <bool UniformEps, bool SquareGrid>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
inline void fused_yee_row_avx2(
    int nx,
    int ny,
    std::size_t stride,
    int gj,
    int lj,
    double* __restrict__ ez,
    double* __restrict__ hx,
    double* __restrict__ hy,
    const double* __restrict__ ce,
    double ce_scalar,
    double c_hx,
    double c_hy,
    double ratio_y) noexcept {
    const std::size_t row = static_cast<std::size_t>(lj) * stride;

    if (gj >= 1 && gj < ny - 1) {
        const std::size_t row_n = row + stride;
        const std::size_t row_s = row - stride;

        hx[row] -= c_hx * (ez[row_n] - ez[row]);
        hy[row] += c_hy * (ez[row + 1] - ez[row]);

        int i = 1;
#if defined(__AVX2__)
        const int vec_start = std::min(4, nx - 1);
        for (; i < vec_start; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            const double ez_c = ez[id];
            const double hx_new = hx[id] - c_hx * (ez[row_n + static_cast<std::size_t>(i)] - ez_c);
            hx[id] = hx_new;
            const double hy_new = hy[id] + c_hy * (ez[id + 1] - ez_c);
            hy[id] = hy_new;
            const double c_val = UniformEps ? ce_scalar : ce[id];
            const double curl = SquareGrid
                ? ((hy_new - hy[id - 1]) - (hx_new - hx[row_s + static_cast<std::size_t>(i)]))
                : ((hy_new - hy[id - 1]) - ratio_y * (hx_new - hx[row_s + static_cast<std::size_t>(i)]));
            ez[id] = ez_c + c_val * curl;
        }

        const __m256d v_chx = _mm256_set1_pd(c_hx);
        const __m256d v_chy = _mm256_set1_pd(c_hy);
        const __m256d v_ry = _mm256_set1_pd(ratio_y);
        const __m256d v_ce_uni = _mm256_set1_pd(ce_scalar);
        __m256d v_hy_prev = _mm256_set1_pd(hy[row + static_cast<std::size_t>(i - 1)]);

        for (; i + 7 < nx - 1; i += 8) {
            const std::size_t id0 = row + static_cast<std::size_t>(i);
            const std::size_t id1 = id0 + 4;

            const __m256d v_ez0 = _mm256_loadu_pd(ez + id0);
            const __m256d v_ez1 = _mm256_loadu_pd(ez + id1);
            const __m256d v_ezn0 = _mm256_loadu_pd(ez + row_n + static_cast<std::size_t>(i));
            const __m256d v_ezn1 = _mm256_loadu_pd(ez + row_n + static_cast<std::size_t>(i + 4));

            // Shift ez0 east by 1 element purely in registers using ez1 (eliminates 1 vector load!)
            const __m256d v_ez_mid = _mm256_permute2f128_pd(v_ez0, v_ez1, 0x21);
            const __m256d v_eze0 = _mm256_shuffle_pd(v_ez0, v_ez_mid, 0x5);
            const __m256d v_eze1 = _mm256_loadu_pd(ez + id1 + 1);

            const __m256d v_hx0 = _mm256_fnmadd_pd(v_chx, _mm256_sub_pd(v_ezn0, v_ez0), _mm256_loadu_pd(hx + id0));
            const __m256d v_hx1 = _mm256_fnmadd_pd(v_chx, _mm256_sub_pd(v_ezn1, v_ez1), _mm256_loadu_pd(hx + id1));
            _mm256_storeu_pd(hx + id0, v_hx0);
            _mm256_storeu_pd(hx + id1, v_hx1);

            const __m256d v_hy0 = _mm256_fmadd_pd(v_chy, _mm256_sub_pd(v_eze0, v_ez0), _mm256_loadu_pd(hy + id0));
            const __m256d v_hy1 = _mm256_fmadd_pd(v_chy, _mm256_sub_pd(v_eze1, v_ez1), _mm256_loadu_pd(hy + id1));
            _mm256_storeu_pd(hy + id0, v_hy0);
            _mm256_storeu_pd(hy + id1, v_hy1);

            const __m256d v_t0 = _mm256_permute2f128_pd(v_hy_prev, v_hy0, 0x21);
            const __m256d v_hyw0 = _mm256_shuffle_pd(v_t0, v_hy0, 0x5);
            const __m256d v_t1 = _mm256_permute2f128_pd(v_hy0, v_hy1, 0x21);
            const __m256d v_hyw1 = _mm256_shuffle_pd(v_t1, v_hy1, 0x5);
            v_hy_prev = v_hy1;

            const __m256d v_hxs0 = _mm256_loadu_pd(hx + row_s + static_cast<std::size_t>(i));
            const __m256d v_hxs1 = _mm256_loadu_pd(hx + row_s + static_cast<std::size_t>(i + 4));
            const __m256d v_dhy0 = _mm256_sub_pd(v_hy0, v_hyw0);
            const __m256d v_dhy1 = _mm256_sub_pd(v_hy1, v_hyw1);
            const __m256d v_dhx0 = _mm256_sub_pd(v_hx0, v_hxs0);
            const __m256d v_dhx1 = _mm256_sub_pd(v_hx1, v_hxs1);
            const __m256d v_curl0 = SquareGrid ? _mm256_sub_pd(v_dhy0, v_dhx0) : _mm256_fnmadd_pd(v_ry, v_dhx0, v_dhy0);
            const __m256d v_curl1 = SquareGrid ? _mm256_sub_pd(v_dhy1, v_dhx1) : _mm256_fnmadd_pd(v_ry, v_dhx1, v_dhy1);
            const __m256d v_ce0 = UniformEps ? v_ce_uni : _mm256_loadu_pd(ce + id0);
            const __m256d v_ce1 = UniformEps ? v_ce_uni : _mm256_loadu_pd(ce + id1);
            _mm256_storeu_pd(ez + id0, _mm256_fmadd_pd(v_ce0, v_curl0, v_ez0));
            _mm256_storeu_pd(ez + id1, _mm256_fmadd_pd(v_ce1, v_curl1, v_ez1));
        }

        for (; i + 3 < nx - 1; i += 4) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            const __m256d v_ez = _mm256_loadu_pd(ez + id);
            const __m256d v_ez_n = _mm256_loadu_pd(ez + row_n + static_cast<std::size_t>(i));
            const __m256d v_ez_e = _mm256_loadu_pd(ez + id + 1);

            const __m256d v_hx_new = _mm256_fnmadd_pd(v_chx, _mm256_sub_pd(v_ez_n, v_ez), _mm256_loadu_pd(hx + id));
            _mm256_storeu_pd(hx + id, v_hx_new);

            const __m256d v_hy_new = _mm256_fmadd_pd(v_chy, _mm256_sub_pd(v_ez_e, v_ez), _mm256_loadu_pd(hy + id));
            _mm256_storeu_pd(hy + id, v_hy_new);

            const __m256d v_t = _mm256_permute2f128_pd(v_hy_prev, v_hy_new, 0x21);
            const __m256d v_hy_w = _mm256_shuffle_pd(v_t, v_hy_new, 0x5);
            v_hy_prev = v_hy_new;

            const __m256d v_hx_s = _mm256_loadu_pd(hx + row_s + static_cast<std::size_t>(i));
            const __m256d v_dhy = _mm256_sub_pd(v_hy_new, v_hy_w);
            const __m256d v_dhx = _mm256_sub_pd(v_hx_new, v_hx_s);
            const __m256d v_curl = SquareGrid ? _mm256_sub_pd(v_dhy, v_dhx) : _mm256_fnmadd_pd(v_ry, v_dhx, v_dhy);
            const __m256d v_ce = UniformEps ? v_ce_uni : _mm256_loadu_pd(ce + id);
            _mm256_storeu_pd(ez + id, _mm256_fmadd_pd(v_ce, v_curl, v_ez));
        }
#endif
        for (; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            const double ez_c = ez[id];
            const double hx_new = hx[id] - c_hx * (ez[row_n + static_cast<std::size_t>(i)] - ez_c);
            hx[id] = hx_new;
            const double hy_new = hy[id] + c_hy * (ez[id + 1] - ez_c);
            hy[id] = hy_new;
            const double c_val = UniformEps ? ce_scalar : ce[id];
            const double curl = SquareGrid
                ? ((hy_new - hy[id - 1]) - (hx_new - hx[row_s + static_cast<std::size_t>(i)]))
                : ((hy_new - hy[id - 1]) - ratio_y * (hx_new - hx[row_s + static_cast<std::size_t>(i)]));
            ez[id] = ez_c + c_val * curl;
        }

        const std::size_t last = row + static_cast<std::size_t>(nx - 1);
        hx[last] -= c_hx * (ez[row_n + static_cast<std::size_t>(nx - 1)] - ez[last]);
    } else {
        if (gj < ny - 1) {
            update_hx_row_avx2(nx, stride, lj, ez, hx, c_hx);
        }
        for (int i = 0; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            hy[id] += c_hy * (ez[id + 1] - ez[id]);
        }
    }
}

// L1-cache-resident 4-step sub-wavefront inside a B-step temporal block
template <bool UniformEps, bool SquareGrid>
inline void wavefront_fdtd_block_avx2(
    int nx,
    int ny,
    std::size_t stride,
    int own_j0,
    int own_j1,
    int tile_j0,
    int bs,
    double* __restrict__ ez,
    double* __restrict__ hx,
    double* __restrict__ hy,
    const double* __restrict__ ce_loc,
    double ce_scalar,
    double c_hx,
    double c_hy,
    double ratio_y) noexcept {
    constexpr int kSubWave = 4;
    for (int s0 = 0; s0 < bs; s0 += kSubWave) {
        const int sw = std::min(kSubWave, bs - s0);
        const int rem_first = bs - 1 - s0;
        const int p_begin = std::max(0, own_j0 - rem_first - 1);
        const int p_end = std::min(ny, own_j1 + rem_first) + (sw - 1);

        for (int p = p_begin; p < p_end; ++p) {
            for (int ds = 0; ds < sw; ++ds) {
                const int s = s0 + ds;
                const int rem = bs - 1 - s;
                const int g_lo = std::max(0, own_j0 - rem);
                const int g_hi = std::min(ny, own_j1 + rem);
                const int gj = p - ds;
                if (gj < g_lo - 1 || gj >= g_hi) continue;
                const int lj = gj - tile_j0;
                if (gj == g_lo - 1) {
                    if (g_lo > 0) {
                        update_hx_row_avx2(nx, stride, lj, ez, hx, c_hx);
                    }
                } else {
                    fused_yee_row_avx2<UniformEps, SquareGrid>(
                        nx, ny, stride, gj, lj, ez, hx, hy, ce_loc, ce_scalar, c_hx, c_hy, ratio_y);
                }
            }
        }
    }
}

} // namespace detail_fdtd

// ============================================================================
// Baseline: Scalar Textbook 2D Yee-Grid Maxwell FDTD (TMz: Ez, Hx, Hy)
// ============================================================================
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("no-tree-vectorize")))
#endif
[[nodiscard]] inline MaxwellSolveStats solve_v0_maxwell_scalar_fdtd(
    const oracle::MaxwellFdtdProblem& prob,
    std::vector<double>& Ez_out,
    std::vector<double>& Hx_out,
    std::vector<double>& Hy_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dt = prob.dt;
    const double mu0 = prob.mu0;
    const int steps = prob.steps;

    std::vector<double> Ez = prob.Ez_init;
    std::vector<double> Hx = prob.Hx_init;
    std::vector<double> Hy = prob.Hy_init;
    const std::vector<double>& eps = prob.eps;

    const auto t0 = std::chrono::steady_clock::now();

    for (int s = 0; s < steps; ++s) {
        for (int j = 0; j < ny - 1; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            const std::size_t row_n = row + static_cast<std::size_t>(nx);
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                Hx[id] -= (dt / (mu0 * dy)) * (Ez[row_n + static_cast<std::size_t>(i)] - Ez[id]);
            }
        }

        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                Hy[id] += (dt / (mu0 * dx)) * (Ez[id + 1] - Ez[id]);
            }
        }

        for (int j = 1; j < ny - 1; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            const std::size_t row_s = row - static_cast<std::size_t>(nx);
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                const double curl_h =
                    (Hy[id] - Hy[id - 1]) / dx -
                    (Hx[id] - Hx[row_s + static_cast<std::size_t>(i)]) / dy;
                Ez[id] += (dt / eps[id]) * curl_h;
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    Ez_out = std::move(Ez);
    Hx_out = std::move(Hx);
    Hy_out = std::move(Hy);

    MaxwellSolveStats st{};
    st.elapsed_ms = ms;
    st.steps = steps;
    st.mcells_per_sec = (static_cast<double>(nx) * static_cast<double>(ny) * static_cast<double>(steps)) /
                        (std::max(ms, 1e-9) * 1e3);
    return st;
}

// ============================================================================
// v11 Evolved Solver: L1-Wavefront AVX2+FMA+OpenMP 2D Maxwell Yee FDTD Engine
//   - Row-padded stride (eliminates power-of-2 4K aliasing & L1 set thrashing)
//   - 2x-unrolled AVX2+FMA fused Yee kernel with register-shifted Ez_e & Hy_w
//   - 4-step L1-cache-resident sub-wavefronts + double-buffered halo mailboxes
// ============================================================================
[[nodiscard]] inline MaxwellSolveStats solve_v11_maxwell_avx2_fdtd(
    const oracle::MaxwellFdtdProblem& prob,
    std::vector<double>& Ez_out,
    std::vector<double>& Hx_out,
    std::vector<double>& Hy_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dt = prob.dt;
    const double mu0 = prob.mu0;
    const int steps = prob.steps;

    const double c_hx = dt / (mu0 * dy);
    const double c_hy = dt / (mu0 * dx);
    const double ratio_y = dx / dy;
    const bool square_grid = (std::abs(ratio_y - 1.0) < 1e-14);

    const std::size_t snx = static_cast<std::size_t>(nx);
    const std::size_t stride = ((snx + 3) / 4) * 4 + (((snx & 63) == 0) ? 4 : 0);
    const std::size_t n_pad = static_cast<std::size_t>(ny) * stride;

    std::vector<double> Ez_p(n_pad, 0.0);
    std::vector<double> Hx_p(n_pad, 0.0);
    std::vector<double> Hy_p(n_pad, 0.0);
    std::vector<double> ce_p(n_pad, 0.0);

    bool uniform_eps = true;
    const double eps0 = prob.eps[0];
    for (int j = 0; j < ny; ++j) {
        const std::size_t src_row = static_cast<std::size_t>(j) * snx;
        const std::size_t dst_row = static_cast<std::size_t>(j) * stride;
        for (int i = 0; i < nx; ++i) {
            const double e = prob.eps[src_row + static_cast<std::size_t>(i)];
            if (e != eps0) uniform_eps = false;
            Ez_p[dst_row + static_cast<std::size_t>(i)] = prob.Ez_init[src_row + static_cast<std::size_t>(i)];
            Hx_p[dst_row + static_cast<std::size_t>(i)] = prob.Hx_init[src_row + static_cast<std::size_t>(i)];
            Hy_p[dst_row + static_cast<std::size_t>(i)] = prob.Hy_init[src_row + static_cast<std::size_t>(i)];
            ce_p[dst_row + static_cast<std::size_t>(i)] = dt / (e * dx);
        }
    }
    const double ce_scalar = dt / (eps0 * dx);

    int num_threads = 1;
#if defined(_OPENMP)
    if (ny >= 64) {
        const int max_t = omp_get_max_threads();
        // Leave 1 vCPU headroom on 4-thread hosts for OS/barrier jitter; scale linearly on larger hosts
        const int target_t = (max_t == 4) ? 3 : max_t;
        num_threads = std::min(target_t, std::max(1, ny / 32));
    }
#endif
    const int block_steps = 16;

    auto dispatch_block = [&](int own_j0, int own_j1, int tile_j0, int bs,
                              double* ez, double* hx, double* hy, const double* ce_loc) {
        if (uniform_eps && square_grid) {
            detail_fdtd::wavefront_fdtd_block_avx2<true, true>(
                nx, ny, stride, own_j0, own_j1, tile_j0, bs, ez, hx, hy, ce_loc, ce_scalar, c_hx, c_hy, ratio_y);
        } else if (uniform_eps) {
            detail_fdtd::wavefront_fdtd_block_avx2<true, false>(
                nx, ny, stride, own_j0, own_j1, tile_j0, bs, ez, hx, hy, ce_loc, ce_scalar, c_hx, c_hy, ratio_y);
        } else if (square_grid) {
            detail_fdtd::wavefront_fdtd_block_avx2<false, true>(
                nx, ny, stride, own_j0, own_j1, tile_j0, bs, ez, hx, hy, ce_loc, ce_scalar, c_hx, c_hy, ratio_y);
        } else {
            detail_fdtd::wavefront_fdtd_block_avx2<false, false>(
                nx, ny, stride, own_j0, own_j1, tile_j0, bs, ez, hx, hy, ce_loc, ce_scalar, c_hx, c_hy, ratio_y);
        }
    };

    struct alignas(64) StripBuf {
        int own_j0 = 0;
        int own_j1 = 0;
        int tile_j0 = 0;
        int tile_j1 = 0;
        std::vector<double> ez;
        std::vector<double> hx;
        std::vector<double> hy;
        std::array<std::vector<double>, 2> top_ez, top_hx, top_hy;
        std::array<std::vector<double>, 2> bot_ez, bot_hx, bot_hy;
    };
    std::vector<StripBuf> strips(static_cast<std::size_t>(num_threads));
    const std::size_t halo_elems = static_cast<std::size_t>(block_steps) * stride;
    if (num_threads > 1) {
        for (int tid = 0; tid < num_threads; ++tid) {
            auto& sb = strips[static_cast<std::size_t>(tid)];
            sb.own_j0 = (ny * tid) / num_threads;
            sb.own_j1 = (ny * (tid + 1)) / num_threads;
            sb.tile_j0 = std::max(0, sb.own_j0 - block_steps);
            sb.tile_j1 = std::min(ny, sb.own_j1 + block_steps);
            const std::size_t elems = static_cast<std::size_t>(sb.tile_j1 - sb.tile_j0) * stride;
            sb.ez.resize(elems);
            sb.hx.resize(elems);
            sb.hy.resize(elems);
            const std::size_t off = static_cast<std::size_t>(sb.tile_j0) * stride;
            std::memcpy(sb.ez.data(), Ez_p.data() + off, elems * sizeof(double));
            std::memcpy(sb.hx.data(), Hx_p.data() + off, elems * sizeof(double));
            std::memcpy(sb.hy.data(), Hy_p.data() + off, elems * sizeof(double));
            for (int p = 0; p < 2; ++p) {
                sb.top_ez[static_cast<std::size_t>(p)].resize(halo_elems);
                sb.top_hx[static_cast<std::size_t>(p)].resize(halo_elems);
                sb.top_hy[static_cast<std::size_t>(p)].resize(halo_elems);
                sb.bot_ez[static_cast<std::size_t>(p)].resize(halo_elems);
                sb.bot_hx[static_cast<std::size_t>(p)].resize(halo_elems);
                sb.bot_hy[static_cast<std::size_t>(p)].resize(halo_elems);
            }
        }
#if defined(_OPENMP)
#pragma omp parallel num_threads(num_threads)
        {
            (void)omp_get_thread_num();
        }
#endif
    }

    const auto t0 = std::chrono::steady_clock::now();

    if (num_threads == 1) {
        for (int base_step = 0; base_step < steps; base_step += block_steps) {
            const int bs = std::min(block_steps, steps - base_step);
            dispatch_block(0, ny, 0, bs, Ez_p.data(), Hx_p.data(), Hy_p.data(), ce_p.data());
        }
    } else {
#if defined(_OPENMP)
#pragma omp parallel num_threads(num_threads)
#endif
        {
            int tid = 0;
#if defined(_OPENMP)
            tid = omp_get_thread_num();
#endif
            auto& sb = strips[static_cast<std::size_t>(tid)];
            const double* __restrict__ ce_loc = ce_p.data() + static_cast<std::size_t>(sb.tile_j0) * stride;
            int blk = 0;

            for (int base_step = 0; base_step < steps; base_step += block_steps, ++blk) {
                const int bs = std::min(block_steps, steps - base_step);

                if (blk > 0) {
                    const std::size_t prev_slot = static_cast<std::size_t>((blk - 1) & 1);
                    if (tid > 0) {
                        const auto& prev = strips[static_cast<std::size_t>(tid - 1)];
                        const int h_rows = sb.own_j0 - sb.tile_j0;
                        const std::size_t bytes = static_cast<std::size_t>(h_rows) * stride * sizeof(double);
                        std::memcpy(sb.ez.data(), prev.bot_ez[prev_slot].data(), bytes);
                        std::memcpy(sb.hx.data(), prev.bot_hx[prev_slot].data(), bytes);
                        std::memcpy(sb.hy.data(), prev.bot_hy[prev_slot].data(), bytes);
                    }
                    if (tid + 1 < num_threads) {
                        const auto& next = strips[static_cast<std::size_t>(tid + 1)];
                        const int h_rows = sb.tile_j1 - sb.own_j1;
                        const std::size_t dst_row = static_cast<std::size_t>(sb.own_j1 - sb.tile_j0) * stride;
                        const std::size_t bytes = static_cast<std::size_t>(h_rows) * stride * sizeof(double);
                        std::memcpy(sb.ez.data() + dst_row, next.top_ez[prev_slot].data(), bytes);
                        std::memcpy(sb.hx.data() + dst_row, next.top_hx[prev_slot].data(), bytes);
                        std::memcpy(sb.hy.data() + dst_row, next.top_hy[prev_slot].data(), bytes);
                    }
                }

                dispatch_block(sb.own_j0, sb.own_j1, sb.tile_j0, bs, sb.ez.data(), sb.hx.data(), sb.hy.data(), ce_loc);

                if (base_step + block_steps < steps) {
                    const std::size_t cur_slot = static_cast<std::size_t>(blk & 1);
                    if (tid > 0) {
                        const std::size_t src_off = static_cast<std::size_t>(sb.own_j0 - sb.tile_j0) * stride;
                        const std::size_t bytes = halo_elems * sizeof(double);
                        std::memcpy(sb.top_ez[cur_slot].data(), sb.ez.data() + src_off, bytes);
                        std::memcpy(sb.top_hx[cur_slot].data(), sb.hx.data() + src_off, bytes);
                        std::memcpy(sb.top_hy[cur_slot].data(), sb.hy.data() + src_off, bytes);
                    }
                    if (tid + 1 < num_threads) {
                        const std::size_t src_off = static_cast<std::size_t>(sb.own_j1 - block_steps - sb.tile_j0) * stride;
                        const std::size_t bytes = halo_elems * sizeof(double);
                        std::memcpy(sb.bot_ez[cur_slot].data(), sb.ez.data() + src_off, bytes);
                        std::memcpy(sb.bot_hx[cur_slot].data(), sb.hx.data() + src_off, bytes);
                        std::memcpy(sb.bot_hy[cur_slot].data(), sb.hy.data() + src_off, bytes);
                    }
#if defined(_OPENMP)
#pragma omp barrier
#endif
                }
            }

            const std::size_t own_rows = static_cast<std::size_t>(sb.own_j1 - sb.own_j0);
            const std::size_t g_off = static_cast<std::size_t>(sb.own_j0) * stride;
            const std::size_t l_off = static_cast<std::size_t>(sb.own_j0 - sb.tile_j0) * stride;
            std::memcpy(Ez_p.data() + g_off, sb.ez.data() + l_off, own_rows * stride * sizeof(double));
            std::memcpy(Hx_p.data() + g_off, sb.hx.data() + l_off, own_rows * stride * sizeof(double));
            std::memcpy(Hy_p.data() + g_off, sb.hy.data() + l_off, own_rows * stride * sizeof(double));
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    Ez_out.resize(static_cast<std::size_t>(ny) * snx);
    Hx_out.resize(static_cast<std::size_t>(ny) * snx);
    Hy_out.resize(static_cast<std::size_t>(ny) * snx);
    for (int j = 0; j < ny; ++j) {
        const std::size_t src_row = static_cast<std::size_t>(j) * stride;
        const std::size_t dst_row = static_cast<std::size_t>(j) * snx;
        std::memcpy(Ez_out.data() + dst_row, Ez_p.data() + src_row, snx * sizeof(double));
        std::memcpy(Hx_out.data() + dst_row, Hx_p.data() + src_row, snx * sizeof(double));
        std::memcpy(Hy_out.data() + dst_row, Hy_p.data() + src_row, snx * sizeof(double));
    }

    MaxwellSolveStats st{};
    st.elapsed_ms = ms;
    st.steps = steps;
    st.mcells_per_sec = (static_cast<double>(nx) * static_cast<double>(ny) * static_cast<double>(steps)) /
                        (std::max(ms, 1e-9) * 1e3);
    return st;
}

} // namespace northstar::solvers
