#pragma once

#include "../oracle/cfd_modal_oracle.hpp"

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

struct Thermal3DSolveStats {
    int iterations = 0;
    double elapsed_ms = 0.0;
    double final_residual_inf = 0.0;
};

namespace thermal3d_detail {

struct Stencil3D {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    std::vector<double> gw, ge, gs, gn, gb, gt, aP, inv_aP, rhs;

    [[nodiscard]] inline std::size_t idx(int i, int j, int kz) const noexcept {
        return (static_cast<std::size_t>(kz) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }
};

inline Stencil3D build_stencil_3d(const oracle::Thermal3DProblem& prob) {
    Stencil3D st{};
    st.nx = prob.nx;
    st.ny = prob.ny;
    st.nz = prob.nz;
    const std::size_t n = static_cast<std::size_t>(prob.nx) *
                          static_cast<std::size_t>(prob.ny) *
                          static_cast<std::size_t>(prob.nz);
    st.gw.assign(n, 0.0);
    st.ge.assign(n, 0.0);
    st.gs.assign(n, 0.0);
    st.gn.assign(n, 0.0);
    st.gb.assign(n, 0.0);
    st.gt.assign(n, 0.0);
    st.aP.assign(n, 0.0);
    st.inv_aP.assign(n, 0.0);
    st.rhs.assign(n, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dz = prob.dz();

    #pragma omp parallel for collapse(2) schedule(static) if (prob.nz >= 17)
    for (int kz = 0; kz < prob.nz; ++kz) {
        for (int j = 0; j < prob.ny; ++j) {
            const double wz = prob.wz(kz);
            const double wy = prob.wy(j);
            for (int i = 0; i < prob.nx; ++i) {
                const std::size_t id = prob.idx(i, j, kz);
                const double wx = prob.wx(i);
                const double ki = prob.k[id];
                const double dV = wx * wy * wz * dx * dy * dz;

                double a_conv = prob.h_vol[id] * dV;
                if (kz == 0) {
                    a_conv += prob.h_bottom[prob.idx2d(i, j)] * (wx * dx * wy * dy);
                }

                double gw = 0.0, ge = 0.0, gs = 0.0, gn = 0.0, gb = 0.0, gt = 0.0;
                if (i > 0) gw = oracle::harmonic_k(ki, prob.k[prob.idx(i - 1, j, kz)]) * (wy * dy * wz * dz) / dx;
                if (i + 1 < prob.nx) ge = oracle::harmonic_k(ki, prob.k[prob.idx(i + 1, j, kz)]) * (wy * dy * wz * dz) / dx;
                if (j > 0) gs = oracle::harmonic_k(ki, prob.k[prob.idx(i, j - 1, kz)]) * (wx * dx * wz * dz) / dy;
                if (j + 1 < prob.ny) gn = oracle::harmonic_k(ki, prob.k[prob.idx(i, j + 1, kz)]) * (wx * dx * wz * dz) / dy;
                if (kz > 0) gb = oracle::harmonic_k(ki, prob.k[prob.idx(i, j, kz - 1)]) * (wx * dx * wy * dy) / dz;
                if (kz + 1 < prob.nz) gt = oracle::harmonic_k(ki, prob.k[prob.idx(i, j, kz + 1)]) * (wx * dx * wy * dy) / dz;

                const double ap = a_conv + gw + ge + gs + gn + gb + gt;
                st.gw[id] = gw;
                st.ge[id] = ge;
                st.gs[id] = gs;
                st.gn[id] = gn;
                st.gb[id] = gb;
                st.gt[id] = gt;
                st.aP[id] = ap;
                st.inv_aP[id] = 1.0 / ap;
                st.rhs[id] = prob.q_vol[id] * dV + a_conv * prob.T_coolant;
            }
        }
    }
    return st;
}

inline oracle::Thermal3DProblem coarsen_3d_problem(const oracle::Thermal3DProblem& fine) {
    oracle::Thermal3DProblem c{};
    c.nx = (fine.nx + 1) / 2;
    c.ny = (fine.ny + 1) / 2;
    c.nz = (fine.nz + 1) / 2;
    c.Lx = fine.Lx;
    c.Ly = fine.Ly;
    c.Lz = fine.Lz;
    c.T_coolant = fine.T_coolant;

    const std::size_t nc = static_cast<std::size_t>(c.nx) *
                           static_cast<std::size_t>(c.ny) *
                           static_cast<std::size_t>(c.nz);
    const std::size_t nc2 = static_cast<std::size_t>(c.nx) * static_cast<std::size_t>(c.ny);
    c.k.assign(nc, 0.0);
    c.h_vol.assign(nc, 0.0);
    c.q_vol.assign(nc, 0.0);
    c.h_bottom.assign(nc2, 0.0);

    for (int jc = 0; jc < c.ny; ++jc) {
        const int jf = 2 * jc;
        for (int ic = 0; ic < c.nx; ++ic) {
            const int ifx = 2 * ic;
            double h_sum = 0.0;
            double w_sum = 0.0;
            for (int dj = -1; dj <= 1; ++dj) {
                const int jj = jf + dj;
                if (jj < 0 || jj >= fine.ny) continue;
                const double wy = (dj == 0) ? 1.0 : 0.5;
                for (int di = -1; di <= 1; ++di) {
                    const int ii = ifx + di;
                    if (ii < 0 || ii >= fine.nx) continue;
                    const double wx = (di == 0) ? 1.0 : 0.5;
                    const double w = wx * wy;
                    h_sum += w * fine.h_bottom[fine.idx2d(ii, jj)];
                    w_sum += w;
                }
            }
            c.h_bottom[c.idx2d(ic, jc)] = h_sum / w_sum;
        }
    }

    #pragma omp parallel for collapse(2) schedule(static) if (c.nz >= 16)
    for (int kc = 0; kc < c.nz; ++kc) {
        for (int jc = 0; jc < c.ny; ++jc) {
            const int kf = 2 * kc;
            const int jf = 2 * jc;
            for (int ic = 0; ic < c.nx; ++ic) {
                const int ifx = 2 * ic;
                double k_sum = 0.0;
                double hv_sum = 0.0;
                double w_sum = 0.0;
                for (int dk = -1; dk <= 1; ++dk) {
                    const int kk = kf + dk;
                    if (kk < 0 || kk >= fine.nz) continue;
                    const double wz = (dk == 0) ? 1.0 : 0.5;
                    for (int dj = -1; dj <= 1; ++dj) {
                        const int jj = jf + dj;
                        if (jj < 0 || jj >= fine.ny) continue;
                        const double wy = (dj == 0) ? 1.0 : 0.5;
                        for (int di = -1; di <= 1; ++di) {
                            const int ii = ifx + di;
                            if (ii < 0 || ii >= fine.nx) continue;
                            const double wx = (di == 0) ? 1.0 : 0.5;
                            const double w = wx * wy * wz;
                            const std::size_t fid = fine.idx(ii, jj, kk);
                            k_sum += w * fine.k[fid];
                            hv_sum += w * fine.h_vol[fid];
                            w_sum += w;
                        }
                    }
                }
                const std::size_t cid = c.idx(ic, jc, kc);
                c.k[cid] = k_sum / w_sum;
                c.h_vol[cid] = hv_sum / w_sum;
            }
        }
    }
    return c;
}

// 2D-Checkerboard Z-Line Red-Black 3D Level with Precomputed Thomas LU + AVX2+FMA
// Color c = (i + j) & 1 is constant along each Z-column so all 4 XY neighbors are opposite color
// and the strong Z-direction (25:1 chiplet aspect ratio) is solved EXACTLY in O(nz) per column!
struct ZLineRB3DLevel {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    int stride = 0; // padded half-row width (multiple of 4)

    std::vector<double> rb_gw[2], rb_ge[2], rb_gs[2], rb_gn[2], rb_gb[2], rb_gt[2], rb_ap[2];
    std::vector<double> rb_lfac[2], rb_inv_d[2]; // Precomputed Thomas LU factors along Z
    std::vector<double> rb_x[2], rb_b[2], rb_y[2];
    std::vector<double> res_buf;

    [[nodiscard]] inline int row_count(int j, int c) const noexcept {
        const int start = (j ^ c) & 1;
        return (start < nx) ? ((nx - 1 - start) / 2 + 1) : 0;
    }

    // Memory layout: (j, kz, k) so each j-slab has contiguous Z-planes for cache-hot Thomas sweeps!
    [[nodiscard]] inline std::size_t off_jkz(int j, int kz) const noexcept {
        return (static_cast<std::size_t>(j) * static_cast<std::size_t>(nz) +
                static_cast<std::size_t>(kz)) *
               static_cast<std::size_t>(stride);
    }

    void init_from_stencil(const Stencil3D& st) {
        nx = st.nx;
        ny = st.ny;
        nz = st.nz;
        stride = ((nx + 1) / 2 + 4 + 3) & ~3;

        const std::size_t rbsz = static_cast<std::size_t>(ny) *
                                 static_cast<std::size_t>(nz) *
                                 static_cast<std::size_t>(stride);
        for (int c = 0; c < 2; ++c) {
            rb_gw[c].assign(rbsz, 0.0);
            rb_ge[c].assign(rbsz, 0.0);
            rb_gs[c].assign(rbsz, 0.0);
            rb_gn[c].assign(rbsz, 0.0);
            rb_gb[c].assign(rbsz, 0.0);
            rb_gt[c].assign(rbsz, 0.0);
            rb_ap[c].assign(rbsz, 1.0);
            rb_lfac[c].assign(rbsz, 0.0);
            rb_inv_d[c].assign(rbsz, 1.0);
            rb_x[c].assign(rbsz, 0.0);
            rb_b[c].assign(rbsz, 0.0);
            rb_y[c].assign(rbsz, 0.0);
        }
        res_buf.assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                           static_cast<std::size_t>(nz),
                       0.0);

        #pragma omp parallel for schedule(static) if (ny >= 17)
        for (int j = 0; j < ny; ++j) {
            for (int kz = 0; kz < nz; ++kz) {
                const std::size_t ro = off_jkz(j, kz);
                for (int i = 0; i < nx; ++i) {
                    const int c = (i + j) & 1;
                    const std::size_t off = ro + static_cast<std::size_t>(i / 2);
                    const std::size_t id = st.idx(i, j, kz);
                    rb_gw[c][off] = st.gw[id];
                    rb_ge[c][off] = st.ge[id];
                    rb_gs[c][off] = st.gs[id];
                    rb_gn[c][off] = st.gn[id];
                    rb_gb[c][off] = st.gb[id];
                    rb_gt[c][off] = st.gt[id];
                    rb_ap[c][off] = st.aP[id];
                    rb_b[c][off] = st.rhs[id];
                }
            }

            // Precompute exact Thomas LU factorization for every Z-column in row j
            for (int c = 0; c < 2; ++c) {
                const int cnt = row_count(j, c);
                const std::size_t ro0 = off_jkz(j, 0);
                for (int k = 0; k < cnt; ++k) {
                    rb_lfac[c][ro0 + static_cast<std::size_t>(k)] = 0.0;
                    rb_inv_d[c][ro0 + static_cast<std::size_t>(k)] =
                        1.0 / rb_ap[c][ro0 + static_cast<std::size_t>(k)];
                }
                for (int kz = 1; kz < nz; ++kz) {
                    const std::size_t ro = off_jkz(j, kz);
                    const std::size_t ro_prev = off_jkz(j, kz - 1);
                    for (int k = 0; k < cnt; ++k) {
                        const std::size_t ku = static_cast<std::size_t>(k);
                        const double lf = rb_gb[c][ro + ku] * rb_inv_d[c][ro_prev + ku];
                        const double dk = rb_ap[c][ro + ku] - lf * rb_gt[c][ro_prev + ku];
                        rb_lfac[c][ro + ku] = lf;
                        rb_inv_d[c][ro + ku] = 1.0 / dk;
                    }
                }
            }
        }
    }

    void zero_x() {
        std::fill(rb_x[0].begin(), rb_x[0].end(), 0.0);
        std::fill(rb_x[1].begin(), rb_x[1].end(), 0.0);
    }

    void unpack_x(std::vector<double>& x) const {
        const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                              static_cast<std::size_t>(nz);
        x.resize(n);
        #pragma omp parallel for collapse(2) schedule(static) if (nz >= 17)
        for (int kz = 0; kz < nz; ++kz) {
            for (int j = 0; j < ny; ++j) {
                const std::size_t ro = off_jkz(j, kz);
                const std::size_t fbase = (static_cast<std::size_t>(kz) * static_cast<std::size_t>(ny) +
                                           static_cast<std::size_t>(j)) *
                                          static_cast<std::size_t>(nx);
                for (int i = 0; i < nx; ++i) {
                    const int c = (i + j) & 1;
                    x[fbase + static_cast<std::size_t>(i)] = rb_x[c][ro + static_cast<std::size_t>(i / 2)];
                }
            }
        }
    }

    // AVX2+FMA+OpenMP Z-Line Red-Black Thomas Smoother (0 divisions!)
    void smooth_zline_rb(int sweeps, bool use_omp) {
        const std::size_t j_stride = static_cast<std::size_t>(nz) * static_cast<std::size_t>(stride);
        for (int s = 0; s < sweeps; ++s) {
            for (int c = 0; c < 2; ++c) {
                const int o = 1 - c;
                #pragma omp parallel for schedule(static) if (use_omp && ny >= 48)
                for (int j = 0; j < ny; ++j) {
                    const int start = (j ^ c) & 1;
                    const int cnt = row_count(j, c);
                    const int k_begin = (start == 0) ? 1 : 0;
                    const int k_end = (start == 0) ? cnt : std::max(0, cnt - 1);
                    const int w_shift = (start == 0) ? -1 : 0;
                    const int e_shift = (start == 0) ? 0 : 1;

                    const std::size_t j_off = static_cast<std::size_t>(j) * j_stride;
                    const std::size_t js_off = (j > 0) ? (j_off - j_stride) : j_off;
                    const std::size_t jn_off = (j + 1 < ny) ? (j_off + j_stride) : j_off;

                    // Forward Thomas sweep along kz = 0 .. nz - 1
                    for (int kz = 0; kz < nz; ++kz) {
                        const std::size_t z_off = static_cast<std::size_t>(kz) * static_cast<std::size_t>(stride);
                        const std::size_t ro = j_off + z_off;
                        const std::size_t ro_s = js_off + z_off;
                        const std::size_t ro_n = jn_off + z_off;

                        double* yc = rb_y[c].data() + ro;
                        const double* bc = rb_b[c].data() + ro;
                        const double* gwc = rb_gw[c].data() + ro;
                        const double* gec = rb_ge[c].data() + ro;
                        const double* gsc = rb_gs[c].data() + ro;
                        const double* gnc = rb_gn[c].data() + ro;
                        const double* lfc = rb_lfac[c].data() + ro;
                        const double* y_prev = (kz > 0) ? (yc - stride) : nullptr;

                        const double* xo = rb_x[o].data() + ro;
                        const double* xos = rb_x[o].data() + ro_s;
                        const double* xon = rb_x[o].data() + ro_n;

                        if (start == 0 && cnt > 0) {
                            double rhs_v = bc[0] + gec[0] * xo[0] + gsc[0] * xos[0] + gnc[0] * xon[0];
                            if (kz > 0) rhs_v += lfc[0] * y_prev[0];
                            yc[0] = rhs_v;
                        }

                        int k = k_begin;
#if defined(__AVX2__)
                        if (kz == 0) {
                            for (; k + 4 <= k_end; k += 4) {
                                __m256d acc = _mm256_loadu_pd(bc + k);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gwc + k), _mm256_loadu_pd(xo + k + w_shift), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gec + k), _mm256_loadu_pd(xo + k + e_shift), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gsc + k), _mm256_loadu_pd(xos + k), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gnc + k), _mm256_loadu_pd(xon + k), acc);
                                _mm256_storeu_pd(yc + k, acc);
                            }
                        } else {
                            for (; k + 4 <= k_end; k += 4) {
                                __m256d acc = _mm256_loadu_pd(bc + k);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gwc + k), _mm256_loadu_pd(xo + k + w_shift), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gec + k), _mm256_loadu_pd(xo + k + e_shift), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gsc + k), _mm256_loadu_pd(xos + k), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(gnc + k), _mm256_loadu_pd(xon + k), acc);
                                acc = _mm256_fmadd_pd(_mm256_loadu_pd(lfc + k), _mm256_loadu_pd(y_prev + k), acc);
                                _mm256_storeu_pd(yc + k, acc);
                            }
                        }
#endif
                        for (; k < k_end; ++k) {
                            double rhs_v = bc[k] +
                                           gwc[k] * xo[k + w_shift] +
                                           gec[k] * xo[k + e_shift] +
                                           gsc[k] * xos[k] +
                                           gnc[k] * xon[k];
                            if (kz > 0) rhs_v += lfc[k] * y_prev[k];
                            yc[k] = rhs_v;
                        }

                        if (start == 1 && cnt > 0) {
                            const int kl = cnt - 1;
                            const int i_pos = 2 * kl + 1;
                            const double e_term = (i_pos + 1 < nx) ? (gec[kl] * xo[kl + 1]) : 0.0;
                            double rhs_v = bc[kl] + gwc[kl] * xo[kl] + e_term +
                                           gsc[kl] * xos[kl] + gnc[kl] * xon[kl];
                            if (kz > 0) rhs_v += lfc[kl] * y_prev[kl];
                            yc[kl] = rhs_v;
                        }
                    }

                    // Backward Thomas substitution along kz = nz - 1 .. 0
                    {
                        const std::size_t ro = j_off + static_cast<std::size_t>(nz - 1) * static_cast<std::size_t>(stride);
                        double* xc = rb_x[c].data() + ro;
                        const double* yc = rb_y[c].data() + ro;
                        const double* invd = rb_inv_d[c].data() + ro;
                        int k = 0;
#if defined(__AVX2__)
                        for (; k + 4 <= cnt; k += 4) {
                            _mm256_storeu_pd(xc + k, _mm256_mul_pd(_mm256_loadu_pd(yc + k), _mm256_loadu_pd(invd + k)));
                        }
#endif
                        for (; k < cnt; ++k) xc[k] = yc[k] * invd[k];
                    }
                    for (int kz = nz - 2; kz >= 0; --kz) {
                        const std::size_t ro = j_off + static_cast<std::size_t>(kz) * static_cast<std::size_t>(stride);
                        double* xc = rb_x[c].data() + ro;
                        const double* x_next = xc + stride;
                        const double* yc = rb_y[c].data() + ro;
                        const double* gtc = rb_gt[c].data() + ro;
                        const double* invd = rb_inv_d[c].data() + ro;
                        int k = 0;
#if defined(__AVX2__)
                        for (; k + 4 <= cnt; k += 4) {
                            __m256d num = _mm256_fmadd_pd(_mm256_loadu_pd(gtc + k), _mm256_loadu_pd(x_next + k), _mm256_loadu_pd(yc + k));
                            _mm256_storeu_pd(xc + k, _mm256_mul_pd(num, _mm256_loadu_pd(invd + k)));
                        }
#endif
                        for (; k < cnt; ++k) {
                            xc[k] = (yc[k] + gtc[k] * x_next[k]) * invd[k];
                        }
                    }
                }
            }
        }
    }

    double compute_residual_into_buf(bool use_omp) {
        double max_r = 0.0;
        const std::size_t j_stride = static_cast<std::size_t>(nz) * static_cast<std::size_t>(stride);

        #pragma omp parallel for reduction(max:max_r) schedule(static) if (use_omp && ny >= 48)
        for (int j = 0; j < ny; ++j) {
            const std::size_t j_off = static_cast<std::size_t>(j) * j_stride;
            const std::size_t js_off = (j > 0) ? (j_off - j_stride) : j_off;
            const std::size_t jn_off = (j + 1 < ny) ? (j_off + j_stride) : j_off;

            for (int kz = 0; kz < nz; ++kz) {
                const std::size_t z_off = static_cast<std::size_t>(kz) * static_cast<std::size_t>(stride);
                const std::size_t ro = j_off + z_off;
                const std::size_t ro_s = js_off + z_off;
                const std::size_t ro_n = jn_off + z_off;
                const std::size_t fbase = (static_cast<std::size_t>(kz) * static_cast<std::size_t>(ny) +
                                           static_cast<std::size_t>(j)) *
                                          static_cast<std::size_t>(nx);

                for (int c = 0; c < 2; ++c) {
                    const int o = 1 - c;
                    const int start = (j ^ c) & 1;
                    const int cnt = row_count(j, c);
                    const int w_shift = (start == 0) ? -1 : 0;
                    const int e_shift = (start == 0) ? 0 : 1;

                    for (int k = 0; k < cnt; ++k) {
                        const int i = start + 2 * k;
                        const std::size_t off = ro + static_cast<std::size_t>(k);
                        double nb = 0.0;
                        if (i > 0) nb += rb_gw[c][off] * rb_x[o][ro + static_cast<std::size_t>(k + w_shift)];
                        if (i + 1 < nx) nb += rb_ge[c][off] * rb_x[o][ro + static_cast<std::size_t>(k + e_shift)];
                        if (j > 0) nb += rb_gs[c][off] * rb_x[o][ro_s + static_cast<std::size_t>(k)];
                        if (j + 1 < ny) nb += rb_gn[c][off] * rb_x[o][ro_n + static_cast<std::size_t>(k)];
                        if (kz > 0) nb += rb_gb[c][off] * rb_x[c][off - static_cast<std::size_t>(stride)];
                        if (kz + 1 < nz) nb += rb_gt[c][off] * rb_x[c][off + static_cast<std::size_t>(stride)];
                        const double r = rb_b[c][off] - (rb_ap[c][off] * rb_x[c][off] - nb);
                        res_buf[fbase + static_cast<std::size_t>(i)] = r;
                        max_r = std::max(max_r, std::abs(r));
                    }
                }
            }
        }
        return max_r;
    }
};

// Variational 27-point full-weighting restriction R = P^T (strictly conserves 3D FVM flux)
inline void restrict_3d_pt(const ZLineRB3DLevel& fine, ZLineRB3DLevel& coarse, bool use_omp) {
    const int nxf = fine.nx;
    const int nyf = fine.ny;
    const int nzf = fine.nz;
    const auto& rf = fine.res_buf;

    #pragma omp parallel for schedule(static) if (use_omp && coarse.ny >= 48)
    for (int jc = 0; jc < coarse.ny; ++jc) {
        const int jf = 2 * jc;
        for (int kc = 0; kc < coarse.nz; ++kc) {
            const int kf = 2 * kc;
            const std::size_t cro = coarse.off_jkz(jc, kc);
            for (int ic = 0; ic < coarse.nx; ++ic) {
                const int ifx = 2 * ic;
                double sum = 0.0;
                for (int dk = -1; dk <= 1; ++dk) {
                    const int kk = kf + dk;
                    if (kk < 0 || kk >= nzf) continue;
                    const double wz = (dk == 0) ? 1.0 : 0.5;
                    const std::size_t kbase = static_cast<std::size_t>(kk) * static_cast<std::size_t>(nyf);
                    for (int dj = -1; dj <= 1; ++dj) {
                        const int jj = jf + dj;
                        if (jj < 0 || jj >= nyf) continue;
                        const double wy = (dj == 0) ? 1.0 : 0.5;
                        const std::size_t jbase = (kbase + static_cast<std::size_t>(jj)) * static_cast<std::size_t>(nxf);
                        const double wzy = wz * wy;
                        sum += wzy * rf[jbase + static_cast<std::size_t>(ifx)];
                        if (ifx > 0) sum += 0.5 * wzy * rf[jbase + static_cast<std::size_t>(ifx - 1)];
                        if (ifx + 1 < nxf) sum += 0.5 * wzy * rf[jbase + static_cast<std::size_t>(ifx + 1)];
                    }
                }
                const int cc = (ic + jc) & 1;
                coarse.rb_b[cc][cro + static_cast<std::size_t>(ic / 2)] = sum;
            }
        }
    }
}

// Trilinear prolongation P: add (or overwrite) coarse grid into fine ZLineRB3DLevel
inline void prolongate_3d_add(const ZLineRB3DLevel& coarse, ZLineRB3DLevel& fine, bool overwrite, bool use_omp) {
    const int nxc = coarse.nx;
    const int nyc = coarse.ny;
    const int nzc = coarse.nz;

    auto c_val = [&](int ic, int jc, int kc) -> double {
        const int cc = (ic + jc) & 1;
        return coarse.rb_x[cc][coarse.off_jkz(jc, kc) + static_cast<std::size_t>(ic / 2)];
    };

    #pragma omp parallel for schedule(static) if (use_omp && fine.ny >= 48)
    for (int jf = 0; jf < fine.ny; ++jf) {
        const int jc = jf / 2;
        const int jc1 = std::min(jc + 1, nyc - 1);
        const bool y_odd = (jf & 1) != 0;

        for (int kf = 0; kf < fine.nz; ++kf) {
            const int kc = kf / 2;
            const int kc1 = std::min(kc + 1, nzc - 1);
            const bool z_odd = (kf & 1) != 0;

            const std::size_t fro = fine.off_jkz(jf, kf);
            for (int ifx = 0; ifx < fine.nx; ++ifx) {
                const int ic = ifx / 2;
                const int ic1 = std::min(ic + 1, nxc - 1);
                const bool x_odd = (ifx & 1) != 0;

                double v = 0.0;
                if (!x_odd && !y_odd && !z_odd) {
                    v = c_val(ic, jc, kc);
                } else if (x_odd && !y_odd && !z_odd) {
                    v = 0.5 * (c_val(ic, jc, kc) + c_val(ic1, jc, kc));
                } else if (!x_odd && y_odd && !z_odd) {
                    v = 0.5 * (c_val(ic, jc, kc) + c_val(ic, jc1, kc));
                } else if (!x_odd && !y_odd && z_odd) {
                    v = 0.5 * (c_val(ic, jc, kc) + c_val(ic, jc, kc1));
                } else if (x_odd && y_odd && !z_odd) {
                    v = 0.25 * (c_val(ic, jc, kc) + c_val(ic1, jc, kc) +
                                c_val(ic, jc1, kc) + c_val(ic1, jc1, kc));
                } else if (x_odd && !y_odd && z_odd) {
                    v = 0.25 * (c_val(ic, jc, kc) + c_val(ic1, jc, kc) +
                                c_val(ic, jc, kc1) + c_val(ic1, jc, kc1));
                } else if (!x_odd && y_odd && z_odd) {
                    v = 0.25 * (c_val(ic, jc, kc) + c_val(ic, jc1, kc) +
                                c_val(ic, jc, kc1) + c_val(ic, jc1, kc1));
                } else {
                    v = 0.125 * (c_val(ic, jc, kc) + c_val(ic1, jc, kc) +
                                 c_val(ic, jc1, kc) + c_val(ic1, jc1, kc) +
                                 c_val(ic, jc, kc1) + c_val(ic1, jc, kc1) +
                                 c_val(ic, jc1, kc1) + c_val(ic1, jc1, kc1));
                }

                const int cf = (ifx + jf) & 1;
                double& dst = fine.rb_x[cf][fro + static_cast<std::size_t>(ifx / 2)];
                dst = overwrite ? v : (dst + v);
            }
        }
    }
}

} // namespace thermal3d_detail

// v0 3D Scalar SOR baseline
inline Thermal3DSolveStats solve_v0_3d_scalar_sor(
    const oracle::Thermal3DProblem& prob,
    std::vector<double>& T,
    double tol = 8e-13,
    int max_iters = 20000) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto st = thermal3d_detail::build_stencil_3d(prob);
    const std::size_t n = static_cast<std::size_t>(prob.nx) *
                          static_cast<std::size_t>(prob.ny) *
                          static_cast<std::size_t>(prob.nz);
    T.assign(n, prob.T_coolant);

    constexpr double pi = 3.14159265358979323846;
    const double rho_j = (std::cos(pi / static_cast<double>(prob.nx - 1)) +
                          std::cos(pi / static_cast<double>(prob.ny - 1)) +
                          std::cos(pi / static_cast<double>(prob.nz - 1))) / 3.0;
    const double omega = std::min(1.97, 2.0 / (1.0 + 0.4 * std::sqrt(std::max(1e-12, 1.0 - rho_j * rho_j))));

    const std::size_t nx = static_cast<std::size_t>(prob.nx);
    const std::size_t plane = nx * static_cast<std::size_t>(prob.ny);

    int it = 0;
    double res_inf = 1e30;
    for (it = 1; it <= max_iters; ++it) {
        for (int kz = 0; kz < prob.nz; ++kz) {
            for (int j = 0; j < prob.ny; ++j) {
                const std::size_t row = static_cast<std::size_t>(kz) * plane +
                                        static_cast<std::size_t>(j) * nx;
                for (int i = 0; i < prob.nx; ++i) {
                    const std::size_t id = row + static_cast<std::size_t>(i);
                    double nb = 0.0;
                    if (i > 0) nb += st.gw[id] * T[id - 1];
                    if (i + 1 < prob.nx) nb += st.ge[id] * T[id + 1];
                    if (j > 0) nb += st.gs[id] * T[id - nx];
                    if (j + 1 < prob.ny) nb += st.gn[id] * T[id + nx];
                    if (kz > 0) nb += st.gb[id] * T[id - plane];
                    if (kz + 1 < prob.nz) nb += st.gt[id] * T[id + plane];
                    const double gs = (st.rhs[id] + nb) * st.inv_aP[id];
                    T[id] += omega * (gs - T[id]);
                }
            }
        }

        if ((it % 15) == 0 || it == max_iters) {
            res_inf = 0.0;
            for (int kz = 0; kz < prob.nz; ++kz) {
                for (int j = 0; j < prob.ny; ++j) {
                    const std::size_t row = static_cast<std::size_t>(kz) * plane +
                                            static_cast<std::size_t>(j) * nx;
                    for (int i = 0; i < prob.nx; ++i) {
                        const std::size_t id = row + static_cast<std::size_t>(i);
                        double nb = 0.0;
                        if (i > 0) nb += st.gw[id] * T[id - 1];
                        if (i + 1 < prob.nx) nb += st.ge[id] * T[id + 1];
                        if (j > 0) nb += st.gs[id] * T[id - nx];
                        if (j + 1 < prob.ny) nb += st.gn[id] * T[id + nx];
                        if (kz > 0) nb += st.gb[id] * T[id - plane];
                        if (kz + 1 < prob.nz) nb += st.gt[id] * T[id + plane];
                        const double r = (st.aP[id] * T[id] - nb) - st.rhs[id];
                        res_inf = std::max(res_inf, std::abs(r));
                    }
                }
            }
            if (res_inf < tol) break;
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    Thermal3DSolveStats stats{};
    stats.iterations = it;
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.final_residual_inf = res_inf;
    return stats;
}

// v5 3D AVX2+FMA+OpenMP Z-Line Red-Black Full Geometric Multigrid Solver
inline Thermal3DSolveStats solve_v5_3d_avx2_multigrid(
    const oracle::Thermal3DProblem& prob,
    std::vector<double>& T,
    double tol = 8e-13,
    int max_cycles = 50,
    bool use_omp = true) {
    const auto t0 = std::chrono::steady_clock::now();

    std::vector<oracle::Thermal3DProblem> probs;
    probs.push_back(prob);
    while (probs.back().nx > 5 && probs.back().ny > 5 && probs.back().nz > 5 &&
           ((probs.back().nx - 1) % 2 == 0) &&
           ((probs.back().ny - 1) % 2 == 0) &&
           ((probs.back().nz - 1) % 2 == 0)) {
        probs.push_back(thermal3d_detail::coarsen_3d_problem(probs.back()));
    }

    const std::size_t nlevels = probs.size();
    std::vector<thermal3d_detail::ZLineRB3DLevel> levels(nlevels);
    for (std::size_t l = 0; l < nlevels; ++l) {
        const auto st = thermal3d_detail::build_stencil_3d(probs[l]);
        levels[l].init_from_stencil(st);
    }

    // Initialize fine grid to T_coolant
    for (int c = 0; c < 2; ++c) {
        std::fill(levels[0].rb_x[c].begin(), levels[0].rb_x[c].end(), prob.T_coolant);
    }

    auto vcycle = [&](auto&& self, std::size_t l) -> void {
        if (l + 1 == nlevels) {
            // Coarsest 5x5x5 grid: 30 Z-line RB sweeps solve to machine precision
            levels[l].smooth_zline_rb(30, false);
            return;
        }
        levels[l].smooth_zline_rb(2, use_omp);
        (void)levels[l].compute_residual_into_buf(use_omp);
        thermal3d_detail::restrict_3d_pt(levels[l], levels[l + 1], use_omp);
        levels[l + 1].zero_x();
        self(self, l + 1);
        thermal3d_detail::prolongate_3d_add(levels[l + 1], levels[l], false, use_omp);
        levels[l].smooth_zline_rb(2, use_omp);
    };

    int cyc = 0;
    double res_inf = 1e30;
    for (cyc = 1; cyc <= max_cycles; ++cyc) {
        vcycle(vcycle, 0);
        res_inf = levels[0].compute_residual_into_buf(use_omp);
        if (res_inf < tol) break;
    }

    levels[0].unpack_x(T);
    const auto t1 = std::chrono::steady_clock::now();

    Thermal3DSolveStats stats{};
    stats.iterations = cyc;
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.final_residual_inf = res_inf;
    return stats;
}

} // namespace northstar::solvers
