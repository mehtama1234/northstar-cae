#pragma once

#include "../oracle/cae_v3_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct HelmholtzSolveStats {
    double elapsed_ms = 0.0;
    int iterations = 0;
    double residual_inf = 0.0;
};

namespace detail_helm {

using cplx = std::complex<double>;

struct HelmLevel {
    int nx = 0;
    int ny = 0;
    double hx = 0.0;
    double hy = 0.0;
    double inv_hx2 = 0.0;
    double inv_hy2 = 0.0;
    double k = 0.0;
    double shift_beta = 0.5;
    // Shifted-Laplacian M = -(nabla^2 + (1 - i * beta) * k^2)
    // Interior diag: (2/hx^2 + 2/hy^2 - k^2) + i * (beta * k^2)
    double m_diag_re = 0.0;
    double m_diag_im = 0.0;
    // Robin outlet diag (half-cell): (1/hx^2 + 1/hy^2 - 0.5*k^2) + i * (0.5*beta*k^2 - k/hx)
    double m_rob_re = 0.0;
    double m_rob_im = 0.0;

    std::vector<double> u_re, u_im;
    std::vector<double> f_re, f_im;
    std::vector<double> r_re, r_im;
};

inline HelmLevel make_helm_level(
    int nx,
    int ny,
    double Lx,
    double Ly,
    double k,
    double shift_beta) {
    HelmLevel lv{};
    lv.nx = nx;
    lv.ny = ny;
    lv.hx = Lx / static_cast<double>(nx - 1);
    lv.hy = Ly / static_cast<double>(ny - 1);
    lv.inv_hx2 = lv.hy / lv.hx; // rx
    lv.inv_hy2 = lv.hx / lv.hy; // ry
    lv.k = k;
    lv.shift_beta = shift_beta;
    const double k2_a = k * k * lv.hx * lv.hy;
    // Strictly diagonally dominant FVM Shifted-Laplacian M = -nabla^2 + i * beta * k^2
    lv.m_diag_re = 2.0 * lv.inv_hx2 + 2.0 * lv.inv_hy2;
    lv.m_diag_im = shift_beta * k2_a;
    lv.m_rob_re = lv.inv_hx2 + lv.inv_hy2;
    lv.m_rob_im = 0.5 * shift_beta * k2_a - k * lv.hy;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    lv.u_re.assign(n, 0.0);
    lv.u_im.assign(n, 0.0);
    lv.f_re.assign(n, 0.0);
    lv.f_im.assign(n, 0.0);
    lv.r_re.assign(n, 0.0);
    lv.r_im.assign(n, 0.0);
    return lv;
}

inline void build_helm_rhs(
    const oracle::HelmholtzProblem& prob,
    std::vector<double>& b_re,
    std::vector<double>& b_im) {
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    b_re.assign(n, 0.0);
    b_im.assign(n, 0.0);
    const double rx = prob.hy() / prob.hx();
    const double cell_area = prob.hx() * prob.hy();

    for (int j = 1; j < prob.ny - 1; ++j) {
        for (int i = 1; i < prob.nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            double br = cell_area * prob.f_re[id];
            double bi = cell_area * prob.f_im[id];
            if (i == 1) {
                br += rx * prob.g_in_re[static_cast<std::size_t>(j)];
                bi += rx * prob.g_in_im[static_cast<std::size_t>(j)];
            }
            b_re[id] = br;
            b_im[id] = bi;
        }
        const std::size_t id_out = prob.idx(prob.nx - 1, j);
        b_re[id_out] = 0.5 * cell_area * prob.f_re[id_out];
        b_im[id_out] = 0.5 * cell_area * prob.f_im[id_out];
    }
}

// Exact homogeneous-Dirichlet cell-integrated Helmholtz operator H * x (scalar)
inline void apply_helm_scalar(
    const oracle::HelmholtzProblem& prob,
    const std::vector<double>& xr,
    const std::vector<double>& xi,
    std::vector<double>& yr,
    std::vector<double>& yi) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double rx = hy / hx;
    const double ry = hx / hy;
    const double k2_a = prob.k * prob.k * hx * hy;
    const double d_int = 2.0 * rx + 2.0 * ry - k2_a;
    const double d_rob_re = rx + ry - 0.5 * k2_a;
    const double d_rob_im = -prob.k * hy;

    yr.assign(xr.size(), 0.0);
    yi.assign(xi.size(), 0.0);

    for (int j = 1; j < ny - 1; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            yr[id] = d_int * xr[id] - rx * (xr[id - 1] + xr[id + 1]) -
                     ry * (xr[id - static_cast<std::size_t>(nx)] +
                           xr[id + static_cast<std::size_t>(nx)]);
            yi[id] = d_int * xi[id] - rx * (xi[id - 1] + xi[id + 1]) -
                     ry * (xi[id - static_cast<std::size_t>(nx)] +
                           xi[id + static_cast<std::size_t>(nx)]);
        }
        // Outlet Robin BC at i = nx - 1
        const std::size_t id = row + static_cast<std::size_t>(nx - 1);
        const double er = xr[id];
        const double ei = xi[id];
        yr[id] = (d_rob_re * er - d_rob_im * ei) - rx * xr[id - 1] -
                 0.5 * ry * (xr[id - static_cast<std::size_t>(nx)] +
                             xr[id + static_cast<std::size_t>(nx)]);
        yi[id] = (d_rob_re * ei + d_rob_im * er) - rx * xi[id - 1] -
                 0.5 * ry * (xi[id - static_cast<std::size_t>(nx)] +
                             xi[id + static_cast<std::size_t>(nx)]);
    }
}

// Exact homogeneous-Dirichlet cell-integrated Helmholtz operator H * x (AVX2+FMA+OpenMP)
inline void apply_helm_avx2(
    const oracle::HelmholtzProblem& prob,
    const std::vector<double>& xr,
    const std::vector<double>& xi,
    std::vector<double>& yr,
    std::vector<double>& yi) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double rx = hy / hx;
    const double ry = hx / hy;
    const double k2_a = prob.k * prob.k * hx * hy;
    const double d_int = 2.0 * rx + 2.0 * ry - k2_a;
    const double d_rob_re = rx + ry - 0.5 * k2_a;
    const double d_rob_im = -prob.k * hy;

    const double* pxr = xr.data();
    const double* pxi = xi.data();
    double* pyr = yr.data();
    double* pyi = yi.data();

    // Zero top/bottom rows
    std::fill(pyr, pyr + nx, 0.0);
    std::fill(pyi, pyi + nx, 0.0);
    const std::size_t top_row = static_cast<std::size_t>(ny - 1) * static_cast<std::size_t>(nx);
    std::fill(pyr + top_row, pyr + top_row + nx, 0.0);
    std::fill(pyi + top_row, pyi + top_row + nx, 0.0);

#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < ny - 1; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        pyr[row] = 0.0;
        pyi[row] = 0.0;

        int i = 1;
#if defined(__AVX2__)
        const __m256d vd = _mm256_set1_pd(d_int);
        const __m256d vx = _mm256_set1_pd(rx);
        const __m256d vy = _mm256_set1_pd(ry);
        for (; i + 4 <= nx - 1; i += 4) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            __m256d ar = _mm256_mul_pd(vd, _mm256_loadu_pd(pxr + id));
            ar = _mm256_fnmadd_pd(
                vx, _mm256_add_pd(_mm256_loadu_pd(pxr + id - 1), _mm256_loadu_pd(pxr + id + 1)), ar);
            ar = _mm256_fnmadd_pd(
                vy,
                _mm256_add_pd(
                    _mm256_loadu_pd(pxr + id - static_cast<std::size_t>(nx)),
                    _mm256_loadu_pd(pxr + id + static_cast<std::size_t>(nx))),
                ar);
            _mm256_storeu_pd(pyr + id, ar);

            __m256d ai = _mm256_mul_pd(vd, _mm256_loadu_pd(pxi + id));
            ai = _mm256_fnmadd_pd(
                vx, _mm256_add_pd(_mm256_loadu_pd(pxi + id - 1), _mm256_loadu_pd(pxi + id + 1)), ai);
            ai = _mm256_fnmadd_pd(
                vy,
                _mm256_add_pd(
                    _mm256_loadu_pd(pxi + id - static_cast<std::size_t>(nx)),
                    _mm256_loadu_pd(pxi + id + static_cast<std::size_t>(nx))),
                ai);
            _mm256_storeu_pd(pyi + id, ai);
        }
#endif
        for (; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            pyr[id] = d_int * pxr[id] - rx * (pxr[id - 1] + pxr[id + 1]) -
                      ry * (pxr[id - static_cast<std::size_t>(nx)] +
                            pxr[id + static_cast<std::size_t>(nx)]);
            pyi[id] = d_int * pxi[id] - rx * (pxi[id - 1] + pxi[id + 1]) -
                      ry * (pxi[id - static_cast<std::size_t>(nx)] +
                            pxi[id + static_cast<std::size_t>(nx)]);
        }

        const std::size_t id = row + static_cast<std::size_t>(nx - 1);
        const double er = pxr[id];
        const double ei = pxi[id];
        pyr[id] = (d_rob_re * er - d_rob_im * ei) - rx * pxr[id - 1] -
                  0.5 * ry * (pxr[id - static_cast<std::size_t>(nx)] +
                              pxr[id + static_cast<std::size_t>(nx)]);
        pyi[id] = (d_rob_re * ei + d_rob_im * er) - rx * pxi[id - 1] -
                  0.5 * ry * (pxi[id - static_cast<std::size_t>(nx)] +
                              pxi[id + static_cast<std::size_t>(nx)]);
    }
}

// Hermitian inner product <a, b> = sum conj(a_i) * b_i
inline cplx hdot(
    const std::vector<double>& ar,
    const std::vector<double>& ai,
    const std::vector<double>& br,
    const std::vector<double>& bi) {
    const std::size_t n = ar.size();
    double re = 0.0;
    double im = 0.0;
    const double* par = ar.data();
    const double* pai = ai.data();
    const double* pbr = br.data();
    const double* pbi = bi.data();
#if defined(_OPENMP)
#pragma omp parallel for reduction(+ : re, im) schedule(static)
#endif
    for (std::size_t i = 0; i < n; ++i) {
        re += par[i] * pbr[i] + pai[i] * pbi[i];
        im += par[i] * pbi[i] - pai[i] * pbr[i];
    }
    return cplx(re, im);
}

inline cplx hdot_scalar(
    const std::vector<double>& ar,
    const std::vector<double>& ai,
    const std::vector<double>& br,
    const std::vector<double>& bi) {
    const std::size_t n = ar.size();
    double re = 0.0;
    double im = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        re += ar[i] * br[i] + ai[i] * bi[i];
        im += ar[i] * bi[i] - ai[i] * br[i];
    }
    return cplx(re, im);
}

// Damped Red-Black Gauss-Seidel smoother for Shifted-Laplacian M
inline void smooth_shifted_rb_gs(HelmLevel& lv, int sweeps, double omega) {
    const int nx = lv.nx;
    const int ny = lv.ny;
    const double ix2 = lv.inv_hx2;
    const double iy2 = lv.inv_hy2;

    const double d_den = lv.m_diag_re * lv.m_diag_re + lv.m_diag_im * lv.m_diag_im;
    const double inv_d_re = lv.m_diag_re / d_den;
    const double inv_d_im = -lv.m_diag_im / d_den;

    const double r_den = lv.m_rob_re * lv.m_rob_re + lv.m_rob_im * lv.m_rob_im;
    const double inv_r_re = lv.m_rob_re / r_den;
    const double inv_r_im = -lv.m_rob_im / r_den;

    double* ur = lv.u_re.data();
    double* ui = lv.u_im.data();
    const double* fr = lv.f_re.data();
    const double* fi = lv.f_im.data();

    for (int s = 0; s < sweeps; ++s) {
        for (int color = 0; color < 2; ++color) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (nx * ny >= 2048)
#endif
            for (int j = 1; j < ny - 1; ++j) {
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                const int i_start = 1 + ((j + 1 + color) & 1);
                for (int i = i_start; i < nx - 1; i += 2) {
                    const std::size_t id = row + static_cast<std::size_t>(i);
                    const double rhs_r = fr[id] + ix2 * (ur[id - 1] + ur[id + 1]) +
                                         iy2 * (ur[id - static_cast<std::size_t>(nx)] +
                                                ur[id + static_cast<std::size_t>(nx)]);
                    const double rhs_i = fi[id] + ix2 * (ui[id - 1] + ui[id + 1]) +
                                         iy2 * (ui[id - static_cast<std::size_t>(nx)] +
                                                ui[id + static_cast<std::size_t>(nx)]);
                    const double new_r = rhs_r * inv_d_re - rhs_i * inv_d_im;
                    const double new_i = rhs_r * inv_d_im + rhs_i * inv_d_re;
                    ur[id] += omega * (new_r - ur[id]);
                    ui[id] += omega * (new_i - ui[id]);
                }
                // Robin outlet node i = nx - 1 if it matches color
                if (((nx - 1 + j) & 1) == color) {
                    const std::size_t id = row + static_cast<std::size_t>(nx - 1);
                    const double rhs_r = fr[id] + ix2 * ur[id - 1] +
                                         0.5 * iy2 * (ur[id - static_cast<std::size_t>(nx)] +
                                                      ur[id + static_cast<std::size_t>(nx)]);
                    const double rhs_i = fi[id] + ix2 * ui[id - 1] +
                                         0.5 * iy2 * (ui[id - static_cast<std::size_t>(nx)] +
                                                      ui[id + static_cast<std::size_t>(nx)]);
                    const double new_r = rhs_r * inv_r_re - rhs_i * inv_r_im;
                    const double new_i = rhs_r * inv_r_im + rhs_i * inv_r_re;
                    ur[id] += omega * (new_r - ur[id]);
                    ui[id] += omega * (new_i - ui[id]);
                }
            }
        }
    }
}

inline void compute_shifted_residual(HelmLevel& lv) {
    const int nx = lv.nx;
    const int ny = lv.ny;
    const double ix2 = lv.inv_hx2;
    const double iy2 = lv.inv_hy2;
    const double* ur = lv.u_re.data();
    const double* ui = lv.u_im.data();
    const double* fr = lv.f_re.data();
    const double* fi = lv.f_im.data();
    double* rr = lv.r_re.data();
    double* ri = lv.r_im.data();

    std::fill(rr, rr + nx, 0.0);
    std::fill(ri, ri + nx, 0.0);
    const std::size_t top = static_cast<std::size_t>(ny - 1) * static_cast<std::size_t>(nx);
    std::fill(rr + top, rr + top + nx, 0.0);
    std::fill(ri + top, ri + top + nx, 0.0);

#if defined(_OPENMP)
#pragma omp parallel for schedule(static) if (nx * ny >= 2048)
#endif
    for (int j = 1; j < ny - 1; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        rr[row] = 0.0;
        ri[row] = 0.0;
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            const double mr = (lv.m_diag_re * ur[id] - lv.m_diag_im * ui[id]) -
                              ix2 * (ur[id - 1] + ur[id + 1]) -
                              iy2 * (ur[id - static_cast<std::size_t>(nx)] +
                                     ur[id + static_cast<std::size_t>(nx)]);
            const double mi = (lv.m_diag_re * ui[id] + lv.m_diag_im * ur[id]) -
                              ix2 * (ui[id - 1] + ui[id + 1]) -
                              iy2 * (ui[id - static_cast<std::size_t>(nx)] +
                                     ui[id + static_cast<std::size_t>(nx)]);
            rr[id] = fr[id] - mr;
            ri[id] = fi[id] - mi;
        }
        const std::size_t id = row + static_cast<std::size_t>(nx - 1);
        const double mr = (lv.m_rob_re * ur[id] - lv.m_rob_im * ui[id]) - ix2 * ur[id - 1] -
                          0.5 * iy2 * (ur[id - static_cast<std::size_t>(nx)] +
                                       ur[id + static_cast<std::size_t>(nx)]);
        const double mi = (lv.m_rob_re * ui[id] + lv.m_rob_im * ur[id]) - ix2 * ui[id - 1] -
                          0.5 * iy2 * (ui[id - static_cast<std::size_t>(nx)] +
                                       ui[id + static_cast<std::size_t>(nx)]);
        rr[id] = fr[id] - mr;
        ri[id] = fi[id] - mi;
    }
}

inline void restrict_full_weight(const HelmLevel& fine, HelmLevel& coarse) {
    const int fnx = fine.nx;
    const int cnx = coarse.nx;
    const int cny = coarse.ny;
    std::fill(coarse.f_re.begin(), coarse.f_re.end(), 0.0);
    std::fill(coarse.f_im.begin(), coarse.f_im.end(), 0.0);

    for (int jc = 1; jc < cny - 1; ++jc) {
        const int jf = 2 * jc;
        for (int ic = 1; ic < cnx - 1; ++ic) {
            const int if_ = 2 * ic;
            const std::size_t fc = static_cast<std::size_t>(jf) * static_cast<std::size_t>(fnx) +
                                   static_cast<std::size_t>(if_);
            const std::size_t cc = static_cast<std::size_t>(jc) * static_cast<std::size_t>(cnx) +
                                   static_cast<std::size_t>(ic);
            const std::size_t fnxs = static_cast<std::size_t>(fnx);
            coarse.f_re[cc] =
                1.0 * fine.r_re[fc] +
                0.5 * (fine.r_re[fc - 1] + fine.r_re[fc + 1] + fine.r_re[fc - fnxs] + fine.r_re[fc + fnxs]) +
                0.25 * (fine.r_re[fc - fnxs - 1] + fine.r_re[fc - fnxs + 1] +
                        fine.r_re[fc + fnxs - 1] + fine.r_re[fc + fnxs + 1]);
            coarse.f_im[cc] =
                1.0 * fine.r_im[fc] +
                0.5 * (fine.r_im[fc - 1] + fine.r_im[fc + 1] + fine.r_im[fc - fnxs] + fine.r_im[fc + fnxs]) +
                0.25 * (fine.r_im[fc - fnxs - 1] + fine.r_im[fc - fnxs + 1] +
                        fine.r_im[fc + fnxs - 1] + fine.r_im[fc + fnxs + 1]);
        }
        // Robin outlet boundary ic = cnx - 1 (half-cell)
        const int if_ = fnx - 1;
        const std::size_t fc = static_cast<std::size_t>(jf) * static_cast<std::size_t>(fnx) +
                               static_cast<std::size_t>(if_);
        const std::size_t cc = static_cast<std::size_t>(jc) * static_cast<std::size_t>(cnx) +
                               static_cast<std::size_t>(cnx - 1);
        const std::size_t fnxs = static_cast<std::size_t>(fnx);
        coarse.f_re[cc] = 2.0 * fine.r_re[fc] +
                          1.0 * (fine.r_re[fc - fnxs] + fine.r_re[fc + fnxs]);
        coarse.f_im[cc] = 2.0 * fine.r_im[fc] +
                          1.0 * (fine.r_im[fc - fnxs] + fine.r_im[fc + fnxs]);
    }
}

inline void prolong_add_bilinear(const HelmLevel& coarse, HelmLevel& fine) {
    const int fnx = fine.nx;
    const int cnx = coarse.nx;
    const int cny = coarse.ny;

    for (int jc = 0; jc < cny - 1; ++jc) {
        const int jf = 2 * jc;
        for (int ic = 0; ic < cnx - 1; ++ic) {
            const int if_ = 2 * ic;
            const std::size_t c00 = static_cast<std::size_t>(jc) * static_cast<std::size_t>(cnx) +
                                    static_cast<std::size_t>(ic);
            const std::size_t c10 = c00 + 1;
            const std::size_t c01 = c00 + static_cast<std::size_t>(cnx);
            const std::size_t c11 = c01 + 1;

            const std::size_t f00 = static_cast<std::size_t>(jf) * static_cast<std::size_t>(fnx) +
                                    static_cast<std::size_t>(if_);
            const std::size_t f10 = f00 + 1;
            const std::size_t f01 = f00 + static_cast<std::size_t>(fnx);
            const std::size_t f11 = f01 + 1;

            if (jf > 0 && if_ > 0) {
                fine.u_re[f00] += coarse.u_re[c00];
                fine.u_im[f00] += coarse.u_im[c00];
            }
            if (jf > 0) {
                fine.u_re[f10] += 0.5 * (coarse.u_re[c00] + coarse.u_re[c10]);
                fine.u_im[f10] += 0.5 * (coarse.u_im[c00] + coarse.u_im[c10]);
            }
            if (if_ > 0) {
                fine.u_re[f01] += 0.5 * (coarse.u_re[c00] + coarse.u_re[c01]);
                fine.u_im[f01] += 0.5 * (coarse.u_im[c00] + coarse.u_im[c01]);
            }
            fine.u_re[f11] += 0.25 * (coarse.u_re[c00] + coarse.u_re[c10] + coarse.u_re[c01] + coarse.u_re[c11]);
            fine.u_im[f11] += 0.25 * (coarse.u_im[c00] + coarse.u_im[c10] + coarse.u_im[c01] + coarse.u_im[c11]);
        }
        // Right boundary if_ = fnx - 1
        const int if_ = fnx - 1;
        const std::size_t c0 = static_cast<std::size_t>(jc) * static_cast<std::size_t>(cnx) +
                               static_cast<std::size_t>(cnx - 1);
        const std::size_t c1 = c0 + static_cast<std::size_t>(cnx);
        const std::size_t f0 = static_cast<std::size_t>(jf) * static_cast<std::size_t>(fnx) +
                               static_cast<std::size_t>(if_);
        const std::size_t f1 = f0 + static_cast<std::size_t>(fnx);
        if (jf > 0) {
            fine.u_re[f0] += coarse.u_re[c0];
            fine.u_im[f0] += coarse.u_im[c0];
        }
        fine.u_re[f1] += 0.5 * (coarse.u_re[c0] + coarse.u_re[c1]);
        fine.u_im[f1] += 0.5 * (coarse.u_im[c0] + coarse.u_im[c1]);
    }
}

inline void vcycle_shifted(std::vector<HelmLevel>& levels, std::size_t lv_idx) {
    auto& lv = levels[lv_idx];
    if (lv_idx + 1 == levels.size()) {
        smooth_shifted_rb_gs(lv, 30, 0.75);
        return;
    }
    smooth_shifted_rb_gs(lv, 2, 0.75);
    compute_shifted_residual(lv);
    auto& coarse = levels[lv_idx + 1];
    restrict_full_weight(lv, coarse);
    std::fill(coarse.u_re.begin(), coarse.u_re.end(), 0.0);
    std::fill(coarse.u_im.begin(), coarse.u_im.end(), 0.0);
    vcycle_shifted(levels, lv_idx + 1);
    prolong_add_bilinear(coarse, lv);
    smooth_shifted_rb_gs(lv, 2, 0.75);
}

inline std::vector<HelmLevel> build_shifted_hierarchy(
    const oracle::HelmholtzProblem& prob,
    double shift_beta) {
    std::vector<HelmLevel> levels;
    int nx = prob.nx;
    int ny = prob.ny;
    while (true) {
        levels.push_back(make_helm_level(nx, ny, prob.Lx, prob.Ly, prob.k, shift_beta));
        if (((nx - 1) % 2 != 0) || ((ny - 1) % 2 != 0) || nx <= 9 || ny <= 9) {
            break;
        }
        nx = (nx - 1) / 2 + 1;
        ny = (ny - 1) / 2 + 1;
    }
    return levels;
}

inline void inject_dirichlet_inlet(
    const oracle::HelmholtzProblem& prob,
    std::vector<double>& E_re,
    std::vector<double>& E_im) {
    for (int j = 0; j < prob.ny; ++j) {
        const std::size_t id = prob.idx(0, j);
        E_re[id] = (j == 0 || j == prob.ny - 1) ? 0.0 : prob.g_in_re[static_cast<std::size_t>(j)];
        E_im[id] = (j == 0 || j == prob.ny - 1) ? 0.0 : prob.g_in_im[static_cast<std::size_t>(j)];
    }
}

} // namespace detail_helm

// Baseline v0: Scalar Unpreconditioned Complex BiCGSTAB
inline HelmholtzSolveStats solve_v0_helmholtz_scalar_bicgstab(
    const oracle::HelmholtzProblem& prob,
    std::vector<double>& E_re,
    std::vector<double>& E_im,
    double tol = 5e-13,
    int max_iters = 6000) {
    using detail_helm::cplx;
    const auto t0 = std::chrono::steady_clock::now();
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);

    std::vector<double> b_re, b_im;
    detail_helm::build_helm_rhs(prob, b_re, b_im);

    E_re.assign(n, 0.0);
    E_im.assign(n, 0.0);
    std::vector<double> r_re = b_re, r_im = b_im;
    std::vector<double> rh_re = b_re, rh_im = b_im;
    std::vector<double> p_re(n, 0.0), p_im(n, 0.0);
    std::vector<double> v_re(n, 0.0), v_im(n, 0.0);
    std::vector<double> s_re(n, 0.0), s_im(n, 0.0);
    std::vector<double> t_re(n, 0.0), t_im(n, 0.0);

    double res_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        res_inf = std::max(res_inf, std::hypot(r_re[i], r_im[i]));
    }

    cplx rho_prev(1.0, 0.0);
    cplx alpha(1.0, 0.0);
    cplx omega(1.0, 0.0);
    int iter = 0;

    for (iter = 1; iter <= max_iters && res_inf >= tol; ++iter) {
        const cplx rho = detail_helm::hdot_scalar(rh_re, rh_im, r_re, r_im);
        if (std::abs(rho) < 1e-300) break;

        if (iter == 1) {
            p_re = r_re;
            p_im = r_im;
        } else {
            const cplx beta = (rho / rho_prev) * (alpha / omega);
            for (std::size_t i = 0; i < n; ++i) {
                const cplx pv = cplx(p_re[i], p_im[i]) - omega * cplx(v_re[i], v_im[i]);
                const cplx pn = cplx(r_re[i], r_im[i]) + beta * pv;
                p_re[i] = pn.real();
                p_im[i] = pn.imag();
            }
        }

        detail_helm::apply_helm_scalar(prob, p_re, p_im, v_re, v_im);
        const cplx rh_v = detail_helm::hdot_scalar(rh_re, rh_im, v_re, v_im);
        if (std::abs(rh_v) < 1e-300) break;
        alpha = rho / rh_v;

        double s_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const cplx sv = cplx(r_re[i], r_im[i]) - alpha * cplx(v_re[i], v_im[i]);
            s_re[i] = sv.real();
            s_im[i] = sv.imag();
            s_inf = std::max(s_inf, std::abs(sv));
        }

        if (s_inf < tol) {
            for (std::size_t i = 0; i < n; ++i) {
                const cplx en = cplx(E_re[i], E_im[i]) + alpha * cplx(p_re[i], p_im[i]);
                E_re[i] = en.real();
                E_im[i] = en.imag();
            }
            detail_helm::apply_helm_scalar(prob, E_re, E_im, v_re, v_im);
            double true_res = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                r_re[i] = b_re[i] - v_re[i];
                r_im[i] = b_im[i] - v_im[i];
                true_res = std::max(true_res, std::hypot(r_re[i], r_im[i]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            rh_re = r_re;
            rh_im = r_im;
            p_re = r_re;
            p_im = r_im;
            rho_prev = cplx(1.0, 0.0);
            alpha = cplx(1.0, 0.0);
            omega = cplx(1.0, 0.0);
            continue;
        }

        detail_helm::apply_helm_scalar(prob, s_re, s_im, t_re, t_im);
        const cplx tt = detail_helm::hdot_scalar(t_re, t_im, t_re, t_im);
        const cplx ts = detail_helm::hdot_scalar(t_re, t_im, s_re, s_im);
        omega = (std::abs(tt) > 1e-300) ? (ts / tt) : cplx(0.0, 0.0);

        res_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const cplx en = cplx(E_re[i], E_im[i]) + alpha * cplx(p_re[i], p_im[i]) +
                            omega * cplx(s_re[i], s_im[i]);
            E_re[i] = en.real();
            E_im[i] = en.imag();
            const cplx rn = cplx(s_re[i], s_im[i]) - omega * cplx(t_re[i], t_im[i]);
            r_re[i] = rn.real();
            r_im[i] = rn.imag();
            res_inf = std::max(res_inf, std::abs(rn));
        }
        rho_prev = rho;
        if (res_inf < tol) {
            detail_helm::apply_helm_scalar(prob, E_re, E_im, v_re, v_im);
            double true_res = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                r_re[i] = b_re[i] - v_re[i];
                r_im[i] = b_im[i] - v_im[i];
                true_res = std::max(true_res, std::hypot(r_re[i], r_im[i]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            rh_re = r_re;
            rh_im = r_im;
            p_re = r_re;
            p_im = r_im;
            rho_prev = cplx(1.0, 0.0);
            alpha = cplx(1.0, 0.0);
            omega = cplx(1.0, 0.0);
            continue;
        }
        if (std::abs(omega) < 1e-300) break;
    }

    detail_helm::inject_dirichlet_inlet(prob, E_re, E_im);
    const auto t1 = std::chrono::steady_clock::now();
    HelmholtzSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

// Evolved v9: AVX2+FMA+OpenMP Shifted-Laplacian Multigrid Preconditioned Complex BiCGSTAB
inline HelmholtzSolveStats solve_v9_helmholtz_shifted_laplacian_bicgstab(
    const oracle::HelmholtzProblem& prob,
    std::vector<double>& E_re,
    std::vector<double>& E_im,
    double tol = 5e-13,
    int max_iters = 400,
    double shift_beta = 0.5) {
    using detail_helm::cplx;
    const auto t0 = std::chrono::steady_clock::now();
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);

    std::vector<double> b_re, b_im;
    detail_helm::build_helm_rhs(prob, b_re, b_im);
    auto levels = detail_helm::build_shifted_hierarchy(prob, shift_beta);

    auto apply_precond = [&](const std::vector<double>& in_re,
                             const std::vector<double>& in_im,
                             std::vector<double>& out_re,
                             std::vector<double>& out_im) {
        levels[0].f_re = in_re;
        levels[0].f_im = in_im;
        std::fill(levels[0].u_re.begin(), levels[0].u_re.end(), 0.0);
        std::fill(levels[0].u_im.begin(), levels[0].u_im.end(), 0.0);
        detail_helm::vcycle_shifted(levels, 0);
        out_re = levels[0].u_re;
        out_im = levels[0].u_im;
    };

    E_re.assign(n, 0.0);
    E_im.assign(n, 0.0);
    std::vector<double> r_re = b_re, r_im = b_im;
    std::vector<double> rh_re = b_re, rh_im = b_im;
    std::vector<double> p_re(n, 0.0), p_im(n, 0.0);
    std::vector<double> ph_re(n, 0.0), ph_im(n, 0.0);
    std::vector<double> v_re(n, 0.0), v_im(n, 0.0);
    std::vector<double> s_re(n, 0.0), s_im(n, 0.0);
    std::vector<double> sh_re(n, 0.0), sh_im(n, 0.0);
    std::vector<double> t_re(n, 0.0), t_im(n, 0.0);

    double res_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        res_inf = std::max(res_inf, std::hypot(r_re[i], r_im[i]));
    }

    cplx rho_prev(1.0, 0.0);
    cplx alpha(1.0, 0.0);
    cplx omega(1.0, 0.0);
    int iter = 0;

    for (iter = 1; iter <= max_iters && res_inf >= tol; ++iter) {
        const cplx rho = detail_helm::hdot(rh_re, rh_im, r_re, r_im);
        if (std::abs(rho) < 1e-300) break;

        if (iter == 1) {
            p_re = r_re;
            p_im = r_im;
        } else {
            const cplx beta = (rho / rho_prev) * (alpha / omega);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
            for (std::size_t i = 0; i < n; ++i) {
                const cplx pv = cplx(p_re[i], p_im[i]) - omega * cplx(v_re[i], v_im[i]);
                const cplx pn = cplx(r_re[i], r_im[i]) + beta * pv;
                p_re[i] = pn.real();
                p_im[i] = pn.imag();
            }
        }

        apply_precond(p_re, p_im, ph_re, ph_im);
        detail_helm::apply_helm_avx2(prob, ph_re, ph_im, v_re, v_im);

        const cplx rh_v = detail_helm::hdot(rh_re, rh_im, v_re, v_im);
        if (std::abs(rh_v) < 1e-300) break;
        alpha = rho / rh_v;

        double s_inf = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for reduction(max : s_inf) schedule(static)
#endif
        for (std::size_t i = 0; i < n; ++i) {
            const cplx sv = cplx(r_re[i], r_im[i]) - alpha * cplx(v_re[i], v_im[i]);
            s_re[i] = sv.real();
            s_im[i] = sv.imag();
            s_inf = std::max(s_inf, std::abs(sv));
        }

        if (s_inf < tol) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
            for (std::size_t i = 0; i < n; ++i) {
                const cplx en = cplx(E_re[i], E_im[i]) + alpha * cplx(ph_re[i], ph_im[i]);
                E_re[i] = en.real();
                E_im[i] = en.imag();
            }
            detail_helm::apply_helm_avx2(prob, E_re, E_im, v_re, v_im);
            double true_res = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                r_re[i] = b_re[i] - v_re[i];
                r_im[i] = b_im[i] - v_im[i];
                true_res = std::max(true_res, std::hypot(r_re[i], r_im[i]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            rh_re = r_re;
            rh_im = r_im;
            p_re = r_re;
            p_im = r_im;
            rho_prev = cplx(1.0, 0.0);
            alpha = cplx(1.0, 0.0);
            omega = cplx(1.0, 0.0);
            continue;
        }

        apply_precond(s_re, s_im, sh_re, sh_im);
        detail_helm::apply_helm_avx2(prob, sh_re, sh_im, t_re, t_im);

        const cplx tt = detail_helm::hdot(t_re, t_im, t_re, t_im);
        const cplx ts = detail_helm::hdot(t_re, t_im, s_re, s_im);
        omega = (std::abs(tt) > 1e-300) ? (ts / tt) : cplx(0.0, 0.0);

        res_inf = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for reduction(max : res_inf) schedule(static)
#endif
        for (std::size_t i = 0; i < n; ++i) {
            const cplx en = cplx(E_re[i], E_im[i]) + alpha * cplx(ph_re[i], ph_im[i]) +
                            omega * cplx(sh_re[i], sh_im[i]);
            E_re[i] = en.real();
            E_im[i] = en.imag();
            const cplx rn = cplx(s_re[i], s_im[i]) - omega * cplx(t_re[i], t_im[i]);
            r_re[i] = rn.real();
            r_im[i] = rn.imag();
            res_inf = std::max(res_inf, std::abs(rn));
        }
        rho_prev = rho;
        if (res_inf < tol) {
            detail_helm::apply_helm_avx2(prob, E_re, E_im, v_re, v_im);
            double true_res = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                r_re[i] = b_re[i] - v_re[i];
                r_im[i] = b_im[i] - v_im[i];
                true_res = std::max(true_res, std::hypot(r_re[i], r_im[i]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            rh_re = r_re;
            rh_im = r_im;
            p_re = r_re;
            p_im = r_im;
            rho_prev = cplx(1.0, 0.0);
            alpha = cplx(1.0, 0.0);
            omega = cplx(1.0, 0.0);
            continue;
        }
        if (std::abs(omega) < 1e-300) break;
    }

    detail_helm::inject_dirichlet_inlet(prob, E_re, E_im);
    const auto t1 = std::chrono::steady_clock::now();
    HelmholtzSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

} // namespace northstar::solvers
