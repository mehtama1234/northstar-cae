#pragma once

#include "../oracle/cae_v8_oracle.hpp"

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

struct Cht3DSolveStats {
    double elapsed_ms = 0.0;
    int iterations = 0;
    double rel_residual_inf = 0.0;
};

namespace detail_cht3d {

struct Cht3DStencil {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    std::size_t n = 0;
    double b_inf = 1.0;

    std::vector<double> aW;
    std::vector<double> aE;
    std::vector<double> aS;
    std::vector<double> aN;
    std::vector<double> aB;
    std::vector<double> aT;
    std::vector<double> aP;
    std::vector<double> inv_aP;
    std::vector<double> rhs;

    // Precomputed Z-line Thomas preconditioner factors (contiguous along i)
    std::vector<double> th_inv_d;
    std::vector<double> th_cp;
};

inline Cht3DStencil build_cht3d_stencil(const oracle::Cht3DProblem& prob) {
    Cht3DStencil st{};
    st.nx = prob.nx;
    st.ny = prob.ny;
    st.nz = prob.nz;
    st.n = prob.n_cells();

    st.aW.assign(st.n, 0.0);
    st.aE.assign(st.n, 0.0);
    st.aS.assign(st.n, 0.0);
    st.aN.assign(st.n, 0.0);
    st.aB.assign(st.n, 0.0);
    st.aT.assign(st.n, 0.0);
    st.aP.assign(st.n, 0.0);
    st.inv_aP.assign(st.n, 0.0);
    st.rhs.assign(st.n, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dz = prob.dz();
    const double area_x = dy * dz;
    const double area_y = dx * dz;
    const double area_z = dx * dy;

    double b_max = 0.0;
    for (int kz = 0; kz < prob.nz; ++kz) {
        for (int j = 0; j < prob.ny; ++j) {
            const double Fjk =
                prob.rho_fluid * prob.cp_fluid * prob.u_jk[prob.idx_jk(j, kz)] * area_x;
            for (int i = 0; i < prob.nx; ++i) {
                const std::size_t id = prob.idx(i, j, kz);
                const double kp = prob.k[id];
                double diag = 0.0;
                double b = 0.0;

                if (i > 0) {
                    const double GW =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i - 1, j, kz)]) * area_x / dx;
                    const double cw = GW + Fjk;
                    st.aW[id] = cw;
                    diag += cw;
                } else {
                    diag += Fjk;
                }

                if (i + 1 < prob.nx) {
                    const double GE =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i + 1, j, kz)]) * area_x / dx;
                    st.aE[id] = GE;
                    diag += GE;
                }

                if (j > 0) {
                    const double GS =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i, j - 1, kz)]) * area_y / dy;
                    st.aS[id] = GS;
                    diag += GS;
                }

                if (j + 1 < prob.ny) {
                    const double GN =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i, j + 1, kz)]) * area_y / dy;
                    st.aN[id] = GN;
                    diag += GN;
                }

                if (kz > 0) {
                    const double GB =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i, j, kz - 1)]) * area_z / dz;
                    st.aB[id] = GB;
                    diag += GB;
                } else {
                    b = prob.q_bottom[prob.idx_ij(i, j)] * area_z;
                    b_max = std::max(b_max, std::abs(b));
                }

                if (kz + 1 < prob.nz) {
                    const double GT =
                        oracle::v8_harmonic_k(kp, prob.k[prob.idx(i, j, kz + 1)]) * area_z / dz;
                    st.aT[id] = GT;
                    diag += GT;
                }

                st.aP[id] = diag;
                st.inv_aP[id] = (diag > 0.0) ? (1.0 / diag) : 0.0;
                st.rhs[id] = b;
            }
        }
    }
    st.b_inf = std::max(b_max, 1e-30);

    // Precompute Z-line Thomas factorization: -aB[k]*x[k-1] + aP[k]*x[k] - aT[k]*x[k+1] = r[k]
    st.th_inv_d.assign(st.n, 0.0);
    st.th_cp.assign(st.n, 0.0);
    const std::size_t stride_z = static_cast<std::size_t>(st.nx) * static_cast<std::size_t>(st.ny);
    for (int j = 0; j < st.ny; ++j) {
        const std::size_t row_off = static_cast<std::size_t>(j) * static_cast<std::size_t>(st.nx);
        for (int i = 0; i < st.nx; ++i) {
            const std::size_t id0 = row_off + static_cast<std::size_t>(i);
            const double inv0 = 1.0 / st.aP[id0];
            st.th_inv_d[id0] = inv0;
            st.th_cp[id0] = st.aT[id0] * inv0;
            for (int kz = 1; kz < st.nz; ++kz) {
                const std::size_t id = static_cast<std::size_t>(kz) * stride_z + id0;
                const std::size_t id_prev = id - stride_z;
                const double denom = st.aP[id] - st.aB[id] * st.th_cp[id_prev];
                const double inv_d = 1.0 / denom;
                st.th_inv_d[id] = inv_d;
                st.th_cp[id] = st.aT[id] * inv_d;
            }
        }
    }

    return st;
}

inline double compute_rel_residual_inf(const Cht3DStencil& st, const std::vector<double>& x) {
    const int nx = st.nx;
    const int ny = st.ny;
    const int nz = st.nz;
    const std::size_t stride_y = static_cast<std::size_t>(nx);
    const std::size_t stride_z = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    double max_r = 0.0;
    for (int kz = 0; kz < nz; ++kz) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t base = static_cast<std::size_t>(kz) * stride_z +
                                     static_cast<std::size_t>(j) * stride_y;
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = base + static_cast<std::size_t>(i);
                double ax = st.aP[id] * x[id];
                if (i > 0) ax -= st.aW[id] * x[id - 1];
                if (i + 1 < nx) ax -= st.aE[id] * x[id + 1];
                if (j > 0) ax -= st.aS[id] * x[id - stride_y];
                if (j + 1 < ny) ax -= st.aN[id] * x[id + stride_y];
                if (kz > 0) ax -= st.aB[id] * x[id - stride_z];
                if (kz + 1 < nz) ax -= st.aT[id] * x[id + stride_z];
                max_r = std::max(max_r, std::abs(st.rhs[id] - ax));
            }
        }
    }
    return max_r / st.b_inf;
}

inline void spmv_avx2_omp(
    const Cht3DStencil& st,
    const std::vector<double>& x,
    std::vector<double>& y) {
    const int nx = st.nx;
    const int ny = st.ny;
    const int nz = st.nz;
    const std::size_t stride_y = static_cast<std::size_t>(nx);
    const std::size_t stride_z = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* xp = x.data();
    double* yp = y.data();
    const double* aW = st.aW.data();
    const double* aE = st.aE.data();
    const double* aS = st.aS.data();
    const double* aN = st.aN.data();
    const double* aB = st.aB.data();
    const double* aT = st.aT.data();
    const double* aP = st.aP.data();

#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (int kz = 0; kz < nz; ++kz) {
        const bool has_b = (kz > 0);
        const bool has_t = (kz + 1 < nz);
        for (int j = 0; j < ny; ++j) {
            const std::size_t base = static_cast<std::size_t>(kz) * stride_z +
                                     static_cast<std::size_t>(j) * stride_y;
            const bool has_s = (j > 0);
            const bool has_n = (j + 1 < ny);

            // i = 0 boundary
            {
                const std::size_t id = base;
                double v = aP[id] * xp[id] - aE[id] * xp[id + 1];
                if (has_s) v -= aS[id] * xp[id - stride_y];
                if (has_n) v -= aN[id] * xp[id + stride_y];
                if (has_b) v -= aB[id] * xp[id - stride_z];
                if (has_t) v -= aT[id] * xp[id + stride_z];
                yp[id] = v;
            }

            int i = 1;
#if defined(__AVX2__)
            for (; i + 4 <= nx - 1; i += 4) {
                const std::size_t id = base + static_cast<std::size_t>(i);
                __m256d acc = _mm256_mul_pd(_mm256_loadu_pd(aP + id), _mm256_loadu_pd(xp + id));
                acc = _mm256_fnmadd_pd(_mm256_loadu_pd(aW + id), _mm256_loadu_pd(xp + id - 1), acc);
                acc = _mm256_fnmadd_pd(_mm256_loadu_pd(aE + id), _mm256_loadu_pd(xp + id + 1), acc);
                if (has_s) {
                    acc = _mm256_fnmadd_pd(
                        _mm256_loadu_pd(aS + id), _mm256_loadu_pd(xp + id - stride_y), acc);
                }
                if (has_n) {
                    acc = _mm256_fnmadd_pd(
                        _mm256_loadu_pd(aN + id), _mm256_loadu_pd(xp + id + stride_y), acc);
                }
                if (has_b) {
                    acc = _mm256_fnmadd_pd(
                        _mm256_loadu_pd(aB + id), _mm256_loadu_pd(xp + id - stride_z), acc);
                }
                if (has_t) {
                    acc = _mm256_fnmadd_pd(
                        _mm256_loadu_pd(aT + id), _mm256_loadu_pd(xp + id + stride_z), acc);
                }
                _mm256_storeu_pd(yp + id, acc);
            }
#endif
            for (; i < nx - 1; ++i) {
                const std::size_t id = base + static_cast<std::size_t>(i);
                double v = aP[id] * xp[id] - aW[id] * xp[id - 1] - aE[id] * xp[id + 1];
                if (has_s) v -= aS[id] * xp[id - stride_y];
                if (has_n) v -= aN[id] * xp[id + stride_y];
                if (has_b) v -= aB[id] * xp[id - stride_z];
                if (has_t) v -= aT[id] * xp[id + stride_z];
                yp[id] = v;
            }

            // i = nx - 1 boundary
            {
                const std::size_t id = base + static_cast<std::size_t>(nx - 1);
                double v = aP[id] * xp[id] - aW[id] * xp[id - 1];
                if (has_s) v -= aS[id] * xp[id - stride_y];
                if (has_n) v -= aN[id] * xp[id + stride_y];
                if (has_b) v -= aB[id] * xp[id - stride_z];
                if (has_t) v -= aT[id] * xp[id + stride_z];
                yp[id] = v;
            }
        }
    }
}

// Zebra Z-line Red-Black SOR preconditioner (2 sweeps of Red/Black Z-line Thomas)
// Eliminates both vertical z-stiffness (650x copper-water jump + 47x aspect ratio)
// AND horizontal (x,y) copper baseplate spreading modes in O(N) parallel sweeps.
inline void apply_zebra_zline_precond_omp(
    const Cht3DStencil& st,
    const std::vector<double>& r,
    std::vector<double>& z,
    int n_sweeps = 2,
    double omega_sor = 1.45) {
    const int nx = st.nx;
    const int ny = st.ny;
    const int nz = st.nz;
    const std::size_t stride_y = static_cast<std::size_t>(nx);
    const std::size_t stride_z = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    const double* rp = r.data();
    double* zp = z.data();
    const double* aW = st.aW.data();
    const double* aE = st.aE.data();
    const double* aS = st.aS.data();
    const double* aN = st.aN.data();
    const double* aB = st.aB.data();
    const double* inv_d = st.th_inv_d.data();
    const double* cp = st.th_cp.data();

    std::fill(z.begin(), z.end(), 0.0);

#if defined(_OPENMP)
#pragma omp parallel
#endif
    {
        double line_buf[128];
        for (int sw = 0; sw < n_sweeps; ++sw) {
            const double w = (sw == 0) ? 1.0 : omega_sor;
            const double omw = 1.0 - w;
            for (int color = 0; color < 2; ++color) {
#if defined(_OPENMP)
#pragma omp for schedule(static)
#endif
                for (int j = 0; j < ny; ++j) {
                    const std::size_t row_off = static_cast<std::size_t>(j) * stride_y;
                    const bool has_s = (j > 0);
                    const bool has_n = (j + 1 < ny);
                    const int i_start = (j + color) & 1;

                    for (int i = i_start; i < nx; i += 2) {
                        const std::size_t id0 = row_off + static_cast<std::size_t>(i);
                        const bool has_w = (i > 0);
                        const bool has_e = (i + 1 < nx);

                        // Forward Thomas sweep along z
                        double prev = 0.0;
                        for (int kz = 0; kz < nz; ++kz) {
                            const std::size_t id = static_cast<std::size_t>(kz) * stride_z + id0;
                            double rhs_k = rp[id];
                            if (has_w) rhs_k += aW[id] * zp[id - 1];
                            if (has_e) rhs_k += aE[id] * zp[id + 1];
                            if (has_s) rhs_k += aS[id] * zp[id - stride_y];
                            if (has_n) rhs_k += aN[id] * zp[id + stride_y];
                            if (kz == 0) {
                                prev = rhs_k * inv_d[id];
                            } else {
                                prev = (rhs_k + aB[id] * prev) * inv_d[id];
                            }
                            line_buf[kz] = prev;
                        }

                        // Backward Thomas sweep + SOR relaxation
                        const std::size_t id_top =
                            static_cast<std::size_t>(nz - 1) * stride_z + id0;
                        zp[id_top] = omw * zp[id_top] + w * line_buf[nz - 1];
                        double z_next = line_buf[nz - 1];
                        for (int kz = nz - 2; kz >= 0; --kz) {
                            const std::size_t id = static_cast<std::size_t>(kz) * stride_z + id0;
                            z_next = line_buf[kz] + cp[id] * z_next;
                            zp[id] = omw * zp[id] + w * z_next;
                        }
                    }
                }
            }
        }
    }
}

inline double dot_avx2(const std::vector<double>& a, const std::vector<double>& b) {
    const std::size_t n = a.size();
    const double* ap = a.data();
    const double* bp = b.data();
    std::size_t i = 0;
    double sum = 0.0;
#if defined(__AVX2__)
    __m256d vacc = _mm256_setzero_pd();
    for (; i + 4 <= n; i += 4) {
        vacc = _mm256_fmadd_pd(_mm256_loadu_pd(ap + i), _mm256_loadu_pd(bp + i), vacc);
    }
    alignas(32) double tmp[4];
    _mm256_store_pd(tmp, vacc);
    sum = tmp[0] + tmp[1] + tmp[2] + tmp[3];
#endif
    for (; i < n; ++i) {
        sum += ap[i] * bp[i];
    }
    return sum;
}

} // namespace detail_cht3d

// Scalar Gauss-Seidel baseline for 3D CHT speedup comparison
inline Cht3DSolveStats solve_v0_cht3d_scalar_gs(
    const oracle::Cht3DProblem& prob,
    std::vector<double>& T_out,
    double rel_tol = 1e-11,
    int max_iters = 60000) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto st = detail_cht3d::build_cht3d_stencil(prob);
    const int nx = st.nx;
    const int ny = st.ny;
    const int nz = st.nz;
    const std::size_t stride_y = static_cast<std::size_t>(nx);
    const std::size_t stride_z = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    std::vector<double> x(st.n, 0.0);
    int it = 0;
    double rel_res = 1.0;

    for (it = 1; it <= max_iters; ++it) {
        for (int kz = 0; kz < nz; ++kz) {
            for (int j = 0; j < ny; ++j) {
                const std::size_t base = static_cast<std::size_t>(kz) * stride_z +
                                         static_cast<std::size_t>(j) * stride_y;
                for (int i = 0; i < nx; ++i) {
                    const std::size_t id = base + static_cast<std::size_t>(i);
                    double rhs_sum = st.rhs[id];
                    if (i > 0) rhs_sum += st.aW[id] * x[id - 1];
                    if (i + 1 < nx) rhs_sum += st.aE[id] * x[id + 1];
                    if (j > 0) rhs_sum += st.aS[id] * x[id - stride_y];
                    if (j + 1 < ny) rhs_sum += st.aN[id] * x[id + stride_y];
                    if (kz > 0) rhs_sum += st.aB[id] * x[id - stride_z];
                    if (kz + 1 < nz) rhs_sum += st.aT[id] * x[id + stride_z];
                    x[id] = rhs_sum * st.inv_aP[id];
                }
            }
        }
        if (it % 25 == 0 || it == max_iters) {
            rel_res = detail_cht3d::compute_rel_residual_inf(st, x);
            if (rel_res < rel_tol) break;
        }
    }

    T_out.resize(st.n);
    for (std::size_t i = 0; i < st.n; ++i) {
        T_out[i] = x[i] + prob.T_in;
    }

    const auto t1 = std::chrono::steady_clock::now();
    Cht3DSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = it;
    stats.rel_residual_inf = rel_res;
    return stats;
}

// v19 AVX2+FMA+OpenMP Zebra Z-Line-Preconditioned BiCGSTAB 3D CHT Solver
inline Cht3DSolveStats solve_v19_cht3d_avx2_bicgstab(
    const oracle::Cht3DProblem& prob,
    std::vector<double>& T_out,
    double rel_tol = 1e-11,
    int max_iters = 2000) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto st = detail_cht3d::build_cht3d_stencil(prob);
    const std::size_t n = st.n;

    std::vector<double> x(n, 0.0);
    std::vector<double> r = st.rhs;
    std::vector<double> r_hat = r;
    std::vector<double> p(n, 0.0);
    std::vector<double> p_hat(n, 0.0);
    std::vector<double> v(n, 0.0);
    std::vector<double> s(n, 0.0);
    std::vector<double> s_hat(n, 0.0);
    std::vector<double> t(n, 0.0);

    double rho_old = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    double rel_res = 1.0;
    int it = 0;

    auto restart_residual = [&]() {
        detail_cht3d::spmv_avx2_omp(st, x, v);
        for (std::size_t i = 0; i < n; ++i) {
            r[i] = st.rhs[i] - v[i];
        }
        r_hat = r;
        std::fill(p.begin(), p.end(), 0.0);
        rho_old = 1.0;
        alpha = 1.0;
        omega = 1.0;
    };

    for (it = 1; it <= max_iters; ++it) {
        const double rho = detail_cht3d::dot_avx2(r_hat, r);
        if (std::abs(rho) < 1e-280 || !std::isfinite(rho)) {
            restart_residual();
            continue;
        }

        if (it == 1 || std::abs(omega) < 1e-280) {
            p = r;
        } else {
            const double beta = (rho / rho_old) * (alpha / omega);
            for (std::size_t i = 0; i < n; ++i) {
                p[i] = r[i] + beta * (p[i] - omega * v[i]);
            }
        }

        detail_cht3d::apply_zebra_zline_precond_omp(st, p, p_hat, 2, 1.45);
        detail_cht3d::spmv_avx2_omp(st, p_hat, v);

        const double denom_a = detail_cht3d::dot_avx2(r_hat, v);
        if (std::abs(denom_a) < 1e-280 || !std::isfinite(denom_a)) {
            restart_residual();
            continue;
        }
        alpha = rho / denom_a;

        double max_s = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double si = r[i] - alpha * v[i];
            s[i] = si;
            max_s = std::max(max_s, std::abs(si));
        }

        if (max_s / st.b_inf < rel_tol) {
            for (std::size_t i = 0; i < n; ++i) {
                x[i] += alpha * p_hat[i];
            }
            rel_res = detail_cht3d::compute_rel_residual_inf(st, x);
            if (rel_res < rel_tol) break;
            restart_residual();
            continue;
        }

        detail_cht3d::apply_zebra_zline_precond_omp(st, s, s_hat, 2, 1.45);
        detail_cht3d::spmv_avx2_omp(st, s_hat, t);

        const double tt = detail_cht3d::dot_avx2(t, t);
        const double ts = detail_cht3d::dot_avx2(t, s);
        if (tt < 1e-280 || !std::isfinite(tt)) {
            restart_residual();
            continue;
        }
        omega = ts / tt;

        double max_r = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p_hat[i] + omega * s_hat[i];
            const double ri = s[i] - omega * t[i];
            r[i] = ri;
            max_r = std::max(max_r, std::abs(ri));
        }

        rho_old = rho;
        if (max_r / st.b_inf < rel_tol) {
            rel_res = detail_cht3d::compute_rel_residual_inf(st, x);
            if (rel_res < rel_tol) break;
            restart_residual();
        }
    }

    rel_res = detail_cht3d::compute_rel_residual_inf(st, x);
    T_out.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        T_out[i] = x[i] + prob.T_in;
    }

    const auto t1 = std::chrono::steady_clock::now();
    Cht3DSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = it;
    stats.rel_residual_inf = rel_res;
    return stats;
}

} // namespace northstar::solvers
