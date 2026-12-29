#pragma once

#include "../oracle/cae_v3_oracle.hpp"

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

struct ChtSolveStats {
    double elapsed_ms = 0.0;
    int iterations = 0;
    double residual_inf = 0.0;
};

namespace detail_cht {

struct ChtStencil {
    int nx = 0;
    int ny = 0;
    std::vector<double> aW;
    std::vector<double> aE;
    std::vector<double> aS;
    std::vector<double> aN;
    std::vector<double> aP;
    std::vector<double> inv_aP;
    std::vector<double> rhs;
};

inline ChtStencil build_cht_stencil(const oracle::ChtProblem& prob) {
    ChtStencil st{};
    st.nx = prob.nx;
    st.ny = prob.ny;
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    st.aW.assign(n, 0.0);
    st.aE.assign(n, 0.0);
    st.aS.assign(n, 0.0);
    st.aN.assign(n, 0.0);
    st.aP.assign(n, 0.0);
    st.inv_aP.assign(n, 0.0);
    st.rhs.assign(n, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double area_x = dy * prob.width_z;
    const double area_y = dx * prob.width_z;

    for (int j = 0; j < prob.ny; ++j) {
        const double Fj = prob.rho_fluid * prob.cp_fluid * prob.u_y[static_cast<std::size_t>(j)] * area_x;
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double kp = prob.k[id];
            double diag = 0.0;
            double b = 0.0;

            if (i > 0) {
                const double GW = oracle::harmonic_k(kp, prob.k[prob.idx(i - 1, j)]) * area_x / dx;
                const double cw = GW + Fj;
                st.aW[id] = cw;
                diag += cw;
            } else {
                diag += Fj;
            }

            if (i + 1 < prob.nx) {
                const double GE = oracle::harmonic_k(kp, prob.k[prob.idx(i + 1, j)]) * area_x / dx;
                st.aE[id] = GE;
                diag += GE;
            }

            if (j > 0) {
                const double GS = oracle::harmonic_k(kp, prob.k[prob.idx(i, j - 1)]) * area_y / dy;
                st.aS[id] = GS;
                diag += GS;
            } else {
                b += prob.q_bottom[static_cast<std::size_t>(i)] * area_y;
            }

            if (j + 1 < prob.ny) {
                const double GN = oracle::harmonic_k(kp, prob.k[prob.idx(i, j + 1)]) * area_y / dy;
                st.aN[id] = GN;
                diag += GN;
            }

            st.aP[id] = diag;
            st.inv_aP[id] = 1.0 / diag;
            st.rhs[id] = b;
        }
    }
    return st;
}

inline void apply_cht_matvec_avx2(
    const ChtStencil& st,
    const std::vector<double>& x,
    std::vector<double>& y) {
    const int nx = st.nx;
    const int ny = st.ny;
    const double* x_ptr = x.data();
    double* y_ptr = y.data();
    const double* aP = st.aP.data();
    const double* aW = st.aW.data();
    const double* aE = st.aE.data();
    const double* aS = st.aS.data();
    const double* aN = st.aN.data();

#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < ny; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        const bool has_s = (j > 0);
        const bool has_n = (j + 1 < ny);

        // Left boundary i = 0
        {
            const std::size_t id = row;
            double v = aP[id] * x_ptr[id] - aE[id] * x_ptr[id + 1];
            if (has_s) v -= aS[id] * x_ptr[id - static_cast<std::size_t>(nx)];
            if (has_n) v -= aN[id] * x_ptr[id + static_cast<std::size_t>(nx)];
            y_ptr[id] = v;
        }

        int i = 1;
#if defined(__AVX2__)
        for (; i + 4 <= nx - 1; i += 4) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            __m256d acc = _mm256_mul_pd(_mm256_loadu_pd(aP + id), _mm256_loadu_pd(x_ptr + id));
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(aW + id), _mm256_loadu_pd(x_ptr + id - 1), acc);
            acc = _mm256_fnmadd_pd(_mm256_loadu_pd(aE + id), _mm256_loadu_pd(x_ptr + id + 1), acc);
            if (has_s) {
                acc = _mm256_fnmadd_pd(
                    _mm256_loadu_pd(aS + id),
                    _mm256_loadu_pd(x_ptr + id - static_cast<std::size_t>(nx)),
                    acc);
            }
            if (has_n) {
                acc = _mm256_fnmadd_pd(
                    _mm256_loadu_pd(aN + id),
                    _mm256_loadu_pd(x_ptr + id + static_cast<std::size_t>(nx)),
                    acc);
            }
            _mm256_storeu_pd(y_ptr + id, acc);
        }
#endif
        for (; i < nx - 1; ++i) {
            const std::size_t id = row + static_cast<std::size_t>(i);
            double v = aP[id] * x_ptr[id] - aW[id] * x_ptr[id - 1] - aE[id] * x_ptr[id + 1];
            if (has_s) v -= aS[id] * x_ptr[id - static_cast<std::size_t>(nx)];
            if (has_n) v -= aN[id] * x_ptr[id + static_cast<std::size_t>(nx)];
            y_ptr[id] = v;
        }

        // Right boundary i = nx - 1
        {
            const std::size_t id = row + static_cast<std::size_t>(nx - 1);
            double v = aP[id] * x_ptr[id] - aW[id] * x_ptr[id - 1];
            if (has_s) v -= aS[id] * x_ptr[id - static_cast<std::size_t>(nx)];
            if (has_n) v -= aN[id] * x_ptr[id + static_cast<std::size_t>(nx)];
            y_ptr[id] = v;
        }
    }
}

inline double dot_avx2(const std::vector<double>& a, const std::vector<double>& b) {
    const std::size_t n = a.size();
    const double* pa = a.data();
    const double* pb = b.data();
    double total = 0.0;

#if defined(_OPENMP)
#pragma omp parallel for reduction(+ : total) schedule(static)
#endif
    for (std::size_t base = 0; base < n; base += 256) {
        const std::size_t end = std::min(n, base + 256);
        std::size_t i = base;
        double local = 0.0;
#if defined(__AVX2__)
        __m256d vsum = _mm256_setzero_pd();
        for (; i + 4 <= end; i += 4) {
            vsum = _mm256_fmadd_pd(_mm256_loadu_pd(pa + i), _mm256_loadu_pd(pb + i), vsum);
        }
        alignas(32) double tmp[4];
        _mm256_store_pd(tmp, vsum);
        local += (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#endif
        for (; i < end; ++i) {
            local += pa[i] * pb[i];
        }
        total += local;
    }
    return total;
}

// Precomputed column-wise Thomas LU factors for Y-Line Block-Gauss-Seidel Preconditioner
struct YLineLU {
    int nx = 0;
    int ny = 0;
    // Stored column-major: col * ny + j for contiguous stride-1 Thomas sweep
    std::vector<double> inv_d;
    std::vector<double> aS_col;
    std::vector<double> aN_col;
    std::vector<double> aW_col;
    std::vector<double> aE_col;
    std::vector<double> c_prime;
};

inline YLineLU build_yline_lu(const ChtStencil& st) {
    YLineLU lu{};
    lu.nx = st.nx;
    lu.ny = st.ny;
    const std::size_t n = static_cast<std::size_t>(st.nx) * static_cast<std::size_t>(st.ny);
    lu.inv_d.resize(n);
    lu.aS_col.resize(n);
    lu.aN_col.resize(n);
    lu.aW_col.resize(n);
    lu.aE_col.resize(n);
    lu.c_prime.resize(n, 0.0);

#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < st.nx; ++i) {
        const std::size_t col = static_cast<std::size_t>(i) * static_cast<std::size_t>(st.ny);
        for (int j = 0; j < st.ny; ++j) {
            const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(st.nx) +
                                   static_cast<std::size_t>(i);
            lu.aS_col[col + static_cast<std::size_t>(j)] = st.aS[id];
            lu.aN_col[col + static_cast<std::size_t>(j)] = st.aN[id];
            lu.aW_col[col + static_cast<std::size_t>(j)] = st.aW[id];
            lu.aE_col[col + static_cast<std::size_t>(j)] = st.aE[id];
        }
        // Thomas forward elimination along y for tridiagonal (-aS, aP, -aN)
        double denom = st.aP[static_cast<std::size_t>(i)];
        lu.inv_d[col] = 1.0 / denom;
        lu.c_prime[col] = -lu.aN_col[col] * lu.inv_d[col];
        for (int j = 1; j < st.ny; ++j) {
            const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(st.nx) +
                                   static_cast<std::size_t>(i);
            const std::size_t cj = col + static_cast<std::size_t>(j);
            const double sub = -lu.aS_col[cj];
            denom = st.aP[id] - sub * lu.c_prime[cj - 1];
            lu.inv_d[cj] = 1.0 / denom;
            lu.c_prime[cj] = (j + 1 < st.ny) ? (-lu.aN_col[cj] * lu.inv_d[cj]) : 0.0;
        }
    }
    return lu;
}

// Forward-then-Backward X-sweep Y-Line Block-Gauss-Seidel Preconditioner:
// Follows the upwind advection direction i = 0 -> nx-1 and resolves 400:1 wall-normal
// conduction stiffness + 650:1 copper/water conductivity jump exactly per column.
inline void apply_yline_precond(
    const YLineLU& lu,
    const std::vector<double>& r,
    std::vector<double>& z,
    std::vector<double>& z_col_buf,
    std::vector<double>& rhs_buf) {
    const int nx = lu.nx;
    const int ny = lu.ny;
    z_col_buf.assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny), 0.0);
    rhs_buf.resize(static_cast<std::size_t>(ny));

    // Forward sweep along flow direction (i = 0 .. nx - 1)
    for (int i = 0; i < nx; ++i) {
        const std::size_t col = static_cast<std::size_t>(i) * static_cast<std::size_t>(ny);
        const bool has_w = (i > 0);
        const std::size_t col_w = has_w ? (col - static_cast<std::size_t>(ny)) : 0;

        for (int j = 0; j < ny; ++j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                   static_cast<std::size_t>(i);
            double b = r[id];
            if (has_w) b += lu.aW_col[cj] * z_col_buf[col_w + static_cast<std::size_t>(j)];
            rhs_buf[static_cast<std::size_t>(j)] = b;
        }

        // Thomas solve
        rhs_buf[0] *= lu.inv_d[col];
        for (int j = 1; j < ny; ++j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            rhs_buf[static_cast<std::size_t>(j)] =
                (rhs_buf[static_cast<std::size_t>(j)] +
                 lu.aS_col[cj] * rhs_buf[static_cast<std::size_t>(j - 1)]) *
                lu.inv_d[cj];
        }
        z_col_buf[col + static_cast<std::size_t>(ny - 1)] = rhs_buf[static_cast<std::size_t>(ny - 1)];
        for (int j = ny - 2; j >= 0; --j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            z_col_buf[cj] = rhs_buf[static_cast<std::size_t>(j)] -
                            lu.c_prime[cj] * z_col_buf[cj + 1];
        }
    }

    // Backward sweep (i = nx - 1 .. 0) for upstream conduction coupling
    for (int i = nx - 1; i >= 0; --i) {
        const std::size_t col = static_cast<std::size_t>(i) * static_cast<std::size_t>(ny);
        const bool has_w = (i > 0);
        const bool has_e = (i + 1 < nx);
        const std::size_t col_w = has_w ? (col - static_cast<std::size_t>(ny)) : 0;
        const std::size_t col_e = has_e ? (col + static_cast<std::size_t>(ny)) : 0;

        for (int j = 0; j < ny; ++j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                   static_cast<std::size_t>(i);
            double b = r[id];
            if (has_w) b += lu.aW_col[cj] * z_col_buf[col_w + static_cast<std::size_t>(j)];
            if (has_e) b += lu.aE_col[cj] * z_col_buf[col_e + static_cast<std::size_t>(j)];
            rhs_buf[static_cast<std::size_t>(j)] = b;
        }

        rhs_buf[0] *= lu.inv_d[col];
        for (int j = 1; j < ny; ++j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            rhs_buf[static_cast<std::size_t>(j)] =
                (rhs_buf[static_cast<std::size_t>(j)] +
                 lu.aS_col[cj] * rhs_buf[static_cast<std::size_t>(j - 1)]) *
                lu.inv_d[cj];
        }
        z_col_buf[col + static_cast<std::size_t>(ny - 1)] = rhs_buf[static_cast<std::size_t>(ny - 1)];
        for (int j = ny - 2; j >= 0; --j) {
            const std::size_t cj = col + static_cast<std::size_t>(j);
            z_col_buf[cj] = rhs_buf[static_cast<std::size_t>(j)] -
                            lu.c_prime[cj] * z_col_buf[cj + 1];
        }
    }

    // Scatter back to row-major z
#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < ny; ++j) {
        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
        for (int i = 0; i < nx; ++i) {
            z[row + static_cast<std::size_t>(i)] =
                z_col_buf[static_cast<std::size_t>(i) * static_cast<std::size_t>(ny) +
                          static_cast<std::size_t>(j)];
        }
    }
}

} // namespace detail_cht

// Scalar Gauss-Seidel Baseline for 2D CHT Cold Plate
inline ChtSolveStats solve_v0_cht_scalar_gs(
    const oracle::ChtProblem& prob,
    std::vector<double>& T,
    double tol = 5e-13,
    int max_iters = 120000) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto st = detail_cht::build_cht_stencil(prob);
    const int nx = st.nx;
    const int ny = st.ny;
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    T.assign(n, 0.0);

    double res_inf = 1e30;
    int iter = 0;
    for (iter = 1; iter <= max_iters; ++iter) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                double sum = st.rhs[id];
                if (i > 0) sum += st.aW[id] * T[id - 1];
                if (i + 1 < nx) sum += st.aE[id] * T[id + 1];
                if (j > 0) sum += st.aS[id] * T[id - static_cast<std::size_t>(nx)];
                if (j + 1 < ny) sum += st.aN[id] * T[id + static_cast<std::size_t>(nx)];
                T[id] = sum * st.inv_aP[id];
            }
        }

        if (iter % 100 == 0 || iter == max_iters) {
            double mr = 0.0;
            for (int j = 0; j < ny; ++j) {
                const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                for (int i = 0; i < nx; ++i) {
                    const std::size_t id = row + static_cast<std::size_t>(i);
                    double lhs = st.aP[id] * T[id];
                    if (i > 0) lhs -= st.aW[id] * T[id - 1];
                    if (i + 1 < nx) lhs -= st.aE[id] * T[id + 1];
                    if (j > 0) lhs -= st.aS[id] * T[id - static_cast<std::size_t>(nx)];
                    if (j + 1 < ny) lhs -= st.aN[id] * T[id + static_cast<std::size_t>(nx)];
                    mr = std::max(mr, std::abs(lhs - st.rhs[id]));
                }
            }
            res_inf = mr;
            if (res_inf < tol) break;
        }
    }

    for (double& tv : T) tv += prob.T_in;

    const auto t1 = std::chrono::steady_clock::now();
    ChtSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

// Evolved v7 AVX2+FMA+OpenMP Y-Line Preconditioned BiCGSTAB for 2D CHT Cold Plate
inline ChtSolveStats solve_v7_cht_avx2_bicgstab(
    const oracle::ChtProblem& prob,
    std::vector<double>& T,
    double tol = 5e-13,
    int max_iters = 500) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto st = detail_cht::build_cht_stencil(prob);
    const auto lu = detail_cht::build_yline_lu(st);
    const std::size_t n = static_cast<std::size_t>(st.nx) * static_cast<std::size_t>(st.ny);

    T.assign(n, 0.0);

    std::vector<double> r = st.rhs;
    std::vector<double> r_hat = st.rhs;
    std::vector<double> p(n, 0.0);
    std::vector<double> p_hat(n, 0.0);
    std::vector<double> v(n, 0.0);
    std::vector<double> s(n, 0.0);
    std::vector<double> s_hat(n, 0.0);
    std::vector<double> t_vec(n, 0.0);
    std::vector<double> z_col_buf;
    std::vector<double> rhs_buf;

    double res_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        res_inf = std::max(res_inf, std::abs(r[i]));
    }

    double rho_prev = 1.0;
    double alpha = 1.0;
    double omega = 1.0;
    int iter = 0;

    if (res_inf >= tol) {
        for (iter = 1; iter <= max_iters; ++iter) {
            const double rho = detail_cht::dot_avx2(r_hat, r);
            if (std::abs(rho) < 1e-300) break;

            if (iter == 1) {
                p = r;
            } else {
                const double beta = (rho / rho_prev) * (alpha / omega);
#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
                for (std::size_t i = 0; i < n; ++i) {
                    p[i] = r[i] + beta * (p[i] - omega * v[i]);
                }
            }

            // Right preconditioning: p_hat = M^{-1} p
            detail_cht::apply_yline_precond(lu, p, p_hat, z_col_buf, rhs_buf);
            detail_cht::apply_cht_matvec_avx2(st, p_hat, v);

            const double rhat_v = detail_cht::dot_avx2(r_hat, v);
            if (std::abs(rhat_v) < 1e-300) break;
            alpha = rho / rhat_v;

            double s_inf = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for reduction(max : s_inf) schedule(static)
#endif
            for (std::size_t i = 0; i < n; ++i) {
                const double si = r[i] - alpha * v[i];
                s[i] = si;
                s_inf = std::max(s_inf, std::abs(si));
            }

            if (s_inf < tol) {
#if defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
                for (std::size_t i = 0; i < n; ++i) {
                    T[i] += alpha * p_hat[i];
                }
                detail_cht::apply_cht_matvec_avx2(st, T, v);
                double true_res = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    r[i] = st.rhs[i] - v[i];
                    true_res = std::max(true_res, std::abs(r[i]));
                }
                res_inf = true_res;
                if (res_inf < tol) break;
                r_hat = r;
                p = r;
                rho_prev = 1.0;
                alpha = 1.0;
                omega = 1.0;
                continue;
            }

            // Right preconditioning: s_hat = M^{-1} s
            detail_cht::apply_yline_precond(lu, s, s_hat, z_col_buf, rhs_buf);
            detail_cht::apply_cht_matvec_avx2(st, s_hat, t_vec);

            const double tt = detail_cht::dot_avx2(t_vec, t_vec);
            const double ts = detail_cht::dot_avx2(t_vec, s);
            omega = (tt > 1e-300) ? (ts / tt) : 0.0;

            double r_inf_now = 0.0;
#if defined(_OPENMP)
#pragma omp parallel for reduction(max : r_inf_now) schedule(static)
#endif
            for (std::size_t i = 0; i < n; ++i) {
                T[i] += alpha * p_hat[i] + omega * s_hat[i];
                const double ri = s[i] - omega * t_vec[i];
                r[i] = ri;
                r_inf_now = std::max(r_inf_now, std::abs(ri));
            }

            rho_prev = rho;
            res_inf = r_inf_now;
            if (res_inf < tol) {
                detail_cht::apply_cht_matvec_avx2(st, T, v);
                double true_res = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    r[i] = st.rhs[i] - v[i];
                    true_res = std::max(true_res, std::abs(r[i]));
                }
                res_inf = true_res;
                if (res_inf < tol) break;
                r_hat = r;
                p = r;
                rho_prev = 1.0;
                alpha = 1.0;
                omega = 1.0;
                continue;
            }
            if (std::abs(omega) < 1e-300) break;
        }

        // Exact residual check
        detail_cht::apply_cht_matvec_avx2(st, T, v);
        res_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            res_inf = std::max(res_inf, std::abs(st.rhs[i] - v[i]));
        }
    }

    for (double& tv : T) tv += prob.T_in;

    const auto t1 = std::chrono::steady_clock::now();
    ChtSolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

} // namespace northstar::solvers
