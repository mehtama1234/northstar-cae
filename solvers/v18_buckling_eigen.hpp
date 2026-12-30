#pragma once

#include "../oracle/cae_v7_oracle.hpp"

#include <immintrin.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct BucklingSolveStats {
    bool converged = false;
    int iterations = 0;
    int ndof = 0;
    double elapsed_ms = 0.0;
    std::vector<double> critical_loads; // ascending positive buckling loads lambda_1 <= lambda_2 <= ...
};

struct BucklingSweepStats {
    int n_cases = 0;
    int passed_cases = 0;
    double elapsed_ms = 0.0;
    double max_eigen_rel_res = 0.0;
    double max_analytical_rel_err = 0.0;
};

namespace detail_buckling {

inline double dot_avx2(const double* a, const double* b, int n) noexcept {
    double sum = 0.0;
    int i = 0;
#if defined(__AVX2__)
    __m256d acc = _mm256_setzero_pd();
    for (; i + 3 < n; i += 4) {
        acc = _mm256_fmadd_pd(_mm256_loadu_pd(a + i), _mm256_loadu_pd(b + i), acc);
    }
    alignas(32) double tmp[4];
    _mm256_store_pd(tmp, acc);
    sum = (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#endif
    for (; i < n; ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}

// Cholesky factorization: Ke = L * L^T (lower triangular stored row-major)
inline bool cholesky_factor(const std::vector<double>& Ke, int n, std::vector<double>& L) {
    L.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        const std::size_t row_i = static_cast<std::size_t>(i) * static_cast<std::size_t>(n);
        for (int j = 0; j <= i; ++j) {
            const std::size_t row_j = static_cast<std::size_t>(j) * static_cast<std::size_t>(n);
            const double s = dot_avx2(L.data() + row_i, L.data() + row_j, j);
            if (i == j) {
                const double diag = Ke[row_i + static_cast<std::size_t>(i)] - s;
                if (diag <= 1e-30 || !std::isfinite(diag)) {
                    return false;
                }
                L[row_i + static_cast<std::size_t>(j)] = std::sqrt(diag);
            } else {
                L[row_i + static_cast<std::size_t>(j)] =
                    (Ke[row_i + static_cast<std::size_t>(j)] - s) /
                    L[row_j + static_cast<std::size_t>(j)];
            }
        }
    }
    return true;
}

// Forward substitution: solve L * x = b
inline void solve_lower(const std::vector<double>& L, int n, const double* b, double* x) noexcept {
    for (int i = 0; i < n; ++i) {
        const std::size_t row_i = static_cast<std::size_t>(i) * static_cast<std::size_t>(n);
        const double s = dot_avx2(L.data() + row_i, x, i);
        x[i] = (b[i] - s) / L[row_i + static_cast<std::size_t>(i)];
    }
}

// Backward substitution: solve L^T * x = b
inline void solve_upper_t(const std::vector<double>& L, int n, const double* b, double* x) noexcept {
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int k = i + 1; k < n; ++k) {
            s -= L[static_cast<std::size_t>(k) * static_cast<std::size_t>(n) + static_cast<std::size_t>(i)] * x[k];
        }
        x[i] = s / L[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(i)];
    }
}

// Symmetric matvec: y = M * x
inline void sym_matvec(const std::vector<double>& M, int n, const double* x, double* y) noexcept {
    for (int i = 0; i < n; ++i) {
        y[i] = dot_avx2(M.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(n), x, n);
    }
}

// Exact Cyclic Jacobi for small symmetric q x q matrix H * V = V * diag(evals)
inline void jacobi_symmetric_eigen(
    std::vector<double>& H,
    int q,
    std::vector<double>& evals,
    std::vector<double>& V) {
    V.assign(static_cast<std::size_t>(q) * static_cast<std::size_t>(q), 0.0);
    for (int i = 0; i < q; ++i) {
        V[static_cast<std::size_t>(i) * static_cast<std::size_t>(q) + static_cast<std::size_t>(i)] = 1.0;
    }

    constexpr int kMaxSweeps = 100;
    for (int sweep = 0; sweep < kMaxSweeps; ++sweep) {
        double max_off = 0.0;
        double max_diag = 0.0;
        for (int p = 0; p < q; ++p) {
            max_diag = std::max(max_diag, std::abs(H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)]));
            for (int r = p + 1; r < q; ++r) {
                max_off = std::max(max_off, std::abs(H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)]));
            }
        }
        const double scale = std::max(max_diag, 1e-30);
        if (max_off <= 1e-15 * scale) break;

        for (int p = 0; p < q - 1; ++p) {
            for (int r = p + 1; r < q; ++r) {
                const double hpr = H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)];
                if (std::abs(hpr) <= 1e-16 * scale) continue;
                const double hpp = H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)];
                const double hrr = H[static_cast<std::size_t>(r) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)];
                const double tau = (hrr - hpp) / (2.0 * hpr);
                const double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                              : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;

                H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)] = hpp - t * hpr;
                H[static_cast<std::size_t>(r) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)] = hrr + t * hpr;
                H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)] = 0.0;
                H[static_cast<std::size_t>(r) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)] = 0.0;

                for (int k = 0; k < q; ++k) {
                    if (k == p || k == r) continue;
                    const double hkp = H[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)];
                    const double hkr = H[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)];
                    const double np = c * hkp - s * hkr;
                    const double nr = s * hkp + c * hkr;
                    H[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)] = np;
                    H[static_cast<std::size_t>(p) * static_cast<std::size_t>(q) + static_cast<std::size_t>(k)] = np;
                    H[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)] = nr;
                    H[static_cast<std::size_t>(r) * static_cast<std::size_t>(q) + static_cast<std::size_t>(k)] = nr;
                }
                for (int k = 0; k < q; ++k) {
                    const double vkp = V[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)];
                    const double vkr = V[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)];
                    V[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(p)] = c * vkp - s * vkr;
                    V[static_cast<std::size_t>(k) * static_cast<std::size_t>(q) + static_cast<std::size_t>(r)] = s * vkp + c * vkr;
                }
            }
        }
    }

    evals.resize(static_cast<std::size_t>(q));
    for (int i = 0; i < q; ++i) {
        evals[static_cast<std::size_t>(i)] =
            H[static_cast<std::size_t>(i) * static_cast<std::size_t>(q) + static_cast<std::size_t>(i)];
    }
}

// Orthonormalize q columns of Q (stored as q vectors of length n) using double MGS
inline void orthonormalize_columns(std::vector<std::vector<double>>& Q, int n) {
    const int q = static_cast<int>(Q.size());
    for (int j = 0; j < q; ++j) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < j; ++k) {
                const double r = dot_avx2(Q[static_cast<std::size_t>(k)].data(),
                                          Q[static_cast<std::size_t>(j)].data(), n);
                for (int i = 0; i < n; ++i) {
                    Q[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] -=
                        r * Q[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
            }
        }
        double norm = std::sqrt(dot_avx2(Q[static_cast<std::size_t>(j)].data(),
                                         Q[static_cast<std::size_t>(j)].data(), n));
        if (norm < 1e-14) {
            // Deterministic fallback vector if rank-deficient
            for (int i = 0; i < n; ++i) {
                Q[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                    std::sin(static_cast<double>((i + 1) * (j + 1)) * 0.731);
            }
            for (int k = 0; k < j; ++k) {
                const double r = dot_avx2(Q[static_cast<std::size_t>(k)].data(),
                                          Q[static_cast<std::size_t>(j)].data(), n);
                for (int i = 0; i < n; ++i) {
                    Q[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] -=
                        r * Q[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
            }
            norm = std::sqrt(dot_avx2(Q[static_cast<std::size_t>(j)].data(),
                                      Q[static_cast<std::size_t>(j)].data(), n));
        }
        const double inv_n = 1.0 / std::max(norm, 1e-30);
        for (int i = 0; i < n; ++i) {
            Q[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] *= inv_n;
        }
    }
}

} // namespace detail_buckling

// ============================================================================
// Core Generalized Buckling Eigensolver: K_e * phi = lambda * K_g * phi
//   Uses Cholesky reduction K_e = L L^T + Subspace Iteration on A = L^-1 K_g L^-T
//   with exact Rayleigh-Ritz Cyclic Jacobi projection to machine precision (<1e-13).
// ============================================================================
inline BucklingSolveStats solve_v18_buckling_system(
    const oracle::ReducedBucklingSystem& sys,
    int n_modes,
    std::vector<double>& phi_1_out,
    double tol = 5e-12,
    int max_iters = 120) {
    BucklingSolveStats st{};
    const int n = sys.ndof;
    st.ndof = n;
    if (n <= 0 || n_modes <= 0) {
        return st;
    }

    const auto t0 = std::chrono::steady_clock::now();

    std::vector<double> L;
    if (!detail_buckling::cholesky_factor(sys.Ke, n, L)) {
        return st;
    }

    const int k_req = std::min(n_modes, n);
    const int q = std::min(n, std::max(k_req + 6, 10));

    std::vector<std::vector<double>> Q(static_cast<std::size_t>(q), std::vector<double>(static_cast<std::size_t>(n), 0.0));
    constexpr double kPi = 3.14159265358979323846;
    for (int j = 0; j < q; ++j) {
        for (int i = 0; i < n; ++i) {
            Q[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                std::sin(kPi * static_cast<double>((j + 1) * (i + 1)) / static_cast<double>(n + 1)) +
                0.15 * std::cos(static_cast<double>((j + 2) * (i + 1)) * 0.37);
        }
    }
    detail_buckling::orthonormalize_columns(Q, n);

    std::vector<std::vector<double>> Z(static_cast<std::size_t>(q), std::vector<double>(static_cast<std::size_t>(n), 0.0));
    std::vector<double> tmp_u(static_cast<std::size_t>(n), 0.0);
    std::vector<double> tmp_w(static_cast<std::size_t>(n), 0.0);
    std::vector<double> H(static_cast<std::size_t>(q) * static_cast<std::size_t>(q), 0.0);
    std::vector<double> evals, V;
    std::vector<std::vector<double>> Q_next(static_cast<std::size_t>(q), std::vector<double>(static_cast<std::size_t>(n), 0.0));
    std::vector<double> mu_sorted(static_cast<std::size_t>(q), 0.0);

    for (int iter = 1; iter <= max_iters; ++iter) {
        // Z = A * Q = L^-1 * K_g * L^-T * Q
        for (int j = 0; j < q; ++j) {
            detail_buckling::solve_upper_t(L, n, Q[static_cast<std::size_t>(j)].data(), tmp_u.data());
            detail_buckling::sym_matvec(sys.Kg, n, tmp_u.data(), tmp_w.data());
            detail_buckling::solve_lower(L, n, tmp_w.data(), Z[static_cast<std::size_t>(j)].data());
        }

        // H = Q^T * Z (symmetric)
        for (int a = 0; a < q; ++a) {
            for (int b = a; b < q; ++b) {
                const double val = detail_buckling::dot_avx2(
                    Q[static_cast<std::size_t>(a)].data(),
                    Z[static_cast<std::size_t>(b)].data(), n);
                H[static_cast<std::size_t>(a) * static_cast<std::size_t>(q) + static_cast<std::size_t>(b)] = val;
                H[static_cast<std::size_t>(b) * static_cast<std::size_t>(q) + static_cast<std::size_t>(a)] = val;
            }
        }

        detail_buckling::jacobi_symmetric_eigen(H, q, evals, V);

        // Sort descending by mu (largest mu -> smallest positive lambda = 1/mu)
        std::vector<int> order(static_cast<std::size_t>(q));
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return evals[static_cast<std::size_t>(a)] > evals[static_cast<std::size_t>(b)];
        });

        for (int c = 0; c < q; ++c) {
            mu_sorted[static_cast<std::size_t>(c)] = evals[static_cast<std::size_t>(order[static_cast<std::size_t>(c)])];
            const int col = order[static_cast<std::size_t>(c)];
            for (int i = 0; i < n; ++i) {
                double acc = 0.0;
                for (int r = 0; r < q; ++r) {
                    acc += Z[static_cast<std::size_t>(r)][static_cast<std::size_t>(i)] *
                           V[static_cast<std::size_t>(r) * static_cast<std::size_t>(q) + static_cast<std::size_t>(col)];
                }
                Q_next[static_cast<std::size_t>(c)][static_cast<std::size_t>(i)] = acc;
            }
        }

        detail_buckling::orthonormalize_columns(Q_next, n);
        Q.swap(Q_next);
        st.iterations = iter;

        // Check generalized eigenpair residual on fundamental mode
        if (mu_sorted[0] > 0.0) {
            const double lambda1 = 1.0 / mu_sorted[0];
            detail_buckling::solve_upper_t(L, n, Q[0].data(), tmp_u.data());
            // Normalize phi_1 to unit L_inf norm
            double p_inf = 0.0;
            for (int i = 0; i < n; ++i) p_inf = std::max(p_inf, std::abs(tmp_u[static_cast<std::size_t>(i)]));
            if (p_inf > 0.0) {
                for (int i = 0; i < n; ++i) tmp_u[static_cast<std::size_t>(i)] /= p_inf;
            }
            std::vector<double> ke_p(static_cast<std::size_t>(n)), kg_p(static_cast<std::size_t>(n));
            detail_buckling::sym_matvec(sys.Ke, n, tmp_u.data(), ke_p.data());
            detail_buckling::sym_matvec(sys.Kg, n, tmp_u.data(), kg_p.data());
            double res_inf = 0.0, ke_inf = 0.0;
            for (int i = 0; i < n; ++i) {
                ke_inf = std::max(ke_inf, std::abs(ke_p[static_cast<std::size_t>(i)]));
                res_inf = std::max(res_inf, std::abs(ke_p[static_cast<std::size_t>(i)] - lambda1 * kg_p[static_cast<std::size_t>(i)]));
            }
            if (ke_inf > 0.0 && (res_inf / ke_inf) < tol) {
                st.converged = true;
                phi_1_out = tmp_u;
                break;
            }
        }
    }

    if (!st.converged && mu_sorted[0] > 0.0) {
        detail_buckling::solve_upper_t(L, n, Q[0].data(), tmp_u.data());
        double p_inf = 0.0;
        for (int i = 0; i < n; ++i) p_inf = std::max(p_inf, std::abs(tmp_u[static_cast<std::size_t>(i)]));
        if (p_inf > 0.0) {
            for (int i = 0; i < n; ++i) tmp_u[static_cast<std::size_t>(i)] /= p_inf;
        }
        phi_1_out = tmp_u;
    }

    st.critical_loads.clear();
    for (int m = 0; m < k_req; ++m) {
        if (mu_sorted[static_cast<std::size_t>(m)] > 1e-30) {
            st.critical_loads.push_back(1.0 / mu_sorted[static_cast<std::size_t>(m)]);
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

inline BucklingSolveStats solve_v18_column_buckling(
    const oracle::BucklingColumnProblem& prob,
    std::vector<double>& phi_1_out,
    int n_modes = 3) {
    const auto sys = oracle::assemble_column_buckling_system(prob);
    return solve_v18_buckling_system(sys, n_modes, phi_1_out);
}

inline BucklingSolveStats solve_v18_plate_buckling(
    const oracle::BucklingPlateProblem& prob,
    std::vector<double>& phi_1_out,
    int n_modes = 3) {
    const auto sys = oracle::assemble_plate_buckling_system(prob);
    return solve_v18_buckling_system(sys, n_modes, phi_1_out);
}

// ============================================================================
// Multi-Geometry Parametric Buckling Sweep (Serial vs OpenMP Parallel)
// ============================================================================
struct ParametricPlateCase {
    double a;
    double b;
    double thickness;
    int n_elems;
};

inline std::vector<ParametricPlateCase> make_parametric_plate_sweep(int n_cases = 64) {
    std::vector<ParametricPlateCase> cases;
    cases.reserve(static_cast<std::size_t>(n_cases));
    for (int k = 0; k < n_cases; ++k) {
        const double frac = static_cast<double>(k) / static_cast<double>(std::max(n_cases - 1, 1));
        const double aspect = 0.6 + 2.0 * frac; // a/b from 0.6 to 2.6
        const double t = 0.008 + 0.006 * std::sin(frac * 3.14159265358979323846);
        cases.push_back({aspect, 1.0, t, 6});
    }
    return cases;
}

inline BucklingSweepStats run_v0_buckling_sweep_scalar(
    const std::vector<ParametricPlateCase>& cases,
    std::vector<double>& ncr_out) {
    const int n = static_cast<int>(cases.size());
    ncr_out.assign(static_cast<std::size_t>(n), 0.0);

    BucklingSweepStats st{};
    st.n_cases = n;

    const auto t0 = std::chrono::steady_clock::now();
    for (int k = 0; k < n; ++k) {
        oracle::BucklingPlateProblem prob{};
        prob.nx_elems = cases[static_cast<std::size_t>(k)].n_elems;
        prob.ny_elems = cases[static_cast<std::size_t>(k)].n_elems;
        prob.a = cases[static_cast<std::size_t>(k)].a;
        prob.b = cases[static_cast<std::size_t>(k)].b;
        prob.thickness = cases[static_cast<std::size_t>(k)].thickness;
        prob.E = 210.0e9;
        prob.nu = 0.30;

        std::vector<double> phi;
        const auto res = solve_v18_plate_buckling(prob, phi, 1);
        const double lam = res.critical_loads.empty() ? 0.0 : res.critical_loads[0];
        ncr_out[static_cast<std::size_t>(k)] = lam;

        const auto ver = oracle::verify_buckling_plate(prob, lam, phi, 1e-11, 1e-2);
        if (ver.passed) ++st.passed_cases;
        st.max_eigen_rel_res = std::max(st.max_eigen_rel_res, ver.eigen_rel_res);
        st.max_analytical_rel_err = std::max(st.max_analytical_rel_err, ver.analytical_rel_err);
    }
    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

inline BucklingSweepStats run_v18_buckling_sweep_omp(
    const std::vector<ParametricPlateCase>& cases,
    std::vector<double>& ncr_out) {
    const int n = static_cast<int>(cases.size());
    ncr_out.assign(static_cast<std::size_t>(n), 0.0);

    std::vector<int> pass_flags(static_cast<std::size_t>(n), 0);
    std::vector<double> res_vec(static_cast<std::size_t>(n), 0.0);
    std::vector<double> err_vec(static_cast<std::size_t>(n), 0.0);

    const auto t0 = std::chrono::steady_clock::now();
#if defined(_OPENMP)
    #pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int k = 0; k < n; ++k) {
        oracle::BucklingPlateProblem prob{};
        prob.nx_elems = cases[static_cast<std::size_t>(k)].n_elems;
        prob.ny_elems = cases[static_cast<std::size_t>(k)].n_elems;
        prob.a = cases[static_cast<std::size_t>(k)].a;
        prob.b = cases[static_cast<std::size_t>(k)].b;
        prob.thickness = cases[static_cast<std::size_t>(k)].thickness;
        prob.E = 210.0e9;
        prob.nu = 0.30;

        std::vector<double> phi;
        const auto res = solve_v18_plate_buckling(prob, phi, 1);
        const double lam = res.critical_loads.empty() ? 0.0 : res.critical_loads[0];
        ncr_out[static_cast<std::size_t>(k)] = lam;

        const auto ver = oracle::verify_buckling_plate(prob, lam, phi, 1e-11, 1e-2);
        pass_flags[static_cast<std::size_t>(k)] = ver.passed ? 1 : 0;
        res_vec[static_cast<std::size_t>(k)] = ver.eigen_rel_res;
        err_vec[static_cast<std::size_t>(k)] = ver.analytical_rel_err;
    }
    const auto t1 = std::chrono::steady_clock::now();

    BucklingSweepStats st{};
    st.n_cases = n;
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    for (int k = 0; k < n; ++k) {
        st.passed_cases += pass_flags[static_cast<std::size_t>(k)];
        st.max_eigen_rel_res = std::max(st.max_eigen_rel_res, res_vec[static_cast<std::size_t>(k)]);
        st.max_analytical_rel_err = std::max(st.max_analytical_rel_err, err_vec[static_cast<std::size_t>(k)]);
    }
    return st;
}

} // namespace northstar::solvers
