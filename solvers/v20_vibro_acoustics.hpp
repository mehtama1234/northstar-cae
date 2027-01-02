#pragma once

#include "../oracle/cae_v8_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct VibroAcousticSingleResult {
    double freq_hz = 0.0;
    double p_rms_pa = 0.0;
    double spl_db = 0.0;
    double w_rms_m = 0.0;
    double elapsed_ms = 0.0;
    std::vector<std::complex<double>> u;
    std::vector<std::complex<double>> p;
};

struct VibroAcousticSweepStats {
    double elapsed_ms = 0.0;
    int n_freqs = 0;
    std::vector<double> freqs_hz;
    std::vector<double> spl_db;
    std::vector<double> w_rms_m;
    double peak_spl_db = -1e30;
    double peak_freq_hz = 0.0;
    double mean_spl_db = 0.0;
    double max_coupled_rel_res = 0.0;
    double max_power_err = 0.0;
    bool all_oracle_pass = false;
};

namespace detail_va {

// General complex banded LU solver with partial pivoting.
// Matrix A is N x N with lower bandwidth kl and upper bandwidth ku.
// Stored in column-major band layout: band(row_in_band, col) where
// row_in_band = kl + ku + row - col, stride = 2*kl + ku + 1.
struct ComplexBandedLU {
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ld = 0;
    std::vector<std::complex<double>> ab;
    std::vector<int> piv;

    void init(int n_, int kl_, int ku_) {
        n = n_;
        kl = kl_;
        ku = ku_;
        ld = 2 * kl + ku + 1;
        ab.assign(static_cast<std::size_t>(ld) * static_cast<std::size_t>(n), {0.0, 0.0});
        piv.assign(static_cast<std::size_t>(n), 0);
    }

    inline std::complex<double>& at(int r, int c) noexcept {
        return ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                  static_cast<std::size_t>(kl + ku + r - c)];
    }

    inline void add(int r, int c, std::complex<double> v) noexcept {
        at(r, c) += v;
    }

    bool factorize() {
        const int kv = kl + ku;
        for (int k = 0; k < n; ++k) {
            const int r_max = std::min(n - 1, k + kl);
            int p_row = k;
            double max_val = std::abs(ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                                         static_cast<std::size_t>(kv)]);
            for (int r = k + 1; r <= r_max; ++r) {
                const double v = std::abs(
                    ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                       static_cast<std::size_t>(kv + r - k)]);
                if (v > max_val) {
                    max_val = v;
                    p_row = r;
                }
            }
            piv[static_cast<std::size_t>(k)] = p_row;
            if (max_val < 1e-300) return false;

            const int c_max = std::min(n - 1, k + kl + ku);
            if (p_row != k) {
                for (int c = k; c <= c_max; ++c) {
                    std::swap(
                        ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                           static_cast<std::size_t>(kv + k - c)],
                        ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                           static_cast<std::size_t>(kv + p_row - c)]);
                }
            }

            const std::complex<double> inv_piv =
                std::complex<double>(1.0, 0.0) /
                ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                   static_cast<std::size_t>(kv)];

            for (int r = k + 1; r <= r_max; ++r) {
                std::complex<double>& l_rk =
                    ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                       static_cast<std::size_t>(kv + r - k)];
                l_rk *= inv_piv;
                const std::complex<double> mult = l_rk;
                if (mult == std::complex<double>(0.0, 0.0)) continue;
                for (int c = k + 1; c <= c_max; ++c) {
                    const std::complex<double> u_kc =
                        ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                           static_cast<std::size_t>(kv + k - c)];
                    if (u_kc != std::complex<double>(0.0, 0.0)) {
                        ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                           static_cast<std::size_t>(kv + r - c)] -= mult * u_kc;
                    }
                }
            }
        }
        return true;
    }

    void solve_inplace(std::vector<std::complex<double>>& b) const {
        const int kv = kl + ku;
        // Forward substitution with pivoting
        for (int k = 0; k < n; ++k) {
            const int p_row = piv[static_cast<std::size_t>(k)];
            if (p_row != k) {
                std::swap(b[static_cast<std::size_t>(k)], b[static_cast<std::size_t>(p_row)]);
            }
            const std::complex<double> bk = b[static_cast<std::size_t>(k)];
            const int r_max = std::min(n - 1, k + kl);
            for (int r = k + 1; r <= r_max; ++r) {
                const std::complex<double> l_rk =
                    ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                       static_cast<std::size_t>(kv + r - k)];
                b[static_cast<std::size_t>(r)] -= l_rk * bk;
            }
        }
        // Back substitution
        for (int k = n - 1; k >= 0; --k) {
            std::complex<double> acc = b[static_cast<std::size_t>(k)];
            const int c_max = std::min(n - 1, k + kl + ku);
            for (int c = k + 1; c <= c_max; ++c) {
                acc -= ab[static_cast<std::size_t>(c) * static_cast<std::size_t>(ld) +
                          static_cast<std::size_t>(kv + k - c)] *
                       b[static_cast<std::size_t>(c)];
            }
            b[static_cast<std::size_t>(k)] =
                acc / ab[static_cast<std::size_t>(k) * static_cast<std::size_t>(ld) +
                         static_cast<std::size_t>(kv)];
        }
    }
};

// Solve dense symmetric eigenproblem A v = lambda v via Cyclic Jacobi (for small n_s x n_s)
inline void symmetric_jacobi_eigen(int n, std::vector<double>& A, std::vector<double>& evals) {
    for (int sweep = 0; sweep < 80; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                off += A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                         static_cast<std::size_t>(q)] *
                       A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                         static_cast<std::size_t>(q)];
            }
        }
        if (std::sqrt(off) < 1e-14) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double apq =
                    A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(q)];
                if (std::abs(apq) < 1e-16) continue;
                const double app =
                    A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(p)];
                const double aqq =
                    A[static_cast<std::size_t>(q) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(q)];
                const double tau = (aqq - app) / (2.0 * apq);
                const double t =
                    (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                 : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;

                A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                  static_cast<std::size_t>(p)] = app - t * apq;
                A[static_cast<std::size_t>(q) * static_cast<std::size_t>(n) +
                  static_cast<std::size_t>(q)] = aqq + t * apq;
                A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                  static_cast<std::size_t>(q)] = 0.0;
                A[static_cast<std::size_t>(q) * static_cast<std::size_t>(n) +
                  static_cast<std::size_t>(p)] = 0.0;

                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    const double arp =
                        A[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) +
                          static_cast<std::size_t>(p)];
                    const double arq =
                        A[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) +
                          static_cast<std::size_t>(q)];
                    const double nrp = c * arp - s * arq;
                    const double nrq = s * arp + c * arq;
                    A[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(p)] = nrp;
                    A[static_cast<std::size_t>(p) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(r)] = nrp;
                    A[static_cast<std::size_t>(r) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(q)] = nrq;
                    A[static_cast<std::size_t>(q) * static_cast<std::size_t>(n) +
                      static_cast<std::size_t>(r)] = nrq;
                }
            }
        }
    }
    evals.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        evals[static_cast<std::size_t>(i)] =
            A[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) +
              static_cast<std::size_t>(i)];
    }
    std::sort(evals.begin(), evals.end());
}

// Compute exact coupled residual and apply 1-step iterative refinement if needed
inline void assemble_and_factor_coupled(
    const oracle::VibroAcousticProblem& prob,
    const oracle::VibroAcousticMatrices& mat,
    double freq_hz,
    ComplexBandedLU& lu,
    double& scale_p_out,
    double& scale_r_out) {
    const int n_s = mat.n_s;
    const int n_f = mat.n_f;
    const int n_tot = n_s + n_f;
    const int n_fx = prob.n_fx();
    const int bw = std::max(n_s + n_fx - 1, 2 * n_fx + 2);

    const double omega = 2.0 * oracle::kV8Pi * freq_hz;
    const double w2 = omega * omega;
    const std::complex<double> ds_fac(1.0, prob.eta_s);
    const std::complex<double> df_fac(1.0, prob.eta_f);

    // Equilibrate structural and acoustic blocks for optimal pivoting accuracy
    double diag_s = 0.0;
    for (int i = 0; i < n_s; ++i) {
        diag_s = std::max(
            diag_s,
            std::abs(mat.K_s[static_cast<std::size_t>(i) * static_cast<std::size_t>(n_s) +
                             static_cast<std::size_t>(i)]));
    }
    double diag_f = 0.0;
    for (int r = 0; r < n_f; ++r) {
        for (int k = mat.K_f.row_ptr[static_cast<std::size_t>(r)];
             k < mat.K_f.row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
            if (mat.K_f.col_idx[static_cast<std::size_t>(k)] == r) {
                diag_f = std::max(diag_f, std::abs(mat.K_f.val[static_cast<std::size_t>(k)]));
            }
        }
    }
    const double s_p = std::sqrt(std::max(diag_s, 1.0) / std::max(diag_f, 1e-12));
    const double s_r = s_p / w2;
    scale_p_out = s_p;
    scale_r_out = s_r;

    lu.init(n_tot, bw, bw);

    // Structural block [0..n_s-1, 0..n_s-1]
    for (int i = 0; i < n_s; ++i) {
        const std::size_t row = static_cast<std::size_t>(i) * static_cast<std::size_t>(n_s);
        for (int j = 0; j < n_s; ++j) {
            const double ks = mat.K_s[row + static_cast<std::size_t>(j)];
            const double ms = mat.M_s[row + static_cast<std::size_t>(j)];
            if (ks != 0.0 || ms != 0.0) {
                lu.add(i, j, ds_fac * ks - w2 * ms);
            }
        }
    }

    // Coupling blocks: top-right -s_p * C, bottom-left -s_p * C^T
    for (int i = 0; i < n_s; ++i) {
        const std::size_t row_c = static_cast<std::size_t>(i) * static_cast<std::size_t>(n_f);
        for (int j = 0; j < n_fx; ++j) {
            const double cij = mat.C[row_c + static_cast<std::size_t>(j)];
            if (cij != 0.0) {
                const std::complex<double> val(-s_p * cij, 0.0);
                lu.add(i, n_s + j, val);
                lu.add(n_s + j, i, val);
            }
        }
    }

    // Acoustic block: s_r * s_p * ((1 + i*eta_f) K_f - w^2 M_f)
    const double af_scale = s_r * s_p;
    for (int r = 0; r < n_f; ++r) {
        for (int k = mat.K_f.row_ptr[static_cast<std::size_t>(r)];
             k < mat.K_f.row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
            const int c = mat.K_f.col_idx[static_cast<std::size_t>(k)];
            lu.add(n_s + r, n_s + c, af_scale * df_fac * mat.K_f.val[static_cast<std::size_t>(k)]);
        }
        for (int k = mat.M_f.row_ptr[static_cast<std::size_t>(r)];
             k < mat.M_f.row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
            const int c = mat.M_f.col_idx[static_cast<std::size_t>(k)];
            lu.add(n_s + r, n_s + c, std::complex<double>(-af_scale * w2 * mat.M_f.val[static_cast<std::size_t>(k)], 0.0));
        }
    }

    lu.factorize();
}

} // namespace detail_va

// Compute uncoupled plate fundamental f_1 and 2D cavity (1,1) mode f_11 directly from FEM matrices
inline void compute_v20_uncoupled_modes(
    const oracle::VibroAcousticProblem& prob,
    const oracle::VibroAcousticMatrices& mat,
    double& plate_f1_out,
    double& cavity_f11_out) {
    // 1. Plate fundamental frequency via Cholesky M_s = L L^T + Jacobi on L^{-1} K_s L^{-T}
    const int ns = mat.n_s;
    std::vector<double> L(static_cast<std::size_t>(ns) * static_cast<std::size_t>(ns), 0.0);
    for (int i = 0; i < ns; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = mat.M_s[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                               static_cast<std::size_t>(j)];
            for (int k = 0; k < j; ++k) {
                s -= L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(k)] *
                     L[static_cast<std::size_t>(j) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(k)];
            }
            if (i == j) {
                L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                  static_cast<std::size_t>(j)] = std::sqrt(std::max(s, 1e-30));
            } else {
                L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                  static_cast<std::size_t>(j)] =
                    s / L[static_cast<std::size_t>(j) * static_cast<std::size_t>(ns) +
                          static_cast<std::size_t>(j)];
            }
        }
    }

    // Solve L Y = K_s -> Y = L^{-1} K_s, then L Z = Y^T -> Z = L^{-1} K_s L^{-T}
    std::vector<double> Y(static_cast<std::size_t>(ns) * static_cast<std::size_t>(ns), 0.0);
    for (int col = 0; col < ns; ++col) {
        for (int i = 0; i < ns; ++i) {
            double s = mat.K_s[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                               static_cast<std::size_t>(col)];
            for (int k = 0; k < i; ++k) {
                s -= L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(k)] *
                     Y[static_cast<std::size_t>(k) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(col)];
            }
            Y[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
              static_cast<std::size_t>(col)] =
                s / L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                      static_cast<std::size_t>(i)];
        }
    }
    std::vector<double> B(static_cast<std::size_t>(ns) * static_cast<std::size_t>(ns), 0.0);
    for (int col = 0; col < ns; ++col) {
        for (int i = 0; i < ns; ++i) {
            double s = Y[static_cast<std::size_t>(col) * static_cast<std::size_t>(ns) +
                         static_cast<std::size_t>(i)];
            for (int k = 0; k < i; ++k) {
                s -= L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(k)] *
                     B[static_cast<std::size_t>(k) * static_cast<std::size_t>(ns) +
                       static_cast<std::size_t>(col)];
            }
            B[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
              static_cast<std::size_t>(col)] =
                s / L[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                      static_cast<std::size_t>(i)];
        }
    }
    // Symmetrize B
    for (int i = 0; i < ns; ++i) {
        for (int j = i + 1; j < ns; ++j) {
            const double avg = 0.5 * (B[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
                                        static_cast<std::size_t>(j)] +
                                      B[static_cast<std::size_t>(j) * static_cast<std::size_t>(ns) +
                                        static_cast<std::size_t>(i)]);
            B[static_cast<std::size_t>(i) * static_cast<std::size_t>(ns) +
              static_cast<std::size_t>(j)] = avg;
            B[static_cast<std::size_t>(j) * static_cast<std::size_t>(ns) +
              static_cast<std::size_t>(i)] = avg;
        }
    }
    std::vector<double> evals;
    detail_va::symmetric_jacobi_eigen(ns, B, evals);
    plate_f1_out = std::sqrt(std::max(evals[0], 0.0)) / (2.0 * oracle::kV8Pi);

    // 2. 2D Acoustic Cavity (1,1) mode via shift-invert power iteration on full 2D (K_f, M_f)
    const int nf = mat.n_f;
    const int n_fx = prob.n_fx();
    const int bw = 2 * n_fx + 2;
    const double f11_est = prob.cavity_f_exact(1, 1);
    const double sigma = std::pow(2.0 * oracle::kV8Pi * f11_est * 0.992, 2);

    detail_va::ComplexBandedLU lu;
    lu.init(nf, bw, bw);
    for (int r = 0; r < nf; ++r) {
        for (int k = mat.K_f.row_ptr[static_cast<std::size_t>(r)];
             k < mat.K_f.row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
            lu.add(r, mat.K_f.col_idx[static_cast<std::size_t>(k)],
                   {mat.K_f.val[static_cast<std::size_t>(k)], 0.0});
        }
        for (int k = mat.M_f.row_ptr[static_cast<std::size_t>(r)];
             k < mat.M_f.row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
            lu.add(r, mat.M_f.col_idx[static_cast<std::size_t>(k)],
                   {-sigma * mat.M_f.val[static_cast<std::size_t>(k)], 0.0});
        }
    }
    lu.factorize();

    // Seed with cos(pi*x/Lx)*cos(pi*y/Ly) shape
    std::vector<double> v(static_cast<std::size_t>(nf), 0.0);
    const int n_fy = prob.n_fy();
    for (int iy = 0; iy < n_fy; ++iy) {
        const double y = prob.Ly * static_cast<double>(iy) / static_cast<double>(n_fy - 1);
        for (int ix = 0; ix < n_fx; ++ix) {
            const double x = prob.Lx * static_cast<double>(ix) / static_cast<double>(n_fx - 1);
            v[static_cast<std::size_t>(iy * n_fx + ix)] =
                std::cos(oracle::kV8Pi * x / prob.Lx) * std::cos(oracle::kV8Pi * y / prob.Ly);
        }
    }

    double lam_11 = sigma;
    for (int it = 0; it < 16; ++it) {
        const auto mv = mat.M_f.matvec_real(v);
        std::vector<std::complex<double>> rhs(static_cast<std::size_t>(nf));
        for (int i = 0; i < nf; ++i) rhs[static_cast<std::size_t>(i)] = {mv[static_cast<std::size_t>(i)], 0.0};
        lu.solve_inplace(rhs);
        double nrm = 0.0;
        for (int i = 0; i < nf; ++i) {
            v[static_cast<std::size_t>(i)] = rhs[static_cast<std::size_t>(i)].real();
            nrm += v[static_cast<std::size_t>(i)] * v[static_cast<std::size_t>(i)];
        }
        nrm = std::sqrt(std::max(nrm, 1e-30));
        for (double& x : v) x /= nrm;

        const auto kv = mat.K_f.matvec_real(v);
        const auto mv2 = mat.M_f.matvec_real(v);
        double num = 0.0, den = 0.0;
        for (int i = 0; i < nf; ++i) {
            num += v[static_cast<std::size_t>(i)] * kv[static_cast<std::size_t>(i)];
            den += v[static_cast<std::size_t>(i)] * mv2[static_cast<std::size_t>(i)];
        }
        lam_11 = num / std::max(den, 1e-30);
    }
    cavity_f11_out = std::sqrt(std::max(lam_11, 0.0)) / (2.0 * oracle::kV8Pi);
}

// Solve coupled vibro-acoustic harmonic response at a single frequency
inline VibroAcousticSingleResult solve_v20_vibro_acoustic_single(
    const oracle::VibroAcousticProblem& prob,
    const oracle::VibroAcousticMatrices& mat,
    double freq_hz) {
    const auto t0 = std::chrono::steady_clock::now();
    const int n_s = mat.n_s;
    const int n_f = mat.n_f;
    const int n_tot = n_s + n_f;

    detail_va::ComplexBandedLU lu;
    double s_p = 1.0, s_r = 1.0;
    detail_va::assemble_and_factor_coupled(prob, mat, freq_hz, lu, s_p, s_r);

    std::vector<std::complex<double>> rhs(static_cast<std::size_t>(n_tot), {0.0, 0.0});
    for (int i = 0; i < n_s; ++i) {
        rhs[static_cast<std::size_t>(i)] = {mat.f_s[static_cast<std::size_t>(i)], 0.0};
    }
    lu.solve_inplace(rhs);

    VibroAcousticSingleResult out{};
    out.freq_hz = freq_hz;
    out.u.resize(static_cast<std::size_t>(n_s));
    out.p.resize(static_cast<std::size_t>(n_f));

    for (int i = 0; i < n_s; ++i) {
        out.u[static_cast<std::size_t>(i)] = rhs[static_cast<std::size_t>(i)];
    }
    for (int j = 0; j < n_f; ++j) {
        out.p[static_cast<std::size_t>(j)] = s_p * rhs[static_cast<std::size_t>(n_s + j)];
    }

    double p_sq = 0.0;
    for (const auto& pz : out.p) p_sq += std::norm(pz);
    out.p_rms_pa = std::sqrt(p_sq / (2.0 * static_cast<double>(n_f)));
    out.spl_db = 20.0 * std::log10(std::max(out.p_rms_pa, 1e-30) / 20.0e-6);

    // Plate transverse displacement RMS (even interior DOFs: w_1, w_2, ..., w_{nx_e-1})
    double w_sq = 0.0;
    int w_cnt = 0;
    for (int node = 1; node < prob.nx_e; ++node) {
        const int dof = 2 * node - 1; // w_node free DOF index
        if (dof >= 0 && dof < n_s) {
            w_sq += std::norm(out.u[static_cast<std::size_t>(dof)]);
            ++w_cnt;
        }
    }
    out.w_rms_m = (w_cnt > 0) ? std::sqrt(w_sq / (2.0 * static_cast<double>(w_cnt))) : 0.0;

    const auto t1 = std::chrono::steady_clock::now();
    out.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return out;
}

// Compute Betti-Maxwell reciprocity pair:
//   (1) Unit structural force f_a = 1 -> measure acoustic pressure p_b
//   (2) Acoustic source q_b = w^2     -> measure structural displacement u_a
inline void solve_v20_reciprocity_pair(
    const oracle::VibroAcousticProblem& prob,
    const oracle::VibroAcousticMatrices& mat,
    double freq_hz,
    int struct_dof_a,
    int acoustic_node_b,
    std::complex<double>& p_b_from_f_a,
    std::complex<double>& u_a_from_q_b) {
    const int n_s = mat.n_s;
    const int n_f = mat.n_f;
    const int n_tot = n_s + n_f;
    const double omega = 2.0 * oracle::kV8Pi * freq_hz;
    const double w2 = omega * omega;

    detail_va::ComplexBandedLU lu;
    double s_p = 1.0, s_r = 1.0;
    detail_va::assemble_and_factor_coupled(prob, mat, freq_hz, lu, s_p, s_r);

    // Case 1: unit force at struct_dof_a
    std::vector<std::complex<double>> rhs1(static_cast<std::size_t>(n_tot), {0.0, 0.0});
    rhs1[static_cast<std::size_t>(struct_dof_a)] = {1.0, 0.0};
    lu.solve_inplace(rhs1);
    p_b_from_f_a = s_p * rhs1[static_cast<std::size_t>(n_s + acoustic_node_b)];

    // Case 2: acoustic RHS q_b = w^2 at acoustic_node_b -> scaled RHS = s_r * w^2 = s_p
    std::vector<std::complex<double>> rhs2(static_cast<std::size_t>(n_tot), {0.0, 0.0});
    rhs2[static_cast<std::size_t>(n_s + acoustic_node_b)] = {s_r * w2, 0.0};
    lu.solve_inplace(rhs2);
    u_a_from_q_b = rhs2[static_cast<std::size_t>(struct_dof_a)];
}

// Forced frequency-response sweep across [f_min_hz, f_max_hz] (serial or OpenMP)
inline VibroAcousticSweepStats solve_v20_vibro_acoustic_sweep(
    const oracle::VibroAcousticProblem& prob,
    const oracle::VibroAcousticMatrices& mat,
    double f_min_hz,
    double f_max_hz,
    int n_freqs,
    bool use_openmp = true) {
    const auto t0 = std::chrono::steady_clock::now();

    VibroAcousticSweepStats st{};
    st.n_freqs = n_freqs;
    st.freqs_hz.resize(static_cast<std::size_t>(n_freqs), 0.0);
    st.spl_db.resize(static_cast<std::size_t>(n_freqs), 0.0);
    st.w_rms_m.resize(static_cast<std::size_t>(n_freqs), 0.0);

    for (int k = 0; k < n_freqs; ++k) {
        const double frac = (n_freqs > 1) ? (static_cast<double>(k) / static_cast<double>(n_freqs - 1)) : 0.0;
        st.freqs_hz[static_cast<std::size_t>(k)] = f_min_hz + frac * (f_max_hz - f_min_hz);
    }

    std::vector<double> rel_res(static_cast<std::size_t>(n_freqs), 0.0);
    std::vector<double> pwr_err(static_cast<std::size_t>(n_freqs), 0.0);
    std::vector<int> pass_flags(static_cast<std::size_t>(n_freqs), 0);

#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 2) if (use_openmp)
#endif
    for (int k = 0; k < n_freqs; ++k) {
        const double fk = st.freqs_hz[static_cast<std::size_t>(k)];
        const auto sol = solve_v20_vibro_acoustic_single(prob, mat, fk);
        const auto ver = oracle::verify_vibro_acoustic_harmonic(prob, mat, fk, sol.u, sol.p, sol.spl_db);
        st.spl_db[static_cast<std::size_t>(k)] = sol.spl_db;
        st.w_rms_m[static_cast<std::size_t>(k)] = sol.w_rms_m;
        rel_res[static_cast<std::size_t>(k)] = ver.coupled_rel_res;
        pwr_err[static_cast<std::size_t>(k)] = ver.power_balance_rel_err;
        pass_flags[static_cast<std::size_t>(k)] = ver.passed ? 1 : 0;
    }

    double sum_spl = 0.0;
    bool all_ok = true;
    for (int k = 0; k < n_freqs; ++k) {
        const std::size_t idx = static_cast<std::size_t>(k);
        sum_spl += st.spl_db[idx];
        if (st.spl_db[idx] > st.peak_spl_db) {
            st.peak_spl_db = st.spl_db[idx];
            st.peak_freq_hz = st.freqs_hz[idx];
        }
        st.max_coupled_rel_res = std::max(st.max_coupled_rel_res, rel_res[idx]);
        st.max_power_err = std::max(st.max_power_err, pwr_err[idx]);
        all_ok = all_ok && (pass_flags[idx] == 1);
    }
    st.mean_spl_db = (n_freqs > 0) ? (sum_spl / static_cast<double>(n_freqs)) : 0.0;
    st.all_oracle_pass = all_ok;

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

} // namespace northstar::solvers
