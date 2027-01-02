#pragma once

#include "../oracle/cae_v11_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

struct JouleElectroThermal2DStats {
    int nx = 0;
    int ny = 0;
    int picard_iters = 0;
    int total_v_iters = 0;
    int total_t_iters = 0;
    double current_in_A = 0.0;
    double P_joule_W = 0.0;
    double T_max_C = 0.0;
    double dT_max_K = 0.0;
    double final_current_res = 0.0;
    double final_heat_res = 0.0;
    double elapsed_ms = 0.0;
    bool converged = false;
};

namespace detail_v26 {

inline double harmonic_mean(double a, double b) noexcept {
    return (2.0 * a * b) / (a + b);
}

inline double fields_rel_diff(
    const oracle::JouleElectroThermal2DProblem& prob,
    const std::vector<double>& V1,
    const std::vector<double>& T1,
    const std::vector<double>& V2,
    const std::vector<double>& T2) noexcept {
    const std::size_t N = prob.n_cells();
    double max_dv = 0.0;
    double max_dt = 0.0;
    double scale_t = 1.0;
    for (std::size_t k = 0; k < N; ++k) {
        if (!prob.active[k]) continue;
        max_dv = std::max(max_dv, std::abs(V1[k] - V2[k]));
        max_dt = std::max(max_dt, std::abs(T1[k] - T2[k]));
        scale_t = std::max(scale_t, std::abs(T1[k]));
    }
    return std::max(max_dv / std::max(1.0e-30, prob.V_applied), max_dt / scale_t);
}

// Compute exact discrete coupled residuals (matching frozen v11 oracle definition)
inline void compute_coupled_residuals(
    const oracle::JouleElectroThermal2DProblem& prob,
    const std::vector<double>& V,
    const std::vector<double>& T,
    double& curr_res_out,
    double& heat_res_out,
    double& I_in_out,
    double& P_joule_out,
    double& ebal_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const std::size_t N = prob.n_cells();
    const double ax = prob.hy() / prob.hx();
    const double ay = prob.hx() / prob.hy();
    const double k_th = prob.k_thermal;

    std::vector<double> sig(N, 0.0);
    double T_max = prob.T0;
    for (std::size_t k = 0; k < N; ++k) {
        if (prob.active[k]) {
            sig[k] = prob.sigma_of_T(T[k]);
            T_max = std::max(T_max, T[k]);
        }
    }

    double max_cur = 0.0;
    double max_heat_raw = 0.0;
    double max_P_cell = 0.0;
    double max_K_diag = 0.0;
    double I_in_t = 0.0;
    double P_tot_t = 0.0;
    double Q_out_t = 0.0;

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            if (!prob.active[id]) continue;

            const double Vp = V[id];
            const double Tp = T[id];
            const double sp = sig[id];

            double csum = 0.0, gdiag = 0.0, Pcell = 0.0;
            double hsum = 0.0, kdiag = 0.0;

            if (i == 0) {
                const double Gw = 2.0 * sp * ax;
                const double Kw = 2.0 * k_th * ax;
                const double dV = Vp - prob.V_applied;
                const double dT = Tp - prob.T0;
                csum += Gw * dV; gdiag += Gw; Pcell += Gw * dV * dV;
                I_in_t += Gw * (prob.V_applied - Vp);
                hsum += Kw * dT; kdiag += Kw; Q_out_t += Kw * dT;
            } else {
                const std::size_t iw = id - 1;
                if (prob.active[iw]) {
                    const double Gw = harmonic_mean(sp, sig[iw]) * ax;
                    const double Kw = k_th * ax;
                    const double dV = Vp - V[iw];
                    csum += Gw * dV; gdiag += Gw; Pcell += 0.5 * Gw * dV * dV;
                    hsum += Kw * (Tp - T[iw]); kdiag += Kw;
                }
            }

            if (i == nx - 1) {
                const double Ge = 2.0 * sp * ax;
                const double Ke = 2.0 * k_th * ax;
                const double dV = Vp;
                const double dT = Tp - prob.T0;
                csum += Ge * dV; gdiag += Ge; Pcell += Ge * dV * dV;
                hsum += Ke * dT; kdiag += Ke; Q_out_t += Ke * dT;
            } else {
                const std::size_t ie = id + 1;
                if (prob.active[ie]) {
                    const double Ge = harmonic_mean(sp, sig[ie]) * ax;
                    const double Ke = k_th * ax;
                    const double dV = Vp - V[ie];
                    csum += Ge * dV; gdiag += Ge; Pcell += 0.5 * Ge * dV * dV;
                    hsum += Ke * (Tp - T[ie]); kdiag += Ke;
                }
            }

            if (j > 0) {
                const std::size_t is = id - static_cast<std::size_t>(nx);
                if (prob.active[is]) {
                    const double Gs = harmonic_mean(sp, sig[is]) * ay;
                    const double Ks = k_th * ay;
                    const double dV = Vp - V[is];
                    csum += Gs * dV; gdiag += Gs; Pcell += 0.5 * Gs * dV * dV;
                    hsum += Ks * (Tp - T[is]); kdiag += Ks;
                }
            }
            if (j < ny - 1) {
                const std::size_t in_id = id + static_cast<std::size_t>(nx);
                if (prob.active[in_id]) {
                    const double Gn = harmonic_mean(sp, sig[in_id]) * ay;
                    const double Kn = k_th * ay;
                    const double dV = Vp - V[in_id];
                    csum += Gn * dV; gdiag += Gn; Pcell += 0.5 * Gn * dV * dV;
                    hsum += Kn * (Tp - T[in_id]); kdiag += Kn;
                }
            }

            max_cur = std::max(max_cur, std::abs(csum) / std::max(1.0e-30, gdiag * prob.V_applied));
            max_heat_raw = std::max(max_heat_raw, std::abs(hsum - Pcell));
            max_P_cell = std::max(max_P_cell, Pcell);
            max_K_diag = std::max(max_K_diag, kdiag);
            P_tot_t += Pcell;
        }
    }

    const double hscale = std::max(max_P_cell, max_K_diag * std::max(1.0, T_max - prob.T0));
    curr_res_out = max_cur;
    heat_res_out = max_heat_raw / std::max(1.0e-30, hscale);
    I_in_out = prob.thickness * I_in_t;
    P_joule_out = prob.thickness * P_tot_t;
    ebal_out = std::abs(P_tot_t - Q_out_t) / std::max(1.0e-30, P_tot_t);
}

// Halo-padded 5-point SPD matrix for branchless SpMV:
// 1 ghost row above (row 0) and 1 ghost row below (row ny+1), so active data
// lives in [nx, nx * (ny + 1)).
struct Padded5PtSPD {
    int nx = 0;
    int ny = 0;
    std::size_t offset = 0; // = nx
    std::size_t N = 0;      // = nx * ny
    std::size_t total = 0;  // = nx * (ny + 2)
    std::vector<double> dC, cW, cE, cS, cN, invD, rhs;

    void init(int nx_, int ny_) {
        nx = nx_;
        ny = ny_;
        offset = static_cast<std::size_t>(nx);
        N = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
        total = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny + 2);
        dC.assign(total, 1.0);
        cW.assign(total, 0.0);
        cE.assign(total, 0.0);
        cS.assign(total, 0.0);
        cN.assign(total, 0.0);
        invD.assign(total, 0.0);
        rhs.assign(total, 0.0);
    }
};

// Assemble 5-point electric potential SPD system A_V * V = b_V
inline void assemble_electric_spd(
    const oracle::JouleElectroThermal2DProblem& prob,
    const std::vector<double>& sig,
    Padded5PtSPD& A) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double ax = prob.hy() / prob.hx();
    const double ay = prob.hx() / prob.hy();

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const std::size_t pid = A.offset + id;
            if (!prob.active[id]) {
                A.dC[pid] = 1.0;
                A.cW[pid] = 0.0; A.cE[pid] = 0.0;
                A.cS[pid] = 0.0; A.cN[pid] = 0.0;
                A.invD[pid] = 0.0;
                A.rhs[pid] = 0.0;
                continue;
            }
            const double sp = sig[id];
            double gw = 0.0, ge = 0.0, gs = 0.0, gn = 0.0, bdy = 0.0, diag = 0.0;
            if (i == 0) {
                const double gb = 2.0 * sp * ax;
                diag += gb; bdy += gb * prob.V_applied;
            } else if (prob.active[id - 1]) {
                gw = harmonic_mean(sp, sig[id - 1]) * ax;
                diag += gw;
            }
            if (i == nx - 1) {
                diag += 2.0 * sp * ax;
            } else if (prob.active[id + 1]) {
                ge = harmonic_mean(sp, sig[id + 1]) * ax;
                diag += ge;
            }
            if (j > 0 && prob.active[id - static_cast<std::size_t>(nx)]) {
                gs = harmonic_mean(sp, sig[id - static_cast<std::size_t>(nx)]) * ay;
                diag += gs;
            }
            if (j + 1 < ny && prob.active[id + static_cast<std::size_t>(nx)]) {
                gn = harmonic_mean(sp, sig[id + static_cast<std::size_t>(nx)]) * ay;
                diag += gn;
            }
            A.dC[pid] = diag;
            A.cW[pid] = -gw;
            A.cE[pid] = -ge;
            A.cS[pid] = -gs;
            A.cN[pid] = -gn;
            A.invD[pid] = 1.0 / diag;
            A.rhs[pid] = bdy;
        }
    }
}

// Assemble constant thermal stiffness part of A_T
inline void assemble_thermal_matrix_spd(
    const oracle::JouleElectroThermal2DProblem& prob,
    Padded5PtSPD& A,
    std::vector<double>& t_bdy_out) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double ax = prob.hy() / prob.hx();
    const double ay = prob.hx() / prob.hy();
    const double k_th = prob.k_thermal;
    t_bdy_out.assign(prob.n_cells(), 0.0);

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const std::size_t pid = A.offset + id;
            if (!prob.active[id]) {
                A.dC[pid] = 1.0;
                A.cW[pid] = 0.0; A.cE[pid] = 0.0;
                A.cS[pid] = 0.0; A.cN[pid] = 0.0;
                A.invD[pid] = 0.0;
                A.rhs[pid] = 0.0;
                continue;
            }
            double kw = 0.0, ke = 0.0, ks = 0.0, kn = 0.0, bdy = 0.0, diag = 0.0;
            if (i == 0) {
                const double kb = 2.0 * k_th * ax;
                diag += kb; bdy += kb * prob.T0;
            } else if (prob.active[id - 1]) {
                kw = k_th * ax; diag += kw;
            }
            if (i == nx - 1) {
                const double kb = 2.0 * k_th * ax;
                diag += kb; bdy += kb * prob.T0;
            } else if (prob.active[id + 1]) {
                ke = k_th * ax; diag += ke;
            }
            if (j > 0 && prob.active[id - static_cast<std::size_t>(nx)]) {
                ks = k_th * ay; diag += ks;
            }
            if (j + 1 < ny && prob.active[id + static_cast<std::size_t>(nx)]) {
                kn = k_th * ay; diag += kn;
            }
            A.dC[pid] = diag;
            A.cW[pid] = -kw;
            A.cE[pid] = -ke;
            A.cS[pid] = -ks;
            A.cN[pid] = -kn;
            A.invD[pid] = 1.0 / diag;
            t_bdy_out[id] = bdy;
        }
    }
}

// Compute exact face-consistent Joule dissipation and populate A_T.rhs
inline void update_thermal_rhs(
    const oracle::JouleElectroThermal2DProblem& prob,
    const std::vector<double>& sig,
    const Padded5PtSPD& A_V,
    const std::vector<double>& V_pad,
    const std::vector<double>& t_bdy,
    Padded5PtSPD& A_T) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double ax = prob.hy() / prob.hx();
    const std::size_t off = A_T.offset;

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const std::size_t pid = off + id;
            if (!prob.active[id]) {
                A_T.rhs[pid] = 0.0;
                continue;
            }
            const double Vp = V_pad[pid];
            const double sp = sig[id];
            double P = 0.0;
            if (i == 0) {
                const double dV = Vp - prob.V_applied;
                P += (2.0 * sp * ax) * dV * dV;
            } else if (prob.active[id - 1]) {
                const double dV = Vp - V_pad[pid - 1];
                P += 0.5 * (-A_V.cW[pid]) * dV * dV;
            }
            if (i == nx - 1) {
                P += (2.0 * sp * ax) * Vp * Vp;
            } else if (prob.active[id + 1]) {
                const double dV = Vp - V_pad[pid + 1];
                P += 0.5 * (-A_V.cE[pid]) * dV * dV;
            }
            if (j > 0 && prob.active[id - static_cast<std::size_t>(nx)]) {
                const double dV = Vp - V_pad[pid - static_cast<std::size_t>(nx)];
                P += 0.5 * (-A_V.cS[pid]) * dV * dV;
            }
            if (j + 1 < ny && prob.active[id + static_cast<std::size_t>(nx)]) {
                const double dV = Vp - V_pad[pid + static_cast<std::size_t>(nx)];
                P += 0.5 * (-A_V.cN[pid]) * dV * dV;
            }
            A_T.rhs[pid] = t_bdy[id] + P;
        }
    }
}

// Pure scalar single-threaded Conjugate Gradient baseline (unpreconditioned, no SIMD)
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("no-tree-vectorize")))
#endif
inline int cg_solve_scalar(
    const Padded5PtSPD& A,
    std::vector<double>& x,
    double rel_tol,
    int max_iters) {
    const std::size_t off = A.offset;
    const std::size_t end = off + A.N;
    const std::size_t nx = static_cast<std::size_t>(A.nx);

    std::vector<double> r(A.total, 0.0);
    std::vector<double> p(A.total, 0.0);
    std::vector<double> Ap(A.total, 0.0);

    double b_norm2 = 0.0;
    double rr = 0.0;
    for (std::size_t k = off; k < end; ++k) {
        const double ax_k = A.dC[k] * x[k] + A.cW[k] * x[k - 1] + A.cE[k] * x[k + 1] +
                            A.cS[k] * x[k - nx] + A.cN[k] * x[k + nx];
        const double rk = (A.invD[k] > 0.0) ? (A.rhs[k] - ax_k) : 0.0;
        r[k] = rk;
        p[k] = rk;
        rr += rk * rk;
        b_norm2 += A.rhs[k] * A.rhs[k];
    }
    const double tol2 = rel_tol * rel_tol * std::max(1.0e-30, b_norm2);
    if (rr <= tol2) return 0;

    int it = 0;
    for (it = 1; it <= max_iters; ++it) {
        double pAp = 0.0;
        for (std::size_t k = off; k < end; ++k) {
            const double v = A.dC[k] * p[k] + A.cW[k] * p[k - 1] + A.cE[k] * p[k + 1] +
                             A.cS[k] * p[k - nx] + A.cN[k] * p[k + nx];
            Ap[k] = v;
            pAp += p[k] * v;
        }
        if (pAp <= 1.0e-300) break;
        const double alpha = rr / pAp;
        double rr_new = 0.0;
        for (std::size_t k = off; k < end; ++k) {
            x[k] += alpha * p[k];
            const double rk = r[k] - alpha * Ap[k];
            r[k] = rk;
            rr_new += rk * rk;
        }
        if (rr_new <= tol2) break;
        const double beta = rr_new / rr;
        for (std::size_t k = off; k < end; ++k) {
            p[k] = r[k] + beta * p[k];
        }
        rr = rr_new;
    }
    return it;
}

#if defined(__AVX2__)
inline double hsum256_pd(__m256d v) noexcept {
    const __m128d lo = _mm256_castpd256_pd128(v);
    const __m128d hi = _mm256_extractf128_pd(v, 1);
    const __m128d s = _mm_add_pd(lo, hi);
    const __m128d shuf = _mm_unpackhi_pd(s, s);
    return _mm_cvtsd_f64(_mm_add_sd(s, shuf));
}
#endif

// AVX2+FMA Column-Tridiagonal Line-Preconditioned Conjugate Gradient
// Preconditioner M = block_diag(T_0, ..., T_{nx-1}), where T_i is the exact
// symmetric positive-definite tridiagonal matrix along column i (y-direction).
// Pre-factored once per Picard step via Thomas algorithm; each PCG iteration
// solves all nx columns simultaneously in 4-wide unit-stride AVX2+FMA.
inline int pcg_solve_avx2_omp(
    const Padded5PtSPD& A,
    std::vector<double>& x,
    double rel_tol,
    int max_iters) {
    const std::size_t off = A.offset;
    const std::size_t end = off + A.N;
    const std::size_t nx = static_cast<std::size_t>(A.nx);
    const int ny = A.ny;

    // Pre-factor tridiagonal columns (Thomas algorithm) once per linear solve
    std::vector<double> inv_b(A.total, 0.0);
    std::vector<double> cp(A.total, 0.0);
    const double* __restrict dC  = A.dC.data();
    const double* __restrict cW  = A.cW.data();
    const double* __restrict cE  = A.cE.data();
    const double* __restrict cS  = A.cS.data();
    const double* __restrict cN  = A.cN.data();
    const double* __restrict rhs = A.rhs.data();
    const double* __restrict invD = A.invD.data();
    double* __restrict ibp = inv_b.data();
    double* __restrict cpp = cp.data();

    for (std::size_t i = 0; i < nx; ++i) {
        const std::size_t k0 = off + i;
        const double inv0 = 1.0 / dC[k0];
        ibp[k0] = inv0;
        cpp[k0] = cN[k0] * inv0;
    }
    for (int j = 1; j < ny; ++j) {
        const std::size_t row = off + static_cast<std::size_t>(j) * nx;
        const std::size_t prev = row - nx;
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t k = row + i;
            const double denom = dC[k] - cS[k] * cpp[prev + i];
            const double inv_d = 1.0 / denom;
            ibp[k] = inv_d;
            cpp[k] = cN[k] * inv_d;
        }
    }

    std::vector<double> r(A.total, 0.0);
    std::vector<double> z(A.total, 0.0);
    std::vector<double> p(A.total, 0.0);
    std::vector<double> Ap(A.total, 0.0);

    double* __restrict xp  = x.data();
    double* __restrict rp  = r.data();
    double* __restrict zp  = z.data();
    double* __restrict pp  = p.data();
    double* __restrict App = Ap.data();

    // Unit-stride 4-wide AVX2+FMA batched Thomas solve: M * z = r, returning dot(r, z)
    auto apply_line_precond = [&]() {
        // Forward substitution (j = 0)
        {
            std::size_t i = 0;
#if defined(__AVX2__)
            for (; i + 4 <= nx; i += 4) {
                const std::size_t k = off + i;
                _mm256_storeu_pd(zp + k, _mm256_mul_pd(_mm256_loadu_pd(rp + k), _mm256_loadu_pd(ibp + k)));
            }
#endif
            for (; i < nx; ++i) {
                const std::size_t k = off + i;
                zp[k] = rp[k] * ibp[k];
            }
        }
        // Forward substitution (j = 1..ny-1)
        for (int j = 1; j < ny; ++j) {
            const std::size_t row = off + static_cast<std::size_t>(j) * nx;
            const std::size_t prev = row - nx;
            std::size_t i = 0;
#if defined(__AVX2__)
            for (; i + 4 <= nx; i += 4) {
                const std::size_t k = row + i;
                const __m256d num = _mm256_fnmadd_pd(
                    _mm256_loadu_pd(cS + k), _mm256_loadu_pd(zp + prev + i), _mm256_loadu_pd(rp + k));
                _mm256_storeu_pd(zp + k, _mm256_mul_pd(num, _mm256_loadu_pd(ibp + k)));
            }
#endif
            for (; i < nx; ++i) {
                const std::size_t k = row + i;
                zp[k] = (rp[k] - cS[k] * zp[prev + i]) * ibp[k];
            }
        }
        // Back substitution (j = ny-2..0) + fused dot(r, z)
        double rz_acc = 0.0;
        {
            const std::size_t last = off + static_cast<std::size_t>(ny - 1) * nx;
            std::size_t i = 0;
#if defined(__AVX2__)
            __m256d vrz = _mm256_setzero_pd();
            for (; i + 4 <= nx; i += 4) {
                vrz = _mm256_fmadd_pd(_mm256_loadu_pd(rp + last + i), _mm256_loadu_pd(zp + last + i), vrz);
            }
            rz_acc += hsum256_pd(vrz);
#endif
            for (; i < nx; ++i) {
                rz_acc += rp[last + i] * zp[last + i];
            }
        }
        for (int j = ny - 2; j >= 0; --j) {
            const std::size_t row = off + static_cast<std::size_t>(j) * nx;
            const std::size_t next = row + nx;
            std::size_t i = 0;
#if defined(__AVX2__)
            __m256d vrz = _mm256_setzero_pd();
            for (; i + 4 <= nx; i += 4) {
                const std::size_t k = row + i;
                const __m256d zk = _mm256_fnmadd_pd(
                    _mm256_loadu_pd(cpp + k), _mm256_loadu_pd(zp + next + i), _mm256_loadu_pd(zp + k));
                _mm256_storeu_pd(zp + k, zk);
                vrz = _mm256_fmadd_pd(_mm256_loadu_pd(rp + k), zk, vrz);
            }
            rz_acc += hsum256_pd(vrz);
#endif
            for (; i < nx; ++i) {
                const std::size_t k = row + i;
                const double zk = zp[k] - cpp[k] * zp[next + i];
                zp[k] = zk;
                rz_acc += rp[k] * zk;
            }
        }
        return rz_acc;
    };

    double b_norm2 = 0.0;
    double r_norm2 = 0.0;
    for (std::size_t k = off; k < end; ++k) {
        const double ax_k = dC[k] * xp[k] + cW[k] * xp[k - 1] + cE[k] * xp[k + 1] +
                            cS[k] * xp[k - nx] + cN[k] * xp[k + nx];
        const double rk = (invD[k] > 0.0) ? (rhs[k] - ax_k) : 0.0;
        rp[k] = rk;
        r_norm2 += rk * rk;
        b_norm2 += rhs[k] * rhs[k];
    }

    const double tol2 = rel_tol * rel_tol * std::max(1.0e-30, b_norm2);
    if (r_norm2 <= tol2) return 0;

    double rz = apply_line_precond();
    for (std::size_t k = off; k < end; ++k) {
        pp[k] = zp[k];
    }

    int iters_done = 0;
    for (int it = 1; it <= max_iters; ++it) {
        iters_done = it;
        double pAp = 0.0;

        // 1. SpMV + dot(p, Ap) with 4-wide AVX2+FMA
        {
            std::size_t k = off;
#if defined(__AVX2__)
            __m256d vdot = _mm256_setzero_pd();
            for (; k + 4 <= end; k += 4) {
                const __m256d pk = _mm256_loadu_pd(pp + k);
                __m256d acc = _mm256_mul_pd(_mm256_loadu_pd(dC + k), pk);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(cW + k), _mm256_loadu_pd(pp + k - 1), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(cE + k), _mm256_loadu_pd(pp + k + 1), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(cS + k), _mm256_loadu_pd(pp + k - nx), acc);
                acc = _mm256_fmadd_pd(_mm256_loadu_pd(cN + k), _mm256_loadu_pd(pp + k + nx), acc);
                _mm256_storeu_pd(App + k, acc);
                vdot = _mm256_fmadd_pd(pk, acc, vdot);
            }
            pAp += hsum256_pd(vdot);
#endif
            for (; k < end; ++k) {
                const double v = dC[k] * pp[k] + cW[k] * pp[k - 1] + cE[k] * pp[k + 1] +
                                 cS[k] * pp[k - nx] + cN[k] * pp[k + nx];
                App[k] = v;
                pAp += pp[k] * v;
            }
        }

        if (pAp <= 1.0e-300) break;
        const double alpha = rz / pAp;

        // 2. Fused x += alpha*p, r -= alpha*Ap, rr_new = dot(r, r)
        double rr_new = 0.0;
        {
            std::size_t k = off;
#if defined(__AVX2__)
            const __m256d va = _mm256_set1_pd(alpha);
            const __m256d vna = _mm256_set1_pd(-alpha);
            __m256d vrr = _mm256_setzero_pd();
            for (; k + 4 <= end; k += 4) {
                _mm256_storeu_pd(xp + k, _mm256_fmadd_pd(va, _mm256_loadu_pd(pp + k), _mm256_loadu_pd(xp + k)));
                const __m256d rk = _mm256_fmadd_pd(vna, _mm256_loadu_pd(App + k), _mm256_loadu_pd(rp + k));
                _mm256_storeu_pd(rp + k, rk);
                vrr = _mm256_fmadd_pd(rk, rk, vrr);
            }
            rr_new += hsum256_pd(vrr);
#endif
            for (; k < end; ++k) {
                xp[k] += alpha * pp[k];
                const double rk = rp[k] - alpha * App[k];
                rp[k] = rk;
                rr_new += rk * rk;
            }
        }

        if (rr_new <= tol2) break;

        // 3. Apply exact column-tridiagonal line preconditioner & compute rz_new
        const double rz_new = apply_line_precond();
        const double beta = rz_new / rz;

        // 4. p = z + beta * p
        {
            std::size_t k = off;
#if defined(__AVX2__)
            const __m256d vb = _mm256_set1_pd(beta);
            for (; k + 4 <= end; k += 4) {
                _mm256_storeu_pd(pp + k, _mm256_fmadd_pd(vb, _mm256_loadu_pd(pp + k), _mm256_loadu_pd(zp + k)));
            }
#endif
            for (; k < end; ++k) {
                pp[k] = zp[k] + beta * pp[k];
            }
        }
        rz = rz_new;
    }

    return iters_done;
}

} // namespace detail_v26

// ============================================================================
// v0 Scalar Baseline: Coupled Picard + Scalar Unpreconditioned CG
// ============================================================================
inline JouleElectroThermal2DStats solve_v26_joule_scalar(
    const oracle::JouleElectroThermal2DProblem& prob,
    std::vector<double>& V,
    std::vector<double>& T,
    double tol = 1.0e-12,
    int max_picard = 40,
    int max_inner_iters = 6000) {
    const auto t0 = std::chrono::steady_clock::now();
    JouleElectroThermal2DStats st;
    st.nx = prob.nx;
    st.ny = prob.ny;

    const std::size_t N = prob.n_cells();
    detail_v26::Padded5PtSPD A_V, A_T;
    A_V.init(prob.nx, prob.ny);
    A_T.init(prob.nx, prob.ny);

    std::vector<double> t_bdy;
    detail_v26::assemble_thermal_matrix_spd(prob, A_T, t_bdy);

    std::vector<double> V_pad(A_V.total, 0.0);
    std::vector<double> T_pad(A_T.total, 0.0);
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            if (prob.active[id]) {
                V_pad[A_V.offset + id] =
                    prob.V_applied * (1.0 - (static_cast<double>(i) + 0.5) / static_cast<double>(prob.nx));
                T_pad[A_T.offset + id] = prob.T0;
            }
        }
    }

    V.assign(N, 0.0);
    T.assign(N, 0.0);
    std::vector<double> sig(N, 0.0);

    for (int pic = 1; pic <= max_picard; ++pic) {
        st.picard_iters = pic;
        for (std::size_t k = 0; k < N; ++k) {
            sig[k] = prob.active[k] ? prob.sigma_of_T(T_pad[A_T.offset + k]) : 0.0;
        }
        detail_v26::assemble_electric_spd(prob, sig, A_V);
        st.total_v_iters += detail_v26::cg_solve_scalar(A_V, V_pad, 1.0e-14, max_inner_iters);

        detail_v26::update_thermal_rhs(prob, sig, A_V, V_pad, t_bdy, A_T);
        st.total_t_iters += detail_v26::cg_solve_scalar(A_T, T_pad, 1.0e-14, max_inner_iters);

        for (std::size_t k = 0; k < N; ++k) {
            V[k] = V_pad[A_V.offset + k];
            T[k] = T_pad[A_T.offset + k];
        }

        double cres = 0.0, hres = 0.0, I_in = 0.0, P_tot = 0.0, ebal = 0.0;
        detail_v26::compute_coupled_residuals(prob, V, T, cres, hres, I_in, P_tot, ebal);
        st.final_current_res = cres;
        st.final_heat_res = hres;
        st.current_in_A = I_in;
        st.P_joule_W = P_tot;
        if (cres < tol * 0.1 && hres < tol && ebal < tol) {
            st.converged = true;
            break;
        }
    }

    double Tmax = prob.T0;
    for (std::size_t k = 0; k < N; ++k) {
        if (prob.active[k]) Tmax = std::max(Tmax, T[k]);
    }
    st.T_max_C = Tmax;
    st.dT_max_K = Tmax - prob.T0;

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

// ============================================================================
// v26 AVX2+FMA+OpenMP Coupled Electro-Thermal Jacobi-PCG Solver
// ============================================================================
inline JouleElectroThermal2DStats solve_v26_joule_avx2_omp(
    const oracle::JouleElectroThermal2DProblem& prob,
    std::vector<double>& V,
    std::vector<double>& T,
    double tol = 1.0e-12,
    int max_picard = 40,
    int max_inner_iters = 6000) {
    const auto t0 = std::chrono::steady_clock::now();
    JouleElectroThermal2DStats st;
    st.nx = prob.nx;
    st.ny = prob.ny;

    const std::size_t N = prob.n_cells();
    detail_v26::Padded5PtSPD A_V, A_T;
    A_V.init(prob.nx, prob.ny);
    A_T.init(prob.nx, prob.ny);

    std::vector<double> t_bdy;
    detail_v26::assemble_thermal_matrix_spd(prob, A_T, t_bdy);

    std::vector<double> V_pad(A_V.total, 0.0);
    std::vector<double> T_pad(A_T.total, 0.0);
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            if (prob.active[id]) {
                V_pad[A_V.offset + id] =
                    prob.V_applied * (1.0 - (static_cast<double>(i) + 0.5) / static_cast<double>(prob.nx));
                T_pad[A_T.offset + id] = prob.T0;
            }
        }
    }

    V.assign(N, 0.0);
    T.assign(N, 0.0);
    std::vector<double> sig(N, 0.0);

    double prev_nl_res = 1.0;
    for (int pic = 1; pic <= max_picard; ++pic) {
        st.picard_iters = pic;
        for (std::size_t k = 0; k < N; ++k) {
            sig[k] = prob.active[k] ? prob.sigma_of_T(T_pad[A_T.offset + k]) : 0.0;
        }
        // Eisenstat-Walker forcing term: ramp linear tolerance down as Picard converges
        const double inner_tol = (pic == 1)
            ? 1.0e-5
            : std::clamp(0.001 * prev_nl_res, 1.0e-14, 1.0e-5);

        detail_v26::assemble_electric_spd(prob, sig, A_V);
        st.total_v_iters += detail_v26::pcg_solve_avx2_omp(A_V, V_pad, inner_tol, max_inner_iters);

        detail_v26::update_thermal_rhs(prob, sig, A_V, V_pad, t_bdy, A_T);
        st.total_t_iters += detail_v26::pcg_solve_avx2_omp(A_T, T_pad, inner_tol, max_inner_iters);

        for (std::size_t k = 0; k < N; ++k) {
            V[k] = V_pad[A_V.offset + k];
            T[k] = T_pad[A_T.offset + k];
        }

        double cres = 0.0, hres = 0.0, I_in = 0.0, P_tot = 0.0, ebal = 0.0;
        detail_v26::compute_coupled_residuals(prob, V, T, cres, hres, I_in, P_tot, ebal);
        st.final_current_res = cres;
        st.final_heat_res = hres;
        st.current_in_A = I_in;
        st.P_joule_W = P_tot;
        prev_nl_res = std::max({cres, hres, ebal});
        if (cres < tol * 0.1 && hres < tol && ebal < tol) {
            st.converged = true;
            break;
        }
    }

    double Tmax = prob.T0;
    for (std::size_t k = 0; k < N; ++k) {
        if (prob.active[k]) Tmax = std::max(Tmax, T[k]);
    }
    st.T_max_C = Tmax;
    st.dT_max_K = Tmax - prob.T0;

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

// Helper: calibrate V_applied on a busbar problem so steady-state current matches target_current_A
inline double calibrate_v26_voltage_for_current(
    oracle::JouleElectroThermal2DProblem& prob,
    double target_current_A,
    std::vector<double>& V,
    std::vector<double>& T) {
    for (int iter = 0; iter < 8; ++iter) {
        const auto st = solve_v26_joule_avx2_omp(prob, V, T, 1.0e-12, 30, 6000);
        if (st.current_in_A <= 0.0) break;
        const double rel_err = std::abs(st.current_in_A - target_current_A) / target_current_A;
        if (rel_err < 1.0e-6) break;
        prob.V_applied *= (target_current_A / st.current_in_A);
    }
    return prob.V_applied;
}

} // namespace northstar::solvers
