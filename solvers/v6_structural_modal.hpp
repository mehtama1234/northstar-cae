#pragma once

#include "../oracle/cfd_modal_oracle.hpp"
#include "v3_adjoint_topo_opt.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

namespace modal_detail {

// Assemble symmetric consistent/lumped Q4 mass matrix in CSR format matching ElasticityCSR sparsity
struct MassCSR {
    int ndof = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> val;

    void init_from_k(const detail::ElasticityCSR& K) {
        ndof = K.ndof;
        row_ptr = K.row_ptr;
        col_idx = K.col_idx;
        val.assign(col_idx.size(), 0.0);
    }

    void assemble(
        const oracle::ModalProblem& prob,
        const std::vector<double>& rho,
        const std::array<std::array<double, 8>, 8>& ME) {
        std::fill(val.begin(), val.end(), 0.0);
        const auto& ep = prob.elast;

        for (int ey = 0; ey < ep.nely; ++ey) {
            for (int ex = 0; ex < ep.nelx; ++ex) {
                const double re = rho[static_cast<std::size_t>(ep.elem_id(ex, ey))];
                const double me = oracle::modal_elem_mass_factor(re, prob.rho_mass, prob.mass_min, ep.penal);
                const auto dofs = ep.elem_dofs(ex, ey);
                for (int a = 0; a < 8; ++a) {
                    const int ra = dofs[a];
                    const int r_begin = row_ptr[static_cast<std::size_t>(ra)];
                    const int r_end = row_ptr[static_cast<std::size_t>(ra + 1)];
                    for (int b = 0; b < 8; ++b) {
                        const int cb = dofs[b];
                        for (int p = r_begin; p < r_end; ++p) {
                            if (col_idx[static_cast<std::size_t>(p)] == cb) {
                                val[static_cast<std::size_t>(p)] += me * ME[a][b];
                                break;
                            }
                        }
                    }
                }
            }
        }

        // Zero fixed DOF rows & columns (modes have 0 on fixed DOFs)
        for (int r = 0; r < ndof; ++r) {
            const int r_begin = row_ptr[static_cast<std::size_t>(r)];
            const int r_end = row_ptr[static_cast<std::size_t>(r + 1)];
            if (ep.fixed_dof[static_cast<std::size_t>(r)] != 0) {
                for (int p = r_begin; p < r_end; ++p) val[static_cast<std::size_t>(p)] = 0.0;
            } else {
                for (int p = r_begin; p < r_end; ++p) {
                    const int c = col_idx[static_cast<std::size_t>(p)];
                    if (ep.fixed_dof[static_cast<std::size_t>(c)] != 0) {
                        val[static_cast<std::size_t>(p)] = 0.0;
                    }
                }
            }
        }
    }

    void spmv(const std::vector<double>& x, std::vector<double>& y) const {
        y.resize(static_cast<std::size_t>(ndof));
        #pragma omp parallel for schedule(static) if (ndof >= 1024)
        for (int r = 0; r < ndof; ++r) {
            const int r_begin = row_ptr[static_cast<std::size_t>(r)];
            const int r_end = row_ptr[static_cast<std::size_t>(r + 1)];
            double s = 0.0;
            for (int p = r_begin; p < r_end; ++p) {
                s += val[static_cast<std::size_t>(p)] *
                     x[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(p)])];
            }
            y[static_cast<std::size_t>(r)] = s;
        }
    }
};

// Solve K * u = rhs_in using SSOR-PCG (reusing detail::ElasticityCSR)
inline int solve_k_rhs_pcg(
    const detail::ElasticityCSR& K,
    const std::vector<uint8_t>& fixed_dof,
    const std::vector<double>& rhs_in,
    std::vector<double>& u,
    double rel_tol = 1e-13,
    int max_iters = 6000) {
    const std::size_t n = static_cast<std::size_t>(K.ndof);
    if (u.size() != n) u.assign(n, 0.0);

    std::vector<double> rhs(n, 0.0);
    double rhs_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (fixed_dof[i] != 0) {
            u[i] = 0.0;
            rhs[i] = 0.0;
        } else {
            rhs[i] = rhs_in[i];
            rhs_inf = std::max(rhs_inf, std::abs(rhs[i]));
        }
    }
    const double abs_tol = std::max(rel_tol * rhs_inf, 1e-15);

    std::vector<double> Ku(n, 0.0), r(n, 0.0), z(n, 0.0), p(n, 0.0), Ap(n, 0.0);
    K.spmv(u, Ku);
    double r_inf = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        r[i] = (fixed_dof[i] != 0) ? 0.0 : (rhs[i] - Ku[i]);
        r_inf = std::max(r_inf, std::abs(r[i]));
    }
    if (r_inf < abs_tol) return 0;

    K.apply_ssor(r, z);
    for (std::size_t i = 0; i < n; ++i) {
        if (fixed_dof[i] != 0) z[i] = 0.0;
    }
    p = z;
    double rz = 0.0;
    for (std::size_t i = 0; i < n; ++i) rz += r[i] * z[i];

    int it = 0;
    for (it = 1; it <= max_iters; ++it) {
        K.spmv(p, Ap);
        double pAp = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (fixed_dof[i] != 0) Ap[i] = 0.0;
            pAp += p[i] * Ap[i];
        }
        if (pAp <= 1e-30) break;

        const double alpha = rz / pAp;
        r_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            u[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            r_inf = std::max(r_inf, std::abs(r[i]));
        }
        if (r_inf < abs_tol) break;

        K.apply_ssor(r, z);
        double rz_new = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (fixed_dof[i] != 0) z[i] = 0.0;
            rz_new += r[i] * z[i];
        }
        const double beta = rz_new / std::max(rz, 1e-30);
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        rz = rz_new;
    }
    return it;
}

// Dense Jacobi symmetric eigensolver: A * Q = Q * diag(evals)
inline void jacobi_symmetric_eigen(
    std::vector<std::vector<double>> A,
    std::vector<double>& evals,
    std::vector<std::vector<double>>& Q) {
    const std::size_t n = A.size();
    Q.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) Q[i][i] = 1.0;

    for (int sweep = 0; sweep < 100; ++sweep) {
        double max_off = 0.0;
        std::size_t p = 0, q = 1;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                const double v = std::abs(A[i][j]);
                if (v > max_off) {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-15) break;

        const double app = A[p][p];
        const double aqq = A[q][q];
        const double apq = A[p][q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0)
                             ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                             : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = 0.0;
        A[q][p] = 0.0;

        for (std::size_t k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            const double akp = A[k][p];
            const double akq = A[k][q];
            A[k][p] = A[p][k] = c * akp - s * akq;
            A[k][q] = A[q][k] = s * akp + c * akq;
        }
        for (std::size_t k = 0; k < n; ++k) {
            const double qkp = Q[k][p];
            const double qkq = Q[k][q];
            Q[k][p] = c * qkp - s * qkq;
            Q[k][q] = s * qkp + c * qkq;
        }
    }

    evals.resize(n);
    for (std::size_t i = 0; i < n; ++i) evals[i] = A[i][i];

    // Sort eigenvalues & eigenvectors ascending
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return evals[a] < evals[b];
    });
    std::vector<double> evals_s(n);
    std::vector<std::vector<double>> Q_s(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        evals_s[j] = evals[order[j]];
        for (std::size_t i = 0; i < n; ++i) {
            Q_s[i][j] = Q[i][order[j]];
        }
    }
    evals = std::move(evals_s);
    Q = std::move(Q_s);
}

// Solve small dense generalized SPD eigenproblem: K_sub * Z = M_sub * Z * diag(evals)
inline bool solve_small_gen_eigen(
    const std::vector<std::vector<double>>& K_sub,
    const std::vector<std::vector<double>>& M_sub,
    std::vector<double>& evals,
    std::vector<std::vector<double>>& Z) {
    const std::size_t q = K_sub.size();
    // Cholesky M_sub = L * L^T
    std::vector<std::vector<double>> L(q, std::vector<double>(q, 0.0));
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double s = M_sub[i][j];
            for (std::size_t k = 0; k < j; ++k) s -= L[i][k] * L[j][k];
            if (i == j) {
                if (s <= 1e-24) return false;
                L[i][i] = std::sqrt(s);
            } else {
                L[i][j] = s / L[j][j];
            }
        }
    }

    // Invert lower triangular L -> Linv
    std::vector<std::vector<double>> Linv(q, std::vector<double>(q, 0.0));
    for (std::size_t i = 0; i < q; ++i) {
        Linv[i][i] = 1.0 / L[i][i];
        for (std::size_t j = 0; j < i; ++j) {
            double s = 0.0;
            for (std::size_t k = j; k < i; ++k) s += L[i][k] * Linv[k][j];
            Linv[i][j] = -s / L[i][i];
        }
    }

    // Form C = Linv * K_sub * Linv^T
    std::vector<std::vector<double>> tmp(q, std::vector<double>(q, 0.0));
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j < q; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k <= i; ++k) s += Linv[i][k] * K_sub[k][j];
            tmp[i][j] = s;
        }
    }
    std::vector<std::vector<double>> C(q, std::vector<double>(q, 0.0));
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j < q; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k <= j; ++k) s += tmp[i][k] * Linv[j][k];
            C[i][j] = s;
        }
    }
    // Symmetrize C
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = i + 1; j < q; ++j) {
            const double avg = 0.5 * (C[i][j] + C[j][i]);
            C[i][j] = C[j][i] = avg;
        }
    }

    std::vector<std::vector<double>> Q;
    jacobi_symmetric_eigen(std::move(C), evals, Q);

    // Z = Linv^T * Q
    Z.assign(q, std::vector<double>(q, 0.0));
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = 0; j < q; ++j) {
            double s = 0.0;
            for (std::size_t k = i; k < q; ++k) s += Linv[k][i] * Q[k][j];
            Z[i][j] = s;
        }
    }
    return true;
}

} // namespace modal_detail

struct ModalSolveResult {
    int nelx = 0;
    int nely = 0;
    int ndof = 0;
    int num_modes = 0;
    int subspace_iters = 0;
    int total_pcg_iters = 0;
    double elapsed_ms = 0.0;

    std::vector<double> eigenvalues;         // lambda_k = omega_k^2
    std::vector<double> angular_frequencies; // omega_k = sqrt(lambda_k)
    std::vector<std::vector<double>> modes;  // M-orthonormal mode shapes phi_k

    oracle::ModalVerificationResult oracle_check{};
};

// Cantilever beam clamped on left edge (ix = 0: u_x = u_y = 0)
[[nodiscard]] inline oracle::ModalProblem make_cantilever_modal(
    int nelx,
    int nely,
    double vol_frac = 0.5,
    bool lumped_mass = false) {
    oracle::ModalProblem mp{};
    mp.elast.nelx = nelx;
    mp.elast.nely = nely;
    mp.elast.E0 = 1.0;
    mp.elast.Emin = 1e-9;
    mp.elast.nu = 0.3;
    mp.elast.penal = 3.0;
    mp.elast.vol_frac = vol_frac;
    const int nd = mp.elast.ndof();
    mp.elast.f.assign(static_cast<std::size_t>(nd), 0.0);
    mp.elast.fixed_dof.assign(static_cast<std::size_t>(nd), 0);
    for (int iy = 0; iy <= nely; ++iy) {
        const int nid = mp.elast.node_id(0, iy);
        mp.elast.fixed_dof[static_cast<std::size_t>(2 * nid)] = 1;
        mp.elast.fixed_dof[static_cast<std::size_t>(2 * nid + 1)] = 1;
    }
    mp.rho_mass = 1.0;
    mp.mass_min = 1e-6;
    mp.lumped_mass = lumped_mass;
    return mp;
}

// Subspace Iteration (Bathe) + SSOR-PCG extracting lowest `num_modes` eigenpairs (lambda_k, phi_k)
inline ModalSolveResult solve_v6_structural_modal(
    const oracle::ModalProblem& prob,
    const std::vector<double>& rho,
    int num_modes = 3,
    double eigen_tol = 1e-10,
    int max_subspace_iters = 40) {
    const auto t0 = std::chrono::steady_clock::now();

    const auto& ep = prob.elast;
    const std::size_t ndof = static_cast<std::size_t>(ep.ndof());
    const auto KE = oracle::q4_unit_stiffness(ep.nu);
    const auto ME = oracle::q4_unit_mass(prob.lumped_mass);

    detail::ElasticityCSR K;
    K.build_pattern(ep);
    K.assemble(ep, rho, KE);

    modal_detail::MassCSR M;
    M.init_from_k(K);
    M.assemble(prob, rho, ME);

    int free_dofs = 0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (ep.fixed_dof[i] == 0) ++free_dofs;
    }
    const int p = std::min(num_modes, free_dofs);
    const int q = std::min(free_dofs, std::max(p + 5, 2 * p + 2));

    // Deterministic smooth initial subspace vectors spanning bending & axial modes
    constexpr double pi = 3.14159265358979323846;
    std::vector<std::vector<double>> X(static_cast<std::size_t>(q), std::vector<double>(ndof, 0.0));
    for (int col = 0; col < q; ++col) {
        const int kx = (col / 2) + 1;
        const int comp_bias = col & 1;
        for (int iy = 0; iy <= ep.nely; ++iy) {
            const double y = static_cast<double>(iy) / static_cast<double>(ep.nely);
            for (int ix = 0; ix <= ep.nelx; ++ix) {
                const double x = static_cast<double>(ix) / static_cast<double>(ep.nelx);
                const int nid = ep.node_id(ix, iy);
                const std::size_t dx_i = static_cast<std::size_t>(2 * nid);
                const std::size_t dy_i = static_cast<std::size_t>(2 * nid + 1);
                const double sx = std::sin(pi * (static_cast<double>(kx) - 0.5) * x + 0.17 * static_cast<double>(col + 1));
                const double cy = std::cos(pi * static_cast<double>(col % 3) * y + 0.11 * static_cast<double>(col));
                if (ep.fixed_dof[dx_i] == 0) {
                    X[static_cast<std::size_t>(col)][dx_i] = (comp_bias == 0 ? 0.35 : 1.0) * sx * cy;
                }
                if (ep.fixed_dof[dy_i] == 0) {
                    X[static_cast<std::size_t>(col)][dy_i] = (comp_bias == 0 ? 1.0 : 0.35) * sx * cy;
                }
            }
        }
    }

    // M-orthonormalize initial subspace via Modified Gram-Schmidt
    std::vector<double> tmp_m(ndof, 0.0);
    for (int j = 0; j < q; ++j) {
        for (int i = 0; i < j; ++i) {
            M.spmv(X[static_cast<std::size_t>(i)], tmp_m);
            double dot = 0.0;
            for (std::size_t d = 0; d < ndof; ++d) {
                dot += X[static_cast<std::size_t>(j)][d] * tmp_m[d];
            }
            for (std::size_t d = 0; d < ndof; ++d) {
                X[static_cast<std::size_t>(j)][d] -= dot * X[static_cast<std::size_t>(i)][d];
            }
        }
        M.spmv(X[static_cast<std::size_t>(j)], tmp_m);
        double norm2 = 0.0;
        for (std::size_t d = 0; d < ndof; ++d) {
            norm2 += X[static_cast<std::size_t>(j)][d] * tmp_m[d];
        }
        const double inv_n = 1.0 / std::sqrt(std::max(norm2, 1e-30));
        for (std::size_t d = 0; d < ndof; ++d) X[static_cast<std::size_t>(j)][d] *= inv_n;
    }

    std::vector<std::vector<double>> B(static_cast<std::size_t>(q), std::vector<double>(ndof, 0.0));
    std::vector<std::vector<double>> Y(static_cast<std::size_t>(q), std::vector<double>(ndof, 0.0));
    std::vector<std::vector<double>> MY(static_cast<std::size_t>(q), std::vector<double>(ndof, 0.0));
    std::vector<double> evals(static_cast<std::size_t>(q), 1.0);
    std::vector<std::vector<double>> Z;

    int sub_it = 0;
    int total_pcg = 0;
    std::vector<double> Kphi(ndof, 0.0), Mphi(ndof, 0.0);

    for (sub_it = 1; sub_it <= max_subspace_iters; ++sub_it) {
        // 1. Inverse iteration step: solve K * Y_j = M * X_j
        for (int j = 0; j < q; ++j) {
            const std::size_t ju = static_cast<std::size_t>(j);
            M.spmv(X[ju], B[ju]);
            if (sub_it > 1 && evals[ju] > 1e-12) {
                const double inv_lam = 1.0 / evals[ju];
                for (std::size_t d = 0; d < ndof; ++d) Y[ju][d] = X[ju][d] * inv_lam;
            } else {
                std::fill(Y[ju].begin(), Y[ju].end(), 0.0);
            }
            total_pcg += modal_detail::solve_k_rhs_pcg(K, ep.fixed_dof, B[ju], Y[ju], 1e-13, 6000);
            M.spmv(Y[ju], MY[ju]);
        }

        // 2. Rayleigh-Ritz projection onto subspace Y
        std::vector<std::vector<double>> K_sub(static_cast<std::size_t>(q), std::vector<double>(static_cast<std::size_t>(q), 0.0));
        std::vector<std::vector<double>> M_sub(static_cast<std::size_t>(q), std::vector<double>(static_cast<std::size_t>(q), 0.0));
        for (int i = 0; i < q; ++i) {
            for (int j = i; j < q; ++j) {
                double ks = 0.0;
                double ms = 0.0;
                const auto& Yi = Y[static_cast<std::size_t>(i)];
                const auto& Bj = B[static_cast<std::size_t>(j)];
                const auto& MYj = MY[static_cast<std::size_t>(j)];
                for (std::size_t d = 0; d < ndof; ++d) {
                    ks += Yi[d] * Bj[d];
                    ms += Yi[d] * MYj[d];
                }
                K_sub[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = ks;
                K_sub[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = ks;
                M_sub[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = ms;
                M_sub[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = ms;
            }
        }

        if (!modal_detail::solve_small_gen_eigen(K_sub, M_sub, evals, Z)) {
            break;
        }

        // 3. Update Ritz vectors X_new = Y * Z (M-orthonormal)
        for (int k = 0; k < q; ++k) {
            const std::size_t ku = static_cast<std::size_t>(k);
            std::fill(X[ku].begin(), X[ku].end(), 0.0);
            for (int j = 0; j < q; ++j) {
                const double zjk = Z[static_cast<std::size_t>(j)][ku];
                const auto& Yj = Y[static_cast<std::size_t>(j)];
                for (std::size_t d = 0; d < ndof; ++d) {
                    X[ku][d] += zjk * Yj[d];
                }
            }
            for (std::size_t d = 0; d < ndof; ++d) {
                if (ep.fixed_dof[d] != 0) X[ku][d] = 0.0;
            }
        }

        // 4. Check exact eigenresidual on the lowest `p` modes
        double max_rel_res = 0.0;
        for (int k = 0; k < p; ++k) {
            const std::size_t ku = static_cast<std::size_t>(k);
            K.spmv(X[ku], Kphi);
            M.spmv(X[ku], Mphi);
            double diff_inf = 0.0;
            double kphi_inf = 0.0;
            for (std::size_t d = 0; d < ndof; ++d) {
                if (ep.fixed_dof[d] == 0) {
                    diff_inf = std::max(diff_inf, std::abs(Kphi[d] - evals[ku] * Mphi[d]));
                    kphi_inf = std::max(kphi_inf, std::abs(Kphi[d]));
                }
            }
            max_rel_res = std::max(max_rel_res, diff_inf / std::max(kphi_inf, 1e-30));
        }

        if (max_rel_res < eigen_tol) {
            break;
        }
    }

    const auto t1 = std::chrono::steady_clock::now();

    ModalSolveResult res{};
    res.nelx = ep.nelx;
    res.nely = ep.nely;
    res.ndof = ep.ndof();
    res.num_modes = p;
    res.subspace_iters = sub_it;
    res.total_pcg_iters = total_pcg;
    res.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    res.eigenvalues.resize(static_cast<std::size_t>(p));
    res.angular_frequencies.resize(static_cast<std::size_t>(p));
    res.modes.resize(static_cast<std::size_t>(p));
    for (int k = 0; k < p; ++k) {
        const std::size_t ku = static_cast<std::size_t>(k);
        res.eigenvalues[ku] = evals[ku];
        res.angular_frequencies[ku] = std::sqrt(std::max(0.0, evals[ku]));
        res.modes[ku] = X[ku];
    }

    res.oracle_check = oracle::verify_structural_modal(prob, rho, res.eigenvalues, res.modes);
    return res;
}

} // namespace northstar::solvers
