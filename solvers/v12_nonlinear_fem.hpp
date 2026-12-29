#pragma once

#include "../oracle/cae_v4_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

namespace northstar::solvers {

struct NonlinearFemSolveStats {
    double elapsed_ms = 0.0;
    int load_steps = 0;
    int total_newton_iters = 0;
    double final_residual_inf = 0.0;
    std::vector<double> final_step_residuals;
};

namespace detail_nlfem {

// Dense linear solve A * x = b with partial pivoting (n <= ~500)
inline bool solve_dense_lu(
    int n,
    std::vector<double>& A,
    std::vector<double>& b,
    std::vector<double>& x) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    const std::size_t sn = static_cast<std::size_t>(n);

    for (int k = 0; k < n; ++k) {
        int piv = k;
        double max_val = std::abs(A[static_cast<std::size_t>(k) * sn + static_cast<std::size_t>(k)]);
        for (int i = k + 1; i < n; ++i) {
            const double v = std::abs(A[static_cast<std::size_t>(i) * sn + static_cast<std::size_t>(k)]);
            if (v > max_val) {
                max_val = v;
                piv = i;
            }
        }
        if (max_val < 1e-24 || !std::isfinite(max_val)) {
            return false;
        }
        if (piv != k) {
            for (int j = k; j < n; ++j) {
                std::swap(
                    A[static_cast<std::size_t>(k) * sn + static_cast<std::size_t>(j)],
                    A[static_cast<std::size_t>(piv) * sn + static_cast<std::size_t>(j)]);
            }
            std::swap(b[static_cast<std::size_t>(k)], b[static_cast<std::size_t>(piv)]);
        }

        const double diag = A[static_cast<std::size_t>(k) * sn + static_cast<std::size_t>(k)];
        const double inv_diag = 1.0 / diag;
        for (int i = k + 1; i < n; ++i) {
            const double factor = A[static_cast<std::size_t>(i) * sn + static_cast<std::size_t>(k)] * inv_diag;
            if (factor == 0.0) continue;
            A[static_cast<std::size_t>(i) * sn + static_cast<std::size_t>(k)] = 0.0;
            const std::size_t row_i = static_cast<std::size_t>(i) * sn;
            const std::size_t row_k = static_cast<std::size_t>(k) * sn;
            for (int j = k + 1; j < n; ++j) {
                A[row_i + static_cast<std::size_t>(j)] -= factor * A[row_k + static_cast<std::size_t>(j)];
            }
            b[static_cast<std::size_t>(i)] -= factor * b[static_cast<std::size_t>(k)];
        }
    }

    for (int i = n - 1; i >= 0; --i) {
        double sum = b[static_cast<std::size_t>(i)];
        const std::size_t row_i = static_cast<std::size_t>(i) * sn;
        for (int j = i + 1; j < n; ++j) {
            sum -= A[row_i + static_cast<std::size_t>(j)] * x[static_cast<std::size_t>(j)];
        }
        x[static_cast<std::size_t>(i)] = sum / A[row_i + static_cast<std::size_t>(i)];
    }
    return true;
}

// Assemble exact Total Lagrangian internal force f_int(u) and consistent tangent K_T(u)
// on the free DOFs (mapped via dof_to_free).
inline void assemble_stvk_tangent_and_force(
    const oracle::NonlinearFemProblem& prob,
    const std::vector<double>& u,
    const std::vector<int>& dof_to_free,
    int n_free,
    std::vector<double>& f_int,
    std::vector<double>& K_ff) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    const std::size_t nf = static_cast<std::size_t>(n_free);
    f_int.assign(ndof, 0.0);
    K_ff.assign(nf * nf, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double inv_dx2 = 2.0 / dx;
    const double inv_dy2 = 2.0 / dy;
    const double dV = 0.25 * dx * dy * prob.thickness;
    const double lam = prob.lambda();
    const double mu = prob.mu();

    const double D00 = lam + 2.0 * mu;
    const double D01 = lam;
    const double D22 = mu;

    constexpr double kGp = 0.57735026918962576451;
    constexpr double gp_coords[2] = {-kGp, kGp};
    constexpr double xi_n[4] = {-1.0, 1.0, 1.0, -1.0};
    constexpr double eta_n[4] = {-1.0, -1.0, 1.0, 1.0};

    for (int ey = 0; ey < prob.nely; ++ey) {
        for (int ex = 0; ex < prob.nelx; ++ex) {
            const int nodes[4] = {
                prob.node_id(ex, ey),
                prob.node_id(ex + 1, ey),
                prob.node_id(ex + 1, ey + 1),
                prob.node_id(ex, ey + 1)
            };

            int edofs[8];
            double ux[4], uy[4];
            for (int a = 0; a < 4; ++a) {
                edofs[2 * a] = 2 * nodes[a];
                edofs[2 * a + 1] = 2 * nodes[a] + 1;
                ux[a] = u[static_cast<std::size_t>(edofs[2 * a])];
                uy[a] = u[static_cast<std::size_t>(edofs[2 * a + 1])];
            }

            double fe[8] = {0.0};
            double ke[8][8] = {{0.0}};

            for (int gy = 0; gy < 2; ++gy) {
                const double eta = gp_coords[gy];
                for (int gx = 0; gx < 2; ++gx) {
                    const double xi = gp_coords[gx];

                    double dNdX[4], dNdY[4];
                    double H00 = 0.0, H01 = 0.0, H10 = 0.0, H11 = 0.0;
                    for (int a = 0; a < 4; ++a) {
                        dNdX[a] = 0.25 * xi_n[a] * (1.0 + eta_n[a] * eta) * inv_dx2;
                        dNdY[a] = 0.25 * eta_n[a] * (1.0 + xi_n[a] * xi) * inv_dy2;
                        H00 += ux[a] * dNdX[a];
                        H01 += ux[a] * dNdY[a];
                        H10 += uy[a] * dNdX[a];
                        H11 += uy[a] * dNdY[a];
                    }

                    const double F00 = 1.0 + H00;
                    const double F01 = H01;
                    const double F10 = H10;
                    const double F11 = 1.0 + H11;

                    const double E00 = 0.5 * (F00 * F00 + F10 * F10 - 1.0);
                    const double E11 = 0.5 * (F01 * F01 + F11 * F11 - 1.0);
                    const double E01 = 0.5 * (F00 * F01 + F10 * F11);

                    const double trE = E00 + E11;
                    const double S00 = lam * trE + 2.0 * mu * E00;
                    const double S11 = lam * trE + 2.0 * mu * E11;
                    const double S01 = 2.0 * mu * E01;

                    const double P00 = F00 * S00 + F01 * S01;
                    const double P01 = F00 * S01 + F01 * S11;
                    const double P10 = F10 * S00 + F11 * S01;
                    const double P11 = F10 * S01 + F11 * S11;

                    // Internal force vector
                    for (int a = 0; a < 4; ++a) {
                        fe[2 * a] += (P00 * dNdX[a] + P01 * dNdY[a]) * dV;
                        fe[2 * a + 1] += (P10 * dNdX[a] + P11 * dNdY[a]) * dV;
                    }

                    // Nonlinear strain-displacement matrix B_NL (3x8)
                    double B[3][8];
                    for (int a = 0; a < 4; ++a) {
                        const int cx = 2 * a;
                        const int cy = 2 * a + 1;
                        B[0][cx] = F00 * dNdX[a];
                        B[1][cx] = F01 * dNdY[a];
                        B[2][cx] = F00 * dNdY[a] + F01 * dNdX[a];

                        B[0][cy] = F10 * dNdX[a];
                        B[1][cy] = F11 * dNdY[a];
                        B[2][cy] = F10 * dNdY[a] + F11 * dNdX[a];
                    }

                    // Material tangent K_mat += B^T * D * B * dV
                    for (int p = 0; p < 8; ++p) {
                        const double db0 = D00 * B[0][p] + D01 * B[1][p];
                        const double db1 = D01 * B[0][p] + D00 * B[1][p];
                        const double db2 = D22 * B[2][p];
                        for (int q = 0; q < 8; ++q) {
                            ke[p][q] += (B[0][q] * db0 + B[1][q] * db1 + B[2][q] * db2) * dV;
                        }
                    }

                    // Geometric (initial-stress) tangent K_geo
                    for (int a = 0; a < 4; ++a) {
                        const double sx_a = S00 * dNdX[a] + S01 * dNdY[a];
                        const double sy_a = S01 * dNdX[a] + S11 * dNdY[a];
                        for (int b = 0; b < 4; ++b) {
                            const double g_ab = (dNdX[b] * sx_a + dNdY[b] * sy_a) * dV;
                            ke[2 * a][2 * b] += g_ab;
                            ke[2 * a + 1][2 * b + 1] += g_ab;
                        }
                    }
                }
            }

            // Scatter into global f_int and K_ff
            for (int p = 0; p < 8; ++p) {
                const int gp = edofs[p];
                f_int[static_cast<std::size_t>(gp)] += fe[p];
                const int fp = dof_to_free[static_cast<std::size_t>(gp)];
                if (fp < 0) continue;
                const std::size_t row_p = static_cast<std::size_t>(fp) * nf;
                for (int q = 0; q < 8; ++q) {
                    const int fq = dof_to_free[static_cast<std::size_t>(edofs[q])];
                    if (fq < 0) continue;
                    K_ff[row_p + static_cast<std::size_t>(fq)] += ke[p][q];
                }
            }
        }
    }
}

} // namespace detail_nlfem

// ============================================================================
// Linear Small-Strain Q4 Reference Solver (u = 0 tangent stiffness)
// ============================================================================
[[nodiscard]] inline NonlinearFemSolveStats solve_linear_fem_2d(
    const oracle::NonlinearFemProblem& prob,
    std::vector<double>& u_out) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    std::vector<int> dof_to_free(ndof, -1);
    std::vector<int> free_to_dof;
    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] == 0) {
            dof_to_free[d] = static_cast<int>(free_to_dof.size());
            free_to_dof.push_back(static_cast<int>(d));
        }
    }
    const int n_free = static_cast<int>(free_to_dof.size());

    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> u(ndof, 0.0);
    std::vector<double> f_int, K_ff;
    detail_nlfem::assemble_stvk_tangent_and_force(prob, u, dof_to_free, n_free, f_int, K_ff);

    std::vector<double> rhs(static_cast<std::size_t>(n_free), 0.0);
    for (int i = 0; i < n_free; ++i) {
        rhs[static_cast<std::size_t>(i)] = prob.f_ext[static_cast<std::size_t>(free_to_dof[static_cast<std::size_t>(i)])];
    }

    std::vector<double> u_free;
    (void)detail_nlfem::solve_dense_lu(n_free, K_ff, rhs, u_free);
    for (int i = 0; i < n_free; ++i) {
        u[static_cast<std::size_t>(free_to_dof[static_cast<std::size_t>(i)])] = u_free[static_cast<std::size_t>(i)];
    }

    const auto t1 = std::chrono::steady_clock::now();
    u_out = std::move(u);

    NonlinearFemSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.load_steps = 1;
    st.total_newton_iters = 1;
    st.final_residual_inf = 0.0;
    return st;
}

// ============================================================================
// v12 Evolved Solver: 2D Total Lagrangian Nonlinear Elasticity Cantilever
//                     Exact Consistent Tangent Newton-Raphson + Load Stepping
// ============================================================================
[[nodiscard]] inline NonlinearFemSolveStats solve_v12_nonlinear_fem_newton(
    const oracle::NonlinearFemProblem& prob,
    std::vector<double>& u_out,
    int load_steps = 8,
    double tol = 1e-12,
    int max_iters_per_step = 20) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    std::vector<int> dof_to_free(ndof, -1);
    std::vector<int> free_to_dof;
    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] == 0) {
            dof_to_free[d] = static_cast<int>(free_to_dof.size());
            free_to_dof.push_back(static_cast<int>(d));
        }
    }
    const int n_free = static_cast<int>(free_to_dof.size());

    std::vector<double> u(ndof, 0.0);
    std::vector<double> f_int, K_ff;
    std::vector<double> rhs(static_cast<std::size_t>(n_free), 0.0);
    std::vector<double> du_free;

    NonlinearFemSolveStats st{};
    st.load_steps = load_steps;

    const auto t0 = std::chrono::steady_clock::now();

    for (int step = 1; step <= load_steps; ++step) {
        const double alpha = static_cast<double>(step) / static_cast<double>(load_steps);
        if (step == load_steps) {
            st.final_step_residuals.clear();
        }

        for (int it = 0; it < max_iters_per_step; ++it) {
            detail_nlfem::assemble_stvk_tangent_and_force(prob, u, dof_to_free, n_free, f_int, K_ff);

            double res_inf = 0.0;
            for (int i = 0; i < n_free; ++i) {
                const std::size_t gd = static_cast<std::size_t>(free_to_dof[static_cast<std::size_t>(i)]);
                const double r = alpha * prob.f_ext[gd] - f_int[gd];
                rhs[static_cast<std::size_t>(i)] = r;
                res_inf = std::max(res_inf, std::abs(r));
            }

            if (step == load_steps) {
                st.final_step_residuals.push_back(res_inf);
                st.final_residual_inf = res_inf;
            }

            if (res_inf < tol) {
                break;
            }

            if (!detail_nlfem::solve_dense_lu(n_free, K_ff, rhs, du_free)) {
                break;
            }

            for (int i = 0; i < n_free; ++i) {
                const std::size_t gd = static_cast<std::size_t>(free_to_dof[static_cast<std::size_t>(i)]);
                u[gd] += du_free[static_cast<std::size_t>(i)];
            }
            ++st.total_newton_iters;
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    u_out = std::move(u);
    return st;
}

} // namespace northstar::solvers
