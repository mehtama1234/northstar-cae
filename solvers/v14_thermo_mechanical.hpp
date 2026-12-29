#pragma once

#include "../oracle/cae_v5_oracle.hpp"
#include "v2_avx2_multigrid.hpp"
#include "v3_adjoint_topo_opt.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

namespace northstar::solvers {

struct ThermoMechSolveStats {
    double elapsed_ms = 0.0;
    double thermal_ms = 0.0;
    double mech_ms = 0.0;
    int thermal_vcycles = 0;
    int ndof = 0;
    int free_dofs = 0;
    bool converged = false;
};

namespace detail_tm {

// Exact O(N * bw^2) Banded Cholesky solver for SPD Q4 stiffness matrix K_ff u_f = f_f
inline bool solve_banded_cholesky_q4(
    const oracle::ThermoMechProblem& prob,
    const std::vector<double>& f_th,
    std::vector<double>& u_out) {
    const int ndof = prob.ndof();
    std::vector<int> dof_to_free(static_cast<std::size_t>(ndof), -1);
    int n_free = 0;
    for (int i = 0; i < ndof; ++i) {
        if (prob.fixed_dof[static_cast<std::size_t>(i)] == 0) {
            dof_to_free[static_cast<std::size_t>(i)] = n_free++;
        }
    }

    if (n_free == 0) {
        u_out.assign(static_cast<std::size_t>(ndof), 0.0);
        return true;
    }

    // Determine exact upper half-bandwidth on free DOFs
    int bw = 0;
    for (int ey = 0; ey < prob.nely(); ++ey) {
        for (int ex = 0; ex < prob.nelx(); ++ex) {
            const auto dofs = prob.elem_dofs(ex, ey);
            int min_f = n_free;
            int max_f = -1;
            for (int a = 0; a < 8; ++a) {
                const int fi = dof_to_free[static_cast<std::size_t>(dofs[static_cast<std::size_t>(a)])];
                if (fi >= 0) {
                    min_f = std::min(min_f, fi);
                    max_f = std::max(max_f, fi);
                }
            }
            if (max_f >= min_f) {
                bw = std::max(bw, max_f - min_f);
            }
        }
    }

    const int stride = bw + 1;
    std::vector<double> U(static_cast<std::size_t>(n_free) * static_cast<std::size_t>(stride), 0.0);
    std::vector<double> rhs(static_cast<std::size_t>(n_free), 0.0);

    for (int i = 0; i < ndof; ++i) {
        const int fi = dof_to_free[static_cast<std::size_t>(i)];
        if (fi >= 0) {
            rhs[static_cast<std::size_t>(fi)] = f_th[static_cast<std::size_t>(i)];
        }
    }

    const auto KE = oracle::q4_rect_stiffness(
        prob.E_MPa, prob.nu, prob.thermal.thickness, prob.hx(), prob.hy());

    for (int ey = 0; ey < prob.nely(); ++ey) {
        for (int ex = 0; ex < prob.nelx(); ++ex) {
            const auto dofs = prob.elem_dofs(ex, ey);
            for (int a = 0; a < 8; ++a) {
                const int fa = dof_to_free[static_cast<std::size_t>(dofs[static_cast<std::size_t>(a)])];
                if (fa < 0) continue;
                for (int b = 0; b < 8; ++b) {
                    const int fb = dof_to_free[static_cast<std::size_t>(dofs[static_cast<std::size_t>(b)])];
                    if (fb >= fa) {
                        U[static_cast<std::size_t>(fa) * static_cast<std::size_t>(stride) +
                          static_cast<std::size_t>(fb - fa)] +=
                            KE[static_cast<std::size_t>(a)][static_cast<std::size_t>(b)];
                    }
                }
            }
        }
    }

    // In-place upper-triangular banded Cholesky: K = U^T U
    for (int i = 0; i < n_free; ++i) {
        double* row_i = U.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(stride);
        const double diag = row_i[0];
        if (!std::isfinite(diag) || diag <= 0.0) {
            return false;
        }
        const double d = std::sqrt(diag);
        const double inv_d = 1.0 / d;
        row_i[0] = d;
        const int kmax = std::min(bw, n_free - 1 - i);
        for (int k = 1; k <= kmax; ++k) {
            row_i[k] *= inv_d;
        }
        for (int k = 1; k <= kmax; ++k) {
            const double uik = row_i[k];
            double* row_ik = U.data() + static_cast<std::size_t>(i + k) * static_cast<std::size_t>(stride);
            for (int l = k; l <= kmax; ++l) {
                row_ik[l - k] -= uik * row_i[l];
            }
        }
    }

    // Forward substitution: U^T y = rhs
    for (int i = 0; i < n_free; ++i) {
        const double* row_i = U.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(stride);
        const double yi = rhs[static_cast<std::size_t>(i)] / row_i[0];
        rhs[static_cast<std::size_t>(i)] = yi;
        const int kmax = std::min(bw, n_free - 1 - i);
        for (int k = 1; k <= kmax; ++k) {
            rhs[static_cast<std::size_t>(i + k)] -= row_i[k] * yi;
        }
    }

    // Backward substitution: U x = y
    for (int i = n_free - 1; i >= 0; --i) {
        const double* row_i = U.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(stride);
        double s = rhs[static_cast<std::size_t>(i)];
        const int kmax = std::min(bw, n_free - 1 - i);
        for (int k = 1; k <= kmax; ++k) {
            s -= row_i[k] * rhs[static_cast<std::size_t>(i + k)];
        }
        rhs[static_cast<std::size_t>(i)] = s / row_i[0];
    }

    u_out.assign(static_cast<std::size_t>(ndof), 0.0);
    for (int i = 0; i < ndof; ++i) {
        const int fi = dof_to_free[static_cast<std::size_t>(i)];
        if (fi >= 0) {
            u_out[static_cast<std::size_t>(i)] = rhs[static_cast<std::size_t>(fi)];
        }
    }
    return true;
}

} // namespace detail_tm

// v14: 2D Coupled Thermo-Mechanical Cold-Plate Solver (Thermal MG + Q4 Thermo-Elasticity)
inline ThermoMechSolveStats solve_v14_thermo_mechanical(
    const oracle::ThermoMechProblem& prob,
    std::vector<double>& T_out,
    std::vector<double>& u_out,
    double thermal_tol = 1e-13) {
    const auto t0 = std::chrono::steady_clock::now();

    // 1. Solve 2D steady thermal PDE via AVX2 Geometric Multigrid
    const auto th_stats = solve_v2_avx2_multigrid(prob.thermal, T_out, thermal_tol, 80, true);

    // 2. Assemble exact thermal nodal load f_th(T) and solve Q4 plane-stress K u = f_th
    const auto tm0 = std::chrono::steady_clock::now();
    const std::vector<double> f_th = oracle::compute_thermal_nodal_load(prob, T_out);
    const bool mech_ok = detail_tm::solve_banded_cholesky_q4(prob, f_th, u_out);
    const auto tm1 = std::chrono::steady_clock::now();

    int n_free = 0;
    for (uint8_t fix : prob.fixed_dof) {
        if (fix == 0) ++n_free;
    }

    ThermoMechSolveStats stats{};
    stats.thermal_ms = th_stats.elapsed_ms;
    stats.mech_ms = std::chrono::duration<double, std::milli>(tm1 - tm0).count();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(tm1 - t0).count();
    stats.thermal_vcycles = th_stats.iterations;
    stats.ndof = prob.ndof();
    stats.free_dofs = n_free;
    stats.converged = th_stats.converged && mech_ok;
    return stats;
}

// Compute element-wise von Mises stress field (size nelx * nely) for dashboard visualization
inline std::vector<double> compute_thermo_mech_von_mises_field(
    const oracle::ThermoMechProblem& prob,
    const std::vector<double>& T,
    const std::vector<double>& u) {
    const int nelx = prob.nelx();
    const int nely = prob.nely();
    std::vector<double> vm_field(static_cast<std::size_t>(nelx) * static_cast<std::size_t>(nely), 0.0);

    const auto D_unit = oracle::plane_stress_D_unit(prob.nu);
    const auto B0 = oracle::q4_rect_B_matrix(0.0, 0.0, prob.hx(), prob.hy());

    for (int ey = 0; ey < nely; ++ey) {
        for (int ex = 0; ex < nelx; ++ex) {
            const auto nodes = prob.elem_nodes(ex, ey);
            const auto dofs = prob.elem_dofs(ex, ey);
            const double T_ctr = 0.25 * (T[static_cast<std::size_t>(nodes[0])] +
                                         T[static_cast<std::size_t>(nodes[1])] +
                                         T[static_cast<std::size_t>(nodes[2])] +
                                         T[static_cast<std::size_t>(nodes[3])]);
            const double eps_th = prob.alpha * (T_ctr - prob.T_ref);

            std::array<double, 3> eps_el{};
            for (int r = 0; r < 3; ++r) {
                double s = 0.0;
                for (int c = 0; c < 8; ++c) {
                    s += B0[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] *
                         u[static_cast<std::size_t>(dofs[static_cast<std::size_t>(c)])];
                }
                eps_el[static_cast<std::size_t>(r)] = s;
            }
            eps_el[0] -= eps_th;
            eps_el[1] -= eps_th;

            std::array<double, 3> sig{};
            for (int r = 0; r < 3; ++r) {
                double s = 0.0;
                for (int k = 0; k < 3; ++k) {
                    s += (prob.E_MPa * D_unit[static_cast<std::size_t>(r)][static_cast<std::size_t>(k)]) *
                         eps_el[static_cast<std::size_t>(k)];
                }
                sig[static_cast<std::size_t>(r)] = s;
            }
            const double vm = std::sqrt(std::max(0.0,
                sig[0] * sig[0] - sig[0] * sig[1] + sig[1] * sig[1] + 3.0 * sig[2] * sig[2]));
            vm_field[static_cast<std::size_t>(ey) * static_cast<std::size_t>(nelx) +
                     static_cast<std::size_t>(ex)] = vm;
        }
    }
    return vm_field;
}

} // namespace northstar::solvers
