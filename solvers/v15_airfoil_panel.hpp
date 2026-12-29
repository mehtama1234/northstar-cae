#pragma once

#include "../oracle/cae_v6_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace northstar::solvers {

struct AirfoilPanelSolveStats {
    bool converged = false;
    int n_panels = 0;
    double C_L = 0.0;
    double cp_min = 0.0;
    double elapsed_ms = 0.0;
};

namespace detail_v15 {

[[nodiscard]] inline bool solve_dense_lu_piv(
    int m,
    std::vector<double>& A,
    std::vector<double>& b,
    std::vector<double>& x) {
    const std::size_t M = static_cast<std::size_t>(m);
    if (m <= 0 || A.size() != M * M || b.size() != M) {
        return false;
    }

    for (int col = 0; col < m; ++col) {
        int piv_row = col;
        double piv_max = std::abs(A[static_cast<std::size_t>(col) * M + static_cast<std::size_t>(col)]);
        for (int r = col + 1; r < m; ++r) {
            const double v = std::abs(A[static_cast<std::size_t>(r) * M + static_cast<std::size_t>(col)]);
            if (v > piv_max) {
                piv_max = v;
                piv_row = r;
            }
        }
        if (!std::isfinite(piv_max) || piv_max < 1e-15) {
            return false;
        }
        if (piv_row != col) {
            for (int c = col; c < m; ++c) {
                std::swap(
                    A[static_cast<std::size_t>(col) * M + static_cast<std::size_t>(c)],
                    A[static_cast<std::size_t>(piv_row) * M + static_cast<std::size_t>(c)]);
            }
            std::swap(b[static_cast<std::size_t>(col)], b[static_cast<std::size_t>(piv_row)]);
        }

        const double diag = A[static_cast<std::size_t>(col) * M + static_cast<std::size_t>(col)];
        const double inv_diag = 1.0 / diag;
        for (int r = col + 1; r < m; ++r) {
            const double factor = A[static_cast<std::size_t>(r) * M + static_cast<std::size_t>(col)] * inv_diag;
            if (factor == 0.0) continue;
            A[static_cast<std::size_t>(r) * M + static_cast<std::size_t>(col)] = 0.0;
            double* row_r = A.data() + static_cast<std::size_t>(r) * M;
            const double* row_p = A.data() + static_cast<std::size_t>(col) * M;
            for (int c = col + 1; c < m; ++c) {
                row_r[c] -= factor * row_p[c];
            }
            b[static_cast<std::size_t>(r)] -= factor * b[static_cast<std::size_t>(col)];
        }
    }

    x.assign(M, 0.0);
    for (int r = m - 1; r >= 0; --r) {
        double sum = b[static_cast<std::size_t>(r)];
        const double* row_r = A.data() + static_cast<std::size_t>(r) * M;
        for (int c = r + 1; c < m; ++c) {
            sum -= row_r[c] * x[static_cast<std::size_t>(c)];
        }
        x[static_cast<std::size_t>(r)] = sum / row_r[r];
    }
    return true;
}

} // namespace detail_v15

// ============================================================================
// v15 2D Linear-Vortex Panel Aerodynamics Solver
//   - Closed-TE NACA 4-digit geometry (symmetric NACA 0012 & cambered NACA 2412)
//   - Exact analytical linear-vortex influence matrix + Kutta condition
//   - Dense partial-pivoting LU solve -> machine-precision flow tangency & Kutta
// ============================================================================
[[nodiscard]] inline AirfoilPanelSolveStats solve_v15_airfoil_panel(
    const oracle::AirfoilPanelProblem& prob,
    std::vector<double>& gamma_out,
    std::vector<double>& Cp_out,
    std::vector<double>* xc_out = nullptr,
    std::vector<double>* yc_out = nullptr) {
    AirfoilPanelSolveStats st{};
    st.n_panels = prob.n_panels;

    const auto t0 = std::chrono::steady_clock::now();

    const oracle::AirfoilGeometry g = oracle::build_naca_geometry(prob);
    std::vector<double> A, T;
    oracle::build_vortex_panel_influence(g, A, T);

    const int N = prob.n_panels;
    const int m = N + 1;
    const std::size_t M = static_cast<std::size_t>(m);

    constexpr double kPi = 3.14159265358979323846;
    const double alpha = prob.alpha_deg * (kPi / 180.0);
    const double ux_inf = prob.U_inf * std::cos(alpha);
    const double uy_inf = prob.U_inf * std::sin(alpha);

    std::vector<double> rhs(M, 0.0);
    for (int i = 0; i < N; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        rhs[si] = -(ux_inf * g.nx[si] + uy_inf * g.ny[si]);
    }
    rhs[static_cast<std::size_t>(N)] = 0.0; // Exact Kutta condition gamma[0] + gamma[N] = 0

    std::vector<double> gamma;
    const bool ok = detail_v15::solve_dense_lu_piv(m, A, rhs, gamma);
    if (!ok) {
        return st;
    }

    std::vector<double> Cp(static_cast<std::size_t>(N), 0.0);
    double Gamma = 0.0;
    double cp_min = 1e30;
    for (int i = 0; i < N; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        const std::size_t row = si * M;
        double vt_ind = 0.0;
        for (std::size_t k = 0; k < M; ++k) {
            vt_ind += T[row + k] * gamma[k];
        }
        const double vt = (ux_inf * g.tx[si] + uy_inf * g.ty[si]) + vt_ind;
        const double ratio = vt / prob.U_inf;
        Cp[si] = 1.0 - ratio * ratio;
        cp_min = std::min(cp_min, Cp[si]);
        Gamma += 0.5 * (gamma[si] + gamma[si + 1]) * g.S[si];
    }

    const double cl = 2.0 * Gamma / (prob.U_inf * prob.chord);
    const auto t1 = std::chrono::steady_clock::now();

    gamma_out = std::move(gamma);
    Cp_out = std::move(Cp);
    if (xc_out != nullptr) *xc_out = g.xc;
    if (yc_out != nullptr) *yc_out = g.yc;

    st.converged = true;
    st.C_L = cl;
    st.cp_min = cp_min;
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return st;
}

} // namespace northstar::solvers
