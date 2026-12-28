#pragma once

#include "../oracle/pde_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <vector>

namespace northstar::solvers {

struct ThermalSolveStats {
    int iterations = 0;
    double elapsed_ms = 0.0;
    double final_residual_inf = 0.0;
    bool converged = false;
};

struct ThermalStencil {
    int nx = 0;
    int ny = 0;
    std::vector<double> aW;
    std::vector<double> aE;
    std::vector<double> aS;
    std::vector<double> aN;
    std::vector<double> aP;
    std::vector<double> inv_aP;
    std::vector<double> rhs;

    static ThermalStencil build(const oracle::ThermalProblem& prob) {
        ThermalStencil st{};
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
        const double t = prob.thickness;

        for (int j = 0; j < prob.ny; ++j) {
            const double wy = prob.wy(j);
            for (int i = 0; i < prob.nx; ++i) {
                const std::size_t id = prob.idx(i, j);
                const double wx = prob.wx(i);
                const double dA = wx * wy * dx * dy;
                const double ki = prob.k[id];

                double gW = 0.0, gE = 0.0, gS = 0.0, gN = 0.0;
                if (i > 0) {
                    gW = oracle::harmonic_k(ki, prob.k[prob.idx(i - 1, j)]) * t * (wy * dy) / dx;
                }
                if (i + 1 < prob.nx) {
                    gE = oracle::harmonic_k(ki, prob.k[prob.idx(i + 1, j)]) * t * (wy * dy) / dx;
                }
                if (j > 0) {
                    gS = oracle::harmonic_k(ki, prob.k[prob.idx(i, j - 1)]) * t * (wx * dx) / dy;
                }
                if (j + 1 < prob.ny) {
                    gN = oracle::harmonic_k(ki, prob.k[prob.idx(i, j + 1)]) * t * (wx * dx) / dy;
                }
                const double diag = gW + gE + gS + gN + prob.h_conv[id] * dA;
                st.aW[id] = gW;
                st.aE[id] = gE;
                st.aS[id] = gS;
                st.aN[id] = gN;
                st.aP[id] = diag;
                st.inv_aP[id] = 1.0 / diag;
                st.rhs[id] = prob.q_gpu[id] * dA + prob.h_conv[id] * dA * prob.T_coolant;
            }
        }
        return st;
    }

    [[nodiscard]] std::pair<double, double> residual_stats(const std::vector<double>& T) const noexcept {
        double max_r = 0.0;
        double sum_r = 0.0;
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                double sum_nb = 0.0;
                if (i > 0) sum_nb += aW[id] * T[id - 1];
                if (i + 1 < nx) sum_nb += aE[id] * T[id + 1];
                if (j > 0) sum_nb += aS[id] * T[id - static_cast<std::size_t>(nx)];
                if (j + 1 < ny) sum_nb += aN[id] * T[id + static_cast<std::size_t>(nx)];
                const double r = (aP[id] * T[id] - sum_nb) - rhs[id];
                max_r = std::max(max_r, std::abs(r));
                sum_r += r;
            }
        }
        return {max_r, std::abs(sum_r)};
    }

    [[nodiscard]] double residual_inf(const std::vector<double>& T) const noexcept {
        return residual_stats(T).first;
    }
};

// v0: Scalar FP64 Lexicographic SOR baseline
inline ThermalSolveStats solve_v0_scalar_sor(
    const oracle::ThermalProblem& prob,
    std::vector<double>& T,
    double tol = 1e-12,
    int max_iters = 50000,
    double omega_override = -1.0) {
    const auto t0 = std::chrono::steady_clock::now();
    const ThermalStencil st = ThermalStencil::build(prob);
    const int nx = prob.nx;
    const int ny = prob.ny;
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    if (T.size() != n) {
        T.assign(n, prob.T_coolant);
    }

    // Optimal SOR relaxation parameter for 2D cold-plate Helmholtz PDE
    const double n_eff = static_cast<double>(std::max(nx, ny) - 1);
    const double omega = (omega_override > 0.0)
                             ? omega_override
                             : std::min(1.982, 2.0 / (1.0 + 4.2 / n_eff));
    const double one_m_omega = 1.0 - omega;

    double q_in_scale = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            q_in_scale += std::abs(prob.q_gpu[prob.idx(i, j)] * prob.dA(i, j));
        }
    }
    const double flux_tol = 5e-12 * std::max(q_in_scale, 1.0);

    ThermalSolveStats stats{};
    const int check_stride = 25;

    for (int iter = 1; iter <= max_iters; ++iter) {
        for (int j = 0; j < ny; ++j) {
            const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = row + static_cast<std::size_t>(i);
                double nb = st.rhs[id];
                if (i > 0) nb += st.aW[id] * T[id - 1];
                if (i + 1 < nx) nb += st.aE[id] * T[id + 1];
                if (j > 0) nb += st.aS[id] * T[id - static_cast<std::size_t>(nx)];
                if (j + 1 < ny) nb += st.aN[id] * T[id + static_cast<std::size_t>(nx)];
                const double t_gs = nb * st.inv_aP[id];
                T[id] = one_m_omega * T[id] + omega * t_gs;
            }
        }

        if (iter % check_stride == 0 || iter == max_iters) {
            auto [r_inf, flux_err] = st.residual_stats(T);
            if (r_inf < 2.5 * tol && flux_err < 2.5 * flux_tol) {
                // 2 Gauss-Seidel polish sweeps (omega=1.0) remove SOR-amplified FP64 ULP noise
                for (int p = 0; p < 2; ++p) {
                    for (int j = 0; j < ny; ++j) {
                        const std::size_t row = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx);
                        for (int i = 0; i < nx; ++i) {
                            const std::size_t id = row + static_cast<std::size_t>(i);
                            double nb = st.rhs[id];
                            if (i > 0) nb += st.aW[id] * T[id - 1];
                            if (i + 1 < nx) nb += st.aE[id] * T[id + 1];
                            if (j > 0) nb += st.aS[id] * T[id - static_cast<std::size_t>(nx)];
                            if (j + 1 < ny) nb += st.aN[id] * T[id + static_cast<std::size_t>(nx)];
                            T[id] = nb * st.inv_aP[id];
                        }
                    }
                }
                std::tie(r_inf, flux_err) = st.residual_stats(T);
            }
            stats.iterations = iter;
            stats.final_residual_inf = r_inf;
            if (r_inf < tol && flux_err < flux_tol) {
                stats.converged = true;
                break;
            }
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

} // namespace northstar::solvers
