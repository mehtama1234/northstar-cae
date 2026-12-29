#pragma once

#include "../oracle/cae_v5_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

namespace northstar::solvers {

struct FsiSolveStats {
    double elapsed_ms = 0.0;
    int iterations = 0;
    double final_interface_res = 0.0;
    bool converged = false;
    std::vector<double> residual_history;
};

namespace detail_fsi {

inline void thomas_d2_dirichlet(
    const std::vector<double>& rhs,
    double dx,
    std::vector<double>& out) {
    const int n = static_cast<int>(rhs.size());
    const int m = n - 2;
    const double dx2 = dx * dx;

    std::vector<double> b(static_cast<std::size_t>(m), -2.0);
    std::vector<double> d(static_cast<std::size_t>(m), 0.0);
    for (int k = 0; k < m; ++k) {
        d[static_cast<std::size_t>(k)] = rhs[static_cast<std::size_t>(k + 1)] * dx2;
    }

    for (int k = 1; k < m; ++k) {
        const double w = 1.0 / b[static_cast<std::size_t>(k - 1)];
        b[static_cast<std::size_t>(k)] -= w;
        d[static_cast<std::size_t>(k)] -= w * d[static_cast<std::size_t>(k - 1)];
    }

    out.assign(static_cast<std::size_t>(n), 0.0);
    out[static_cast<std::size_t>(n - 2)] = d[static_cast<std::size_t>(m - 1)] / b[static_cast<std::size_t>(m - 1)];
    for (int k = m - 2; k >= 0; --k) {
        out[static_cast<std::size_t>(k + 1)] =
            (d[static_cast<std::size_t>(k)] - out[static_cast<std::size_t>(k + 2)]) / b[static_cast<std::size_t>(k)];
    }
}

struct BeamBasisCache {
    int n = 0;
    double dx = 0.0;
    double EI = 0.0;
    double s_bc = 0.0;
    double inv_det = 0.0;
    double A00 = 0.0, A01 = 0.0, A10 = 0.0, A11 = 0.0;
    std::vector<double> phi0;
    std::vector<double> phi1;
    std::vector<double> w0;
    std::vector<double> w1;

    void build(const oracle::FsiChannelProblem& prob) {
        n = prob.n_nodes;
        dx = prob.dx();
        EI = prob.EI;
        const std::size_t sn = static_cast<std::size_t>(n);
        phi0.resize(sn);
        phi1.resize(sn);
        std::vector<double> rhs0(sn), rhs1(sn);
        const double inv_nm1 = 1.0 / static_cast<double>(n - 1);
        const double inv_EI = 1.0 / EI;
        for (int i = 0; i < n; ++i) {
            const double xi = static_cast<double>(i) * inv_nm1;
            phi0[static_cast<std::size_t>(i)] = 1.0 - xi;
            phi1[static_cast<std::size_t>(i)] = xi;
            rhs0[static_cast<std::size_t>(i)] = phi0[static_cast<std::size_t>(i)] * inv_EI;
            rhs1[static_cast<std::size_t>(i)] = phi1[static_cast<std::size_t>(i)] * inv_EI;
        }
        thomas_d2_dirichlet(rhs0, dx, w0);
        thomas_d2_dirichlet(rhs1, dx, w1);

        s_bc = 2.0 * EI / (dx * dx);
        A00 = s_bc * w0[1] - 1.0;
        A01 = s_bc * w1[1];
        A10 = s_bc * w0[sn - 2];
        A11 = s_bc * w1[sn - 2] - 1.0;
        inv_det = 1.0 / (A00 * A11 - A01 * A10);
    }

    void solve(
        const std::vector<double>& p,
        std::vector<double>& w_out,
        std::vector<double>& M_out) const {
        const std::size_t sn = static_cast<std::size_t>(n);
        std::vector<double> Mp;
        thomas_d2_dirichlet(p, dx, Mp);

        std::vector<double> Mp_scaled(sn);
        const double inv_EI = 1.0 / EI;
        for (std::size_t i = 0; i < sn; ++i) {
            Mp_scaled[i] = Mp[i] * inv_EI;
        }
        std::vector<double> wp;
        thomas_d2_dirichlet(Mp_scaled, dx, wp);

        const double b0 = -s_bc * wp[1];
        const double b1 = -s_bc * wp[sn - 2];
        const double M0 = (b0 * A11 - b1 * A01) * inv_det;
        const double ML = (A00 * b1 - A10 * b0) * inv_det;

        M_out.resize(sn);
        w_out.resize(sn);
        for (std::size_t i = 0; i < sn; ++i) {
            M_out[i] = Mp[i] + M0 * phi0[i] + ML * phi1[i];
            w_out[i] = wp[i] + M0 * w0[i] + ML * w1[i];
        }
    }
};

inline bool solve_fluid_reynolds(
    const oracle::FsiChannelProblem& prob,
    const std::vector<double>& h,
    std::vector<double>& p_out) {
    const int n = prob.n_nodes;
    const int m = n - 2;
    const double inv_12mu = 1.0 / (12.0 * prob.mu);

    std::vector<double> a(static_cast<std::size_t>(m), 0.0);
    std::vector<double> b(static_cast<std::size_t>(m), 0.0);
    std::vector<double> c(static_cast<std::size_t>(m), 0.0);
    std::vector<double> d(static_cast<std::size_t>(m), 0.0);

    for (int k = 0; k < m; ++k) {
        const int i = k + 1;
        const double hL = 0.5 * (h[static_cast<std::size_t>(i - 1)] + h[static_cast<std::size_t>(i)]);
        const double hR = 0.5 * (h[static_cast<std::size_t>(i)] + h[static_cast<std::size_t>(i + 1)]);
        if (hL <= 0.0 || hR <= 0.0) {
            return false;
        }
        const double cL = (hL * hL * hL) * inv_12mu;
        const double cR = (hR * hR * hR) * inv_12mu;
        a[static_cast<std::size_t>(k)] = -cL;
        b[static_cast<std::size_t>(k)] = cL + cR;
        c[static_cast<std::size_t>(k)] = -cR;
    }
    d[0] = -a[0] * prob.p_in;
    d[static_cast<std::size_t>(m - 1)] = -c[static_cast<std::size_t>(m - 1)] * prob.p_out;

    for (int k = 1; k < m; ++k) {
        const double w = a[static_cast<std::size_t>(k)] / b[static_cast<std::size_t>(k - 1)];
        b[static_cast<std::size_t>(k)] -= w * c[static_cast<std::size_t>(k - 1)];
        d[static_cast<std::size_t>(k)] -= w * d[static_cast<std::size_t>(k - 1)];
    }

    p_out.assign(static_cast<std::size_t>(n), 0.0);
    p_out[0] = prob.p_in;
    p_out[static_cast<std::size_t>(n - 1)] = prob.p_out;
    p_out[static_cast<std::size_t>(n - 2)] = d[static_cast<std::size_t>(m - 1)] / b[static_cast<std::size_t>(m - 1)];
    for (int k = m - 2; k >= 0; --k) {
        p_out[static_cast<std::size_t>(k + 1)] =
            (d[static_cast<std::size_t>(k)] -
             c[static_cast<std::size_t>(k)] * p_out[static_cast<std::size_t>(k + 2)]) /
            b[static_cast<std::size_t>(k)];
    }
    return true;
}

inline FsiSolveStats solve_fsi_partitioned(
    const oracle::FsiChannelProblem& prob,
    std::vector<double>& w_out,
    std::vector<double>& M_out,
    std::vector<double>& p_out,
    std::vector<double>& h_out,
    bool use_aitken,
    double omega_init,
    double tol,
    int max_iters) {
    const auto t0 = std::chrono::steady_clock::now();
    const std::size_t n = static_cast<std::size_t>(prob.n_nodes);

    BeamBasisCache beam{};
    beam.build(prob);

    std::vector<double> w(n, 0.0);
    std::vector<double> h(n, prob.h0);
    std::vector<double> p(n, 0.0);
    std::vector<double> w_tilde(n, 0.0);
    std::vector<double> M(n, 0.0);
    std::vector<double> r(n, 0.0);
    std::vector<double> r_prev(n, 0.0);

    FsiSolveStats stats{};
    stats.residual_history.reserve(static_cast<std::size_t>(max_iters));

    double omega = omega_init;
    bool has_prev = false;

    for (int iter = 1; iter <= max_iters; ++iter) {
        for (std::size_t i = 0; i < n; ++i) {
            h[i] = prob.h0 + w[i];
        }
        if (!solve_fluid_reynolds(prob, h, p)) {
            break;
        }
        beam.solve(p, w_tilde, M);

        double r_inf = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            r[i] = w_tilde[i] - w[i];
            r_inf = std::max(r_inf, std::abs(r[i]) / prob.h0);
        }

        stats.iterations = iter;
        stats.final_interface_res = r_inf;
        stats.residual_history.push_back(r_inf);

        if (r_inf < tol) {
            // Final polish so (w, M, p, h) is consistent to machine precision
            w = w_tilde;
            for (std::size_t i = 0; i < n; ++i) {
                h[i] = prob.h0 + w[i];
            }
            solve_fluid_reynolds(prob, h, p);
            beam.solve(p, w, M);
            for (std::size_t i = 0; i < n; ++i) {
                h[i] = prob.h0 + w[i];
            }
            stats.converged = true;
            break;
        }

        if (use_aitken && has_prev) {
            double num = 0.0;
            double den = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                const double dr = r[i] - r_prev[i];
                num += r_prev[i] * dr;
                den += dr * dr;
            }
            if (den > 1e-30) {
                omega = -omega * (num / den);
                omega = std::clamp(omega, 0.05, 1.20);
            }
        }

        for (std::size_t i = 0; i < n; ++i) {
            w[i] += omega * r[i];
        }
        r_prev = r;
        has_prev = true;
    }

    w_out = std::move(w);
    M_out = std::move(M);
    p_out = std::move(p);
    h_out = std::move(h);

    const auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

} // namespace detail_fsi

// Baseline: Partitioned FSI with fixed under-relaxation (omega = 0.25)
inline FsiSolveStats solve_v0_fsi_fixed_relax(
    const oracle::FsiChannelProblem& prob,
    std::vector<double>& w,
    std::vector<double>& M,
    std::vector<double>& p,
    std::vector<double>& h,
    double omega = 0.25,
    double tol = 1e-13,
    int max_iters = 500) {
    return detail_fsi::solve_fsi_partitioned(prob, w, M, p, h, false, omega, tol, max_iters);
}

// v13: Partitioned FSI with Aitken Dynamic Under-Relaxation
inline FsiSolveStats solve_v13_fsi_aitken(
    const oracle::FsiChannelProblem& prob,
    std::vector<double>& w,
    std::vector<double>& M,
    std::vector<double>& p,
    std::vector<double>& h,
    double omega_init = 0.25,
    double tol = 1e-13,
    int max_iters = 500) {
    return detail_fsi::solve_fsi_partitioned(prob, w, M, p, h, true, omega_init, tol, max_iters);
}

} // namespace northstar::solvers
