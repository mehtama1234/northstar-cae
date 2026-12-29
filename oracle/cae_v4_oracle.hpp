#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// 1. Exact Analytical 1D Compressible Euler Sod Shock-Tube Riemann Oracle
//    - Exact nonlinear iterative Riemann solver (Toro 2009) for ideal gas
//      (gamma = 1.4, L: rho=1, u=0, p=1; R: rho=0.125, u=0, p=0.1 at t=0.20)
//    - Verifies exact discrete conservation of total mass, momentum (including
//      exact boundary pressure impulse (p_L - p_R) * t_final), and total energy
//      (< 1e-11), strict positivity (rho > 0, p > 0), and L1 accuracy (< 0.015)
//      against the exact analytical Riemann solution.
// ============================================================================

struct SodProblem {
    int n_cells = 0;
    double L = 1.0;
    double x0 = 0.5;
    double gamma = 1.4;
    double t_final = 0.20;
    double rho_L = 1.0;
    double u_L = 0.0;
    double p_L = 1.0;
    double rho_R = 0.125;
    double u_R = 0.0;
    double p_R = 0.1;

    [[nodiscard]] inline double dx() const noexcept {
        return L / static_cast<double>(n_cells);
    }
};

[[nodiscard]] inline SodProblem make_sod_shock_tube(int n_cells, double t_final = 0.20) {
    SodProblem prob{};
    prob.n_cells = n_cells;
    prob.L = 1.0;
    prob.x0 = 0.5;
    prob.gamma = 1.4;
    prob.t_final = t_final;
    prob.rho_L = 1.0;
    prob.u_L = 0.0;
    prob.p_L = 1.0;
    prob.rho_R = 0.125;
    prob.u_R = 0.0;
    prob.p_R = 0.1;
    return prob;
}

struct RiemannStarRegion {
    bool converged = false;
    double p_star = 0.0;
    double u_star = 0.0;
};

struct RiemannExactState {
    double rho = 0.0;
    double u = 0.0;
    double p = 0.0;
    double E = 0.0;
};

namespace detail_v4 {

inline void pressure_func_and_deriv(
    double p,
    double rho_k,
    double p_k,
    double a_k,
    double gamma,
    double& f_out,
    double& df_out) noexcept {
    const double gm1 = gamma - 1.0;
    const double gp1 = gamma + 1.0;
    if (p > p_k) {
        // Shock wave
        const double A_k = 2.0 / (gp1 * rho_k);
        const double B_k = (gm1 / gp1) * p_k;
        const double qrt = std::sqrt(A_k / (p + B_k));
        f_out = (p - p_k) * qrt;
        df_out = qrt * (1.0 - 0.5 * (p - p_k) / (p + B_k));
    } else {
        // Rarefaction wave
        const double pr = p / p_k;
        const double g1 = gm1 / (2.0 * gamma);
        const double g2 = (gp1) / (2.0 * gamma);
        f_out = (2.0 * a_k / gm1) * (std::pow(pr, g1) - 1.0);
        df_out = (1.0 / (rho_k * a_k)) * std::pow(pr, -g2);
    }
}

} // namespace detail_v4

[[nodiscard]] inline RiemannStarRegion solve_riemann_star_region(const SodProblem& prob) noexcept {
    RiemannStarRegion star{};
    if (prob.gamma <= 1.0 || prob.rho_L <= 0.0 || prob.p_L <= 0.0 ||
        prob.rho_R <= 0.0 || prob.p_R <= 0.0) {
        return star;
    }

    const double g = prob.gamma;
    const double gm1 = g - 1.0;
    const double a_L = std::sqrt(g * prob.p_L / prob.rho_L);
    const double a_R = std::sqrt(g * prob.p_R / prob.rho_R);
    const double du = prob.u_R - prob.u_L;

    // Two-rarefaction initial guess for p*
    const double g1 = gm1 / (2.0 * g);
    const double num = a_L + a_R - 0.5 * gm1 * du;
    const double den = a_L / std::pow(prob.p_L, g1) + a_R / std::pow(prob.p_R, g1);
    double p = std::pow(std::max(num / den, 1e-6), 1.0 / g1);
    if (!std::isfinite(p) || p <= 0.0) {
        p = 0.5 * (prob.p_L + prob.p_R);
    }

    double fL = 0.0, dfL = 0.0, fR = 0.0, dfR = 0.0;
    for (int iter = 0; iter < 80; ++iter) {
        detail_v4::pressure_func_and_deriv(p, prob.rho_L, prob.p_L, a_L, g, fL, dfL);
        detail_v4::pressure_func_and_deriv(p, prob.rho_R, prob.p_R, a_R, g, fR, dfR);
        const double f = fL + fR + du;
        const double df = dfL + dfR;
        if (!std::isfinite(f) || !std::isfinite(df) || df <= 0.0) {
            return star;
        }
        const double p_next = std::max(1e-12, p - f / df);
        const double rel_change = 2.0 * std::abs(p_next - p) / (p_next + p);
        p = p_next;
        if (rel_change < 1e-13) {
            detail_v4::pressure_func_and_deriv(p, prob.rho_L, prob.p_L, a_L, g, fL, dfL);
            detail_v4::pressure_func_and_deriv(p, prob.rho_R, prob.p_R, a_R, g, fR, dfR);
            star.converged = true;
            star.p_star = p;
            star.u_star = 0.5 * (prob.u_L + prob.u_R) + 0.5 * (fR - fL);
            return star;
        }
    }
    return star;
}

[[nodiscard]] inline RiemannExactState sample_exact_riemann(
    const SodProblem& prob,
    const RiemannStarRegion& star,
    double S) noexcept {
    const double g = prob.gamma;
    const double gm1 = g - 1.0;
    const double gp1 = g + 1.0;
    const double g1 = gm1 / (2.0 * g);
    const double g2 = gp1 / (2.0 * g);
    const double g4 = 2.0 / gm1;
    const double g5 = 2.0 / gp1;
    const double g6 = gm1 / gp1;
    const double g7 = 0.5 * gm1;

    const double a_L = std::sqrt(g * prob.p_L / prob.rho_L);
    const double a_R = std::sqrt(g * prob.p_R / prob.rho_R);

    double rho = 0.0;
    double u = 0.0;
    double p = 0.0;

    if (S <= star.u_star) {
        // Left of contact discontinuity
        if (star.p_star > prob.p_L) {
            // Left shock
            const double p_ratio = star.p_star / prob.p_L;
            const double S_L = prob.u_L - a_L * std::sqrt(g2 * p_ratio + g1);
            if (S <= S_L) {
                rho = prob.rho_L;
                u = prob.u_L;
                p = prob.p_L;
            } else {
                rho = prob.rho_L * ((p_ratio + g6) / (p_ratio * g6 + 1.0));
                u = star.u_star;
                p = star.p_star;
            }
        } else {
            // Left rarefaction
            const double S_HL = prob.u_L - a_L;
            if (S <= S_HL) {
                rho = prob.rho_L;
                u = prob.u_L;
                p = prob.p_L;
            } else {
                const double a_star_L = a_L * std::pow(star.p_star / prob.p_L, g1);
                const double S_TL = star.u_star - a_star_L;
                if (S > S_TL) {
                    rho = prob.rho_L * std::pow(star.p_star / prob.p_L, 1.0 / g);
                    u = star.u_star;
                    p = star.p_star;
                } else {
                    const double c_fan = g5 + (g6 / a_L) * (prob.u_L - S);
                    rho = prob.rho_L * std::pow(c_fan, g4);
                    u = g5 * (a_L + g7 * prob.u_L + S);
                    p = prob.p_L * std::pow(c_fan, 2.0 * g / gm1);
                }
            }
        }
    } else {
        // Right of contact discontinuity
        if (star.p_star > prob.p_R) {
            // Right shock
            const double p_ratio = star.p_star / prob.p_R;
            const double S_R = prob.u_R + a_R * std::sqrt(g2 * p_ratio + g1);
            if (S >= S_R) {
                rho = prob.rho_R;
                u = prob.u_R;
                p = prob.p_R;
            } else {
                rho = prob.rho_R * ((p_ratio + g6) / (p_ratio * g6 + 1.0));
                u = star.u_star;
                p = star.p_star;
            }
        } else {
            // Right rarefaction
            const double S_HR = prob.u_R + a_R;
            if (S >= S_HR) {
                rho = prob.rho_R;
                u = prob.u_R;
                p = prob.p_R;
            } else {
                const double a_star_R = a_R * std::pow(star.p_star / prob.p_R, g1);
                const double S_TR = star.u_star + a_star_R;
                if (S <= S_TR) {
                    rho = prob.rho_R * std::pow(star.p_star / prob.p_R, 1.0 / g);
                    u = star.u_star;
                    p = star.p_star;
                } else {
                    const double c_fan = g5 - (g6 / a_R) * (prob.u_R - S);
                    rho = prob.rho_R * std::pow(c_fan, g4);
                    u = g5 * (-a_R + g7 * prob.u_R + S);
                    p = prob.p_R * std::pow(c_fan, 2.0 * g / gm1);
                }
            }
        }
    }

    const double E = p / gm1 + 0.5 * rho * u * u;
    return RiemannExactState{rho, u, p, E};
}

struct SodVerificationResult {
    bool passed = false;
    double mass_rel_err = std::numeric_limits<double>::infinity();
    double momentum_rel_err = std::numeric_limits<double>::infinity();
    double energy_rel_err = std::numeric_limits<double>::infinity();
    double min_rho = std::numeric_limits<double>::infinity();
    double min_p = std::numeric_limits<double>::infinity();
    double l1_rho = std::numeric_limits<double>::infinity();
    double l1_p = std::numeric_limits<double>::infinity();
    double l1_u = std::numeric_limits<double>::infinity();
    double p_star = 0.0;
    double u_star = 0.0;
};

[[nodiscard]] inline SodVerificationResult verify_sod_euler(
    const SodProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& rhou,
    const std::vector<double>& E,
    double cons_tol = 1e-11,
    double l1_tol = 0.015) {
    SodVerificationResult res{};
    if (prob.n_cells < 16 || prob.L <= 0.0 || prob.gamma <= 1.0 || prob.t_final <= 0.0 ||
        prob.rho_L <= 0.0 || prob.p_L <= 0.0 || prob.rho_R <= 0.0 || prob.p_R <= 0.0) {
        return res;
    }

    const std::size_t N = static_cast<std::size_t>(prob.n_cells);
    if (rho.size() != N || rhou.size() != N || E.size() != N) {
        return res;
    }

    const RiemannStarRegion star = solve_riemann_star_region(prob);
    if (!star.converged) {
        return res;
    }
    res.p_star = star.p_star;
    res.u_star = star.u_star;

    const double dx = prob.dx();
    const double gm1 = prob.gamma - 1.0;

    double mass_init = 0.0;
    double mom_init = 0.0;
    double energy_init = 0.0;

    double mass_final = 0.0;
    double mom_final = 0.0;
    double energy_final = 0.0;

    double min_rho = std::numeric_limits<double>::infinity();
    double min_p = std::numeric_limits<double>::infinity();
    double l1_rho = 0.0;
    double l1_p = 0.0;
    double l1_u = 0.0;

    for (std::size_t i = 0; i < N; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * dx;

        // Exact discrete initial condition on cell i
        const double r0 = (x < prob.x0) ? prob.rho_L : prob.rho_R;
        const double u0 = (x < prob.x0) ? prob.u_L : prob.u_R;
        const double p0 = (x < prob.x0) ? prob.p_L : prob.p_R;
        const double E0 = p0 / gm1 + 0.5 * r0 * u0 * u0;
        mass_init += r0 * dx;
        mom_init += (r0 * u0) * dx;
        energy_init += E0 * dx;

        // Candidate solution state on cell i
        const double ri = rho[i];
        const double mi = rhou[i];
        const double Ei = E[i];
        if (!std::isfinite(ri) || !std::isfinite(mi) || !std::isfinite(Ei)) {
            return res;
        }
        if (ri <= 0.0) {
            res.min_rho = std::min(min_rho, ri);
            return res;
        }
        const double ui = mi / ri;
        const double pi = gm1 * (Ei - 0.5 * ri * ui * ui);
        if (!std::isfinite(pi) || pi <= 0.0) {
            res.min_rho = std::min(min_rho, ri);
            res.min_p = std::min(min_p, pi);
            return res;
        }

        min_rho = std::min(min_rho, ri);
        min_p = std::min(min_p, pi);
        mass_final += ri * dx;
        mom_final += mi * dx;
        energy_final += Ei * dx;

        // Exact analytical Riemann state at (x, t_final)
        const double S = (x - prob.x0) / prob.t_final;
        const RiemannExactState ex = sample_exact_riemann(prob, star, S);
        l1_rho += std::abs(ri - ex.rho) * dx;
        l1_p += std::abs(pi - ex.p) * dx;
        l1_u += std::abs(ui - ex.u) * dx;
    }

    // Exact boundary pressure impulse for undisturbed ends (u_L = u_R = 0):
    // d/dt int(rho*u dx) = (rho*u^2 + p)|_0 - (rho*u^2 + p)|_L = p_L - p_R
    const double mom_expected = mom_init + (prob.p_L - prob.p_R) * prob.t_final;

    res.mass_rel_err = std::abs(mass_final - mass_init) / std::max(std::abs(mass_init), 1e-30);
    res.momentum_rel_err =
        std::abs(mom_final - mom_expected) / std::max(std::abs(mom_expected), 1.0);
    res.energy_rel_err =
        std::abs(energy_final - energy_init) / std::max(std::abs(energy_init), 1e-30);
    res.min_rho = min_rho;
    res.min_p = min_p;
    res.l1_rho = l1_rho;
    res.l1_p = l1_p;
    res.l1_u = l1_u;

    res.passed = std::isfinite(res.mass_rel_err) && std::isfinite(res.momentum_rel_err) &&
                 std::isfinite(res.energy_rel_err) && std::isfinite(res.l1_rho) &&
                 std::isfinite(res.l1_p) && (min_rho > 0.0) && (min_p > 0.0) &&
                 (res.mass_rel_err < cons_tol) && (res.momentum_rel_err < cons_tol) &&
                 (res.energy_rel_err < cons_tol) && (res.l1_rho < l1_tol) && (res.l1_p < l1_tol);
    return res;
}

// ============================================================================
// 2. 2D Electromagnetic Yee-Grid Maxwell FDTD Oracle (TMz: Ez, Hx, Hy)
//    - Verifies strict CFL stability (c_max * dt / h < 1 / sqrt(2))
//    - Verifies exact PEC wall zero-tangential-E BC (< 1e-13)
//    - Verifies exact discrete symplectic Poynting electromagnetic energy
//      conservation in a lossless PEC resonant cavity / dielectric waveguide
//      (|E(T) - E(0)| / E(0) < 1e-5 over 400 steps).
// ============================================================================

struct MaxwellFdtdProblem {
    int nx = 0;
    int ny = 0;
    double Lx = 1.0;
    double Ly = 1.0;
    double dt = 0.0;
    double mu0 = 1.0;
    int steps = 400;

    std::vector<double> eps;     // size nx*ny, positive permittivity (>= 1.0)
    std::vector<double> Ez_init; // size nx*ny, Ez at t = 0 (0 on PEC boundary)
    std::vector<double> Hx_init; // size nx*ny, Hx at t = -dt/2 (j in [0, ny-2])
    std::vector<double> Hy_init; // size nx*ny, Hy at t = -dt/2 (i in [0, nx-2])

    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double dx() const noexcept {
        return Lx / static_cast<double>(nx - 1);
    }

    [[nodiscard]] inline double dy() const noexcept {
        return Ly / static_cast<double>(ny - 1);
    }
};

[[nodiscard]] inline MaxwellFdtdProblem make_pec_cavity_fdtd(
    int nx,
    int ny,
    int steps = 400,
    double cfl_ratio = 0.5) {
    MaxwellFdtdProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 1.0;
    prob.Ly = 1.0;
    prob.mu0 = 1.0;
    prob.steps = steps;

    const double dx = prob.dx();
    const double dy = prob.dy();
    prob.dt = cfl_ratio * std::min(dx, dy);

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.eps.assign(n, 1.0);
    prob.Ez_init.assign(n, 0.0);
    prob.Hx_init.assign(n, 0.0);
    prob.Hy_init.assign(n, 0.0);

    constexpr double kPi = 3.14159265358979323846;
    for (int j = 1; j < ny - 1; ++j) {
        const double y = static_cast<double>(j) * dy;
        for (int i = 1; i < nx - 1; ++i) {
            const double x = static_cast<double>(i) * dx;
            prob.Ez_init[prob.idx(i, j)] =
                std::sin(kPi * x) * std::sin(kPi * y) +
                0.35 * std::sin(2.0 * kPi * x) * std::sin(kPi * y);
        }
    }
    return prob;
}

[[nodiscard]] inline MaxwellFdtdProblem make_dielectric_waveguide_fdtd(
    int nx,
    int ny,
    int steps = 400,
    double cfl_ratio = 0.5) {
    MaxwellFdtdProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 1.0;
    prob.Ly = 1.0;
    prob.mu0 = 1.0;
    prob.steps = steps;

    const double dx = prob.dx();
    const double dy = prob.dy();
    prob.dt = cfl_ratio * std::min(dx, dy);

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.eps.assign(n, 1.0);
    prob.Ez_init.assign(n, 0.0);
    prob.Hx_init.assign(n, 0.0);
    prob.Hy_init.assign(n, 0.0);

    for (int j = 0; j < ny; ++j) {
        const double y = static_cast<double>(j) * dy;
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(i) * dx;
            const std::size_t id = prob.idx(i, j);
            if (y >= 0.35 && y <= 0.65) {
                prob.eps[id] = 4.0; // High-index dielectric slab waveguide core (n = 2.0)
            }
            if (i > 0 && i < nx - 1 && j > 0 && j < ny - 1) {
                const double r2 = (x - 0.25) * (x - 0.25) + (y - 0.50) * (y - 0.50);
                // Smoothly windowed TMz Gaussian pulse strictly vanishing at PEC walls
                const double env = std::sin(3.14159265358979323846 * x) *
                                   std::sin(3.14159265358979323846 * y);
                prob.Ez_init[id] = env * std::exp(-r2 / (2.0 * 0.06 * 0.06));
            }
        }
    }
    return prob;
}

// Exact discrete symplectic Poynting energy of leapfrog Yee FDTD:
// E_symp(n) = 0.5 * dx * dy * [ sum eps * (Ez^n)^2
//           + sum mu0 * (Hx^{n-1/2} * Hx^{n+1/2} + Hy^{n-1/2} * Hy^{n+1/2}) ]
// where H^{n+1/2} = H^{n-1/2} - (dt/mu0) * curl_E(Ez^n).
[[nodiscard]] inline double compute_fdtd_symplectic_energy(
    const MaxwellFdtdProblem& prob,
    const std::vector<double>& Ez,
    const std::vector<double>& Hx_prev,
    const std::vector<double>& Hy_prev) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double c_hx = prob.dt / (prob.mu0 * dy);
    const double c_hy = prob.dt / (prob.mu0 * dx);

    double sum_e = 0.0;
    for (int j = 1; j < ny - 1; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            sum_e += prob.eps[id] * Ez[id] * Ez[id];
        }
    }

    double sum_hx = 0.0;
    for (int j = 0; j < ny - 1; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double hx_m = Hx_prev[id];
            const double hx_p = hx_m - c_hx * (Ez[prob.idx(i, j + 1)] - Ez[id]);
            sum_hx += prob.mu0 * hx_m * hx_p;
        }
    }

    double sum_hy = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double hy_m = Hy_prev[id];
            const double hy_p = hy_m + c_hy * (Ez[prob.idx(i + 1, j)] - Ez[id]);
            sum_hy += prob.mu0 * hy_m * hy_p;
        }
    }

    return 0.5 * dx * dy * (sum_e + sum_hx + sum_hy);
}

struct MaxwellVerificationResult {
    bool passed = false;
    double cfl_number = std::numeric_limits<double>::infinity();
    double cfl_limit = 0.0;
    double pec_bc_err_inf = std::numeric_limits<double>::infinity();
    double energy_init = 0.0;
    double energy_final = 0.0;
    double energy_rel_err = std::numeric_limits<double>::infinity();
    double max_ez_abs = 0.0;
};

[[nodiscard]] inline MaxwellVerificationResult verify_maxwell_fdtd(
    const MaxwellFdtdProblem& prob,
    const std::vector<double>& Ez_final,
    const std::vector<double>& Hx_final,
    const std::vector<double>& Hy_final,
    double pec_tol = 1e-13,
    double energy_tol = 1e-5) {
    MaxwellVerificationResult res{};
    if (prob.nx < 5 || prob.ny < 5 || prob.Lx <= 0.0 || prob.Ly <= 0.0 ||
        prob.dt <= 0.0 || prob.mu0 <= 0.0 || prob.steps < 0) {
        return res;
    }

    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (prob.eps.size() != n || prob.Ez_init.size() != n ||
        prob.Hx_init.size() != n || prob.Hy_init.size() != n ||
        Ez_final.size() != n || Hx_final.size() != n || Hy_final.size() != n) {
        return res;
    }

    double min_eps = std::numeric_limits<double>::infinity();
    double max_ez = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        if (!std::isfinite(prob.eps[k]) || prob.eps[k] <= 0.0 ||
            !std::isfinite(prob.Ez_init[k]) || !std::isfinite(prob.Hx_init[k]) ||
            !std::isfinite(prob.Hy_init[k]) || !std::isfinite(Ez_final[k]) ||
            !std::isfinite(Hx_final[k]) || !std::isfinite(Hy_final[k])) {
            return res;
        }
        min_eps = std::min(min_eps, prob.eps[k]);
        max_ez = std::max(max_ez, std::abs(Ez_final[k]));
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double c_max = 1.0 / std::sqrt(min_eps * prob.mu0);
    const double cfl_limit = 1.0 / std::sqrt(2.0);
    const double cfl_2d = c_max * prob.dt * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy));
    res.cfl_number = c_max * prob.dt / std::min(dx, dy);
    res.cfl_limit = cfl_limit;

    // Check PEC wall zero-tangential-E BC on all 4 walls
    double pec_err = 0.0;
    for (int i = 0; i < prob.nx; ++i) {
        pec_err = std::max(pec_err, std::abs(Ez_final[prob.idx(i, 0)]));
        pec_err = std::max(pec_err, std::abs(Ez_final[prob.idx(i, prob.ny - 1)]));
    }
    for (int j = 0; j < prob.ny; ++j) {
        pec_err = std::max(pec_err, std::abs(Ez_final[prob.idx(0, j)]));
        pec_err = std::max(pec_err, std::abs(Ez_final[prob.idx(prob.nx - 1, j)]));
    }

    const double e0 = compute_fdtd_symplectic_energy(prob, prob.Ez_init, prob.Hx_init, prob.Hy_init);
    const double ef = compute_fdtd_symplectic_energy(prob, Ez_final, Hx_final, Hy_final);

    res.pec_bc_err_inf = pec_err;
    res.energy_init = e0;
    res.energy_final = ef;
    res.max_ez_abs = max_ez;

    if (!std::isfinite(e0) || !std::isfinite(ef) || e0 <= 0.0 || ef <= 0.0) {
        return res;
    }

    res.energy_rel_err = std::abs(ef - e0) / e0;
    res.passed = (cfl_2d < 1.0) && (res.cfl_number < cfl_limit) &&
                 (pec_err < pec_tol) && (res.energy_rel_err < energy_tol);
    return res;
}

// ============================================================================
// 3. 2D Nonlinear Large-Deformation St. Venant-Kirchhoff Elasticity Oracle
//    - Exact 4-node Q4 Total Lagrangian internal force vector f_int(u)
//      using 2x2 Gauss quadrature:
//        F = I + grad_X(u),  E = 0.5 * (F^T F - I),
//        S = lambda * tr(E) * I + 2 * mu * E,  P = F * S
//    - Verifies positive Jacobian det(F) > 0 everywhere, exact nonlinear
//      static equilibrium ||f_int(u) - f_ext||_inf < 1e-10 on free DOFs,
//      and fixed-face zero-displacement BC < 1e-13.
// ============================================================================

struct NonlinearFemProblem {
    int nelx = 0;
    int nely = 0;
    double L = 1.0;
    double H = 0.1;
    double thickness = 0.1;
    double E_mod = 1.0e5; // Pa
    double nu = 0.30;

    std::vector<std::uint8_t> fixed_dof; // size ndof
    std::vector<double> f_ext;           // size ndof

    [[nodiscard]] inline int nx() const noexcept { return nelx + 1; }
    [[nodiscard]] inline int ny() const noexcept { return nely + 1; }
    [[nodiscard]] inline int nnodes() const noexcept { return nx() * ny(); }
    [[nodiscard]] inline int ndof() const noexcept { return 2 * nnodes(); }
    [[nodiscard]] inline int node_id(int i, int j) const noexcept { return j * nx() + i; }
    [[nodiscard]] inline double dx() const noexcept { return L / static_cast<double>(nelx); }
    [[nodiscard]] inline double dy() const noexcept { return H / static_cast<double>(nely); }
    [[nodiscard]] inline double lambda() const noexcept {
        return (E_mod * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    }
    [[nodiscard]] inline double mu() const noexcept {
        return E_mod / (2.0 * (1.0 + nu));
    }
};

[[nodiscard]] inline NonlinearFemProblem make_nonlinear_cantilever_2d(
    int nelx = 16,
    int nely = 4,
    double tip_force_y = -1.0) {
    NonlinearFemProblem prob{};
    prob.nelx = nelx;
    prob.nely = nely;
    prob.L = 1.0;
    prob.H = 0.1;
    prob.thickness = 0.1;
    prob.E_mod = 1.0e5;
    prob.nu = 0.30;

    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    prob.fixed_dof.assign(ndof, 0);
    prob.f_ext.assign(ndof, 0.0);

    // Clamp left face (i = 0)
    for (int j = 0; j < prob.ny(); ++j) {
        const int nid = prob.node_id(0, j);
        prob.fixed_dof[static_cast<std::size_t>(2 * nid)] = 1;
        prob.fixed_dof[static_cast<std::size_t>(2 * nid + 1)] = 1;
    }

    // Distribute vertical tip load across right face (i = nelx) using trapezoidal weights
    double w_sum = 0.0;
    for (int j = 0; j < prob.ny(); ++j) {
        w_sum += (j == 0 || j == prob.ny() - 1) ? 0.5 : 1.0;
    }
    for (int j = 0; j < prob.ny(); ++j) {
        const double w = (j == 0 || j == prob.ny() - 1) ? 0.5 : 1.0;
        const int nid = prob.node_id(prob.nelx, j);
        prob.f_ext[static_cast<std::size_t>(2 * nid + 1)] = tip_force_y * (w / w_sum);
    }

    return prob;
}

inline void assemble_stvk_internal_force(
    const NonlinearFemProblem& prob,
    const std::vector<double>& u,
    std::vector<double>& f_int,
    double& min_det_F,
    double& max_green_strain,
    double& strain_energy) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    f_int.assign(ndof, 0.0);
    min_det_F = std::numeric_limits<double>::infinity();
    max_green_strain = 0.0;
    strain_energy = 0.0;

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double inv_dx2 = 2.0 / dx;
    const double inv_dy2 = 2.0 / dy;
    const double dV = 0.25 * dx * dy * prob.thickness;
    const double lam = prob.lambda();
    const double mu = prob.mu();

    constexpr double kGp = 0.57735026918962576451; // 1 / sqrt(3)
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

            double ux[4], uy[4];
            for (int a = 0; a < 4; ++a) {
                ux[a] = u[static_cast<std::size_t>(2 * nodes[a])];
                uy[a] = u[static_cast<std::size_t>(2 * nodes[a] + 1)];
            }

            double fe_x[4] = {0.0, 0.0, 0.0, 0.0};
            double fe_y[4] = {0.0, 0.0, 0.0, 0.0};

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

                    // Deformation gradient F = I + grad_X(u)
                    const double F00 = 1.0 + H00;
                    const double F01 = H01;
                    const double F10 = H10;
                    const double F11 = 1.0 + H11;
                    const double detF = F00 * F11 - F01 * F10;
                    min_det_F = std::min(min_det_F, detF);

                    // Green-Lagrange strain E = 0.5 * (F^T F - I)
                    const double E00 = 0.5 * (F00 * F00 + F10 * F10 - 1.0);
                    const double E11 = 0.5 * (F01 * F01 + F11 * F11 - 1.0);
                    const double E01 = 0.5 * (F00 * F01 + F10 * F11);
                    const double e_norm = std::sqrt(E00 * E00 + E11 * E11 + 2.0 * E01 * E01);
                    max_green_strain = std::max(max_green_strain, e_norm);

                    // 2nd Piola-Kirchhoff stress S = lambda * tr(E) * I + 2 * mu * E
                    const double trE = E00 + E11;
                    const double S00 = lam * trE + 2.0 * mu * E00;
                    const double S11 = lam * trE + 2.0 * mu * E11;
                    const double S01 = 2.0 * mu * E01;

                    // Strain energy density W = 0.5 * S : E
                    strain_energy += 0.5 * (S00 * E00 + S11 * E11 + 2.0 * S01 * E01) * dV;

                    // 1st Piola-Kirchhoff stress P = F * S
                    const double P00 = F00 * S00 + F01 * S01;
                    const double P01 = F00 * S01 + F01 * S11;
                    const double P10 = F10 * S00 + F11 * S01;
                    const double P11 = F10 * S01 + F11 * S11;

                    for (int a = 0; a < 4; ++a) {
                        fe_x[a] += (P00 * dNdX[a] + P01 * dNdY[a]) * dV;
                        fe_y[a] += (P10 * dNdX[a] + P11 * dNdY[a]) * dV;
                    }
                }
            }

            for (int a = 0; a < 4; ++a) {
                f_int[static_cast<std::size_t>(2 * nodes[a])] += fe_x[a];
                f_int[static_cast<std::size_t>(2 * nodes[a] + 1)] += fe_y[a];
            }
        }
    }
}

struct NonlinearFemVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double max_fixed_bc_err = std::numeric_limits<double>::infinity();
    double min_det_F = 0.0;
    double max_green_strain = 0.0;
    double strain_energy = 0.0;
    double tip_ux = 0.0;
    double tip_uy = 0.0;
};

[[nodiscard]] inline NonlinearFemVerificationResult verify_nonlinear_fem(
    const NonlinearFemProblem& prob,
    const std::vector<double>& u,
    double res_tol = 1e-10,
    double bc_tol = 1e-13) {
    NonlinearFemVerificationResult res{};
    if (prob.nelx < 1 || prob.nely < 1 || prob.L <= 0.0 || prob.H <= 0.0 ||
        prob.thickness <= 0.0 || prob.E_mod <= 0.0 || prob.nu < 0.0 || prob.nu >= 0.5) {
        return res;
    }

    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    if (u.size() != ndof || prob.fixed_dof.size() != ndof || prob.f_ext.size() != ndof) {
        return res;
    }

    for (std::size_t d = 0; d < ndof; ++d) {
        if (!std::isfinite(u[d]) || !std::isfinite(prob.f_ext[d])) {
            return res;
        }
    }

    std::vector<double> f_int;
    double min_det_F = 0.0;
    double max_e = 0.0;
    double W = 0.0;
    assemble_stvk_internal_force(prob, u, f_int, min_det_F, max_e, W);

    double max_res = 0.0;
    double max_bc = 0.0;
    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] != 0) {
            max_bc = std::max(max_bc, std::abs(u[d]));
        } else {
            max_res = std::max(max_res, std::abs(f_int[d] - prob.f_ext[d]));
        }
    }

    const int tip_mid = prob.node_id(prob.nelx, prob.nely / 2);
    res.residual_inf = max_res;
    res.max_fixed_bc_err = max_bc;
    res.min_det_F = min_det_F;
    res.max_green_strain = max_e;
    res.strain_energy = W;
    res.tip_ux = u[static_cast<std::size_t>(2 * tip_mid)];
    res.tip_uy = u[static_cast<std::size_t>(2 * tip_mid + 1)];

    res.passed = std::isfinite(max_res) && std::isfinite(max_bc) &&
                 std::isfinite(min_det_F) && (min_det_F > 0.0) &&
                 (max_res < res_tol) && (max_bc < bc_tol);
    return res;
}

} // namespace northstar::oracle
