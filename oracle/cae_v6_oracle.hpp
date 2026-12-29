#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// 1. 2D Airfoil Linear-Vortex Panel Potential Flow Oracle
//    - Independently generates exact closed-TE NACA 4-digit airfoil geometry
//    - Independently builds exact linear-vortex normal (A) and tangential (T)
//      influence matrices across all N panels (N+1 nodal vortex strengths)
//    - Verifies exact no-penetration flow tangency ||v_n||_inf / U_inf < 1e-11
//    - Verifies exact Kutta trailing-edge condition |gamma_1 + gamma_N| < 1e-11
//      (0-indexed: |gamma[0] + gamma[N]| / U_inf < 1e-11)
//    - Verifies exact Kutta-Joukowsky lift coefficient C_L = 2*Gamma/(U_inf*c)
//      and Bernoulli surface pressure coefficient C_p(x/c) = 1 - (V_t/U_inf)^2
// ============================================================================

struct AirfoilPanelProblem {
    int n_panels = 120;      // even number of panels (>= 16)
    double camber_m = 0.0;   // max camber / chord (0.00 for NACA 0012, 0.02 for NACA 2412)
    double camber_p = 0.0;   // location of max camber / chord (0.00 or 0.40)
    double thickness_t = 0.12; // max thickness / chord (0.12 for 12% airfoil)
    double chord = 1.0;      // chord length c (m)
    double alpha_deg = 4.0;  // angle of attack (degrees)
    double U_inf = 1.0;      // freestream speed (m/s)
};

[[nodiscard]] inline AirfoilPanelProblem make_naca_airfoil(
    int n_panels,
    double camber_m,
    double camber_p,
    double thickness_t,
    double alpha_deg,
    double chord = 1.0,
    double U_inf = 1.0) noexcept {
    AirfoilPanelProblem prob{};
    prob.n_panels = n_panels;
    prob.camber_m = camber_m;
    prob.camber_p = camber_p;
    prob.thickness_t = thickness_t;
    prob.chord = chord;
    prob.alpha_deg = alpha_deg;
    prob.U_inf = U_inf;
    return prob;
}

[[nodiscard]] inline AirfoilPanelProblem make_naca0012(
    int n_panels = 120,
    double alpha_deg = 4.0) noexcept {
    return make_naca_airfoil(n_panels, 0.0, 0.0, 0.12, alpha_deg, 1.0, 1.0);
}

[[nodiscard]] inline AirfoilPanelProblem make_naca2412(
    int n_panels = 120,
    double alpha_deg = 4.0) noexcept {
    return make_naca_airfoil(n_panels, 0.02, 0.40, 0.12, alpha_deg, 1.0, 1.0);
}

struct AirfoilGeometry {
    int n_panels = 0;
    std::vector<double> x;   // N+1 nodes, clockwise: TE(lower) -> LE -> TE(upper)
    std::vector<double> y;   // N+1 nodes
    std::vector<double> xc;  // N panel collocation midpoints
    std::vector<double> yc;  // N panel collocation midpoints
    std::vector<double> S;   // N panel lengths
    std::vector<double> phi; // N panel angles atan2(dy, dx)
    std::vector<double> tx;  // N unit tangent x
    std::vector<double> ty;  // N unit tangent y
    std::vector<double> nx;  // N outward unit normal x (-sin(phi))
    std::vector<double> ny;  // N outward unit normal y (+cos(phi))
};

[[nodiscard]] inline AirfoilGeometry build_naca_geometry(const AirfoilPanelProblem& prob) {
    constexpr double kPi = 3.14159265358979323846;
    const int N = prob.n_panels;
    const int half = N / 2;
    const double c = prob.chord;
    const double m = prob.camber_m;
    const double p = prob.camber_p;
    const double t = prob.thickness_t;

    AirfoilGeometry g{};
    g.n_panels = N;
    g.x.resize(static_cast<std::size_t>(N + 1), 0.0);
    g.y.resize(static_cast<std::size_t>(N + 1), 0.0);

    auto eval_section = [&](double xc_norm, double& yt, double& yc, double& dyc_dx) {
        const double x2 = xc_norm * xc_norm;
        const double x3 = x2 * xc_norm;
        const double x4 = x2 * x2;
        // Closed-trailing-edge NACA 4-digit thickness distribution (c4 = -0.1036)
        yt = 5.0 * t * c *
             (0.2969 * std::sqrt(std::max(0.0, xc_norm)) - 0.1260 * xc_norm -
              0.3516 * x2 + 0.2843 * x3 - 0.1036 * x4);
        if (m > 0.0 && p > 0.0 && p < 1.0) {
            if (xc_norm < p) {
                yc = c * (m / (p * p)) * (2.0 * p * xc_norm - x2);
                dyc_dx = (2.0 * m / (p * p)) * (p - xc_norm);
            } else {
                const double omp = 1.0 - p;
                yc = c * (m / (omp * omp)) * ((1.0 - 2.0 * p) + 2.0 * p * xc_norm - x2);
                dyc_dx = (2.0 * m / (omp * omp)) * (p - xc_norm);
            }
        } else {
            yc = 0.0;
            dyc_dx = 0.0;
        }
    };

    // Lower surface: k = 0 (TE, xc=1) -> k = half (LE, xc=0)
    for (int k = 0; k <= half; ++k) {
        const double beta = kPi * static_cast<double>(k) / static_cast<double>(half);
        const double xc_norm = 0.5 * (1.0 + std::cos(beta));
        double yt = 0.0, yc = 0.0, dyc_dx = 0.0;
        eval_section(xc_norm, yt, yc, dyc_dx);
        const double theta = std::atan(dyc_dx);
        g.x[static_cast<std::size_t>(k)] = xc_norm * c + yt * std::sin(theta);
        g.y[static_cast<std::size_t>(k)] = yc - yt * std::cos(theta);
    }
    // Enforce exact leading-edge & trailing-edge closure
    g.x[0] = c;
    g.y[0] = 0.0;
    g.x[static_cast<std::size_t>(half)] = 0.0;
    g.y[static_cast<std::size_t>(half)] = 0.0;

    // Upper surface: k = half + 1 -> k = N (TE, xc=1)
    for (int k = 1; k <= half; ++k) {
        const double beta = kPi * static_cast<double>(k) / static_cast<double>(half);
        const double xc_norm = 0.5 * (1.0 - std::cos(beta));
        double yt = 0.0, yc = 0.0, dyc_dx = 0.0;
        eval_section(xc_norm, yt, yc, dyc_dx);
        const double theta = std::atan(dyc_dx);
        const std::size_t idx = static_cast<std::size_t>(half + k);
        g.x[idx] = xc_norm * c - yt * std::sin(theta);
        g.y[idx] = yc + yt * std::cos(theta);
    }
    g.x[static_cast<std::size_t>(N)] = c;
    g.y[static_cast<std::size_t>(N)] = 0.0;

    const std::size_t sN = static_cast<std::size_t>(N);
    g.xc.resize(sN, 0.0);
    g.yc.resize(sN, 0.0);
    g.S.resize(sN, 0.0);
    g.phi.resize(sN, 0.0);
    g.tx.resize(sN, 0.0);
    g.ty.resize(sN, 0.0);
    g.nx.resize(sN, 0.0);
    g.ny.resize(sN, 0.0);

    for (int i = 0; i < N; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        const double dx = g.x[si + 1] - g.x[si];
        const double dy = g.y[si + 1] - g.y[si];
        const double len = std::hypot(dx, dy);
        const double ph = std::atan2(dy, dx);
        g.xc[si] = 0.5 * (g.x[si] + g.x[si + 1]);
        g.yc[si] = 0.5 * (g.y[si] + g.y[si + 1]);
        g.S[si] = len;
        g.phi[si] = ph;
        g.tx[si] = std::cos(ph);
        g.ty[si] = std::sin(ph);
        g.nx[si] = -std::sin(ph);
        g.ny[si] = std::cos(ph);
    }
    return g;
}

// Independently builds exact linear-vortex normal influence matrix A ((N+1)x(N+1))
// and tangential influence matrix T (N x (N+1)).
inline void build_vortex_panel_influence(
    const AirfoilGeometry& g,
    std::vector<double>& A_normal,
    std::vector<double>& T_tangent) {
    constexpr double kInvTwoPi = 1.0 / (2.0 * 3.14159265358979323846);
    const int N = g.n_panels;
    const std::size_t M = static_cast<std::size_t>(N + 1);
    A_normal.assign(M * M, 0.0);
    T_tangent.assign(static_cast<std::size_t>(N) * M, 0.0);

    for (int i = 0; i < N; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        const double xci = g.xc[si];
        const double yci = g.yc[si];
        const double nxi = g.nx[si];
        const double nyi = g.ny[si];
        const double txi = g.tx[si];
        const double tyi = g.ty[si];
        const std::size_t row = si * M;

        for (int j = 0; j < N; ++j) {
            const std::size_t sj = static_cast<std::size_t>(j);
            double up_a = 0.0, wp_a = 0.0, up_b = 0.0, wp_b = 0.0;

            if (i == j) {
                // Exact analytical self-influence at panel midpoint (z_p -> 0+)
                up_a = 0.25;
                up_b = 0.25;
                wp_a = -kInvTwoPi;
                wp_b = kInvTwoPi;
            } else {
                const double dx = xci - g.x[sj];
                const double dy = yci - g.y[sj];
                const double cph = g.tx[sj];
                const double sph = g.ty[sj];
                const double S = g.S[sj];

                const double xp = dx * cph + dy * sph;
                const double zp = -dx * sph + dy * cph;
                const double r1_sq = xp * xp + zp * zp;
                const double r2_sq = (xp - S) * (xp - S) + zp * zp;
                const double dtheta = std::atan2(zp, xp - S) - std::atan2(zp, xp);
                const double L12 = 0.5 * std::log(r2_sq / r1_sq);
                const double fac = kInvTwoPi / S;

                up_b = fac * (xp * dtheta + zp * L12);
                wp_b = fac * (xp * L12 - zp * dtheta + S);
                up_a = fac * ((S - xp) * dtheta - zp * L12);
                wp_a = fac * ((S - xp) * L12 + zp * dtheta - S);
            }

            const double cph = g.tx[sj];
            const double sph = g.ty[sj];
            const double u_a = up_a * cph - wp_a * sph;
            const double v_a = up_a * sph + wp_a * cph;
            const double u_b = up_b * cph - wp_b * sph;
            const double v_b = up_b * sph + wp_b * cph;

            A_normal[row + sj] += u_a * nxi + v_a * nyi;
            A_normal[row + sj + 1] += u_b * nxi + v_b * nyi;
            T_tangent[row + sj] += u_a * txi + v_a * tyi;
            T_tangent[row + sj + 1] += u_b * txi + v_b * tyi;
        }
    }

    // Row N: Exact Kutta trailing-edge condition gamma[0] + gamma[N] = 0
    const std::size_t kutta_row = static_cast<std::size_t>(N) * M;
    A_normal[kutta_row + 0] = 1.0;
    A_normal[kutta_row + static_cast<std::size_t>(N)] = 1.0;
}

struct AirfoilVerificationResult {
    bool passed = false;
    double vn_residual_inf = std::numeric_limits<double>::infinity();
    double kutta_err = std::numeric_limits<double>::infinity();
    double cl_exact = 0.0;
    double cl_err = std::numeric_limits<double>::infinity();
    double cp_err_inf = std::numeric_limits<double>::infinity();
    double cl_thin_airfoil = 0.0;
    double thickness_factor = 1.0;
    double cp_min = 0.0;
};

[[nodiscard]] inline AirfoilVerificationResult verify_airfoil_panel(
    const AirfoilPanelProblem& prob,
    const std::vector<double>& gamma,
    const std::vector<double>& Cp,
    double C_L,
    double tol = 1e-11) {
    AirfoilVerificationResult res{};
    if (prob.n_panels < 16 || (prob.n_panels % 2) != 0 ||
        !std::isfinite(prob.chord) || prob.chord <= 0.0 ||
        !std::isfinite(prob.U_inf) || prob.U_inf <= 0.0 ||
        !std::isfinite(prob.alpha_deg) ||
        !std::isfinite(prob.thickness_t) || prob.thickness_t <= 0.0 || prob.thickness_t >= 0.45 ||
        !std::isfinite(prob.camber_m) || prob.camber_m < 0.0 ||
        !std::isfinite(prob.camber_p) || !std::isfinite(C_L)) {
        return res;
    }

    const int N = prob.n_panels;
    const std::size_t sN = static_cast<std::size_t>(N);
    const std::size_t M = sN + 1;
    if (gamma.size() != M || Cp.size() != sN) {
        return res;
    }
    for (double v : gamma) {
        if (!std::isfinite(v)) return res;
    }
    for (double v : Cp) {
        if (!std::isfinite(v)) return res;
    }

    const AirfoilGeometry g = build_naca_geometry(prob);
    std::vector<double> A, T;
    build_vortex_panel_influence(g, A, T);

    constexpr double kPi = 3.14159265358979323846;
    const double alpha = prob.alpha_deg * (kPi / 180.0);
    const double ux_inf = prob.U_inf * std::cos(alpha);
    const double uy_inf = prob.U_inf * std::sin(alpha);

    double max_vn = 0.0;
    double max_cp_err = 0.0;
    double cp_min = std::numeric_limits<double>::infinity();
    double Gamma = 0.0;

    for (int i = 0; i < N; ++i) {
        const std::size_t si = static_cast<std::size_t>(i);
        const std::size_t row = si * M;
        double vn_ind = 0.0;
        double vt_ind = 0.0;
        for (std::size_t k = 0; k < M; ++k) {
            vn_ind += A[row + k] * gamma[k];
            vt_ind += T[row + k] * gamma[k];
        }
        const double vn_tot = (ux_inf * g.nx[si] + uy_inf * g.ny[si]) + vn_ind;
        const double vt_tot = (ux_inf * g.tx[si] + uy_inf * g.ty[si]) + vt_ind;
        max_vn = std::max(max_vn, std::abs(vn_tot) / prob.U_inf);

        const double ratio = vt_tot / prob.U_inf;
        const double cp_ex = 1.0 - ratio * ratio;
        max_cp_err = std::max(max_cp_err, std::abs(Cp[si] - cp_ex));
        cp_min = std::min(cp_min, cp_ex);

        Gamma += 0.5 * (gamma[si] + gamma[si + 1]) * g.S[si];
    }

    const double kutta = std::abs(gamma[0] + gamma[sN]) / prob.U_inf;
    const double cl_ex = 2.0 * Gamma / (prob.U_inf * prob.chord);
    const double cl_err = std::abs(C_L - cl_ex);
    const double cl_thin = 2.0 * kPi * std::sin(alpha);

    res.vn_residual_inf = max_vn;
    res.kutta_err = kutta;
    res.cl_exact = cl_ex;
    res.cl_err = cl_err;
    res.cp_err_inf = max_cp_err;
    res.cl_thin_airfoil = cl_thin;
    res.thickness_factor = (prob.camber_m == 0.0 && std::abs(cl_thin) > 1e-6) ? (cl_ex / cl_thin) : 1.0;
    res.cp_min = cp_min;
    res.passed = std::isfinite(max_vn) && std::isfinite(kutta) &&
                 std::isfinite(cl_err) && std::isfinite(max_cp_err) &&
                 (max_vn < tol) && (kutta < tol) &&
                 (cl_err < tol) && (max_cp_err < tol);
    return res;
}

// ============================================================================
// 2. 2D Acoustic / Ultrasonic NDT Wave Equation Oracle
//    PDE:   (1 / c(x,y)^2) * p_tt = laplacian(p)   with Dirichlet walls p = 0
//    - Verifies strict CFL stability: c_max * dt / min(dx, dy) < 1 / sqrt(2)
//    - Verifies exact Dirichlet rigid-wall BC (< 1e-13)
//    - Verifies exact discrete symplectic leapfrog wave-energy conservation
//      E^{n+1/2} = 0.5 * dx * dy * [ sum (1/c^2) ((p^{n+1}-p^n)/dt)^2
//                                  + <grad_h p^{n+1}, grad_h p^n> ]
//      (|E(T) - E(0)| / E(0) < 1e-11 over 400 steps!)
// ============================================================================

struct AcousticWave2DProblem {
    int nx = 128;
    int ny = 128;
    double Lx = 1.0;
    double Ly = 1.0;
    double dt = 0.0;
    int steps = 400;

    std::vector<double> c;           // size nx*ny, positive wave speed c(x,y) > 0
    std::vector<double> p_init_prev; // size nx*ny, p^0 (0 on Dirichlet walls)
    std::vector<double> p_init_curr; // size nx*ny, p^1 (0 on Dirichlet walls)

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

[[nodiscard]] inline AcousticWave2DProblem make_ultrasonic_ndt_2d(
    int nx = 128,
    int ny = 128,
    int steps = 400,
    double cfl_ratio = 0.50,
    double c_host = 1.0,
    double c_inclusion = 0.55) {
    AcousticWave2DProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 1.0;
    prob.Ly = 1.0;
    prob.steps = steps;

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double c_max = std::max(c_host, c_inclusion);
    prob.dt = cfl_ratio * std::min(dx, dy) / c_max;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.c.assign(n, c_host);
    prob.p_init_prev.assign(n, 0.0);
    prob.p_init_curr.assign(n, 0.0);

    constexpr double kPi = 3.14159265358979323846;
    for (int j = 0; j < ny; ++j) {
        const double y = static_cast<double>(j) * dy;
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(i) * dx;
            const std::size_t id = prob.idx(i, j);

            // Heterogeneous circular ultrasonic NDT inclusion centered at (0.62, 0.50), r = 0.12
            const double rx = x - 0.62;
            const double ry = y - 0.50;
            if (rx * rx + ry * ry <= 0.12 * 0.12) {
                prob.c[id] = c_inclusion;
            }

            if (i > 0 && i < nx - 1 && j > 0 && j < ny - 1) {
                // Smoothly windowed Gaussian ultrasonic pulse vanishing strictly on Dirichlet walls
                const double px = x - 0.30;
                const double py = y - 0.50;
                const double env = std::sin(kPi * x / prob.Lx) * std::sin(kPi * y / prob.Ly);
                prob.p_init_prev[id] = env * std::exp(-(px * px + py * py) / (2.0 * 0.055 * 0.055));
            }
        }
    }

    // Exact 2nd-order Taylor initial step for zero initial velocity (p_t(0) = 0)
    const double inv_dx2 = 1.0 / (dx * dx);
    const double inv_dy2 = 1.0 / (dy * dy);
    for (int j = 1; j < ny - 1; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double p0 = prob.p_init_prev[id];
            const double lap =
                (prob.p_init_prev[prob.idx(i + 1, j)] - 2.0 * p0 + prob.p_init_prev[prob.idx(i - 1, j)]) * inv_dx2 +
                (prob.p_init_prev[prob.idx(i, j + 1)] - 2.0 * p0 + prob.p_init_prev[prob.idx(i, j - 1)]) * inv_dy2;
            const double cdt = prob.c[id] * prob.dt;
            prob.p_init_curr[id] = p0 + 0.5 * (cdt * cdt) * lap;
        }
    }
    return prob;
}

[[nodiscard]] inline double compute_acoustic_symplectic_energy(
    const AcousticWave2DProblem& prob,
    const std::vector<double>& p_prev,
    const std::vector<double>& p_curr) noexcept {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double inv_dt2 = 1.0 / (prob.dt * prob.dt);
    const double inv_dx2 = 1.0 / (dx * dx);
    const double inv_dy2 = 1.0 / (dy * dy);

    double ke = 0.0;
    for (int j = 1; j < ny - 1; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double dp = p_curr[id] - p_prev[id];
            const double c_val = prob.c[id];
            ke += (dp * dp) * inv_dt2 / (c_val * c_val);
        }
    }

    double pe_x = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx - 1; ++i) {
            const std::size_t id = prob.idx(i, j);
            const std::size_t id_e = id + 1;
            pe_x += (p_curr[id_e] - p_curr[id]) * (p_prev[id_e] - p_prev[id]) * inv_dx2;
        }
    }

    double pe_y = 0.0;
    for (int j = 0; j < ny - 1; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const std::size_t id_n = prob.idx(i, j + 1);
            pe_y += (p_curr[id_n] - p_curr[id]) * (p_prev[id_n] - p_prev[id]) * inv_dy2;
        }
    }

    return 0.5 * dx * dy * (ke + pe_x + pe_y);
}

struct AcousticVerificationResult {
    bool passed = false;
    double cfl_number = std::numeric_limits<double>::infinity();
    double cfl_limit = 0.70710678118654752440; // 1 / sqrt(2)
    double cfl_2d = std::numeric_limits<double>::infinity();
    double dirichlet_bc_err_inf = std::numeric_limits<double>::infinity();
    double energy_init = 0.0;
    double energy_final = 0.0;
    double energy_rel_err = std::numeric_limits<double>::infinity();
    double max_p_abs = 0.0;
};

[[nodiscard]] inline AcousticVerificationResult verify_acoustic_wave_2d(
    const AcousticWave2DProblem& prob,
    const std::vector<double>& p_prev_final,
    const std::vector<double>& p_curr_final,
    double energy_tol = 1e-11,
    double bc_tol = 1e-13) {
    AcousticVerificationResult res{};
    if (prob.nx < 16 || prob.ny < 16 ||
        !std::isfinite(prob.Lx) || prob.Lx <= 0.0 ||
        !std::isfinite(prob.Ly) || prob.Ly <= 0.0 ||
        !std::isfinite(prob.dt) || prob.dt <= 0.0 ||
        prob.steps < 1) {
        return res;
    }

    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (prob.c.size() != n || prob.p_init_prev.size() != n || prob.p_init_curr.size() != n ||
        p_prev_final.size() != n || p_curr_final.size() != n) {
        return res;
    }

    double c_max = 0.0;
    double max_p = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        if (!std::isfinite(prob.c[k]) || prob.c[k] <= 0.0 ||
            !std::isfinite(prob.p_init_prev[k]) || !std::isfinite(prob.p_init_curr[k]) ||
            !std::isfinite(p_prev_final[k]) || !std::isfinite(p_curr_final[k])) {
            return res;
        }
        c_max = std::max(c_max, prob.c[k]);
        max_p = std::max(max_p, std::abs(p_curr_final[k]));
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double cfl = c_max * prob.dt / std::min(dx, dy);
    const double cfl_limit = 1.0 / std::sqrt(2.0);
    const double cfl_2d = c_max * prob.dt * std::hypot(1.0 / dx, 1.0 / dy);

    res.cfl_number = cfl;
    res.cfl_limit = cfl_limit;
    res.cfl_2d = cfl_2d;
    res.max_p_abs = max_p;

    if (!(cfl < cfl_limit) || !(cfl_2d < 1.0)) {
        return res;
    }

    // Strict Dirichlet rigid-wall BC check (p = 0 on all 4 outer walls)
    double bc_err = 0.0;
    for (int i = 0; i < prob.nx; ++i) {
        const std::size_t bot = prob.idx(i, 0);
        const std::size_t top = prob.idx(i, prob.ny - 1);
        bc_err = std::max({bc_err,
                           std::abs(p_prev_final[bot]), std::abs(p_curr_final[bot]),
                           std::abs(p_prev_final[top]), std::abs(p_curr_final[top])});
    }
    for (int j = 0; j < prob.ny; ++j) {
        const std::size_t lft = prob.idx(0, j);
        const std::size_t rgt = prob.idx(prob.nx - 1, j);
        bc_err = std::max({bc_err,
                           std::abs(p_prev_final[lft]), std::abs(p_curr_final[lft]),
                           std::abs(p_prev_final[rgt]), std::abs(p_curr_final[rgt])});
    }
    res.dirichlet_bc_err_inf = bc_err;

    const double E0 = compute_acoustic_symplectic_energy(prob, prob.p_init_prev, prob.p_init_curr);
    const double ET = compute_acoustic_symplectic_energy(prob, p_prev_final, p_curr_final);
    res.energy_init = E0;
    res.energy_final = ET;
    if (!std::isfinite(E0) || !std::isfinite(ET) || E0 <= 0.0 || ET <= 0.0) {
        return res;
    }
    const double rel_err = std::abs(ET - E0) / E0;
    res.energy_rel_err = rel_err;

    res.passed = std::isfinite(bc_err) && std::isfinite(rel_err) &&
                 (cfl < cfl_limit) && (cfl_2d < 1.0) &&
                 (bc_err < bc_tol) && (rel_err < energy_tol);
    return res;
}

} // namespace northstar::oracle
