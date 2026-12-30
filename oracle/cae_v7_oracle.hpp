#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// 1. D2Q9 Lattice-Boltzmann Navier-Stokes Oracle (v17)
//    - Independently verifies exact analytical Poiseuille parabolic profile:
//        u_x(y) = 4 * u_max * y * (H - y) / H^2   (L2 & L_inf < 1e-4)
//    - Independently verifies exact discrete mass conservation:
//        |sum rho(t) - sum rho(0)| / sum rho(0) < 1e-13
//    - Independently verifies Re=100 circular-cylinder Karman vortex shedding:
//        St in [0.14, 0.22], C_d > 0, oscillating C_l(t) with alternating signs
// ============================================================================

struct LbmPoiseuilleProblem {
    int nx = 32;
    int ny = 32;
    int steps = 8000;
    double nu = 0.15;       // kinematic viscosity in lattice units
    double u_max = 0.05;    // target centerline velocity (Ma << 0.3)
    double rho0 = 1.0;      // initial uniform density

    [[nodiscard]] double tau() const noexcept { return 3.0 * nu + 0.5; }
    [[nodiscard]] double body_force_x() const noexcept {
        const double H = static_cast<double>(ny);
        return 8.0 * nu * u_max / (H * H);
    }
    [[nodiscard]] double initial_mass() const noexcept {
        return rho0 * static_cast<double>(nx) * static_cast<double>(ny);
    }
};

[[nodiscard]] inline LbmPoiseuilleProblem make_lbm_poiseuille(
    int nx = 32,
    int ny = 32,
    int steps = 8000,
    double nu = 0.15,
    double u_max = 0.05) noexcept {
    LbmPoiseuilleProblem p{};
    p.nx = nx;
    p.ny = ny;
    p.steps = steps;
    p.nu = nu;
    p.u_max = u_max;
    p.rho0 = 1.0;
    return p;
}

struct LbmPoiseuilleVerification {
    bool passed = false;
    double l2_rel_err = std::numeric_limits<double>::infinity();
    double linf_rel_err = std::numeric_limits<double>::infinity();
    double uy_inf_rel = std::numeric_limits<double>::infinity();
    double mass_rel_err = std::numeric_limits<double>::infinity();
    double min_rho = 0.0;
    double u_center_measured = 0.0;
};

[[nodiscard]] inline LbmPoiseuilleVerification verify_lbm_poiseuille(
    const LbmPoiseuilleProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    double tol_profile = 1e-4,
    double tol_mass = 1e-13) noexcept {
    LbmPoiseuilleVerification res{};
    if (prob.nx < 4 || prob.ny < 8 || prob.u_max <= 0.0 || prob.nu <= 0.0) {
        return res;
    }
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (rho.size() != n || ux.size() != n || uy.size() != n) {
        return res;
    }

    double sum_rho = 0.0;
    double min_rho = std::numeric_limits<double>::infinity();
    double sum_sq_err = 0.0;
    double sum_sq_exact = 0.0;
    double max_abs_err = 0.0;
    double max_uy = 0.0;

    const double H = static_cast<double>(prob.ny);
    for (int j = 0; j < prob.ny; ++j) {
        const double y = static_cast<double>(j) + 0.5;
        const double u_exact = 4.0 * prob.u_max * y * (H - y) / (H * H);
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t idx =
                static_cast<std::size_t>(j) * static_cast<std::size_t>(prob.nx) +
                static_cast<std::size_t>(i);
            const double r = rho[idx];
            const double vx = ux[idx];
            const double vy = uy[idx];
            if (!std::isfinite(r) || !std::isfinite(vx) || !std::isfinite(vy) || r <= 0.0) {
                return res;
            }
            sum_rho += r;
            min_rho = std::min(min_rho, r);
            const double diff = vx - u_exact;
            sum_sq_err += diff * diff;
            sum_sq_exact += u_exact * u_exact;
            max_abs_err = std::max(max_abs_err, std::abs(diff));
            max_uy = std::max(max_uy, std::abs(vy));
        }
    }

    const int j_mid = prob.ny / 2;
    const int i_mid = prob.nx / 2;
    res.u_center_measured =
        ux[static_cast<std::size_t>(j_mid) * static_cast<std::size_t>(prob.nx) +
           static_cast<std::size_t>(i_mid)];
    res.min_rho = min_rho;
    res.l2_rel_err = std::sqrt(sum_sq_err / std::max(sum_sq_exact, 1e-30));
    res.linf_rel_err = max_abs_err / prob.u_max;
    res.uy_inf_rel = max_uy / prob.u_max;
    res.mass_rel_err = std::abs(sum_rho - prob.initial_mass()) / prob.initial_mass();

    res.passed = (res.l2_rel_err < tol_profile) &&
                 (res.linf_rel_err < tol_profile) &&
                 (res.uy_inf_rel < tol_profile) &&
                 (res.mass_rel_err < tol_mass) &&
                 (res.min_rho > 0.5 * prob.rho0);
    return res;
}

struct LbmKarmanProblem {
    int nx = 240;
    int ny = 64;
    int steps = 7000;
    int transient_steps = 3000;
    double cx = 48.0;       // cylinder center x
    double cy = 32.3;       // slight asymmetry to trigger vortex shedding cleanly
    double diameter = 12.0; // cylinder diameter D
    double u_inlet = 0.06;  // inlet velocity U0 (low Mach Ma ~ 0.104)
    double reynolds = 100.0;
    double rho0 = 1.0;

    [[nodiscard]] double nu() const noexcept { return u_inlet * diameter / reynolds; }
    [[nodiscard]] double tau() const noexcept { return 3.0 * nu() + 0.5; }

    [[nodiscard]] bool is_solid(int i, int j) const noexcept {
        const double dx = static_cast<double>(i) - cx;
        const double dy = static_cast<double>(j) - cy;
        const double r = 0.5 * diameter;
        return (dx * dx + dy * dy) <= (r * r);
    }
};

[[nodiscard]] inline LbmKarmanProblem make_lbm_karman_re100(
    int nx = 240,
    int ny = 64,
    int steps = 7000,
    int transient_steps = 3000) noexcept {
    LbmKarmanProblem p{};
    p.nx = nx;
    p.ny = ny;
    p.steps = steps;
    p.transient_steps = transient_steps;
    p.cx = 0.20 * static_cast<double>(nx);
    p.cy = 0.50 * static_cast<double>(ny) + 0.3;
    p.diameter = std::max(8.0, std::round(static_cast<double>(ny) * (12.0 / 64.0)));
    p.u_inlet = 0.06;
    p.reynolds = 100.0;
    p.rho0 = 1.0;
    return p;
}

struct LbmKarmanVerification {
    bool passed = false;
    double strouhal = 0.0;
    double cd_mean = 0.0;
    double cl_rms = 0.0;
    double cl_min = 0.0;
    double cl_max = 0.0;
    double min_rho = 0.0;
    double solid_vel_inf = std::numeric_limits<double>::infinity();
    int zero_crossings = 0;
};

[[nodiscard]] inline LbmKarmanVerification verify_lbm_karman(
    const LbmKarmanProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& ux,
    const std::vector<double>& uy,
    const std::vector<double>& cd_history,
    const std::vector<double>& cl_history,
    double st_min = 0.14,
    double st_max = 0.22) noexcept {
    LbmKarmanVerification res{};
    if (prob.nx < 40 || prob.ny < 20 || prob.diameter <= 0.0 || prob.u_inlet <= 0.0) {
        return res;
    }
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (rho.size() != n || ux.size() != n || uy.size() != n) {
        return res;
    }
    if (cd_history.size() != cl_history.size() || cd_history.size() < 200) {
        return res;
    }

    double min_rho = std::numeric_limits<double>::infinity();
    double max_solid_v = 0.0;
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t idx =
                static_cast<std::size_t>(j) * static_cast<std::size_t>(prob.nx) +
                static_cast<std::size_t>(i);
            const double r = rho[idx];
            const double vx = ux[idx];
            const double vy = uy[idx];
            if (!std::isfinite(r) || !std::isfinite(vx) || !std::isfinite(vy)) {
                return res;
            }
            if (prob.is_solid(i, j)) {
                max_solid_v = std::max(max_solid_v, std::max(std::abs(vx), std::abs(vy)));
            } else {
                if (r <= 0.0) return res;
                min_rho = std::min(min_rho, r);
            }
        }
    }
    res.min_rho = min_rho;
    res.solid_vel_inf = max_solid_v;

    // Inspect post-transient window
    const std::size_t start_idx = (static_cast<std::size_t>(prob.transient_steps) < cd_history.size())
                                      ? static_cast<std::size_t>(prob.transient_steps)
                                      : cd_history.size() / 2;
    const std::size_t win = cd_history.size() - start_idx;
    if (win < 200) {
        return res;
    }

    double sum_cd = 0.0;
    double sum_cl = 0.0;
    double cl_min = std::numeric_limits<double>::infinity();
    double cl_max = -std::numeric_limits<double>::infinity();
    for (std::size_t k = start_idx; k < cd_history.size(); ++k) {
        const double cd = cd_history[k];
        const double cl = cl_history[k];
        if (!std::isfinite(cd) || !std::isfinite(cl)) {
            return res;
        }
        sum_cd += cd;
        sum_cl += cl;
        cl_min = std::min(cl_min, cl);
        cl_max = std::max(cl_max, cl);
    }
    const double cd_mean = sum_cd / static_cast<double>(win);
    const double cl_mean = sum_cl / static_cast<double>(win);

    double sum_cl_sq = 0.0;
    for (std::size_t k = start_idx; k < cl_history.size(); ++k) {
        const double d = cl_history[k] - cl_mean;
        sum_cl_sq += d * d;
    }
    const double cl_rms = std::sqrt(sum_cl_sq / static_cast<double>(win));

    // Independently measure dominant shedding frequency via Hann-windowed DFT peak
    constexpr double kTwoPi = 6.28318530717958647692;
    double best_power = -1.0;
    double best_st = 0.0;
    for (int s = 50; s <= 350; ++s) {
        const double st_cand = 0.001 * static_cast<double>(s);
        const double freq = st_cand * prob.u_inlet / prob.diameter;
        double re = 0.0;
        double im = 0.0;
        for (std::size_t k = 0; k < win; ++k) {
            const double w_hann = 0.5 * (1.0 - std::cos(kTwoPi * static_cast<double>(k) / static_cast<double>(win - 1)));
            const double val = (cl_history[start_idx + k] - cl_mean) * w_hann;
            const double ang = kTwoPi * freq * static_cast<double>(k);
            re += val * std::cos(ang);
            im += val * std::sin(ang);
        }
        const double power = re * re + im * im;
        if (power > best_power) {
            best_power = power;
            best_st = st_cand;
        }
    }

    // Count smoothed upward mean-crossings (15-step boxcar removes 2-step LBM parity ripple)
    int xings = 0;
    constexpr std::size_t kHalf = 7;
    if (win > 2 * kHalf + 2) {
        auto smooth_cl = [&](std::size_t idx) noexcept {
            double acc = 0.0;
            for (std::size_t m = idx - kHalf; m <= idx + kHalf; ++m) {
                acc += cl_history[m] - cl_mean;
            }
            return acc / static_cast<double>(2 * kHalf + 1);
        };
        double prev = smooth_cl(start_idx + kHalf);
        for (std::size_t k = start_idx + kHalf + 1; k + kHalf < cl_history.size(); ++k) {
            const double curr = smooth_cl(k);
            if (prev <= 0.0 && curr > 0.0) {
                ++xings;
            }
            prev = curr;
        }
    }

    res.strouhal = best_st;
    res.cd_mean = cd_mean;
    res.cl_rms = cl_rms;
    res.cl_min = cl_min;
    res.cl_max = cl_max;
    res.zero_crossings = xings;

    res.passed = (res.min_rho > 0.5 * prob.rho0) &&
                 (res.solid_vel_inf < 1e-12) &&
                 (res.cd_mean > 0.0 && res.cd_mean < 4.0) &&
                 (res.cl_rms > 0.02) &&
                 (res.cl_max > 0.02 && res.cl_min < -0.02) &&
                 (res.zero_crossings >= 2) &&
                 (res.strouhal >= st_min && res.strouhal <= st_max);
    return res;
}

// ============================================================================
// 2. Structural Buckling Eigenvalue Oracle (v18)
//    - Independently assembles exact 2-node Hermite cubic Euler-Bernoulli
//      column matrices (K_e, K_g) for pinned-pinned (K=1), fixed-free (K=2),
//      and fixed-fixed (K=0.5) boundary conditions.
//    - Independently assembles exact Bogner-Fox-Schmit C^1 bicubic Kirchhoff
//      plate matrices (K_e, K_g) for simply-supported rectangular/square plates.
//    - Verifies:
//        ||K_e phi_1 - lambda_1 K_g phi_1||_inf / ||K_e phi_1||_inf < 1e-11
//        lambda_1 > 0
//        Rayleigh quotient consistency < 1e-11
//        Euler P_cr = pi^2 E I / (K L)^2 match (< 1e-4)
//        Kirchhoff plate N_cr = 4 pi^2 D / b^2 match (< 1e-2)
// ============================================================================

enum class ColumnBC : int {
    PinnedPinned = 0, // K = 1.0: w(0)=0, w(L)=0
    FixedFree = 1,    // K = 2.0: w(0)=0, theta(0)=0
    FixedFixed = 2    // K = 0.5: w(0)=0, theta(0)=0, w(L)=0, theta(L)=0
};

struct BucklingColumnProblem {
    int n_elems = 16;
    double length = 2.0;    // L (m)
    double E = 210.0e9;     // Young's modulus (Pa)
    double I = 8.0e-6;      // second moment of area (m^4)
    ColumnBC bc = ColumnBC::PinnedPinned;

    [[nodiscard]] double k_factor() const noexcept {
        switch (bc) {
            case ColumnBC::PinnedPinned: return 1.0;
            case ColumnBC::FixedFree:    return 2.0;
            case ColumnBC::FixedFixed:   return 0.5;
        }
        return 1.0;
    }

    [[nodiscard]] double exact_euler_pcr() const noexcept {
        constexpr double kPi = 3.14159265358979323846;
        const double kl = k_factor() * length;
        return (kPi * kPi * E * I) / (kl * kl);
    }
};

[[nodiscard]] inline BucklingColumnProblem make_euler_column(
    ColumnBC bc,
    int n_elems = 16,
    double length = 2.0,
    double E = 210.0e9,
    double I = 8.0e-6) noexcept {
    BucklingColumnProblem p{};
    p.n_elems = n_elems;
    p.length = length;
    p.E = E;
    p.I = I;
    p.bc = bc;
    return p;
}

struct ReducedBucklingSystem {
    int ndof = 0;
    std::vector<double> Ke; // row-major ndof x ndof
    std::vector<double> Kg; // row-major ndof x ndof
};

[[nodiscard]] inline ReducedBucklingSystem assemble_column_buckling_system(
    const BucklingColumnProblem& prob) {
    ReducedBucklingSystem sys{};
    if (prob.n_elems < 2 || prob.length <= 0.0 || prob.E <= 0.0 || prob.I <= 0.0) {
        return sys;
    }

    const int n_nodes = prob.n_elems + 1;
    const int full_ndof = 2 * n_nodes;
    const double h = prob.length / static_cast<double>(prob.n_elems);
    const double h2 = h * h;
    const double h3 = h2 * h;
    const double c_e = (prob.E * prob.I) / h3;
    const double c_g = 1.0 / (30.0 * h);

    const double ke_loc[4][4] = {
        { 12.0 * c_e,   6.0 * h * c_e, -12.0 * c_e,   6.0 * h * c_e},
        {  6.0 * h * c_e, 4.0 * h2 * c_e, -6.0 * h * c_e, 2.0 * h2 * c_e},
        {-12.0 * c_e,  -6.0 * h * c_e,  12.0 * c_e,  -6.0 * h * c_e},
        {  6.0 * h * c_e, 2.0 * h2 * c_e, -6.0 * h * c_e, 4.0 * h2 * c_e}
    };

    const double kg_loc[4][4] = {
        { 36.0 * c_g,   3.0 * h * c_g, -36.0 * c_g,   3.0 * h * c_g},
        {  3.0 * h * c_g, 4.0 * h2 * c_g, -3.0 * h * c_g, -1.0 * h2 * c_g},
        {-36.0 * c_g,  -3.0 * h * c_g,  36.0 * c_g,  -3.0 * h * c_g},
        {  3.0 * h * c_g, -1.0 * h2 * c_g, -3.0 * h * c_g, 4.0 * h2 * c_g}
    };

    std::vector<bool> constrained(static_cast<std::size_t>(full_ndof), false);
    if (prob.bc == ColumnBC::PinnedPinned) {
        constrained[0] = true;                                    // w(0) = 0
        constrained[static_cast<std::size_t>(2 * prob.n_elems)] = true; // w(L) = 0
    } else if (prob.bc == ColumnBC::FixedFree) {
        constrained[0] = true; // w(0) = 0
        constrained[1] = true; // theta(0) = 0
    } else {
        constrained[0] = true;
        constrained[1] = true;
        constrained[static_cast<std::size_t>(2 * prob.n_elems)] = true;
        constrained[static_cast<std::size_t>(2 * prob.n_elems + 1)] = true;
    }

    std::vector<int> dof_map(static_cast<std::size_t>(full_ndof), -1);
    int free_count = 0;
    for (int d = 0; d < full_ndof; ++d) {
        if (!constrained[static_cast<std::size_t>(d)]) {
            dof_map[static_cast<std::size_t>(d)] = free_count++;
        }
    }

    sys.ndof = free_count;
    const std::size_t sz = static_cast<std::size_t>(free_count) * static_cast<std::size_t>(free_count);
    sys.Ke.assign(sz, 0.0);
    sys.Kg.assign(sz, 0.0);

    for (int e = 0; e < prob.n_elems; ++e) {
        const int g[4] = {2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3};
        for (int a = 0; a < 4; ++a) {
            const int ra = dof_map[static_cast<std::size_t>(g[a])];
            if (ra < 0) continue;
            for (int b = 0; b < 4; ++b) {
                const int cb = dof_map[static_cast<std::size_t>(g[b])];
                if (cb < 0) continue;
                const std::size_t idx =
                    static_cast<std::size_t>(ra) * static_cast<std::size_t>(free_count) +
                    static_cast<std::size_t>(cb);
                sys.Ke[idx] += ke_loc[a][b];
                sys.Kg[idx] += kg_loc[a][b];
            }
        }
    }
    return sys;
}

struct BucklingPlateProblem {
    int nx_elems = 6;       // elements along x (compression axis)
    int ny_elems = 6;       // elements along y
    double a = 1.0;         // length along x (m)
    double b = 1.0;         // width along y (m)
    double thickness = 0.01;// thickness t (m)
    double E = 210.0e9;     // Young's modulus (Pa)
    double nu = 0.30;       // Poisson's ratio

    [[nodiscard]] double flexural_rigidity_D() const noexcept {
        return (E * thickness * thickness * thickness) / (12.0 * (1.0 - nu * nu));
    }

    // Exact analytical uniaxial buckling load N_cr (N/m) for simply-supported rectangular plate
    [[nodiscard]] double exact_kirchhoff_ncr() const noexcept {
        constexpr double kPi = 3.14159265358979323846;
        const double ratio = a / b;
        double k_min = std::numeric_limits<double>::infinity();
        for (int m = 1; m <= 12; ++m) {
            const double md = static_cast<double>(m);
            const double term = (md / ratio) + (ratio / md);
            k_min = std::min(k_min, term * term);
        }
        return k_min * (kPi * kPi * flexural_rigidity_D()) / (b * b);
    }
};

[[nodiscard]] inline BucklingPlateProblem make_kirchhoff_square_plate(
    int n_elems = 6,
    double side = 1.0,
    double thickness = 0.01,
    double E = 210.0e9,
    double nu = 0.30) noexcept {
    BucklingPlateProblem p{};
    p.nx_elems = n_elems;
    p.ny_elems = n_elems;
    p.a = side;
    p.b = side;
    p.thickness = thickness;
    p.E = E;
    p.nu = nu;
    return p;
}

// 1D Hermite cubic basis functions on [0, h] integrated via exact 4-point Gauss-Legendre
struct Hermite1DMatrices {
    double M0[4][4]{}; // int N_i N_j ds
    double M1[4][4]{}; // int N_i' N_j' ds
    double M2[4][4]{}; // int N_i'' N_j'' ds
    double C[4][4]{};  // int N_i'' N_j ds
};

[[nodiscard]] inline Hermite1DMatrices build_hermite_1d_matrices(double h) noexcept {
    Hermite1DMatrices H{};
    // 4-point Gauss-Legendre on [-1, 1] (exact up to degree 7; cubic*cubic <= deg 6)
    constexpr double gp[4] = {
        -0.8611363115940526, -0.3399810435848563,
         0.3399810435848563,  0.8611363115940526
    };
    constexpr double gw[4] = {
         0.3478548451374538,  0.6521451548625461,
         0.6521451548625461,  0.3478548451374538
    };

    const double inv_h = 1.0 / h;
    const double inv_h2 = inv_h * inv_h;

    for (int q = 0; q < 4; ++q) {
        const double xi = 0.5 * (gp[q] + 1.0); // [0, 1]
        const double w = 0.5 * h * gw[q];
        const double xi2 = xi * xi;
        const double xi3 = xi2 * xi;

        // Basis: [w0, w0', w1, w1']
        const double N[4] = {
            1.0 - 3.0 * xi2 + 2.0 * xi3,
            h * (xi - 2.0 * xi2 + xi3),
            3.0 * xi2 - 2.0 * xi3,
            h * (-xi2 + xi3)
        };
        const double dN[4] = {
            inv_h * (-6.0 * xi + 6.0 * xi2),
            1.0 - 4.0 * xi + 3.0 * xi2,
            inv_h * (6.0 * xi - 6.0 * xi2),
            -2.0 * xi + 3.0 * xi2
        };
        const double ddN[4] = {
            inv_h2 * (-6.0 + 12.0 * xi),
            inv_h * (-4.0 + 6.0 * xi),
            inv_h2 * (6.0 - 12.0 * xi),
            inv_h * (-2.0 + 6.0 * xi)
        };

        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                H.M0[i][j] += w * N[i] * N[j];
                H.M1[i][j] += w * dN[i] * dN[j];
                H.M2[i][j] += w * ddN[i] * ddN[j];
                H.C[i][j]  += w * ddN[i] * N[j];
            }
        }
    }
    return H;
}

// Assemble Bogner-Fox-Schmit (BFS) 16-DOF C^1 bicubic Kirchhoff plate (K_e, K_g)
// Nodal DOFs: 4*node + {0: w, 1: wx, 2: wy, 3: wxy}
[[nodiscard]] inline ReducedBucklingSystem assemble_plate_buckling_system(
    const BucklingPlateProblem& prob) {
    ReducedBucklingSystem sys{};
    if (prob.nx_elems < 2 || prob.ny_elems < 2 ||
        prob.a <= 0.0 || prob.b <= 0.0 || prob.thickness <= 0.0 ||
        prob.E <= 0.0 || prob.nu <= -0.5 || prob.nu >= 0.5) {
        return sys;
    }

    const int nxn = prob.nx_elems + 1;
    const int nyn = prob.ny_elems + 1;
    const int full_ndof = 4 * nxn * nyn;
    const double hx = prob.a / static_cast<double>(prob.nx_elems);
    const double hy = prob.b / static_cast<double>(prob.ny_elems);
    const double D = prob.flexural_rigidity_D();
    const double nu = prob.nu;

    const Hermite1DMatrices Hx = build_hermite_1d_matrices(hx);
    const Hermite1DMatrices Hy = build_hermite_1d_matrices(hy);

    // Simply-supported boundary conditions on all 4 edges:
    //   w = 0 on all boundary nodes
    //   wy = 0 on x=0 and x=a edges
    //   wx = 0 on y=0 and y=b edges
    std::vector<bool> constrained(static_cast<std::size_t>(full_ndof), false);
    for (int j = 0; j < nyn; ++j) {
        for (int i = 0; i < nxn; ++i) {
            const int node = j * nxn + i;
            const bool on_x = (i == 0 || i == prob.nx_elems);
            const bool on_y = (j == 0 || j == prob.ny_elems);
            if (on_x || on_y) {
                constrained[static_cast<std::size_t>(4 * node + 0)] = true; // w = 0
            }
            if (on_x) {
                constrained[static_cast<std::size_t>(4 * node + 2)] = true; // wy = 0
            }
            if (on_y) {
                constrained[static_cast<std::size_t>(4 * node + 1)] = true; // wx = 0
            }
        }
    }

    std::vector<int> dof_map(static_cast<std::size_t>(full_ndof), -1);
    int free_count = 0;
    for (int d = 0; d < full_ndof; ++d) {
        if (!constrained[static_cast<std::size_t>(d)]) {
            dof_map[static_cast<std::size_t>(d)] = free_count++;
        }
    }

    // Build 16x16 BFS element matrices once (uniform rectangular mesh)
    // Local index l = 4*ix_dof + iy_dof, where:
    //   ix_dof in {0: x0 w, 1: x0 wx, 2: x1 w, 3: x1 wx}
    //   iy_dof in {0: y0 w, 1: y0 wy, 2: y1 w, 3: y1 wy}
    double ke_loc[16][16]{};
    double kg_loc[16][16]{};
    for (int a = 0; a < 16; ++a) {
        const int ax = a / 4;
        const int ay = a % 4;
        for (int b = 0; b < 16; ++b) {
            const int bx = b / 4;
            const int by = b % 4;
            const double bend =
                Hx.M2[ax][bx] * Hy.M0[ay][by] +
                Hx.M0[ax][bx] * Hy.M2[ay][by] +
                nu * (Hx.C[ax][bx] * Hy.C[by][ay] + Hx.C[bx][ax] * Hy.C[ay][by]) +
                2.0 * (1.0 - nu) * Hx.M1[ax][bx] * Hy.M1[ay][by];
            ke_loc[a][b] = D * bend;
            kg_loc[a][b] = Hx.M1[ax][bx] * Hy.M0[ay][by];
        }
    }

    sys.ndof = free_count;
    const std::size_t sz = static_cast<std::size_t>(free_count) * static_cast<std::size_t>(free_count);
    sys.Ke.assign(sz, 0.0);
    sys.Kg.assign(sz, 0.0);

    for (int ey = 0; ey < prob.ny_elems; ++ey) {
        for (int ex = 0; ex < prob.nx_elems; ++ex) {
            const int n00 = ey * nxn + ex;
            const int n10 = ey * nxn + (ex + 1);
            const int n01 = (ey + 1) * nxn + ex;
            const int n11 = (ey + 1) * nxn + (ex + 1);

            int g[16];
            for (int a = 0; a < 16; ++a) {
                const int ax = a / 4;
                const int ay = a % 4;
                const int ix_node = (ax < 2) ? 0 : 1;
                const int iy_node = (ay < 2) ? 0 : 1;
                const int dx_ord = ax % 2; // 0: val, 1: d/dx
                const int dy_ord = ay % 2; // 0: val, 1: d/dy
                const int node = (iy_node == 0) ? ((ix_node == 0) ? n00 : n10)
                                                : ((ix_node == 0) ? n01 : n11);
                const int local_dof = dx_ord + 2 * dy_ord; // 0:w, 1:wx, 2:wy, 3:wxy
                g[a] = 4 * node + local_dof;
            }

            for (int a = 0; a < 16; ++a) {
                const int ra = dof_map[static_cast<std::size_t>(g[a])];
                if (ra < 0) continue;
                for (int b = 0; b < 16; ++b) {
                    const int cb = dof_map[static_cast<std::size_t>(g[b])];
                    if (cb < 0) continue;
                    const std::size_t idx =
                        static_cast<std::size_t>(ra) * static_cast<std::size_t>(free_count) +
                        static_cast<std::size_t>(cb);
                    sys.Ke[idx] += ke_loc[a][b];
                    sys.Kg[idx] += kg_loc[a][b];
                }
            }
        }
    }

    return sys;
}

struct BucklingVerification {
    bool passed = false;
    double eigen_rel_res = std::numeric_limits<double>::infinity();
    double rayleigh_rel_err = std::numeric_limits<double>::infinity();
    double analytical_rel_err = std::numeric_limits<double>::infinity();
    double lambda_1 = 0.0;
    double analytical_ref = 0.0;
};

[[nodiscard]] inline BucklingVerification verify_buckling_eigenpair(
    const ReducedBucklingSystem& sys,
    double lambda_1,
    const std::vector<double>& phi_1,
    double analytical_ref,
    double tol_residual = 1e-11,
    double tol_analytical = 1e-4) noexcept {
    BucklingVerification res{};
    res.lambda_1 = lambda_1;
    res.analytical_ref = analytical_ref;

    const int n = sys.ndof;
    if (n <= 0 || static_cast<int>(phi_1.size()) != n ||
        !std::isfinite(lambda_1) || lambda_1 <= 0.0 ||
        !std::isfinite(analytical_ref) || analytical_ref <= 0.0) {
        return res;
    }

    double phi_inf = 0.0;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(phi_1[static_cast<std::size_t>(i)])) {
            return res;
        }
        phi_inf = std::max(phi_inf, std::abs(phi_1[static_cast<std::size_t>(i)]));
    }
    if (phi_inf < 1e-15) {
        return res;
    }

    double res_inf = 0.0;
    double ke_phi_inf = 0.0;
    double num_rq = 0.0;
    double den_rq = 0.0;

    for (int i = 0; i < n; ++i) {
        double ke_i = 0.0;
        double kg_i = 0.0;
        const std::size_t row = static_cast<std::size_t>(i) * static_cast<std::size_t>(n);
        for (int j = 0; j < n; ++j) {
            const double pj = phi_1[static_cast<std::size_t>(j)];
            ke_i += sys.Ke[row + static_cast<std::size_t>(j)] * pj;
            kg_i += sys.Kg[row + static_cast<std::size_t>(j)] * pj;
        }
        ke_phi_inf = std::max(ke_phi_inf, std::abs(ke_i));
        res_inf = std::max(res_inf, std::abs(ke_i - lambda_1 * kg_i));
        num_rq += phi_1[static_cast<std::size_t>(i)] * ke_i;
        den_rq += phi_1[static_cast<std::size_t>(i)] * kg_i;
    }

    if (ke_phi_inf <= 0.0 || den_rq <= 0.0) {
        return res;
    }

    res.eigen_rel_res = res_inf / ke_phi_inf;
    const double rq = num_rq / den_rq;
    res.rayleigh_rel_err = std::abs(lambda_1 - rq) / lambda_1;
    res.analytical_rel_err = std::abs(lambda_1 - analytical_ref) / analytical_ref;

    res.passed = (res.eigen_rel_res < tol_residual) &&
                 (res.rayleigh_rel_err < tol_residual) &&
                 (res.analytical_rel_err < tol_analytical) &&
                 (lambda_1 > 0.0);
    return res;
}

[[nodiscard]] inline BucklingVerification verify_buckling_column(
    const BucklingColumnProblem& prob,
    double lambda_1,
    const std::vector<double>& phi_1,
    double tol_residual = 1e-11,
    double tol_analytical = 1e-4) {
    const ReducedBucklingSystem sys = assemble_column_buckling_system(prob);
    return verify_buckling_eigenpair(
        sys, lambda_1, phi_1, prob.exact_euler_pcr(), tol_residual, tol_analytical);
}

[[nodiscard]] inline BucklingVerification verify_buckling_plate(
    const BucklingPlateProblem& prob,
    double lambda_1,
    const std::vector<double>& phi_1,
    double tol_residual = 1e-11,
    double tol_analytical = 1e-2) {
    const ReducedBucklingSystem sys = assemble_plate_buckling_system(prob);
    return verify_buckling_eigenpair(
        sys, lambda_1, phi_1, prob.exact_kirchhoff_ncr(), tol_residual, tol_analytical);
}

} // namespace northstar::oracle
