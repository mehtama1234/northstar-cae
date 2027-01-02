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
// NorthStar-CAE v10.0.0 — Frozen Independent FP64 Physics Oracles (v23 & v24)
//   1. 2D Natural-Convection Boussinesq Cavity Oracle (v23 — De Vahl Davis)
//   2. 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Oracle (v24)
// ============================================================================

inline constexpr double kV10Pi = 3.141592653589793238462643383279502884;

// ============================================================================
// 1. 2D Natural-Convection Boussinesq Cavity Oracle (v23 — De Vahl Davis 1983)
//    Domain: [0, 1] x [0, 1], uniform grid nx x ny (hx = 1/(nx-1), hy = 1/(ny-1))
//    Governing steady dimensionless PDEs (streamfunction-vorticity-temperature):
//      (1) Streamfunction Poisson:  nabla^2 psi + omega = 0
//      (2) Vorticity transport:     u d(omega)/dx + v d(omega)/dy
//                                   = Pr nabla^2 omega + Ra * Pr * d(theta)/dx
//      (3) Energy transport:        u d(theta)/dx + v d(theta)/dy = nabla^2 theta
//      where u = d(psi)/dy, v = -d(psi)/dx.
//    Boundary conditions:
//      - psi = 0 on all four walls
//      - theta(0, y) = 1 (hot left wall), theta(1, y) = 0 (cold right wall)
//      - d(theta)/dy = 0 on y = 0 and y = 1 (2nd-order mirror-ghost adiabatic)
//      - Woods 2nd-order no-slip wall vorticity:
//          omega_wall = -3 * psi_next / h^2 - 0.5 * omega_next
//    Verification contracts:
//      - ||nabla^2 psi + omega||_inf < 1e-9
//      - Steady vorticity transport relative residual < 1e-8
//      - Steady energy transport residual < 1e-8
//      - Wall BC residuals (psi, theta, adiabatic, Woods omega) < 1e-8
//      - Global heat-flux balance |Nu_hot - Nu_cold| / Nu_hot < 1e-4
//      - De Vahl Davis (1983) benchmark Nu match within <= 3% for
//        Ra in {1e3: 1.118, 1e4: 2.243, 1e5: 4.519} at Pr = 0.71
// ============================================================================

struct NaturalConvection2DProblem {
    int nx = 65;
    int ny = 65;
    double Ra = 1.0e4;
    double Pr = 0.71;

    [[nodiscard]] inline double hx() const noexcept {
        return 1.0 / static_cast<double>(nx - 1);
    }
    [[nodiscard]] inline double hy() const noexcept {
        return 1.0 / static_cast<double>(ny - 1);
    }
    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }
    [[nodiscard]] inline std::size_t n_nodes() const noexcept {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    }
};

[[nodiscard]] inline NaturalConvection2DProblem make_natural_convection_2d(
    int nx = 65,
    int ny = 65,
    double Ra = 1.0e4,
    double Pr = 0.71) {
    NaturalConvection2DProblem p;
    p.nx = nx;
    p.ny = ny;
    p.Ra = Ra;
    p.Pr = Pr;
    return p;
}

// De Vahl Davis (1983) benchmark reference Nusselt numbers for air (Pr = 0.71)
[[nodiscard]] inline double de_vahl_davis_ref_nu(double Ra, double Pr = 0.71) noexcept {
    if (std::abs(Pr - 0.71) > 1.0e-3) {
        return 0.0;
    }
    if (std::abs(Ra - 1.0e3) / 1.0e3 < 1.0e-6) {
        return 1.118;
    }
    if (std::abs(Ra - 1.0e4) / 1.0e4 < 1.0e-6) {
        return 2.243;
    }
    if (std::abs(Ra - 1.0e5) / 1.0e5 < 1.0e-6) {
        return 4.519;
    }
    return 0.0;
}

// De Vahl Davis (1983) benchmark reference |psi|_max for air (Pr = 0.71)
[[nodiscard]] inline double de_vahl_davis_ref_psi_max(double Ra, double Pr = 0.71) noexcept {
    if (std::abs(Pr - 0.71) > 1.0e-3) {
        return 0.0;
    }
    if (std::abs(Ra - 1.0e3) / 1.0e3 < 1.0e-6) {
        return 1.174;
    }
    if (std::abs(Ra - 1.0e4) / 1.0e4 < 1.0e-6) {
        return 5.071;
    }
    if (std::abs(Ra - 1.0e5) / 1.0e5 < 1.0e-6) {
        return 9.612;
    }
    return 0.0;
}

struct NaturalConvection2DVerification {
    double poisson_res_inf = 0.0;
    double vorticity_res_inf = 0.0;
    double energy_res_inf = 0.0;
    double bc_err_inf = 0.0;
    double wall_omega_err_inf = 0.0;
    double nu_hot = 0.0;
    double nu_cold = 0.0;
    double nu_avg = 0.0;
    double nu_balance_rel_err = 0.0;
    double nu_ref = 0.0;
    double nu_benchmark_rel_err = 0.0;
    double psi_max_abs = 0.0;
    double u_max_abs = 0.0;
    double v_max_abs = 0.0;
    bool all_finite = false;
    bool passed = false;
};

[[nodiscard]] inline NaturalConvection2DVerification verify_natural_convection_2d(
    const NaturalConvection2DProblem& prob,
    const std::vector<double>& psi,
    const std::vector<double>& omega,
    const std::vector<double>& theta) {
    NaturalConvection2DVerification res;
    const std::size_t N = prob.n_nodes();
    if (prob.nx < 9 || prob.ny < 9 || prob.Ra <= 0.0 || prob.Pr <= 0.0 ||
        !std::isfinite(prob.Ra) || !std::isfinite(prob.Pr) ||
        psi.size() != N || omega.size() != N || theta.size() != N) {
        res.all_finite = false;
        res.passed = false;
        return res;
    }

    for (std::size_t k = 0; k < N; ++k) {
        if (!std::isfinite(psi[k]) || !std::isfinite(omega[k]) || !std::isfinite(theta[k])) {
            res.all_finite = false;
            res.passed = false;
            return res;
        }
    }
    res.all_finite = true;

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double inv_hx2 = 1.0 / (hx * hx);
    const double inv_hy2 = 1.0 / (hy * hy);
    const double inv_2hx = 0.5 / hx;
    const double inv_2hy = 0.5 / hy;

    // 1. Check Dirichlet BCs on psi = 0 (all 4 walls) and theta = 1 (left) / 0 (right)
    double bc_err = 0.0;
    for (int i = 0; i < nx; ++i) {
        bc_err = std::max(bc_err, std::abs(psi[prob.idx(i, 0)]));
        bc_err = std::max(bc_err, std::abs(psi[prob.idx(i, ny - 1)]));
    }
    for (int j = 0; j < ny; ++j) {
        bc_err = std::max(bc_err, std::abs(psi[prob.idx(0, j)]));
        bc_err = std::max(bc_err, std::abs(psi[prob.idx(nx - 1, j)]));
        bc_err = std::max(bc_err, std::abs(theta[prob.idx(0, j)] - 1.0));
        bc_err = std::max(bc_err, std::abs(theta[prob.idx(nx - 1, j)] - 0.0));
    }

    // Check 2nd-order mirror-ghost adiabatic energy equation on bottom (j=0) and top (j=ny-1) walls
    double energy_res = 0.0;
    for (int i = 1; i < nx - 1; ++i) {
        const double t_b = theta[prob.idx(i, 0)];
        const double r_b = (theta[prob.idx(i - 1, 0)] - 2.0 * t_b + theta[prob.idx(i + 1, 0)]) * inv_hx2 +
                           2.0 * (theta[prob.idx(i, 1)] - t_b) * inv_hy2;
        energy_res = std::max(energy_res, std::abs(r_b));

        const double t_t = theta[prob.idx(i, ny - 1)];
        const double r_t = (theta[prob.idx(i - 1, ny - 1)] - 2.0 * t_t + theta[prob.idx(i + 1, ny - 1)]) * inv_hx2 +
                           2.0 * (theta[prob.idx(i, ny - 2)] - t_t) * inv_hy2;
        energy_res = std::max(energy_res, std::abs(r_t));
    }

    // Check Woods 2nd-order wall vorticity BC consistency (normalized by max |omega|)
    double max_omega_abs = 1.0;
    for (std::size_t k = 0; k < N; ++k) {
        max_omega_abs = std::max(max_omega_abs, std::abs(omega[k]));
    }
    double wall_omega_err = 0.0;
    for (int j = 1; j < ny - 1; ++j) {
        const double w_l_ref = -3.0 * psi[prob.idx(1, j)] * inv_hx2 - 0.5 * omega[prob.idx(1, j)];
        const double w_r_ref = -3.0 * psi[prob.idx(nx - 2, j)] * inv_hx2 - 0.5 * omega[prob.idx(nx - 2, j)];
        wall_omega_err = std::max(wall_omega_err, std::abs(omega[prob.idx(0, j)] - w_l_ref));
        wall_omega_err = std::max(wall_omega_err, std::abs(omega[prob.idx(nx - 1, j)] - w_r_ref));
    }
    for (int i = 1; i < nx - 1; ++i) {
        const double w_b_ref = -3.0 * psi[prob.idx(i, 1)] * inv_hy2 - 0.5 * omega[prob.idx(i, 1)];
        const double w_t_ref = -3.0 * psi[prob.idx(i, ny - 2)] * inv_hy2 - 0.5 * omega[prob.idx(i, ny - 2)];
        wall_omega_err = std::max(wall_omega_err, std::abs(omega[prob.idx(i, 0)] - w_b_ref));
        wall_omega_err = std::max(wall_omega_err, std::abs(omega[prob.idx(i, ny - 1)] - w_t_ref));
    }
    res.wall_omega_err_inf = wall_omega_err / max_omega_abs;
    res.bc_err_inf = bc_err;

    // 2. Interior PDE residuals: Poisson, Vorticity Transport, Energy Transport
    double poisson_res = 0.0;
    double vort_abs_res = 0.0;
    double vort_scale = 1.0;
    double psi_max = 0.0;
    double u_max = 0.0;
    double v_max = 0.0;

    for (int j = 1; j < ny - 1; ++j) {
        for (int i = 1; i < nx - 1; ++i) {
            const std::size_t c = prob.idx(i, j);
            const std::size_t xm = prob.idx(i - 1, j);
            const std::size_t xp = prob.idx(i + 1, j);
            const std::size_t ym = prob.idx(i, j - 1);
            const std::size_t yp = prob.idx(i, j + 1);

            psi_max = std::max(psi_max, std::abs(psi[c]));

            // (a) Streamfunction Poisson: nabla^2 psi + omega = 0
            const double lap_psi = (psi[xm] - 2.0 * psi[c] + psi[xp]) * inv_hx2 +
                                   (psi[ym] - 2.0 * psi[c] + psi[yp]) * inv_hy2;
            poisson_res = std::max(poisson_res, std::abs(lap_psi + omega[c]));

            // Velocities u = d(psi)/dy, v = -d(psi)/dx
            const double u = (psi[yp] - psi[ym]) * inv_2hy;
            const double v = -(psi[xp] - psi[xm]) * inv_2hx;
            u_max = std::max(u_max, std::abs(u));
            v_max = std::max(v_max, std::abs(v));

            // (b) Steady Vorticity Transport:
            //     Pr * nabla^2 omega - u d(omega)/dx - v d(omega)/dy + Ra * Pr * d(theta)/dx = 0
            const double lap_w = (omega[xm] - 2.0 * omega[c] + omega[xp]) * inv_hx2 +
                                 (omega[ym] - 2.0 * omega[c] + omega[yp]) * inv_hy2;
            const double dw_dx = (omega[xp] - omega[xm]) * inv_2hx;
            const double dw_dy = (omega[yp] - omega[ym]) * inv_2hy;
            const double dth_dx = (theta[xp] - theta[xm]) * inv_2hx;
            const double buoy = prob.Ra * prob.Pr * dth_dx;
            const double r_w = prob.Pr * lap_w - u * dw_dx - v * dw_dy + buoy;
            vort_abs_res = std::max(vort_abs_res, std::abs(r_w));
            vort_scale = std::max(vort_scale, std::abs(buoy));

            // (c) Steady Energy Transport:
            //     nabla^2 theta - u d(theta)/dx - v d(theta)/dy = 0
            const double lap_t = (theta[xm] - 2.0 * theta[c] + theta[xp]) * inv_hx2 +
                                 (theta[ym] - 2.0 * theta[c] + theta[yp]) * inv_hy2;
            const double dt_dy = (theta[yp] - theta[ym]) * inv_2hy;
            const double r_t = lap_t - u * dth_dx - v * dt_dy;
            energy_res = std::max(energy_res, std::abs(r_t));
        }
    }

    res.poisson_res_inf = poisson_res;
    res.vorticity_res_inf = vort_abs_res / vort_scale;
    res.energy_res_inf = energy_res;
    res.psi_max_abs = psi_max;
    res.u_max_abs = u_max;
    res.v_max_abs = v_max;

    // 3. Global Nusselt heat-flux balance on hot (x=0) and cold (x=1) walls
    //    2nd-order 3-point one-sided normal gradient + trapezoidal integration
    double nu_hot = 0.0;
    double nu_cold = 0.0;
    for (int j = 0; j < ny; ++j) {
        const double w = (j == 0 || j == ny - 1) ? 0.5 : 1.0;
        const double q_hot = (3.0 * theta[prob.idx(0, j)] -
                              4.0 * theta[prob.idx(1, j)] +
                              theta[prob.idx(2, j)]) * inv_2hx;
        const double q_cold = (-3.0 * theta[prob.idx(nx - 1, j)] +
                               4.0 * theta[prob.idx(nx - 2, j)] -
                               theta[prob.idx(nx - 3, j)]) * inv_2hx;
        nu_hot += w * q_hot * hy;
        nu_cold += w * q_cold * hy;
    }

    res.nu_hot = nu_hot;
    res.nu_cold = nu_cold;
    res.nu_avg = 0.5 * (nu_hot + nu_cold);
    if (nu_hot > 1.0e-12 && nu_cold > 1.0e-12) {
        res.nu_balance_rel_err = std::abs(nu_hot - nu_cold) / nu_hot;
    } else {
        res.nu_balance_rel_err = std::numeric_limits<double>::infinity();
    }

    // 4. De Vahl Davis (1983) benchmark Nusselt comparison (if canonical Ra)
    res.nu_ref = de_vahl_davis_ref_nu(prob.Ra, prob.Pr);
    bool nu_bench_ok = true;
    if (res.nu_ref > 0.0) {
        res.nu_benchmark_rel_err = std::abs(res.nu_avg - res.nu_ref) / res.nu_ref;
        nu_bench_ok = (res.nu_benchmark_rel_err <= 0.03);
    }

    // Must have non-trivial buoyancy-driven circulation (rejects pure-conduction guess)
    const bool non_trivial_flow = (res.psi_max_abs > 1.0e-3) && (res.nu_avg > 1.01);

    res.passed = res.all_finite &&
                 (res.bc_err_inf < 1.0e-11) &&
                 (res.wall_omega_err_inf < 1.0e-8) &&
                 (res.poisson_res_inf < 1.0e-9) &&
                 (res.vorticity_res_inf < 1.0e-8) &&
                 (res.energy_res_inf < 1.0e-8) &&
                 (res.nu_hot > 0.0) &&
                 (res.nu_cold > 0.0) &&
                 (res.nu_balance_rel_err < 1.0e-4) &&
                 nu_bench_ok &&
                 non_trivial_flow;
    return res;
}

// ============================================================================
// 2. 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Oracle (v24)
//    3D Virieux (1986) staggered-grid leapfrog on periodic solid block:
//      rho dv_i/dt = d(sigma_ij)/dx_j + f_i
//      d(sigma_ij)/dt = lambda * (div v) * delta_ij + mu * (dv_i/dx_j + dv_j/dx_i)
//    Analytical Lamé wave speeds:
//      c_P = sqrt((lambda + 2*mu) / rho),   c_S = sqrt(mu / rho)
//    Exact discrete symplectic leapfrog energy invariant:
//      E^{n+1/2} = 0.5 * h^3 * sum rho |v^{n+1/2}|^2
//                + 0.5 * h^3 * sum (sigma^n)^T C^{-1} (sigma^{n+1})
//    Verification contracts:
//      - |c_P_meas - c_P_exact| / c_P_exact < 0.03 (3%)
//      - |c_S_meas - c_S_exact| / c_S_exact < 0.03 (3%)
//      - Symplectic energy drift max_t |E(t) - E(0)| / E(0) < 1e-10
//      - Scalar vs AVX2+OpenMP field equivalence < 1e-12
// ============================================================================

struct Elastodynamics3DProblem {
    int nx = 32;
    int ny = 32;
    int nz = 32;
    double h = 0.01;          // 10 mm grid spacing (320 mm solid block)
    double E_Pa = 69.0e9;     // Aluminum 6061-T6 Young's modulus (Pa)
    double nu = 0.33;         // Poisson's ratio
    double rho = 2700.0;      // Density (kg/m^3)
    double cfl = 0.45;        // Strictly < 1/sqrt(3) ~ 0.57735

    [[nodiscard]] inline double lambda() const noexcept {
        return E_Pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    }
    [[nodiscard]] inline double mu() const noexcept {
        return E_Pa / (2.0 * (1.0 + nu));
    }
    [[nodiscard]] inline double c_P() const noexcept {
        return std::sqrt((lambda() + 2.0 * mu()) / rho);
    }
    [[nodiscard]] inline double c_S() const noexcept {
        return std::sqrt(mu() / rho);
    }
    [[nodiscard]] inline double dt() const noexcept {
        return cfl * h / c_P();
    }
    [[nodiscard]] inline std::size_t n_cells() const noexcept {
        return static_cast<std::size_t>(nx) *
               static_cast<std::size_t>(ny) *
               static_cast<std::size_t>(nz);
    }
    [[nodiscard]] inline std::size_t idx(int i, int j, int k) const noexcept {
        return (static_cast<std::size_t>(k) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }
};

[[nodiscard]] inline Elastodynamics3DProblem make_elastodynamics_3d(
    int nx = 32,
    int ny = 32,
    int nz = 32,
    double h = 0.01,
    double E_Pa = 69.0e9,
    double nu = 0.33,
    double rho = 2700.0,
    double cfl = 0.45) {
    Elastodynamics3DProblem p;
    p.nx = nx;
    p.ny = ny;
    p.nz = nz;
    p.h = h;
    p.E_Pa = E_Pa;
    p.nu = nu;
    p.rho = rho;
    p.cfl = cfl;
    return p;
}

struct Elastodynamics3DFields {
    std::vector<double> vx, vy, vz;
    std::vector<double> sxx, syy, szz, sxy, sxz, syz;

    void resize(std::size_t n, double val = 0.0) {
        vx.assign(n, val);
        vy.assign(n, val);
        vz.assign(n, val);
        sxx.assign(n, val);
        syy.assign(n, val);
        szz.assign(n, val);
        sxy.assign(n, val);
        sxz.assign(n, val);
        syz.assign(n, val);
    }

    [[nodiscard]] bool valid_size(std::size_t n) const noexcept {
        return vx.size() == n && vy.size() == n && vz.size() == n &&
               sxx.size() == n && syy.size() == n && szz.size() == n &&
               sxy.size() == n && sxz.size() == n && syz.size() == n;
    }

    [[nodiscard]] bool all_finite() const noexcept {
        const auto check = [](const std::vector<double>& a) noexcept {
            for (double x : a) {
                if (!std::isfinite(x)) return false;
            }
            return true;
        };
        return check(vx) && check(vy) && check(vz) &&
               check(sxx) && check(syy) && check(szz) &&
               check(sxy) && check(sxz) && check(syz);
    }
};

// Exact discrete symplectic leapfrog energy invariant E^{n+1/2}:
//   E^{n+1/2} = 0.5 * h^3 * sum rho (vx^2 + vy^2 + vz^2)
//             + 0.5 * h^3 * sum (sigma^n)^T C^{-1} (sigma^{n+1})
[[nodiscard]] inline double compute_elastodynamic_symplectic_energy(
    const Elastodynamics3DProblem& prob,
    const Elastodynamics3DFields& vel_half,
    const Elastodynamics3DFields& stress_n,
    const Elastodynamics3DFields& stress_np1) noexcept {
    const std::size_t N = prob.n_cells();
    if (!vel_half.valid_size(N) || !stress_n.valid_size(N) || !stress_np1.valid_size(N)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double lam = prob.lambda();
    const double mu = prob.mu();
    const double inv_2mu = 1.0 / (2.0 * mu);
    const double inv_mu = 1.0 / mu;
    const double c_trace = lam / (2.0 * mu * (3.0 * lam + 2.0 * mu));
    const double dV = prob.h * prob.h * prob.h;
    const double rho = prob.rho;

    double e_kin = 0.0;
    double e_str = 0.0;
    for (std::size_t idx = 0; idx < N; ++idx) {
        const double vx = vel_half.vx[idx];
        const double vy = vel_half.vy[idx];
        const double vz = vel_half.vz[idx];
        e_kin += vx * vx + vy * vy + vz * vz;

        const double sxx0 = stress_n.sxx[idx];
        const double syy0 = stress_n.syy[idx];
        const double szz0 = stress_n.szz[idx];
        const double sxx1 = stress_np1.sxx[idx];
        const double syy1 = stress_np1.syy[idx];
        const double szz1 = stress_np1.szz[idx];

        const double tr0 = sxx0 + syy0 + szz0;
        const double tr1 = sxx1 + syy1 + szz1;

        const double norm_term =
            inv_2mu * (sxx0 * sxx1 + syy0 * syy1 + szz0 * szz1) - c_trace * tr0 * tr1;
        const double shear_term =
            inv_mu * (stress_n.sxy[idx] * stress_np1.sxy[idx] +
                      stress_n.sxz[idx] * stress_np1.sxz[idx] +
                      stress_n.syz[idx] * stress_np1.syz[idx]);
        e_str += norm_term + shear_term;
    }
    return 0.5 * dV * (rho * e_kin + e_str);
}

[[nodiscard]] inline double elastodynamics_fields_rel_diff(
    const Elastodynamics3DFields& a,
    const Elastodynamics3DFields& b) noexcept {
    const std::size_t N = a.vx.size();
    if (!a.valid_size(N) || !b.valid_size(N) || N == 0) {
        return std::numeric_limits<double>::infinity();
    }
    auto pair_rel = [&](const std::vector<double>& u, const std::vector<double>& v) noexcept {
        double max_diff = 0.0;
        double max_amp = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            if (!std::isfinite(u[i]) || !std::isfinite(v[i])) {
                return std::numeric_limits<double>::infinity();
            }
            max_diff = std::max(max_diff, std::abs(u[i] - v[i]));
            max_amp = std::max(max_amp, std::max(std::abs(u[i]), std::abs(v[i])));
        }
        return (max_amp > 1.0e-30) ? (max_diff / max_amp) : max_diff;
    };

    double d = 0.0;
    d = std::max(d, pair_rel(a.vx, b.vx));
    d = std::max(d, pair_rel(a.vy, b.vy));
    d = std::max(d, pair_rel(a.vz, b.vz));
    d = std::max(d, pair_rel(a.sxx, b.sxx));
    d = std::max(d, pair_rel(a.syy, b.syy));
    d = std::max(d, pair_rel(a.szz, b.szz));
    d = std::max(d, pair_rel(a.sxy, b.sxy));
    d = std::max(d, pair_rel(a.sxz, b.sxz));
    d = std::max(d, pair_rel(a.syz, b.syz));
    return d;
}

struct Elastodynamics3DVerification {
    double c_P_exact = 0.0;
    double c_S_exact = 0.0;
    double c_P_measured = 0.0;
    double c_S_measured = 0.0;
    double c_P_rel_err = 0.0;
    double c_S_rel_err = 0.0;
    double energy_initial = 0.0;
    double energy_final = 0.0;
    double energy_max_rel_drift = 0.0;
    double scalar_vs_avx2_rel_diff = 0.0;
    bool all_finite = false;
    bool passed = false;
};

[[nodiscard]] inline Elastodynamics3DVerification verify_elastodynamics_3d(
    const Elastodynamics3DProblem& prob,
    double c_P_measured,
    double c_S_measured,
    const std::vector<double>& energy_history,
    const Elastodynamics3DFields& final_fields,
    double scalar_vs_avx2_rel_diff = 0.0) {
    Elastodynamics3DVerification res;
    if (prob.nx < 8 || prob.ny < 8 || prob.nz < 8 ||
        prob.h <= 0.0 || prob.E_Pa <= 0.0 || prob.rho <= 0.0 ||
        prob.nu <= -0.99 || prob.nu >= 0.499 ||
        prob.cfl <= 0.0 || prob.cfl >= 1.0 / std::sqrt(3.0) ||
        energy_history.size() < 2 ||
        !final_fields.valid_size(prob.n_cells()) ||
        !final_fields.all_finite() ||
        !std::isfinite(c_P_measured) || !std::isfinite(c_S_measured) ||
        !std::isfinite(scalar_vs_avx2_rel_diff)) {
        res.all_finite = false;
        res.passed = false;
        return res;
    }

    for (double e : energy_history) {
        if (!std::isfinite(e)) {
            res.all_finite = false;
            res.passed = false;
            return res;
        }
    }
    res.all_finite = true;

    res.c_P_exact = prob.c_P();
    res.c_S_exact = prob.c_S();
    res.c_P_measured = c_P_measured;
    res.c_S_measured = c_S_measured;
    res.c_P_rel_err = std::abs(c_P_measured - res.c_P_exact) / res.c_P_exact;
    res.c_S_rel_err = std::abs(c_S_measured - res.c_S_exact) / res.c_S_exact;

    res.energy_initial = energy_history.front();
    res.energy_final = energy_history.back();
    double max_drift = 0.0;
    if (res.energy_initial > 1.0e-30) {
        for (double e : energy_history) {
            max_drift = std::max(max_drift, std::abs(e - res.energy_initial) / res.energy_initial);
        }
    } else {
        max_drift = std::numeric_limits<double>::infinity();
    }
    res.energy_max_rel_drift = max_drift;
    res.scalar_vs_avx2_rel_diff = scalar_vs_avx2_rel_diff;

    res.passed = res.all_finite &&
                 (c_P_measured > 0.0) &&
                 (c_S_measured > 0.0) &&
                 (c_P_measured > c_S_measured) &&
                 (res.c_P_rel_err < 0.03) &&
                 (res.c_S_rel_err < 0.03) &&
                 (res.energy_initial > 1.0e-30) &&
                 (res.energy_final > 1.0e-30) &&
                 (res.energy_max_rel_drift < 1.0e-10) &&
                 (res.scalar_vs_avx2_rel_diff < 1.0e-12);
    return res;
}

} // namespace northstar::oracle
