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
// NorthStar-CAE v9.0.0 — Frozen Independent FP64 Physics Oracles (v21 & v22)
//   1. 3D Magnetostatic Vector-Potential & Inductance Oracle (v21)
//   2. 2D LEFM Fracture-Mechanics J-Integral & Paris-Law Fatigue Oracle (v22)
// ============================================================================

inline constexpr double kV9Pi = 3.141592653589793238462643383279502884;
inline constexpr double kMu0 = 4.0 * kV9Pi * 1.0e-7; // Vacuum permeability (H/m)

// ============================================================================
// 1. 3D Magnetostatic Vector-Potential & Inductance Oracle (v21)
//    - 3D Yee-edge Cartesian grid (nx x ny x nz) with PEC enclosure walls:
//        * Tangential A = 0 on boundary faces
//        * Normal dA_n / dn = 0 on boundary faces (exact discrete Coulomb gauge)
//    - Discrete Poisson equation: -nabla_h^2 A = mu_0 J
//    - Discrete curl on cell faces: B = nabla_h^+ x A
//    - Exact discrete identities verified independently:
//        (a) ||-nabla_h^2 A - mu_0 J||_inf / ||mu_0 J||_inf < 1e-10
//        (b) ||nabla_h^+ . B||_inf / ||B||_inf < 1e-12
//        (c) ||B - nabla_h^+ x A||_inf / ||B||_inf < 1e-12
//        (d) |U_J - U_B| / U_B < 1e-6 (U_J = 0.5 int J.A dV, U_B = 0.5/mu0 int |B|^2 dV)
//        (e) Analytical coaxial inductance & rectangular loop Biot-Savart check
// ============================================================================

struct Magnetostatics3DProblem {
    int nx = 25;
    int ny = 25;
    int nz = 25;
    double Lx = 0.24; // 240 mm PEC shield box width
    double Ly = 0.24; // 240 mm PEC shield box depth
    double Lz = 0.24; // 240 mm PEC shield box height
    double current_A = 1000.0; // 1,000 A AI rack DC busbar current
    int loop_i1 = 6;
    int loop_i2 = 18;
    int loop_j1 = 6;
    int loop_j2 = 18;
    int loop_k = 12;

    std::vector<double> Jx; // A/m^2 on x-edges (i+1/2, j, k), size nx*ny*nz
    std::vector<double> Jy; // A/m^2 on y-edges (i, j+1/2, k), size nx*ny*nz
    std::vector<double> Jz; // A/m^2 on z-edges (i, j, k+1/2), size nx*ny*nz

    [[nodiscard]] inline double hx() const noexcept { return Lx / static_cast<double>(nx - 1); }
    [[nodiscard]] inline double hy() const noexcept { return Ly / static_cast<double>(ny - 1); }
    [[nodiscard]] inline double hz() const noexcept { return Lz / static_cast<double>(nz - 1); }

    [[nodiscard]] inline std::size_t idx(int i, int j, int k) const noexcept {
        return (static_cast<std::size_t>(k) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double loop_width_x() const noexcept {
        return static_cast<double>(loop_i2 - loop_i1) * hx();
    }

    [[nodiscard]] inline double loop_width_y() const noexcept {
        return static_cast<double>(loop_j2 - loop_j1) * hy();
    }
};

struct Magnetostatics3DVerification {
    double poisson_rel_res_inf = 0.0;
    double coulomb_gauge_err = 0.0;
    double curl_consistency_err = 0.0;
    double div_B_rel_inf = 0.0;
    double pec_bc_err_inf = 0.0;
    double energy_J = 0.0;
    double energy_B = 0.0;
    double energy_rel_err = 0.0;
    double inductance_H = 0.0;
    double B_max_T = 0.0;
    double Bz_center_T = 0.0;
    double Bz_biot_savart_T = 0.0;
    double Bz_center_rel_err = 0.0;
    double div_J_rel_inf = 0.0;
    bool finite_ok = false;
    bool passed = false;
};

struct CoaxialAnalyticalResult {
    double L_per_m_exact = 0.0;
    double L_per_m_integrated = 0.0;
    double L_rel_err = 0.0;
    double B_inner_T = 0.0;
    double B_outer_T = 0.0;
    bool passed = false;
};

[[nodiscard]] inline double exact_rect_loop_center_Bz(double I, double a, double b) noexcept {
    if (a <= 0.0 || b <= 0.0) return 0.0;
    return (2.0 * kMu0 * I / kV9Pi) * std::sqrt(a * a + b * b) / (a * b);
}

[[nodiscard]] inline double exact_coaxial_inductance_per_m(double r_inner, double r_outer) noexcept {
    if (r_inner <= 0.0 || r_outer <= r_inner) return 0.0;
    return (kMu0 / (2.0 * kV9Pi)) * std::log(r_outer / r_inner);
}

[[nodiscard]] inline CoaxialAnalyticalResult verify_coaxial_analytical(
    double r_inner,
    double r_outer,
    double current_A,
    double reported_L_per_m,
    double tol = 1e-10) noexcept {
    CoaxialAnalyticalResult res;
    if (!std::isfinite(r_inner) || !std::isfinite(r_outer) ||
        !std::isfinite(current_A) || !std::isfinite(reported_L_per_m) ||
        r_inner <= 0.0 || r_outer <= r_inner || current_A <= 0.0) {
        return res;
    }
    res.L_per_m_exact = exact_coaxial_inductance_per_m(r_inner, r_outer);
    res.B_inner_T = (kMu0 * current_A) / (2.0 * kV9Pi * r_inner);
    res.B_outer_T = (kMu0 * current_A) / (2.0 * kV9Pi * r_outer);

    // Independently integrate U' = (1/(2*mu0)) int_{r_i}^{r_o} B_theta(r)^2 * 2*pi*r dr
    // via 64-panel 4-point Gauss-Legendre quadrature
    static constexpr double gp[4] = {
        -0.8611363115940526, -0.3399810435848563,
         0.3399810435848563,  0.8611363115940526
    };
    static constexpr double gw[4] = {
        0.3478548451374538, 0.6521451548625461,
        0.6521451548625461, 0.3478548451374538
    };
    const int n_panels = 64;
    const double dr = (r_outer - r_inner) / static_cast<double>(n_panels);
    double U_prime = 0.0;
    for (int p = 0; p < n_panels; ++p) {
        const double ra = r_inner + static_cast<double>(p) * dr;
        const double rb = ra + dr;
        const double mid = 0.5 * (ra + rb);
        const double half = 0.5 * (rb - ra);
        for (int q = 0; q < 4; ++q) {
            const double r = mid + half * gp[q];
            const double B_th = (kMu0 * current_A) / (2.0 * kV9Pi * r);
            U_prime += half * gw[q] * (0.5 / kMu0) * B_th * B_th * (2.0 * kV9Pi * r);
        }
    }
    res.L_per_m_integrated = 2.0 * U_prime / (current_A * current_A);
    res.L_rel_err = std::abs(reported_L_per_m - res.L_per_m_exact) / res.L_per_m_exact;
    const double quad_err = std::abs(res.L_per_m_integrated - res.L_per_m_exact) / res.L_per_m_exact;
    res.passed = (res.L_rel_err < tol) && (quad_err < 1e-12);
    return res;
}

[[nodiscard]] inline Magnetostatics3DProblem make_busbar_loop_3d(
    int nx = 25,
    int ny = 25,
    int nz = 25,
    double current_A = 1000.0,
    double box_L = 0.24) {
    Magnetostatics3DProblem prob;
    prob.nx = nx;
    prob.ny = ny;
    prob.nz = nz;
    prob.Lx = box_L;
    prob.Ly = box_L;
    prob.Lz = box_L;
    prob.current_A = current_A;

    const std::size_t n = static_cast<std::size_t>(nx) *
                          static_cast<std::size_t>(ny) *
                          static_cast<std::size_t>(nz);
    prob.Jx.assign(n, 0.0);
    prob.Jy.assign(n, 0.0);
    prob.Jz.assign(n, 0.0);

    // Closed rectangular DC busbar loop centered in the 3D PEC enclosure
    prob.loop_i1 = std::max(2, nx / 4);
    prob.loop_i2 = std::min(nx - 3, nx - 1 - prob.loop_i1);
    prob.loop_j1 = std::max(2, ny / 4);
    prob.loop_j2 = std::min(ny - 3, ny - 1 - prob.loop_j1);
    prob.loop_k = nz / 2;

    const double hx = prob.hx();
    const double hy = prob.hy();
    const double hz = prob.hz();
    const double Jx_mag = current_A / (hy * hz);
    const double Jy_mag = current_A / (hx * hz);

    // Counter-clockwise loop in XY plane at k = loop_k -> +Bz inside loop
    for (int i = prob.loop_i1; i < prob.loop_i2; ++i) {
        prob.Jx[prob.idx(i, prob.loop_j1, prob.loop_k)] += Jx_mag;
        prob.Jx[prob.idx(i, prob.loop_j2, prob.loop_k)] -= Jx_mag;
    }
    for (int j = prob.loop_j1; j < prob.loop_j2; ++j) {
        prob.Jy[prob.idx(prob.loop_i2, j, prob.loop_k)] += Jy_mag;
        prob.Jy[prob.idx(prob.loop_i1, j, prob.loop_k)] -= Jy_mag;
    }
    return prob;
}

[[nodiscard]] inline Magnetostatics3DProblem make_3d_saddle_coil(
    int nx = 17,
    int ny = 17,
    int nz = 17,
    double current_A = 1000.0,
    double box_L = 0.24) {
    // 3D closed busbar loop with vertical risers so Jx, Jy, AND Jz are all active
    Magnetostatics3DProblem prob = make_busbar_loop_3d(nx, ny, nz, current_A, box_L);
    const int k1 = std::max(2, nz / 3);
    const int k2 = std::min(nz - 3, 2 * nz / 3);
    const int i1 = prob.loop_i1;
    const int i2 = prob.loop_i2;
    const int j1 = prob.loop_j1;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double hz = prob.hz();
    const double Jx_mag = 0.5 * current_A / (hy * hz);
    const double Jz_mag = 0.5 * current_A / (hx * hy);

    // Closed secondary loop in XZ plane at j = j1: +x at k1, +z at i2, -x at k2, -z at i1
    for (int i = i1; i < i2; ++i) {
        prob.Jx[prob.idx(i, j1, k1)] += Jx_mag;
        prob.Jx[prob.idx(i, j1, k2)] -= Jx_mag;
    }
    for (int k = k1; k < k2; ++k) {
        prob.Jz[prob.idx(i2, j1, k)] += Jz_mag;
        prob.Jz[prob.idx(i1, j1, k)] -= Jz_mag;
    }
    return prob;
}

inline void compute_curl_B_3d(
    const Magnetostatics3DProblem& prob,
    const std::vector<double>& Ax,
    const std::vector<double>& Ay,
    const std::vector<double>& Az,
    std::vector<double>& Bx,
    std::vector<double>& By,
    std::vector<double>& Bz) {
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t n = static_cast<std::size_t>(nx) *
                          static_cast<std::size_t>(ny) *
                          static_cast<std::size_t>(nz);
    Bx.assign(n, 0.0);
    By.assign(n, 0.0);
    Bz.assign(n, 0.0);

    const double inv_hx = 1.0 / prob.hx();
    const double inv_hy = 1.0 / prob.hy();
    const double inv_hz = 1.0 / prob.hz();

    // Bx on x-faces: 0 <= i <= nx-1, 0 <= j <= ny-2, 0 <= k <= nz-2
    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double dAz_dy = (Az[prob.idx(i, j + 1, k)] - Az[id]) * inv_hy;
                const double dAy_dz = (Ay[prob.idx(i, j, k + 1)] - Ay[id]) * inv_hz;
                Bx[id] = dAz_dy - dAy_dz;
            }
        }
    }
    // By on y-faces: 0 <= i <= nx-2, 0 <= j <= ny-1, 0 <= k <= nz-2
    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double dAx_dz = (Ax[prob.idx(i, j, k + 1)] - Ax[id]) * inv_hz;
                const double dAz_dx = (Az[prob.idx(i + 1, j, k)] - Az[id]) * inv_hx;
                By[id] = dAx_dz - dAz_dx;
            }
        }
    }
    // Bz on z-faces: 0 <= i <= nx-2, 0 <= j <= ny-2, 0 <= k <= nz-1
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double dAy_dx = (Ay[prob.idx(i + 1, j, k)] - Ay[id]) * inv_hx;
                const double dAx_dy = (Ax[prob.idx(i, j + 1, k)] - Ax[id]) * inv_hy;
                Bz[id] = dAy_dx - dAx_dy;
            }
        }
    }
}

[[nodiscard]] inline Magnetostatics3DVerification verify_magnetostatics_3d(
    const Magnetostatics3DProblem& prob,
    const std::vector<double>& Ax,
    const std::vector<double>& Ay,
    const std::vector<double>& Az,
    const std::vector<double>& Bx,
    const std::vector<double>& By,
    const std::vector<double>& Bz,
    double poisson_tol = 1e-10,
    double div_B_tol = 1e-12,
    double energy_tol = 1e-6) {
    Magnetostatics3DVerification v;
    const int nx = prob.nx;
    const int ny = prob.ny;
    const int nz = prob.nz;
    const std::size_t n = static_cast<std::size_t>(nx) *
                          static_cast<std::size_t>(ny) *
                          static_cast<std::size_t>(nz);
    if (nx < 5 || ny < 5 || nz < 5 ||
        Ax.size() != n || Ay.size() != n || Az.size() != n ||
        Bx.size() != n || By.size() != n || Bz.size() != n) {
        return v;
    }

    for (std::size_t idx = 0; idx < n; ++idx) {
        if (!std::isfinite(Ax[idx]) || !std::isfinite(Ay[idx]) || !std::isfinite(Az[idx]) ||
            !std::isfinite(Bx[idx]) || !std::isfinite(By[idx]) || !std::isfinite(Bz[idx])) {
            return v;
        }
    }
    v.finite_ok = true;

    const double hx = prob.hx();
    const double hy = prob.hy();
    const double hz = prob.hz();
    const double inv_hx = 1.0 / hx;
    const double inv_hy = 1.0 / hy;
    const double inv_hz = 1.0 / hz;
    const double inv_hx2 = inv_hx * inv_hx;
    const double inv_hy2 = inv_hy * inv_hy;
    const double inv_hz2 = inv_hz * inv_hz;
    const double dV = hx * hy * hz;

    // 1. Verify PEC tangential boundary conditions on A
    double bc_err = 0.0;
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1) {
                    if (i < nx - 1) bc_err = std::max(bc_err, std::abs(Ax[id]));
                }
                if (i == 0 || i == nx - 1 || k == 0 || k == nz - 1) {
                    if (j < ny - 1) bc_err = std::max(bc_err, std::abs(Ay[id]));
                }
                if (i == 0 || i == nx - 1 || j == 0 || j == ny - 1) {
                    if (k < nz - 1) bc_err = std::max(bc_err, std::abs(Az[id]));
                }
            }
        }
    }
    v.pec_bc_err_inf = bc_err;

    // 2. Verify discrete Poisson residual: -nabla_h^2 A = mu_0 J
    double max_res = 0.0;
    double max_rhs = 0.0;
    double max_A = 0.0;
    double energy_J = 0.0;

    // Ax interior: 0 <= i <= nx-2, 1 <= j <= ny-2, 1 <= k <= nz-2
    for (int k = 1; k < nz - 1; ++k) {
        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double c = Ax[id];
                const double xm = (i > 0) ? Ax[prob.idx(i - 1, j, k)] : c;
                const double xp = (i < nx - 2) ? Ax[prob.idx(i + 1, j, k)] : c;
                const double ym = Ax[prob.idx(i, j - 1, k)];
                const double yp = Ax[prob.idx(i, j + 1, k)];
                const double zm = Ax[prob.idx(i, j, k - 1)];
                const double zp = Ax[prob.idx(i, j, k + 1)];
                const double lhs = -((xm - 2.0 * c + xp) * inv_hx2 +
                                     (ym - 2.0 * c + yp) * inv_hy2 +
                                     (zm - 2.0 * c + zp) * inv_hz2);
                const double rhs = kMu0 * prob.Jx[id];
                max_res = std::max(max_res, std::abs(lhs - rhs));
                max_rhs = std::max(max_rhs, std::abs(rhs));
                max_A = std::max(max_A, std::abs(c));
                energy_J += 0.5 * prob.Jx[id] * c * dV;
            }
        }
    }
    // Ay interior: 1 <= i <= nx-2, 0 <= j <= ny-2, 1 <= k <= nz-2
    for (int k = 1; k < nz - 1; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double c = Ay[id];
                const double xm = Ay[prob.idx(i - 1, j, k)];
                const double xp = Ay[prob.idx(i + 1, j, k)];
                const double ym = (j > 0) ? Ay[prob.idx(i, j - 1, k)] : c;
                const double yp = (j < ny - 2) ? Ay[prob.idx(i, j + 1, k)] : c;
                const double zm = Ay[prob.idx(i, j, k - 1)];
                const double zp = Ay[prob.idx(i, j, k + 1)];
                const double lhs = -((xm - 2.0 * c + xp) * inv_hx2 +
                                     (ym - 2.0 * c + yp) * inv_hy2 +
                                     (zm - 2.0 * c + zp) * inv_hz2);
                const double rhs = kMu0 * prob.Jy[id];
                max_res = std::max(max_res, std::abs(lhs - rhs));
                max_rhs = std::max(max_rhs, std::abs(rhs));
                max_A = std::max(max_A, std::abs(c));
                energy_J += 0.5 * prob.Jy[id] * c * dV;
            }
        }
    }
    // Az interior: 1 <= i <= nx-2, 1 <= j <= ny-2, 0 <= k <= nz-2
    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double c = Az[id];
                const double xm = Az[prob.idx(i - 1, j, k)];
                const double xp = Az[prob.idx(i + 1, j, k)];
                const double ym = Az[prob.idx(i, j - 1, k)];
                const double yp = Az[prob.idx(i, j + 1, k)];
                const double zm = (k > 0) ? Az[prob.idx(i, j, k - 1)] : c;
                const double zp = (k < nz - 2) ? Az[prob.idx(i, j, k + 1)] : c;
                const double lhs = -((xm - 2.0 * c + xp) * inv_hx2 +
                                     (ym - 2.0 * c + yp) * inv_hy2 +
                                     (zm - 2.0 * c + zp) * inv_hz2);
                const double rhs = kMu0 * prob.Jz[id];
                max_res = std::max(max_res, std::abs(lhs - rhs));
                max_rhs = std::max(max_rhs, std::abs(rhs));
                max_A = std::max(max_A, std::abs(c));
                energy_J += 0.5 * prob.Jz[id] * c * dV;
            }
        }
    }
    v.poisson_rel_res_inf = (max_rhs > 0.0) ? (max_res / max_rhs) : max_res;
    v.energy_J = energy_J;

    // 3. Verify discrete Coulomb gauge (div_h^- A = 0) and div_h^- J = 0
    double max_div_A = 0.0;
    double max_div_J = 0.0;
    double max_J = 0.0;
    for (int k = 1; k < nz - 1; ++k) {
        for (int j = 1; j < ny - 1; ++j) {
            for (int i = 1; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double dA = (Ax[id] - Ax[prob.idx(i - 1, j, k)]) * inv_hx +
                                  (Ay[id] - Ay[prob.idx(i, j - 1, k)]) * inv_hy +
                                  (Az[id] - Az[prob.idx(i, j, k - 1)]) * inv_hz;
                const double dJ = (prob.Jx[id] - prob.Jx[prob.idx(i - 1, j, k)]) * inv_hx +
                                  (prob.Jy[id] - prob.Jy[prob.idx(i, j - 1, k)]) * inv_hy +
                                  (prob.Jz[id] - prob.Jz[prob.idx(i, j, k - 1)]) * inv_hz;
                max_div_A = std::max(max_div_A, std::abs(dA));
                max_div_J = std::max(max_div_J, std::abs(dJ));
                max_J = std::max({max_J, std::abs(prob.Jx[id]),
                                  std::abs(prob.Jy[id]), std::abs(prob.Jz[id])});
            }
        }
    }
    const double h_min = std::min({hx, hy, hz});
    v.coulomb_gauge_err = (max_A > 0.0) ? (max_div_A / (max_A / h_min)) : max_div_A;
    v.div_J_rel_inf = (max_J > 0.0) ? (max_div_J / (max_J / h_min)) : max_div_J;

    // 4. Independently compute curl(A), check B consistency, magnetic energy U_B, and |B|_max
    std::vector<double> Bx_ref, By_ref, Bz_ref;
    compute_curl_B_3d(prob, Ax, Ay, Az, Bx_ref, By_ref, Bz_ref);

    double max_curl_diff = 0.0;
    double max_B = 0.0;
    double sum_B2 = 0.0;

    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                max_curl_diff = std::max(max_curl_diff, std::abs(Bx[id] - Bx_ref[id]));
                max_B = std::max(max_B, std::abs(Bx[id]));
                sum_B2 += Bx[id] * Bx[id];
            }
        }
    }
    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                max_curl_diff = std::max(max_curl_diff, std::abs(By[id] - By_ref[id]));
                max_B = std::max(max_B, std::abs(By[id]));
                sum_B2 += By[id] * By[id];
            }
        }
    }
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                max_curl_diff = std::max(max_curl_diff, std::abs(Bz[id] - Bz_ref[id]));
                max_B = std::max(max_B, std::abs(Bz[id]));
                sum_B2 += Bz[id] * Bz[id];
            }
        }
    }

    v.B_max_T = max_B;
    v.curl_consistency_err = (max_B > 0.0) ? (max_curl_diff / max_B) : max_curl_diff;
    v.energy_B = (0.5 / kMu0) * sum_B2 * dV;
    v.energy_rel_err = (v.energy_B > 0.0)
                           ? std::abs(v.energy_J - v.energy_B) / v.energy_B
                           : std::numeric_limits<double>::infinity();
    v.inductance_H = (prob.current_A > 0.0)
                         ? (2.0 * v.energy_B / (prob.current_A * prob.current_A))
                         : 0.0;

    // 5. Verify exact discrete divergence-free flux density: div_h^+ B = 0
    double max_div_B = 0.0;
    for (int k = 0; k < nz - 1; ++k) {
        for (int j = 0; j < ny - 1; ++j) {
            for (int i = 0; i < nx - 1; ++i) {
                const std::size_t id = prob.idx(i, j, k);
                const double dB = (Bx[prob.idx(i + 1, j, k)] - Bx[id]) * inv_hx +
                                  (By[prob.idx(i, j + 1, k)] - By[id]) * inv_hy +
                                  (Bz[prob.idx(i, j, k + 1)] - Bz[id]) * inv_hz;
                max_div_B = std::max(max_div_B, std::abs(dB));
            }
        }
    }
    v.div_B_rel_inf = (max_B > 0.0) ? (max_div_B / (max_B / h_min)) : max_div_B;

    // 6. Center Bz vs free-space Biot-Savart analytical formula
    const int ic = (prob.loop_i1 + prob.loop_i2 - 1) / 2;
    const int jc = (prob.loop_j1 + prob.loop_j2 - 1) / 2;
    v.Bz_center_T = Bz[prob.idx(ic, jc, prob.loop_k)];
    v.Bz_biot_savart_T = exact_rect_loop_center_Bz(
        prob.current_A, prob.loop_width_x(), prob.loop_width_y());
    v.Bz_center_rel_err = (v.Bz_biot_savart_T > 0.0)
                              ? std::abs(v.Bz_center_T - v.Bz_biot_savart_T) / v.Bz_biot_savart_T
                              : 0.0;

    v.passed = v.finite_ok &&
               (v.pec_bc_err_inf < 1e-13) &&
               (v.poisson_rel_res_inf < poisson_tol) &&
               (v.curl_consistency_err < div_B_tol) &&
               (v.div_B_rel_inf < div_B_tol) &&
               (v.energy_B > 0.0) &&
               (v.energy_rel_err < energy_tol) &&
               (v.inductance_H > 0.0);
    return v;
}

// ============================================================================
// 2. 2D LEFM Fracture-Mechanics J-Integral & Paris-Law Fatigue Oracle (v22)
//    - Upper-half symmetric Single-Edge Notched Tension (SENT) plate:
//        * Width W = 1.0 m, half-height H = 2.0 m (total 2H = 4W)
//        * Crack along y = 0 for 0 <= x <= a (traction-free)
//        * Uncracked ligament along y = 0 for a <= x <= W (symmetry u_y = 0)
//        * Corner pin u_x(W, 0) = 0 to remove horizontal rigid-body mode
//        * Remote uniform tensile traction t_y = sigma_0 on y = H
//        * Plane-strain linear elasticity: E' = E / (1 - nu^2)
//    - Independently verifies:
//        (a) 2D Q4 FEM equilibrium ||K u - f||_inf / ||f||_inf < 1e-11
//        (b) Eshelby domain J-integral across 3 nested annular rings
//        (c) Path independence max|J_i - J_j| / J_mean < 0.05
//        (d) K_I = sqrt(E' * J_mean) vs Tada-Paris-Irwin handbook formula (< 0.05)
//        (e) Paris-law fatigue cycle integration da/dN = C (Delta K)^m (< 1e-9)
// ============================================================================

struct Fracture2DProblem {
    int nx = 50;
    int ny = 60;
    double W = 1.0;          // Plate width (m)
    double H = 2.0;          // Half-height (m); full height 2H = 4W
    double a = 0.30;         // Edge crack length (m)
    int i_tip = 15;          // Crack-tip node index along x
    double E = 210.0e9;      // Young's modulus (Pa, 4340 alloy steel)
    double nu = 0.30;        // Poisson's ratio
    double sigma_0 = 25.0e6; // Remote tensile stress (Pa, 25 MPa)
    double K_IC = 60.0e6;    // Plane-strain fracture toughness (Pa*sqrt(m), 60 MPa*sqrt(m))
    double paris_C = 1.5e-11;// Paris coefficient in m/cycle * (MPa*sqrt(m))^(-m)
    double paris_m = 3.0;    // Paris exponent

    std::vector<double> x_nodes; // size nx + 1
    std::vector<double> y_nodes; // size ny + 1
    std::array<int, 3> ring_radii = {3, 5, 7}; // Element-layer box radii for 3 J-rings

    [[nodiscard]] inline int n_nodes() const noexcept { return (nx + 1) * (ny + 1); }
    [[nodiscard]] inline int ndof() const noexcept { return 2 * n_nodes(); }
    [[nodiscard]] inline int node_id(int i, int j) const noexcept { return j * (nx + 1) + i; }
    [[nodiscard]] inline double effective_modulus() const noexcept {
        return E / (1.0 - nu * nu);
    }
    [[nodiscard]] inline bool is_dof_fixed(int dof) const noexcept {
        const int nid = dof / 2;
        const int comp = dof % 2;
        const int j = nid / (nx + 1);
        const int i = nid % (nx + 1);
        if (j == 0 && comp == 1 && i >= i_tip) return true; // u_y = 0 on uncracked ligament
        if (j == 0 && i == nx && comp == 0) return true;    // u_x(W, 0) = 0 rigid-body pin
        return false;
    }
};

struct Fracture2DVerification {
    double equilibrium_rel_res_inf = 0.0;
    double bc_err_inf = 0.0;
    std::array<double, 3> J_rings = {0.0, 0.0, 0.0};
    double J_mean = 0.0;
    double J_path_spread = 0.0;
    double J_report_rel_err = 0.0;
    double KI_from_J_MPa_sqrt_m = 0.0;
    double KI_exact_MPa_sqrt_m = 0.0;
    double KI_rel_err = 0.0;
    double KI_report_rel_err = 0.0;
    double safety_factor = 0.0;
    double a_crit_m = 0.0;
    double paris_cycles_exact = 0.0;
    double paris_rel_err = 0.0;
    bool finite_ok = false;
    bool passed = false;
};

[[nodiscard]] inline double exact_tada_sent_F(double xi) noexcept {
    // Tada, Paris & Irwin (3rd ed., p. 51) SENT geometry factor, 0.5% accurate for all 0 < xi < 1
    if (xi <= 0.0) return 1.1215;
    if (xi >= 0.999) return 1.0e6;
    const double half_pi_xi = 0.5 * kV9Pi * xi;
    const double s = std::sin(half_pi_xi);
    const double c = std::cos(half_pi_xi);
    const double t = std::tan(half_pi_xi);
    const double factor1 = std::sqrt(t / half_pi_xi);
    const double one_minus_s = 1.0 - s;
    const double factor2 =
        (0.752 + 2.02 * xi + 0.37 * one_minus_s * one_minus_s * one_minus_s) / c;
    return factor1 * factor2;
}

[[nodiscard]] inline double exact_tada_sent_KI_Pa(double sigma_Pa, double a, double W) noexcept {
    if (a <= 0.0 || W <= 0.0 || a >= W) return 0.0;
    return sigma_Pa * std::sqrt(kV9Pi * a) * exact_tada_sent_F(a / W);
}

[[nodiscard]] inline double exact_critical_crack_length(
    double sigma_Pa,
    double W,
    double K_IC_Pa) noexcept {
    if (sigma_Pa <= 0.0 || W <= 0.0 || K_IC_Pa <= 0.0) return 0.0;
    double lo = 1.0e-9 * W;
    double hi = 0.95 * W;
    if (exact_tada_sent_KI_Pa(sigma_Pa, hi, W) < K_IC_Pa) {
        return hi;
    }
    for (int it = 0; it < 100; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (exact_tada_sent_KI_Pa(sigma_Pa, mid, W) < K_IC_Pa) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

[[nodiscard]] inline double exact_paris_fatigue_cycles(
    double a0,
    double a_crit,
    double delta_sigma_Pa,
    double W,
    double paris_C,
    double paris_m) noexcept {
    if (a0 <= 0.0 || a_crit <= a0 || a_crit >= W ||
        delta_sigma_Pa <= 0.0 || paris_C <= 0.0 || paris_m <= 0.0) {
        return 0.0;
    }
    // 256-panel 4-point Gauss-Legendre quadrature of int_{a0}^{a_crit} da / (C * (Delta K [MPa*sqrt(m)])^m)
    static constexpr double gp[4] = {
        -0.8611363115940526, -0.3399810435848563,
         0.3399810435848563,  0.8611363115940526
    };
    static constexpr double gw[4] = {
        0.3478548451374538, 0.6521451548625461,
        0.6521451548625461, 0.3478548451374538
    };
    const int n_panels = 256;
    const double da = (a_crit - a0) / static_cast<double>(n_panels);
    double cycles = 0.0;
    for (int p = 0; p < n_panels; ++p) {
        const double aa = a0 + static_cast<double>(p) * da;
        const double ab = aa + da;
        const double mid = 0.5 * (aa + ab);
        const double half = 0.5 * (ab - aa);
        for (int q = 0; q < 4; ++q) {
            const double a_cur = mid + half * gp[q];
            const double dK_MPa = exact_tada_sent_KI_Pa(delta_sigma_Pa, a_cur, W) * 1.0e-6;
            const double rate = paris_C * std::pow(dK_MPa, paris_m);
            cycles += half * gw[q] / rate;
        }
    }
    return cycles;
}

[[nodiscard]] inline Fracture2DProblem make_sent_fracture_2d(
    double a_over_W = 0.30,
    int nx = 50,
    int ny = 60,
    double W = 1.0,
    double H = 2.0,
    double sigma_0 = 25.0e6,
    double E = 210.0e9,
    double nu = 0.30,
    double K_IC = 60.0e6) {
    Fracture2DProblem prob;
    prob.nx = nx;
    prob.ny = ny;
    prob.W = W;
    prob.H = H;
    prob.E = E;
    prob.nu = nu;
    prob.sigma_0 = sigma_0;
    prob.K_IC = K_IC;

    prob.i_tip = std::clamp(
        static_cast<int>(std::llround(a_over_W * static_cast<double>(nx))),
        4, nx - 4);
    prob.a = static_cast<double>(prob.i_tip) * (W / static_cast<double>(nx));

    // Uniform x-grid so crack tip lands exactly on node i_tip
    prob.x_nodes.resize(static_cast<std::size_t>(nx + 1));
    const double dx = W / static_cast<double>(nx);
    for (int i = 0; i <= nx; ++i) {
        prob.x_nodes[static_cast<std::size_t>(i)] = static_cast<double>(i) * dx;
    }

    // Graded y-grid: square elements near crack plane y = 0, gently stretched toward y = H
    prob.y_nodes.resize(static_cast<std::size_t>(ny + 1));
    const int ny_fine = std::min(ny / 2, std::max(10, nx / 3));
    const double y_fine_end = std::min(0.4 * H, static_cast<double>(ny_fine) * dx);
    const double dy_fine = y_fine_end / static_cast<double>(ny_fine);
    for (int j = 0; j <= ny_fine; ++j) {
        prob.y_nodes[static_cast<std::size_t>(j)] = static_cast<double>(j) * dy_fine;
    }
    const int ny_coarse = ny - ny_fine;
    const double y_rem = H - y_fine_end;
    if (ny_coarse > 0) {
        // Solve geometric progression sum_{k=0}^{ny_coarse-1} dy_fine * r^k = y_rem
        double r_lo = 1.0;
        double r_hi = 1.5;
        auto geom_sum = [&](double r) {
            if (std::abs(r - 1.0) < 1e-12) return dy_fine * static_cast<double>(ny_coarse);
            return dy_fine * (std::pow(r, ny_coarse) - 1.0) / (r - 1.0);
        };
        while (geom_sum(r_hi) < y_rem) r_hi *= 1.5;
        for (int it = 0; it < 80; ++it) {
            const double mid = 0.5 * (r_lo + r_hi);
            if (geom_sum(mid) < y_rem) r_lo = mid;
            else r_hi = mid;
        }
        const double r = 0.5 * (r_lo + r_hi);
        double step = dy_fine;
        for (int k = 1; k <= ny_coarse; ++k) {
            prob.y_nodes[static_cast<std::size_t>(ny_fine + k)] =
                prob.y_nodes[static_cast<std::size_t>(ny_fine + k - 1)] + step;
            step *= r;
        }
        prob.y_nodes[static_cast<std::size_t>(ny)] = H;
    }

    // Choose 3 nested annular rings fitting strictly inside the fine uniform region and plate width
    const int max_r = std::min({prob.i_tip - 1, nx - prob.i_tip - 1, ny_fine - 2});
    const int r3 = std::max(3, std::min(7, max_r));
    const int r2 = std::max(2, std::min(5, r3 - 1));
    const int r1 = std::max(1, std::min(3, r2 - 1));
    prob.ring_radii = {r1, r2, r3};
    return prob;
}

inline void plane_strain_D(double E, double nu, double D[3][3]) noexcept {
    const double c = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
    D[0][0] = c * (1.0 - nu); D[0][1] = c * nu;         D[0][2] = 0.0;
    D[1][0] = c * nu;         D[1][1] = c * (1.0 - nu); D[1][2] = 0.0;
    D[2][0] = 0.0;            D[2][1] = 0.0;            D[2][2] = c * 0.5 * (1.0 - 2.0 * nu);
}

inline void q4_rect_stiffness(
    double dx,
    double dy,
    const double D[3][3],
    double Ke[8][8]) noexcept {
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 8; ++c)
            Ke[r][c] = 0.0;

    static constexpr double g = 0.57735026918962576451; // 1/sqrt(3)
    static constexpr double xi_g[4]  = {-g,  g,  g, -g};
    static constexpr double eta_g[4] = {-g, -g,  g,  g};
    const double detJ = 0.25 * dx * dy;
    const double inv_dx_half = 2.0 / dx;
    const double inv_dy_half = 2.0 / dy;

    for (int gp = 0; gp < 4; ++gp) {
        const double xi = xi_g[gp];
        const double eta = eta_g[gp];
        // Q4 node ordering: 0:(0,0), 1:(1,0), 2:(1,1), 3:(0,1)
        const double dNdx[4] = {
            -0.25 * (1.0 - eta) * inv_dx_half,
             0.25 * (1.0 - eta) * inv_dx_half,
             0.25 * (1.0 + eta) * inv_dx_half,
            -0.25 * (1.0 + eta) * inv_dx_half
        };
        const double dNdy[4] = {
            -0.25 * (1.0 - xi) * inv_dy_half,
            -0.25 * (1.0 + xi) * inv_dy_half,
             0.25 * (1.0 + xi) * inv_dy_half,
             0.25 * (1.0 - xi) * inv_dy_half
        };

        double B[3][8] = {};
        for (int a = 0; a < 4; ++a) {
            B[0][2 * a]     = dNdx[a];
            B[1][2 * a + 1] = dNdy[a];
            B[2][2 * a]     = dNdy[a];
            B[2][2 * a + 1] = dNdx[a];
        }
        double DB[3][8] = {};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 8; ++c) {
                DB[r][c] = D[r][0] * B[0][c] + D[r][1] * B[1][c] + D[r][2] * B[2][c];
            }
        }
        for (int r = 0; r < 8; ++r) {
            for (int c = 0; c < 8; ++c) {
                Ke[r][c] += detJ * (B[0][r] * DB[0][c] + B[1][r] * DB[1][c] + B[2][r] * DB[2][c]);
            }
        }
    }
}

[[nodiscard]] inline std::vector<double> assemble_sent_rhs(const Fracture2DProblem& prob) {
    std::vector<double> f(static_cast<std::size_t>(prob.ndof()), 0.0);
    const int j_top = prob.ny;
    for (int ex = 0; ex < prob.nx; ++ex) {
        const double dx = prob.x_nodes[static_cast<std::size_t>(ex + 1)] -
                          prob.x_nodes[static_cast<std::size_t>(ex)];
        const double nodal_fy = 0.5 * prob.sigma_0 * dx;
        const int n0 = prob.node_id(ex, j_top);
        const int n1 = prob.node_id(ex + 1, j_top);
        f[static_cast<std::size_t>(2 * n0 + 1)] += nodal_fy;
        f[static_cast<std::size_t>(2 * n1 + 1)] += nodal_fy;
    }
    return f;
}

[[nodiscard]] inline double evaluate_domain_J_ring(
    const Fracture2DProblem& prob,
    const std::vector<double>& u,
    int ring_radius) {
    double D[3][3];
    plane_strain_D(prob.E, prob.nu, D);

    static constexpr double g = 0.57735026918962576451;
    static constexpr double xi_g[4]  = {-g,  g,  g, -g};
    static constexpr double eta_g[4] = {-g, -g,  g,  g};

    auto q_node = [&](int i, int j) -> double {
        const int dist = std::max(std::abs(i - prob.i_tip), j);
        return (dist <= ring_radius) ? 1.0 : 0.0;
    };

    double J_upper = 0.0;
    const int ex_lo = std::max(0, prob.i_tip - ring_radius - 1);
    const int ex_hi = std::min(prob.nx - 1, prob.i_tip + ring_radius);
    const int ey_hi = std::min(prob.ny - 1, ring_radius);

    for (int ey = 0; ey <= ey_hi; ++ey) {
        const double dy = prob.y_nodes[static_cast<std::size_t>(ey + 1)] -
                          prob.y_nodes[static_cast<std::size_t>(ey)];
        const double inv_dy_half = 2.0 / dy;
        for (int ex = ex_lo; ex <= ex_hi; ++ex) {
            const double q0 = q_node(ex,     ey);
            const double q1 = q_node(ex + 1, ey);
            const double q2 = q_node(ex + 1, ey + 1);
            const double q3 = q_node(ex,     ey + 1);
            // Only elements where q transitions from 1 to 0 contribute to grad(q)
            if (q0 == q1 && q1 == q2 && q2 == q3) continue;

            const double dx = prob.x_nodes[static_cast<std::size_t>(ex + 1)] -
                              prob.x_nodes[static_cast<std::size_t>(ex)];
            const double detJ = 0.25 * dx * dy;
            const double inv_dx_half = 2.0 / dx;

            const int nids[4] = {
                prob.node_id(ex,     ey),
                prob.node_id(ex + 1, ey),
                prob.node_id(ex + 1, ey + 1),
                prob.node_id(ex,     ey + 1)
            };
            double ux_e[4], uy_e[4];
            for (int a = 0; a < 4; ++a) {
                ux_e[a] = u[static_cast<std::size_t>(2 * nids[a])];
                uy_e[a] = u[static_cast<std::size_t>(2 * nids[a] + 1)];
            }
            const double q_e[4] = {q0, q1, q2, q3};

            for (int gp = 0; gp < 4; ++gp) {
                const double xi = xi_g[gp];
                const double eta = eta_g[gp];
                const double dNdx[4] = {
                    -0.25 * (1.0 - eta) * inv_dx_half,
                     0.25 * (1.0 - eta) * inv_dx_half,
                     0.25 * (1.0 + eta) * inv_dx_half,
                    -0.25 * (1.0 + eta) * inv_dx_half
                };
                const double dNdy[4] = {
                    -0.25 * (1.0 - xi) * inv_dy_half,
                    -0.25 * (1.0 + xi) * inv_dy_half,
                     0.25 * (1.0 + xi) * inv_dy_half,
                     0.25 * (1.0 - xi) * inv_dy_half
                };

                double dux_dx = 0.0, dux_dy = 0.0, duy_dx = 0.0, duy_dy = 0.0;
                double dq_dx = 0.0, dq_dy = 0.0;
                for (int a = 0; a < 4; ++a) {
                    dux_dx += dNdx[a] * ux_e[a];
                    dux_dy += dNdy[a] * ux_e[a];
                    duy_dx += dNdx[a] * uy_e[a];
                    duy_dy += dNdy[a] * uy_e[a];
                    dq_dx  += dNdx[a] * q_e[a];
                    dq_dy  += dNdy[a] * q_e[a];
                }

                const double exx = dux_dx;
                const double eyy = duy_dy;
                const double gxy = dux_dy + duy_dx;
                const double sxx = D[0][0] * exx + D[0][1] * eyy;
                const double syy = D[1][0] * exx + D[1][1] * eyy;
                const double sxy = D[2][2] * gxy;
                const double W_e = 0.5 * (sxx * exx + syy * eyy + sxy * gxy);

                // Eshelby domain J-integral integrand: (sigma_ij u_{i,1} - W_e delta_{1j}) q_{,j}
                // Note: q=1 at inner boundary, q=0 at outer boundary, so grad(q) points inward,
                // matching the standard EDI sign J = int_Omega (sigma_ij u_{i,1} - W delta_{1j}) q_{,j} dOmega
                const double term_x = (sxx * dux_dx + sxy * duy_dx - W_e) * dq_dx;
                const double term_y = (sxy * dux_dx + syy * duy_dx) * dq_dy;
                J_upper += detJ * (term_x + term_y);
            }
        }
    }
    return 2.0 * J_upper; // Full-plate J = 2 * upper-half J by symmetry
}

[[nodiscard]] inline Fracture2DVerification verify_fracture_2d(
    const Fracture2DProblem& prob,
    const std::vector<double>& u,
    const std::array<double, 3>& reported_J_rings,
    double reported_KI_MPa_sqrt_m,
    double reported_paris_cycles,
    double eq_tol = 1e-11,
    double path_tol = 0.05,
    double ki_tol = 0.05,
    double paris_tol = 1e-9) {
    Fracture2DVerification v;
    const int ndof = prob.ndof();
    if (static_cast<int>(u.size()) != ndof) return v;

    for (double val : u) {
        if (!std::isfinite(val)) return v;
    }
    for (double jv : reported_J_rings) {
        if (!std::isfinite(jv)) return v;
    }
    if (!std::isfinite(reported_KI_MPa_sqrt_m) || !std::isfinite(reported_paris_cycles)) {
        return v;
    }
    v.finite_ok = true;

    // 1. Check Dirichlet BCs
    double bc_err = 0.0;
    for (int d = 0; d < ndof; ++d) {
        if (prob.is_dof_fixed(d)) {
            bc_err = std::max(bc_err, std::abs(u[static_cast<std::size_t>(d)]));
        }
    }
    v.bc_err_inf = bc_err;

    // 2. Independently compute K*u - f on all free DOFs
    double D[3][3];
    plane_strain_D(prob.E, prob.nu, D);
    std::vector<double> Ku(static_cast<std::size_t>(ndof), 0.0);
    double Ke[8][8];

    for (int ey = 0; ey < prob.ny; ++ey) {
        const double dy = prob.y_nodes[static_cast<std::size_t>(ey + 1)] -
                          prob.y_nodes[static_cast<std::size_t>(ey)];
        for (int ex = 0; ex < prob.nx; ++ex) {
            const double dx = prob.x_nodes[static_cast<std::size_t>(ex + 1)] -
                              prob.x_nodes[static_cast<std::size_t>(ex)];
            q4_rect_stiffness(dx, dy, D, Ke);
            const int nids[4] = {
                prob.node_id(ex,     ey),
                prob.node_id(ex + 1, ey),
                prob.node_id(ex + 1, ey + 1),
                prob.node_id(ex,     ey + 1)
            };
            int dofs[8];
            for (int a = 0; a < 4; ++a) {
                dofs[2 * a]     = 2 * nids[a];
                dofs[2 * a + 1] = 2 * nids[a] + 1;
            }
            for (int r = 0; r < 8; ++r) {
                double acc = 0.0;
                for (int c = 0; c < 8; ++c) {
                    acc += Ke[r][c] * u[static_cast<std::size_t>(dofs[c])];
                }
                Ku[static_cast<std::size_t>(dofs[r])] += acc;
            }
        }
    }

    const std::vector<double> f = assemble_sent_rhs(prob);
    double max_res = 0.0;
    double max_f = 0.0;
    for (int d = 0; d < ndof; ++d) {
        if (!prob.is_dof_fixed(d)) {
            max_res = std::max(max_res, std::abs(Ku[static_cast<std::size_t>(d)] -
                                                 f[static_cast<std::size_t>(d)]));
            max_f = std::max(max_f, std::abs(f[static_cast<std::size_t>(d)]));
        }
    }
    v.equilibrium_rel_res_inf = (max_f > 0.0) ? (max_res / max_f) : max_res;

    // 3. Independently evaluate 3-ring Eshelby domain J-integral
    for (int r = 0; r < 3; ++r) {
        v.J_rings[static_cast<std::size_t>(r)] =
            evaluate_domain_J_ring(prob, u, prob.ring_radii[static_cast<std::size_t>(r)]);
    }
    v.J_mean = (v.J_rings[0] + v.J_rings[1] + v.J_rings[2]) / 3.0;
    const double j_min = std::min({v.J_rings[0], v.J_rings[1], v.J_rings[2]});
    const double j_max = std::max({v.J_rings[0], v.J_rings[1], v.J_rings[2]});
    v.J_path_spread = (v.J_mean > 0.0) ? ((j_max - j_min) / v.J_mean)
                                       : std::numeric_limits<double>::infinity();

    // Check reported J-rings match independent oracle evaluation AND are path-independent
    double max_j_rep_err = 0.0;
    for (int r = 0; r < 3; ++r) {
        const double ref_j = v.J_rings[static_cast<std::size_t>(r)];
        const double rep_j = reported_J_rings[static_cast<std::size_t>(r)];
        if (ref_j > 0.0) {
            max_j_rep_err = std::max(max_j_rep_err, std::abs(rep_j - ref_j) / ref_j);
        } else {
            max_j_rep_err = std::numeric_limits<double>::infinity();
        }
    }
    v.J_report_rel_err = max_j_rep_err;

    // 4. Verify K_I = sqrt(E' * J_mean) vs Tada-Paris-Irwin exact formula
    const double Ep = prob.effective_modulus();
    v.KI_from_J_MPa_sqrt_m = (v.J_mean > 0.0) ? (std::sqrt(Ep * v.J_mean) * 1.0e-6) : 0.0;
    v.KI_exact_MPa_sqrt_m = exact_tada_sent_KI_Pa(prob.sigma_0, prob.a, prob.W) * 1.0e-6;
    v.KI_rel_err = (v.KI_exact_MPa_sqrt_m > 0.0)
                       ? std::abs(v.KI_from_J_MPa_sqrt_m - v.KI_exact_MPa_sqrt_m) /
                             v.KI_exact_MPa_sqrt_m
                       : std::numeric_limits<double>::infinity();
    v.KI_report_rel_err = (v.KI_from_J_MPa_sqrt_m > 0.0)
                              ? std::abs(reported_KI_MPa_sqrt_m - v.KI_from_J_MPa_sqrt_m) /
                                    v.KI_from_J_MPa_sqrt_m
                              : std::numeric_limits<double>::infinity();
    v.safety_factor = (v.KI_from_J_MPa_sqrt_m > 0.0)
                          ? ((prob.K_IC * 1.0e-6) / v.KI_from_J_MPa_sqrt_m)
                          : 0.0;

    // 5. Verify Paris-law fatigue cycle integration from a0 to a_crit
    v.a_crit_m = exact_critical_crack_length(prob.sigma_0, prob.W, prob.K_IC);
    v.paris_cycles_exact = exact_paris_fatigue_cycles(
        prob.a, v.a_crit_m, prob.sigma_0, prob.W, prob.paris_C, prob.paris_m);
    if (v.a_crit_m <= prob.a) {
        // Already at or above critical fracture toughness -> 0 remaining cycles
        v.paris_rel_err = std::abs(reported_paris_cycles);
    } else if (v.paris_cycles_exact > 0.0) {
        v.paris_rel_err =
            std::abs(reported_paris_cycles - v.paris_cycles_exact) / v.paris_cycles_exact;
    } else {
        v.paris_rel_err = std::numeric_limits<double>::infinity();
    }

    v.passed = v.finite_ok &&
               (v.bc_err_inf < 1e-13) &&
               (v.equilibrium_rel_res_inf < eq_tol) &&
               (v.J_mean > 0.0) &&
               (v.J_path_spread < path_tol) &&
               (v.J_report_rel_err < 1e-9) &&
               (v.KI_rel_err < ki_tol) &&
               (v.KI_report_rel_err < 1e-9) &&
               (v.paris_rel_err < paris_tol);
    return v;
}

} // namespace northstar::oracle
