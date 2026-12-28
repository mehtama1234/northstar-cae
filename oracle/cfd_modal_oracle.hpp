#pragma once

#include "pde_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// 1. 2D Incompressible Navier-Stokes CFD Verifier (Staggered MAC Grid)
//    Domain: [0, Lx] x [0, Ly] with nx x ny pressure cells
//    u: (nx+1) x ny on vertical faces, v: nx x (ny+1) on horizontal faces
//    p: nx x ny at cell centers
// ============================================================================

struct LidCavityProblem {
    int nx = 65;
    int ny = 65;
    double Lx = 1.0;
    double Ly = 1.0;
    double Re = 100.0;
    double u_lid = 1.0;
    double u_bottom = 0.0;
    double v_left = 0.0;
    double v_right = 0.0;

    [[nodiscard]] inline double dx() const noexcept { return Lx / static_cast<double>(nx); }
    [[nodiscard]] inline double dy() const noexcept { return Ly / static_cast<double>(ny); }

    [[nodiscard]] inline std::size_t p_idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline std::size_t u_idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx + 1) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline std::size_t v_idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }
};

struct CfdVerificationResult {
    bool passed = false;
    double div_inf = std::numeric_limits<double>::infinity();
    double bc_normal_err = std::numeric_limits<double>::infinity();
    double mom_u_inf = std::numeric_limits<double>::infinity();
    double mom_v_inf = std::numeric_limits<double>::infinity();
    double kinetic_energy = 0.0;
    double u_centerline_min = 0.0;
    double v_centerline_max = 0.0;
    double v_centerline_min = 0.0;
    double vortex_x = 0.0;
    double vortex_y = 0.0;
    double psi_min = 0.0;
};

[[nodiscard]] inline CfdVerificationResult verify_cfd_navier_stokes(
    const LidCavityProblem& prob,
    const std::vector<double>& u,
    const std::vector<double>& v,
    const std::vector<double>& p,
    double div_tol = 1e-11,
    double mom_tol = 1e-5,
    double bc_tol = 1e-12) {
    CfdVerificationResult res{};
    if (prob.nx < 4 || prob.ny < 4 || prob.Lx <= 0.0 || prob.Ly <= 0.0 ||
        !std::isfinite(prob.Re) || prob.Re <= 0.0) {
        return res;
    }

    const std::size_t nu = static_cast<std::size_t>(prob.nx + 1) * static_cast<std::size_t>(prob.ny);
    const std::size_t nv = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny + 1);
    const std::size_t np = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (u.size() != nu || v.size() != nv || p.size() != np) {
        return res;
    }

    for (double val : u) {
        if (!std::isfinite(val)) return res;
    }
    for (double val : v) {
        if (!std::isfinite(val)) return res;
    }
    for (double val : p) {
        if (!std::isfinite(val)) return res;
    }

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double inv_dx = 1.0 / dx;
    const double inv_dy = 1.0 / dy;
    const double inv_dx2 = inv_dx * inv_dx;
    const double inv_dy2 = inv_dy * inv_dy;
    const double nu_visc = 1.0 / prob.Re;

    // 1. Impermeable wall normal BCs
    double bc_err = 0.0;
    for (int j = 0; j < ny; ++j) {
        bc_err = std::max(bc_err, std::abs(u[prob.u_idx(0, j)]));
        bc_err = std::max(bc_err, std::abs(u[prob.u_idx(nx, j)]));
    }
    for (int i = 0; i < nx; ++i) {
        bc_err = std::max(bc_err, std::abs(v[prob.v_idx(i, 0)]));
        bc_err = std::max(bc_err, std::abs(v[prob.v_idx(i, ny)]));
    }

    // 2. Exact discrete incompressibility div(u,v) = 0 at every pressure cell
    double div_inf = 0.0;
    double ke = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double du = (u[prob.u_idx(i + 1, j)] - u[prob.u_idx(i, j)]) * inv_dx;
            const double dv = (v[prob.v_idx(i, j + 1)] - v[prob.v_idx(i, j)]) * inv_dy;
            div_inf = std::max(div_inf, std::abs(du + dv));

            const double uc = 0.5 * (u[prob.u_idx(i, j)] + u[prob.u_idx(i + 1, j)]);
            const double vc = 0.5 * (v[prob.v_idx(i, j)] + v[prob.v_idx(i, j + 1)]);
            ke += 0.5 * (uc * uc + vc * vc) * dx * dy;
        }
    }

    // Ghost-cell helpers encoding tangential no-slip / moving lid BCs
    auto u_at = [&](int i, int j) -> double {
        if (j < 0) return 2.0 * prob.u_bottom - u[prob.u_idx(i, 0)];
        if (j >= ny) return 2.0 * prob.u_lid - u[prob.u_idx(i, ny - 1)];
        return u[prob.u_idx(i, j)];
    };
    auto v_at = [&](int i, int j) -> double {
        if (i < 0) return 2.0 * prob.v_left - v[prob.v_idx(0, j)];
        if (i >= nx) return 2.0 * prob.v_right - v[prob.v_idx(nx - 1, j)];
        return v[prob.v_idx(i, j)];
    };

    // 3. Steady-state conservative MAC u-momentum residual
    double mom_u_inf = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx; ++i) {
            const double u_c = u[prob.u_idx(i, j)];
            const double u_r = u[prob.u_idx(i + 1, j)];
            const double u_l = u[prob.u_idx(i - 1, j)];
            const double u_t = u_at(i, j + 1);
            const double u_b = u_at(i, j - 1);

            const double ue = 0.5 * (u_c + u_r);
            const double uw = 0.5 * (u_l + u_c);
            const double du2_dx = (ue * ue - uw * uw) * inv_dx;

            const double un = 0.5 * (u_c + u_t);
            const double us = 0.5 * (u_b + u_c);
            const double vn = 0.5 * (v[prob.v_idx(i - 1, j + 1)] + v[prob.v_idx(i, j + 1)]);
            const double vs = 0.5 * (v[prob.v_idx(i - 1, j)] + v[prob.v_idx(i, j)]);
            const double duv_dy = (un * vn - us * vs) * inv_dy;

            const double lap_u = (u_r - 2.0 * u_c + u_l) * inv_dx2 +
                                 (u_t - 2.0 * u_c + u_b) * inv_dy2;
            const double dp_dx = (p[prob.p_idx(i, j)] - p[prob.p_idx(i - 1, j)]) * inv_dx;

            const double ru = (du2_dx + duv_dy) + dp_dx - nu_visc * lap_u;
            mom_u_inf = std::max(mom_u_inf, std::abs(ru));
        }
    }

    // 4. Steady-state conservative MAC v-momentum residual
    double mom_v_inf = 0.0;
    for (int j = 1; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double v_c = v[prob.v_idx(i, j)];
            const double v_t = v[prob.v_idx(i, j + 1)];
            const double v_b = v[prob.v_idx(i, j - 1)];
            const double v_r = v_at(i + 1, j);
            const double v_l = v_at(i - 1, j);

            const double vn = 0.5 * (v_c + v_t);
            const double vs = 0.5 * (v_b + v_c);
            const double dv2_dy = (vn * vn - vs * vs) * inv_dy;

            const double ve = 0.5 * (v_c + v_r);
            const double vw = 0.5 * (v_l + v_c);
            const double ue = 0.5 * (u[prob.u_idx(i + 1, j - 1)] + u[prob.u_idx(i + 1, j)]);
            const double uw = 0.5 * (u[prob.u_idx(i, j - 1)] + u[prob.u_idx(i, j)]);
            const double duv_dx = (ue * ve - uw * vw) * inv_dx;

            const double lap_v = (v_r - 2.0 * v_c + v_l) * inv_dx2 +
                                 (v_t - 2.0 * v_c + v_b) * inv_dy2;
            const double dp_dy = (p[prob.p_idx(i, j)] - p[prob.p_idx(i, j - 1)]) * inv_dy;

            const double rv = (duv_dx + dv2_dy) + dp_dy - nu_visc * lap_v;
            mom_v_inf = std::max(mom_v_inf, std::abs(rv));
        }
    }

    // 5. Centerline extrema & primary vortex center via streamfunction psi (u = dpsi/dy)
    double u_c_min = std::numeric_limits<double>::infinity();
    const int i_mid = nx / 2;
    for (int j = 0; j < ny; ++j) {
        const double u_mid = (nx % 2 == 0)
            ? u[prob.u_idx(i_mid, j)]
            : 0.5 * (u[prob.u_idx(i_mid, j)] + u[prob.u_idx(i_mid + 1, j)]);
        u_c_min = std::min(u_c_min, u_mid);
    }

    double v_c_max = -std::numeric_limits<double>::infinity();
    double v_c_min = std::numeric_limits<double>::infinity();
    const int j_mid = ny / 2;
    for (int i = 0; i < nx; ++i) {
        const double v_mid = (ny % 2 == 0)
            ? v[prob.v_idx(i, j_mid)]
            : 0.5 * (v[prob.v_idx(i, j_mid)] + v[prob.v_idx(i, j_mid + 1)]);
        v_c_max = std::max(v_c_max, v_mid);
        v_c_min = std::min(v_c_min, v_mid);
    }

    double psi_min = 0.0;
    double vx = 0.5 * prob.Lx;
    double vy = 0.5 * prob.Ly;
    for (int i = 1; i < nx; ++i) {
        double psi = 0.0;
        for (int j = 0; j < ny; ++j) {
            psi += u[prob.u_idx(i, j)] * dy;
            if (psi < psi_min) {
                psi_min = psi;
                vx = static_cast<double>(i) * dx;
                vy = static_cast<double>(j + 1) * dy;
            }
        }
    }

    res.div_inf = div_inf;
    res.bc_normal_err = bc_err;
    res.mom_u_inf = mom_u_inf;
    res.mom_v_inf = mom_v_inf;
    res.kinetic_energy = ke;
    res.u_centerline_min = u_c_min;
    res.v_centerline_max = v_c_max;
    res.v_centerline_min = v_c_min;
    res.vortex_x = vx;
    res.vortex_y = vy;
    res.psi_min = psi_min;
    res.passed = std::isfinite(div_inf) && std::isfinite(bc_err) &&
                 std::isfinite(mom_u_inf) && std::isfinite(mom_v_inf) &&
                 (div_inf < div_tol) && (bc_err < bc_tol) &&
                 (mom_u_inf < mom_tol) && (mom_v_inf < mom_tol);
    return res;
}

// ============================================================================
// 2. 3D Steady Heat Conduction Verifier (Vertex-Centered 7-Point FVM)
//    PDE: -div(k(x,y,z) * grad T) + h_vol * (T - T_cool) = q_vol
//    Bottom face (z = 0) liquid cold-plate convection: h_bottom(x,y) * (T - T_cool)
//    Other outer faces: Homogeneous Neumann (insulated, dT/dn = 0)
// ============================================================================

struct Thermal3DProblem {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    double Lx = 0.04;       // 40 mm package width
    double Ly = 0.04;       // 40 mm package length
    double Lz = 0.008;      // 8 mm 3D-stacked chiplet height
    double T_coolant = 25.0;

    std::vector<double> k;        // W/(m*K), size nx*ny*nz
    std::vector<double> h_vol;    // W/(m^3*K), size nx*ny*nz (internal micro-channels)
    std::vector<double> q_vol;    // W/m^3, size nx*ny*nz
    std::vector<double> h_bottom; // W/(m^2*K) at z=0 face, size nx*ny

    [[nodiscard]] inline std::size_t idx(int i, int j, int k_z) const noexcept {
        return (static_cast<std::size_t>(k_z) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline std::size_t idx2d(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double dx() const noexcept { return Lx / static_cast<double>(nx - 1); }
    [[nodiscard]] inline double dy() const noexcept { return Ly / static_cast<double>(ny - 1); }
    [[nodiscard]] inline double dz() const noexcept { return Lz / static_cast<double>(nz - 1); }

    [[nodiscard]] inline double wx(int i) const noexcept {
        return (i == 0 || i == nx - 1) ? 0.5 : 1.0;
    }
    [[nodiscard]] inline double wy(int j) const noexcept {
        return (j == 0 || j == ny - 1) ? 0.5 : 1.0;
    }
    [[nodiscard]] inline double wz(int k_z) const noexcept {
        return (k_z == 0 || k_z == nz - 1) ? 0.5 : 1.0;
    }

    [[nodiscard]] inline double dV(int i, int j, int k_z) const noexcept {
        return wx(i) * wy(j) * wz(k_z) * dx() * dy() * dz();
    }
};

struct Thermal3DVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double q_in_watts = 0.0;
    double q_out_watts = 0.0;
    double energy_balance_rel_err = std::numeric_limits<double>::infinity();
    double T_max = 0.0;
    double T_min = 0.0;
    double T_avg = 0.0;
};

[[nodiscard]] inline Thermal3DVerificationResult verify_thermal_3d_pde(
    const Thermal3DProblem& prob,
    const std::vector<double>& T,
    double residual_tol = 1e-12,
    double energy_tol = 1e-11) {
    Thermal3DVerificationResult res{};
    if (prob.nx < 3 || prob.ny < 3 || prob.nz < 3) {
        return res;
    }
    const std::size_t n = static_cast<std::size_t>(prob.nx) *
                          static_cast<std::size_t>(prob.ny) *
                          static_cast<std::size_t>(prob.nz);
    const std::size_t n2 = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (T.size() != n || prob.k.size() != n || prob.h_vol.size() != n ||
        prob.q_vol.size() != n || prob.h_bottom.size() != n2) {
        return res;
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dz = prob.dz();

    double max_res = 0.0;
    double q_in = 0.0;
    double q_out = 0.0;
    double vol_total = 0.0;
    double t_weighted = 0.0;
    double t_max = -std::numeric_limits<double>::infinity();
    double t_min = std::numeric_limits<double>::infinity();

    for (int kz = 0; kz < prob.nz; ++kz) {
        const double wz = prob.wz(kz);
        for (int j = 0; j < prob.ny; ++j) {
            const double wy = prob.wy(j);
            for (int i = 0; i < prob.nx; ++i) {
                const std::size_t id = prob.idx(i, j, kz);
                const double Ti = T[id];
                const double ki = prob.k[id];
                if (!std::isfinite(Ti) || !std::isfinite(ki) || ki <= 0.0 ||
                    !std::isfinite(prob.h_vol[id]) || prob.h_vol[id] < 0.0 ||
                    !std::isfinite(prob.q_vol[id])) {
                    return res;
                }

                const double wx = prob.wx(i);
                const double dV = wx * wy * wz * dx * dy * dz;
                double a_conv = prob.h_vol[id] * dV;
                if (kz == 0) {
                    const double hb = prob.h_bottom[prob.idx2d(i, j)];
                    if (!std::isfinite(hb) || hb < 0.0) return res;
                    a_conv += hb * (wx * dx * wy * dy);
                }

                double aP = a_conv;
                double nb_sum = 0.0;

                if (i > 0) {
                    const std::size_t nb = prob.idx(i - 1, j, kz);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wy * dy * wz * dz) / dx;
                    aP += G;
                    nb_sum += G * T[nb];
                }
                if (i + 1 < prob.nx) {
                    const std::size_t nb = prob.idx(i + 1, j, kz);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wy * dy * wz * dz) / dx;
                    aP += G;
                    nb_sum += G * T[nb];
                }
                if (j > 0) {
                    const std::size_t nb = prob.idx(i, j - 1, kz);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wx * dx * wz * dz) / dy;
                    aP += G;
                    nb_sum += G * T[nb];
                }
                if (j + 1 < prob.ny) {
                    const std::size_t nb = prob.idx(i, j + 1, kz);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wx * dx * wz * dz) / dy;
                    aP += G;
                    nb_sum += G * T[nb];
                }
                if (kz > 0) {
                    const std::size_t nb = prob.idx(i, j, kz - 1);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wx * dx * wy * dy) / dz;
                    aP += G;
                    nb_sum += G * T[nb];
                }
                if (kz + 1 < prob.nz) {
                    const std::size_t nb = prob.idx(i, j, kz + 1);
                    const double G = harmonic_k(ki, prob.k[nb]) * (wx * dx * wy * dy) / dz;
                    aP += G;
                    nb_sum += G * T[nb];
                }

                const double rhs = prob.q_vol[id] * dV + a_conv * prob.T_coolant;
                const double r = (aP * Ti - nb_sum) - rhs;
                max_res = std::max(max_res, std::abs(r));

                q_in += prob.q_vol[id] * dV;
                q_out += a_conv * (Ti - prob.T_coolant);
                vol_total += dV;
                t_weighted += Ti * dV;
                t_max = std::max(t_max, Ti);
                t_min = std::min(t_min, Ti);
            }
        }
    }

    const double q_denom = std::max(std::abs(q_in), 1e-30);
    const double eb_err = (std::abs(q_in) < 1e-30 && std::abs(q_out) < 1e-30)
                              ? 0.0
                              : (std::abs(q_in - q_out) / q_denom);

    res.residual_inf = max_res;
    res.q_in_watts = q_in;
    res.q_out_watts = q_out;
    res.energy_balance_rel_err = eb_err;
    res.T_max = t_max;
    res.T_min = t_min;
    res.T_avg = (vol_total > 0.0) ? (t_weighted / vol_total) : 0.0;
    res.passed = std::isfinite(max_res) && std::isfinite(eb_err) &&
                 (max_res < residual_tol) && (eb_err < energy_tol);
    return res;
}

// Build canonical 500 W 3D-stacked multi-die AI chiplet thermal problem
[[nodiscard]] inline Thermal3DProblem make_3d_chiplet_stack(int nx, int ny, int nz) {
    Thermal3DProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.nz = nz;
    prob.Lx = 0.04;
    prob.Ly = 0.04;
    prob.Lz = 0.008;
    prob.T_coolant = 25.0;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
                          static_cast<std::size_t>(nz);
    const std::size_t n2 = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.k.assign(n, 40.0);
    prob.h_vol.assign(n, 0.0);
    prob.q_vol.assign(n, 0.0);
    prob.h_bottom.assign(n2, 18000.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dz = prob.dz();

    for (int j = 0; j < ny; ++j) {
        const double y = static_cast<double>(j) * dy / prob.Ly;
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(i) * dx / prob.Lx;
            const bool under_core = (x >= 0.22 && x <= 0.78 && y >= 0.22 && y <= 0.78);
            prob.h_bottom[prob.idx2d(i, j)] = under_core ? 28000.0 : 14000.0;
        }
    }

    double raw_power = 0.0;
    for (int kz = 0; kz < nz; ++kz) {
        const double z = static_cast<double>(kz) * dz / prob.Lz; // [0, 1]
        for (int j = 0; j < ny; ++j) {
            const double y = static_cast<double>(j) * dy / prob.Ly;
            for (int i = 0; i < nx; ++i) {
                const double x = static_cast<double>(i) * dx / prob.Lx;
                const std::size_t id = prob.idx(i, j, kz);

                // Layered 3D heterogeneous conductivity:
                // z < 0.20: copper cold-plate base (390 W/mK)
                // 0.20 <= z < 0.85: silicon interposer + TSV pillars + die stack (148 W/mK core, 25 W/mK mold)
                // z >= 0.85: copper heat-spreader lid (390 W/mK)
                const bool in_pkg = (x >= 0.14 && x <= 0.86 && y >= 0.14 && y <= 0.86);
                const bool tsv_pillar = (std::abs(x - 0.50) <= 0.06 || std::abs(y - 0.50) <= 0.06);
                if (z < 0.20 || z >= 0.85) {
                    prob.k[id] = 390.0;
                } else if (in_pkg && tsv_pillar) {
                    prob.k[id] = 260.0;
                } else if (in_pkg) {
                    prob.k[id] = 148.0;
                } else {
                    prob.k[id] = 25.0;
                }

                // Embedded microfluidic cooling channels at interposer mid-plane
                if (z >= 0.20 && z <= 0.30 && in_pkg) {
                    prob.h_vol[id] = 2.5e6;
                }

                // 3D-stacked heat sources:
                // Tier 0 compute dies (0.30 <= z <= 0.45) & Tier 1 stacked compute dies (0.55 <= z <= 0.72)
                double q = 0.0;
                const bool die0 = (x >= 0.28 && x <= 0.47 && y >= 0.30 && y <= 0.70);
                const bool die1 = (x >= 0.53 && x <= 0.72 && y >= 0.30 && y <= 0.70);
                if ((die0 || die1) && (z >= 0.30 && z <= 0.45)) q += 1.0;
                if ((die0 || die1) && (z >= 0.55 && z <= 0.72)) q += 0.85;

                // 4 vertical HBM3E stacks flanking compute dies (0.28 <= z <= 0.78)
                const bool hbm_l = (x >= 0.15 && x <= 0.24) &&
                                   ((y >= 0.22 && y <= 0.44) || (y >= 0.56 && y <= 0.78));
                const bool hbm_r = (x >= 0.76 && x <= 0.85) &&
                                   ((y >= 0.22 && y <= 0.44) || (y >= 0.56 && y <= 0.78));
                if ((hbm_l || hbm_r) && (z >= 0.28 && z <= 0.78)) q += 0.30;

                prob.q_vol[id] = q;
                raw_power += q * prob.dV(i, j, kz);
            }
        }
    }

    // Scale volumetric heat generation to exact discrete 500.0 W
    if (raw_power > 0.0) {
        const double scale = 500.0 / raw_power;
        for (double& q : prob.q_vol) {
            q *= scale;
        }
    }
    return prob;
}

// ============================================================================
// 3. 2D Structural Modal Vibration Eigenvalue Verifier (Q4 FEM)
//    Generalized eigenproblem: K * phi_k = lambda_k * M * phi_k (lambda_k = omega_k^2)
// ============================================================================

struct ModalProblem {
    ElasticityProblem elast{};
    double rho_mass = 1.0;    // base material mass density per unit area
    double mass_min = 1e-6;   // minimum void mass floor
    bool lumped_mass = false; // false = consistent Q4 mass, true = lumped diagonal mass
};

struct ModalVerificationResult {
    bool passed = false;
    int num_modes = 0;
    double max_eigen_rel_res = std::numeric_limits<double>::infinity();
    double max_rayleigh_rel_err = std::numeric_limits<double>::infinity();
    double max_ortho_err = std::numeric_limits<double>::infinity();
    double max_fixed_dof_err = std::numeric_limits<double>::infinity();
    bool sorted_positive = false;
    std::vector<double> mode_rel_res;
};

// Exact 8x8 unit-density Q4 element mass matrix (consistent via 2x2 Gauss, or lumped)
[[nodiscard]] inline std::array<std::array<double, 8>, 8> q4_unit_mass(bool lumped) noexcept {
    std::array<std::array<double, 8>, 8> ME{};
    if (lumped) {
        for (int i = 0; i < 8; ++i) {
            ME[i][i] = 0.25; // unit square area = 1.0 distributed equally to 4 nodes
        }
        return ME;
    }

    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};
    const double detJ = 0.25;

    for (double xi : gp) {
        for (double eta : gp) {
            const std::array<double, 4> N = {
                0.25 * (1.0 - xi) * (1.0 - eta),
                0.25 * (1.0 + xi) * (1.0 - eta),
                0.25 * (1.0 + xi) * (1.0 + eta),
                0.25 * (1.0 - xi) * (1.0 + eta),
            };
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    const double val = detJ * N[a] * N[b];
                    ME[2 * a][2 * b] += val;
                    ME[2 * a + 1][2 * b + 1] += val;
                }
            }
        }
    }
    return ME;
}

// Pedersen (2000) continuous mass interpolation preventing spurious localized void modes
[[nodiscard]] inline double modal_elem_mass_factor(
    double rho_e,
    double rho_mass,
    double mass_min,
    double penal) noexcept {
    if (rho_e >= 0.1) {
        return mass_min + (rho_mass - mass_min) * rho_e;
    }
    const double scale = 0.1 / std::pow(0.1, penal);
    return mass_min + (rho_mass - mass_min) * std::pow(rho_e, penal) * scale;
}

[[nodiscard]] inline ModalVerificationResult verify_structural_modal(
    const ModalProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& eigenvalues,
    const std::vector<std::vector<double>>& modes,
    double eigen_tol = 1e-9,
    double ortho_tol = 1e-9) {
    ModalVerificationResult res{};
    const auto& ep = prob.elast;
    if (ep.nelx < 1 || ep.nely < 1 || eigenvalues.empty() ||
        eigenvalues.size() != modes.size()) {
        return res;
    }
    const std::size_t nelem = static_cast<std::size_t>(ep.nelem());
    const std::size_t ndof = static_cast<std::size_t>(ep.ndof());
    if (rho.size() != nelem || ep.fixed_dof.size() != ndof) {
        return res;
    }
    for (double re : rho) {
        if (!std::isfinite(re) || re < -1e-12 || re > 1.0 + 1e-12) return res;
    }

    const std::size_t nmodes = eigenvalues.size();
    for (std::size_t k = 0; k < nmodes; ++k) {
        if (!std::isfinite(eigenvalues[k]) || modes[k].size() != ndof) return res;
        for (double v : modes[k]) {
            if (!std::isfinite(v)) return res;
        }
    }

    const auto KE = q4_unit_stiffness(ep.nu);
    const auto ME = q4_unit_mass(prob.lumped_mass);

    auto apply_KM = [&](const std::vector<double>& x,
                        std::vector<double>& Kx,
                        std::vector<double>& Mx) {
        Kx.assign(ndof, 0.0);
        Mx.assign(ndof, 0.0);
        for (int ey = 0; ey < ep.nely; ++ey) {
            for (int ex = 0; ex < ep.nelx; ++ex) {
                const double re = rho[static_cast<std::size_t>(ep.elem_id(ex, ey))];
                const double Ee = ep.Emin + (ep.E0 - ep.Emin) * std::pow(re, ep.penal);
                const double me = modal_elem_mass_factor(re, prob.rho_mass, prob.mass_min, ep.penal);
                const auto dofs = ep.elem_dofs(ex, ey);

                std::array<double, 8> xe{};
                for (int a = 0; a < 8; ++a) {
                    xe[a] = x[static_cast<std::size_t>(dofs[a])];
                }
                for (int a = 0; a < 8; ++a) {
                    double sk = 0.0;
                    double sm = 0.0;
                    for (int b = 0; b < 8; ++b) {
                        sk += KE[a][b] * xe[b];
                        sm += ME[a][b] * xe[b];
                    }
                    Kx[static_cast<std::size_t>(dofs[a])] += Ee * sk;
                    Mx[static_cast<std::size_t>(dofs[a])] += me * sm;
                }
            }
        }
    };

    bool sorted_pos = true;
    double max_fixed = 0.0;
    double max_res = 0.0;
    double max_rq = 0.0;
    res.mode_rel_res.resize(nmodes, std::numeric_limits<double>::infinity());

    std::vector<std::vector<double>> Mphi(nmodes);

    for (std::size_t k = 0; k < nmodes; ++k) {
        if (eigenvalues[k] <= 0.0) sorted_pos = false;
        if (k > 0 && eigenvalues[k] + 1e-12 < eigenvalues[k - 1]) sorted_pos = false;

        for (std::size_t i = 0; i < ndof; ++i) {
            if (ep.fixed_dof[i] != 0) {
                max_fixed = std::max(max_fixed, std::abs(modes[k][i]));
            }
        }

        std::vector<double> Kphi;
        apply_KM(modes[k], Kphi, Mphi[k]);

        double pKp = 0.0;
        double pMp = 0.0;
        double diff_inf = 0.0;
        double kphi_inf = 0.0;
        for (std::size_t i = 0; i < ndof; ++i) {
            if (ep.fixed_dof[i] == 0) {
                pKp += modes[k][i] * Kphi[i];
                pMp += modes[k][i] * Mphi[k][i];
                diff_inf = std::max(diff_inf, std::abs(Kphi[i] - eigenvalues[k] * Mphi[k][i]));
                kphi_inf = std::max(kphi_inf, std::abs(Kphi[i]));
            }
        }

        const double rel_res = diff_inf / std::max(kphi_inf, 1e-30);
        const double rq = (pMp > 1e-30) ? (pKp / pMp) : std::numeric_limits<double>::infinity();
        const double rq_err = std::abs(eigenvalues[k] - rq) / std::max(std::abs(eigenvalues[k]), 1e-30);

        res.mode_rel_res[k] = rel_res;
        max_res = std::max(max_res, rel_res);
        max_rq = std::max(max_rq, rq_err);
    }

    double max_ortho = 0.0;
    for (std::size_t i = 0; i < nmodes; ++i) {
        for (std::size_t j = 0; j < nmodes; ++j) {
            double dot = 0.0;
            for (std::size_t d = 0; d < ndof; ++d) {
                if (ep.fixed_dof[d] == 0) {
                    dot += modes[i][d] * Mphi[j][d];
                }
            }
            const double target = (i == j) ? 1.0 : 0.0;
            max_ortho = std::max(max_ortho, std::abs(dot - target));
        }
    }

    res.num_modes = static_cast<int>(nmodes);
    res.max_eigen_rel_res = max_res;
    res.max_rayleigh_rel_err = max_rq;
    res.max_ortho_err = max_ortho;
    res.max_fixed_dof_err = max_fixed;
    res.sorted_positive = sorted_pos;
    res.passed = sorted_pos && std::isfinite(max_res) && std::isfinite(max_rq) &&
                 std::isfinite(max_ortho) && (max_fixed < 1e-13) &&
                 (max_res < eigen_tol) && (max_rq < eigen_tol) && (max_ortho < ortho_tol);
    return res;
}

} // namespace northstar::oracle
