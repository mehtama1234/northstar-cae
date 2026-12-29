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
// 1. 2D Conjugate Heat Transfer (CHT) Cold-Plate Verifier
//    Coupled laminar Poiseuille fluid channel u(y) + heterogeneous solid/fluid
//    conductivity k(x,y) + 1000 W AI GPU heat flux at bottom solid wall +
//    inlet coolant T_in = 25 C (Danckwerts advective inlet, zero-gradient
//    outflow, adiabatic top wall).
//    Discretization: Conservative cell-centered FVM with harmonic-mean
//    conduction and 1st-order upwind advection (exact global energy balance).
// ============================================================================

struct ChtProblem {
    int nx = 0;
    int ny = 0;
    double Lx = 0.08;        // 80 mm cold-plate length (flow direction)
    double Ly = 0.004;       // 4 mm total height (copper base + fluid channel)
    double width_z = 0.08;   // 80 mm out-of-plane width
    double H_solid = 0.0016; // 1.6 mm copper base thickness
    double T_in = 25.0;      // Inlet coolant temperature (deg C)
    double rho_fluid = 997.0;
    double cp_fluid = 4182.0;
    double u_mean = 0.8;     // Mean laminar channel velocity (m/s)

    std::vector<double> k;        // W/(m*K), size nx*ny (cell-centered)
    std::vector<double> u_y;      // m/s, size ny (0 in solid, Poiseuille in fluid)
    std::vector<double> q_bottom; // W/m^2, size nx (bottom wall GPU heat flux)

    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double dx() const noexcept { return Lx / static_cast<double>(nx); }
    [[nodiscard]] inline double dy() const noexcept { return Ly / static_cast<double>(ny); }
};

struct ChtVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double q_in_watts = 0.0;
    double q_out_advective_watts = 0.0;
    double energy_balance_rel_err = std::numeric_limits<double>::infinity();
    double T_max = 0.0;
    double T_min = 0.0;
    double T_out_bulk = 0.0;
};

[[nodiscard]] inline ChtVerificationResult verify_cht_pde(
    const ChtProblem& prob,
    const std::vector<double>& T,
    double residual_tol = 1e-12,
    double energy_tol = 1e-11) {
    ChtVerificationResult res{};
    if (prob.nx < 4 || prob.ny < 4 || prob.Lx <= 0.0 || prob.Ly <= 0.0 ||
        prob.width_z <= 0.0 || !std::isfinite(prob.T_in) ||
        !std::isfinite(prob.rho_fluid) || prob.rho_fluid <= 0.0 ||
        !std::isfinite(prob.cp_fluid) || prob.cp_fluid <= 0.0) {
        return res;
    }

    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (T.size() != n || prob.k.size() != n ||
        prob.u_y.size() != static_cast<std::size_t>(prob.ny) ||
        prob.q_bottom.size() != static_cast<std::size_t>(prob.nx)) {
        return res;
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double area_x = dy * prob.width_z;
    const double area_y = dx * prob.width_z;

    double max_res = 0.0;
    double q_in = 0.0;
    double q_out_adv = 0.0;
    double cap_flow_total = 0.0;
    double t_max = -std::numeric_limits<double>::infinity();
    double t_min = std::numeric_limits<double>::infinity();

    for (int i = 0; i < prob.nx; ++i) {
        if (!std::isfinite(prob.q_bottom[static_cast<std::size_t>(i)])) return res;
        q_in += prob.q_bottom[static_cast<std::size_t>(i)] * area_y;
    }

    for (int j = 0; j < prob.ny; ++j) {
        const double uj = prob.u_y[static_cast<std::size_t>(j)];
        if (!std::isfinite(uj) || uj < 0.0) return res;
        const double Fj = prob.rho_fluid * prob.cp_fluid * uj * area_x;
        cap_flow_total += Fj;

        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double Tp = T[id];
            const double kp = prob.k[id];
            if (!std::isfinite(Tp) || !std::isfinite(kp) || kp <= 0.0) {
                return res;
            }

            double net_flux = 0.0;
            double rhs = 0.0;

            if (i > 0) {
                const std::size_t iw = prob.idx(i - 1, j);
                const double GW = harmonic_k(kp, prob.k[iw]) * area_x / dx;
                net_flux += (GW + Fj) * (Tp - T[iw]);
            } else {
                // Danckwerts advective inlet at x = 0 (zero diffusive back-leakage)
                net_flux += Fj * (Tp - prob.T_in);
            }

            if (i + 1 < prob.nx) {
                const std::size_t ie = prob.idx(i + 1, j);
                const double GE = harmonic_k(kp, prob.k[ie]) * area_x / dx;
                net_flux += GE * (Tp - T[ie]);
            }

            if (j > 0) {
                const std::size_t is = prob.idx(i, j - 1);
                const double GS = harmonic_k(kp, prob.k[is]) * area_y / dy;
                net_flux += GS * (Tp - T[is]);
            } else {
                // Prescribed AI GPU heat flux at bottom solid wall y = 0
                rhs += prob.q_bottom[static_cast<std::size_t>(i)] * area_y;
            }

            if (j + 1 < prob.ny) {
                const std::size_t in_id = prob.idx(i, j + 1);
                const double GN = harmonic_k(kp, prob.k[in_id]) * area_y / dy;
                net_flux += GN * (Tp - T[in_id]);
            }

            const double r = net_flux - rhs;
            max_res = std::max(max_res, std::abs(r));
            t_max = std::max(t_max, Tp);
            t_min = std::min(t_min, Tp);
        }

        const double T_out_j = T[prob.idx(prob.nx - 1, j)];
        q_out_adv += Fj * (T_out_j - prob.T_in);
    }

    const double q_denom = std::max(std::abs(q_in), 1e-30);
    const double eb_err = (std::abs(q_in) < 1e-30 && std::abs(q_out_adv) < 1e-30)
                              ? 0.0
                              : (std::abs(q_in - q_out_adv) / q_denom);

    res.residual_inf = max_res;
    res.q_in_watts = q_in;
    res.q_out_advective_watts = q_out_adv;
    res.energy_balance_rel_err = eb_err;
    res.T_max = t_max;
    res.T_min = t_min;
    res.T_out_bulk = (cap_flow_total > 0.0) ? (prob.T_in + q_out_adv / cap_flow_total) : prob.T_in;
    res.passed = std::isfinite(max_res) && std::isfinite(eb_err) &&
                 (max_res < residual_tol) && (eb_err < energy_tol);
    return res;
}

// Build canonical 1000 W liquid-cooled AI GPU copper-fin CHT cold plate
[[nodiscard]] inline ChtProblem make_ai_coldplate_cht(int nx, int ny, double u_mean = 0.8) {
    ChtProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 0.06;
    prob.Ly = 0.020;
    prob.width_z = 0.008;
    prob.H_solid = 0.004;
    prob.T_in = 25.0;
    prob.rho_fluid = 997.0;
    prob.cp_fluid = 4182.0;
    prob.u_mean = u_mean;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.k.assign(n, 0.6);
    prob.u_y.assign(static_cast<std::size_t>(ny), 0.0);
    prob.q_bottom.assign(static_cast<std::size_t>(nx), 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double H_fluid = prob.Ly - prob.H_solid;

    // Laminar Poiseuille velocity profile u(y) in fluid channel, normalized to exact u_mean
    double raw_u_int = 0.0;
    double fluid_h = 0.0;
    for (int j = 0; j < ny; ++j) {
        const double y = (static_cast<double>(j) + 0.5) * dy;
        if (y >= prob.H_solid) {
            const double s = (y - prob.H_solid) / H_fluid; // in (0, 1)
            const double prof = std::max(0.0, 6.0 * s * (1.0 - s));
            prob.u_y[static_cast<std::size_t>(j)] = prof;
            raw_u_int += prof * dy;
            fluid_h += dy;
        }
    }
    if (raw_u_int > 0.0 && fluid_h > 0.0) {
        const double scale_u = (u_mean * fluid_h) / raw_u_int;
        for (double& uj : prob.u_y) {
            uj *= scale_u;
        }
    }

    // Heterogeneous solid/micro-fin/fluid thermal conductivity k(x,y)
    for (int j = 0; j < ny; ++j) {
        const double y = (static_cast<double>(j) + 0.5) * dy;
        for (int i = 0; i < nx; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * dx / prob.Lx;
            const std::size_t id = prob.idx(i, j);
            if (y < prob.H_solid) {
                // Solid AlSiC / CuMo cold-plate base (180 W/(m*K))
                prob.k[id] = 180.0;
            } else if (y < prob.H_solid + 0.0080 && x >= 0.12 && x <= 0.88) {
                // Skived copper micro-fin channel core (effective k = 60 W/(m*K))
                prob.k[id] = 60.0;
            } else {
                // Pure liquid water coolant (0.6 W/(m*K))
                prob.k[id] = 0.6;
            }
        }
    }

    // Dual-chiplet 1000 W AI GPU heat flux at bottom solid wall (y = 0)
    double raw_power = 0.0;
    for (int i = 0; i < nx; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * dx / prob.Lx;
        double q = 0.0;
        if ((x >= 0.18 && x <= 0.46) || (x >= 0.54 && x <= 0.82)) {
            q = 1.0; // Two high-power compute dies
        } else if (x >= 0.08 && x <= 0.92) {
            q = 0.18; // Interposer + HBM background heat
        }
        prob.q_bottom[static_cast<std::size_t>(i)] = q;
        raw_power += q * dx * prob.width_z;
    }
    if (raw_power > 0.0) {
        const double scale_q = 1000.0 / raw_power;
        for (double& qi : prob.q_bottom) {
            qi *= scale_q;
        }
    }

    return prob;
}

// ============================================================================
// 2. 3D 8-Node Hexahedral (H8) Linear Elasticity FEM Verifier
//    Exact 2x2x2 Gauss quadrature 24x24 element stiffness Ke, assembly-free
//    residual ||K_3D * u - f||_inf < 1e-10, fixed-face zero-displacement BCs,
//    positive compliance f^T u, and exact max 3D von Mises stress.
// ============================================================================

struct Hex8ElasticityProblem {
    int nelx = 0;
    int nely = 0;
    int nelz = 0;
    double Lx = 0.24; // meters
    double Ly = 0.08; // meters
    double Lz = 0.08; // meters
    double E = 70e9;  // Young's modulus (Pa, 70 GPa aluminum alloy)
    double nu = 0.33; // Poisson's ratio

    std::vector<std::uint8_t> fixed_dof; // size ndof (1 = fixed, 0 = free)
    std::vector<double> f;               // nodal force vector (N), size ndof

    [[nodiscard]] inline int nnx() const noexcept { return nelx + 1; }
    [[nodiscard]] inline int nny() const noexcept { return nely + 1; }
    [[nodiscard]] inline int nnz() const noexcept { return nelz + 1; }
    [[nodiscard]] inline int nnode() const noexcept { return nnx() * nny() * nnz(); }
    [[nodiscard]] inline int ndof() const noexcept { return 3 * nnode(); }
    [[nodiscard]] inline int nelem() const noexcept { return nelx * nely * nelz; }

    [[nodiscard]] inline double hx() const noexcept { return Lx / static_cast<double>(nelx); }
    [[nodiscard]] inline double hy() const noexcept { return Ly / static_cast<double>(nely); }
    [[nodiscard]] inline double hz() const noexcept { return Lz / static_cast<double>(nelz); }

    [[nodiscard]] inline int node_id(int ix, int iy, int iz) const noexcept {
        return (iz * nny() + iy) * nnx() + ix;
    }

    [[nodiscard]] inline std::array<int, 24> elem_dofs(int ex, int ey, int ez) const noexcept {
        const std::array<int, 8> n = {
            node_id(ex, ey, ez),
            node_id(ex + 1, ey, ez),
            node_id(ex + 1, ey + 1, ez),
            node_id(ex, ey + 1, ez),
            node_id(ex, ey, ez + 1),
            node_id(ex + 1, ey, ez + 1),
            node_id(ex + 1, ey + 1, ez + 1),
            node_id(ex, ey + 1, ez + 1),
        };
        std::array<int, 24> d{};
        for (int a = 0; a < 8; ++a) {
            d[3 * a] = 3 * n[a];
            d[3 * a + 1] = 3 * n[a] + 1;
            d[3 * a + 2] = 3 * n[a] + 2;
        }
        return d;
    }
};

struct Hex8VerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double rel_residual_inf = std::numeric_limits<double>::infinity();
    double max_fixed_bc_err = std::numeric_limits<double>::infinity();
    double compliance = 0.0;
    double max_disp_m = 0.0;
    double max_von_mises_pa = 0.0;
};

[[nodiscard]] inline std::array<std::array<double, 6>, 6> hex8_constitutive_D(
    double E,
    double nu) noexcept {
    std::array<std::array<double, 6>, 6> D{};
    const double c = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
    const double d11 = c * (1.0 - nu);
    const double d12 = c * nu;
    const double g = c * 0.5 * (1.0 - 2.0 * nu);
    D[0][0] = d11;
    D[1][1] = d11;
    D[2][2] = d11;
    D[0][1] = d12;
    D[0][2] = d12;
    D[1][0] = d12;
    D[1][2] = d12;
    D[2][0] = d12;
    D[2][1] = d12;
    D[3][3] = g;
    D[4][4] = g;
    D[5][5] = g;
    return D;
}

[[nodiscard]] inline std::array<std::array<double, 24>, 6> hex8_strain_B(
    double xi,
    double eta,
    double zeta,
    double hx,
    double hy,
    double hz) noexcept {
    static constexpr std::array<double, 8> sx = {-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0};
    static constexpr std::array<double, 8> sy = {-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
    static constexpr std::array<double, 8> sz = {-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0};

    std::array<std::array<double, 24>, 6> B{};
    const double inv_hx = 2.0 / hx;
    const double inv_hy = 2.0 / hy;
    const double inv_hz = 2.0 / hz;

    for (int a = 0; a < 8; ++a) {
        const double dN_dxi = 0.125 * sx[a] * (1.0 + sy[a] * eta) * (1.0 + sz[a] * zeta);
        const double dN_deta = 0.125 * (1.0 + sx[a] * xi) * sy[a] * (1.0 + sz[a] * zeta);
        const double dN_dzeta = 0.125 * (1.0 + sx[a] * xi) * (1.0 + sy[a] * eta) * sz[a];

        const double dNx = dN_dxi * inv_hx;
        const double dNy = dN_deta * inv_hy;
        const double dNz = dN_dzeta * inv_hz;

        const int col = 3 * a;
        B[0][col] = dNx;
        B[1][col + 1] = dNy;
        B[2][col + 2] = dNz;
        B[3][col] = dNy;
        B[3][col + 1] = dNx;
        B[4][col + 1] = dNz;
        B[4][col + 2] = dNy;
        B[5][col] = dNz;
        B[5][col + 2] = dNx;
    }
    return B;
}

// Exact 24x24 3D Hex8 stiffness matrix via 2x2x2 Gauss quadrature
[[nodiscard]] inline std::array<std::array<double, 24>, 24> hex8_elem_stiffness(
    double hx,
    double hy,
    double hz,
    double E,
    double nu) noexcept {
    std::array<std::array<double, 24>, 24> Ke{};
    const auto D = hex8_constitutive_D(E, nu);
    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};
    const double detJ = 0.125 * hx * hy * hz;

    for (double xi : gp) {
        for (double eta : gp) {
            for (double zeta : gp) {
                const auto B = hex8_strain_B(xi, eta, zeta, hx, hy, hz);
                std::array<std::array<double, 24>, 6> DB{};
                for (int r = 0; r < 6; ++r) {
                    for (int c = 0; c < 24; ++c) {
                        double s = 0.0;
                        for (int m = 0; m < 6; ++m) {
                            s += D[r][m] * B[m][c];
                        }
                        DB[r][c] = s;
                    }
                }
                for (int i = 0; i < 24; ++i) {
                    for (int j = 0; j < 24; ++j) {
                        double s = 0.0;
                        for (int r = 0; r < 6; ++r) {
                            s += B[r][i] * DB[r][j];
                        }
                        Ke[i][j] += detJ * s;
                    }
                }
            }
        }
    }
    return Ke;
}

[[nodiscard]] inline Hex8VerificationResult verify_hex8_elasticity(
    const Hex8ElasticityProblem& prob,
    const std::vector<double>& u,
    double res_tol = 1e-10,
    double bc_tol = 1e-13) {
    Hex8VerificationResult res{};
    if (prob.nelx < 1 || prob.nely < 1 || prob.nelz < 1 ||
        prob.Lx <= 0.0 || prob.Ly <= 0.0 || prob.Lz <= 0.0 ||
        !std::isfinite(prob.E) || prob.E <= 0.0 ||
        !std::isfinite(prob.nu) || prob.nu < 0.0 || prob.nu >= 0.5) {
        return res;
    }

    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    if (u.size() != ndof || prob.fixed_dof.size() != ndof || prob.f.size() != ndof) {
        return res;
    }

    for (std::size_t d = 0; d < ndof; ++d) {
        if (!std::isfinite(u[d]) || !std::isfinite(prob.f[d])) return res;
    }

    const double hx = prob.hx();
    const double hy = prob.hy();
    const double hz = prob.hz();
    const auto Ke = hex8_elem_stiffness(hx, hy, hz, prob.E, prob.nu);
    const auto D = hex8_constitutive_D(prob.E, prob.nu);

    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};
    std::array<std::array<std::array<double, 24>, 6>, 8> B_gp{};
    int gp_idx = 0;
    for (double xi : gp) {
        for (double eta : gp) {
            for (double zeta : gp) {
                B_gp[static_cast<std::size_t>(gp_idx++)] = hex8_strain_B(xi, eta, zeta, hx, hy, hz);
            }
        }
    }

    // Assembly-free Ku = K_3D * u and exact max 3D von Mises stress over all 2x2x2 Gauss points
    std::vector<double> Ku(ndof, 0.0);
    double max_vm = 0.0;

    for (int ez = 0; ez < prob.nelz; ++ez) {
        for (int ey = 0; ey < prob.nely; ++ey) {
            for (int ex = 0; ex < prob.nelx; ++ex) {
                const auto dofs = prob.elem_dofs(ex, ey, ez);
                std::array<double, 24> ue{};
                for (int a = 0; a < 24; ++a) {
                    ue[a] = u[static_cast<std::size_t>(dofs[a])];
                }
                for (int a = 0; a < 24; ++a) {
                    double s = 0.0;
                    for (int b = 0; b < 24; ++b) {
                        s += Ke[a][b] * ue[b];
                    }
                    Ku[static_cast<std::size_t>(dofs[a])] += s;
                }

                // Evaluate 3D von Mises stress at each of the 8 Gauss points
                for (int q = 0; q < 8; ++q) {
                    const auto& B = B_gp[static_cast<std::size_t>(q)];
                    std::array<double, 6> eps{};
                    for (int r = 0; r < 6; ++r) {
                        double s = 0.0;
                        for (int c = 0; c < 24; ++c) {
                            s += B[r][c] * ue[c];
                        }
                        eps[r] = s;
                    }
                    std::array<double, 6> sig{};
                    for (int r = 0; r < 6; ++r) {
                        double s = 0.0;
                        for (int m = 0; m < 6; ++m) {
                            s += D[r][m] * eps[m];
                        }
                        sig[r] = s;
                    }
                    const double d01 = sig[0] - sig[1];
                    const double d12 = sig[1] - sig[2];
                    const double d20 = sig[2] - sig[0];
                    const double vm2 = 0.5 * (d01 * d01 + d12 * d12 + d20 * d20) +
                                       3.0 * (sig[3] * sig[3] + sig[4] * sig[4] + sig[5] * sig[5]);
                    max_vm = std::max(max_vm, std::sqrt(std::max(0.0, vm2)));
                }
            }
        }
    }

    double max_bc = 0.0;
    double max_res = 0.0;
    double f_inf = 0.0;
    double compliance = 0.0;
    double max_disp = 0.0;

    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] != 0) {
            max_bc = std::max(max_bc, std::abs(u[d]));
        } else {
            max_res = std::max(max_res, std::abs(Ku[d] - prob.f[d]));
            f_inf = std::max(f_inf, std::abs(prob.f[d]));
            compliance += prob.f[d] * u[d];
        }
        max_disp = std::max(max_disp, std::abs(u[d]));
    }

    res.residual_inf = max_res;
    res.rel_residual_inf = max_res / std::max(f_inf, 1e-30);
    res.max_fixed_bc_err = max_bc;
    res.compliance = compliance;
    res.max_disp_m = max_disp;
    res.max_von_mises_pa = max_vm;
    res.passed = std::isfinite(max_res) && std::isfinite(max_bc) &&
                 std::isfinite(compliance) && std::isfinite(max_vm) &&
                 (max_res < res_tol) && (max_bc < bc_tol) && (compliance > 0.0);
    return res;
}

// Build canonical 3D Hex8 cantilever bracket (clamped at x=0, -100 N shear load at x=Lx)
[[nodiscard]] inline Hex8ElasticityProblem make_cantilever_bracket_3d(
    int nelx = 24,
    int nely = 8,
    int nelz = 8,
    double total_load_N = -100.0) {
    Hex8ElasticityProblem prob{};
    prob.nelx = nelx;
    prob.nely = nely;
    prob.nelz = nelz;
    prob.Lx = 0.24;
    prob.Ly = 0.08;
    prob.Lz = 0.08;
    prob.E = 70e9;
    prob.nu = 0.33;

    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    prob.fixed_dof.assign(ndof, 0);
    prob.f.assign(ndof, 0.0);

    // Clamp entire x = 0 face (ux = uy = uz = 0)
    for (int iz = 0; iz < prob.nnz(); ++iz) {
        for (int iy = 0; iy < prob.nny(); ++iy) {
            const int nid = prob.node_id(0, iy, iz);
            prob.fixed_dof[static_cast<std::size_t>(3 * nid)] = 1;
            prob.fixed_dof[static_cast<std::size_t>(3 * nid + 1)] = 1;
            prob.fixed_dof[static_cast<std::size_t>(3 * nid + 2)] = 1;
        }
    }

    // Consistent area-weighted shear load on x = Lx face in y-direction
    double w_sum = 0.0;
    for (int iz = 0; iz < prob.nnz(); ++iz) {
        const double wz = (iz == 0 || iz == prob.nnz() - 1) ? 0.5 : 1.0;
        for (int iy = 0; iy < prob.nny(); ++iy) {
            const double wy = (iy == 0 || iy == prob.nny() - 1) ? 0.5 : 1.0;
            w_sum += wy * wz;
        }
    }
    for (int iz = 0; iz < prob.nnz(); ++iz) {
        const double wz = (iz == 0 || iz == prob.nnz() - 1) ? 0.5 : 1.0;
        for (int iy = 0; iy < prob.nny(); ++iy) {
            const double wy = (iy == 0 || iy == prob.nny() - 1) ? 0.5 : 1.0;
            const int nid = prob.node_id(prob.nelx, iy, iz);
            prob.f[static_cast<std::size_t>(3 * nid + 1)] = total_load_N * (wy * wz / w_sum);
        }
    }

    return prob;
}

// ============================================================================
// 3. 2D RF/Acoustic Waveguide Helmholtz Verifier
//    PDE: -(nabla^2 + k^2) E = f on [0, Lx] x [0, Ly] (complex field E = Er + i Ei)
//    BCs:
//      - Top & bottom walls (j = 0, ny - 1): PEC Dirichlet E = 0
//      - Inlet port (i = 0, 1 <= j <= ny - 2): Dirichlet E = g_in(y) (TE10 mode)
//      - Outlet port (i = nx - 1, 1 <= j <= ny - 2): 1st-order Sommerfeld
//        absorbing Robin BC: dE/dx - i * k * E = 0 (2nd-order half-cell FVM)
// ============================================================================

struct HelmholtzProblem {
    int nx = 0;
    int ny = 0;
    double Lx = 1.0;
    double Ly = 1.0;
    double k = 12.0; // Wavenumber (rad/m), above TE10 cutoff pi/Ly

    std::vector<double> f_re;    // size nx*ny
    std::vector<double> f_im;    // size nx*ny
    std::vector<double> g_in_re; // size ny (Dirichlet inlet at i=0)
    std::vector<double> g_in_im; // size ny

    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double hx() const noexcept { return Lx / static_cast<double>(nx - 1); }
    [[nodiscard]] inline double hy() const noexcept { return Ly / static_cast<double>(ny - 1); }
};

struct HelmholtzVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double bc_err_inf = std::numeric_limits<double>::infinity();
    double max_field_mag = 0.0;
    double outlet_power = 0.0;
};

[[nodiscard]] inline HelmholtzVerificationResult verify_helmholtz_2d(
    const HelmholtzProblem& prob,
    const std::vector<double>& E_re,
    const std::vector<double>& E_im,
    double res_tol = 1e-12,
    double bc_tol = 1e-12) {
    HelmholtzVerificationResult res{};
    if (prob.nx < 5 || prob.ny < 5 || prob.Lx <= 0.0 || prob.Ly <= 0.0 ||
        !std::isfinite(prob.k) || prob.k <= 0.0) {
        return res;
    }

    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (E_re.size() != n || E_im.size() != n ||
        prob.f_re.size() != n || prob.f_im.size() != n ||
        prob.g_in_re.size() != static_cast<std::size_t>(prob.ny) ||
        prob.g_in_im.size() != static_cast<std::size_t>(prob.ny)) {
        return res;
    }

    for (std::size_t id = 0; id < n; ++id) {
        if (!std::isfinite(E_re[id]) || !std::isfinite(E_im[id]) ||
            !std::isfinite(prob.f_re[id]) || !std::isfinite(prob.f_im[id])) {
            return res;
        }
    }
    for (int j = 0; j < prob.ny; ++j) {
        if (!std::isfinite(prob.g_in_re[static_cast<std::size_t>(j)]) ||
            !std::isfinite(prob.g_in_im[static_cast<std::size_t>(j)])) {
            return res;
        }
    }

    const double hx = prob.hx();
    const double hy = prob.hy();
    const double rx = hy / hx;
    const double ry = hx / hy;
    const double cell_area = hx * hy;
    const double k2_a = prob.k * prob.k * cell_area;
    const double diag_int = 2.0 * rx + 2.0 * ry - k2_a;
    const double diag_rob_re = rx + ry - 0.5 * k2_a;
    const double diag_rob_im = -prob.k * hy;

    double max_bc = 0.0;
    double max_res = 0.0;
    double max_mag = 0.0;
    double out_pwr = 0.0;

    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double er = E_re[id];
            const double ei = E_im[id];
            max_mag = std::max(max_mag, std::hypot(er, ei));

            if (j == 0 || j == prob.ny - 1) {
                // PEC top/bottom walls: E = 0
                max_bc = std::max(max_bc, std::hypot(er, ei));
            } else if (i == 0) {
                // Dirichlet inlet port: E(0, y) = g_in(y)
                const double dr = er - prob.g_in_re[static_cast<std::size_t>(j)];
                const double di = ei - prob.g_in_im[static_cast<std::size_t>(j)];
                max_bc = std::max(max_bc, std::hypot(dr, di));
            } else if (i < prob.nx - 1) {
                // Interior 5-point cell-integrated Helmholtz stencil
                const std::size_t iw = prob.idx(i - 1, j);
                const std::size_t ie = prob.idx(i + 1, j);
                const std::size_t is = prob.idx(i, j - 1);
                const std::size_t in_id = prob.idx(i, j + 1);

                const double hr = diag_int * er - rx * (E_re[iw] + E_re[ie]) -
                                  ry * (E_re[is] + E_re[in_id]);
                const double hi = diag_int * ei - rx * (E_im[iw] + E_im[ie]) -
                                  ry * (E_im[is] + E_im[in_id]);
                max_res = std::max(
                    max_res,
                    std::hypot(hr - cell_area * prob.f_re[id], hi - cell_area * prob.f_im[id]));
            } else {
                // Outlet port (i = nx - 1): 2nd-order half-cell Sommerfeld Robin BC
                const std::size_t iw = prob.idx(i - 1, j);
                const std::size_t is = prob.idx(i, j - 1);
                const std::size_t in_id = prob.idx(i, j + 1);

                const double hr = (diag_rob_re * er - diag_rob_im * ei) - rx * E_re[iw] -
                                  0.5 * ry * (E_re[is] + E_re[in_id]);
                const double hi = (diag_rob_re * ei + diag_rob_im * er) - rx * E_im[iw] -
                                  0.5 * ry * (E_im[is] + E_im[in_id]);
                max_res = std::max(
                    max_res,
                    std::hypot(
                        hr - 0.5 * cell_area * prob.f_re[id],
                        hi - 0.5 * cell_area * prob.f_im[id]));
                out_pwr += (er * er + ei * ei) * hy;
            }
        }
    }

    res.residual_inf = max_res;
    res.bc_err_inf = max_bc;
    res.max_field_mag = max_mag;
    res.outlet_power = out_pwr;
    res.passed = std::isfinite(max_res) && std::isfinite(max_bc) &&
                 (max_res < res_tol) && (max_bc < bc_tol);
    return res;
}

// Build canonical 2D RF/Photonic Waveguide Helmholtz problem (TE10 port + localized dipole source)
[[nodiscard]] inline HelmholtzProblem make_rf_waveguide_helmholtz(
    int nx,
    int ny,
    double k = 12.0) {
    HelmholtzProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 1.0;
    prob.Ly = 1.0;
    prob.k = k;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.f_re.assign(n, 0.0);
    prob.f_im.assign(n, 0.0);
    prob.g_in_re.assign(static_cast<std::size_t>(ny), 0.0);
    prob.g_in_im.assign(static_cast<std::size_t>(ny), 0.0);

    const double pi = 3.14159265358979323846;
    const double hx = prob.hx();
    const double hy = prob.hy();

    // Fundamental TE10 waveguide mode excitation at inlet x = 0
    for (int j = 1; j < ny - 1; ++j) {
        const double y = static_cast<double>(j) * hy;
        prob.g_in_re[static_cast<std::size_t>(j)] = std::sin(pi * y / prob.Ly);
    }

    // Smooth Gaussian RF antenna / photonic scatterer source inside the waveguide
    for (int j = 1; j < ny - 1; ++j) {
        const double y = static_cast<double>(j) * hy;
        for (int i = 1; i < nx; ++i) {
            const double x = static_cast<double>(i) * hx;
            const double dx0 = x - 0.35;
            const double dy0 = y - 0.50;
            const double r2 = dx0 * dx0 + dy0 * dy0;
            prob.f_re[prob.idx(i, j)] = 18.0 * std::exp(-r2 / (2.0 * 0.05 * 0.05));
        }
    }

    return prob;
}

} // namespace northstar::oracle
