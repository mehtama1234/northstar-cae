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
// 1. Coupled 1D Fluid-Structure Interaction (FSI) Micro-Channel Oracle
//    Fluid:     d/dx ( (h(x)^3 / (12 * mu)) * dp/dx ) = 0,  p(0)=p_in, p(L)=p_out
//    Structure: Clamped-clamped Euler-Bernoulli beam EI w''''(x) = p(x)
//               in exact 2nd-order mixed bending-moment form:
//                 M''(x) = p(x),   EI w''(x) = M(x),
//                 w(0) = w(L) = 0, w'(0) = w'(L) = 0
//    Interface: h(x) = h0 + w(x) > 0 everywhere
// ============================================================================

struct FsiChannelProblem {
    int n_nodes = 129;
    double L = 0.02;         // meters (20 mm liquid-cooled AI micro-channel)
    double h0 = 100.0e-6;    // meters (100 um undeformed channel gap)
    double mu = 1.0e-3;      // Pa*s (water coolant dynamic viscosity)
    double EI = 0.08;        // N*m (wall flexural rigidity per unit width)
    double p_in = 50000.0;   // Pa (50 kPa inlet pressure)
    double p_out = 0.0;      // Pa (0 Pa outlet pressure)

    [[nodiscard]] inline double dx() const noexcept {
        return L / static_cast<double>(n_nodes - 1);
    }
};

[[nodiscard]] inline FsiChannelProblem make_ai_microchannel_fsi(
    int n_nodes = 129,
    double p_in = 50000.0,
    double p_out = 0.0,
    double h0 = 100.0e-6,
    double EI = 0.08) noexcept {
    FsiChannelProblem prob{};
    prob.n_nodes = n_nodes;
    prob.L = 0.02;
    prob.h0 = h0;
    prob.mu = 1.0e-3;
    prob.EI = EI;
    prob.p_in = p_in;
    prob.p_out = p_out;
    return prob;
}

struct FsiVerificationResult {
    bool passed = false;
    double min_gap_m = -std::numeric_limits<double>::infinity();
    double max_deflection_m = 0.0;
    double max_moment_Nm = 0.0;
    double fluid_residual_inf = std::numeric_limits<double>::infinity();
    double beam_residual_inf = std::numeric_limits<double>::infinity();
    double interface_consistency_err = std::numeric_limits<double>::infinity();
    double flow_rate_rigid = 0.0;
    double flow_rate_fsi = 0.0;
    double flow_enhancement_ratio = 0.0;
};

namespace detail_v5 {

// Independent tridiagonal Thomas solver for 1D Reynolds lubrication pressure
[[nodiscard]] inline bool solve_reynolds_pressure_indep(
    const FsiChannelProblem& prob,
    const std::vector<double>& h,
    std::vector<double>& p_out_vec) {
    const int n = prob.n_nodes;
    if (n < 3 || static_cast<int>(h.size()) != n) {
        return false;
    }
    const int m = n - 2;
    std::vector<double> a(static_cast<std::size_t>(m), 0.0);
    std::vector<double> b(static_cast<std::size_t>(m), 0.0);
    std::vector<double> c(static_cast<std::size_t>(m), 0.0);
    std::vector<double> d(static_cast<std::size_t>(m), 0.0);

    for (int k = 0; k < m; ++k) {
        const int i = k + 1;
        const double hL = 0.5 * (h[static_cast<std::size_t>(i - 1)] + h[static_cast<std::size_t>(i)]);
        const double hR = 0.5 * (h[static_cast<std::size_t>(i)] + h[static_cast<std::size_t>(i + 1)]);
        if (!std::isfinite(hL) || !std::isfinite(hR) || hL <= 0.0 || hR <= 0.0) {
            return false;
        }
        const double cL = (hL * hL * hL) / (12.0 * prob.mu);
        const double cR = (hR * hR * hR) / (12.0 * prob.mu);
        a[static_cast<std::size_t>(k)] = -cL;
        b[static_cast<std::size_t>(k)] = cL + cR;
        c[static_cast<std::size_t>(k)] = -cR;
    }
    d[0] = -a[0] * prob.p_in;
    d[static_cast<std::size_t>(m - 1)] = -c[static_cast<std::size_t>(m - 1)] * prob.p_out;

    for (int k = 1; k < m; ++k) {
        const double piv = b[static_cast<std::size_t>(k - 1)];
        if (!std::isfinite(piv) || std::abs(piv) <= 0.0) {
            return false;
        }
        const double w = a[static_cast<std::size_t>(k)] / piv;
        b[static_cast<std::size_t>(k)] -= w * c[static_cast<std::size_t>(k - 1)];
        d[static_cast<std::size_t>(k)] -= w * d[static_cast<std::size_t>(k - 1)];
    }

    p_out_vec.assign(static_cast<std::size_t>(n), 0.0);
    p_out_vec[0] = prob.p_in;
    p_out_vec[static_cast<std::size_t>(n - 1)] = prob.p_out;

    const double last_piv = b[static_cast<std::size_t>(m - 1)];
    if (!std::isfinite(last_piv) || std::abs(last_piv) <= 0.0) {
        return false;
    }
    p_out_vec[static_cast<std::size_t>(n - 2)] = d[static_cast<std::size_t>(m - 1)] / last_piv;
    for (int k = m - 2; k >= 0; --k) {
        p_out_vec[static_cast<std::size_t>(k + 1)] =
            (d[static_cast<std::size_t>(k)] -
             c[static_cast<std::size_t>(k)] * p_out_vec[static_cast<std::size_t>(k + 2)]) /
            b[static_cast<std::size_t>(k)];
    }
    return true;
}

} // namespace detail_v5

[[nodiscard]] inline FsiVerificationResult verify_fsi_equilibrium(
    const FsiChannelProblem& prob,
    const std::vector<double>& w,
    const std::vector<double>& M,
    const std::vector<double>& p,
    const std::vector<double>& h,
    double tol = 1e-11) {
    FsiVerificationResult res{};
    if (prob.n_nodes < 5 || !std::isfinite(prob.L) || prob.L <= 0.0 ||
        !std::isfinite(prob.h0) || prob.h0 <= 0.0 ||
        !std::isfinite(prob.mu) || prob.mu <= 0.0 ||
        !std::isfinite(prob.EI) || prob.EI <= 0.0 ||
        !std::isfinite(prob.p_in) || !std::isfinite(prob.p_out)) {
        return res;
    }

    const std::size_t n = static_cast<std::size_t>(prob.n_nodes);
    if (w.size() != n || M.size() != n || p.size() != n || h.size() != n) {
        return res;
    }

    double min_gap = std::numeric_limits<double>::infinity();
    double max_w = 0.0;
    double max_M = 0.0;
    double kinematic_err = 0.0;

    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(w[i]) || !std::isfinite(M[i]) ||
            !std::isfinite(p[i]) || !std::isfinite(h[i])) {
            return res;
        }
        min_gap = std::min(min_gap, h[i]);
        max_w = std::max(max_w, std::abs(w[i]));
        max_M = std::max(max_M, std::abs(M[i]));
        kinematic_err = std::max(kinematic_err, std::abs(h[i] - (prob.h0 + w[i])) / prob.h0);
    }

    res.min_gap_m = min_gap;
    res.max_deflection_m = max_w;
    res.max_moment_Nm = max_M;

    if (min_gap <= 0.0) {
        return res;
    }

    const double dx = prob.dx();
    const double dx2 = dx * dx;
    const double p_scale = std::max({std::abs(prob.p_in), std::abs(prob.p_out), 1.0});
    const double dp_mag = std::abs(prob.p_in - prob.p_out);
    const double Q_rigid = (prob.h0 * prob.h0 * prob.h0 / (12.0 * prob.mu)) * (dp_mag / prob.L);
    const double Q_ref = std::max(Q_rigid, 1e-30);

    // 1. Discrete fluid pressure PDE residual + BCs
    const double bc_p_err = std::max(std::abs(p[0] - prob.p_in), std::abs(p[n - 1] - prob.p_out)) / p_scale;
    double fluid_pde_res = 0.0;
    double q_sum = 0.0;

    for (std::size_t i = 0; i + 1 < n; ++i) {
        const double h_mid = 0.5 * (h[i] + h[i + 1]);
        const double C_mid = (h_mid * h_mid * h_mid) / (12.0 * prob.mu);
        q_sum += C_mid * (p[i] - p[i + 1]) / dx;
    }
    const double q_avg = q_sum / static_cast<double>(n - 1);

    for (std::size_t i = 1; i + 1 < n; ++i) {
        const double hL = 0.5 * (h[i - 1] + h[i]);
        const double hR = 0.5 * (h[i] + h[i + 1]);
        const double cL = (hL * hL * hL) / (12.0 * prob.mu);
        const double cR = (hR * hR * hR) / (12.0 * prob.mu);
        const double qL = cL * (p[i - 1] - p[i]) / dx;
        const double qR = cR * (p[i] - p[i + 1]) / dx;
        fluid_pde_res = std::max(fluid_pde_res, std::abs(qL - qR) / Q_ref);
    }
    const double fluid_res = std::max(fluid_pde_res, bc_p_err);

    // 2. Discrete clamped-clamped Euler-Bernoulli beam residual ||K_beam u_s - f_fluid(p)||_inf
    const double M_scale = std::max(p_scale * prob.L * prob.L / 12.0, 1e-30);
    const double bc_w_err = std::max(std::abs(w[0]), std::abs(w[n - 1])) / prob.h0;
    const double s_bc = 2.0 * prob.EI / dx2;
    const double bc_slope_err = std::max(
        std::abs(s_bc * w[1] - M[0]),
        std::abs(s_bc * w[n - 2] - M[n - 1])) / M_scale;

    double curv_res = 0.0;
    double mom_res = 0.0;
    for (std::size_t i = 1; i + 1 < n; ++i) {
        const double r_c = std::abs(prob.EI * (w[i - 1] - 2.0 * w[i] + w[i + 1]) / dx2 - M[i]) / M_scale;
        const double r_m = std::abs((M[i - 1] - 2.0 * M[i] + M[i + 1]) / dx2 - p[i]) / p_scale;
        curv_res = std::max(curv_res, r_c);
        mom_res = std::max(mom_res, r_m);
    }
    const double beam_res = std::max({bc_w_err, bc_slope_err, curv_res, mom_res});

    // 3. Independent coupled interface consistency check
    std::vector<double> h_from_w(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        h_from_w[i] = prob.h0 + w[i];
        if (h_from_w[i] <= 0.0) {
            return res;
        }
    }
    std::vector<double> p_indep;
    if (!detail_v5::solve_reynolds_pressure_indep(prob, h_from_w, p_indep)) {
        return res;
    }
    double interface_p_err = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        interface_p_err = std::max(interface_p_err, std::abs(p[i] - p_indep[i]) / p_scale);
    }
    const double interface_err = std::max(kinematic_err, interface_p_err);

    res.fluid_residual_inf = fluid_res;
    res.beam_residual_inf = beam_res;
    res.interface_consistency_err = interface_err;
    res.flow_rate_rigid = Q_rigid;
    res.flow_rate_fsi = q_avg;
    res.flow_enhancement_ratio = (Q_rigid > 0.0) ? (q_avg / Q_rigid) : 0.0;
    res.passed = std::isfinite(fluid_res) && std::isfinite(beam_res) && std::isfinite(interface_err) &&
                 (min_gap > 0.0) &&
                 (fluid_res < tol) &&
                 (beam_res < tol) &&
                 (interface_err < tol);
    return res;
}

// ============================================================================
// 2. 2D Coupled Thermo-Mechanical (Thermal-Stress) Q4 Plane-Stress Oracle
//    Thermal PDE:  -div(k*t*grad T) + h_conv*(T - T_coolant) = q_gpu (verified < 1e-12)
//    Thermal Strain: eps_th = alpha * (T - T_ref) * [1, 1, 0]^T
//    Equilibrium:  K * u = f_th(T),  f_th = sum_e int_Oe B^T D eps_th t dOmega
//    Stress:       sigma = D * (B * u_e - eps_th)  [MPa]
// ============================================================================

struct ThermoMechProblem {
    ThermalProblem thermal{};
    double E_MPa = 117000.0;   // Copper Young's modulus (117 GPa = 117,000 MPa)
    double nu = 0.34;          // Copper Poisson's ratio
    double alpha = 16.5e-6;    // Copper CTE (1/K)
    double T_ref = 25.0;       // Reference stress-free temperature (deg C)
    std::vector<uint8_t> fixed_dof; // size 2 * nx * ny

    [[nodiscard]] inline int nelx() const noexcept { return thermal.nx - 1; }
    [[nodiscard]] inline int nely() const noexcept { return thermal.ny - 1; }
    [[nodiscard]] inline int ndof() const noexcept { return 2 * thermal.nx * thermal.ny; }
    [[nodiscard]] inline double hx() const noexcept { return thermal.dx(); }
    [[nodiscard]] inline double hy() const noexcept { return thermal.dy(); }

    [[nodiscard]] inline int node_id(int ix, int iy) const noexcept {
        return iy * thermal.nx + ix;
    }

    [[nodiscard]] inline std::array<int, 8> elem_dofs(int ex, int ey) const noexcept {
        const int n0 = node_id(ex, ey);
        const int n1 = node_id(ex + 1, ey);
        const int n2 = node_id(ex + 1, ey + 1);
        const int n3 = node_id(ex, ey + 1);
        return {2 * n0, 2 * n0 + 1, 2 * n1, 2 * n1 + 1, 2 * n2, 2 * n2 + 1, 2 * n3, 2 * n3 + 1};
    }

    [[nodiscard]] inline std::array<int, 4> elem_nodes(int ex, int ey) const noexcept {
        return {node_id(ex, ey), node_id(ex + 1, ey), node_id(ex + 1, ey + 1), node_id(ex, ey + 1)};
    }
};

struct ThermoMechVerificationResult {
    bool passed = false;
    ThermalVerificationResult thermal{};
    double mech_residual_inf = std::numeric_limits<double>::infinity();
    double mech_residual_rel = std::numeric_limits<double>::infinity();
    double fixed_bc_err = std::numeric_limits<double>::infinity();
    double max_warpage_m = 0.0;
    double max_von_mises_MPa = 0.0;
};

[[nodiscard]] inline ThermoMechProblem make_coldplate_thermo_mech(int nelx = 32, int nely = 32) {
    ThermoMechProblem prob{};
    prob.thermal = make_ai_gpu_coldplate(nelx + 1, nely + 1);
    prob.E_MPa = 117000.0;
    prob.nu = 0.34;
    prob.alpha = 16.5e-6;
    prob.T_ref = prob.thermal.T_coolant;

    const int nd = prob.ndof();
    prob.fixed_dof.assign(static_cast<std::size_t>(nd), 0);
    // Clamped manifold mounting edge at left boundary (ix = 0): u_x = 0, u_y = 0
    for (int iy = 0; iy < prob.thermal.ny; ++iy) {
        const int nid = prob.node_id(0, iy);
        prob.fixed_dof[static_cast<std::size_t>(2 * nid)] = 1;
        prob.fixed_dof[static_cast<std::size_t>(2 * nid + 1)] = 1;
    }
    return prob;
}

[[nodiscard]] inline std::array<std::array<double, 8>, 3> q4_rect_B_matrix(
    double xi,
    double eta,
    double hx,
    double hy) noexcept {
    const double inv_hx = 1.0 / hx;
    const double inv_hy = 1.0 / hy;
    const std::array<double, 4> dNdx = {
        -0.5 * (1.0 - eta) * inv_hx,
         0.5 * (1.0 - eta) * inv_hx,
         0.5 * (1.0 + eta) * inv_hx,
        -0.5 * (1.0 + eta) * inv_hx,
    };
    const std::array<double, 4> dNdy = {
        -0.5 * (1.0 - xi) * inv_hy,
        -0.5 * (1.0 + xi) * inv_hy,
         0.5 * (1.0 + xi) * inv_hy,
         0.5 * (1.0 - xi) * inv_hy,
    };
    std::array<std::array<double, 8>, 3> B{};
    for (int a = 0; a < 4; ++a) {
        B[0][static_cast<std::size_t>(2 * a)] = dNdx[static_cast<std::size_t>(a)];
        B[0][static_cast<std::size_t>(2 * a + 1)] = 0.0;
        B[1][static_cast<std::size_t>(2 * a)] = 0.0;
        B[1][static_cast<std::size_t>(2 * a + 1)] = dNdy[static_cast<std::size_t>(a)];
        B[2][static_cast<std::size_t>(2 * a)] = dNdy[static_cast<std::size_t>(a)];
        B[2][static_cast<std::size_t>(2 * a + 1)] = dNdx[static_cast<std::size_t>(a)];
    }
    return B;
}

[[nodiscard]] inline std::array<std::array<double, 8>, 8> q4_rect_stiffness(
    double E_MPa,
    double nu,
    double thickness,
    double hx,
    double hy) noexcept {
    std::array<std::array<double, 8>, 8> KE{};
    const auto D_unit = plane_stress_D_unit(nu);
    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};
    const double detJ = 0.25 * hx * hy;

    for (double xi : gp) {
        for (double eta : gp) {
            const auto B = q4_rect_B_matrix(xi, eta, hx, hy);
            std::array<std::array<double, 8>, 3> DB{};
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 8; ++c) {
                    double s = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        s += (E_MPa * D_unit[static_cast<std::size_t>(r)][static_cast<std::size_t>(k)]) *
                             B[static_cast<std::size_t>(k)][static_cast<std::size_t>(c)];
                    }
                    DB[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] = s;
                }
            }
            for (int i = 0; i < 8; ++i) {
                for (int j = 0; j < 8; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        s += B[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] *
                             DB[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                    }
                    KE[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] += thickness * detJ * s;
                }
            }
        }
    }
    return KE;
}

[[nodiscard]] inline std::vector<double> compute_thermal_nodal_load(
    const ThermoMechProblem& prob,
    const std::vector<double>& T) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    std::vector<double> f_th(ndof, 0.0);

    const double hx = prob.hx();
    const double hy = prob.hy();
    const double t = prob.thermal.thickness;
    const double detJ = 0.25 * hx * hy;
    const double c_th = prob.E_MPa * prob.alpha / (1.0 - prob.nu); // D * [1,1,0]^T = (E/(1-nu)) * [1,1,0]^T
    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};

    for (int ey = 0; ey < prob.nely(); ++ey) {
        for (int ex = 0; ex < prob.nelx(); ++ex) {
            const auto nodes = prob.elem_nodes(ex, ey);
            const auto dofs = prob.elem_dofs(ex, ey);
            const std::array<double, 4> Te = {
                T[static_cast<std::size_t>(nodes[0])],
                T[static_cast<std::size_t>(nodes[1])],
                T[static_cast<std::size_t>(nodes[2])],
                T[static_cast<std::size_t>(nodes[3])],
            };

            std::array<double, 8> fe{};
            for (double xi : gp) {
                for (double eta : gp) {
                    const std::array<double, 4> N = {
                        0.25 * (1.0 - xi) * (1.0 - eta),
                        0.25 * (1.0 + xi) * (1.0 - eta),
                        0.25 * (1.0 + xi) * (1.0 + eta),
                        0.25 * (1.0 - xi) * (1.0 + eta),
                    };
                    double T_gp = 0.0;
                    for (int a = 0; a < 4; ++a) {
                        T_gp += N[static_cast<std::size_t>(a)] * Te[static_cast<std::size_t>(a)];
                    }
                    const double sig_th = c_th * (T_gp - prob.T_ref);
                    const auto B = q4_rect_B_matrix(xi, eta, hx, hy);
                    const double wgt = t * detJ * sig_th;
                    for (int i = 0; i < 8; ++i) {
                        fe[static_cast<std::size_t>(i)] +=
                            wgt * (B[0][static_cast<std::size_t>(i)] + B[1][static_cast<std::size_t>(i)]);
                    }
                }
            }
            for (int i = 0; i < 8; ++i) {
                f_th[static_cast<std::size_t>(dofs[static_cast<std::size_t>(i)])] +=
                    fe[static_cast<std::size_t>(i)];
            }
        }
    }
    return f_th;
}

[[nodiscard]] inline ThermoMechVerificationResult verify_thermo_mechanical(
    const ThermoMechProblem& prob,
    const std::vector<double>& T,
    const std::vector<double>& u,
    double thermal_tol = 1e-12,
    double energy_tol = 1e-11,
    double mech_tol = 1e-10,
    double bc_tol = 1e-13) {
    ThermoMechVerificationResult res{};
    if (prob.thermal.nx < 3 || prob.thermal.ny < 3 ||
        !std::isfinite(prob.E_MPa) || prob.E_MPa <= 0.0 ||
        !std::isfinite(prob.nu) || prob.nu <= -1.0 || prob.nu >= 0.5 ||
        !std::isfinite(prob.alpha) || prob.alpha < 0.0 ||
        !std::isfinite(prob.T_ref)) {
        return res;
    }

    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    if (u.size() != ndof || prob.fixed_dof.size() != ndof) {
        return res;
    }

    // 1. Independently verify 2D thermal PDE
    res.thermal = verify_thermal_pde(prob.thermal, T, thermal_tol, energy_tol);
    if (!res.thermal.passed) {
        return res;
    }

    // 2. Check finiteness, fixed-edge BCs, and max warpage
    double fixed_err = 0.0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (!std::isfinite(u[i])) {
            return res;
        }
        if (prob.fixed_dof[i] != 0) {
            fixed_err = std::max(fixed_err, std::abs(u[i]));
        }
    }

    double max_warp = 0.0;
    const int n_nodes = prob.thermal.nx * prob.thermal.ny;
    for (int nid = 0; nid < n_nodes; ++nid) {
        const double ux = u[static_cast<std::size_t>(2 * nid)];
        const double uy = u[static_cast<std::size_t>(2 * nid + 1)];
        max_warp = std::max(max_warp, std::hypot(ux, uy));
    }

    // 3. Independently compute exact thermal load f_th(T), K*u, and element thermal von Mises stress
    const std::vector<double> f_th = compute_thermal_nodal_load(prob, T);
    const double hx = prob.hx();
    const double hy = prob.hy();
    const auto KE = q4_rect_stiffness(prob.E_MPa, prob.nu, prob.thermal.thickness, hx, hy);
    const auto D_unit = plane_stress_D_unit(prob.nu);
    const auto B0 = q4_rect_B_matrix(0.0, 0.0, hx, hy);

    std::vector<double> Ku(ndof, 0.0);
    double max_vm = 0.0;

    for (int ey = 0; ey < prob.nely(); ++ey) {
        for (int ex = 0; ex < prob.nelx(); ++ex) {
            const auto nodes = prob.elem_nodes(ex, ey);
            const auto dofs = prob.elem_dofs(ex, ey);
            std::array<double, 8> ue{};
            for (int a = 0; a < 8; ++a) {
                ue[static_cast<std::size_t>(a)] = u[static_cast<std::size_t>(dofs[static_cast<std::size_t>(a)])];
            }

            for (int a = 0; a < 8; ++a) {
                double s = 0.0;
                for (int b = 0; b < 8; ++b) {
                    s += KE[static_cast<std::size_t>(a)][static_cast<std::size_t>(b)] *
                         ue[static_cast<std::size_t>(b)];
                }
                Ku[static_cast<std::size_t>(dofs[static_cast<std::size_t>(a)])] += s;
            }

            // Element-center thermo-elastic stress: sigma = D * (B0 * ue - eps_th)
            const double T_ctr = 0.25 * (T[static_cast<std::size_t>(nodes[0])] +
                                         T[static_cast<std::size_t>(nodes[1])] +
                                         T[static_cast<std::size_t>(nodes[2])] +
                                         T[static_cast<std::size_t>(nodes[3])]);
            const double eps_th = prob.alpha * (T_ctr - prob.T_ref);

            std::array<double, 3> eps_el{};
            for (int r = 0; r < 3; ++r) {
                double s = 0.0;
                for (int c = 0; c < 8; ++c) {
                    s += B0[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] *
                         ue[static_cast<std::size_t>(c)];
                }
                eps_el[static_cast<std::size_t>(r)] = s;
            }
            eps_el[0] -= eps_th;
            eps_el[1] -= eps_th;

            std::array<double, 3> sig{};
            for (int r = 0; r < 3; ++r) {
                double s = 0.0;
                for (int k = 0; k < 3; ++k) {
                    s += (prob.E_MPa * D_unit[static_cast<std::size_t>(r)][static_cast<std::size_t>(k)]) *
                         eps_el[static_cast<std::size_t>(k)];
                }
                sig[static_cast<std::size_t>(r)] = s;
            }
            const double vm = std::sqrt(std::max(0.0,
                sig[0] * sig[0] - sig[0] * sig[1] + sig[1] * sig[1] + 3.0 * sig[2] * sig[2]));
            max_vm = std::max(max_vm, vm);
        }
    }

    double max_res = 0.0;
    double max_f = 0.0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (prob.fixed_dof[i] == 0) {
            max_res = std::max(max_res, std::abs(Ku[i] - f_th[i]));
            max_f = std::max(max_f, std::abs(f_th[i]));
        }
    }
    const double rel_res = max_res / std::max(max_f, 1e-30);

    res.mech_residual_inf = max_res;
    res.mech_residual_rel = rel_res;
    res.fixed_bc_err = fixed_err;
    res.max_warpage_m = max_warp;
    res.max_von_mises_MPa = max_vm;
    res.passed = res.thermal.passed &&
                 std::isfinite(max_res) && std::isfinite(rel_res) && std::isfinite(fixed_err) &&
                 (fixed_err < bc_tol) &&
                 (max_res < mech_tol) &&
                 (rel_res < mech_tol);
    return res;
}

} // namespace northstar::oracle
