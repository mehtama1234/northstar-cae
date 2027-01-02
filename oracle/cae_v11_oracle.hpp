#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// NorthStar-CAE v11.0.0 — Frozen Independent FP64 Physics Oracles (v25 & v26)
//   1. 2D Plane-Strain von Mises J2 Elasto-Plastic Return-Mapping FEM (v25)
//   2. 2D Coupled Electro-Thermal Joule-Heating PDE with sigma(T) (v26)
// ============================================================================

inline constexpr double kV11Pi = 3.141592653589793238462643383279502884;

// ============================================================================
// 1. 2D Plane-Strain von Mises J2 Elasto-Plasticity FEM Oracle (v25)
//    Units: mm (length), MPa (stress/modulus), N (force), thickness = 1 mm
//    Element: 4-node isoparametric Q4 with B-bar selective volumetric averaging
//             (2x2 Gauss quadrature; eliminates volumetric locking under
//             incompressible plastic flow while remaining full-rank).
//    Constitutive model (plane strain, eps_zz = 0):
//      sigma = (s_xx, s_yy, s_zz, tau_xy)
//      q = sqrt(1.5 * s : s), f(sigma, eq_p) = q - (sigma_y0 + H * eq_p)
//    Verification contracts:
//      - Kuhn-Tucker admissibility at every Gauss point:
//          f <= 1e-11, delta_gamma >= 0, |delta_gamma * f| < 1e-11
//      - Elastic-plastic constitutive consistency & plastic incompressibility
//      - Global nonlinear equilibrium ||f_int - f_ext||_inf < 1e-10
//      - Fixed Dirichlet BC exactness < 1e-12
//      - Pressurized thick-walled cylinder (Lame-Hill analytical solution)
//        plastic-radius / limit-pressure agreement < 3%
// ============================================================================

struct J2GaussState {
    std::array<double, 4> stress = {0.0, 0.0, 0.0, 0.0}; // sxx, syy, szz, txy (MPa)
    std::array<double, 4> ep = {0.0, 0.0, 0.0, 0.0};     // ep_xx, ep_yy, ep_zz, gp_xy
    double eq_plastic_strain = 0.0;                      // cumulative bar{eps}^p
    double delta_gamma = 0.0;                            // plastic multiplier >= 0
};

struct J2Plasticity2DProblem {
    int n_nodes = 0;
    int n_elems = 0;
    std::vector<double> node_x;                      // mm
    std::vector<double> node_y;                      // mm
    std::vector<std::array<int, 4>> elem_nodes;      // CCW Q4 connectivity
    std::vector<std::pair<int, double>> fixed_dofs;  // (dof_idx, prescribed_u_mm)
    std::vector<double> f_ext;                       // N, size = 2 * n_nodes

    double E = 210000.0;      // Young's modulus (MPa)
    double nu = 0.30;         // Poisson's ratio
    double sigma_y0 = 250.0;  // Initial von Mises yield stress (MPa)
    double H = 0.0;           // Linear isotropic hardening modulus (MPa)
    double thickness = 1.0;   // Plane-strain slice thickness (mm)

    // Optional analytical Lame-Hill pressurized thick-walled cylinder metadata
    bool is_lame_hill_cylinder = false;
    double r_inner = 0.0;           // a (mm)
    double r_outer = 0.0;           // b (mm)
    double internal_pressure = 0.0; // p (MPa)

    [[nodiscard]] inline int ndof() const noexcept { return 2 * n_nodes; }
    [[nodiscard]] inline double mu() const noexcept { return E / (2.0 * (1.0 + nu)); }
    [[nodiscard]] inline double bulk_K() const noexcept { return E / (3.0 * (1.0 - 2.0 * nu)); }
    [[nodiscard]] inline double lambda() const noexcept {
        return E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    }
};

// Analytical Lame-Hill pressurized thick-walled cylinder (plane strain, von Mises)
[[nodiscard]] inline double lame_hill_first_yield_pressure(
    double r_inner, double r_outer, double sigma_y0) noexcept {
    if (r_inner <= 0.0 || r_outer <= r_inner || sigma_y0 <= 0.0) return 0.0;
    const double ratio2 = (r_inner * r_inner) / (r_outer * r_outer);
    return (sigma_y0 / std::sqrt(3.0)) * (1.0 - ratio2);
}

[[nodiscard]] inline double lame_hill_limit_pressure(
    double r_inner, double r_outer, double sigma_y0) noexcept {
    if (r_inner <= 0.0 || r_outer <= r_inner || sigma_y0 <= 0.0) return 0.0;
    return (2.0 * sigma_y0 / std::sqrt(3.0)) * std::log(r_outer / r_inner);
}

[[nodiscard]] inline double lame_hill_plastic_radius(
    double r_inner, double r_outer, double sigma_y0, double pressure) noexcept {
    const double py = lame_hill_first_yield_pressure(r_inner, r_outer, sigma_y0);
    const double plim = lame_hill_limit_pressure(r_inner, r_outer, sigma_y0);
    if (pressure <= py) return r_inner;
    if (pressure >= plim) return r_outer;

    auto p_of_c = [&](double c) noexcept {
        const double cb2 = (c * c) / (r_outer * r_outer);
        return (sigma_y0 / std::sqrt(3.0)) * (1.0 - cb2 + 2.0 * std::log(c / r_inner));
    };
    double lo = r_inner;
    double hi = r_outer;
    for (int iter = 0; iter < 80; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (p_of_c(mid) < pressure) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

// Build quarter thick-walled pressurized cylinder mesh (theta in [0, pi/2], r in [a, b])
[[nodiscard]] inline J2Plasticity2DProblem make_thick_cylinder_j2_2d(
    int nr = 20,
    int ntheta = 16,
    double r_inner = 100.0,
    double r_outer = 200.0,
    double pressure_MPa = 165.0,
    double E_MPa = 210000.0,
    double nu = 0.30,
    double sigma_y0_MPa = 250.0,
    double H_MPa = 0.0) {
    J2Plasticity2DProblem prob;
    prob.E = E_MPa;
    prob.nu = nu;
    prob.sigma_y0 = sigma_y0_MPa;
    prob.H = H_MPa;
    prob.thickness = 1.0;
    prob.is_lame_hill_cylinder = true;
    prob.r_inner = r_inner;
    prob.r_outer = r_outer;
    prob.internal_pressure = pressure_MPa;

    const int n_r_nodes = nr + 1;
    const int n_t_nodes = ntheta + 1;
    prob.n_nodes = n_r_nodes * n_t_nodes;
    prob.n_elems = nr * ntheta;
    prob.node_x.resize(static_cast<std::size_t>(prob.n_nodes), 0.0);
    prob.node_y.resize(static_cast<std::size_t>(prob.n_nodes), 0.0);
    prob.elem_nodes.reserve(static_cast<std::size_t>(prob.n_elems));
    prob.f_ext.assign(static_cast<std::size_t>(prob.ndof()), 0.0);

    auto nid = [n_r_nodes](int ir, int it) noexcept {
        return it * n_r_nodes + ir;
    };

    for (int it = 0; it < n_t_nodes; ++it) {
        const double theta = (0.5 * kV11Pi) * static_cast<double>(it) / static_cast<double>(ntheta);
        const double ct = std::cos(theta);
        const double st = std::sin(theta);
        for (int ir = 0; ir < n_r_nodes; ++ir) {
            // Mild radial grading toward inner bore for sharp plastic-front resolution
            const double xi = static_cast<double>(ir) / static_cast<double>(nr);
            const double r = r_inner + (r_outer - r_inner) * xi;
            const int id = nid(ir, it);
            prob.node_x[static_cast<std::size_t>(id)] = r * ct;
            prob.node_y[static_cast<std::size_t>(id)] = r * st;
        }
    }

    for (int it = 0; it < ntheta; ++it) {
        for (int ir = 0; ir < nr; ++ir) {
            // CCW orientation: (ir,it) -> (ir+1,it) -> (ir+1,it+1) -> (ir,it+1)
            prob.elem_nodes.push_back({
                nid(ir, it),
                nid(ir + 1, it),
                nid(ir + 1, it + 1),
                nid(ir, it + 1)
            });
        }
    }

    // Symmetry BCs:
    //   theta = 0 (y = 0, it = 0): uy = 0
    //   theta = pi/2 (x = 0, it = ntheta): ux = 0
    for (int ir = 0; ir < n_r_nodes; ++ir) {
        prob.fixed_dofs.emplace_back(2 * nid(ir, 0) + 1, 0.0);
        prob.fixed_dofs.emplace_back(2 * nid(ir, ntheta) + 0, 0.0);
    }

    // Consistent nodal traction on inner bore ir = 0: outward normal into wall is (dy, -dx)
    for (int it = 0; it < ntheta; ++it) {
        const int n0 = nid(0, it);
        const int n1 = nid(0, it + 1);
        const double dx = prob.node_x[static_cast<std::size_t>(n1)] - prob.node_x[static_cast<std::size_t>(n0)];
        const double dy = prob.node_y[static_cast<std::size_t>(n1)] - prob.node_y[static_cast<std::size_t>(n0)];
        const double fx_half = 0.5 * pressure_MPa * dy * prob.thickness;
        const double fy_half = 0.5 * pressure_MPa * (-dx) * prob.thickness;
        prob.f_ext[static_cast<std::size_t>(2 * n0 + 0)] += fx_half;
        prob.f_ext[static_cast<std::size_t>(2 * n0 + 1)] += fy_half;
        prob.f_ext[static_cast<std::size_t>(2 * n1 + 0)] += fx_half;
        prob.f_ext[static_cast<std::size_t>(2 * n1 + 1)] += fy_half;
    }

    return prob;
}

// Build quarter symmetric notched tension plate (x in [0, W(y)], y in [0, half_H])
[[nodiscard]] inline J2Plasticity2DProblem make_notched_plate_j2_2d(
    int nx = 16,
    int ny = 20,
    double half_W = 50.0,
    double half_H = 80.0,
    double notch_depth = 12.0,
    double sigma_pull_MPa = 185.0,
    double E_MPa = 210000.0,
    double nu = 0.30,
    double sigma_y0_MPa = 250.0,
    double H_MPa = 5000.0) {
    J2Plasticity2DProblem prob;
    prob.E = E_MPa;
    prob.nu = nu;
    prob.sigma_y0 = sigma_y0_MPa;
    prob.H = H_MPa;
    prob.thickness = 1.0;
    prob.is_lame_hill_cylinder = false;

    const int n_x_nodes = nx + 1;
    const int n_y_nodes = ny + 1;
    prob.n_nodes = n_x_nodes * n_y_nodes;
    prob.n_elems = nx * ny;
    prob.node_x.resize(static_cast<std::size_t>(prob.n_nodes), 0.0);
    prob.node_y.resize(static_cast<std::size_t>(prob.n_nodes), 0.0);
    prob.elem_nodes.reserve(static_cast<std::size_t>(prob.n_elems));
    prob.f_ext.assign(static_cast<std::size_t>(prob.ndof()), 0.0);

    auto nid = [n_x_nodes](int ix, int iy) noexcept {
        return iy * n_x_nodes + ix;
    };

    const double notch_r = 0.22 * half_H;
    for (int iy = 0; iy < n_y_nodes; ++iy) {
        const double eta = static_cast<double>(iy) / static_cast<double>(ny);
        const double y = half_H * eta;
        const double w_y = half_W - notch_depth * std::exp(-(y * y) / (notch_r * notch_r));
        for (int ix = 0; ix < n_x_nodes; ++ix) {
            const double xi = static_cast<double>(ix) / static_cast<double>(nx);
            const int id = nid(ix, iy);
            prob.node_x[static_cast<std::size_t>(id)] = w_y * xi;
            prob.node_y[static_cast<std::size_t>(id)] = y;
        }
    }

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            prob.elem_nodes.push_back({
                nid(ix, iy),
                nid(ix + 1, iy),
                nid(ix + 1, iy + 1),
                nid(ix, iy + 1)
            });
        }
    }

    // Symmetry BCs: x = 0 -> ux = 0; y = 0 -> uy = 0
    for (int iy = 0; iy < n_y_nodes; ++iy) {
        prob.fixed_dofs.emplace_back(2 * nid(0, iy) + 0, 0.0);
    }
    for (int ix = 0; ix < n_x_nodes; ++ix) {
        prob.fixed_dofs.emplace_back(2 * nid(ix, 0) + 1, 0.0);
    }

    // Uniform tensile traction on top edge iy = ny
    for (int ix = 0; ix < nx; ++ix) {
        const int n0 = nid(ix, ny);
        const int n1 = nid(ix + 1, ny);
        const double dx = prob.node_x[static_cast<std::size_t>(n1)] - prob.node_x[static_cast<std::size_t>(n0)];
        const double fy_half = 0.5 * sigma_pull_MPa * dx * prob.thickness;
        prob.f_ext[static_cast<std::size_t>(2 * n0 + 1)] += fy_half;
        prob.f_ext[static_cast<std::size_t>(2 * n1 + 1)] += fy_half;
    }

    return prob;
}

// Compute Q4 B-bar strain-displacement matrices and Gauss weights*detJ at 4 Gauss points
struct Q4BBarData {
    double Bbar[4][3][8]; // [gp][comp: exx, eyy, gxy][local_dof]
    double wJ[4];         // w_g * det(J_g) * thickness
    double area = 0.0;
    bool valid = true;
};

[[nodiscard]] inline Q4BBarData compute_q4_bbar(
    const double ex[4],
    const double ey[4],
    double thickness) noexcept {
    Q4BBarData out{};
    constexpr double kGp = 0.577350269189625764509148780501957456;
    constexpr double gp_xi[4]  = {-kGp,  kGp,  kGp, -kGp};
    constexpr double gp_eta[4] = {-kGp, -kGp,  kGp,  kGp};
    constexpr double xi_n[4]   = {-1.0,  1.0,  1.0, -1.0};
    constexpr double eta_n[4]  = {-1.0, -1.0,  1.0,  1.0};

    double Bstd[4][3][8] = {};
    double Bvol_avg[8] = {};
    double vol_sum = 0.0;

    for (int g = 0; g < 4; ++g) {
        const double xi = gp_xi[g];
        const double eta = gp_eta[g];
        double dN_dxi[4], dN_deta[4];
        double J00 = 0.0, J01 = 0.0, J10 = 0.0, J11 = 0.0;
        for (int a = 0; a < 4; ++a) {
            dN_dxi[a]  = 0.25 * xi_n[a]  * (1.0 + eta_n[a] * eta);
            dN_deta[a] = 0.25 * eta_n[a] * (1.0 + xi_n[a]  * xi);
            J00 += dN_dxi[a]  * ex[a];
            J01 += dN_dxi[a]  * ey[a];
            J10 += dN_deta[a] * ex[a];
            J11 += dN_deta[a] * ey[a];
        }
        const double detJ = J00 * J11 - J01 * J10;
        if (!(detJ > 0.0) || !std::isfinite(detJ)) {
            out.valid = false;
            return out;
        }
        const double inv_det = 1.0 / detJ;
        const double iJ00 =  J11 * inv_det;
        const double iJ01 = -J01 * inv_det;
        const double iJ10 = -J10 * inv_det;
        const double iJ11 =  J00 * inv_det;

        out.wJ[g] = detJ * thickness;
        vol_sum += detJ;

        for (int a = 0; a < 4; ++a) {
            const double dNdx = iJ00 * dN_dxi[a] + iJ01 * dN_deta[a];
            const double dNdy = iJ10 * dN_dxi[a] + iJ11 * dN_deta[a];
            Bstd[g][0][2 * a + 0] = dNdx;
            Bstd[g][0][2 * a + 1] = 0.0;
            Bstd[g][1][2 * a + 0] = 0.0;
            Bstd[g][1][2 * a + 1] = dNdy;
            Bstd[g][2][2 * a + 0] = dNdy;
            Bstd[g][2][2 * a + 1] = dNdx;

            Bvol_avg[2 * a + 0] += dNdx * detJ;
            Bvol_avg[2 * a + 1] += dNdy * detJ;
        }
    }

    out.area = vol_sum;
    const double inv_vol = 1.0 / vol_sum;
    for (int d = 0; d < 8; ++d) {
        Bvol_avg[d] *= inv_vol;
    }

    for (int g = 0; g < 4; ++g) {
        for (int d = 0; d < 8; ++d) {
            const double bvol_g = Bstd[g][0][d] + Bstd[g][1][d];
            const double corr = 0.5 * (Bvol_avg[d] - bvol_g);
            out.Bbar[g][0][d] = Bstd[g][0][d] + corr;
            out.Bbar[g][1][d] = Bstd[g][1][d] + corr;
            out.Bbar[g][2][d] = Bstd[g][2][d];
        }
    }
    out.valid = true;
    return out;
}

[[nodiscard]] inline double von_mises_stress_4(const std::array<double, 4>& s) noexcept {
    const double pm = (s[0] + s[1] + s[2]) / 3.0;
    const double d0 = s[0] - pm;
    const double d1 = s[1] - pm;
    const double d2 = s[2] - pm;
    const double d3 = s[3];
    return std::sqrt(1.5 * (d0 * d0 + d1 * d1 + d2 * d2 + 2.0 * d3 * d3));
}

struct J2Plasticity2DVerification {
    double equilibrium_res_inf = 0.0;
    double equilibrium_rel_res_inf = 0.0;
    double max_fixed_bc_err = 0.0;
    double max_yield_violation = 0.0;
    double min_delta_gamma = 0.0;
    double max_kt_complementarity = 0.0;
    double max_constitutive_err = 0.0;
    double max_plastic_incomp_err = 0.0;
    double max_von_mises_MPa = 0.0;
    double max_eq_plastic_strain = 0.0;
    double max_disp_mm = 0.0;
    int n_plastic_gps = 0;
    int n_total_gps = 0;
    double plastic_radius_fem_mm = 0.0;
    double plastic_radius_exact_mm = 0.0;
    double plastic_radius_rel_err = 0.0;
    bool all_finite = false;
    bool passed = false;
};

[[nodiscard]] inline J2Plasticity2DVerification verify_j2_plasticity_2d(
    const J2Plasticity2DProblem& prob,
    const std::vector<double>& u,
    const std::vector<J2GaussState>& gp_states) {
    J2Plasticity2DVerification res;
    const int ndof = prob.ndof();
    const std::size_t n_gps = static_cast<std::size_t>(prob.n_elems) * 4;
    res.n_total_gps = static_cast<int>(n_gps);

    if (prob.n_nodes < 4 || prob.n_elems < 1 ||
        prob.E <= 0.0 || prob.nu <= -0.99 || prob.nu >= 0.499 ||
        prob.sigma_y0 <= 0.0 || prob.H < 0.0 || prob.thickness <= 0.0 ||
        static_cast<int>(u.size()) != ndof ||
        static_cast<int>(prob.f_ext.size()) != ndof ||
        gp_states.size() != n_gps) {
        res.all_finite = false;
        res.passed = false;
        return res;
    }

    for (double v : u) {
        if (!std::isfinite(v)) {
            res.all_finite = false;
            res.passed = false;
            return res;
        }
        res.max_disp_mm = std::max(res.max_disp_mm, std::abs(v));
    }
    for (const auto& gs : gp_states) {
        for (int c = 0; c < 4; ++c) {
            if (!std::isfinite(gs.stress[c]) || !std::isfinite(gs.ep[c])) {
                res.all_finite = false;
                res.passed = false;
                return res;
            }
        }
        if (!std::isfinite(gs.eq_plastic_strain) || !std::isfinite(gs.delta_gamma)) {
            res.all_finite = false;
            res.passed = false;
            return res;
        }
    }
    res.all_finite = true;

    // 1. Check Dirichlet BCs
    std::vector<uint8_t> is_fixed(static_cast<std::size_t>(ndof), 0);
    for (const auto& bc : prob.fixed_dofs) {
        if (bc.first < 0 || bc.first >= ndof) {
            res.passed = false;
            return res;
        }
        is_fixed[static_cast<std::size_t>(bc.first)] = 1;
        res.max_fixed_bc_err = std::max(
            res.max_fixed_bc_err,
            std::abs(u[static_cast<std::size_t>(bc.first)] - bc.second));
    }

    // 2. Independently verify Gauss-point constitutive law, KT admissibility, and assemble f_int
    std::vector<double> f_int(static_cast<std::size_t>(ndof), 0.0);
    const double lam = prob.lambda();
    const double mu = prob.mu();
    res.min_delta_gamma = std::numeric_limits<double>::infinity();
    double plastic_area = 0.0;

    for (int e = 0; e < prob.n_elems; ++e) {
        const auto& en = prob.elem_nodes[static_cast<std::size_t>(e)];
        double ex[4], ey[4], ue[8];
        for (int a = 0; a < 4; ++a) {
            ex[a] = prob.node_x[static_cast<std::size_t>(en[a])];
            ey[a] = prob.node_y[static_cast<std::size_t>(en[a])];
            ue[2 * a + 0] = u[static_cast<std::size_t>(2 * en[a] + 0)];
            ue[2 * a + 1] = u[static_cast<std::size_t>(2 * en[a] + 1)];
        }
        const Q4BBarData bb = compute_q4_bbar(ex, ey, prob.thickness);
        if (!bb.valid) {
            res.passed = false;
            return res;
        }

        double fe[8] = {};
        for (int g = 0; g < 4; ++g) {
            const auto& gs = gp_states[static_cast<std::size_t>(e) * 4 + static_cast<std::size_t>(g)];

            // Total strain eps = Bbar * ue (plane strain: eps_zz = 0)
            double eps[3] = {0.0, 0.0, 0.0};
            for (int c = 0; c < 3; ++c) {
                double s = 0.0;
                for (int d = 0; d < 8; ++d) {
                    s += bb.Bbar[g][c][d] * ue[d];
                }
                eps[c] = s;
            }

            // Elastic strain = total strain - plastic strain
            const double ee_xx = eps[0] - gs.ep[0];
            const double ee_yy = eps[1] - gs.ep[1];
            const double ee_zz = 0.0    - gs.ep[2];
            const double ge_xy = eps[2] - gs.ep[3];
            const double tr_ee = ee_xx + ee_yy + ee_zz;

            const double s_ref[4] = {
                lam * tr_ee + 2.0 * mu * ee_xx,
                lam * tr_ee + 2.0 * mu * ee_yy,
                lam * tr_ee + 2.0 * mu * ee_zz,
                mu * ge_xy
            };
            const double s_scale = std::max(prob.sigma_y0, 1.0);
            for (int c = 0; c < 4; ++c) {
                res.max_constitutive_err = std::max(
                    res.max_constitutive_err,
                    std::abs(gs.stress[c] - s_ref[c]) / s_scale);
            }
            // Plastic incompressibility: tr(eps^p) = 0
            res.max_plastic_incomp_err = std::max(
                res.max_plastic_incomp_err,
                std::abs(gs.ep[0] + gs.ep[1] + gs.ep[2]));

            // Kuhn-Tucker yield-surface admissibility
            const double q = von_mises_stress_4(gs.stress);
            const double sigma_y = prob.sigma_y0 + prob.H * gs.eq_plastic_strain;
            const double f_val = q - sigma_y;

            res.max_yield_violation = std::max(res.max_yield_violation, std::max(0.0, f_val));
            res.min_delta_gamma = std::min(res.min_delta_gamma, gs.delta_gamma);
            res.max_kt_complementarity = std::max(
                res.max_kt_complementarity,
                std::abs(gs.delta_gamma * f_val));

            res.max_von_mises_MPa = std::max(res.max_von_mises_MPa, q);
            res.max_eq_plastic_strain = std::max(res.max_eq_plastic_strain, gs.eq_plastic_strain);
            if (gs.eq_plastic_strain > 1.0e-12) {
                ++res.n_plastic_gps;
                plastic_area += bb.wJ[g] / prob.thickness;
            }

            // Internal force contribution: Bbar^T * (sxx, syy, txy) * wJ
            const double s2d[3] = {gs.stress[0], gs.stress[1], gs.stress[3]};
            for (int d = 0; d < 8; ++d) {
                fe[d] += bb.wJ[g] * (
                    bb.Bbar[g][0][d] * s2d[0] +
                    bb.Bbar[g][1][d] * s2d[1] +
                    bb.Bbar[g][2][d] * s2d[2]);
            }
        }

        for (int a = 0; a < 4; ++a) {
            f_int[static_cast<std::size_t>(2 * en[a] + 0)] += fe[2 * a + 0];
            f_int[static_cast<std::size_t>(2 * en[a] + 1)] += fe[2 * a + 1];
        }
    }

    // 3. Global equilibrium residual on free DOFs
    double f_ext_inf = 0.0;
    for (int d = 0; d < ndof; ++d) {
        if (!is_fixed[static_cast<std::size_t>(d)]) {
            f_ext_inf = std::max(f_ext_inf, std::abs(prob.f_ext[static_cast<std::size_t>(d)]));
            const double r = std::abs(f_int[static_cast<std::size_t>(d)] - prob.f_ext[static_cast<std::size_t>(d)]);
            res.equilibrium_res_inf = std::max(res.equilibrium_res_inf, r);
        }
    }
    res.equilibrium_rel_res_inf = res.equilibrium_res_inf / std::max(1.0, f_ext_inf);

    // 4. Optional analytical Lame-Hill plastic-radius check
    bool lame_ok = true;
    if (prob.is_lame_hill_cylinder && prob.H <= 1.0e-6 * prob.E) {
        const double py = lame_hill_first_yield_pressure(prob.r_inner, prob.r_outer, prob.sigma_y0);
        const double plim = lame_hill_limit_pressure(prob.r_inner, prob.r_outer, prob.sigma_y0);
        res.plastic_radius_exact_mm = lame_hill_plastic_radius(
            prob.r_inner, prob.r_outer, prob.sigma_y0, prob.internal_pressure);
        res.plastic_radius_fem_mm = std::sqrt(
            prob.r_inner * prob.r_inner + (4.0 / kV11Pi) * plastic_area);
        res.plastic_radius_rel_err =
            std::abs(res.plastic_radius_fem_mm - res.plastic_radius_exact_mm) /
            std::max(1.0e-12, res.plastic_radius_exact_mm);
        if (prob.internal_pressure > py * 1.05 && prob.internal_pressure < plim * 0.98) {
            lame_ok = (res.plastic_radius_rel_err < 0.03);
        }
    }

    res.passed =
        res.all_finite &&
        (res.max_fixed_bc_err < 1.0e-12) &&
        (res.max_yield_violation <= 1.0e-11) &&
        (res.min_delta_gamma >= 0.0) &&
        (res.max_kt_complementarity < 1.0e-11) &&
        (res.max_constitutive_err < 1.0e-10) &&
        (res.max_plastic_incomp_err < 1.0e-12) &&
        (res.equilibrium_res_inf < 1.0e-10) &&
        lame_ok;
    return res;
}

// ============================================================================
// 2. 2D Coupled Electro-Thermal Joule-Heating PDE Oracle (v26)
//    Governing nonlinear steady-state PDEs on active cells in [0, Lx] x [0, Ly]:
//      (1) Current continuity:  div( sigma(T) * grad(V) ) = 0
//      (2) Thermal diffusion:   -div( k * grad(T) ) = sigma(T) * |grad(V)|^2
//      where sigma(T) = sigma0 / (1 + alpha_T * (T - T0)).
//    Cell-centered FVM with harmonic-mean face conductivity and exact discrete
//    face-consistent Joule dissipation P_P = sum_{int f} 0.5*G_f*(V_P-V_N)^2
//                                          + sum_{bdy f} G_f*(V_P-V_bdy)^2.
//    Verification contracts:
//      - Discrete current-continuity residual < 1e-11
//      - Discrete heat-balance residual < 1e-10
//      - Exact global energy conservation |P_Joule - Q_out| / P_Joule < 1e-10
//      - Exact electrical-thermal power identity |P_Joule - I*V| / P_Joule < 1e-10
//      - Exact 1D Kohlrausch analytical busbar dT_max agreement < 1%
//      - Scalar vs AVX2+OpenMP equivalence < 1e-12
// ============================================================================

struct JouleElectroThermal2DProblem {
    int nx = 128;
    int ny = 64;
    double Lx = 0.20;          // m (200 mm copper busbar)
    double Ly = 0.04;          // m (40 mm width)
    double thickness = 0.002;  // m (2 mm thickness -> 80 mm^2 cross-section)
    double sigma0 = 5.8e7;     // S/m (copper at T0)
    double alpha_T = 0.00393;  // 1/K (copper resistivity temperature coeff)
    double k_thermal = 390.0;  // W/(m*K) (copper thermal conductivity)
    double T0 = 25.0;          // deg C (cooled end terminals)
    double V_applied = 0.05;   // V (left terminal; right terminal = 0 V)
    bool is_uniform_1d = false;
    std::vector<uint8_t> active; // size nx * ny (1 = copper, 0 = cutout/air)

    [[nodiscard]] inline double hx() const noexcept { return Lx / static_cast<double>(nx); }
    [[nodiscard]] inline double hy() const noexcept { return Ly / static_cast<double>(ny); }
    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }
    [[nodiscard]] inline std::size_t n_cells() const noexcept {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    }
    [[nodiscard]] inline double sigma_of_T(double T) const noexcept {
        return sigma0 / (1.0 + alpha_T * (T - T0));
    }
};

// Exact nonlinear 1D Kohlrausch analytical temperature rise for sigma(T) = sigma0 / (1 + alpha_T*(T - T0))
[[nodiscard]] inline double exact_kohlrausch_dT_max(
    double V_applied,
    double sigma0,
    double alpha_T,
    double k_thermal) noexcept {
    if (V_applied <= 0.0 || sigma0 <= 0.0 || k_thermal <= 0.0) return 0.0;
    if (alpha_T <= 1.0e-15) {
        return sigma0 * V_applied * V_applied / (8.0 * k_thermal);
    }
    return (std::sqrt(1.0 + alpha_T * sigma0 * V_applied * V_applied / (4.0 * k_thermal)) - 1.0) /
           alpha_T;
}

[[nodiscard]] inline JouleElectroThermal2DProblem make_uniform_busbar_2d(
    int nx = 128,
    int ny = 32,
    double Lx = 0.20,
    double Ly = 0.04,
    double thickness = 0.002,
    double V_applied = 0.046,
    double sigma0 = 5.8e7,
    double alpha_T = 0.00393,
    double k_thermal = 390.0,
    double T0 = 25.0) {
    JouleElectroThermal2DProblem p;
    p.nx = nx;
    p.ny = ny;
    p.Lx = Lx;
    p.Ly = Ly;
    p.thickness = thickness;
    p.sigma0 = sigma0;
    p.alpha_T = alpha_T;
    p.k_thermal = k_thermal;
    p.T0 = T0;
    p.V_applied = V_applied;
    p.is_uniform_1d = true;
    p.active.assign(p.n_cells(), 1);
    return p;
}

[[nodiscard]] inline JouleElectroThermal2DProblem make_constricted_busbar_2d(
    int nx = 160,
    int ny = 64,
    double Lx = 0.20,
    double Ly = 0.04,
    double thickness = 0.002,
    double V_applied = 0.062,
    double neck_x0_frac = 0.35,
    double neck_x1_frac = 0.65,
    double neck_width_frac = 0.50,
    double sigma0 = 5.8e7,
    double alpha_T = 0.00393,
    double k_thermal = 390.0,
    double T0 = 25.0) {
    JouleElectroThermal2DProblem p;
    p.nx = nx;
    p.ny = ny;
    p.Lx = Lx;
    p.Ly = Ly;
    p.thickness = thickness;
    p.sigma0 = sigma0;
    p.alpha_T = alpha_T;
    p.k_thermal = k_thermal;
    p.T0 = T0;
    p.V_applied = V_applied;
    p.is_uniform_1d = false;
    p.active.assign(p.n_cells(), 1);

    const double y_margin = 0.5 * (1.0 - neck_width_frac);
    for (int j = 0; j < ny; ++j) {
        const double y_frac = (static_cast<double>(j) + 0.5) / static_cast<double>(ny);
        const bool outside_neck_y = (y_frac < y_margin) || (y_frac > 1.0 - y_margin);
        for (int i = 0; i < nx; ++i) {
            const double x_frac = (static_cast<double>(i) + 0.5) / static_cast<double>(nx);
            if (outside_neck_y && x_frac >= neck_x0_frac && x_frac <= neck_x1_frac) {
                p.active[p.idx(i, j)] = 0;
            }
        }
    }
    return p;
}

struct JouleElectroThermal2DVerification {
    double current_res_inf = 0.0;
    double heat_res_inf = 0.0;
    double current_in_A = 0.0;
    double current_out_A = 0.0;
    double current_balance_rel_err = 0.0;
    double P_joule_W = 0.0;
    double P_elec_W = 0.0;
    double Q_out_W = 0.0;
    double energy_conservation_rel_err = 0.0;
    double elec_thermal_power_rel_err = 0.0;
    double T_min_C = 0.0;
    double T_max_C = 0.0;
    double dT_max_K = 0.0;
    double dT_exact_K = 0.0;
    double analytical_dT_rel_err = 0.0;
    double scalar_vs_avx2_diff = 0.0;
    bool all_finite = false;
    bool passed = false;
};

[[nodiscard]] inline JouleElectroThermal2DVerification verify_joule_electrothermal_2d(
    const JouleElectroThermal2DProblem& prob,
    const std::vector<double>& V,
    const std::vector<double>& T,
    double scalar_vs_avx2_diff = 0.0) {
    JouleElectroThermal2DVerification res;
    res.scalar_vs_avx2_diff = scalar_vs_avx2_diff;
    const std::size_t N = prob.n_cells();

    if (prob.nx < 8 || prob.ny < 4 || prob.Lx <= 0.0 || prob.Ly <= 0.0 ||
        prob.thickness <= 0.0 || prob.sigma0 <= 0.0 || prob.alpha_T < 0.0 ||
        prob.k_thermal <= 0.0 || prob.V_applied <= 0.0 ||
        !std::isfinite(prob.V_applied) || !std::isfinite(scalar_vs_avx2_diff) ||
        prob.active.size() != N || V.size() != N || T.size() != N) {
        res.all_finite = false;
        res.passed = false;
        return res;
    }

    std::vector<double> sig(N, 0.0);
    double T_min = std::numeric_limits<double>::infinity();
    double T_max = -std::numeric_limits<double>::infinity();
    int n_active = 0;
    for (std::size_t k = 0; k < N; ++k) {
        if (!std::isfinite(V[k]) || !std::isfinite(T[k])) {
            res.all_finite = false;
            res.passed = false;
            return res;
        }
        if (prob.active[k]) {
            ++n_active;
            const double denom = 1.0 + prob.alpha_T * (T[k] - prob.T0);
            if (!(denom > 0.0)) {
                res.all_finite = false;
                res.passed = false;
                return res;
            }
            sig[k] = prob.sigma0 / denom;
            T_min = std::min(T_min, T[k]);
            T_max = std::max(T_max, T[k]);
        }
    }
    if (n_active == 0) {
        res.passed = false;
        return res;
    }
    res.all_finite = true;
    res.T_min_C = T_min;
    res.T_max_C = T_max;
    res.dT_max_K = T_max - prob.T0;

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double hx = prob.hx();
    const double hy = prob.hy();
    const double ax = hy / hx;
    const double ay = hx / hy;
    const double k_th = prob.k_thermal;

    auto harmonic = [](double a, double b) noexcept {
        return (2.0 * a * b) / (a + b);
    };

    double max_curr_res_norm = 0.0;
    double max_heat_res_raw = 0.0;
    double max_P_cell = 0.0;
    double max_K_diag = 0.0;
    double I_in_per_t = 0.0;
    double I_out_per_t = 0.0;
    double P_joule_per_t = 0.0;
    double Q_out_per_t = 0.0;

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            if (!prob.active[id]) continue;

            const double Vp = V[id];
            const double Tp = T[id];
            const double sp = sig[id];

            double cur_sum = 0.0;
            double g_diag = 0.0;
            double P_cell = 0.0;
            double heat_sum = 0.0;
            double k_diag = 0.0;

            // West face
            if (i == 0) {
                const double Gw = 2.0 * sp * ax;
                const double Kw = 2.0 * k_th * ax;
                const double dV = Vp - prob.V_applied;
                const double dT = Tp - prob.T0;
                cur_sum += Gw * dV;
                g_diag += Gw;
                P_cell += Gw * dV * dV;
                I_in_per_t += Gw * (prob.V_applied - Vp);
                heat_sum += Kw * dT;
                k_diag += Kw;
                Q_out_per_t += Kw * dT;
            } else {
                const std::size_t iw = prob.idx(i - 1, j);
                if (prob.active[iw]) {
                    const double Gw = harmonic(sp, sig[iw]) * ax;
                    const double Kw = k_th * ax;
                    const double dV = Vp - V[iw];
                    cur_sum += Gw * dV;
                    g_diag += Gw;
                    P_cell += 0.5 * Gw * dV * dV;
                    heat_sum += Kw * (Tp - T[iw]);
                    k_diag += Kw;
                }
            }

            // East face
            if (i == nx - 1) {
                const double Ge = 2.0 * sp * ax;
                const double Ke = 2.0 * k_th * ax;
                const double dV = Vp - 0.0;
                const double dT = Tp - prob.T0;
                cur_sum += Ge * dV;
                g_diag += Ge;
                P_cell += Ge * dV * dV;
                I_out_per_t += Ge * (Vp - 0.0);
                heat_sum += Ke * dT;
                k_diag += Ke;
                Q_out_per_t += Ke * dT;
            } else {
                const std::size_t ie = prob.idx(i + 1, j);
                if (prob.active[ie]) {
                    const double Ge = harmonic(sp, sig[ie]) * ax;
                    const double Ke = k_th * ax;
                    const double dV = Vp - V[ie];
                    cur_sum += Ge * dV;
                    g_diag += Ge;
                    P_cell += 0.5 * Ge * dV * dV;
                    heat_sum += Ke * (Tp - T[ie]);
                    k_diag += Ke;
                }
            }

            // South face
            if (j > 0) {
                const std::size_t is = prob.idx(i, j - 1);
                if (prob.active[is]) {
                    const double Gs = harmonic(sp, sig[is]) * ay;
                    const double Ks = k_th * ay;
                    const double dV = Vp - V[is];
                    cur_sum += Gs * dV;
                    g_diag += Gs;
                    P_cell += 0.5 * Gs * dV * dV;
                    heat_sum += Ks * (Tp - T[is]);
                    k_diag += Ks;
                }
            }

            // North face
            if (j < ny - 1) {
                const std::size_t in_id = prob.idx(i, j + 1);
                if (prob.active[in_id]) {
                    const double Gn = harmonic(sp, sig[in_id]) * ay;
                    const double Kn = k_th * ay;
                    const double dV = Vp - V[in_id];
                    cur_sum += Gn * dV;
                    g_diag += Gn;
                    P_cell += 0.5 * Gn * dV * dV;
                    heat_sum += Kn * (Tp - T[in_id]);
                    k_diag += Kn;
                }
            }

            const double cur_norm = std::abs(cur_sum) / std::max(1.0e-30, g_diag * prob.V_applied);
            max_curr_res_norm = std::max(max_curr_res_norm, cur_norm);
            max_heat_res_raw = std::max(max_heat_res_raw, std::abs(heat_sum - P_cell));
            max_P_cell = std::max(max_P_cell, P_cell);
            max_K_diag = std::max(max_K_diag, k_diag);
            P_joule_per_t += P_cell;
        }
    }

    const double heat_scale = std::max(max_P_cell, max_K_diag * std::max(1.0, res.dT_max_K));
    res.current_res_inf = max_curr_res_norm;
    res.heat_res_inf = max_heat_res_raw / std::max(1.0e-30, heat_scale);
    res.current_in_A = prob.thickness * I_in_per_t;
    res.current_out_A = prob.thickness * I_out_per_t;
    res.current_balance_rel_err =
        std::abs(res.current_in_A - res.current_out_A) / std::max(1.0e-30, std::abs(res.current_in_A));
    res.P_joule_W = prob.thickness * P_joule_per_t;
    res.P_elec_W = res.current_in_A * prob.V_applied;
    res.Q_out_W = prob.thickness * Q_out_per_t;
    res.energy_conservation_rel_err =
        std::abs(res.P_joule_W - res.Q_out_W) / std::max(1.0e-30, res.P_joule_W);
    res.elec_thermal_power_rel_err =
        std::abs(res.P_joule_W - res.P_elec_W) / std::max(1.0e-30, res.P_joule_W);

    bool analytical_ok = true;
    if (prob.is_uniform_1d) {
        res.dT_exact_K = exact_kohlrausch_dT_max(
            prob.V_applied, prob.sigma0, prob.alpha_T, prob.k_thermal);
        res.analytical_dT_rel_err =
            std::abs(res.dT_max_K - res.dT_exact_K) / std::max(1.0e-30, res.dT_exact_K);
        analytical_ok = (res.analytical_dT_rel_err < 0.01);
    }

    res.passed =
        res.all_finite &&
        (res.current_res_inf < 1.0e-11) &&
        (res.heat_res_inf < 1.0e-10) &&
        (res.current_balance_rel_err < 1.0e-10) &&
        (res.energy_conservation_rel_err < 1.0e-10) &&
        (res.elec_thermal_power_rel_err < 1.0e-10) &&
        (res.T_min_C >= prob.T0 - 1.0e-9) &&
        (res.P_joule_W > 0.0) &&
        (res.scalar_vs_avx2_diff < 1.0e-12) &&
        analytical_ok;
    return res;
}

} // namespace northstar::oracle
