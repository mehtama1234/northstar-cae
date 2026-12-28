#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// 1. 2D Steady Heat Conduction / Liquid-Cooled AI GPU Cold-Plate PDE Oracle
//    PDE: -div(k(x,y) * t * grad T) + h_conv(x,y) * (T - T_coolant) = q_gpu(x,y)
//    Discretization: Vertex-centered conservative FVM on [0, Lx] x [0, Ly]
//    Outer boundaries: Homogeneous Neumann (insulated, dT/dn = 0)
// ============================================================================

struct ThermalProblem {
    int nx = 0;
    int ny = 0;
    double Lx = 0.12;        // meters (120 mm cold plate)
    double Ly = 0.12;        // meters (120 mm cold plate)
    double thickness = 0.004; // meters (4 mm copper/substrate plate)
    double T_coolant = 25.0; // deg C

    std::vector<double> k;      // W/(m*K), size nx*ny
    std::vector<double> h_conv; // W/(m^2*K), size nx*ny
    std::vector<double> q_gpu;  // W/m^2, size nx*ny

    [[nodiscard]] inline std::size_t idx(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double dx() const noexcept { return Lx / static_cast<double>(nx - 1); }
    [[nodiscard]] inline double dy() const noexcept { return Ly / static_cast<double>(ny - 1); }

    [[nodiscard]] inline double wx(int i) const noexcept {
        return (i == 0 || i == nx - 1) ? 0.5 : 1.0;
    }

    [[nodiscard]] inline double wy(int j) const noexcept {
        return (j == 0 || j == ny - 1) ? 0.5 : 1.0;
    }

    [[nodiscard]] inline double dA(int i, int j) const noexcept {
        return wx(i) * wy(j) * dx() * dy();
    }
};

struct ThermalVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double q_in_watts = 0.0;
    double q_out_watts = 0.0;
    double energy_balance_rel_err = std::numeric_limits<double>::infinity();
    double T_max = 0.0;
    double T_min = 0.0;
    double T_avg = 0.0;
    double thermal_compliance = 0.0;
};

// Harmonic mean face conductivity (exact for 1D series conduction, strictly symmetric)
[[nodiscard]] inline double harmonic_k(double k1, double k2) noexcept {
    const double denom = k1 + k2;
    return (denom > 0.0) ? (2.0 * k1 * k2 / denom) : 0.0;
}

// Compute exact discrete residual r = A*T - b and verify all physics conservation laws
[[nodiscard]] inline ThermalVerificationResult verify_thermal_pde(
    const ThermalProblem& prob,
    const std::vector<double>& T,
    double residual_tol = 1e-12,
    double energy_tol = 1e-11) {
    ThermalVerificationResult res{};
    if (prob.nx < 3 || prob.ny < 3) {
        return res;
    }
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    if (T.size() != n || prob.k.size() != n || prob.h_conv.size() != n || prob.q_gpu.size() != n) {
        return res;
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double t = prob.thickness;

    double max_res = 0.0;
    double q_in = 0.0;
    double q_out = 0.0;
    double area_total = 0.0;
    double t_weighted_sum = 0.0;
    double t_max = -std::numeric_limits<double>::infinity();
    double t_min = std::numeric_limits<double>::infinity();
    double compliance = 0.0;

    for (int j = 0; j < prob.ny; ++j) {
        const double wy = prob.wy(j);
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double Ti = T[id];
            if (!std::isfinite(Ti) || !std::isfinite(prob.k[id]) || prob.k[id] <= 0.0 ||
                !std::isfinite(prob.h_conv[id]) || prob.h_conv[id] < 0.0 ||
                !std::isfinite(prob.q_gpu[id])) {
                return res;
            }

            const double wx = prob.wx(i);
            const double dA = wx * wy * dx * dy;
            const double ki = prob.k[id];

            double aP = prob.h_conv[id] * dA;
            double nb_sum = 0.0;

            if (i > 0) {
                const std::size_t nb = prob.idx(i - 1, j);
                const double G = harmonic_k(ki, prob.k[nb]) * t * (wy * dy) / dx;
                aP += G;
                nb_sum += G * T[nb];
            }
            if (i + 1 < prob.nx) {
                const std::size_t nb = prob.idx(i + 1, j);
                const double G = harmonic_k(ki, prob.k[nb]) * t * (wy * dy) / dx;
                aP += G;
                nb_sum += G * T[nb];
            }
            if (j > 0) {
                const std::size_t nb = prob.idx(i, j - 1);
                const double G = harmonic_k(ki, prob.k[nb]) * t * (wx * dx) / dy;
                aP += G;
                nb_sum += G * T[nb];
            }
            if (j + 1 < prob.ny) {
                const std::size_t nb = prob.idx(i, j + 1);
                const double G = harmonic_k(ki, prob.k[nb]) * t * (wx * dx) / dy;
                aP += G;
                nb_sum += G * T[nb];
            }

            const double rhs = prob.q_gpu[id] * dA + prob.h_conv[id] * dA * prob.T_coolant;
            const double r = (aP * Ti - nb_sum) - rhs;
            max_res = std::max(max_res, std::abs(r));

            const double theta = Ti - prob.T_coolant;
            const double q_node_in = prob.q_gpu[id] * dA;
            const double q_node_out = prob.h_conv[id] * dA * theta;

            q_in += q_node_in;
            q_out += q_node_out;
            compliance += q_node_in * theta;
            area_total += dA;
            t_weighted_sum += Ti * dA;
            t_max = std::max(t_max, Ti);
            t_min = std::min(t_min, Ti);
        }
    }

    const double q_denom = std::max(std::abs(q_in), 1e-30);
    const double eb_err = std::abs(q_in - q_out) / q_denom;

    res.residual_inf = max_res;
    res.q_in_watts = q_in;
    res.q_out_watts = q_out;
    res.energy_balance_rel_err = eb_err;
    res.T_max = t_max;
    res.T_min = t_min;
    res.T_avg = (area_total > 0.0) ? (t_weighted_sum / area_total) : 0.0;
    res.thermal_compliance = compliance;
    res.passed = std::isfinite(max_res) && std::isfinite(eb_err) &&
                 (max_res < residual_tol) && (eb_err < energy_tol);
    return res;
}

// Build canonical 1000 W multi-chiplet AI GPU cold-plate benchmark problem
[[nodiscard]] inline ThermalProblem make_ai_gpu_coldplate(int nx, int ny) {
    ThermalProblem prob{};
    prob.nx = nx;
    prob.ny = ny;
    prob.Lx = 0.12;
    prob.Ly = 0.12;
    prob.thickness = 0.004;
    prob.T_coolant = 25.0;

    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    prob.k.assign(n, 45.0);
    prob.h_conv.assign(n, 2200.0);
    prob.q_gpu.assign(n, 0.0);

    const double dx = prob.dx();
    const double dy = prob.dy();

    double raw_power = 0.0;
    for (int j = 0; j < ny; ++j) {
        const double y = static_cast<double>(j) * dy / prob.Ly; // [0, 1]
        for (int i = 0; i < nx; ++i) {
            const double x = static_cast<double>(i) * dx / prob.Lx; // [0, 1]
            const std::size_t id = prob.idx(i, j);

            // Heterogeneous copper heat-spreader channels over substrate
            const bool in_core = (x >= 0.25 && x <= 0.75 && y >= 0.25 && y <= 0.75);
            const bool in_bus_x = (std::abs(y - 0.5) <= 0.08);
            const bool in_bus_y = (std::abs(x - 0.5) <= 0.08);
            prob.k[id] = (in_core || in_bus_x || in_bus_y) ? 390.0 : 45.0;

            // Microchannel liquid convection (higher flow under core + parallel channels)
            const double fin_mod = 0.5 * (1.0 + std::cos(2.0 * 3.14159265358979323846 * 4.0 * x));
            prob.h_conv[id] = (in_core ? 3400.0 : 2000.0) + 600.0 * fin_mod;

            // Multi-chiplet heat map: 2 compute dies (high flux) + 4 HBM stacks (medium flux)
            double q = 0.0;
            // Compute Die 0 & Compute Die 1
            if (x >= 0.30 && x <= 0.48 && y >= 0.34 && y <= 0.66) q += 1.0;
            if (x >= 0.52 && x <= 0.70 && y >= 0.34 && y <= 0.66) q += 1.0;
            // 4 HBM3E stacks flanking left & right
            if (x >= 0.16 && x <= 0.26 && y >= 0.26 && y <= 0.46) q += 0.35;
            if (x >= 0.16 && x <= 0.26 && y >= 0.54 && y <= 0.74) q += 0.35;
            if (x >= 0.74 && x <= 0.84 && y >= 0.26 && y <= 0.46) q += 0.35;
            if (x >= 0.74 && x <= 0.84 && y >= 0.54 && y <= 0.74) q += 0.35;

            prob.q_gpu[id] = q;
            raw_power += q * prob.dA(i, j);
        }
    }

    // Scale heat flux so exact discrete total power is 1000.0 W
    if (raw_power > 0.0) {
        const double scale = 1000.0 / raw_power;
        for (double& q : prob.q_gpu) {
            q *= scale;
        }
    }
    return prob;
}

// ============================================================================
// 2. 2D Plane-Stress Linear Elasticity Q4 FEM Oracle (Structured Mesh)
// ============================================================================

struct ElasticityProblem {
    int nelx = 0;
    int nely = 0;
    double E0 = 1.0;
    double Emin = 1e-9;
    double nu = 0.3;
    double penal = 3.0;
    double vol_frac = 0.5;

    std::vector<double> f;         // external force vector, size ndof
    std::vector<uint8_t> fixed_dof; // 1 = fixed (u=0), 0 = free, size ndof

    [[nodiscard]] inline int nnx() const noexcept { return nelx + 1; }
    [[nodiscard]] inline int nny() const noexcept { return nely + 1; }
    [[nodiscard]] inline int nelem() const noexcept { return nelx * nely; }
    [[nodiscard]] inline int ndof() const noexcept { return 2 * nnx() * nny(); }

    [[nodiscard]] inline int node_id(int ix, int iy) const noexcept {
        return iy * nnx() + ix;
    }

    [[nodiscard]] inline int elem_id(int ex, int ey) const noexcept {
        return ey * nelx + ex;
    }

    [[nodiscard]] inline std::array<int, 8> elem_dofs(int ex, int ey) const noexcept {
        const int n0 = node_id(ex, ey);
        const int n1 = node_id(ex + 1, ey);
        const int n2 = node_id(ex + 1, ey + 1);
        const int n3 = node_id(ex, ey + 1);
        return {2 * n0, 2 * n0 + 1, 2 * n1, 2 * n1 + 1, 2 * n2, 2 * n2 + 1, 2 * n3, 2 * n3 + 1};
    }
};

struct ElasticityVerificationResult {
    bool passed = false;
    double residual_inf = std::numeric_limits<double>::infinity();
    double fixed_dof_err = std::numeric_limits<double>::infinity();
    double compliance = 0.0;
    double energy_consistency_rel_err = std::numeric_limits<double>::infinity();
    double max_von_mises = 0.0;
    double volume_fraction = 0.0;
    bool volume_ok = false;
};

// Exact plane-stress D matrix for unit Young's modulus E = 1.0
[[nodiscard]] inline std::array<std::array<double, 3>, 3> plane_stress_D_unit(double nu) noexcept {
    const double c = 1.0 / (1.0 - nu * nu);
    return {{
        {c, c * nu, 0.0},
        {c * nu, c, 0.0},
        {0.0, 0.0, c * 0.5 * (1.0 - nu)},
    }};
}

// Q4 strain-displacement matrix B(xi, eta) on unit square element [0,1]x[0,1] (J = 0.5 * I)
[[nodiscard]] inline std::array<std::array<double, 8>, 3> q4_B_matrix(double xi, double eta) noexcept {
    // Shape functions on [-1, 1]^2:
    // N0 = 0.25*(1-xi)*(1-eta), N1 = 0.25*(1+xi)*(1-eta),
    // N2 = 0.25*(1+xi)*(1+eta), N3 = 0.25*(1-xi)*(1+eta)
    // dN/dx = 2 * dN/dxi, dN/dy = 2 * dN/deta (for unit square dx=dy=1)
    const std::array<double, 4> dNdx = {
        -0.5 * (1.0 - eta),
         0.5 * (1.0 - eta),
         0.5 * (1.0 + eta),
        -0.5 * (1.0 + eta),
    };
    const std::array<double, 4> dNdy = {
        -0.5 * (1.0 - xi),
        -0.5 * (1.0 + xi),
         0.5 * (1.0 + xi),
         0.5 * (1.0 - xi),
    };

    std::array<std::array<double, 8>, 3> B{};
    for (int a = 0; a < 4; ++a) {
        B[0][2 * a] = dNdx[a];
        B[0][2 * a + 1] = 0.0;
        B[1][2 * a] = 0.0;
        B[1][2 * a + 1] = dNdy[a];
        B[2][2 * a] = dNdy[a];
        B[2][2 * a + 1] = dNdx[a];
    }
    return B;
}

// Exact 8x8 unit-modulus Q4 stiffness matrix via 2x2 Gauss quadrature
[[nodiscard]] inline std::array<std::array<double, 8>, 8> q4_unit_stiffness(double nu) noexcept {
    std::array<std::array<double, 8>, 8> KE{};
    const auto D = plane_stress_D_unit(nu);
    const double g = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> gp = {-g, g};
    const double detJ = 0.25; // unit square [0,1]^2 mapped from [-1,1]^2

    for (double xi : gp) {
        for (double eta : gp) {
            const auto B = q4_B_matrix(xi, eta);
            // DB = D * B (3x8)
            std::array<std::array<double, 8>, 3> DB{};
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 8; ++c) {
                    double s = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        s += D[r][k] * B[k][c];
                    }
                    DB[r][c] = s;
                }
            }
            // KE += detJ * B^T * DB
            for (int i = 0; i < 8; ++i) {
                for (int j = 0; j < 8; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        s += B[k][i] * DB[k][j];
                    }
                    KE[i][j] += detJ * s;
                }
            }
        }
    }
    return KE;
}

[[nodiscard]] inline ElasticityProblem make_mbb_beam(int nelx, int nely, double vol_frac = 0.5) {
    ElasticityProblem prob{};
    prob.nelx = nelx;
    prob.nely = nely;
    prob.E0 = 1.0;
    prob.Emin = 1e-9;
    prob.nu = 0.3;
    prob.penal = 3.0;
    prob.vol_frac = vol_frac;

    const int nd = prob.ndof();
    prob.f.assign(static_cast<std::size_t>(nd), 0.0);
    prob.fixed_dof.assign(static_cast<std::size_t>(nd), 0);

    // Symmetry BC on left edge (ix = 0): u_x = 0
    for (int iy = 0; iy <= nely; ++iy) {
        prob.fixed_dof[static_cast<std::size_t>(2 * prob.node_id(0, iy))] = 1;
    }
    // Roller support on bottom-right corner (ix = nelx, iy = 0): u_y = 0
    prob.fixed_dof[static_cast<std::size_t>(2 * prob.node_id(nelx, 0) + 1)] = 1;

    // Downward unit point load at top-left corner (ix = 0, iy = nely)
    prob.f[static_cast<std::size_t>(2 * prob.node_id(0, nely) + 1)] = -1.0;

    return prob;
}

[[nodiscard]] inline ElasticityVerificationResult verify_elasticity_fem(
    const ElasticityProblem& prob,
    const std::vector<double>& rho,
    const std::vector<double>& u,
    double residual_tol = 1e-10,
    double vol_tol = 1e-6) {
    ElasticityVerificationResult res{};
    if (prob.nelx < 1 || prob.nely < 1) {
        return res;
    }
    const std::size_t nelem = static_cast<std::size_t>(prob.nelem());
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    if (rho.size() != nelem || u.size() != ndof || prob.f.size() != ndof ||
        prob.fixed_dof.size() != ndof) {
        return res;
    }

    double fixed_err = 0.0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (!std::isfinite(u[i]) || !std::isfinite(prob.f[i])) {
            return res;
        }
        if (prob.fixed_dof[i] != 0) {
            fixed_err = std::max(fixed_err, std::abs(u[i]));
        }
    }

    double vol_sum = 0.0;
    bool rho_bounds_ok = true;
    for (std::size_t e = 0; e < nelem; ++e) {
        if (!std::isfinite(rho[e]) || rho[e] < -1e-12 || rho[e] > 1.0 + 1e-12) {
            rho_bounds_ok = false;
        }
        vol_sum += rho[e];
    }
    if (!rho_bounds_ok) {
        return res;
    }
    const double v_ratio = vol_sum / static_cast<double>(nelem);

    const auto KE = q4_unit_stiffness(prob.nu);
    const auto D = plane_stress_D_unit(prob.nu);
    const auto B0 = q4_B_matrix(0.0, 0.0);

    std::vector<double> Ku(ndof, 0.0);
    double uKu = 0.0;
    double max_vm = 0.0;

    for (int ey = 0; ey < prob.nely; ++ey) {
        for (int ex = 0; ex < prob.nelx; ++ex) {
            const int eid = prob.elem_id(ex, ey);
            const double re = rho[static_cast<std::size_t>(eid)];
            const double Ee = prob.Emin + (prob.E0 - prob.Emin) * std::pow(re, prob.penal);
            const auto dofs = prob.elem_dofs(ex, ey);

            std::array<double, 8> ue{};
            for (int a = 0; a < 8; ++a) {
                ue[a] = u[static_cast<std::size_t>(dofs[a])];
            }

            double ce = 0.0;
            for (int a = 0; a < 8; ++a) {
                double s = 0.0;
                for (int b = 0; b < 8; ++b) {
                    s += KE[a][b] * ue[b];
                }
                const double fe_a = Ee * s;
                Ku[static_cast<std::size_t>(dofs[a])] += fe_a;
                ce += ue[a] * fe_a;
            }
            uKu += ce;

            if (re >= 0.5) {
                std::array<double, 3> eps{};
                for (int r = 0; r < 3; ++r) {
                    double s = 0.0;
                    for (int c = 0; c < 8; ++c) {
                        s += B0[r][c] * ue[c];
                    }
                    eps[r] = s;
                }
                std::array<double, 3> sig{};
                for (int r = 0; r < 3; ++r) {
                    double s = 0.0;
                    for (int c = 0; c < 3; ++c) {
                        s += D[r][c] * eps[c];
                    }
                    sig[r] = Ee * s;
                }
                const double sx = sig[0];
                const double sy = sig[1];
                const double txy = sig[2];
                const double vm = std::sqrt(std::max(0.0, sx * sx - sx * sy + sy * sy + 3.0 * txy * txy));
                max_vm = std::max(max_vm, vm);
            }
        }
    }

    double res_inf = 0.0;
    double fTu = 0.0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (prob.fixed_dof[i] == 0) {
            res_inf = std::max(res_inf, std::abs(Ku[i] - prob.f[i]));
        }
        fTu += prob.f[i] * u[i];
    }

    const double ec_err = std::abs(fTu - uKu) / std::max(std::abs(fTu), 1e-30);
    const bool vol_ok = (v_ratio <= prob.vol_frac + vol_tol);

    res.residual_inf = res_inf;
    res.fixed_dof_err = fixed_err;
    res.compliance = fTu;
    res.energy_consistency_rel_err = ec_err;
    res.max_von_mises = max_vm;
    res.volume_fraction = v_ratio;
    res.volume_ok = vol_ok;
    res.passed = std::isfinite(res_inf) && (fixed_err < 1e-13) && (res_inf < residual_tol) &&
                 (ec_err < 1e-8) && vol_ok && (fTu > 0.0);
    return res;
}

// ============================================================================
// 3. Adjoint Sensitivity Finite-Difference Oracle
// ============================================================================

struct SensitivityVerificationResult {
    bool passed = false;
    std::size_t samples_checked = 0;
    double max_rel_err = std::numeric_limits<double>::infinity();
    double max_abs_err = std::numeric_limits<double>::infinity();
};

[[nodiscard]] inline SensitivityVerificationResult verify_adjoint_sensitivity_fd(
    const std::vector<double>& rho_base,
    const std::vector<double>& analytical_dJ_drho,
    const std::vector<std::size_t>& sample_indices,
    const std::function<double(const std::vector<double>&)>& eval_objective,
    double fd_eps = 1e-6,
    double rel_tol = 1e-5) {
    SensitivityVerificationResult res{};
    if (rho_base.size() != analytical_dJ_drho.size() || sample_indices.empty() || fd_eps <= 0.0) {
        return res;
    }

    double max_rel = 0.0;
    double max_abs = 0.0;
    std::vector<double> rho_pert = rho_base;

    for (std::size_t idx : sample_indices) {
        if (idx >= rho_base.size() || !std::isfinite(analytical_dJ_drho[idx])) {
            return res;
        }
        const double orig = rho_base[idx];
        const double h = std::min(fd_eps, std::min(orig * 0.25, (1.0 - orig) * 0.25 + 1e-9));
        // If orig is right at upper boundary 1.0, shift slightly inside or use valid central step
        double step = (h > 1e-9) ? h : fd_eps;
        double rho_p = orig + step;
        double rho_m = orig - step;
        if (rho_m <= 0.0) {
            return res;
        }

        rho_pert[idx] = rho_p;
        const double Jp = eval_objective(rho_pert);
        rho_pert[idx] = rho_m;
        const double Jm = eval_objective(rho_pert);
        rho_pert[idx] = orig;

        if (!std::isfinite(Jp) || !std::isfinite(Jm)) {
            return res;
        }

        const double fd = (Jp - Jm) / (rho_p - rho_m);
        const double ana = analytical_dJ_drho[idx];
        const double abs_err = std::abs(ana - fd);
        const double denom = std::max(std::abs(fd), 1e-12);
        const double rel_err = abs_err / denom;

        max_abs = std::max(max_abs, abs_err);
        max_rel = std::max(max_rel, rel_err);
        ++res.samples_checked;
    }

    res.max_abs_err = max_abs;
    res.max_rel_err = max_rel;
    res.passed = (res.samples_checked == sample_indices.size()) && std::isfinite(max_rel) &&
                 (max_rel < rel_tol);
    return res;
}

} // namespace northstar::oracle
