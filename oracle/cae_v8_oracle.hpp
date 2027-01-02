#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <tuple>
#include <vector>

namespace northstar::oracle {

// ============================================================================
// NorthStar-CAE v8.0.0 — Frozen Independent FP64 Physics Oracles (v19 & v20)
//   1. 3D Conjugate Heat Transfer (CHT) Pin-Fin Liquid-Cooled Cold-Plate (v19)
//   2. Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity (v20)
// ============================================================================

inline constexpr double kV8Pi = 3.141592653589793238462643383279502884;

[[nodiscard]] inline double v8_harmonic_k(double k1, double k2) noexcept {
    const double denom = k1 + k2;
    return (denom > 0.0) ? (2.0 * k1 * k2 / denom) : 0.0;
}

// ============================================================================
// 1. 3D Conjugate Heat Transfer (CHT) Cold-Plate Oracle (v19)
//    - 3D cell-centered FVM (nx x ny x nz, x-fastest indexing)
//    - Bottom silicon GPU die heat source (1,000 W) at z = 0
//    - Copper baseplate + optional 3D copper pin-fin array (k = 390 W/(m*K))
//    - Liquid coolant channels (k = 0.60 W/(m*K), rho = 997, cp = 4182)
//      with exact divergence-free streamwise velocity u_x(j,k), 1st-order
//      upwind advection, Danckwerts inlet at x = 0, harmonic-mean solid-fluid
//      conduction, adiabatic outer walls, zero-gradient outflow at x = Lx.
//    - Verifies:
//        (a) ||A T - b||_inf / ||b||_inf < 1e-10
//        (b) |Q_in - Q_out_coolant| / Q_in < 1e-10
//        (c) Physical monotonicity: T_in <= T(x,y,z) <= T_max
// ============================================================================

struct Cht3DProblem {
    int nx = 33;
    int ny = 33;
    int nz = 17;
    double Lx = 0.08;             // 80 mm flow length
    double Ly = 0.08;             // 80 mm spanwise width
    double Lz = 0.006;            // 6 mm total height
    double H_base = 0.002;        // 2 mm copper baseplate
    double H_fin = 0.003;         // 3 mm 3D copper pin-fin height
    double T_in = 25.0;           // Inlet coolant temperature (deg C)
    double rho_fluid = 997.0;     // Water density (kg/m^3)
    double cp_fluid = 4182.0;     // Water specific heat (J/(kg*K))
    double k_solid = 390.0;       // Copper conductivity (W/(m*K))
    double k_fluid = 0.60;        // Water conductivity (W/(m*K))
    double total_power_w = 1000.0;
    double mass_flow_kg_s = 0.06; // ~3.6 L/min coolant flow rate
    bool has_pin_fins = true;

    std::vector<double> k;            // W/(m*K), size nx*ny*nz
    std::vector<std::uint8_t> solid;  // 1 = copper, 0 = water, size nx*ny*nz
    std::vector<double> u_jk;         // m/s, size ny*nz (divergence-free along x)
    std::vector<double> q_bottom;     // W/m^2, size nx*ny (bottom wall GPU die flux)

    [[nodiscard]] inline std::size_t idx(int i, int j, int kz) const noexcept {
        return (static_cast<std::size_t>(kz) * static_cast<std::size_t>(ny) +
                static_cast<std::size_t>(j)) *
                   static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline std::size_t idx_jk(int j, int kz) const noexcept {
        return static_cast<std::size_t>(kz) * static_cast<std::size_t>(ny) +
               static_cast<std::size_t>(j);
    }

    [[nodiscard]] inline std::size_t idx_ij(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
               static_cast<std::size_t>(i);
    }

    [[nodiscard]] inline double dx() const noexcept { return Lx / static_cast<double>(nx); }
    [[nodiscard]] inline double dy() const noexcept { return Ly / static_cast<double>(ny); }
    [[nodiscard]] inline double dz() const noexcept { return Lz / static_cast<double>(nz); }
    [[nodiscard]] inline std::size_t n_cells() const noexcept {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
               static_cast<std::size_t>(nz);
    }
};

[[nodiscard]] inline Cht3DProblem make_cht3d_coldplate(
    int nx = 33,
    int ny = 33,
    int nz = 17,
    bool has_pin_fins = true,
    double total_power_w = 1000.0,
    double mass_flow_kg_s = 0.06) {
    Cht3DProblem p{};
    p.nx = nx;
    p.ny = ny;
    p.nz = nz;
    p.has_pin_fins = has_pin_fins;
    p.total_power_w = total_power_w;
    p.mass_flow_kg_s = mass_flow_kg_s;

    const std::size_t n = p.n_cells();
    p.k.assign(n, p.k_fluid);
    p.solid.assign(n, 0);
    p.u_jk.assign(static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz), 0.0);
    p.q_bottom.assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny), 0.0);

    const double dx = p.dx();
    const double dy = p.dy();
    const double dz = p.dz();

    // 1. Assign copper baseplate + optional 3D pin-fin array
    for (int kz = 0; kz < nz; ++kz) {
        const double zc = (static_cast<double>(kz) + 0.5) * dz;
        const bool in_base = (zc < p.H_base);
        const bool in_fin_z = (zc >= p.H_base && zc < p.H_base + p.H_fin);
        for (int j = 0; j < ny; ++j) {
            const bool pin_j = (j >= 2 && j < ny - 2 && ((j - 2) % 4 < 2));
            for (int i = 0; i < nx; ++i) {
                const bool pin_i = (i >= 2 && i < nx - 2 && ((i - 2) % 4 < 2));
                const bool is_copper = in_base || (has_pin_fins && in_fin_z && pin_i && pin_j);
                const std::size_t id = p.idx(i, j, kz);
                p.solid[id] = is_copper ? 1 : 0;
                p.k[id] = is_copper ? p.k_solid : p.k_fluid;
            }
        }
    }

    // 2. Assign exact divergence-free streamwise velocity u_x(j, k) normalized to mass_flow_kg_s
    const double area_x = dy * dz;
    const double H_chan = p.Lz - p.H_base;
    double raw_mass_flow = 0.0;

    for (int kz = 0; kz < nz; ++kz) {
        const double zc = (static_cast<double>(kz) + 0.5) * dz;
        if (zc < p.H_base) continue;
        const double s_z = std::clamp((zc - p.H_base) / H_chan, 0.0, 1.0);
        const double prof_z = 4.0 * s_z * (1.0 - s_z) + 0.15;
        for (int j = 0; j < ny; ++j) {
            bool open_lane = true;
            for (int i = 0; i < nx; ++i) {
                if (p.solid[p.idx(i, j, kz)] != 0) {
                    open_lane = false;
                    break;
                }
            }
            if (!open_lane) continue;
            const double s_y = (static_cast<double>(j) + 0.5) / static_cast<double>(ny);
            const double prof_y = 0.5 + 0.5 * std::sin(kV8Pi * s_y);
            const double u_raw = prof_z * prof_y;
            p.u_jk[p.idx_jk(j, kz)] = u_raw;
            raw_mass_flow += p.rho_fluid * u_raw * area_x;
        }
    }

    if (raw_mass_flow > 0.0) {
        const double scale = p.mass_flow_kg_s / raw_mass_flow;
        for (double& u : p.u_jk) {
            u *= scale;
        }
    }

    // 3. Assign central 40mm x 40mm GPU die heat flux scaled to exact total_power_w
    const double area_z = dx * dy;
    double die_area = 0.0;
    for (int j = 0; j < ny; ++j) {
        const double yc = (static_cast<double>(j) + 0.5) * dy;
        for (int i = 0; i < nx; ++i) {
            const double xc = (static_cast<double>(i) + 0.5) * dx;
            if (xc >= 0.25 * p.Lx && xc <= 0.75 * p.Lx &&
                yc >= 0.25 * p.Ly && yc <= 0.75 * p.Ly) {
                die_area += area_z;
            }
        }
    }

    if (die_area > 0.0) {
        const double q_die = p.total_power_w / die_area;
        for (int j = 0; j < ny; ++j) {
            const double yc = (static_cast<double>(j) + 0.5) * dy;
            for (int i = 0; i < nx; ++i) {
                const double xc = (static_cast<double>(i) + 0.5) * dx;
                if (xc >= 0.25 * p.Lx && xc <= 0.75 * p.Lx &&
                    yc >= 0.25 * p.Ly && yc <= 0.75 * p.Ly) {
                    p.q_bottom[p.idx_ij(i, j)] = q_die;
                }
            }
        }
    }

    return p;
}

struct Cht3DVerificationResult {
    bool passed = false;
    double abs_residual_inf = std::numeric_limits<double>::infinity();
    double rel_residual_inf = std::numeric_limits<double>::infinity();
    double q_in_watts = 0.0;
    double q_out_coolant_watts = 0.0;
    double energy_balance_rel_err = std::numeric_limits<double>::infinity();
    double T_min = 0.0;
    double T_max = 0.0;
    double T_out_bulk = 0.0;
    bool monotonic = false;
};

[[nodiscard]] inline Cht3DVerificationResult verify_cht3d_pde(
    const Cht3DProblem& prob,
    const std::vector<double>& T,
    double rel_residual_tol = 1e-10,
    double energy_tol = 1e-10) {
    Cht3DVerificationResult res{};
    if (prob.nx < 4 || prob.ny < 4 || prob.nz < 4 ||
        prob.Lx <= 0.0 || prob.Ly <= 0.0 || prob.Lz <= 0.0 ||
        !std::isfinite(prob.T_in) ||
        !std::isfinite(prob.rho_fluid) || prob.rho_fluid <= 0.0 ||
        !std::isfinite(prob.cp_fluid) || prob.cp_fluid <= 0.0) {
        return res;
    }

    const std::size_t n = prob.n_cells();
    if (T.size() != n || prob.k.size() != n ||
        prob.u_jk.size() != static_cast<std::size_t>(prob.ny) * static_cast<std::size_t>(prob.nz) ||
        prob.q_bottom.size() != static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny)) {
        return res;
    }

    const double dx = prob.dx();
    const double dy = prob.dy();
    const double dz = prob.dz();
    const double area_x = dy * dz;
    const double area_y = dx * dz;
    const double area_z = dx * dy;

    double q_in = 0.0;
    double b_inf = 0.0;
    for (int j = 0; j < prob.ny; ++j) {
        for (int i = 0; i < prob.nx; ++i) {
            const double q = prob.q_bottom[prob.idx_ij(i, j)];
            if (!std::isfinite(q) || q < 0.0) return res;
            const double rhs_ij = q * area_z;
            q_in += rhs_ij;
            b_inf = std::max(b_inf, std::abs(rhs_ij));
        }
    }

    double max_res = 0.0;
    double q_out_adv = 0.0;
    double cap_flow_total = 0.0;
    double t_max = -std::numeric_limits<double>::infinity();
    double t_min = std::numeric_limits<double>::infinity();

    for (int kz = 0; kz < prob.nz; ++kz) {
        for (int j = 0; j < prob.ny; ++j) {
            const double ujk = prob.u_jk[prob.idx_jk(j, kz)];
            if (!std::isfinite(ujk) || ujk < 0.0) return res;
            const double Fjk = prob.rho_fluid * prob.cp_fluid * ujk * area_x;
            cap_flow_total += Fjk;

            for (int i = 0; i < prob.nx; ++i) {
                const std::size_t id = prob.idx(i, j, kz);
                const double Tp = T[id];
                const double kp = prob.k[id];
                if (!std::isfinite(Tp) || !std::isfinite(kp) || kp <= 0.0) {
                    return res;
                }

                double net_flux = 0.0;
                double rhs = 0.0;

                // -x face (Danckwerts inlet at i == 0; conduction + upwind advection for i > 0)
                if (i > 0) {
                    const std::size_t iw = prob.idx(i - 1, j, kz);
                    const double GW = v8_harmonic_k(kp, prob.k[iw]) * area_x / dx;
                    net_flux += (GW + Fjk) * (Tp - T[iw]);
                } else {
                    net_flux += Fjk * (Tp - prob.T_in);
                }

                // +x face (zero-gradient outflow at i == nx - 1)
                if (i + 1 < prob.nx) {
                    const std::size_t ie = prob.idx(i + 1, j, kz);
                    const double GE = v8_harmonic_k(kp, prob.k[ie]) * area_x / dx;
                    net_flux += GE * (Tp - T[ie]);
                }

                // -y face (adiabatic at j == 0)
                if (j > 0) {
                    const std::size_t is = prob.idx(i, j - 1, kz);
                    const double GS = v8_harmonic_k(kp, prob.k[is]) * area_y / dy;
                    net_flux += GS * (Tp - T[is]);
                }

                // +y face (adiabatic at j == ny - 1)
                if (j + 1 < prob.ny) {
                    const std::size_t in_id = prob.idx(i, j + 1, kz);
                    const double GN = v8_harmonic_k(kp, prob.k[in_id]) * area_y / dy;
                    net_flux += GN * (Tp - T[in_id]);
                }

                // -z face (prescribed GPU heat flux at kz == 0)
                if (kz > 0) {
                    const std::size_t ib = prob.idx(i, j, kz - 1);
                    const double GB = v8_harmonic_k(kp, prob.k[ib]) * area_z / dz;
                    net_flux += GB * (Tp - T[ib]);
                } else {
                    rhs += prob.q_bottom[prob.idx_ij(i, j)] * area_z;
                }

                // +z face (adiabatic top cover at kz == nz - 1)
                if (kz + 1 < prob.nz) {
                    const std::size_t it = prob.idx(i, j, kz + 1);
                    const double GT = v8_harmonic_k(kp, prob.k[it]) * area_z / dz;
                    net_flux += GT * (Tp - T[it]);
                }

                const double r = net_flux - rhs;
                max_res = std::max(max_res, std::abs(r));
                t_max = std::max(t_max, Tp);
                t_min = std::min(t_min, Tp);
            }

            const double T_out_jk = T[prob.idx(prob.nx - 1, j, kz)];
            q_out_adv += Fjk * (T_out_jk - prob.T_in);
        }
    }

    const double b_denom = std::max(b_inf, 1e-30);
    const double rel_res = max_res / b_denom;
    const double q_denom = std::max(std::abs(q_in), 1e-30);
    const double eb_err = (std::abs(q_in) < 1e-30 && std::abs(q_out_adv) < 1e-30)
                              ? 0.0
                              : (std::abs(q_in - q_out_adv) / q_denom);
    const bool mono = (t_min >= prob.T_in - 1e-9) &&
                      (t_max >= t_min) &&
                      (q_in <= 0.0 || t_max > prob.T_in);

    res.abs_residual_inf = max_res;
    res.rel_residual_inf = rel_res;
    res.q_in_watts = q_in;
    res.q_out_coolant_watts = q_out_adv;
    res.energy_balance_rel_err = eb_err;
    res.T_min = t_min;
    res.T_max = t_max;
    res.T_out_bulk = (cap_flow_total > 0.0) ? (prob.T_in + q_out_adv / cap_flow_total) : prob.T_in;
    res.monotonic = mono;
    res.passed = std::isfinite(rel_res) && std::isfinite(eb_err) &&
                 (rel_res < rel_residual_tol) &&
                 (eb_err < energy_tol) &&
                 mono;
    return res;
}

// ============================================================================
// 2. Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity Oracle (v20)
//    Coupled harmonic system:
//      [ (1 + i*eta_s) K_s - omega^2 M_s,        -C                      ] [ u ]   [ f_s ]
//      [       -omega^2 C^T,               (1 + i*eta_f) K_f - omega^2 M_f] [ p ] = [  0  ]
//    - Structural panel: 1D simply-supported Euler-Bernoulli plate strip on
//      y = 0, x in [0, Lx], discretized with nx_e Hermite cubic elements.
//    - Acoustic cavity: 2D Helmholtz cavity [0, Lx] x [0, Ly], discretized
//      with nx_e x ny_e Q2 (9-node biquadratic) finite elements for O(h^4)
//      eigenfrequency accuracy (< 1e-4 vs exact analytical f_11).
//    - Interface coupling C_ab = int_0^Lx N_s_a(x) N_f_b(x) dx (exact 3-pt GL).
//    - Verifies:
//        (a) Coupled block residual ||r||_inf / ||f||_inf < 1e-11
//        (b) Uncoupled analytical plate f_1 & cavity f_11 (< 1e-4)
//        (c) Exact coupled power/energy balance & fluid-structure reciprocity
//        (d) Exact acoustic SPL (dB re 20 uPa)
// ============================================================================

struct VibroAcousticProblem {
    int nx_e = 12;              // Q2 acoustic & Hermite plate elements in x
    int ny_e = 9;               // Q2 acoustic elements in y
    double Lx = 0.40;           // 400 mm panel & cavity width (m)
    double Ly = 0.30;           // 300 mm cavity depth (m)
    double E = 70.0e9;          // Aluminum Young's modulus (Pa)
    double nu = 0.33;           // Poisson ratio
    double rho_s = 2700.0;      // Aluminum density (kg/m^3)
    double thickness = 0.007;   // 7 mm baseline panel thickness (m)
    double eta_s = 0.015;       // Structural hysteretic loss factor
    double c0 = 343.0;          // Speed of sound in air (m/s)
    double rho0 = 1.21;         // Air density (kg/m^3)
    double eta_f = 0.005;       // Acoustic cavity loss factor
    double force_amp = 10.0;    // Harmonic point force amplitude (N/m)
    double force_x_frac = 0.25; // Load location x/Lx (excites both sym & antisym modes)

    [[nodiscard]] double bending_stiffness() const noexcept {
        return E * thickness * thickness * thickness / (12.0 * (1.0 - nu * nu));
    }
    [[nodiscard]] double areal_mass() const noexcept {
        return rho_s * thickness;
    }
    [[nodiscard]] int n_plate_nodes() const noexcept { return nx_e + 1; }
    [[nodiscard]] int n_s() const noexcept { return 2 * nx_e; } // w_0 = w_nx_e = 0
    [[nodiscard]] int n_fx() const noexcept { return 2 * nx_e + 1; }
    [[nodiscard]] int n_fy() const noexcept { return 2 * ny_e + 1; }
    [[nodiscard]] int n_f() const noexcept { return n_fx() * n_fy(); }

    [[nodiscard]] double plate_f_exact(int n_mode) const noexcept {
        const double n = static_cast<double>(n_mode);
        return (n * n * kV8Pi / (2.0 * Lx * Lx)) * std::sqrt(bending_stiffness() / areal_mass());
    }
    [[nodiscard]] double cavity_f_exact(int m, int n) const noexcept {
        const double dm = static_cast<double>(m) / Lx;
        const double dn = static_cast<double>(n) / Ly;
        return 0.5 * c0 * std::sqrt(dm * dm + dn * dn);
    }
};

[[nodiscard]] inline VibroAcousticProblem make_vibro_acoustic_cavity(
    int nx_e = 12,
    int ny_e = 9,
    double thickness = 0.007,
    double eta_s = 0.015,
    double eta_f = 0.005) {
    VibroAcousticProblem p{};
    p.nx_e = nx_e;
    p.ny_e = ny_e;
    p.thickness = thickness;
    p.eta_s = eta_s;
    p.eta_f = eta_f;
    return p;
}

struct SparseCsrReal {
    int n_rows = 0;
    int n_cols = 0;
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> val;

    [[nodiscard]] std::vector<std::complex<double>> matvec(
        const std::vector<std::complex<double>>& x) const {
        std::vector<std::complex<double>> y(static_cast<std::size_t>(n_rows), {0.0, 0.0});
        for (int r = 0; r < n_rows; ++r) {
            std::complex<double> acc{0.0, 0.0};
            for (int k = row_ptr[static_cast<std::size_t>(r)];
                 k < row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
                acc += val[static_cast<std::size_t>(k)] *
                       x[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(k)])];
            }
            y[static_cast<std::size_t>(r)] = acc;
        }
        return y;
    }

    [[nodiscard]] std::vector<double> matvec_real(const std::vector<double>& x) const {
        std::vector<double> y(static_cast<std::size_t>(n_rows), 0.0);
        for (int r = 0; r < n_rows; ++r) {
            double acc = 0.0;
            for (int k = row_ptr[static_cast<std::size_t>(r)];
                 k < row_ptr[static_cast<std::size_t>(r + 1)]; ++k) {
                acc += val[static_cast<std::size_t>(k)] *
                       x[static_cast<std::size_t>(col_idx[static_cast<std::size_t>(k)])];
            }
            y[static_cast<std::size_t>(r)] = acc;
        }
        return y;
    }
};

struct VibroAcousticMatrices {
    int n_s = 0;
    int n_f = 0;
    std::vector<double> K_s; // dense n_s x n_s
    std::vector<double> M_s; // dense n_s x n_s
    SparseCsrReal K_f;       // sparse n_f x n_f
    SparseCsrReal M_f;       // sparse n_f x n_f
    std::vector<double> C;   // dense n_s x n_f (only first n_fx cols non-zero)
    std::vector<double> f_s; // length n_s (real harmonic force amplitude)
};

namespace detail_va_oracle {

// 1D quadratic Lagrange shape functions & derivatives on xi in [-1, 1]
inline void q2_1d(double xi, double N[3], double dN[3]) noexcept {
    N[0] = 0.5 * xi * (xi - 1.0);
    N[1] = 1.0 - xi * xi;
    N[2] = 0.5 * xi * (xi + 1.0);
    dN[0] = xi - 0.5;
    dN[1] = -2.0 * xi;
    dN[2] = xi + 0.5;
}

// 1D Hermite cubic beam shape functions on s in [0, 1] for element length L
inline void hermite_1d(double s, double L, double H[4]) noexcept {
    const double s2 = s * s;
    const double s3 = s2 * s;
    H[0] = 1.0 - 3.0 * s2 + 2.0 * s3;
    H[1] = L * (s - 2.0 * s2 + s3);
    H[2] = 3.0 * s2 - 2.0 * s3;
    H[3] = L * (-s2 + s3);
}

inline int plate_free_dof(int node, int comp, int nx_e) noexcept {
    // Full DOFs: 2*node + comp. Constrained: w_0 (0) and w_{nx_e} (2*nx_e).
    const int full = 2 * node + comp;
    if (full == 0 || full == 2 * nx_e) return -1;
    if (full < 2 * nx_e) return full - 1;
    return full - 2; // theta_{nx_e} -> 2*nx_e - 1
}

inline SparseCsrReal triplets_to_csr(
    int n_rows,
    int n_cols,
    std::vector<std::tuple<int, int, double>>& trips) {
    std::sort(trips.begin(), trips.end(), [](const auto& a, const auto& b) {
        if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
        return std::get<1>(a) < std::get<1>(b);
    });
    SparseCsrReal csr{};
    csr.n_rows = n_rows;
    csr.n_cols = n_cols;
    csr.row_ptr.assign(static_cast<std::size_t>(n_rows + 1), 0);

    for (std::size_t t = 0; t < trips.size();) {
        const int r = std::get<0>(trips[t]);
        const int c = std::get<1>(trips[t]);
        double v = std::get<2>(trips[t]);
        ++t;
        while (t < trips.size() && std::get<0>(trips[t]) == r && std::get<1>(trips[t]) == c) {
            v += std::get<2>(trips[t]);
            ++t;
        }
        if (v != 0.0) {
            csr.col_idx.push_back(c);
            csr.val.push_back(v);
            csr.row_ptr[static_cast<std::size_t>(r + 1)]++;
        }
    }
    for (int r = 0; r < n_rows; ++r) {
        csr.row_ptr[static_cast<std::size_t>(r + 1)] += csr.row_ptr[static_cast<std::size_t>(r)];
    }
    return csr;
}

} // namespace detail_va_oracle

[[nodiscard]] inline VibroAcousticMatrices assemble_vibro_acoustic_matrices(
    const VibroAcousticProblem& prob) {
    VibroAcousticMatrices mat{};
    const int n_s = prob.n_s();
    const int n_fx = prob.n_fx();
    const int n_f = prob.n_f();
    mat.n_s = n_s;
    mat.n_f = n_f;
    mat.K_s.assign(static_cast<std::size_t>(n_s) * static_cast<std::size_t>(n_s), 0.0);
    mat.M_s.assign(static_cast<std::size_t>(n_s) * static_cast<std::size_t>(n_s), 0.0);
    mat.C.assign(static_cast<std::size_t>(n_s) * static_cast<std::size_t>(n_f), 0.0);
    mat.f_s.assign(static_cast<std::size_t>(n_s), 0.0);

    const double hx = prob.Lx / static_cast<double>(prob.nx_e);
    const double hy = prob.Ly / static_cast<double>(prob.ny_e);
    const double D = prob.bending_stiffness();
    const double ms = prob.areal_mass();

    // 1. Structural Hermite cubic Euler-Bernoulli plate strip K_s, M_s
    const double cK = D / (hx * hx * hx);
    const double Ke[4][4] = {
        {12.0 * cK, 6.0 * hx * cK, -12.0 * cK, 6.0 * hx * cK},
        {6.0 * hx * cK, 4.0 * hx * hx * cK, -6.0 * hx * cK, 2.0 * hx * hx * cK},
        {-12.0 * cK, -6.0 * hx * cK, 12.0 * cK, -6.0 * hx * cK},
        {6.0 * hx * cK, 2.0 * hx * hx * cK, -6.0 * hx * cK, 4.0 * hx * hx * cK},
    };
    const double cM = ms * hx / 420.0;
    const double Me[4][4] = {
        {156.0 * cM, 22.0 * hx * cM, 54.0 * cM, -13.0 * hx * cM},
        {22.0 * hx * cM, 4.0 * hx * hx * cM, 13.0 * hx * cM, -3.0 * hx * hx * cM},
        {54.0 * cM, 13.0 * hx * cM, 156.0 * cM, -22.0 * hx * cM},
        {-13.0 * hx * cM, -3.0 * hx * hx * cM, -22.0 * hx * cM, 4.0 * hx * hx * cM},
    };

    for (int e = 0; e < prob.nx_e; ++e) {
        const int gdof[4] = {
            detail_va_oracle::plate_free_dof(e, 0, prob.nx_e),
            detail_va_oracle::plate_free_dof(e, 1, prob.nx_e),
            detail_va_oracle::plate_free_dof(e + 1, 0, prob.nx_e),
            detail_va_oracle::plate_free_dof(e + 1, 1, prob.nx_e),
        };
        for (int a = 0; a < 4; ++a) {
            if (gdof[a] < 0) continue;
            for (int b = 0; b < 4; ++b) {
                if (gdof[b] < 0) continue;
                const std::size_t idx = static_cast<std::size_t>(gdof[a]) * static_cast<std::size_t>(n_s) +
                                        static_cast<std::size_t>(gdof[b]);
                mat.K_s[idx] += Ke[a][b];
                mat.M_s[idx] += Me[a][b];
            }
        }
    }

    // Point force at nearest interior plate node to force_x_frac * Lx
    const int load_node = std::clamp(
        static_cast<int>(std::llround(prob.force_x_frac * static_cast<double>(prob.nx_e))),
        1, prob.nx_e - 1);
    const int load_dof = detail_va_oracle::plate_free_dof(load_node, 0, prob.nx_e);
    if (load_dof >= 0) {
        mat.f_s[static_cast<std::size_t>(load_dof)] = prob.force_amp;
    }

    // 2. 2D Acoustic Cavity Q2 (9-node biquadratic) K_f, M_f via exact 3x3 Gauss-Legendre
    constexpr double gl_xi[3] = {-0.774596669241483377035853, 0.0, 0.774596669241483377035853};
    constexpr double gl_w[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};

    double Kf_loc[9][9] = {};
    double Mf_loc[9][9] = {};
    const double jac = 0.25 * hx * hy;
    const double inv_rho0 = 1.0 / prob.rho0;
    const double inv_rho0_c02 = 1.0 / (prob.rho0 * prob.c0 * prob.c0);
    const double dxi_dx = 2.0 / hx;
    const double deta_dy = 2.0 / hy;

    for (int gy = 0; gy < 3; ++gy) {
        double Ny[3], dNy[3];
        detail_va_oracle::q2_1d(gl_xi[gy], Ny, dNy);
        for (int gx = 0; gx < 3; ++gx) {
            double Nx[3], dNx[3];
            detail_va_oracle::q2_1d(gl_xi[gx], Nx, dNx);
            const double wt = gl_w[gx] * gl_w[gy] * jac;

            double N[9], dNdx[9], dNdy[9];
            for (int ly = 0; ly < 3; ++ly) {
                for (int lx = 0; lx < 3; ++lx) {
                    const int a = ly * 3 + lx;
                    N[a] = Nx[lx] * Ny[ly];
                    dNdx[a] = dNx[lx] * Ny[ly] * dxi_dx;
                    dNdy[a] = Nx[lx] * dNy[ly] * deta_dy;
                }
            }
            for (int a = 0; a < 9; ++a) {
                for (int b = 0; b < 9; ++b) {
                    Kf_loc[a][b] += wt * inv_rho0 * (dNdx[a] * dNdx[b] + dNdy[a] * dNdy[b]);
                    Mf_loc[a][b] += wt * inv_rho0_c02 * (N[a] * N[b]);
                }
            }
        }
    }

    std::vector<std::tuple<int, int, double>> kf_trips;
    std::vector<std::tuple<int, int, double>> mf_trips;
    kf_trips.reserve(static_cast<std::size_t>(prob.nx_e * prob.ny_e) * 81);
    mf_trips.reserve(static_cast<std::size_t>(prob.nx_e * prob.ny_e) * 81);

    for (int ey = 0; ey < prob.ny_e; ++ey) {
        for (int ex = 0; ex < prob.nx_e; ++ex) {
            int gnodes[9];
            for (int ly = 0; ly < 3; ++ly) {
                for (int lx = 0; lx < 3; ++lx) {
                    const int ix = 2 * ex + lx;
                    const int iy = 2 * ey + ly;
                    gnodes[ly * 3 + lx] = iy * n_fx + ix;
                }
            }
            for (int a = 0; a < 9; ++a) {
                for (int b = 0; b < 9; ++b) {
                    kf_trips.emplace_back(gnodes[a], gnodes[b], Kf_loc[a][b]);
                    mf_trips.emplace_back(gnodes[a], gnodes[b], Mf_loc[a][b]);
                }
            }
        }
    }
    mat.K_f = detail_va_oracle::triplets_to_csr(n_f, n_f, kf_trips);
    mat.M_f = detail_va_oracle::triplets_to_csr(n_f, n_f, mf_trips);

    // 3. Consistent Interface Coupling Matrix C = int_0^Lx N_s(x) N_f(x)^T dx (exact 3-pt GL)
    double Ce[4][3] = {};
    for (int gx = 0; gx < 3; ++gx) {
        const double xi = gl_xi[gx];
        const double s = 0.5 * (xi + 1.0);
        const double wt = gl_w[gx] * 0.5 * hx;
        double H[4];
        double Nx[3], dNx[3];
        detail_va_oracle::hermite_1d(s, hx, H);
        detail_va_oracle::q2_1d(xi, Nx, dNx);
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 3; ++b) {
                Ce[a][b] += wt * H[a] * Nx[b];
            }
        }
    }

    for (int ex = 0; ex < prob.nx_e; ++ex) {
        const int sdof[4] = {
            detail_va_oracle::plate_free_dof(ex, 0, prob.nx_e),
            detail_va_oracle::plate_free_dof(ex, 1, prob.nx_e),
            detail_va_oracle::plate_free_dof(ex + 1, 0, prob.nx_e),
            detail_va_oracle::plate_free_dof(ex + 1, 1, prob.nx_e),
        };
        const int fnod[3] = {2 * ex, 2 * ex + 1, 2 * ex + 2}; // iy = 0 interface
        for (int a = 0; a < 4; ++a) {
            if (sdof[a] < 0) continue;
            for (int b = 0; b < 3; ++b) {
                mat.C[static_cast<std::size_t>(sdof[a]) * static_cast<std::size_t>(n_f) +
                      static_cast<std::size_t>(fnod[b])] += Ce[a][b];
            }
        }
    }

    return mat;
}

struct VibroAcousticModeVerification {
    bool passed = false;
    double plate_f1_exact = 0.0;
    double plate_f1_rel_err = std::numeric_limits<double>::infinity();
    double cavity_f11_exact = 0.0;
    double cavity_f11_rel_err = std::numeric_limits<double>::infinity();
};

[[nodiscard]] inline VibroAcousticModeVerification verify_vibro_acoustic_modes(
    const VibroAcousticProblem& prob,
    double plate_f1_num,
    double cavity_f11_num,
    double rel_tol = 1e-4) {
    VibroAcousticModeVerification res{};
    res.plate_f1_exact = prob.plate_f_exact(1);
    res.cavity_f11_exact = prob.cavity_f_exact(1, 1);
    if (!std::isfinite(plate_f1_num) || plate_f1_num <= 0.0 ||
        !std::isfinite(cavity_f11_num) || cavity_f11_num <= 0.0) {
        return res;
    }
    res.plate_f1_rel_err = std::abs(plate_f1_num - res.plate_f1_exact) / res.plate_f1_exact;
    res.cavity_f11_rel_err = std::abs(cavity_f11_num - res.cavity_f11_exact) / res.cavity_f11_exact;
    res.passed = (res.plate_f1_rel_err < rel_tol) && (res.cavity_f11_rel_err < rel_tol);
    return res;
}

struct VibroAcousticHarmonicVerification {
    bool passed = false;
    double structural_rel_res = std::numeric_limits<double>::infinity();
    double acoustic_rel_res = std::numeric_limits<double>::infinity();
    double coupled_rel_res = std::numeric_limits<double>::infinity();
    double power_balance_rel_err = std::numeric_limits<double>::infinity();
    double interface_energy_rel_err = std::numeric_limits<double>::infinity();
    double p_rms_pa = 0.0;
    double spl_db = 0.0;
    double spl_err_db = 0.0;
};

[[nodiscard]] inline VibroAcousticHarmonicVerification verify_vibro_acoustic_harmonic(
    const VibroAcousticProblem& prob,
    const VibroAcousticMatrices& mat,
    double freq_hz,
    const std::vector<std::complex<double>>& u,
    const std::vector<std::complex<double>>& p,
    double reported_spl_db = std::numeric_limits<double>::quiet_NaN(),
    double res_tol = 1e-11,
    double energy_tol = 1e-10) {
    VibroAcousticHarmonicVerification res{};
    if (!std::isfinite(freq_hz) || freq_hz <= 0.0 ||
        static_cast<int>(u.size()) != mat.n_s ||
        static_cast<int>(p.size()) != mat.n_f ||
        mat.n_s <= 0 || mat.n_f <= 0) {
        return res;
    }

    for (const auto& z : u) {
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return res;
    }
    for (const auto& z : p) {
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return res;
    }

    const double omega = 2.0 * kV8Pi * freq_hz;
    const double w2 = omega * omega;
    const std::complex<double> ds_fac(1.0, prob.eta_s);
    const std::complex<double> df_fac(1.0, prob.eta_f);

    // 1. Structural block residual: r_s = ((1 + i*eta_s)K_s - w^2 M_s) u - C p - f_s
    double max_rs = 0.0;
    double f_inf = 0.0;
    std::complex<double> uH_Ks_u{0.0, 0.0};
    std::complex<double> uH_fs{0.0, 0.0};

    for (int i = 0; i < mat.n_s; ++i) {
        std::complex<double> ku{0.0, 0.0};
        std::complex<double> mu{0.0, 0.0};
        const std::size_t row_s = static_cast<std::size_t>(i) * static_cast<std::size_t>(mat.n_s);
        for (int j = 0; j < mat.n_s; ++j) {
            ku += mat.K_s[row_s + static_cast<std::size_t>(j)] * u[static_cast<std::size_t>(j)];
            mu += mat.M_s[row_s + static_cast<std::size_t>(j)] * u[static_cast<std::size_t>(j)];
        }
        std::complex<double> cp{0.0, 0.0};
        const std::size_t row_c = static_cast<std::size_t>(i) * static_cast<std::size_t>(mat.n_f);
        const int n_fx = prob.n_fx();
        for (int j = 0; j < n_fx; ++j) {
            cp += mat.C[row_c + static_cast<std::size_t>(j)] * p[static_cast<std::size_t>(j)];
        }
        const double fi = mat.f_s[static_cast<std::size_t>(i)];
        const std::complex<double> rs = ds_fac * ku - w2 * mu - cp - std::complex<double>(fi, 0.0);
        max_rs = std::max(max_rs, std::abs(rs));
        f_inf = std::max(f_inf, std::abs(fi));
        uH_Ks_u += std::conj(u[static_cast<std::size_t>(i)]) * ku;
        uH_fs += std::conj(u[static_cast<std::size_t>(i)]) * std::complex<double>(fi, 0.0);
    }

    // 2. Acoustic block residual: r_f = -w^2 C^T u + ((1 + i*eta_f)K_f - w^2 M_f) p
    const auto K_f_p = mat.K_f.matvec(p);
    const auto M_f_p = mat.M_f.matvec(p);
    std::vector<std::complex<double>> CT_u(static_cast<std::size_t>(mat.n_f), {0.0, 0.0});
    const int n_fx = prob.n_fx();
    for (int i = 0; i < mat.n_s; ++i) {
        const std::size_t row_c = static_cast<std::size_t>(i) * static_cast<std::size_t>(mat.n_f);
        const auto ui = u[static_cast<std::size_t>(i)];
        for (int j = 0; j < n_fx; ++j) {
            CT_u[static_cast<std::size_t>(j)] += mat.C[row_c + static_cast<std::size_t>(j)] * ui;
        }
    }

    double max_rf = 0.0;
    double max_w2_CTu = 0.0;
    double max_Kfp = 0.0;
    std::complex<double> pH_Kf_p{0.0, 0.0};
    std::complex<double> pH_Mf_p{0.0, 0.0};
    std::complex<double> pH_CT_u{0.0, 0.0};
    double p_sq_sum = 0.0;

    for (int j = 0; j < mat.n_f; ++j) {
        const std::size_t idx = static_cast<std::size_t>(j);
        const std::complex<double> rf = -w2 * CT_u[idx] + df_fac * K_f_p[idx] - w2 * M_f_p[idx];
        max_rf = std::max(max_rf, std::abs(rf));
        max_w2_CTu = std::max(max_w2_CTu, w2 * std::abs(CT_u[idx]));
        max_Kfp = std::max(max_Kfp, std::abs(K_f_p[idx]));
        pH_Kf_p += std::conj(p[idx]) * K_f_p[idx];
        pH_Mf_p += std::conj(p[idx]) * M_f_p[idx];
        pH_CT_u += std::conj(p[idx]) * CT_u[idx];
        p_sq_sum += std::norm(p[idx]);
    }

    const double rs_rel = max_rs / std::max(f_inf, 1e-30);
    const double rf_scale = std::max({max_w2_CTu, max_Kfp, f_inf, 1e-30});
    const double rf_rel = max_rf / rf_scale;
    const double coupled_rel = std::max(rs_rel, rf_rel);

    // 3. Coupled power conservation: Im(u^H f_s) = eta_s (u^H K_s u) + (eta_f / w^2) (p^H K_f p)
    const double p_in_imag = uH_fs.imag();
    const double p_diss = prob.eta_s * uH_Ks_u.real() + (prob.eta_f / w2) * pH_Kf_p.real();
    const double p_scale = std::max({std::abs(p_in_imag), std::abs(p_diss), std::abs(uH_Ks_u.real()), 1e-30});
    const double pwr_err = std::abs(p_in_imag - p_diss) / p_scale;

    // 4. Exact interface fluid-structure energy balance:
    //    p^H ((1 + i*eta_f) K_f - w^2 M_f) p == w^2 p^H C^T u
    const std::complex<double> lhs_if = df_fac * pH_Kf_p - w2 * pH_Mf_p;
    const std::complex<double> rhs_if = w2 * pH_CT_u;
    const double if_scale = std::max({std::abs(lhs_if), std::abs(rhs_if), 1e-30});
    const double if_err = std::abs(lhs_if - rhs_if) / if_scale;

    // 5. Spatial RMS acoustic SPL (dB re 20 uPa)
    const double p_rms = std::sqrt(p_sq_sum / (2.0 * static_cast<double>(mat.n_f)));
    const double spl_db = 20.0 * std::log10(std::max(p_rms, 1e-30) / 20.0e-6);
    double spl_err = 0.0;
    if (std::isfinite(reported_spl_db)) {
        spl_err = std::abs(reported_spl_db - spl_db);
    }

    res.structural_rel_res = rs_rel;
    res.acoustic_rel_res = rf_rel;
    res.coupled_rel_res = coupled_rel;
    res.power_balance_rel_err = pwr_err;
    res.interface_energy_rel_err = if_err;
    res.p_rms_pa = p_rms;
    res.spl_db = spl_db;
    res.spl_err_db = spl_err;
    res.passed = std::isfinite(coupled_rel) && std::isfinite(pwr_err) && std::isfinite(if_err) &&
                 (coupled_rel < res_tol) &&
                 (pwr_err < energy_tol) &&
                 (if_err < energy_tol) &&
                 (spl_err < 1e-8) &&
                 (p_rms > 0.0);
    return res;
}

[[nodiscard]] inline VibroAcousticHarmonicVerification verify_vibro_acoustic_harmonic(
    const VibroAcousticProblem& prob,
    double freq_hz,
    const std::vector<std::complex<double>>& u,
    const std::vector<std::complex<double>>& p,
    double reported_spl_db = std::numeric_limits<double>::quiet_NaN(),
    double res_tol = 1e-11,
    double energy_tol = 1e-10) {
    const auto mat = assemble_vibro_acoustic_matrices(prob);
    return verify_vibro_acoustic_harmonic(
        prob, mat, freq_hz, u, p, reported_spl_db, res_tol, energy_tol);
}

[[nodiscard]] inline bool verify_vibro_acoustic_reciprocity(
    std::complex<double> p_b_from_unit_f_a,
    std::complex<double> u_a_from_w2_q_b,
    double& rel_err_out,
    double tol = 1e-10) noexcept {
    if (!std::isfinite(p_b_from_unit_f_a.real()) || !std::isfinite(p_b_from_unit_f_a.imag()) ||
        !std::isfinite(u_a_from_w2_q_b.real()) || !std::isfinite(u_a_from_w2_q_b.imag())) {
        rel_err_out = std::numeric_limits<double>::infinity();
        return false;
    }
    const double scale = std::max({std::abs(p_b_from_unit_f_a), std::abs(u_a_from_w2_q_b), 1e-30});
    rel_err_out = std::abs(p_b_from_unit_f_a - u_a_from_w2_q_b) / scale;
    return std::isfinite(rel_err_out) && (rel_err_out < tol);
}

} // namespace northstar::oracle
