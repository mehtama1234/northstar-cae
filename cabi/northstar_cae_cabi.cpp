#include "northstar_cae_cabi.h"

#include "../oracle/cae_v4_oracle.hpp"
#include "../oracle/cae_v5_oracle.hpp"
#include "../oracle/cae_v6_oracle.hpp"
#include "../oracle/cae_v7_oracle.hpp"
#include "../oracle/cae_v8_oracle.hpp"
#include "../oracle/cae_v9_oracle.hpp"
#include "../oracle/cae_v10_oracle.hpp"
#include "../oracle/cae_v11_oracle.hpp"
#include "../oracle/pde_oracle.hpp"
#include "../solvers/v10_euler_hllc.hpp"
#include "../solvers/v11_maxwell_fdtd.hpp"
#include "../solvers/v13_fsi_aitken.hpp"
#include "../solvers/v15_airfoil_panel.hpp"
#include "../solvers/v16_acoustic_wave_2d.hpp"
#include "../solvers/v17_lbm_karman.hpp"
#include "../solvers/v18_buckling_eigen.hpp"
#include "../solvers/v19_3d_cht_coldplate.hpp"
#include "../solvers/v20_vibro_acoustics.hpp"
#include "../solvers/v21_3d_magnetostatics.hpp"
#include "../solvers/v22_fracture_j_integral.hpp"
#include "../solvers/v23_natural_convection.hpp"
#include "../solvers/v24_3d_elastodynamics.hpp"
#include "../solvers/v25_j2_plasticity_fem.hpp"
#include "../solvers/v26_joule_electrothermal.hpp"
#include "../solvers/v2_avx2_multigrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <vector>

extern "C" {

const char* ns_cae_version(void) {
    return "11.0.0";
}

int ns_cae_abi_version(void) {
    return 11;
}

int ns_cae_thermal_mg_2d(
    int nx,
    int ny,
    double tol,
    double* T_out,
    double* residual_inf_out,
    double* T_max_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 5 || ny < 5 || !std::isfinite(tol) || tol <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_ai_gpu_coldplate(nx, ny);
        std::vector<double> T;
        const auto st = northstar::solvers::solve_v2_avx2_multigrid(prob, T, tol, 80, true);
        const auto ver = northstar::oracle::verify_thermal_pde(prob, T, std::max(tol, 1e-12), 1e-11);

        if (T_out != nullptr) {
            std::memcpy(T_out, T.data(), T.size() * sizeof(double));
        }
        if (residual_inf_out != nullptr) {
            *residual_inf_out = ver.residual_inf;
        }
        if (T_max_out != nullptr) {
            *T_max_out = ver.T_max;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_euler_sod_1d(
    int n_cells,
    double t_final,
    double* rho_out,
    double* p_out,
    double* u_out,
    double* mass_err_out,
    double* l1_rho_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (n_cells < 20 || !std::isfinite(t_final) || t_final <= 0.0 || t_final > 0.35) {
            return -1;
        }
        const auto prob = northstar::oracle::make_sod_shock_tube(n_cells, t_final);
        std::vector<double> rho, rhou, E;
        const auto st = northstar::solvers::solve_v10_sod_avx2_muscl_hllc(prob, rho, rhou, E, 0.80);
        const auto ver = northstar::oracle::verify_sod_euler(prob, rho, rhou, E);

        const std::size_t n = static_cast<std::size_t>(n_cells);
        const double gm1 = prob.gamma - 1.0;
        if (rho_out != nullptr) {
            std::memcpy(rho_out, rho.data(), n * sizeof(double));
        }
        if (u_out != nullptr || p_out != nullptr) {
            for (std::size_t i = 0; i < n; ++i) {
                const double r = rho[i];
                const double vel = rhou[i] / r;
                const double pr = gm1 * (E[i] - 0.5 * r * vel * vel);
                if (u_out != nullptr) u_out[i] = vel;
                if (p_out != nullptr) p_out[i] = pr;
            }
        }
        if (mass_err_out != nullptr) {
            *mass_err_out = ver.mass_rel_err;
        }
        if (l1_rho_out != nullptr) {
            *l1_rho_out = ver.l1_rho;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_maxwell_fdtd_2d(
    int nx,
    int ny,
    int steps,
    double* Ez_out,
    double* energy_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 16 || ny < 16 || steps < 1) {
            return -1;
        }
        const auto prob = northstar::oracle::make_pec_cavity_fdtd(nx, ny, steps, 0.50);
        std::vector<double> Ez, Hx, Hy;
        const auto st = northstar::solvers::solve_v11_maxwell_avx2_fdtd(prob, Ez, Hx, Hy);
        const auto ver = northstar::oracle::verify_maxwell_fdtd(prob, Ez, Hx, Hy);

        if (Ez_out != nullptr) {
            std::memcpy(Ez_out, Ez.data(), Ez.size() * sizeof(double));
        }
        if (energy_err_out != nullptr) {
            *energy_err_out = ver.energy_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_fsi_channel(
    int n_nodes,
    double p_in,
    double p_out,
    double h0,
    double EI,
    double* w_out,
    double* p_field_out,
    double* h_out,
    double* residual_inf_out,
    int* iters_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (n_nodes < 5 || !std::isfinite(p_in) || !std::isfinite(p_out) ||
            !std::isfinite(h0) || h0 <= 0.0 || !std::isfinite(EI) || EI <= 0.0 ||
            p_in <= p_out) {
            return -1;
        }
        const auto prob = northstar::oracle::make_ai_microchannel_fsi(n_nodes, p_in, p_out, h0, EI);
        std::vector<double> w, M, p, h;
        const auto st = northstar::solvers::solve_v13_fsi_aitken(prob, w, M, p, h, 0.25, 1e-13, 500);
        const auto ver = northstar::oracle::verify_fsi_equilibrium(prob, w, M, p, h, 1e-11);

        const std::size_t n = static_cast<std::size_t>(n_nodes);
        if (w_out != nullptr) {
            std::memcpy(w_out, w.data(), n * sizeof(double));
        }
        if (p_field_out != nullptr) {
            std::memcpy(p_field_out, p.data(), n * sizeof(double));
        }
        if (h_out != nullptr) {
            std::memcpy(h_out, h.data(), n * sizeof(double));
        }
        if (residual_inf_out != nullptr) {
            *residual_inf_out = std::max({ver.fluid_residual_inf, ver.beam_residual_inf, ver.interface_consistency_err});
        }
        if (iters_out != nullptr) {
            *iters_out = st.iterations;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_airfoil_cl(
    int n_panels,
    double camber_m,
    double camber_p,
    double thickness_t,
    double alpha_deg,
    double* cp_out,
    double* cl_out,
    double* vn_res_out,
    double* kutta_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (n_panels < 16 || (n_panels % 2) != 0 ||
            !std::isfinite(camber_m) || camber_m < 0.0 || camber_m > 0.15 ||
            !std::isfinite(camber_p) || camber_p < 0.0 || camber_p >= 1.0 ||
            !std::isfinite(thickness_t) || thickness_t <= 0.0 || thickness_t >= 0.45 ||
            !std::isfinite(alpha_deg) || std::abs(alpha_deg) > 45.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_naca_airfoil(
            n_panels, camber_m, camber_p, thickness_t, alpha_deg, 1.0, 1.0);
        std::vector<double> gamma, Cp;
        const auto st = northstar::solvers::solve_v15_airfoil_panel(prob, gamma, Cp);
        if (!st.converged) {
            return -2;
        }
        const auto ver = northstar::oracle::verify_airfoil_panel(prob, gamma, Cp, st.C_L, 1e-11);

        if (cp_out != nullptr) {
            std::memcpy(cp_out, Cp.data(), Cp.size() * sizeof(double));
        }
        if (cl_out != nullptr) {
            *cl_out = st.C_L;
        }
        if (vn_res_out != nullptr) {
            *vn_res_out = ver.vn_residual_inf;
        }
        if (kutta_err_out != nullptr) {
            *kutta_err_out = ver.kutta_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_acoustic_wave_2d(
    int nx,
    int ny,
    int steps,
    double* p_out,
    double* energy_err_out,
    double* bc_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 16 || ny < 16 || steps < 1) {
            return -1;
        }
        const auto prob = northstar::oracle::make_ultrasonic_ndt_2d(nx, ny, steps, 0.50);
        std::vector<double> p_prev, p_curr;
        const auto st = northstar::solvers::solve_v16_acoustic_avx2_omp(prob, p_prev, p_curr);
        const auto ver = northstar::oracle::verify_acoustic_wave_2d(prob, p_prev, p_curr, 1e-11, 1e-13);

        if (p_out != nullptr) {
            std::memcpy(p_out, p_curr.data(), p_curr.size() * sizeof(double));
        }
        if (energy_err_out != nullptr) {
            *energy_err_out = ver.energy_rel_err;
        }
        if (bc_err_out != nullptr) {
            *bc_err_out = ver.dirichlet_bc_err_inf;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_lbm_poiseuille_2d(
    int nx,
    int ny,
    int steps,
    double nu,
    double u_max,
    double* ux_out,
    double* l2_err_out,
    double* mass_err_out,
    double* mlups_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 4 || ny < 8 || steps < 1 ||
            !std::isfinite(nu) || nu <= 0.0 ||
            !std::isfinite(u_max) || u_max <= 0.0 || u_max >= 0.25) {
            return -1;
        }
        const auto prob = northstar::oracle::make_lbm_poiseuille(nx, ny, steps, nu, u_max);
        std::vector<double> rho, ux, uy;
        const auto st = northstar::solvers::solve_v17_lbm_poiseuille_avx2_omp(prob, rho, ux, uy);
        const auto ver = northstar::oracle::verify_lbm_poiseuille(prob, rho, ux, uy);

        if (ux_out != nullptr) {
            std::memcpy(ux_out, ux.data(), ux.size() * sizeof(double));
        }
        if (l2_err_out != nullptr) {
            *l2_err_out = ver.l2_rel_err;
        }
        if (mass_err_out != nullptr) {
            *mass_err_out = ver.mass_rel_err;
        }
        if (mlups_out != nullptr) {
            *mlups_out = st.mlups;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_lbm_karman_2d(
    int nx,
    int ny,
    int steps,
    int transient_steps,
    double* strouhal_out,
    double* cd_mean_out,
    double* cl_rms_out,
    double* mlups_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 40 || ny < 20 || steps < 400 || transient_steps < 0 || transient_steps >= steps - 200) {
            return -1;
        }
        const auto prob = northstar::oracle::make_lbm_karman_re100(nx, ny, steps, transient_steps);
        std::vector<double> rho, ux, uy, cd_hist, cl_hist;
        const auto st = northstar::solvers::solve_v17_lbm_karman_avx2_omp(
            prob, rho, ux, uy, cd_hist, cl_hist);
        const auto ver = northstar::oracle::verify_lbm_karman(
            prob, rho, ux, uy, cd_hist, cl_hist);

        if (strouhal_out != nullptr) {
            *strouhal_out = ver.strouhal;
        }
        if (cd_mean_out != nullptr) {
            *cd_mean_out = ver.cd_mean;
        }
        if (cl_rms_out != nullptr) {
            *cl_rms_out = ver.cl_rms;
        }
        if (mlups_out != nullptr) {
            *mlups_out = st.mlups;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_buckling_column(
    int bc_type,
    int n_elems,
    double length,
    double E,
    double I,
    double* pcr_out,
    double* exact_pcr_out,
    double* eigen_res_out,
    double* analytical_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (bc_type < 0 || bc_type > 2 || n_elems < 4 ||
            !std::isfinite(length) || length <= 0.0 ||
            !std::isfinite(E) || E <= 0.0 ||
            !std::isfinite(I) || I <= 0.0) {
            return -1;
        }
        const auto bc = static_cast<northstar::oracle::ColumnBC>(bc_type);
        const auto prob = northstar::oracle::make_euler_column(bc, n_elems, length, E, I);
        std::vector<double> phi;
        const auto st = northstar::solvers::solve_v18_column_buckling(prob, phi, 3);
        if (st.critical_loads.empty()) {
            return -2;
        }
        const double lam = st.critical_loads[0];
        const auto ver = northstar::oracle::verify_buckling_column(prob, lam, phi);

        if (pcr_out != nullptr) {
            *pcr_out = lam;
        }
        if (exact_pcr_out != nullptr) {
            *exact_pcr_out = prob.exact_euler_pcr();
        }
        if (eigen_res_out != nullptr) {
            *eigen_res_out = ver.eigen_rel_res;
        }
        if (analytical_err_out != nullptr) {
            *analytical_err_out = ver.analytical_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_buckling_plate(
    int n_elems,
    double side,
    double thickness,
    double E,
    double nu,
    double* ncr_out,
    double* exact_ncr_out,
    double* eigen_res_out,
    double* analytical_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (n_elems < 2 ||
            !std::isfinite(side) || side <= 0.0 ||
            !std::isfinite(thickness) || thickness <= 0.0 ||
            !std::isfinite(E) || E <= 0.0 ||
            !std::isfinite(nu) || nu <= -0.5 || nu >= 0.5) {
            return -1;
        }
        const auto prob = northstar::oracle::make_kirchhoff_square_plate(
            n_elems, side, thickness, E, nu);
        std::vector<double> phi;
        const auto st = northstar::solvers::solve_v18_plate_buckling(prob, phi, 3);
        if (st.critical_loads.empty()) {
            return -2;
        }
        const double lam = st.critical_loads[0];
        const auto ver = northstar::oracle::verify_buckling_plate(prob, lam, phi);

        if (ncr_out != nullptr) {
            *ncr_out = lam;
        }
        if (exact_ncr_out != nullptr) {
            *exact_ncr_out = prob.exact_kirchhoff_ncr();
        }
        if (eigen_res_out != nullptr) {
            *eigen_res_out = ver.eigen_rel_res;
        }
        if (analytical_err_out != nullptr) {
            *analytical_err_out = ver.analytical_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_cht_3d_coldplate(
    int nx,
    int ny,
    int nz,
    int has_pin_fins,
    double total_power_w,
    double mass_flow_kg_s,
    double* T_out,
    double* T_max_out,
    double* T_out_bulk_out,
    double* rel_res_out,
    double* energy_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 8 || ny < 8 || nz < 6 || nz > 128 ||
            (has_pin_fins != 0 && has_pin_fins != 1) ||
            !std::isfinite(total_power_w) || total_power_w <= 0.0 ||
            !std::isfinite(mass_flow_kg_s) || mass_flow_kg_s <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_cht3d_coldplate(
            nx, ny, nz, has_pin_fins != 0, total_power_w, mass_flow_kg_s);
        std::vector<double> T;
        const auto st = northstar::solvers::solve_v19_cht3d_avx2_bicgstab(prob, T, 1e-11, 2000);
        const auto ver = northstar::oracle::verify_cht3d_pde(prob, T, 1e-10, 1e-10);

        if (T_out != nullptr) {
            std::memcpy(T_out, T.data(), T.size() * sizeof(double));
        }
        if (T_max_out != nullptr) {
            *T_max_out = ver.T_max;
        }
        if (T_out_bulk_out != nullptr) {
            *T_out_bulk_out = ver.T_out_bulk;
        }
        if (rel_res_out != nullptr) {
            *rel_res_out = ver.rel_residual_inf;
        }
        if (energy_err_out != nullptr) {
            *energy_err_out = ver.energy_balance_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_vibro_acoustic_sweep(
    int nx_e,
    int ny_e,
    double thickness,
    double eta_s,
    double f_min_hz,
    double f_max_hz,
    int n_freqs,
    double* spl_db_out,
    double* peak_spl_db_out,
    double* peak_freq_hz_out,
    double* max_rel_res_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx_e < 4 || ny_e < 3 ||
            !std::isfinite(thickness) || thickness <= 0.0 ||
            !std::isfinite(eta_s) || eta_s < 0.0 ||
            !std::isfinite(f_min_hz) || f_min_hz <= 0.0 ||
            !std::isfinite(f_max_hz) || f_max_hz <= f_min_hz ||
            n_freqs < 2) {
            return -1;
        }
        const auto prob =
            northstar::oracle::make_vibro_acoustic_cavity(nx_e, ny_e, thickness, eta_s, 0.005);
        const auto mat = northstar::oracle::assemble_vibro_acoustic_matrices(prob);
        const auto st = northstar::solvers::solve_v20_vibro_acoustic_sweep(
            prob, mat, f_min_hz, f_max_hz, n_freqs, true);

        if (spl_db_out != nullptr) {
            std::memcpy(spl_db_out, st.spl_db.data(), st.spl_db.size() * sizeof(double));
        }
        if (peak_spl_db_out != nullptr) {
            *peak_spl_db_out = st.peak_spl_db;
        }
        if (peak_freq_hz_out != nullptr) {
            *peak_freq_hz_out = st.peak_freq_hz;
        }
        if (max_rel_res_out != nullptr) {
            *max_rel_res_out = st.max_coupled_rel_res;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = st.all_oracle_pass ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_magnetostatics_3d(
    int nx,
    int ny,
    int nz,
    double current_A,
    double box_L_m,
    double* Bz_out,
    double* inductance_H_out,
    double* energy_B_out,
    double* poisson_res_out,
    double* div_B_err_out,
    double* energy_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 9 || ny < 9 || nz < 9 ||
            !std::isfinite(current_A) || current_A <= 0.0 ||
            !std::isfinite(box_L_m) || box_L_m <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_busbar_loop_3d(nx, ny, nz, current_A, box_L_m);
        std::vector<double> Ax, Ay, Az, Bx, By, Bz;
        const auto st = northstar::solvers::solve_v21_mag3d_avx2_rbsor(
            prob, Ax, Ay, Az, Bx, By, Bz, 1e-11, 10000);
        const auto ver = northstar::oracle::verify_magnetostatics_3d(
            prob, Ax, Ay, Az, Bx, By, Bz);

        if (Bz_out != nullptr) {
            std::memcpy(Bz_out, Bz.data(), Bz.size() * sizeof(double));
        }
        if (inductance_H_out != nullptr) {
            *inductance_H_out = ver.inductance_H;
        }
        if (energy_B_out != nullptr) {
            *energy_B_out = ver.energy_B;
        }
        if (poisson_res_out != nullptr) {
            *poisson_res_out = ver.poisson_rel_res_inf;
        }
        if (div_B_err_out != nullptr) {
            *div_B_err_out = ver.div_B_rel_inf;
        }
        if (energy_err_out != nullptr) {
            *energy_err_out = ver.energy_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_fracture_j_integral(
    double a_over_W,
    int nx,
    int ny,
    double sigma_0_Pa,
    double K_IC_Pa,
    double* J_rings_out,
    double* KI_MPa_sqrt_m_out,
    double* KI_exact_MPa_sqrt_m_out,
    double* J_path_spread_out,
    double* safety_factor_out,
    double* paris_cycles_out,
    double* eq_res_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (!std::isfinite(a_over_W) || a_over_W <= 0.10 || a_over_W >= 0.70 ||
            nx < 20 || ny < 24 ||
            !std::isfinite(sigma_0_Pa) || sigma_0_Pa <= 0.0 ||
            !std::isfinite(K_IC_Pa) || K_IC_Pa <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_sent_fracture_2d(
            a_over_W, nx, ny, 1.0, 2.0, sigma_0_Pa, 210.0e9, 0.30, K_IC_Pa);
        std::vector<double> u;
        const auto st = northstar::solvers::solve_v22_fracture_2d(prob, u);
        const auto ver = northstar::oracle::verify_fracture_2d(
            prob, u, st.J_rings, st.KI_MPa_sqrt_m, st.paris_cycles);

        if (J_rings_out != nullptr) {
            J_rings_out[0] = st.J_rings[0];
            J_rings_out[1] = st.J_rings[1];
            J_rings_out[2] = st.J_rings[2];
        }
        if (KI_MPa_sqrt_m_out != nullptr) {
            *KI_MPa_sqrt_m_out = st.KI_MPa_sqrt_m;
        }
        if (KI_exact_MPa_sqrt_m_out != nullptr) {
            *KI_exact_MPa_sqrt_m_out = st.KI_exact_MPa_sqrt_m;
        }
        if (J_path_spread_out != nullptr) {
            *J_path_spread_out = ver.J_path_spread;
        }
        if (safety_factor_out != nullptr) {
            *safety_factor_out = st.safety_factor;
        }
        if (paris_cycles_out != nullptr) {
            *paris_cycles_out = st.paris_cycles;
        }
        if (eq_res_out != nullptr) {
            *eq_res_out = ver.equilibrium_rel_res_inf;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_natural_convection_2d(
    int nx,
    int ny,
    double Ra,
    double Pr,
    double* theta_out,
    double* psi_out,
    double* nu_hot_out,
    double* nu_cold_out,
    double* nu_avg_out,
    double* psi_max_out,
    double* poisson_res_out,
    double* vorticity_res_out,
    double* energy_res_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 17 || ny < 17 ||
            !std::isfinite(Ra) || Ra <= 0.0 ||
            !std::isfinite(Pr) || Pr <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_natural_convection_2d(nx, ny, Ra, Pr);
        std::vector<double> psi, omega, theta;
        const double tol = (Ra >= 5.0e4) ? 5.0e-10 : 1.0e-10;
        const auto st = northstar::solvers::solve_v23_natural_convection_avx2(
            prob, psi, omega, theta, tol, 40000);
        const auto ver = northstar::oracle::verify_natural_convection_2d(prob, psi, omega, theta);

        if (theta_out != nullptr) {
            std::memcpy(theta_out, theta.data(), theta.size() * sizeof(double));
        }
        if (psi_out != nullptr) {
            std::memcpy(psi_out, psi.data(), psi.size() * sizeof(double));
        }
        if (nu_hot_out != nullptr) {
            *nu_hot_out = ver.nu_hot;
        }
        if (nu_cold_out != nullptr) {
            *nu_cold_out = ver.nu_cold;
        }
        if (nu_avg_out != nullptr) {
            *nu_avg_out = ver.nu_avg;
        }
        if (psi_max_out != nullptr) {
            *psi_max_out = ver.psi_max_abs;
        }
        if (poisson_res_out != nullptr) {
            *poisson_res_out = ver.poisson_res_inf;
        }
        if (vorticity_res_out != nullptr) {
            *vorticity_res_out = ver.vorticity_res_inf;
        }
        if (energy_res_out != nullptr) {
            *energy_res_out = ver.energy_res_inf;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_elastodynamics_3d(
    int nx,
    int ny,
    int nz,
    int steps,
    double E_Pa,
    double nu,
    double rho,
    double* vx_out,
    double* c_P_meas_out,
    double* c_S_meas_out,
    double* c_P_exact_out,
    double* c_S_exact_out,
    double* energy_drift_out,
    double* mcells_per_sec_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 16 || ny < 16 || nz < 16 || steps < 2 ||
            !std::isfinite(E_Pa) || E_Pa <= 0.0 ||
            !std::isfinite(nu) || nu <= -0.99 || nu >= 0.499 ||
            !std::isfinite(rho) || rho <= 0.0) {
            return -1;
        }
        const auto prob = northstar::oracle::make_elastodynamics_3d(
            nx, ny, nz, 0.01, E_Pa, nu, rho, 0.45);
        const auto wm = northstar::solvers::measure_v24_wave_speeds(prob);
        northstar::oracle::Elastodynamics3DFields fields;
        const auto st = northstar::solvers::solve_v24_elastodynamics_avx2(
            prob, fields, steps, true);
        const auto ver = northstar::oracle::verify_elastodynamics_3d(
            prob, wm.c_P_measured, wm.c_S_measured, st.energy_history, fields, 0.0);

        if (vx_out != nullptr) {
            std::memcpy(vx_out, fields.vx.data(), fields.vx.size() * sizeof(double));
        }
        if (c_P_meas_out != nullptr) {
            *c_P_meas_out = ver.c_P_measured;
        }
        if (c_S_meas_out != nullptr) {
            *c_S_meas_out = ver.c_S_measured;
        }
        if (c_P_exact_out != nullptr) {
            *c_P_exact_out = ver.c_P_exact;
        }
        if (c_S_exact_out != nullptr) {
            *c_S_exact_out = ver.c_S_exact;
        }
        if (energy_drift_out != nullptr) {
            *energy_drift_out = ver.energy_max_rel_drift;
        }
        if (mcells_per_sec_out != nullptr) {
            *mcells_per_sec_out = st.mcells_per_sec;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_j2_plasticity_2d(
    int nr,
    int ntheta,
    double r_inner_mm,
    double r_outer_mm,
    double pressure_MPa,
    double sigma_y0_MPa,
    double H_MPa,
    double* max_von_mises_MPa_out,
    double* max_eq_plastic_strain_out,
    double* plastic_radius_fem_mm_out,
    double* plastic_radius_exact_mm_out,
    double* equilibrium_res_out,
    double* max_yield_violation_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nr < 8 || ntheta < 8 ||
            !std::isfinite(r_inner_mm) || r_inner_mm <= 0.0 ||
            !std::isfinite(r_outer_mm) || r_outer_mm <= r_inner_mm ||
            !std::isfinite(pressure_MPa) || pressure_MPa <= 0.0 ||
            !std::isfinite(sigma_y0_MPa) || sigma_y0_MPa <= 0.0 ||
            !std::isfinite(H_MPa) || H_MPa < 0.0) {
            return -1;
        }
        const double plim = northstar::oracle::lame_hill_limit_pressure(
            r_inner_mm, r_outer_mm, sigma_y0_MPa);
        if (H_MPa == 0.0 && pressure_MPa >= plim * 0.98) {
            return -2;
        }
        const auto prob = northstar::oracle::make_thick_cylinder_j2_2d(
            nr, ntheta, r_inner_mm, r_outer_mm, pressure_MPa,
            210000.0, 0.30, sigma_y0_MPa, H_MPa);
        std::vector<double> u;
        std::vector<northstar::oracle::J2GaussState> gps;
        const auto st = northstar::solvers::solve_v25_j2_plasticity_2d(
            prob, u, gps, 12, 1.0e-11, 25);
        const auto ver = northstar::oracle::verify_j2_plasticity_2d(prob, u, gps);

        if (max_von_mises_MPa_out != nullptr) {
            *max_von_mises_MPa_out = ver.max_von_mises_MPa;
        }
        if (max_eq_plastic_strain_out != nullptr) {
            *max_eq_plastic_strain_out = ver.max_eq_plastic_strain;
        }
        if (plastic_radius_fem_mm_out != nullptr) {
            *plastic_radius_fem_mm_out = ver.plastic_radius_fem_mm;
        }
        if (plastic_radius_exact_mm_out != nullptr) {
            *plastic_radius_exact_mm_out = ver.plastic_radius_exact_mm;
        }
        if (equilibrium_res_out != nullptr) {
            *equilibrium_res_out = ver.equilibrium_res_inf;
        }
        if (max_yield_violation_out != nullptr) {
            *max_yield_violation_out = ver.max_yield_violation;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

int ns_cae_joule_electrothermal_2d(
    int nx,
    int ny,
    int has_constriction,
    double target_current_A,
    double alpha_T,
    double* V_out,
    double* T_out,
    double* current_A_out,
    double* P_joule_W_out,
    double* T_max_C_out,
    double* current_res_out,
    double* heat_res_out,
    double* energy_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out) {
    try {
        if (nx < 16 || ny < 8 ||
            (has_constriction != 0 && has_constriction != 1) ||
            !std::isfinite(target_current_A) || target_current_A <= 0.0 ||
            !std::isfinite(alpha_T) || alpha_T < 0.0) {
            return -1;
        }
        auto prob = (has_constriction != 0)
            ? northstar::oracle::make_constricted_busbar_2d(
                  nx, ny, 0.20, 0.04, 0.002, 0.062, 0.35, 0.65, 0.50,
                  5.8e7, alpha_T, 390.0, 25.0)
            : northstar::oracle::make_uniform_busbar_2d(
                  nx, ny, 0.20, 0.04, 0.002, 0.046,
                  5.8e7, alpha_T, 390.0, 25.0);
        std::vector<double> V, T;
        northstar::solvers::calibrate_v26_voltage_for_current(prob, target_current_A, V, T);
        const auto st = northstar::solvers::solve_v26_joule_avx2_omp(prob, V, T, 1.0e-12, 40, 6000);
        const auto ver = northstar::oracle::verify_joule_electrothermal_2d(prob, V, T, 0.0);

        if (V_out != nullptr) {
            std::memcpy(V_out, V.data(), V.size() * sizeof(double));
        }
        if (T_out != nullptr) {
            std::memcpy(T_out, T.data(), T.size() * sizeof(double));
        }
        if (current_A_out != nullptr) {
            *current_A_out = ver.current_in_A;
        }
        if (P_joule_W_out != nullptr) {
            *P_joule_W_out = ver.P_joule_W;
        }
        if (T_max_C_out != nullptr) {
            *T_max_C_out = ver.T_max_C;
        }
        if (current_res_out != nullptr) {
            *current_res_out = ver.current_res_inf;
        }
        if (heat_res_out != nullptr) {
            *heat_res_out = ver.heat_res_inf;
        }
        if (energy_err_out != nullptr) {
            *energy_err_out = ver.energy_conservation_rel_err;
        }
        if (elapsed_ms_out != nullptr) {
            *elapsed_ms_out = st.elapsed_ms;
        }
        if (oracle_pass_out != nullptr) {
            *oracle_pass_out = ver.passed ? 1 : 0;
        }
        return 0;
    } catch (...) {
        return -99;
    }
}

} // extern "C"
