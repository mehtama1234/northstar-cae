#ifndef NORTHSTAR_CAE_CABI_H
#define NORTHSTAR_CAE_CABI_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(__GNUC__) || defined(__clang__)
#define NS_CAE_API __attribute__((visibility("default")))
#else
#define NS_CAE_API
#endif

/* Library semantic version string (e.g. "11.0.0") */
NS_CAE_API const char* ns_cae_version(void);

/* Binary C ABI version integer (11 for v11.0.0; backwards-compatible with v5–v10) */
NS_CAE_API int ns_cae_abi_version(void);

/*
 * 2D AI GPU Cold-Plate Thermal Multigrid Solver (v2 AVX2+FMA+OpenMP FMG)
 *   nx, ny: grid dimensions (>= 5, odd preferred for geometric multigrid)
 *   tol:    target discrete PDE residual (e.g. 1e-12)
 *   T_out:  optional caller buffer of length nx * ny (deg C), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_thermal_mg_2d(
    int nx,
    int ny,
    double tol,
    double* T_out,
    double* residual_inf_out,
    double* T_max_out,
    double* elapsed_ms_out,
    int* oracle_pass_out);

/*
 * 1D Compressible Euler Sod Shock-Tube Solver (v10 AVX2+OpenMP MUSCL-HLLC)
 *   n_cells: number of finite-volume cells (>= 20)
 *   t_final: final simulation time (> 0, e.g. 0.20)
 *   rho_out, p_out, u_out: optional caller buffers of length n_cells, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_euler_sod_1d(
    int n_cells,
    double t_final,
    double* rho_out,
    double* p_out,
    double* u_out,
    double* mass_err_out,
    double* l1_rho_out,
    double* elapsed_ms_out,
    int* oracle_pass_out);

/*
 * 2D Electromagnetic Maxwell Yee-Grid FDTD Solver (v11 AVX2+FMA+OpenMP)
 *   nx, ny: grid dimensions (>= 16)
 *   steps:  number of leapfrog time steps (>= 1)
 *   Ez_out: optional caller buffer of length nx * ny, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_maxwell_fdtd_2d(
    int nx,
    int ny,
    int steps,
    double* Ez_out,
    double* energy_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out);

/*
 * 1D Coupled Fluid-Structure Interaction (FSI) Micro-Channel Solver (v13 Aitken)
 *   n_nodes: number of channel nodes (>= 5)
 *   p_in, p_out: inlet/outlet coolant pressure (Pa)
 *   h0: undeformed channel gap (m, > 0)
 *   EI: beam flexural rigidity per unit width (N*m, > 0)
 *   w_out, p_field_out, h_out: optional caller buffers of length n_nodes, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_fsi_channel(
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
    int* oracle_pass_out);

/*
 * 2D Airfoil Vortex-Panel Potential Flow Solver (v15 Linear-Vortex Panel)
 *   n_panels: even number of airfoil panels (>= 16, e.g. 120)
 *   camber_m: max camber / chord (0.00 for NACA 0012, 0.02 for NACA 2412)
 *   camber_p: location of max camber / chord (0.00 or 0.40)
 *   thickness_t: max thickness / chord (e.g. 0.12)
 *   alpha_deg: angle of attack in degrees (e.g. 4.0)
 *   cp_out: optional caller buffer of length n_panels, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_airfoil_cl(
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
    int* oracle_pass_out);

/*
 * 2D Acoustic / Ultrasonic NDT Wave Equation Solver (v16 AVX2+FMA+OpenMP)
 *   nx, ny: grid dimensions (>= 16)
 *   steps:  number of leapfrog time steps (>= 1)
 *   p_out:  optional caller buffer of length nx * ny (final pressure field), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_acoustic_wave_2d(
    int nx,
    int ny,
    int steps,
    double* p_out,
    double* energy_err_out,
    double* bc_err_out,
    double* elapsed_ms_out,
    int* oracle_pass_out);

/*
 * 2D D2Q9 Lattice-Boltzmann Poiseuille Channel Flow Solver (v17 AVX2+OpenMP TRT)
 *   nx, ny: grid dimensions (nx >= 4, ny >= 8)
 *   steps:  number of LBM timesteps (>= 1)
 *   nu:     kinematic viscosity in lattice units (> 0)
 *   u_max:  target centerline velocity (> 0, < 0.2)
 *   ux_out: optional caller buffer of length nx * ny, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_lbm_poiseuille_2d(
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
    int* oracle_pass_out);

/*
 * 2D D2Q9 Lattice-Boltzmann Re=100 Karman Vortex Street Solver (v17 AVX2+OpenMP TRT)
 *   nx, ny: grid dimensions (nx >= 40, ny >= 20)
 *   steps:  total LBM timesteps (>= 400)
 *   transient_steps: initial transient steps excluded from St/Cd/Cl statistics
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_lbm_karman_2d(
    int nx,
    int ny,
    int steps,
    int transient_steps,
    double* strouhal_out,
    double* cd_mean_out,
    double* cl_rms_out,
    double* mlups_out,
    double* elapsed_ms_out,
    int* oracle_pass_out);

/*
 * 1D Euler-Bernoulli Column Buckling Eigenvalue Solver (v18 Cholesky Subspace)
 *   bc_type: 0 = Pinned-Pinned (K=1), 1 = Fixed-Free (K=2), 2 = Fixed-Fixed (K=0.5)
 *   n_elems: number of Hermite cubic elements (>= 4)
 *   length, E, I: column length (m), Young's modulus (Pa), moment of inertia (m^4)
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_buckling_column(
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
    int* oracle_pass_out);

/*
 * 2D Simply-Supported Kirchhoff Square Plate Buckling Solver (v18 BFS C^1 Bicubic)
 *   n_elems: elements per side (>= 2)
 *   side, thickness, E, nu: plate side (m), thickness (m), modulus (Pa), Poisson ratio
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_buckling_plate(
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
    int* oracle_pass_out);

/*
 * 3D Conjugate Heat Transfer (CHT) Pin-Fin Liquid-Cooled Cold-Plate Solver (v19 AVX2+OMP BiCGSTAB)
 *   nx, ny, nz: 3D Cartesian grid dimensions (nx >= 8, ny >= 8, 6 <= nz <= 128)
 *   has_pin_fins: 0 = flat copper baseplate, 1 = 3D copper pin-fin array
 *   total_power_w: bottom GPU die thermal load in Watts (> 0, e.g. 1000.0)
 *   mass_flow_kg_s: liquid coolant mass flow rate in kg/s (> 0, e.g. 0.06)
 *   T_out: optional caller buffer of length nx * ny * nz (deg C), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_cht_3d_coldplate(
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
    int* oracle_pass_out);

/*
 * Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity Sweep (v20 Banded LU + OpenMP)
 *   nx_e, ny_e: Q2 cavity & Hermite plate element counts (nx_e >= 4, ny_e >= 3)
 *   thickness: flexible aluminum panel thickness in meters (> 0, e.g. 0.007)
 *   eta_s: structural hysteretic loss factor (>= 0, e.g. 0.015)
 *   f_min_hz, f_max_hz: frequency sweep bounds in Hz (0 < f_min_hz < f_max_hz)
 *   n_freqs: number of frequencies in sweep (>= 2, e.g. 64)
 *   spl_db_out: optional caller buffer of length n_freqs (dB re 20 uPa), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_vibro_acoustic_sweep(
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
    int* oracle_pass_out);

/*
 * 3D Magnetostatic Busbar & Coil Solver (v21 AVX2+FMA+OpenMP Red-Black SOR)
 *   nx, ny, nz: 3D Cartesian grid dimensions (>= 9, odd preferred)
 *   current_A:  DC busbar loop current in Amperes (> 0, e.g. 1000.0)
 *   box_L_m:    PEC enclosure side length in meters (> 0, e.g. 0.24)
 *   Bz_out:     optional caller buffer of length nx * ny * nz (Tesla), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_magnetostatics_3d(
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
    int* oracle_pass_out);

/*
 * 2D LEFM Crack-Tip Stress Intensity (K_I), 3-Ring Domain J-Integral & Paris Fatigue Solver (v22)
 *   a_over_W:   crack-length-to-width ratio in (0.10, 0.70) (e.g. 0.30)
 *   nx, ny:     Q4 FEM mesh dimensions (nx >= 20, ny >= 24)
 *   sigma_0_Pa: remote uniform tensile stress in Pascals (> 0, e.g. 25e6)
 *   K_IC_Pa:    plane-strain fracture toughness in Pa*sqrt(m) (> 0, e.g. 60e6)
 *   J_rings_out: optional caller buffer of length 3 (J/m^2 for rings 1..3), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_fracture_j_integral(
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
    int* oracle_pass_out);

/*
 * 2D Natural-Convection Boussinesq Cavity Solver (v23 AVX2+OpenMP De Vahl Davis)
 *   nx, ny: grid dimensions (>= 17, e.g. 41 or 65)
 *   Ra:     Rayleigh number (> 0, e.g. 1e3, 1e4, 1e5)
 *   Pr:     Prandtl number (> 0, e.g. 0.71 for air)
 *   theta_out, psi_out: optional caller buffers of length nx * ny, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_natural_convection_2d(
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
    int* oracle_pass_out);

/*
 * 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Solver (v24 AVX2+FMA+OpenMP Virieux)
 *   nx, ny, nz: 3D periodic solid block dimensions (>= 16, e.g. 32x32x32)
 *   steps:      number of leapfrog time steps (>= 2, e.g. 200)
 *   E_Pa:       Young's modulus in Pascals (> 0, e.g. 69e9 for Al 6061-T6)
 *   nu:         Poisson's ratio in (-0.99, 0.499) (e.g. 0.33)
 *   rho:        Mass density in kg/m^3 (> 0, e.g. 2700.0)
 *   vx_out:     optional caller buffer of length nx * ny * nz (m/s), or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_elastodynamics_3d(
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
    int* oracle_pass_out);

/*
 * 2D Plane-Strain von Mises J2 Elasto-Plasticity FEM Solver (v25 Lame-Hill Thick Cylinder)
 *   nr, ntheta:     radial and angular Q4 elements (nr >= 8, ntheta >= 8)
 *   r_inner_mm:     inner bore radius in mm (> 0, e.g. 100.0)
 *   r_outer_mm:     outer radius in mm (> r_inner_mm, e.g. 200.0)
 *   pressure_MPa:   internal bore pressure in MPa (> 0, e.g. 165.0)
 *   sigma_y0_MPa:   initial von Mises yield stress in MPa (> 0, e.g. 250.0)
 *   H_MPa:          linear isotropic hardening modulus in MPa (>= 0, e.g. 0.0 or 5000.0)
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_j2_plasticity_2d(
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
    int* oracle_pass_out);

/*
 * 2D Coupled Electro-Thermal Joule-Heating PDE Solver (v26 AVX2+FMA Line-PCG)
 *   nx, ny:             grid dimensions (nx >= 16, ny >= 8)
 *   has_constriction:   0 = uniform 1D busbar, 1 = 50% constriction neck busbar
 *   target_current_A:   target DC busbar current in Amperes (> 0, e.g. 1000.0)
 *   alpha_T:            resistivity temperature coeff in 1/K (>= 0, e.g. 0.00393 for Cu)
 *   V_out, T_out:       optional caller buffers of length nx * ny, or NULL
 *   Returns 0 on success, negative error code on invalid arguments or failure.
 */
NS_CAE_API int ns_cae_joule_electrothermal_2d(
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
    int* oracle_pass_out);

#ifdef __cplusplus
}
#endif

#endif /* NORTHSTAR_CAE_CABI_H */
