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

/* Library semantic version string (e.g. "5.0.0") */
NS_CAE_API const char* ns_cae_version(void);

/* Binary C ABI version integer (5 for v5.0.0) */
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

#ifdef __cplusplus
}
#endif

#endif /* NORTHSTAR_CAE_CABI_H */
