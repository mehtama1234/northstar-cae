#include "../oracle/cfd_modal_oracle.hpp"
#include "../solvers/v3_adjoint_topo_opt.hpp"
#include "../solvers/v4_cfd_navier_stokes.hpp"
#include "../solvers/v5_thermal_3d_multigrid.hpp"
#include "../solvers/v6_structural_modal.hpp"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

using namespace northstar::oracle;
using namespace northstar::solvers;

namespace {

struct Thermal3DRow {
    int n = 0;
    Thermal3DSolveStats v0{};
    Thermal3DVerificationResult v0_ver{};
    Thermal3DSolveStats v5{};
    Thermal3DVerificationResult v5_ver{};
    double speedup = 0.0;
    std::vector<double> T_final;
};

std::string fmt_sci(double v) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(3) << v;
    return oss.str();
}

void write_json_vec(std::ofstream& out, const std::vector<double>& v, int prec) {
    out << "[";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i > 0) out << ",";
        out << std::fixed << std::setprecision(prec) << v[i];
    }
    out << "]";
}

void write_json_2d(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int sx,
    int sy,
    int prec) {
    out << "[";
    bool fr = true;
    for (int j = 0; j < ny; j += sy) {
        if (!fr) out << ",";
        fr = false;
        out << "[";
        bool fc = true;
        for (int i = 0; i < nx; i += sx) {
            if (!fc) out << ",";
            fc = false;
            out << std::fixed << std::setprecision(prec)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

} // namespace

int main(int argc, char** argv) {
    bool smoke_mode = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--smoke") {
            smoke_mode = true;
        }
    }

    int omp_threads = 1;
#if defined(_OPENMP)
    omp_threads = omp_get_max_threads();
#endif

    std::cout << "========================================================================\n";
    std::cout << " NorthStar-CAE v2.0.0 — CFD, 3D Thermal Multigrid & Structural Modal\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: v4 2D Incompressible Navier-Stokes Lid-Driven Cavity (Re = 100)
    // ------------------------------------------------------------------------
    std::cout << "[1/3] v4 2D Incompressible Navier-Stokes Lid-Driven Cavity (Re=100, Chorin + AVX2 MG)\n";
    std::cout << "------------------------------------------------------------------------\n";

    const int cfd_n = smoke_mode ? 17 : 65;
    LidCavityProblem cfd_prob{};
    cfd_prob.nx = cfd_n;
    cfd_prob.ny = cfd_n;
    cfd_prob.Re = 100.0;
    cfd_prob.u_lid = 1.0;

    const auto cfd_res = solve_v4_cfd_lid_cavity(cfd_prob, 5e-6, smoke_mode ? 4000 : 12000);
    const auto& cv = cfd_res.oracle_check;

    // Ghia-Ghia-Shin (1982) Re=100 benchmark reference:
    // u_min = -0.21090, v_max = +0.17527, v_min = -0.24533, vortex = (0.6172, 0.7344)
    std::cout << "  Grid: " << cfd_n << "x" << cfd_n << " MAC | Re=" << cfd_prob.Re
              << " | Steps: " << cfd_res.time_steps
              << " | Total MG V-cycles: " << cfd_res.total_mg_cycles
              << " | Time: " << std::fixed << std::setprecision(2) << cfd_res.elapsed_ms << " ms\n";
    std::cout << "  Max ||div(u,v)||_inf (all steps): " << fmt_sci(cfd_res.max_div_all_steps)
              << " | Final ||div||_inf: " << fmt_sci(cv.div_inf) << "\n";
    std::cout << "  Momentum Residual: ||Ru||=" << fmt_sci(cv.mom_u_inf)
              << " | ||Rv||=" << fmt_sci(cv.mom_v_inf)
              << " | Wall Normal BC err=" << fmt_sci(cv.bc_normal_err) << "\n";
    std::cout << "  Centerline Physics vs Ghia-Ghia-Shin (Re=100):\n";
    std::cout << "    u_min(x=0.5): " << std::setprecision(5) << cv.u_centerline_min
              << " (Ghia ref: -0.21090)\n";
    std::cout << "    v_max(y=0.5): " << cv.v_centerline_max
              << " (Ghia ref: +0.17527) | v_min: " << cv.v_centerline_min
              << " (Ghia ref: -0.24533)\n";
    std::cout << "    Primary Vortex Center: (" << std::setprecision(4) << cv.vortex_x
              << ", " << cv.vortex_y << ") (Ghia ref: (0.6172, 0.7344))\n";
    std::cout << "  Frozen v2 CFD Oracle: " << (cv.passed ? "PASS" : "FAIL") << "\n";

    if (!cv.passed || cfd_res.max_div_all_steps >= 1e-11) {
        std::cerr << "[ERROR] v4 CFD solver failed frozen v2 oracle!\n";
        all_ok = false;
    }
    if (!smoke_mode) {
        // Verify close physical agreement with Ghia-Ghia-Shin (1982) Re=100
        if (std::abs(cv.u_centerline_min - (-0.21090)) > 0.015 ||
            std::abs(cv.vortex_x - 0.6172) > 0.03 ||
            std::abs(cv.vortex_y - 0.7344) > 0.03) {
            std::cerr << "[ERROR] v4 CFD physics deviated from Ghia-Ghia-Shin Re=100!\n";
            all_ok = false;
        }
    }

    // Pressure-Poisson standalone speedup benchmark: v0 scalar SOR vs v4 AVX2+MG
    const std::vector<int> pp_grids = smoke_mode ? std::vector<int>{33} : std::vector<int>{65, 129};
    std::vector<PressurePoissonBenchResult> pp_rows;
    std::cout << "\n  Pressure-Poisson Speedup (v0 Scalar SOR vs v4 AVX2+Multigrid, tol=1e-12):\n";
    for (int gn : pp_grids) {
        const auto ppr = benchmark_pressure_poisson(gn, gn, 1e-12);
        std::cout << "    " << gn << "x" << gn << ": v0 SOR=" << std::fixed << std::setprecision(2)
                  << ppr.v0_sor_ms << " ms (" << ppr.v0_sor_iters << " iters) | v4 MG="
                  << ppr.v4_mg_ms << " ms (" << ppr.v4_mg_cycles << " V-cyc) | Speedup="
                  << std::setprecision(1) << ppr.speedup_vs_v0 << "x | v4 ||r||="
                  << fmt_sci(ppr.v4_res_inf) << "\n";
        if (ppr.v4_res_inf >= 1e-11) {
            std::cerr << "[ERROR] Pressure-Poisson v4 residual failed!\n";
            all_ok = false;
        }
        pp_rows.push_back(ppr);
    }

    // ------------------------------------------------------------------------
    // Part 2: v5 3D Multi-Die AI Chiplet Thermal Solver (33^3 & 65^3)
    // ------------------------------------------------------------------------
    std::cout << "\n[2/3] v5 3D-Stacked AI Chiplet Thermal Solver (v0 3D SOR vs v5 AVX2+Z-Line MG)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const std::vector<int> grids_3d = smoke_mode ? std::vector<int>{17} : std::vector<int>{33, 65};
    std::vector<Thermal3DRow> rows_3d;

    std::cout << std::left << std::setw(12) << "3D Grid"
              << std::setw(10) << "Nodes"
              << std::setw(14) << "v0 SOR (ms)"
              << std::setw(14) << "v5 MG (ms)"
              << std::setw(11) << "v5 / v0"
              << std::setw(12) << "v5 ||r||"
              << std::setw(12) << "Energy Bal"
              << "T_max (C)\n";

    for (int n : grids_3d) {
        const auto prob3d = make_3d_chiplet_stack(n, n, n);
        Thermal3DRow row{};
        row.n = n;

        std::vector<double> T0;
        row.v0 = solve_v0_3d_scalar_sor(prob3d, T0, 8e-13, 25000);
        row.v0_ver = verify_thermal_3d_pde(prob3d, T0);

        std::vector<double> T5;
        row.v5 = solve_v5_3d_avx2_multigrid(prob3d, T5, 8e-13, 50, true);
        row.v5_ver = verify_thermal_3d_pde(prob3d, T5);

        row.speedup = row.v0.elapsed_ms / std::max(row.v5.elapsed_ms, 1e-6);
        row.T_final = std::move(T5);

        std::cout << std::left << std::setw(12)
                  << (std::to_string(n) + "x" + std::to_string(n) + "x" + std::to_string(n))
                  << std::setw(10) << (n * n * n)
                  << std::fixed << std::setprecision(2)
                  << std::setw(14) << row.v0.elapsed_ms
                  << std::setw(14) << row.v5.elapsed_ms
                  << std::setw(11) << (std::to_string(static_cast<int>(std::round(row.speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v5_ver.residual_inf)
                  << std::setw(12) << fmt_sci(row.v5_ver.energy_balance_rel_err)
                  << std::setprecision(2) << row.v5_ver.T_max << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v5_ver.passed) {
            std::cerr << "[ERROR] Frozen v2 3D thermal oracle REJECTED " << n << "^3!\n";
            all_ok = false;
        }
        if (!smoke_mode && n >= 65 && row.speedup < 20.0) {
            std::cerr << "[ERROR] v5 3D Multigrid speedup < 20x on 65x65x65 (" << row.speedup << "x)\n";
            all_ok = false;
        }
        rows_3d.push_back(std::move(row));
    }

    // ------------------------------------------------------------------------
    // Part 3: v6 2D Structural Modal Vibration (Uniform vs Topology-Optimized MBB)
    // ------------------------------------------------------------------------
    std::cout << "\n[3/3] v6 2D Structural Modal Vibration (Subspace Iteration + SSOR-PCG)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int mbb_nx = smoke_mode ? 24 : 60;
    const int mbb_ny = smoke_mode ? 8 : 20;
    const int mbb_iters = smoke_mode ? 15 : 70;

    // Run v3 structural topology optimization to obtain optimal 50% mass layout
    const auto topo = run_mbb_structural_topo_opt(mbb_nx, mbb_ny, 0.50, mbb_iters, 1.8);

    ModalProblem mp{};
    mp.elast = make_mbb_beam(mbb_nx, mbb_ny, 0.50);
    mp.rho_mass = 1.0;
    mp.mass_min = 1e-6;
    mp.lumped_mass = false;

    const std::vector<double> rho_uniform(static_cast<std::size_t>(mp.elast.nelem()), 0.50);
    const auto mod_uni = solve_v6_structural_modal(mp, rho_uniform, 3, 1e-10, 40);
    const auto mod_opt = solve_v6_structural_modal(mp, topo.rho, 3, 1e-10, 40);

    const double omega1_gain_pct =
        100.0 * (mod_opt.angular_frequencies[0] - mod_uni.angular_frequencies[0]) /
        std::max(mod_uni.angular_frequencies[0], 1e-30);
    const double lambda1_gain_pct =
        100.0 * (mod_opt.eigenvalues[0] - mod_uni.eigenvalues[0]) /
        std::max(mod_uni.eigenvalues[0], 1e-30);

    std::cout << "  Mesh: " << mbb_nx << "x" << mbb_ny << " Q4 (" << mp.elast.ndof()
              << " DOFs, consistent mass, V=50%)\n";
    std::cout << "  Uniform Beam (rho=0.50):    time=" << std::fixed << std::setprecision(2)
              << mod_uni.elapsed_ms << " ms (" << mod_uni.subspace_iters << " sub iters)\n";
    std::cout << "    omega = [" << std::setprecision(5)
              << mod_uni.angular_frequencies[0] << ", "
              << mod_uni.angular_frequencies[1] << ", "
              << mod_uni.angular_frequencies[2] << "]\n";
    std::cout << "    Oracle: rel_res=" << fmt_sci(mod_uni.oracle_check.max_eigen_rel_res)
              << " | M-ortho=" << fmt_sci(mod_uni.oracle_check.max_ortho_err)
              << " -> " << (mod_uni.oracle_check.passed ? "PASS" : "FAIL") << "\n";

    std::cout << "  Optimized MBB (v3 SIMP):    time=" << std::fixed << std::setprecision(2)
              << mod_opt.elapsed_ms << " ms (" << mod_opt.subspace_iters << " sub iters)\n";
    std::cout << "    omega = [" << std::setprecision(5)
              << mod_opt.angular_frequencies[0] << ", "
              << mod_opt.angular_frequencies[1] << ", "
              << mod_opt.angular_frequencies[2] << "]\n";
    std::cout << "    Oracle: rel_res=" << fmt_sci(mod_opt.oracle_check.max_eigen_rel_res)
              << " | M-ortho=" << fmt_sci(mod_opt.oracle_check.max_ortho_err)
              << " -> " << (mod_opt.oracle_check.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Fundamental Frequency Gain: omega_1 +" << std::setprecision(2)
              << omega1_gain_pct << "% (lambda_1 +" << lambda1_gain_pct << "%)\n";

    if (!mod_uni.oracle_check.passed || !mod_opt.oracle_check.passed ||
        mod_opt.angular_frequencies[0] <= mod_uni.angular_frequencies[0]) {
        std::cerr << "[ERROR] v6 Structural Modal verification failed!\n";
        all_ok = false;
    }

    // ------------------------------------------------------------------------
    // Export results/cae_v2_results.json in full benchmark mode
    // ------------------------------------------------------------------------
    if (!smoke_mode && all_ok) {
        std::ofstream out("results/cae_v2_results.json");
        if (!out) {
            std::cerr << "[ERROR] Failed to open results/cae_v2_results.json\n";
            return 1;
        }
        out << "{\n";
        out << "  \"version\": \"2.0.0\",\n";
        out << "  \"measured_on_silicon\": true,\n";
        out << "  \"gpu_measured\": false,\n";
        out << "  \"hardware\": {\n";
        out << "    \"arch\": \"x86_64\",\n";
        out << "    \"isa\": \"AVX2+FMA\",\n";
        out << "    \"omp_threads\": " << omp_threads << ",\n";
        out << "    \"compiler\": \"g++ 13.3.0 -O3 -march=native -fopenmp\"\n";
        out << "  },\n";

        // CFD section
        out << "  \"cfd_lid_cavity\": {\n";
        out << "    \"grid\": \"" << cfd_n << "x" << cfd_n << "\",\n";
        out << "    \"Re\": " << std::fixed << std::setprecision(1) << cfd_prob.Re << ",\n";
        out << "    \"time_steps\": " << cfd_res.time_steps << ",\n";
        out << "    \"total_mg_cycles\": " << cfd_res.total_mg_cycles << ",\n";
        out << "    \"elapsed_ms\": " << std::setprecision(3) << cfd_res.elapsed_ms << ",\n";
        out << "    \"max_div_all_steps\": " << std::scientific << std::setprecision(6) << cfd_res.max_div_all_steps << ",\n";
        out << "    \"final_div_inf\": " << cv.div_inf << ",\n";
        out << "    \"bc_normal_err\": " << cv.bc_normal_err << ",\n";
        out << "    \"mom_u_inf\": " << cv.mom_u_inf << ",\n";
        out << "    \"mom_v_inf\": " << cv.mom_v_inf << ",\n";
        out << "    \"kinetic_energy\": " << std::fixed << std::setprecision(6) << cv.kinetic_energy << ",\n";
        out << "    \"u_centerline_min\": " << std::setprecision(5) << cv.u_centerline_min << ",\n";
        out << "    \"v_centerline_max\": " << cv.v_centerline_max << ",\n";
        out << "    \"v_centerline_min\": " << cv.v_centerline_min << ",\n";
        out << "    \"vortex_x\": " << std::setprecision(4) << cv.vortex_x << ",\n";
        out << "    \"vortex_y\": " << cv.vortex_y << ",\n";
        out << "    \"psi_min\": " << std::setprecision(5) << cv.psi_min << ",\n";
        out << "    \"ghia_re100_ref\": {\"u_min\": -0.21090, \"v_max\": 0.17527, \"v_min\": -0.24533, \"vortex_x\": 0.6172, \"vortex_y\": 0.7344},\n";
        out << "    \"oracle_pass\": " << (cv.passed ? "true" : "false") << ",\n";
        out << "    \"u_centerline_y\": ";
        write_json_vec(out, cfd_res.u_centerline_y, 4);
        out << ",\n    \"u_centerline_val\": ";
        write_json_vec(out, cfd_res.u_centerline_val, 5);
        out << ",\n    \"v_centerline_x\": ";
        write_json_vec(out, cfd_res.v_centerline_x, 4);
        out << ",\n    \"v_centerline_val\": ";
        write_json_vec(out, cfd_res.v_centerline_val, 5);
        out << ",\n    \"speed_map\": ";
        write_json_2d(out, cfd_res.speed_map, cfd_n, cfd_n, 2, 2, 4);
        out << ",\n    \"pressure_poisson_benchmarks\": [\n";
        for (std::size_t idx = 0; idx < pp_rows.size(); ++idx) {
            const auto& r = pp_rows[idx];
            out << "      {\"grid\": \"" << r.nx << "x" << r.ny << "\""
                << ", \"v0_sor_ms\": " << std::fixed << std::setprecision(3) << r.v0_sor_ms
                << ", \"v0_sor_iters\": " << r.v0_sor_iters
                << ", \"v4_mg_ms\": " << r.v4_mg_ms
                << ", \"v4_mg_cycles\": " << r.v4_mg_cycles
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup_vs_v0
                << ", \"v4_res_inf\": " << std::scientific << std::setprecision(6) << r.v4_res_inf << "}"
                << (idx + 1 < pp_rows.size() ? "," : "") << "\n";
        }
        out << "    ]\n";
        out << "  },\n";

        // 3D Thermal section
        out << "  \"thermal_3d_benchmarks\": [\n";
        for (std::size_t idx = 0; idx < rows_3d.size(); ++idx) {
            const auto& r = rows_3d[idx];
            out << "    {\n";
            out << "      \"grid\": \"" << r.n << "x" << r.n << "x" << r.n << "\",\n";
            out << "      \"nodes\": " << (r.n * r.n * r.n) << ",\n";
            out << "      \"q_in_watts\": " << std::fixed << std::setprecision(3) << r.v5_ver.q_in_watts << ",\n";
            out << "      \"T_max_C\": " << std::setprecision(4) << r.v5_ver.T_max << ",\n";
            out << "      \"T_avg_C\": " << std::setprecision(4) << r.v5_ver.T_avg << ",\n";
            out << "      \"v0_3d_sor\": {\"ms\": " << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"iters\": " << r.v0.iterations
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v0_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v0_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "      \"v5_3d_multigrid\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v5.elapsed_ms
                << ", \"vcycles\": " << r.v5.iterations
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v5_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v5_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v5_ver.passed ? "true" : "false") << "}\n";
            out << "    }" << (idx + 1 < rows_3d.size() ? "," : "") << "\n";
        }
        out << "  ],\n";

        // 3D mid-plane XY slice (kz = n/2) & XZ slice (j = n/2) from finest 65^3 solve
        const auto& fine3d = rows_3d.back();
        const int nf = fine3d.n;
        const int mid_k = nf / 2;
        const int mid_j = nf / 2;
        std::vector<double> slice_xy(static_cast<std::size_t>(nf * nf), 0.0);
        std::vector<double> slice_xz(static_cast<std::size_t>(nf * nf), 0.0);
        for (int j = 0; j < nf; ++j) {
            for (int i = 0; i < nf; ++i) {
                const std::size_t id3 =
                    (static_cast<std::size_t>(mid_k) * static_cast<std::size_t>(nf) +
                     static_cast<std::size_t>(j)) * static_cast<std::size_t>(nf) +
                    static_cast<std::size_t>(i);
                slice_xy[static_cast<std::size_t>(j * nf + i)] = fine3d.T_final[id3];
            }
        }
        for (int kz = 0; kz < nf; ++kz) {
            for (int i = 0; i < nf; ++i) {
                const std::size_t id3 =
                    (static_cast<std::size_t>(kz) * static_cast<std::size_t>(nf) +
                     static_cast<std::size_t>(mid_j)) * static_cast<std::size_t>(nf) +
                    static_cast<std::size_t>(i);
                slice_xz[static_cast<std::size_t>(kz * nf + i)] = fine3d.T_final[id3];
            }
        }
        out << "  \"thermal_3d_slices\": {\n";
        out << "    \"xy_mid_C\": ";
        write_json_2d(out, slice_xy, nf, nf, 2, 2, 2);
        out << ",\n    \"xz_mid_C\": ";
        write_json_2d(out, slice_xz, nf, nf, 2, 2, 2);
        out << "\n  },\n";

        // Structural Modal section
        auto write_modal_obj = [&](const ModalSolveResult& ms) {
            out << "{\n";
            out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << ms.elapsed_ms << ",\n";
            out << "      \"subspace_iters\": " << ms.subspace_iters << ",\n";
            out << "      \"total_pcg_iters\": " << ms.total_pcg_iters << ",\n";
            out << "      \"eigenvalues\": ";
            write_json_vec(out, ms.eigenvalues, 8);
            out << ",\n      \"angular_frequencies\": ";
            write_json_vec(out, ms.angular_frequencies, 6);
            out << ",\n      \"max_eigen_rel_res\": " << std::scientific << std::setprecision(6) << ms.oracle_check.max_eigen_rel_res << ",\n";
            out << "      \"max_rayleigh_rel_err\": " << ms.oracle_check.max_rayleigh_rel_err << ",\n";
            out << "      \"max_ortho_err\": " << ms.oracle_check.max_ortho_err << ",\n";
            out << "      \"oracle_pass\": " << (ms.oracle_check.passed ? "true" : "false") << "\n";
            out << "    }";
        };

        // Compute normalized Mode-1 nodal displacement magnitude for visualization
        const int nnx = mp.elast.nnx();
        const int nny = mp.elast.nny();
        std::vector<double> mode1_mag(static_cast<std::size_t>(nnx * nny), 0.0);
        double max_m1 = 1e-30;
        for (int iy = 0; iy < nny; ++iy) {
            for (int ix = 0; ix < nnx; ++ix) {
                const int nid = mp.elast.node_id(ix, iy);
                const double ux = mod_opt.modes[0][static_cast<std::size_t>(2 * nid)];
                const double uy = mod_opt.modes[0][static_cast<std::size_t>(2 * nid + 1)];
                const double m = std::sqrt(ux * ux + uy * uy);
                mode1_mag[static_cast<std::size_t>(iy * nnx + ix)] = m;
                max_m1 = std::max(max_m1, m);
            }
        }
        for (double& v : mode1_mag) v /= max_m1;

        out << "  \"structural_modal\": {\n";
        out << "    \"mesh\": \"" << mbb_nx << "x" << mbb_ny << "\",\n";
        out << "    \"dofs\": " << mp.elast.ndof() << ",\n";
        out << "    \"volume_fraction\": 0.50,\n";
        out << "    \"omega1_gain_pct\": " << std::fixed << std::setprecision(2) << omega1_gain_pct << ",\n";
        out << "    \"lambda1_gain_pct\": " << std::setprecision(2) << lambda1_gain_pct << ",\n";
        out << "    \"uniform_mbb\": ";
        write_modal_obj(mod_uni);
        out << ",\n    \"optimized_mbb\": ";
        write_modal_obj(mod_opt);
        out << ",\n    \"optimized_mode1_mag\": ";
        write_json_2d(out, mode1_mag, nnx, nny, 1, 1, 3);
        out << "\n  }\n";
        out << "}\n";
        out.close();
        std::cout << "\nWrote verified v2 silicon results to results/cae_v2_results.json\n";
    }

    std::cout << "\nOVERALL v2 GATE STATUS: " << (all_ok ? "ALL PASSED" : "FAILED") << "\n";
    return all_ok ? 0 : 1;
}
