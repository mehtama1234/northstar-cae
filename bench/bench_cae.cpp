#include "../oracle/pde_oracle.hpp"
#include "../solvers/v0_scalar_sor.hpp"
#include "../solvers/v1_avx2_rb_sor.hpp"
#include "../solvers/v2_avx2_multigrid.hpp"
#include "../solvers/v3_adjoint_topo_opt.hpp"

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

struct GridBenchRow {
    int n = 0;
    ThermalSolveStats v0{};
    ThermalVerificationResult v0_ver{};
    ThermalSolveStats v1{};
    ThermalVerificationResult v1_ver{};
    ThermalSolveStats v2{};
    ThermalVerificationResult v2_ver{};
    double v1_speedup = 0.0;
    double v2_speedup = 0.0;
};

std::string fmt_sci(double v) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(3) << v;
    return oss.str();
}

void write_json_array_2d(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int stride_x,
    int stride_y,
    int precision) {
    out << "[";
    bool first_row = true;
    for (int j = 0; j < ny; j += stride_y) {
        if (!first_row) out << ",";
        first_row = false;
        out << "[";
        bool first_col = true;
        for (int i = 0; i < nx; i += stride_x) {
            if (!first_col) out << ",";
            first_col = false;
            out << std::fixed << std::setprecision(precision)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

void print_ascii_mbb(const std::vector<double>& rho, int nelx, int nely) {
    const char* ramp = " .:-=+*#%@";
    std::cout << "\nOptimized MBB Half-Beam Topology (" << nelx << "x" << nely << ", V=50%):\n";
    for (int ey = nely - 1; ey >= 0; --ey) {
        std::cout << "  |";
        for (int ex = 0; ex < nelx; ++ex) {
            const double v = rho[static_cast<std::size_t>(ey * nelx + ex)];
            int idx = static_cast<int>(std::round(std::clamp(v, 0.0, 1.0) * 9.0));
            std::cout << ramp[idx];
        }
        std::cout << "|\n";
    }
}

void print_ascii_coldplate(const std::vector<double>& rho, int nx, int ny) {
    const char* ramp = " .:-=+*#%@";
    const int step = std::max(1, ny / 17);
    std::cout << "\nOptimized AI GPU Cold-Plate Copper Topology (" << nx << "x" << ny << ", V=40%):\n";
    for (int j = ny - 1; j >= 0; j -= step) {
        std::cout << "  |";
        for (int i = 0; i < nx; i += step) {
            const double v = rho[static_cast<std::size_t>(j * nx + i)];
            int idx = static_cast<int>(std::round(std::clamp(v, 0.0, 1.0) * 9.0));
            std::cout << ramp[idx] << ramp[idx];
        }
        std::cout << "|\n";
    }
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
    std::cout << " NorthStar-CAE v1.0.0 — Multiphysics CAE & Adjoint Topology Optimization\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: 2D Cold-Plate Thermal PDE Solver Evolution (v0 -> v1 -> v2)
    // ------------------------------------------------------------------------
    const std::vector<int> grid_sizes = smoke_mode ? std::vector<int>{33} : std::vector<int>{129, 257, 513};
    std::vector<GridBenchRow> thermal_rows;

    std::cout << "[1/3] 1000 W AI GPU Cold-Plate Thermal PDE Benchmark (tol: ||r||_inf < 1e-12)\n";
    std::cout << "------------------------------------------------------------------------\n";
    std::cout << std::left << std::setw(10) << "Grid"
              << std::setw(13) << "v0 SOR (ms)"
              << std::setw(13) << "v1 AVX2 (ms)"
              << std::setw(13) << "v2 MG (ms)"
              << std::setw(11) << "v1/v0"
              << std::setw(11) << "v2/v0"
              << std::setw(12) << "v2 ||r||"
              << "T_max (C)\n";

    for (int n : grid_sizes) {
        const auto prob = make_ai_gpu_coldplate(n, n);
        GridBenchRow row{};
        row.n = n;

        // v0: Scalar SOR
        std::vector<double> T0;
        row.v0 = solve_v0_scalar_sor(prob, T0, 8.5e-13, 80000);
        row.v0_ver = verify_thermal_pde(prob, T0);

        // v1: AVX2+FMA Red-Black SOR + OpenMP
        std::vector<double> T1;
        row.v1 = solve_v1_avx2_rb_sor(prob, T1, 8.5e-13, 80000);
        row.v1_ver = verify_thermal_pde(prob, T1);

        // v2: AVX2+FMA+OpenMP Full Geometric Multigrid
        std::vector<double> T2;
        row.v2 = solve_v2_avx2_multigrid(prob, T2, 8.5e-13, 60, true);
        row.v2_ver = verify_thermal_pde(prob, T2);

        row.v1_speedup = row.v0.elapsed_ms / std::max(row.v1.elapsed_ms, 1e-6);
        row.v2_speedup = row.v0.elapsed_ms / std::max(row.v2.elapsed_ms, 1e-6);

        std::cout << std::left << std::setw(10) << (std::to_string(n) + "x" + std::to_string(n))
                  << std::fixed << std::setprecision(2)
                  << std::setw(13) << row.v0.elapsed_ms
                  << std::setw(13) << row.v1.elapsed_ms
                  << std::setw(13) << row.v2.elapsed_ms
                  << std::setw(11) << (std::to_string(static_cast<int>(std::round(row.v1_speedup * 10.0)) / 10.0).substr(0, 5) + "x")
                  << std::setw(11) << (std::to_string(static_cast<int>(std::round(row.v2_speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v2_ver.residual_inf)
                  << std::setprecision(2) << row.v2_ver.T_max << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v1_ver.passed || !row.v2_ver.passed) {
            std::cerr << "[ERROR] Frozen thermal oracle REJECTED grid " << n << "x" << n << "\n"
                      << "  v0: pass=" << row.v0_ver.passed << " iters=" << row.v0.iterations
                      << " r=" << fmt_sci(row.v0_ver.residual_inf)
                      << " eb=" << fmt_sci(row.v0_ver.energy_balance_rel_err) << "\n"
                      << "  v1: pass=" << row.v1_ver.passed << " iters=" << row.v1.iterations
                      << " r=" << fmt_sci(row.v1_ver.residual_inf)
                      << " eb=" << fmt_sci(row.v1_ver.energy_balance_rel_err) << "\n"
                      << "  v2: pass=" << row.v2_ver.passed << " cyc=" << row.v2.iterations
                      << " r=" << fmt_sci(row.v2_ver.residual_inf)
                      << " eb=" << fmt_sci(row.v2_ver.energy_balance_rel_err) << "\n";
            all_ok = false;
        }
        if (!smoke_mode && n >= 257 && row.v2_speedup < 10.0) {
            std::cerr << "[ERROR] v2 Multigrid speedup < 10x on " << n << "x" << n
                      << " (" << row.v2_speedup << "x)\n";
            all_ok = false;
        }
        thermal_rows.push_back(row);
    }

    // ------------------------------------------------------------------------
    // Part 2: v3(a) AI GPU Cold-Plate Thermal Topology Optimization
    // ------------------------------------------------------------------------
    std::cout << "\n[2/3] v3(a) AI GPU Cold-Plate Thermal Topology Optimization (SIMP + Adjoint + OC)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int th_n = smoke_mode ? 33 : 65;
    const int th_iters = smoke_mode ? 15 : 45;
    const auto th_opt = run_thermal_coldplate_topo_opt(th_n, th_n, 0.40, th_iters, 2.0);

    std::cout << "  Grid: " << th_opt.nx << "x" << th_opt.ny
              << " | Iters: " << th_opt.iterations
              << " | Time: " << std::fixed << std::setprecision(2) << th_opt.elapsed_ms << " ms\n";
    std::cout << "  Copper Vol Frac: " << std::setprecision(6) << th_opt.final_vol_frac
              << " (target <= " << th_opt.target_vol_frac << ")\n";
    std::cout << "  Thermal Compliance: " << std::setprecision(2) << th_opt.initial_compliance
              << " -> " << th_opt.final_compliance
              << " W*K (-" << std::setprecision(2) << th_opt.compliance_reduction_pct << "%)\n";
    std::cout << "  Peak Junction T_max: " << std::setprecision(2) << th_opt.initial_T_max
              << " C -> " << th_opt.final_T_max << " C (-" << th_opt.T_max_drop_K << " K)\n";
    std::cout << "  Oracle Residual ||AT-b||_inf: " << fmt_sci(th_opt.oracle_check.residual_inf)
              << " | Energy Balance: " << fmt_sci(th_opt.oracle_check.energy_balance_rel_err) << "\n";
    std::cout << "  FD Adjoint Sensitivity max_rel_err: " << fmt_sci(th_opt.fd_sensitivity_check.max_rel_err)
              << " (" << th_opt.fd_sensitivity_check.samples_checked << " samples) -> "
              << (th_opt.fd_sensitivity_check.passed ? "PASS" : "FAIL") << "\n";

    if (!th_opt.oracle_check.passed || !th_opt.fd_sensitivity_check.passed ||
        th_opt.final_vol_frac > th_opt.target_vol_frac + 1e-6 ||
        th_opt.final_compliance >= th_opt.initial_compliance) {
        std::cerr << "[ERROR] Thermal topology optimization failed verification gate!\n";
        all_ok = false;
    }
    if (!smoke_mode) {
        print_ascii_coldplate(th_opt.rho, th_opt.nx, th_opt.ny);
    }

    // ------------------------------------------------------------------------
    // Part 3: v3(b) Structural MBB Beam 2D Elasticity Topology Optimization
    // ------------------------------------------------------------------------
    std::cout << "\n[3/3] v3(b) Structural MBB Beam 2D Elasticity Topology Optimization (Q4 + SSOR-PCG + OC)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int mbb_nx = smoke_mode ? 24 : 60;
    const int mbb_ny = smoke_mode ? 8 : 20;
    const int mbb_iters = smoke_mode ? 15 : 70;
    const auto st_opt = run_mbb_structural_topo_opt(mbb_nx, mbb_ny, 0.50, mbb_iters, 1.8);

    std::cout << "  Mesh: " << st_opt.nelx << "x" << st_opt.nely
              << " Q4 (" << (2 * (st_opt.nelx + 1) * (st_opt.nely + 1)) << " DOFs)"
              << " | Iters: " << st_opt.iterations
              << " | Time: " << std::fixed << std::setprecision(2) << st_opt.elapsed_ms << " ms\n";
    std::cout << "  Volume Frac: " << std::setprecision(6) << st_opt.final_vol_frac
              << " (target <= " << st_opt.target_vol_frac << ")\n";
    std::cout << "  Compliance f^T u: " << std::setprecision(3) << st_opt.initial_compliance
              << " -> " << st_opt.final_compliance
              << " (-" << std::setprecision(2) << st_opt.compliance_reduction_pct << "%)\n";
    std::cout << "  Max von Mises Stress (solid): " << std::setprecision(4) << st_opt.initial_max_von_mises
              << " -> " << st_opt.final_max_von_mises << "\n";
    std::cout << "  Manufacturability: Grayness=" << std::setprecision(4) << st_opt.grayness_index
              << " | Checkerboard=" << st_opt.checkerboard_index
              << " | 45-deg Overhang OK=" << std::setprecision(1) << st_opt.overhang_45deg_ok_pct << "%\n";
    std::cout << "  Oracle Residual ||Ku-f||_inf: " << fmt_sci(st_opt.oracle_check.residual_inf)
              << " | Energy Consistency: " << fmt_sci(st_opt.oracle_check.energy_consistency_rel_err) << "\n";
    std::cout << "  FD Adjoint Sensitivity max_rel_err: " << fmt_sci(st_opt.fd_sensitivity_check.max_rel_err)
              << " (" << st_opt.fd_sensitivity_check.samples_checked << " samples) -> "
              << (st_opt.fd_sensitivity_check.passed ? "PASS" : "FAIL") << "\n";

    if (!st_opt.oracle_check.passed || !st_opt.fd_sensitivity_check.passed ||
        st_opt.final_compliance >= st_opt.initial_compliance) {
        std::cerr << "[ERROR] Structural MBB topology optimization failed verification gate!\n";
        all_ok = false;
    }
    if (!smoke_mode) {
        print_ascii_mbb(st_opt.rho, st_opt.nelx, st_opt.nely);
    }

    // ------------------------------------------------------------------------
    // Write results/cae_v1_results.json in full benchmark mode
    // ------------------------------------------------------------------------
    if (!smoke_mode && all_ok) {
        std::ofstream out("results/cae_v1_results.json");
        if (!out) {
            std::cerr << "[ERROR] Failed to open results/cae_v1_results.json for writing\n";
            return 1;
        }
        out << "{\n";
        out << "  \"version\": \"1.0.0\",\n";
        out << "  \"measured_on_silicon\": true,\n";
        out << "  \"gpu_measured\": false,\n";
        out << "  \"hardware\": {\n";
        out << "    \"arch\": \"x86_64\",\n";
        out << "    \"isa\": \"AVX2+FMA\",\n";
        out << "    \"omp_threads\": " << omp_threads << ",\n";
        out << "    \"compiler\": \"g++ 13.3.0 -O3 -march=native -fopenmp\"\n";
        out << "  },\n";
        out << "  \"thermal_solver_benchmarks\": [\n";
        for (std::size_t idx = 0; idx < thermal_rows.size(); ++idx) {
            const auto& r = thermal_rows[idx];
            out << "    {\n";
            out << "      \"grid\": \"" << r.n << "x" << r.n << "\",\n";
            out << "      \"nodes\": " << (r.n * r.n) << ",\n";
            out << "      \"q_in_watts\": " << std::fixed << std::setprecision(3) << r.v2_ver.q_in_watts << ",\n";
            out << "      \"T_max_C\": " << std::setprecision(4) << r.v2_ver.T_max << ",\n";
            out << "      \"T_avg_C\": " << std::setprecision(4) << r.v2_ver.T_avg << ",\n";
            out << "      \"v0_scalar_sor\": {\"ms\": " << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"iters\": " << r.v0.iterations
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v0_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v0_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "      \"v1_avx2_rb_sor\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v1.elapsed_ms
                << ", \"iters\": " << r.v1.iterations
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.v1_speedup
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v1_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v1_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v1_ver.passed ? "true" : "false") << "},\n";
            out << "      \"v2_avx2_multigrid\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v2.elapsed_ms
                << ", \"vcycles\": " << r.v2.iterations
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.v2_speedup
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v2_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v2_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v2_ver.passed ? "true" : "false") << "}\n";
            out << "    }" << (idx + 1 < thermal_rows.size() ? "," : "") << "\n";
        }
        out << "  ],\n";
        out << "  \"thermal_topology_opt\": {\n";
        out << "    \"grid\": \"" << th_opt.nx << "x" << th_opt.ny << "\",\n";
        out << "    \"iterations\": " << th_opt.iterations << ",\n";
        out << "    \"elapsed_ms\": " << std::fixed << std::setprecision(3) << th_opt.elapsed_ms << ",\n";
        out << "    \"target_vol_frac\": " << std::setprecision(4) << th_opt.target_vol_frac << ",\n";
        out << "    \"final_vol_frac\": " << std::setprecision(6) << th_opt.final_vol_frac << ",\n";
        out << "    \"initial_compliance_WK\": " << std::setprecision(4) << th_opt.initial_compliance << ",\n";
        out << "    \"final_compliance_WK\": " << std::setprecision(4) << th_opt.final_compliance << ",\n";
        out << "    \"compliance_reduction_pct\": " << std::setprecision(2) << th_opt.compliance_reduction_pct << ",\n";
        out << "    \"initial_T_max_C\": " << std::setprecision(4) << th_opt.initial_T_max << ",\n";
        out << "    \"final_T_max_C\": " << std::setprecision(4) << th_opt.final_T_max << ",\n";
        out << "    \"T_max_drop_K\": " << std::setprecision(4) << th_opt.T_max_drop_K << ",\n";
        out << "    \"residual_inf\": " << std::scientific << std::setprecision(6) << th_opt.oracle_check.residual_inf << ",\n";
        out << "    \"energy_balance_rel_err\": " << th_opt.oracle_check.energy_balance_rel_err << ",\n";
        out << "    \"fd_sensitivity_max_rel_err\": " << th_opt.fd_sensitivity_check.max_rel_err << ",\n";
        out << "    \"oracle_pass\": " << (th_opt.oracle_check.passed ? "true" : "false") << ",\n";
        out << "    \"fd_sensitivity_pass\": " << (th_opt.fd_sensitivity_check.passed ? "true" : "false") << ",\n";
        out << "    \"density_map\": ";
        write_json_array_2d(out, th_opt.rho, th_opt.nx, th_opt.ny, 2, 2, 3);
        out << ",\n    \"temperature_map_C\": ";
        write_json_array_2d(out, th_opt.T, th_opt.nx, th_opt.ny, 2, 2, 2);
        out << "\n  },\n";
        out << "  \"structural_mbb_topology_opt\": {\n";
        out << "    \"mesh\": \"" << st_opt.nelx << "x" << st_opt.nely << "\",\n";
        out << "    \"dofs\": " << (2 * (st_opt.nelx + 1) * (st_opt.nely + 1)) << ",\n";
        out << "    \"iterations\": " << st_opt.iterations << ",\n";
        out << "    \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_opt.elapsed_ms << ",\n";
        out << "    \"target_vol_frac\": " << std::setprecision(4) << st_opt.target_vol_frac << ",\n";
        out << "    \"final_vol_frac\": " << std::setprecision(6) << st_opt.final_vol_frac << ",\n";
        out << "    \"initial_compliance\": " << std::setprecision(4) << st_opt.initial_compliance << ",\n";
        out << "    \"final_compliance\": " << std::setprecision(4) << st_opt.final_compliance << ",\n";
        out << "    \"compliance_reduction_pct\": " << std::setprecision(2) << st_opt.compliance_reduction_pct << ",\n";
        out << "    \"initial_max_von_mises\": " << std::setprecision(4) << st_opt.initial_max_von_mises << ",\n";
        out << "    \"final_max_von_mises\": " << std::setprecision(4) << st_opt.final_max_von_mises << ",\n";
        out << "    \"grayness_index\": " << std::setprecision(4) << st_opt.grayness_index << ",\n";
        out << "    \"checkerboard_index\": " << std::setprecision(4) << st_opt.checkerboard_index << ",\n";
        out << "    \"overhang_45deg_ok_pct\": " << std::setprecision(2) << st_opt.overhang_45deg_ok_pct << ",\n";
        out << "    \"residual_inf\": " << std::scientific << std::setprecision(6) << st_opt.oracle_check.residual_inf << ",\n";
        out << "    \"energy_consistency_rel_err\": " << st_opt.oracle_check.energy_consistency_rel_err << ",\n";
        out << "    \"fd_sensitivity_max_rel_err\": " << st_opt.fd_sensitivity_check.max_rel_err << ",\n";
        out << "    \"oracle_pass\": " << (st_opt.oracle_check.passed ? "true" : "false") << ",\n";
        out << "    \"fd_sensitivity_pass\": " << (st_opt.fd_sensitivity_check.passed ? "true" : "false") << ",\n";
        out << "    \"density_map\": ";
        write_json_array_2d(out, st_opt.rho, st_opt.nelx, st_opt.nely, 1, 1, 3);
        out << "\n  }\n";
        out << "}\n";
        out.close();
        std::cout << "\nWrote verified silicon results to results/cae_v1_results.json\n";
    }

    std::cout << "\nOVERALL GATE STATUS: " << (all_ok ? "ALL PASSED" : "FAILED") << "\n";
    return all_ok ? 0 : 1;
}
