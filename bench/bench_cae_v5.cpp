#include "../oracle/cae_v5_oracle.hpp"
#include "../solvers/v13_fsi_aitken.hpp"
#include "../solvers/v14_thermo_mechanical.hpp"

#include <algorithm>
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

std::string fmt_sci(double v) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(3) << v;
    return oss.str();
}

void write_json_vec(std::ofstream& out, const std::vector<double>& v, int prec, bool sci = false) {
    out << "[";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i > 0) out << ",";
        if (sci) {
            out << std::scientific << std::setprecision(prec) << v[i];
        } else {
            out << std::fixed << std::setprecision(prec) << v[i];
        }
    }
    out << "]";
}

void write_json_2d(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int prec) {
    out << "[";
    for (int j = 0; j < ny; ++j) {
        if (j > 0) out << ",";
        out << "[";
        for (int i = 0; i < nx; ++i) {
            if (i > 0) out << ",";
            out << std::fixed << std::setprecision(prec)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

struct FsiRow {
    int n_nodes = 0;
    FsiSolveStats fixed{};
    FsiVerificationResult fixed_ver{};
    FsiSolveStats aitken{};
    FsiVerificationResult aitken_ver{};
    double iter_speedup = 0.0;
    double time_speedup = 0.0;
    std::vector<double> w_um;
    std::vector<double> p_kPa;
    std::vector<double> p_rigid_kPa;
    std::vector<double> h_um;
};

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
    std::cout << " NorthStar-CAE v5.0.0 — Coupled FSI (Aitken) & 2D Thermo-Mechanical\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: v13 Coupled 1D FSI Micro-Channel (Fixed Relax vs Aitken)
    // ------------------------------------------------------------------------
    std::cout << "[1/2] v13 Coupled 1D FSI Micro-Channel (Fixed omega=0.25 vs Aitken Dynamic Relaxation)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const std::vector<int> fsi_sizes = smoke_mode ? std::vector<int>{65} : std::vector<int>{129, 257};
    std::vector<FsiRow> fsi_rows;

    std::cout << std::left << std::setw(8) << "Nodes"
              << std::setw(12) << "Fixed It."
              << std::setw(12) << "Aitken It."
              << std::setw(10) << "Iter Gain"
              << std::setw(12) << "Fluid Res"
              << std::setw(12) << "Beam Res"
              << std::setw(12) << "Iface Err"
              << std::setw(10) << "Q/Q_rig"
              << "Oracle\n";

    for (int n : fsi_sizes) {
        const FsiChannelProblem prob = make_ai_microchannel_fsi(n);
        FsiRow row{};
        row.n_nodes = n;

        std::vector<double> wf, Mf, pf, hf;
        row.fixed = solve_v0_fsi_fixed_relax(prob, wf, Mf, pf, hf, 0.25, 1e-13, 500);
        row.fixed_ver = verify_fsi_equilibrium(prob, wf, Mf, pf, hf, 1e-11);

        std::vector<double> wa, Ma, pa, ha;
        row.aitken = solve_v13_fsi_aitken(prob, wa, Ma, pa, ha, 0.25, 1e-13, 500);
        row.aitken_ver = verify_fsi_equilibrium(prob, wa, Ma, pa, ha, 1e-11);

        row.iter_speedup = static_cast<double>(row.fixed.iterations) /
                           static_cast<double>(std::max(row.aitken.iterations, 1));
        row.time_speedup = row.fixed.elapsed_ms / std::max(row.aitken.elapsed_ms, 1e-6);

        row.w_um.resize(static_cast<std::size_t>(n));
        row.p_kPa.resize(static_cast<std::size_t>(n));
        row.p_rigid_kPa.resize(static_cast<std::size_t>(n));
        row.h_um.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            const std::size_t si = static_cast<std::size_t>(i);
            const double xi = static_cast<double>(i) / static_cast<double>(n - 1);
            row.w_um[si] = wa[si] * 1.0e6;
            row.p_kPa[si] = pa[si] * 1.0e-3;
            row.p_rigid_kPa[si] = (prob.p_in * (1.0 - xi) + prob.p_out * xi) * 1.0e-3;
            row.h_um[si] = ha[si] * 1.0e6;
        }

        std::cout << std::left << std::setw(8) << n
                  << std::setw(12) << row.fixed.iterations
                  << std::setw(12) << row.aitken.iterations
                  << std::fixed << std::setprecision(2)
                  << std::setw(10) << (std::to_string(static_cast<int>(std::round(row.iter_speedup * 100.0)) / 100.0).substr(0, 5) + "x")
                  << std::setw(12) << fmt_sci(row.aitken_ver.fluid_residual_inf)
                  << std::setw(12) << fmt_sci(row.aitken_ver.beam_residual_inf)
                  << std::setw(12) << fmt_sci(row.aitken_ver.interface_consistency_err)
                  << std::setw(10) << row.aitken_ver.flow_enhancement_ratio
                  << (row.aitken_ver.passed ? "PASS" : "FAIL") << "\n" << std::flush;

        if (!row.fixed_ver.passed || !row.aitken_ver.passed) {
            std::cerr << "[ERROR] Frozen v5 FSI oracle REJECTED N=" << n << "!\n";
            all_ok = false;
        }
        if (row.iter_speedup < 3.0) {
            std::cerr << "[ERROR] v13 FSI Aitken iteration speedup < 3.0x on N=" << n
                      << " (" << row.iter_speedup << "x)\n";
            all_ok = false;
        }
        fsi_rows.push_back(std::move(row));
    }

    // ------------------------------------------------------------------------
    // Part 2: v14 2D Coupled Thermo-Mechanical AI GPU Cold-Plate (32x32 Q4, 2,178 DOFs)
    // ------------------------------------------------------------------------
    const int nelx = smoke_mode ? 16 : 32;
    const int nely = smoke_mode ? 16 : 32;
    const int nx = nelx + 1;
    const int ny = nely + 1;
    const int topo_iters = smoke_mode ? 12 : 35;

    std::cout << "\n[2/2] v14 2D Coupled Thermo-Mechanical 1000 W AI Cold-Plate ("
              << nelx << "x" << nely << " Q4, " << (2 * nx * ny) << " DOFs)\n";
    std::cout << "------------------------------------------------------------------------\n";

    // Uniform 40% copper baseline
    const std::vector<double> rho_uniform(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny), 0.40);
    ThermoMechProblem tm_uniform = make_coldplate_thermo_mech(nelx, nely);
    tm_uniform.thermal = build_thermal_topo_problem(nx, ny, rho_uniform, 15.0, 390.0, 3.0);

    std::vector<double> T_uni, u_uni;
    const auto st_uni = solve_v14_thermo_mechanical(tm_uniform, T_uni, u_uni, 1e-13);
    const auto ver_uni = verify_thermo_mechanical(tm_uniform, T_uni, u_uni);
    const auto vm_uni = compute_thermo_mech_von_mises_field(tm_uniform, T_uni, u_uni);

    // Optimized high-conductivity copper distribution (same 40% copper budget)
    const auto topo = run_thermal_coldplate_topo_opt(nx, ny, 0.40, topo_iters, 1.8);
    ThermoMechProblem tm_opt = make_coldplate_thermo_mech(nelx, nely);
    tm_opt.thermal = build_thermal_topo_problem(nx, ny, topo.rho, 15.0, 390.0, 3.0);

    std::vector<double> T_opt, u_opt;
    const auto st_opt = solve_v14_thermo_mechanical(tm_opt, T_opt, u_opt, 1e-13);
    const auto ver_opt = verify_thermo_mechanical(tm_opt, T_opt, u_opt);
    const auto vm_opt = compute_thermo_mech_von_mises_field(tm_opt, T_opt, u_opt);

    const double t_drop_K = ver_uni.thermal.T_max - ver_opt.thermal.T_max;
    const double vm_red_pct = 100.0 * (1.0 - ver_opt.max_von_mises_MPa / std::max(ver_uni.max_von_mises_MPa, 1e-30));
    const double warp_red_pct = 100.0 * (1.0 - ver_opt.max_warpage_m / std::max(ver_uni.max_warpage_m, 1e-30));

    std::cout << std::left << std::setw(24) << "Design (40% Cu)"
              << std::setw(12) << "T_max (C)"
              << std::setw(14) << "Warpage (um)"
              << std::setw(14) << "sigma_vm (MPa)"
              << std::setw(12) << "||Ku-f||"
              << std::setw(10) << "BC Err"
              << "Oracle\n";

    std::cout << std::left << std::setw(24) << "Uniform Copper Plate"
              << std::fixed << std::setprecision(2)
              << std::setw(12) << ver_uni.thermal.T_max
              << std::setw(14) << (ver_uni.max_warpage_m * 1.0e6)
              << std::setw(14) << ver_uni.max_von_mises_MPa
              << std::setw(12) << fmt_sci(ver_uni.mech_residual_inf)
              << std::setw(10) << fmt_sci(ver_uni.fixed_bc_err)
              << (ver_uni.passed ? "PASS" : "FAIL") << "\n";

    std::cout << std::left << std::setw(24) << "Optimized Copper Spreader"
              << std::fixed << std::setprecision(2)
              << std::setw(12) << ver_opt.thermal.T_max
              << std::setw(14) << (ver_opt.max_warpage_m * 1.0e6)
              << std::setw(14) << ver_opt.max_von_mises_MPa
              << std::setw(12) << fmt_sci(ver_opt.mech_residual_inf)
              << std::setw(10) << fmt_sci(ver_opt.fixed_bc_err)
              << (ver_opt.passed ? "PASS" : "FAIL") << "\n";

    std::cout << "  -> Verified reductions: T_max -" << std::fixed << std::setprecision(2) << t_drop_K
              << " K | Peak sigma_vm -" << vm_red_pct
              << "% | Peak Warpage -" << warp_red_pct << "%\n";

    if (!ver_uni.passed || !ver_opt.passed) {
        std::cerr << "[ERROR] Frozen v5 Thermo-Mechanical oracle REJECTED solution!\n";
        all_ok = false;
    }
    if (ver_uni.mech_residual_inf >= 1e-11 || ver_opt.mech_residual_inf >= 1e-11) {
        std::cerr << "[ERROR] Thermo-Mechanical residual >= 1e-11!\n";
        all_ok = false;
    }
    if (ver_opt.thermal.T_max >= ver_uni.thermal.T_max ||
        ver_opt.max_von_mises_MPa >= ver_uni.max_von_mises_MPa ||
        ver_opt.max_warpage_m >= ver_uni.max_warpage_m) {
        std::cerr << "[ERROR] Optimized copper distribution did not reduce T_max, sigma_vm, and warpage!\n";
        all_ok = false;
    }

    if (!all_ok) {
        return 1;
    }

    if (smoke_mode) {
        std::cout << "\n[SMOKE] All v5 solvers passed frozen v5 oracle checks.\n";
        return 0;
    }

    // ------------------------------------------------------------------------
    // Export results/cae_v5_results.json
    // ------------------------------------------------------------------------
    std::ofstream out("results/cae_v5_results.json");
    out << "{\n";
    out << "  \"version\": \"5.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // FSI section
    out << "  \"fsi_channel\": {\n";
    out << "    \"L_m\": 0.02,\n";
    out << "    \"h0_um\": 100.0,\n";
    out << "    \"p_in_kPa\": 50.0,\n";
    out << "    \"p_out_kPa\": 0.0,\n";
    out << "    \"EI_Nm\": 0.08,\n";
    out << "    \"benchmarks\": [\n";
    for (std::size_t idx = 0; idx < fsi_rows.size(); ++idx) {
        const auto& r = fsi_rows[idx];
        out << "      {\n";
        out << "        \"n_nodes\": " << r.n_nodes << ",\n";
        out << "        \"v0_fixed_relax\": {\n";
        out << "          \"iterations\": " << r.fixed.iterations << ",\n";
        out << "          \"elapsed_ms\": " << std::fixed << std::setprecision(4) << r.fixed.elapsed_ms << ",\n";
        out << "          \"fluid_residual_inf\": " << std::scientific << std::setprecision(4) << r.fixed_ver.fluid_residual_inf << ",\n";
        out << "          \"beam_residual_inf\": " << r.fixed_ver.beam_residual_inf << ",\n";
        out << "          \"interface_consistency_err\": " << r.fixed_ver.interface_consistency_err << ",\n";
        out << "          \"oracle_pass\": " << (r.fixed_ver.passed ? "true" : "false") << "\n";
        out << "        },\n";
        out << "        \"v13_aitken\": {\n";
        out << "          \"iterations\": " << r.aitken.iterations << ",\n";
        out << "          \"elapsed_ms\": " << std::fixed << std::setprecision(4) << r.aitken.elapsed_ms << ",\n";
        out << "          \"iter_speedup_vs_v0\": " << std::fixed << std::setprecision(3) << r.iter_speedup << ",\n";
        out << "          \"time_speedup_vs_v0\": " << std::fixed << std::setprecision(3) << r.time_speedup << ",\n";
        out << "          \"min_gap_um\": " << std::fixed << std::setprecision(3) << (r.aitken_ver.min_gap_m * 1.0e6) << ",\n";
        out << "          \"max_deflection_um\": " << std::fixed << std::setprecision(3) << (r.aitken_ver.max_deflection_m * 1.0e6) << ",\n";
        out << "          \"flow_enhancement_ratio\": " << std::fixed << std::setprecision(4) << r.aitken_ver.flow_enhancement_ratio << ",\n";
        out << "          \"fluid_residual_inf\": " << std::scientific << std::setprecision(4) << r.aitken_ver.fluid_residual_inf << ",\n";
        out << "          \"beam_residual_inf\": " << r.aitken_ver.beam_residual_inf << ",\n";
        out << "          \"interface_consistency_err\": " << r.aitken_ver.interface_consistency_err << ",\n";
        out << "          \"oracle_pass\": " << (r.aitken_ver.passed ? "true" : "false") << "\n";
        out << "        }\n";
        out << "      }" << (idx + 1 < fsi_rows.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    // Profile & convergence history from N=129 (row 0)
    const auto& r0 = fsi_rows.front();
    out << "    \"profile_n129\": {\n";
    out << "      \"w_um\": "; write_json_vec(out, r0.w_um, 3, false); out << ",\n";
    out << "      \"h_um\": "; write_json_vec(out, r0.h_um, 3, false); out << ",\n";
    out << "      \"p_kPa\": "; write_json_vec(out, r0.p_kPa, 3, false); out << ",\n";
    out << "      \"p_rigid_kPa\": "; write_json_vec(out, r0.p_rigid_kPa, 3, false); out << ",\n";
    out << "      \"fixed_residual_history\": "; write_json_vec(out, r0.fixed.residual_history, 3, true); out << ",\n";
    out << "      \"aitken_residual_history\": "; write_json_vec(out, r0.aitken.residual_history, 3, true); out << "\n";
    out << "    }\n";
    out << "  },\n";

    // Thermo-mechanical section
    out << "  \"thermo_mechanical\": {\n";
    out << "    \"mesh\": \"" << nelx << "x" << nely << "\",\n";
    out << "    \"nodes\": " << (nx * ny) << ",\n";
    out << "    \"ndof\": " << st_opt.ndof << ",\n";
    out << "    \"free_dofs\": " << st_opt.free_dofs << ",\n";
    out << "    \"E_MPa\": 117000.0,\n";
    out << "    \"nu\": 0.34,\n";
    out << "    \"alpha_per_K\": 1.65e-5,\n";
    out << "    \"T_ref_C\": 25.0,\n";
    out << "    \"uniform_plate\": {\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_uni.elapsed_ms << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(3) << ver_uni.thermal.T_max << ",\n";
    out << "      \"thermal_residual_inf\": " << std::scientific << std::setprecision(4) << ver_uni.thermal.residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_uni.thermal.energy_balance_rel_err << ",\n";
    out << "      \"mech_residual_inf\": " << ver_uni.mech_residual_inf << ",\n";
    out << "      \"mech_residual_rel\": " << ver_uni.mech_residual_rel << ",\n";
    out << "      \"fixed_bc_err\": " << ver_uni.fixed_bc_err << ",\n";
    out << "      \"max_warpage_um\": " << std::fixed << std::setprecision(3) << (ver_uni.max_warpage_m * 1.0e6) << ",\n";
    out << "      \"max_von_mises_MPa\": " << std::fixed << std::setprecision(3) << ver_uni.max_von_mises_MPa << ",\n";
    out << "      \"oracle_pass\": " << (ver_uni.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"optimized_copper\": {\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_opt.elapsed_ms << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(3) << ver_opt.thermal.T_max << ",\n";
    out << "      \"thermal_residual_inf\": " << std::scientific << std::setprecision(4) << ver_opt.thermal.residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_opt.thermal.energy_balance_rel_err << ",\n";
    out << "      \"mech_residual_inf\": " << ver_opt.mech_residual_inf << ",\n";
    out << "      \"mech_residual_rel\": " << ver_opt.mech_residual_rel << ",\n";
    out << "      \"fixed_bc_err\": " << ver_opt.fixed_bc_err << ",\n";
    out << "      \"max_warpage_um\": " << std::fixed << std::setprecision(3) << (ver_opt.max_warpage_m * 1.0e6) << ",\n";
    out << "      \"max_von_mises_MPa\": " << std::fixed << std::setprecision(3) << ver_opt.max_von_mises_MPa << ",\n";
    out << "      \"oracle_pass\": " << (ver_opt.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"T_max_drop_K\": " << std::fixed << std::setprecision(3) << t_drop_K << ",\n";
    out << "    \"von_mises_reduction_pct\": " << std::fixed << std::setprecision(2) << vm_red_pct << ",\n";
    out << "    \"warpage_reduction_pct\": " << std::fixed << std::setprecision(2) << warp_red_pct << ",\n";
    out << "    \"vm_uniform_map\": "; write_json_2d(out, vm_uni, nelx, nely, 2); out << ",\n";
    out << "    \"vm_optimized_map\": "; write_json_2d(out, vm_opt, nelx, nely, 2); out << "\n";
    out << "  }\n";
    out << "}\n";
    out.close();

    std::cout << "\n[OK] Wrote verified silicon telemetry to results/cae_v5_results.json\n";
    return 0;
}
