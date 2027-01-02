#include "../oracle/cae_v10_oracle.hpp"
#include "../solvers/v23_natural_convection.hpp"
#include "../solvers/v24_3d_elastodynamics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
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
    const std::vector<std::vector<double>>& mat,
    int prec) {
    out << "[";
    for (std::size_t r = 0; r < mat.size(); ++r) {
        if (r > 0) out << ",";
        write_json_vec(out, mat[r], prec);
    }
    out << "]";
}

} // namespace

int main(int argc, char** argv) {
    bool smoke = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--smoke") == 0) smoke = true;
    }

    int omp_threads = 1;
#if defined(_OPENMP)
    omp_threads = omp_get_max_threads();
#endif

    std::cout << "====================================================================\n";
    std::cout << " NorthStar-CAE v10.0.0 Silicon Benchmark Suite"
              << (smoke ? " [SMOKE]" : " [FULL]") << "\n";
    std::cout << " OpenMP Threads: " << omp_threads << "\n";
    std::cout << "====================================================================\n";

    // ========================================================================
    // 1. v23 2D Natural-Convection Boussinesq Cavity (De Vahl Davis Benchmark)
    // ========================================================================
    struct NatConvCase {
        double Ra;
        int n;
        double tol;
        int max_iters;
        NatConv2DStats st;
        NaturalConvection2DVerification ver;
    };

    std::vector<NatConvCase> nc_cases;
    if (smoke) {
        nc_cases.push_back({1.0e4, 25, 1.0e-9, 15000, {}, {}});
    } else {
        nc_cases.push_back({1.0e3, 41, 1.0e-10, 30000, {}, {}});
        nc_cases.push_back({1.0e4, 65, 1.0e-10, 40000, {}, {}});
        nc_cases.push_back({1.0e5, 65, 5.0e-10, 40000, {}, {}});
    }

    std::vector<std::vector<double>> theta_plume_25;
    for (auto& c : nc_cases) {
        const auto prob = make_natural_convection_2d(c.n, c.n, c.Ra, 0.71);
        std::vector<double> psi, omega, theta;
        c.st = solve_v23_natural_convection_avx2(prob, psi, omega, theta, c.tol, c.max_iters);
        c.ver = verify_natural_convection_2d(prob, psi, omega, theta);
        std::cout << "[v23] Ra=" << std::scientific << std::setprecision(1) << c.Ra
                  << std::fixed << " (" << c.n << "x" << c.n << "): iters=" << c.st.outer_iters
                  << ", ms=" << std::setprecision(2) << c.st.elapsed_ms
                  << ", Nu=" << std::setprecision(4) << c.ver.nu_avg
                  << " (ref=" << std::setprecision(3) << c.ver.nu_ref
                  << ", err=" << std::setprecision(2) << (c.ver.nu_benchmark_rel_err * 100.0) << "%)"
                  << ", |psi|max=" << std::setprecision(4) << c.ver.psi_max_abs
                  << ", pass=" << (c.ver.passed ? "YES" : "NO") << "\n";
        if (!c.ver.passed) {
            std::cerr << "ERROR: v23 oracle failed at Ra=" << c.Ra << "\n";
            return 1;
        }
        // Save Ra=1e5 (or smoke Ra=1e4) thermal plume downsampled to 25x25 for dashboard SVG
        if ((!smoke && c.Ra > 5.0e4) || smoke) {
            const int M = 25;
            theta_plume_25.assign(M, std::vector<double>(M, 0.0));
            for (int r = 0; r < M; ++r) {
                const int j = (r * (c.n - 1)) / (M - 1);
                for (int col = 0; col < M; ++col) {
                    const int i = (col * (c.n - 1)) / (M - 1);
                    theta_plume_25[r][col] = theta[prob.idx(i, j)];
                }
            }
        }
    }

    // Speedup benchmark: v0 scalar GS vs v23 AVX2+OpenMP Red-Black SOR at Ra=1e4
    const int nc_bench_n = smoke ? 25 : 65;
    const auto prob_nc_bench = make_natural_convection_2d(nc_bench_n, nc_bench_n, 1.0e4, 0.71);
    std::vector<double> ps0, ws0, ts0, pa0, wa0, ta0;
    const auto nc_v0 = solve_v23_natural_convection_scalar(
        prob_nc_bench, ps0, ws0, ts0, smoke ? 1.0e-9 : 1.0e-10, 40000);
    const auto nc_v0_ver = verify_natural_convection_2d(prob_nc_bench, ps0, ws0, ts0);
    const auto nc_v23 = solve_v23_natural_convection_avx2(
        prob_nc_bench, pa0, wa0, ta0, smoke ? 1.0e-9 : 1.0e-10, 40000);
    const auto nc_v23_ver = verify_natural_convection_2d(prob_nc_bench, pa0, wa0, ta0);
    const double nc_speedup = nc_v0.elapsed_ms / std::max(nc_v23.elapsed_ms, 1.0e-6);
    std::cout << "[v23 Speedup] " << nc_bench_n << "x" << nc_bench_n << " Ra=1e4: "
              << "v0_scalar=" << std::fixed << std::setprecision(2) << nc_v0.elapsed_ms
              << " ms (" << nc_v0.outer_iters << " iters), v23_avx2=" << nc_v23.elapsed_ms
              << " ms (" << nc_v23.outer_iters << " iters), speedup=" << nc_speedup << "x\n";
    if (!nc_v0_ver.passed || !nc_v23_ver.passed) {
        std::cerr << "ERROR: v23 speedup benchmark oracle failed!\n";
        return 1;
    }

    // ========================================================================
    // 2. v24 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Solver
    // ========================================================================
    const int el_n = smoke ? 24 : 32;
    const int el_steps = smoke ? 20 : 200;

    // Aluminum 6061-T6 verification (32x32x32, 200 leapfrog steps)
    const auto prob_al = make_elastodynamics_3d(el_n, el_n, el_n, 0.01, 69.0e9, 0.33, 2700.0, 0.45);
    const auto wm_al = measure_v24_wave_speeds(prob_al);
    Elastodynamics3DFields f_al_s, f_al_a;
    const auto st_al_s = solve_v24_elastodynamics_scalar(prob_al, f_al_s, el_steps, true);
    const auto st_al_a = solve_v24_elastodynamics_avx2(prob_al, f_al_a, el_steps, true);
    const double al_eq_diff = elastodynamics_fields_rel_diff(f_al_s, f_al_a);
    const auto ver_al = verify_elastodynamics_3d(
        prob_al, wm_al.c_P_measured, wm_al.c_S_measured, st_al_a.energy_history, f_al_a, al_eq_diff);

    std::cout << "[v24 Al 6061-T6] " << el_n << "^3 (" << el_steps << " steps): "
              << "cP=" << std::fixed << std::setprecision(1) << ver_al.c_P_measured
              << "/" << ver_al.c_P_exact << " m/s (" << std::setprecision(2)
              << (ver_al.c_P_rel_err * 100.0) << "%), "
              << "cS=" << std::setprecision(1) << ver_al.c_S_measured
              << "/" << ver_al.c_S_exact << " m/s (" << std::setprecision(2)
              << (ver_al.c_S_rel_err * 100.0) << "%), "
              << "dE=" << std::scientific << std::setprecision(2) << ver_al.energy_max_rel_drift
              << ", eq_diff=" << al_eq_diff
              << ", pass=" << (ver_al.passed ? "YES" : "NO") << "\n";
    if (!ver_al.passed) {
        std::cerr << "ERROR: v24 Aluminum oracle failed!\n";
        return 1;
    }

    // Structural Steel verification
    const auto prob_st = make_elastodynamics_3d(el_n, el_n, el_n, 0.01, 210.0e9, 0.30, 7850.0, 0.45);
    const auto wm_st = measure_v24_wave_speeds(prob_st);
    Elastodynamics3DFields f_st_a;
    const auto st_st_a = solve_v24_elastodynamics_avx2(prob_st, f_st_a, smoke ? 40 : 100, true);
    const auto ver_st = verify_elastodynamics_3d(
        prob_st, wm_st.c_P_measured, wm_st.c_S_measured, st_st_a.energy_history, f_st_a, 0.0);
    if (!ver_st.passed) {
        std::cerr << "ERROR: v24 Steel oracle failed!\n";
        return 1;
    }

    // Extract midplane wavefield slice at step 18 (crisp 3D wavefront) for dashboard SVG
    std::vector<std::vector<double>> wave_slice_24;
    {
        Elastodynamics3DFields f_vis;
        (void)solve_v24_elastodynamics_avx2(prob_al, f_vis, smoke ? 10 : 18, false);
        const int M = 24;
        const int km = prob_al.nz / 2;
        wave_slice_24.assign(M, std::vector<double>(M, 0.0));
        for (int r = 0; r < M; ++r) {
            const int j = (r * (prob_al.ny - 1)) / (M - 1);
            for (int col = 0; col < M; ++col) {
                const int i = (col * (prob_al.nx - 1)) / (M - 1);
                wave_slice_24[r][col] = f_vis.vx[prob_al.idx(i, j, km)];
            }
        }
    }

    // Pure kernel throughput & speedup benchmark (32^3 and 48^3 in FULL mode)
    struct ElastoBenchRow {
        int n;
        int steps;
        double scalar_ms;
        double scalar_mcells;
        double avx2_ms;
        double avx2_mcells;
        double speedup;
    };
    std::vector<ElastoBenchRow> el_bench;
    const std::vector<int> el_grids = smoke ? std::vector<int>{24} : std::vector<int>{32, 48};
    for (int gn : el_grids) {
        const auto pg = make_elastodynamics_3d(gn, gn, gn, 0.01, 69.0e9, 0.33, 2700.0, 0.45);
        Elastodynamics3DFields fg0, fg1;
        // Warmup
        (void)solve_v24_elastodynamics_avx2(pg, fg1, 10, false);
        const auto b0 = solve_v24_elastodynamics_scalar(pg, fg0, el_steps, false);
        double best_avx_ms = 1.0e30;
        double best_avx_mc = 0.0;
        const int reps = smoke ? 1 : 2;
        for (int r = 0; r < reps; ++r) {
            const auto b1 = solve_v24_elastodynamics_avx2(pg, fg1, el_steps, false);
            if (b1.elapsed_ms < best_avx_ms) {
                best_avx_ms = b1.elapsed_ms;
                best_avx_mc = b1.mcells_per_sec;
            }
        }
        const double sp = b0.elapsed_ms / std::max(best_avx_ms, 1.0e-6);
        el_bench.push_back({gn, el_steps, b0.elapsed_ms, b0.mcells_per_sec, best_avx_ms, best_avx_mc, sp});
        std::cout << "[v24 Speedup] " << gn << "^3 (" << el_steps << " steps): "
                  << "scalar=" << std::fixed << std::setprecision(2) << b0.elapsed_ms
                  << " ms (" << std::setprecision(1) << b0.mcells_per_sec << " Mc/s), "
                  << "avx2+omp=" << std::setprecision(2) << best_avx_ms
                  << " ms (" << std::setprecision(1) << best_avx_mc << " Mc/s), "
                  << "speedup=" << std::setprecision(2) << sp << "x\n";
    }

    if (smoke) {
        std::cout << "[SMOKE PASS] v10.0.0 smoke benchmark verified cleanly.\n";
        return 0;
    }

    // Write results/cae_v10_results.json
    std::ofstream out("results/cae_v10_results.json");
    if (!out) {
        std::cerr << "ERROR: cannot open results/cae_v10_results.json for writing\n";
        return 1;
    }

    out << "{\n";
    out << "  \"version\": \"10.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // v23 section
    out << "  \"natural_convection_2d\": {\n";
    out << "    \"Pr\": 0.71,\n";
    out << "    \"benchmark_cases\": [\n";
    for (std::size_t k = 0; k < nc_cases.size(); ++k) {
        const auto& c = nc_cases[k];
        out << "      {\n";
        out << "        \"Ra\": " << std::fixed << std::setprecision(1) << c.Ra << ",\n";
        out << "        \"grid\": \"" << c.n << "x" << c.n << "\",\n";
        out << "        \"outer_iters\": " << c.st.outer_iters << ",\n";
        out << "        \"elapsed_ms\": " << std::fixed << std::setprecision(3) << c.st.elapsed_ms << ",\n";
        out << "        \"nu_hot\": " << std::fixed << std::setprecision(6) << c.ver.nu_hot << ",\n";
        out << "        \"nu_cold\": " << std::fixed << std::setprecision(6) << c.ver.nu_cold << ",\n";
        out << "        \"nu_avg\": " << std::fixed << std::setprecision(6) << c.ver.nu_avg << ",\n";
        out << "        \"nu_ref\": " << std::fixed << std::setprecision(3) << c.ver.nu_ref << ",\n";
        out << "        \"nu_benchmark_rel_err\": " << std::scientific << std::setprecision(6) << c.ver.nu_benchmark_rel_err << ",\n";
        out << "        \"nu_balance_rel_err\": " << std::scientific << std::setprecision(6) << c.ver.nu_balance_rel_err << ",\n";
        out << "        \"psi_max_abs\": " << std::fixed << std::setprecision(5) << c.ver.psi_max_abs << ",\n";
        out << "        \"psi_ref\": " << std::fixed << std::setprecision(3) << de_vahl_davis_ref_psi_max(c.Ra, 0.71) << ",\n";
        out << "        \"poisson_res_inf\": " << std::scientific << std::setprecision(6) << c.ver.poisson_res_inf << ",\n";
        out << "        \"vorticity_res_inf\": " << std::scientific << std::setprecision(6) << c.ver.vorticity_res_inf << ",\n";
        out << "        \"energy_res_inf\": " << std::scientific << std::setprecision(6) << c.ver.energy_res_inf << ",\n";
        out << "        \"oracle_pass\": " << (c.ver.passed ? "true" : "false") << "\n";
        out << "      }" << (k + 1 < nc_cases.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    out << "    \"speedup_benchmark\": {\n";
    out << "      \"grid\": \"" << nc_bench_n << "x" << nc_bench_n << "\",\n";
    out << "      \"Ra\": 10000.0,\n";
    out << "      \"v0_scalar_iters\": " << nc_v0.outer_iters << ",\n";
    out << "      \"v0_scalar_ms\": " << std::fixed << std::setprecision(3) << nc_v0.elapsed_ms << ",\n";
    out << "      \"v0_oracle_pass\": " << (nc_v0_ver.passed ? "true" : "false") << ",\n";
    out << "      \"v23_avx2_iters\": " << nc_v23.outer_iters << ",\n";
    out << "      \"v23_avx2_ms\": " << std::fixed << std::setprecision(3) << nc_v23.elapsed_ms << ",\n";
    out << "      \"v23_oracle_pass\": " << (nc_v23_ver.passed ? "true" : "false") << ",\n";
    out << "      \"speedup_vs_v0\": " << std::fixed << std::setprecision(2) << nc_speedup << "\n";
    out << "    },\n";
    out << "    \"theta_plume_Ra1e5\": ";
    write_json_2d(out, theta_plume_25, 4);
    out << "\n  },\n";

    // v24 section
    out << "  \"elastodynamics_3d\": {\n";
    out << "    \"aluminum_6061\": {\n";
    out << "      \"grid\": \"" << el_n << "x" << el_n << "x" << el_n << "\",\n";
    out << "      \"cells\": " << prob_al.n_cells() << ",\n";
    out << "      \"steps\": " << el_steps << ",\n";
    out << "      \"E_GPa\": 69.0,\n";
    out << "      \"nu\": 0.33,\n";
    out << "      \"rho_kg_m3\": 2700.0,\n";
    out << "      \"c_P_exact\": " << std::fixed << std::setprecision(2) << ver_al.c_P_exact << ",\n";
    out << "      \"c_P_measured\": " << std::fixed << std::setprecision(2) << ver_al.c_P_measured << ",\n";
    out << "      \"c_P_rel_err\": " << std::scientific << std::setprecision(6) << ver_al.c_P_rel_err << ",\n";
    out << "      \"c_S_exact\": " << std::fixed << std::setprecision(2) << ver_al.c_S_exact << ",\n";
    out << "      \"c_S_measured\": " << std::fixed << std::setprecision(2) << ver_al.c_S_measured << ",\n";
    out << "      \"c_S_rel_err\": " << std::scientific << std::setprecision(6) << ver_al.c_S_rel_err << ",\n";
    out << "      \"energy_initial\": " << std::scientific << std::setprecision(6) << ver_al.energy_initial << ",\n";
    out << "      \"energy_final\": " << std::scientific << std::setprecision(6) << ver_al.energy_final << ",\n";
    out << "      \"energy_max_rel_drift\": " << std::scientific << std::setprecision(6) << ver_al.energy_max_rel_drift << ",\n";
    out << "      \"scalar_vs_avx2_rel_diff\": " << std::scientific << std::setprecision(6) << al_eq_diff << ",\n";
    out << "      \"oracle_pass\": " << (ver_al.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"steel_structural\": {\n";
    out << "      \"grid\": \"" << el_n << "x" << el_n << "x" << el_n << "\",\n";
    out << "      \"E_GPa\": 210.0,\n";
    out << "      \"nu\": 0.30,\n";
    out << "      \"rho_kg_m3\": 7850.0,\n";
    out << "      \"c_P_exact\": " << std::fixed << std::setprecision(2) << ver_st.c_P_exact << ",\n";
    out << "      \"c_P_measured\": " << std::fixed << std::setprecision(2) << ver_st.c_P_measured << ",\n";
    out << "      \"c_P_rel_err\": " << std::scientific << std::setprecision(6) << ver_st.c_P_rel_err << ",\n";
    out << "      \"c_S_exact\": " << std::fixed << std::setprecision(2) << ver_st.c_S_exact << ",\n";
    out << "      \"c_S_measured\": " << std::fixed << std::setprecision(2) << ver_st.c_S_measured << ",\n";
    out << "      \"c_S_rel_err\": " << std::scientific << std::setprecision(6) << ver_st.c_S_rel_err << ",\n";
    out << "      \"energy_max_rel_drift\": " << std::scientific << std::setprecision(6) << ver_st.energy_max_rel_drift << ",\n";
    out << "      \"oracle_pass\": " << (ver_st.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"throughput_benchmarks\": [\n";
    for (std::size_t k = 0; k < el_bench.size(); ++k) {
        const auto& b = el_bench[k];
        out << "      {\n";
        out << "        \"grid\": \"" << b.n << "x" << b.n << "x" << b.n << "\",\n";
        out << "        \"cells\": " << (static_cast<std::size_t>(b.n) * b.n * b.n) << ",\n";
        out << "        \"steps\": " << b.steps << ",\n";
        out << "        \"v0_scalar_ms\": " << std::fixed << std::setprecision(3) << b.scalar_ms << ",\n";
        out << "        \"v0_scalar_mcells_s\": " << std::fixed << std::setprecision(2) << b.scalar_mcells << ",\n";
        out << "        \"v24_avx2_omp_ms\": " << std::fixed << std::setprecision(3) << b.avx2_ms << ",\n";
        out << "        \"v24_avx2_omp_mcells_s\": " << std::fixed << std::setprecision(2) << b.avx2_mcells << ",\n";
        out << "        \"speedup_vs_v0\": " << std::fixed << std::setprecision(2) << b.speedup << "\n";
        out << "      }" << (k + 1 < el_bench.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    out << "    \"vx_midplane_slice\": ";
    write_json_2d(out, wave_slice_24, 4);
    out << "\n  }\n";
    out << "}\n";
    out.close();

    std::cout << "Wrote results/cae_v10_results.json successfully.\n";
    return 0;
}
