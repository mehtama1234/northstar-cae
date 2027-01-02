#include "../oracle/cae_v8_oracle.hpp"
#include "../solvers/v19_3d_cht_coldplate.hpp"
#include "../solvers/v20_vibro_acoustics.hpp"

#include <algorithm>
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
    std::cout << " NorthStar-CAE v8.0.0 Silicon Benchmark Suite"
              << (smoke ? " [SMOKE]" : " [FULL]") << "\n";
    std::cout << " OpenMP Threads: " << omp_threads << "\n";
    std::cout << "====================================================================\n";

    // ========================================================================
    // 1. v19 3D Conjugate Heat Transfer (CHT) Pin-Fin Liquid-Cooled Cold-Plate
    // ========================================================================
    const int nx = smoke ? 17 : 33;
    const int ny = smoke ? 17 : 33;
    const int nz = smoke ? 9 : 17;

    const Cht3DProblem cht_pin = make_cht3d_coldplate(nx, ny, nz, true, 1000.0, 0.06);
    const Cht3DProblem cht_flat = make_cht3d_coldplate(nx, ny, nz, false, 1000.0, 0.06);

    // Warm up OpenMP pool
    std::vector<double> T_pin_avx, T_flat_avx;
    (void)solve_v19_cht3d_avx2_bicgstab(cht_pin, T_pin_avx, 1e-11, 2000);

    const auto st_pin_avx = solve_v19_cht3d_avx2_bicgstab(cht_pin, T_pin_avx, 1e-11, 2000);
    const auto ver_pin_avx = verify_cht3d_pde(cht_pin, T_pin_avx, 1e-10, 1e-10);

    const auto st_flat_avx = solve_v19_cht3d_avx2_bicgstab(cht_flat, T_flat_avx, 1e-11, 2000);
    const auto ver_flat_avx = verify_cht3d_pde(cht_flat, T_flat_avx, 1e-10, 1e-10);

    // Matched-grid scalar Gauss-Seidel vs v19 AVX2+OMP speedup benchmark (both oracle PASS)
    const int bnx = smoke ? 13 : 21;
    const int bny = smoke ? 13 : 21;
    const int bnz = smoke ? 7 : 11;
    const Cht3DProblem cht_bench = make_cht3d_coldplate(bnx, bny, bnz, true, 1000.0, 0.06);
    std::vector<double> T_bench_gs, T_bench_avx;
    const auto st_pin_gs = solve_v0_cht3d_scalar_gs(cht_bench, T_bench_gs, 1e-12, 120000);
    const auto ver_pin_gs = verify_cht3d_pde(cht_bench, T_bench_gs, 1e-10, 1e-10);
    const auto st_bench_avx = solve_v19_cht3d_avx2_bicgstab(cht_bench, T_bench_avx, 1e-12, 2000);
    const auto ver_bench_avx = verify_cht3d_pde(cht_bench, T_bench_avx, 1e-10, 1e-10);

    const double cht_speedup = st_pin_gs.elapsed_ms / std::max(st_bench_avx.elapsed_ms, 1e-6);
    const double delta_t_max = ver_flat_avx.T_max - ver_pin_avx.T_max;
    const double delta_t_pct =
        100.0 * delta_t_max / std::max(ver_flat_avx.T_max - cht_flat.T_in, 1e-9);

    std::cout << "\n[v19] 3D CHT Cold-Plate (" << nx << "x" << ny << "x" << nz << " = "
              << cht_pin.n_cells() << " cells, 1000 W, 0.06 kg/s):\n";
    std::cout << "  Matched Speedup (" << bnx << "x" << bny << "x" << bnz << "): "
              << "v0 Scalar GS=" << std::fixed << std::setprecision(2) << st_pin_gs.elapsed_ms
              << " ms (" << st_pin_gs.iterations << " iters, oracle="
              << (ver_pin_gs.passed ? "PASS" : "FAIL") << ") vs v19 AVX2+OMP="
              << st_bench_avx.elapsed_ms << " ms (" << st_bench_avx.iterations
              << " iters, oracle=" << (ver_bench_avx.passed ? "PASS" : "FAIL")
              << ") -> speedup=" << cht_speedup << "x\n";
    std::cout << "  v19 AVX2+OMP   (Pin-Fin 33x33x17): " << std::fixed << std::setprecision(2)
              << st_pin_avx.elapsed_ms << " ms (" << st_pin_avx.iterations
              << " iters), res=" << fmt_sci(ver_pin_avx.rel_residual_inf)
              << ", eb=" << fmt_sci(ver_pin_avx.energy_balance_rel_err)
              << ", T_max=" << ver_pin_avx.T_max << " C, oracle="
              << (ver_pin_avx.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  v19 AVX2+OMP (Flat Base 33x33x17): " << std::fixed << std::setprecision(2)
              << st_flat_avx.elapsed_ms << " ms (" << st_flat_avx.iterations
              << " iters), T_max=" << ver_flat_avx.T_max << " C"
              << ", T_max reduction=" << delta_t_max << " C (" << delta_t_pct << "% of dT)"
              << ", oracle=" << (ver_flat_avx.passed ? "PASS" : "FAIL") << "\n";

    // Extract (x, z) thermal cross-section at j_mid (through a pin-fin row) and bottom die plane
    const int j_slice = (ny >= 17) ? (2 + 4 * ((ny - 5) / 8)) : (ny / 2);
    std::vector<std::vector<double>> xz_temp_pin(
        static_cast<std::size_t>(nz), std::vector<double>(static_cast<std::size_t>(nx), 0.0));
    std::vector<std::vector<double>> xz_solid_pin(
        static_cast<std::size_t>(nz), std::vector<double>(static_cast<std::size_t>(nx), 0.0));
    for (int kz = 0; kz < nz; ++kz) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = cht_pin.idx(i, j_slice, kz);
            xz_temp_pin[static_cast<std::size_t>(kz)][static_cast<std::size_t>(i)] = T_pin_avx[id];
            xz_solid_pin[static_cast<std::size_t>(kz)][static_cast<std::size_t>(i)] =
                static_cast<double>(cht_pin.solid[id]);
        }
    }

    // ========================================================================
    // 2. v20 Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity
    // ========================================================================
    const int nx_e = smoke ? 8 : 12;
    const int ny_e = smoke ? 6 : 9;
    const int n_freqs = smoke ? 16 : 64;

    const VibroAcousticProblem va_base = make_vibro_acoustic_cavity(nx_e, ny_e, 0.007, 0.015, 0.005);
    const VibroAcousticMatrices mat_base = assemble_vibro_acoustic_matrices(va_base);

    const VibroAcousticProblem va_tuned = make_vibro_acoustic_cavity(nx_e, ny_e, 0.011, 0.06, 0.005);
    const VibroAcousticMatrices mat_tuned = assemble_vibro_acoustic_matrices(va_tuned);

    double plate_f1_num = 0.0, cavity_f11_num = 0.0;
    compute_v20_uncoupled_modes(va_base, mat_base, plate_f1_num, cavity_f11_num);
    const auto mode_ver = verify_vibro_acoustic_modes(va_base, plate_f1_num, cavity_f11_num, 1e-4);

    std::complex<double> p_rec{0.0, 0.0}, u_rec{0.0, 0.0};
    solve_v20_reciprocity_pair(va_base, mat_base, 360.0, 5, mat_base.n_f / 2, p_rec, u_rec);
    double reciprocity_err = 1.0;
    const bool reciprocity_ok =
        verify_vibro_acoustic_reciprocity(p_rec, u_rec, reciprocity_err, 1e-10);

    const auto sw_serial =
        solve_v20_vibro_acoustic_sweep(va_base, mat_base, 50.0, 800.0, n_freqs, false);
    const auto sw_base_omp =
        solve_v20_vibro_acoustic_sweep(va_base, mat_base, 50.0, 800.0, n_freqs, true);
    const auto sw_tuned_omp =
        solve_v20_vibro_acoustic_sweep(va_tuned, mat_tuned, 50.0, 800.0, n_freqs, true);

    const double va_speedup = sw_serial.elapsed_ms / std::max(sw_base_omp.elapsed_ms, 1e-6);
    const double spl_reduction_db = sw_base_omp.peak_spl_db - sw_tuned_omp.peak_spl_db;

    // Extract 2D acoustic pressure magnitude field |p(x,y)| at baseline peak resonance frequency
    const auto peak_sol = solve_v20_vibro_acoustic_single(va_base, mat_base, sw_base_omp.peak_freq_hz);
    const int n_fx = va_base.n_fx();
    const int n_fy = va_base.n_fy();
    std::vector<std::vector<double>> p_mag_2d(
        static_cast<std::size_t>(n_fy), std::vector<double>(static_cast<std::size_t>(n_fx), 0.0));
    for (int iy = 0; iy < n_fy; ++iy) {
        for (int ix = 0; ix < n_fx; ++ix) {
            p_mag_2d[static_cast<std::size_t>(iy)][static_cast<std::size_t>(ix)] =
                std::abs(peak_sol.p[static_cast<std::size_t>(iy * n_fx + ix)]);
        }
    }

    std::cout << "\n[v20] Coupled 2D Vibro-Acoustic Cavity-Plate ("
              << mat_base.n_s << " struct + " << mat_base.n_f << " acoustic = "
              << (mat_base.n_s + mat_base.n_f) << " DOFs, " << n_freqs << " freqs 50-800 Hz):\n";
    std::cout << "  Uncoupled Modes: plate f1=" << std::fixed << std::setprecision(3) << plate_f1_num
              << " Hz (exact=" << mode_ver.plate_f1_exact << ", err=" << fmt_sci(mode_ver.plate_f1_rel_err)
              << "), cavity f11=" << cavity_f11_num
              << " Hz (exact=" << mode_ver.cavity_f11_exact << ", err=" << fmt_sci(mode_ver.cavity_f11_rel_err)
              << "), oracle=" << (mode_ver.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Betti-Maxwell Reciprocity err=" << fmt_sci(reciprocity_err)
              << ", oracle=" << (reciprocity_ok ? "PASS" : "FAIL") << "\n";
    std::cout << "  Sweep Serial (1T): " << std::setprecision(2) << sw_serial.elapsed_ms
              << " ms | OpenMP (" << omp_threads << "T): " << sw_base_omp.elapsed_ms
              << " ms | Speedup: " << va_speedup << "x\n";
    std::cout << "  Baseline (7mm, eta=0.015): peak=" << sw_base_omp.peak_spl_db
              << " dB @ " << sw_base_omp.peak_freq_hz << " Hz, max_res="
              << fmt_sci(sw_base_omp.max_coupled_rel_res) << "\n";
    std::cout << "  Tuned   (11mm, eta=0.060): peak=" << sw_tuned_omp.peak_spl_db
              << " dB @ " << sw_tuned_omp.peak_freq_hz << " Hz, max_res="
              << fmt_sci(sw_tuned_omp.max_coupled_rel_res)
              << " | Peak SPL Reduction: " << spl_reduction_db << " dB\n";

    if (smoke) {
        const bool ok = ver_pin_avx.passed && ver_pin_gs.passed && ver_bench_avx.passed &&
                        ver_flat_avx.passed && mode_ver.passed && reciprocity_ok &&
                        sw_serial.all_oracle_pass && sw_base_omp.all_oracle_pass &&
                        sw_tuned_omp.all_oracle_pass;
        std::cout << "\n[SMOKE] Overall status: " << (ok ? "PASS" : "FAIL") << "\n";
        return ok ? 0 : 1;
    }

    // Write results/cae_v8_results.json
    std::ofstream out("results/cae_v8_results.json");
    out << "{\n";
    out << "  \"version\": \"8.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    out << "  \"cht_3d_coldplate\": {\n";
    out << "    \"grid\": \"" << nx << "x" << ny << "x" << nz << "\",\n";
    out << "    \"nx\": " << nx << ",\n";
    out << "    \"ny\": " << ny << ",\n";
    out << "    \"nz\": " << nz << ",\n";
    out << "    \"cells\": " << cht_pin.n_cells() << ",\n";
    out << "    \"speedup_grid\": \"" << bnx << "x" << bny << "x" << bnz << "\",\n";
    out << "    \"total_power_w\": " << std::fixed << std::setprecision(1) << cht_pin.total_power_w << ",\n";
    out << "    \"mass_flow_kg_s\": " << std::setprecision(4) << cht_pin.mass_flow_kg_s << ",\n";
    out << "    \"T_in_C\": " << std::setprecision(2) << cht_pin.T_in << ",\n";
    out << "    \"v0_scalar_gs_pinfin\": {\n";
    out << "      \"grid\": \"" << bnx << "x" << bny << "x" << bnz << "\",\n";
    out << "      \"elapsed_ms\": " << std::setprecision(2) << st_pin_gs.elapsed_ms << ",\n";
    out << "      \"iterations\": " << st_pin_gs.iterations << ",\n";
    out << "      \"rel_residual_inf\": " << std::scientific << std::setprecision(6) << ver_pin_gs.rel_residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_pin_gs.energy_balance_rel_err << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(4) << ver_pin_gs.T_max << ",\n";
    out << "      \"T_out_bulk_C\": " << ver_pin_gs.T_out_bulk << ",\n";
    out << "      \"monotonic\": " << (ver_pin_gs.monotonic ? "true" : "false") << ",\n";
    out << "      \"oracle_pass\": " << (ver_pin_gs.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v19_avx2_omp_speedup_grid\": {\n";
    out << "      \"grid\": \"" << bnx << "x" << bny << "x" << bnz << "\",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << st_bench_avx.elapsed_ms << ",\n";
    out << "      \"iterations\": " << st_bench_avx.iterations << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(2) << cht_speedup << ",\n";
    out << "      \"rel_residual_inf\": " << std::scientific << std::setprecision(6) << ver_bench_avx.rel_residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_bench_avx.energy_balance_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (ver_bench_avx.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v19_avx2_omp_pinfin\": {\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << st_pin_avx.elapsed_ms << ",\n";
    out << "      \"iterations\": " << st_pin_avx.iterations << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(2) << cht_speedup << ",\n";
    out << "      \"rel_residual_inf\": " << std::scientific << std::setprecision(6) << ver_pin_avx.rel_residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_pin_avx.energy_balance_rel_err << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(4) << ver_pin_avx.T_max << ",\n";
    out << "      \"T_min_C\": " << ver_pin_avx.T_min << ",\n";
    out << "      \"T_out_bulk_C\": " << ver_pin_avx.T_out_bulk << ",\n";
    out << "      \"monotonic\": " << (ver_pin_avx.monotonic ? "true" : "false") << ",\n";
    out << "      \"oracle_pass\": " << (ver_pin_avx.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v19_avx2_omp_flat\": {\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << st_flat_avx.elapsed_ms << ",\n";
    out << "      \"iterations\": " << st_flat_avx.iterations << ",\n";
    out << "      \"rel_residual_inf\": " << std::scientific << std::setprecision(6) << ver_flat_avx.rel_residual_inf << ",\n";
    out << "      \"energy_balance_rel_err\": " << ver_flat_avx.energy_balance_rel_err << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(4) << ver_flat_avx.T_max << ",\n";
    out << "      \"T_min_C\": " << ver_flat_avx.T_min << ",\n";
    out << "      \"T_out_bulk_C\": " << ver_flat_avx.T_out_bulk << ",\n";
    out << "      \"monotonic\": " << (ver_flat_avx.monotonic ? "true" : "false") << ",\n";
    out << "      \"oracle_pass\": " << (ver_flat_avx.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"t_max_reduction_C\": " << std::fixed << std::setprecision(4) << delta_t_max << ",\n";
    out << "    \"t_max_reduction_pct_of_dT\": " << std::setprecision(2) << delta_t_pct << ",\n";
    out << "    \"xz_temp_pinfin\": ";
    write_json_2d(out, xz_temp_pin, 2);
    out << ",\n";
    out << "    \"xz_solid_pinfin\": ";
    write_json_2d(out, xz_solid_pin, 0);
    out << "\n  },\n";

    out << "  \"vibro_acoustics\": {\n";
    out << "    \"nx_e\": " << nx_e << ",\n";
    out << "    \"ny_e\": " << ny_e << ",\n";
    out << "    \"n_struct_dofs\": " << mat_base.n_s << ",\n";
    out << "    \"n_acoustic_dofs\": " << mat_base.n_f << ",\n";
    out << "    \"n_total_dofs\": " << (mat_base.n_s + mat_base.n_f) << ",\n";
    out << "    \"n_freqs\": " << n_freqs << ",\n";
    out << "    \"f_min_hz\": 50.0,\n";
    out << "    \"f_max_hz\": 800.0,\n";
    out << "    \"uncoupled_modes\": {\n";
    out << "      \"plate_f1_num_hz\": " << std::fixed << std::setprecision(4) << plate_f1_num << ",\n";
    out << "      \"plate_f1_exact_hz\": " << mode_ver.plate_f1_exact << ",\n";
    out << "      \"plate_f1_rel_err\": " << std::scientific << std::setprecision(6) << mode_ver.plate_f1_rel_err << ",\n";
    out << "      \"plate_f2_exact_hz\": " << std::fixed << std::setprecision(4) << va_base.plate_f_exact(2) << ",\n";
    out << "      \"cavity_f10_exact_hz\": " << va_base.cavity_f_exact(1, 0) << ",\n";
    out << "      \"cavity_f01_exact_hz\": " << va_base.cavity_f_exact(0, 1) << ",\n";
    out << "      \"cavity_f11_num_hz\": " << cavity_f11_num << ",\n";
    out << "      \"cavity_f11_exact_hz\": " << mode_ver.cavity_f11_exact << ",\n";
    out << "      \"cavity_f11_rel_err\": " << std::scientific << std::setprecision(6) << mode_ver.cavity_f11_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (mode_ver.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"reciprocity_rel_err\": " << std::scientific << std::setprecision(6) << reciprocity_err << ",\n";
    out << "    \"reciprocity_pass\": " << (reciprocity_ok ? "true" : "false") << ",\n";
    out << "    \"v0_serial_sweep\": {\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << sw_serial.elapsed_ms << ",\n";
    out << "      \"max_coupled_rel_res\": " << std::scientific << std::setprecision(6) << sw_serial.max_coupled_rel_res << ",\n";
    out << "      \"oracle_pass\": " << (sw_serial.all_oracle_pass ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v20_baseline_7mm\": {\n";
    out << "      \"thickness_mm\": 7.0,\n";
    out << "      \"eta_s\": 0.015,\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << sw_base_omp.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(2) << va_speedup << ",\n";
    out << "      \"peak_spl_db\": " << std::setprecision(3) << sw_base_omp.peak_spl_db << ",\n";
    out << "      \"peak_freq_hz\": " << std::setprecision(2) << sw_base_omp.peak_freq_hz << ",\n";
    out << "      \"mean_spl_db\": " << std::setprecision(3) << sw_base_omp.mean_spl_db << ",\n";
    out << "      \"max_coupled_rel_res\": " << std::scientific << std::setprecision(6) << sw_base_omp.max_coupled_rel_res << ",\n";
    out << "      \"max_power_err\": " << sw_base_omp.max_power_err << ",\n";
    out << "      \"oracle_pass\": " << (sw_base_omp.all_oracle_pass ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v20_tuned_11mm\": {\n";
    out << "      \"thickness_mm\": 11.0,\n";
    out << "      \"eta_s\": 0.06,\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(2) << sw_tuned_omp.elapsed_ms << ",\n";
    out << "      \"peak_spl_db\": " << std::setprecision(3) << sw_tuned_omp.peak_spl_db << ",\n";
    out << "      \"peak_freq_hz\": " << std::setprecision(2) << sw_tuned_omp.peak_freq_hz << ",\n";
    out << "      \"mean_spl_db\": " << std::setprecision(3) << sw_tuned_omp.mean_spl_db << ",\n";
    out << "      \"max_coupled_rel_res\": " << std::scientific << std::setprecision(6) << sw_tuned_omp.max_coupled_rel_res << ",\n";
    out << "      \"max_power_err\": " << sw_tuned_omp.max_power_err << ",\n";
    out << "      \"oracle_pass\": " << (sw_tuned_omp.all_oracle_pass ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"peak_spl_reduction_db\": " << std::fixed << std::setprecision(3) << spl_reduction_db << ",\n";
    out << "    \"freqs_hz\": ";
    write_json_vec(out, sw_base_omp.freqs_hz, 2);
    out << ",\n";
    out << "    \"baseline_spl_db\": ";
    write_json_vec(out, sw_base_omp.spl_db, 3);
    out << ",\n";
    out << "    \"tuned_spl_db\": ";
    write_json_vec(out, sw_tuned_omp.spl_db, 3);
    out << ",\n";
    out << "    \"peak_cavity_p_mag\": ";
    write_json_2d(out, p_mag_2d, 4);
    out << "\n  }\n";
    out << "}\n";
    out.close();

    std::cout << "\nWrote results/cae_v8_results.json\n";
    return 0;
}
