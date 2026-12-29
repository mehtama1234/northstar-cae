#include "../oracle/cae_v3_oracle.hpp"
#include "../solvers/v7_cht_coldplate.hpp"
#include "../solvers/v8_elasticity_3d_hex8.hpp"
#include "../solvers/v9_helmholtz_waveguide.hpp"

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

struct ChtRow {
    int n = 0;
    ChtSolveStats v0{};
    ChtVerificationResult v0_ver{};
    ChtSolveStats v7{};
    ChtVerificationResult v7_ver{};
    double speedup = 0.0;
    std::vector<double> T_final;
};

struct ChtSweepRow {
    double u_mean = 0.0;
    double elapsed_ms = 0.0;
    int iters = 0;
    ChtVerificationResult ver{};
};

struct HelmRow {
    int n = 0;
    double k = 0.0;
    HelmholtzSolveStats v0{};
    HelmholtzVerificationResult v0_ver{};
    HelmholtzSolveStats v9{};
    HelmholtzVerificationResult v9_ver{};
    double speedup = 0.0;
    std::vector<double> E_re;
    std::vector<double> E_im;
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
    std::cout << " NorthStar-CAE v3.0.0 — CHT Cold-Plate, 3D Hex8 FEM & RF Helmholtz\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: v7 2D Liquid-Cooled AI Cold-Plate CHT (65x65 & 129x129 + Sweep)
    // ------------------------------------------------------------------------
    std::cout << "[1/3] v7 2D Liquid-Cooled AI Cold-Plate CHT (1000 W, Scalar GS vs AVX2+OMP BiCGSTAB)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const std::vector<int> cht_grids = smoke_mode ? std::vector<int>{17} : std::vector<int>{65, 129};
    std::vector<ChtRow> cht_rows;

    std::cout << std::left << std::setw(10) << "Grid"
              << std::setw(10) << "Cells"
              << std::setw(14) << "v0 GS (ms)"
              << std::setw(14) << "v7 BiCG (ms)"
              << std::setw(10) << "v7 / v0"
              << std::setw(12) << "v7 ||r||"
              << std::setw(12) << "Energy Bal"
              << "T_max (C)\n";

    for (int n : cht_grids) {
        const auto prob = make_ai_coldplate_cht(n, n, 0.8);
        ChtRow row{};
        row.n = n;

        std::vector<double> T0;
        row.v0 = solve_v0_cht_scalar_gs(prob, T0, 5e-13, 250000);
        row.v0_ver = verify_cht_pde(prob, T0);

        std::vector<double> T7;
        row.v7 = solve_v7_cht_avx2_bicgstab(prob, T7, 5e-13, 500);
        row.v7_ver = verify_cht_pde(prob, T7);

        row.speedup = row.v0.elapsed_ms / std::max(row.v7.elapsed_ms, 1e-6);
        row.T_final = std::move(T7);

        std::cout << std::left << std::setw(10) << (std::to_string(n) + "x" + std::to_string(n))
                  << std::setw(10) << (n * n)
                  << std::fixed << std::setprecision(2)
                  << std::setw(14) << row.v0.elapsed_ms
                  << std::setw(14) << row.v7.elapsed_ms
                  << std::setw(10) << (std::to_string(static_cast<int>(std::round(row.speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v7_ver.residual_inf)
                  << std::setw(12) << fmt_sci(row.v7_ver.energy_balance_rel_err)
                  << std::setprecision(2) << row.v7_ver.T_max << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v7_ver.passed) {
            std::cerr << "[ERROR] Frozen v3 CHT oracle REJECTED " << n << "x" << n << "!\n";
            all_ok = false;
        }
        if (!smoke_mode && n >= 129 && row.speedup < 8.0) {
            std::cerr << "[ERROR] v7 CHT speedup < 8x on 129x129 (" << row.speedup << "x)\n";
            all_ok = false;
        }
        cht_rows.push_back(std::move(row));
    }

    // Parametric coolant velocity sweep showing verified T_max drop
    const std::vector<double> u_sweep = smoke_mode
        ? std::vector<double>{0.40, 1.60}
        : std::vector<double>{0.25, 0.50, 1.00, 2.00};
    const int sweep_n = smoke_mode ? 17 : 65;
    std::vector<ChtSweepRow> sweep_rows;
    std::cout << "\n  Parametric Coolant Velocity Sweep (" << sweep_n << "x" << sweep_n << ", 1000 W):\n";
    for (double u_m : u_sweep) {
        const auto prob = make_ai_coldplate_cht(sweep_n, sweep_n, u_m);
        std::vector<double> Ts;
        const auto st = solve_v7_cht_avx2_bicgstab(prob, Ts, 5e-13, 500);
        const auto vr = verify_cht_pde(prob, Ts);
        std::cout << "    u_mean=" << std::fixed << std::setprecision(2) << u_m
                  << " m/s | T_max=" << std::setprecision(2) << vr.T_max
                  << " C | T_out_bulk=" << vr.T_out_bulk
                  << " C | ||r||=" << fmt_sci(vr.residual_inf)
                  << " | EB=" << fmt_sci(vr.energy_balance_rel_err)
                  << " | " << (vr.passed ? "PASS" : "FAIL") << "\n";
        if (!vr.passed) {
            std::cerr << "[ERROR] CHT sweep failed oracle at u_mean=" << u_m << "\n";
            all_ok = false;
        }
        sweep_rows.push_back(ChtSweepRow{u_m, st.elapsed_ms, st.iterations, vr});
    }
    for (std::size_t i = 1; i < sweep_rows.size(); ++i) {
        if (sweep_rows[i].ver.T_max >= sweep_rows[i - 1].ver.T_max) {
            std::cerr << "[ERROR] CHT sweep T_max did not drop with increasing coolant velocity!\n";
            all_ok = false;
        }
    }

    // ------------------------------------------------------------------------
    // Part 2: v8 3D Hex8 Linear Elasticity Cantilever Bracket FEM (24x8x8)
    // ------------------------------------------------------------------------
    std::cout << "\n[2/3] v8 3D Hex8 Linear Elasticity Cantilever Bracket (Scalar CG vs AVX2+OMP PCG)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int h8_nx = smoke_mode ? 8 : 24;
    const int h8_ny = smoke_mode ? 4 : 8;
    const int h8_nz = smoke_mode ? 4 : 8;
    const auto h8_prob = make_cantilever_bracket_3d(h8_nx, h8_ny, h8_nz, -100.0);

    std::vector<double> u0_h8, u8_h8;
    const auto h8_v0 = solve_v0_hex8_scalar_cg(h8_prob, u0_h8, 2e-11, 5000);
    const auto h8_v0_ver = verify_hex8_elasticity(h8_prob, u0_h8);

    const auto h8_v8 = solve_v8_hex8_avx2_pcg(h8_prob, u8_h8, 2e-11, 5000);
    const auto h8_v8_ver = verify_hex8_elasticity(h8_prob, u8_h8);

    const double h8_speedup = h8_v0.elapsed_ms / std::max(h8_v8.elapsed_ms, 1e-6);
    int free_dofs = 0;
    for (std::uint8_t fx : h8_prob.fixed_dof) {
        if (fx == 0) ++free_dofs;
    }

    std::cout << "  Mesh: " << h8_nx << "x" << h8_ny << "x" << h8_nz
              << " Hex8 (" << h8_prob.nelem() << " elems, " << h8_prob.ndof()
              << " total DOFs, " << free_dofs << " free DOFs)\n";
    std::cout << "  v0 Scalar EBE CG:     " << std::fixed << std::setprecision(2) << h8_v0.elapsed_ms
              << " ms (" << h8_v0.iterations << " iters) | ||r||=" << fmt_sci(h8_v0_ver.residual_inf)
              << " | Oracle: " << (h8_v0_ver.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  v8 AVX2+OMP 3x3-PCG:  " << std::fixed << std::setprecision(2) << h8_v8.elapsed_ms
              << " ms (" << h8_v8.iterations << " iters) | ||r||=" << fmt_sci(h8_v8_ver.residual_inf)
              << " | Speedup=" << std::setprecision(1) << h8_speedup << "x"
              << " | Oracle: " << (h8_v8_ver.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Physics: Compliance=" << std::scientific << std::setprecision(5) << h8_v8_ver.compliance
              << " J | Max Disp=" << std::fixed << std::setprecision(4) << (h8_v8_ver.max_disp_m * 1e6)
              << " um | Max von Mises=" << std::setprecision(4) << (h8_v8_ver.max_von_mises_pa * 1e-6)
              << " MPa | Fixed BC err=" << fmt_sci(h8_v8_ver.max_fixed_bc_err) << "\n";

    if (!h8_v0_ver.passed || !h8_v8_ver.passed) {
        std::cerr << "[ERROR] Frozen v3 3D Hex8 elasticity oracle REJECTED!\n";
        all_ok = false;
    }
    if (!smoke_mode && h8_speedup < 5.0) {
        std::cerr << "[ERROR] v8 3D Hex8 speedup < 5x (" << h8_speedup << "x)\n";
        all_ok = false;
    }

    // ------------------------------------------------------------------------
    // Part 3: v9 2D RF/Photonic Waveguide Helmholtz (65x65 & 129x129, k=12.0)
    // ------------------------------------------------------------------------
    std::cout << "\n[3/3] v9 2D RF/Photonic Waveguide Helmholtz (k=12.0, Scalar vs Shifted-Laplacian MG-BiCGSTAB)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const std::vector<int> helm_grids = smoke_mode ? std::vector<int>{17} : std::vector<int>{65, 129};
    const double helm_k = 12.0;
    std::vector<HelmRow> helm_rows;

    std::cout << std::left << std::setw(10) << "Grid"
              << std::setw(10) << "Nodes"
              << std::setw(14) << "v0 BiCG (ms)"
              << std::setw(14) << "v9 SLMG (ms)"
              << std::setw(10) << "v9 / v0"
              << std::setw(12) << "v9 ||r||"
              << std::setw(12) << "BC err"
              << "Outlet Pwr\n";

    for (int n : helm_grids) {
        const auto prob = make_rf_waveguide_helmholtz(n, n, helm_k);
        HelmRow row{};
        row.n = n;
        row.k = helm_k;

        std::vector<double> Er0, Ei0;
        row.v0 = solve_v0_helmholtz_scalar_bicgstab(prob, Er0, Ei0, 5e-13, 20000);
        row.v0_ver = verify_helmholtz_2d(prob, Er0, Ei0);

        std::vector<double> Er9, Ei9;
        row.v9 = solve_v9_helmholtz_shifted_laplacian_bicgstab(prob, Er9, Ei9, 5e-13, 400, 0.5);
        row.v9_ver = verify_helmholtz_2d(prob, Er9, Ei9);

        row.speedup = row.v0.elapsed_ms / std::max(row.v9.elapsed_ms, 1e-6);
        row.E_re = std::move(Er9);
        row.E_im = std::move(Ei9);

        std::cout << std::left << std::setw(10) << (std::to_string(n) + "x" + std::to_string(n))
                  << std::setw(10) << (n * n)
                  << std::fixed << std::setprecision(2)
                  << std::setw(14) << row.v0.elapsed_ms
                  << std::setw(14) << row.v9.elapsed_ms
                  << std::setw(10) << (std::to_string(static_cast<int>(std::round(row.speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v9_ver.residual_inf)
                  << std::setw(12) << fmt_sci(row.v9_ver.bc_err_inf)
                  << std::setprecision(4) << row.v9_ver.outlet_power << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v9_ver.passed) {
            std::cerr << "[ERROR] Frozen v3 Helmholtz oracle REJECTED " << n << "x" << n << "!\n";
            all_ok = false;
        }
        helm_rows.push_back(std::move(row));
    }

    // ------------------------------------------------------------------------
    // Export results/cae_v3_results.json in full benchmark mode
    // ------------------------------------------------------------------------
    if (!smoke_mode && all_ok) {
        std::ofstream out("results/cae_v3_results.json");
        if (!out) {
            std::cerr << "[ERROR] Failed to open results/cae_v3_results.json\n";
            return 1;
        }

        // Compute centerline deflection curve along x for 3D cantilever bracket
        std::vector<double> beam_x_mm, beam_uy_um;
        const int mid_y = h8_prob.nny() / 2;
        const int mid_z = h8_prob.nnz() / 2;
        for (int ix = 0; ix < h8_prob.nnx(); ++ix) {
            beam_x_mm.push_back(static_cast<double>(ix) * h8_prob.hx() * 1e3);
            const int nid = h8_prob.node_id(ix, mid_y, mid_z);
            beam_uy_um.push_back(u8_h8[static_cast<std::size_t>(3 * nid + 1)] * 1e6);
        }

        // Compute Helmholtz |E| map from finest grid
        const auto& hf = helm_rows.back();
        std::vector<double> helm_mag(hf.E_re.size(), 0.0);
        for (std::size_t i = 0; i < hf.E_re.size(); ++i) {
            helm_mag[i] = std::hypot(hf.E_re[i], hf.E_im[i]);
        }

        out << "{\n";
        out << "  \"version\": \"3.0.0\",\n";
        out << "  \"measured_on_silicon\": true,\n";
        out << "  \"gpu_measured\": false,\n";
        out << "  \"hardware\": {\n";
        out << "    \"arch\": \"x86_64\",\n";
        out << "    \"isa\": \"AVX2+FMA\",\n";
        out << "    \"omp_threads\": " << omp_threads << ",\n";
        out << "    \"compiler\": \"g++ 13.3.0 -O3 -march=native -fopenmp\"\n";
        out << "  },\n";

        // 1. CHT benchmarks + sweep + temperature map
        out << "  \"cht_coldplate\": {\n";
        out << "    \"q_in_watts\": 1000.0,\n";
        out << "    \"T_in_C\": 25.0,\n";
        out << "    \"benchmarks\": [\n";
        for (std::size_t idx = 0; idx < cht_rows.size(); ++idx) {
            const auto& r = cht_rows[idx];
            out << "      {\n";
            out << "        \"grid\": \"" << r.n << "x" << r.n << "\",\n";
            out << "        \"cells\": " << (r.n * r.n) << ",\n";
            out << "        \"T_max_C\": " << std::fixed << std::setprecision(4) << r.v7_ver.T_max << ",\n";
            out << "        \"T_out_bulk_C\": " << std::setprecision(4) << r.v7_ver.T_out_bulk << ",\n";
            out << "        \"v0_scalar_gs\": {\"ms\": " << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"iters\": " << r.v0.iterations
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v0_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v0_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "        \"v7_avx2_bicgstab\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v7.elapsed_ms
                << ", \"iters\": " << r.v7.iterations
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v7_ver.residual_inf
                << ", \"energy_balance_rel_err\": " << r.v7_ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (r.v7_ver.passed ? "true" : "false") << "}\n";
            out << "      }" << (idx + 1 < cht_rows.size() ? "," : "") << "\n";
        }
        out << "    ],\n";
        out << "    \"velocity_sweep\": [\n";
        for (std::size_t idx = 0; idx < sweep_rows.size(); ++idx) {
            const auto& sw = sweep_rows[idx];
            out << "      {\"u_mean_ms\": " << std::fixed << std::setprecision(2) << sw.u_mean
                << ", \"T_max_C\": " << std::setprecision(4) << sw.ver.T_max
                << ", \"T_out_bulk_C\": " << std::setprecision(4) << sw.ver.T_out_bulk
                << ", \"elapsed_ms\": " << std::setprecision(3) << sw.elapsed_ms
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << sw.ver.residual_inf
                << ", \"energy_balance_rel_err\": " << sw.ver.energy_balance_rel_err
                << ", \"oracle_pass\": " << (sw.ver.passed ? "true" : "false") << "}"
                << (idx + 1 < sweep_rows.size() ? "," : "") << "\n";
        }
        out << "    ],\n";
        const auto& cf = cht_rows.back();
        out << "    \"T_map_C\": ";
        write_json_2d(out, cf.T_final, cf.n, cf.n, 4, 4, 2);
        out << "\n  },\n";

        // 2. 3D Hex8 Linear Elasticity
        out << "  \"elasticity_3d_hex8\": {\n";
        out << "    \"mesh\": \"" << h8_nx << "x" << h8_ny << "x" << h8_nz << "\",\n";
        out << "    \"elements\": " << h8_prob.nelem() << ",\n";
        out << "    \"total_dofs\": " << h8_prob.ndof() << ",\n";
        out << "    \"free_dofs\": " << free_dofs << ",\n";
        out << "    \"E_GPa\": 70.0,\n";
        out << "    \"nu\": 0.33,\n";
        out << "    \"load_N\": -100.0,\n";
        out << "    \"compliance_J\": " << std::scientific << std::setprecision(6) << h8_v8_ver.compliance << ",\n";
        out << "    \"max_disp_um\": " << std::fixed << std::setprecision(4) << (h8_v8_ver.max_disp_m * 1e6) << ",\n";
        out << "    \"max_von_mises_MPa\": " << std::setprecision(4) << (h8_v8_ver.max_von_mises_pa * 1e-6) << ",\n";
        out << "    \"v0_scalar_cg\": {\"ms\": " << std::setprecision(3) << h8_v0.elapsed_ms
            << ", \"iters\": " << h8_v0.iterations
            << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << h8_v0_ver.residual_inf
            << ", \"max_fixed_bc_err\": " << h8_v0_ver.max_fixed_bc_err
            << ", \"oracle_pass\": " << (h8_v0_ver.passed ? "true" : "false") << "},\n";
        out << "    \"v8_avx2_pcg\": {\"ms\": " << std::fixed << std::setprecision(3) << h8_v8.elapsed_ms
            << ", \"iters\": " << h8_v8.iterations
            << ", \"speedup_vs_v0\": " << std::setprecision(2) << h8_speedup
            << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << h8_v8_ver.residual_inf
            << ", \"max_fixed_bc_err\": " << h8_v8_ver.max_fixed_bc_err
            << ", \"oracle_pass\": " << (h8_v8_ver.passed ? "true" : "false") << "},\n";
        out << "    \"centerline_x_mm\": ";
        write_json_vec(out, beam_x_mm, 2);
        out << ",\n    \"centerline_uy_um\": ";
        write_json_vec(out, beam_uy_um, 4);
        out << "\n  },\n";

        // 3. 2D RF/Photonic Waveguide Helmholtz
        out << "  \"helmholtz_waveguide\": {\n";
        out << "    \"wavenumber_k\": " << std::fixed << std::setprecision(2) << helm_k << ",\n";
        out << "    \"benchmarks\": [\n";
        for (std::size_t idx = 0; idx < helm_rows.size(); ++idx) {
            const auto& r = helm_rows[idx];
            out << "      {\n";
            out << "        \"grid\": \"" << r.n << "x" << r.n << "\",\n";
            out << "        \"nodes\": " << (r.n * r.n) << ",\n";
            out << "        \"max_field_mag\": " << std::fixed << std::setprecision(4) << r.v9_ver.max_field_mag << ",\n";
            out << "        \"outlet_power\": " << std::setprecision(5) << r.v9_ver.outlet_power << ",\n";
            out << "        \"v0_scalar_bicgstab\": {\"ms\": " << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"iters\": " << r.v0.iterations
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v0_ver.residual_inf
                << ", \"bc_err_inf\": " << r.v0_ver.bc_err_inf
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "        \"v9_shifted_laplacian\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v9.elapsed_ms
                << ", \"iters\": " << r.v9.iterations
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup
                << ", \"residual_inf\": " << std::scientific << std::setprecision(6) << r.v9_ver.residual_inf
                << ", \"bc_err_inf\": " << r.v9_ver.bc_err_inf
                << ", \"oracle_pass\": " << (r.v9_ver.passed ? "true" : "false") << "}\n";
            out << "      }" << (idx + 1 < helm_rows.size() ? "," : "") << "\n";
        }
        out << "    ],\n";
        out << "    \"E_re_map\": ";
        write_json_2d(out, hf.E_re, hf.n, hf.n, 4, 4, 4);
        out << ",\n    \"E_mag_map\": ";
        write_json_2d(out, helm_mag, hf.n, hf.n, 4, 4, 4);
        out << "\n  }\n";
        out << "}\n";
        out.close();
        std::cout << "\nWrote verified v3 silicon results to results/cae_v3_results.json\n";
    }

    std::cout << "\nOVERALL v3 GATE STATUS: " << (all_ok ? "ALL PASSED" : "FAILED") << "\n";
    return all_ok ? 0 : 1;
}
