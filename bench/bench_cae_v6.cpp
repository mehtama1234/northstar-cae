#include "../oracle/cae_v6_oracle.hpp"
#include "../solvers/v15_airfoil_panel.hpp"
#include "../solvers/v16_acoustic_wave_2d.hpp"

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

void write_json_2d_downsample(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int out_nx,
    int out_ny,
    int prec) {
    out << "[";
    for (int oj = 0; oj < out_ny; ++oj) {
        if (oj > 0) out << ",";
        const int j = (oj * (ny - 1)) / std::max(out_ny - 1, 1);
        out << "[";
        for (int oi = 0; oi < out_nx; ++oi) {
            if (oi > 0) out << ",";
            const int i = (oi * (nx - 1)) / std::max(out_nx - 1, 1);
            out << std::fixed << std::setprecision(prec)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

struct PolarPoint {
    double alpha_deg = 0.0;
    double C_L = 0.0;
    double C_L_thin = 0.0;
    double thickness_factor = 1.0;
    double cp_min = 0.0;
    double vn_residual_inf = 0.0;
    double kutta_err = 0.0;
    double elapsed_ms = 0.0;
    bool oracle_pass = false;
};

struct AirfoilSweepResult {
    std::string name;
    double camber_m = 0.0;
    double camber_p = 0.0;
    double thickness_t = 0.12;
    int n_panels = 120;
    std::vector<PolarPoint> polar;
    double dcl_dalpha_rad = 0.0;
    double dcl_dalpha_deg = 0.0;
    std::vector<double> cp_alpha4_x;
    std::vector<double> cp_alpha4_y;
    std::vector<double> cp_alpha4_val;
};

AirfoilSweepResult run_airfoil_sweep(
    const std::string& name,
    double m,
    double p,
    double t,
    int n_panels,
    const std::vector<double>& alphas,
    bool& all_ok) {
    constexpr double kPi = 3.14159265358979323846;
    AirfoilSweepResult res{};
    res.name = name;
    res.camber_m = m;
    res.camber_p = p;
    res.thickness_t = t;
    res.n_panels = n_panels;

    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    for (double a_deg : alphas) {
        const AirfoilPanelProblem prob = make_naca_airfoil(n_panels, m, p, t, a_deg);
        std::vector<double> gamma, Cp, xc, yc;
        const auto st = solve_v15_airfoil_panel(prob, gamma, Cp, &xc, &yc);
        const auto ver = verify_airfoil_panel(prob, gamma, Cp, st.C_L, 1e-11);

        PolarPoint pt{};
        pt.alpha_deg = a_deg;
        pt.C_L = st.C_L;
        pt.C_L_thin = ver.cl_thin_airfoil;
        pt.thickness_factor = ver.thickness_factor;
        pt.cp_min = ver.cp_min;
        pt.vn_residual_inf = ver.vn_residual_inf;
        pt.kutta_err = ver.kutta_err;
        pt.elapsed_ms = st.elapsed_ms;
        pt.oracle_pass = ver.passed;
        res.polar.push_back(pt);

        const double a_rad = a_deg * (kPi / 180.0);
        sum_x += a_rad;
        sum_y += st.C_L;
        sum_xx += a_rad * a_rad;
        sum_xy += a_rad * st.C_L;

        if (std::abs(a_deg - 4.0) < 1e-9) {
            res.cp_alpha4_x = xc;
            res.cp_alpha4_y = yc;
            res.cp_alpha4_val = Cp;
        }

        if (!ver.passed || ver.vn_residual_inf >= 1e-12 || ver.kutta_err >= 1e-12) {
            std::cerr << "[ERROR] Frozen v6 Airfoil oracle REJECTED " << name
                      << " alpha=" << a_deg << " deg!\n";
            all_ok = false;
        }
    }

    const double k = static_cast<double>(alphas.size());
    const double denom = std::max(k * sum_xx - sum_x * sum_x, 1e-30);
    res.dcl_dalpha_rad = (k * sum_xy - sum_x * sum_y) / denom;
    res.dcl_dalpha_deg = res.dcl_dalpha_rad * (kPi / 180.0);
    return res;
}

struct AcousticRow {
    int nx = 0;
    int ny = 0;
    int steps = 0;
    AcousticSolveStats v0{};
    AcousticVerificationResult v0_ver{};
    AcousticSolveStats v16{};
    AcousticVerificationResult v16_ver{};
    double speedup = 0.0;
    double scalar_vs_avx2_diff = 0.0;
    std::vector<double> p_snapshot;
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
    std::cout << " NorthStar-CAE v6.0.0 — 2D Airfoil Panel & 2D Acoustic NDT Wave Engine\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: v15 2D Airfoil Vortex-Panel Aerodynamics (NACA 0012 & NACA 2412)
    // ------------------------------------------------------------------------
    const int n_panels = smoke_mode ? 60 : 120;
    const std::vector<double> alphas = smoke_mode
        ? std::vector<double>{0.0, 4.0}
        : std::vector<double>{0.0, 2.0, 4.0, 6.0, 8.0};

    std::cout << "[1/2] v15 2D Airfoil Linear-Vortex Panel Solver (N=" << n_panels << " panels)\n";
    std::cout << "------------------------------------------------------------------------\n";

    const AirfoilSweepResult naca0012 = run_airfoil_sweep("NACA 0012", 0.0, 0.0, 0.12, n_panels, alphas, all_ok);
    const AirfoilSweepResult naca2412 = run_airfoil_sweep("NACA 2412", 0.02, 0.40, 0.12, n_panels, alphas, all_ok);

    std::cout << std::left << std::setw(12) << "Airfoil"
              << std::setw(8) << "alpha"
              << std::setw(11) << "C_L"
              << std::setw(11) << "2pi*sin(a)"
              << std::setw(11) << "Cp_min"
              << std::setw(12) << "||v_n||_inf"
              << std::setw(12) << "Kutta Err"
              << "Oracle\n";

    for (const auto* sw : {&naca0012, &naca2412}) {
        for (const auto& pt : sw->polar) {
            std::cout << std::left << std::setw(12) << sw->name
                      << std::fixed << std::setprecision(1) << std::setw(8) << pt.alpha_deg
                      << std::setprecision(5) << std::setw(11) << pt.C_L
                      << std::setw(11) << pt.C_L_thin
                      << std::setprecision(3) << std::setw(11) << pt.cp_min
                      << std::setw(12) << fmt_sci(pt.vn_residual_inf)
                      << std::setw(12) << fmt_sci(pt.kutta_err)
                      << (pt.oracle_pass ? "PASS" : "FAIL") << "\n";
        }
        std::cout << "  -> " << sw->name << " lift slope dC_L/dalpha = "
                  << std::fixed << std::setprecision(4) << sw->dcl_dalpha_rad
                  << " /rad (" << sw->dcl_dalpha_deg << " /deg)\n";
    }

    // ------------------------------------------------------------------------
    // Part 2: v16 2D Acoustic / Ultrasonic NDT Wave Equation (Heterogeneous Inclusion)
    // ------------------------------------------------------------------------
    std::cout << "\n[2/2] v16 2D Acoustic / Ultrasonic NDT Wave Leapfrog (Scalar vs AVX2+FMA+OpenMP)\n";
    std::cout << "------------------------------------------------------------------------\n";

    const std::vector<std::pair<int, int>> ac_cases = smoke_mode
        ? std::vector<std::pair<int, int>>{{64, 80}}
        : std::vector<std::pair<int, int>>{{128, 400}, {256, 400}};

    std::vector<AcousticRow> ac_rows;
    std::cout << std::left << std::setw(12) << "Grid"
              << std::setw(8) << "Steps"
              << std::setw(12) << "v0 (ms)"
              << std::setw(12) << "v16 (ms)"
              << std::setw(10) << "Speedup"
              << std::setw(13) << "Mcells/s"
              << std::setw(12) << "|dE|/E0"
              << std::setw(10) << "BC Err"
              << "Oracle\n";

    for (const auto& [N, steps] : ac_cases) {
        const AcousticWave2DProblem prob = make_ultrasonic_ndt_2d(N, N, steps, 0.50, 1.0, 0.55);
        AcousticRow row{};
        row.nx = N;
        row.ny = N;
        row.steps = steps;

        std::vector<double> p0_v0, p1_v0;
        row.v0 = solve_v0_acoustic_scalar(prob, p0_v0, p1_v0);
        row.v0_ver = verify_acoustic_wave_2d(prob, p0_v0, p1_v0, 1e-11, 1e-13);

        std::vector<double> p0_v16, p1_v16;
        if (!smoke_mode) {
            // Warmup once, then take median of 3 silicon runs to filter OS scheduling jitter
            (void)solve_v16_acoustic_avx2_omp(prob, p0_v16, p1_v16);
            std::vector<double> times(3, 0.0);
            for (int r = 0; r < 3; ++r) {
                row.v16 = solve_v16_acoustic_avx2_omp(prob, p0_v16, p1_v16);
                times[static_cast<std::size_t>(r)] = row.v16.elapsed_ms;
            }
            std::sort(times.begin(), times.end());
            row.v16.elapsed_ms = times[1];
            row.v16.mcells_per_sec =
                (static_cast<double>(N) * static_cast<double>(N) * static_cast<double>(steps)) /
                (std::max(row.v16.elapsed_ms, 1e-9) * 1e3);
        } else {
            row.v16 = solve_v16_acoustic_avx2_omp(prob, p0_v16, p1_v16);
        }
        row.v16_ver = verify_acoustic_wave_2d(prob, p0_v16, p1_v16, 1e-11, 1e-13);

        double max_diff = 0.0;
        for (std::size_t k = 0; k < p1_v0.size(); ++k) {
            max_diff = std::max(max_diff, std::abs(p1_v0[k] - p1_v16[k]));
        }
        row.scalar_vs_avx2_diff = max_diff;
        row.speedup = row.v0.elapsed_ms / std::max(row.v16.elapsed_ms, 1e-6);
        row.p_snapshot = p1_v16;

        std::ostringstream sp_ss;
        sp_ss << std::fixed << std::setprecision(2) << row.speedup << "x";

        std::cout << std::left << std::setw(12) << (std::to_string(N) + "x" + std::to_string(N))
                  << std::setw(8) << steps
                  << std::fixed << std::setprecision(2)
                  << std::setw(12) << row.v0.elapsed_ms
                  << std::setw(12) << row.v16.elapsed_ms
                  << std::setw(10) << sp_ss.str()
                  << std::setprecision(1) << std::setw(13) << row.v16.mcells_per_sec
                  << std::setw(12) << fmt_sci(row.v16_ver.energy_rel_err)
                  << std::setw(10) << fmt_sci(row.v16_ver.dirichlet_bc_err_inf)
                  << (row.v16_ver.passed ? "PASS" : "FAIL") << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v16_ver.passed ||
            row.v16_ver.energy_rel_err >= 1e-12 ||
            row.v16_ver.dirichlet_bc_err_inf != 0.0 ||
            row.scalar_vs_avx2_diff >= 1e-12) {
            std::cerr << "[ERROR] Frozen v6 Acoustic oracle REJECTED " << N << "x" << N << "!\n";
            all_ok = false;
        }
        if (!smoke_mode && N >= 256 && row.speedup < 6.0) {
            std::cerr << "[ERROR] v16 Acoustic 256x256 speedup < 6.0x (" << row.speedup << "x)\n";
            all_ok = false;
        }
        ac_rows.push_back(std::move(row));
    }

    if (!all_ok) {
        return 1;
    }

    if (smoke_mode) {
        std::cout << "\n[SMOKE] All v6 solvers passed frozen v6 oracle checks.\n";
        return 0;
    }

    // ------------------------------------------------------------------------
    // Export results/cae_v6_results.json
    // ------------------------------------------------------------------------
    std::ofstream out("results/cae_v6_results.json");
    out << "{\n";
    out << "  \"version\": \"6.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // Airfoil section
    out << "  \"airfoil_panel\": {\n";
    out << "    \"n_panels\": " << n_panels << ",\n";
    out << "    \"airfoils\": [\n";
    const std::vector<const AirfoilSweepResult*> sweeps = {&naca0012, &naca2412};
    for (std::size_t sidx = 0; sidx < sweeps.size(); ++sidx) {
        const auto& sw = *sweeps[sidx];
        out << "      {\n";
        out << "        \"name\": \"" << sw.name << "\",\n";
        out << "        \"camber_m\": " << std::fixed << std::setprecision(4) << sw.camber_m << ",\n";
        out << "        \"camber_p\": " << sw.camber_p << ",\n";
        out << "        \"thickness_t\": " << sw.thickness_t << ",\n";
        out << "        \"dcl_dalpha_rad\": " << std::setprecision(6) << sw.dcl_dalpha_rad << ",\n";
        out << "        \"dcl_dalpha_deg\": " << sw.dcl_dalpha_deg << ",\n";
        out << "        \"polar\": [\n";
        for (std::size_t i = 0; i < sw.polar.size(); ++i) {
            const auto& pt = sw.polar[i];
            out << "          {\n";
            out << "            \"alpha_deg\": " << std::fixed << std::setprecision(2) << pt.alpha_deg << ",\n";
            out << "            \"C_L\": " << std::setprecision(6) << pt.C_L << ",\n";
            out << "            \"C_L_thin_airfoil\": " << pt.C_L_thin << ",\n";
            out << "            \"thickness_factor\": " << pt.thickness_factor << ",\n";
            out << "            \"cp_min\": " << std::setprecision(4) << pt.cp_min << ",\n";
            out << "            \"vn_residual_inf\": " << std::scientific << std::setprecision(4) << pt.vn_residual_inf << ",\n";
            out << "            \"kutta_err\": " << pt.kutta_err << ",\n";
            out << "            \"elapsed_ms\": " << std::fixed << std::setprecision(4) << pt.elapsed_ms << ",\n";
            out << "            \"oracle_pass\": " << (pt.oracle_pass ? "true" : "false") << "\n";
            out << "          }" << (i + 1 < sw.polar.size() ? "," : "") << "\n";
        }
        out << "        ],\n";
        out << "        \"cp_alpha4\": {\n";
        out << "          \"x_c\": "; write_json_vec(out, sw.cp_alpha4_x, 4); out << ",\n";
        out << "          \"y_c\": "; write_json_vec(out, sw.cp_alpha4_y, 4); out << ",\n";
        out << "          \"Cp\": "; write_json_vec(out, sw.cp_alpha4_val, 4); out << "\n";
        out << "        }\n";
        out << "      }" << (sidx + 1 < sweeps.size() ? "," : "") << "\n";
    }
    out << "    ]\n";
    out << "  },\n";

    // Acoustic wave section
    out << "  \"acoustic_wave_2d\": {\n";
    out << "    \"c_host\": 1.0,\n";
    out << "    \"c_inclusion\": 0.55,\n";
    out << "    \"inclusion_center\": [0.62, 0.50],\n";
    out << "    \"inclusion_radius\": 0.12,\n";
    out << "    \"cfl_ratio\": 0.50,\n";
    out << "    \"benchmarks\": [\n";
    for (std::size_t idx = 0; idx < ac_rows.size(); ++idx) {
        const auto& r = ac_rows[idx];
        out << "      {\n";
        out << "        \"grid\": \"" << r.nx << "x" << r.ny << "\",\n";
        out << "        \"cells\": " << (r.nx * r.ny) << ",\n";
        out << "        \"steps\": " << r.steps << ",\n";
        out << "        \"v0_scalar_leapfrog\": {\n";
        out << "          \"elapsed_ms\": " << std::fixed << std::setprecision(3) << r.v0.elapsed_ms << ",\n";
        out << "          \"mcells_per_sec\": " << std::setprecision(2) << r.v0.mcells_per_sec << ",\n";
        out << "          \"energy_rel_err\": " << std::scientific << std::setprecision(4) << r.v0_ver.energy_rel_err << ",\n";
        out << "          \"dirichlet_bc_err_inf\": " << r.v0_ver.dirichlet_bc_err_inf << ",\n";
        out << "          \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "\n";
        out << "        },\n";
        out << "        \"v16_avx2_omp\": {\n";
        out << "          \"elapsed_ms\": " << std::fixed << std::setprecision(3) << r.v16.elapsed_ms << ",\n";
        out << "          \"mcells_per_sec\": " << std::setprecision(2) << r.v16.mcells_per_sec << ",\n";
        out << "          \"speedup_vs_v0\": " << std::setprecision(3) << r.speedup << ",\n";
        out << "          \"cfl_number\": " << std::setprecision(4) << r.v16_ver.cfl_number << ",\n";
        out << "          \"energy_init\": " << std::scientific << std::setprecision(6) << r.v16_ver.energy_init << ",\n";
        out << "          \"energy_final\": " << r.v16_ver.energy_final << ",\n";
        out << "          \"energy_rel_err\": " << std::setprecision(4) << r.v16_ver.energy_rel_err << ",\n";
        out << "          \"dirichlet_bc_err_inf\": " << r.v16_ver.dirichlet_bc_err_inf << ",\n";
        out << "          \"scalar_vs_avx2_diff\": " << r.scalar_vs_avx2_diff << ",\n";
        out << "          \"oracle_pass\": " << (r.v16_ver.passed ? "true" : "false") << "\n";
        out << "        }\n";
        out << "      }" << (idx + 1 < ac_rows.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    // Save 64x64 wavefield snapshot from 128x128 case for Zero-CDN dashboard
    const auto& r0 = ac_rows.front();
    out << "    \"wavefield_snapshot_64x64\": ";
    write_json_2d_downsample(out, r0.p_snapshot, r0.nx, r0.ny, 64, 64, 4);
    out << "\n";
    out << "  }\n";
    out << "}\n";
    out.close();

    std::cout << "\n[OK] Wrote verified silicon telemetry to results/cae_v6_results.json\n";
    return 0;
}
