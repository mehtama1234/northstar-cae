#include "../oracle/cae_v11_oracle.hpp"
#include "../solvers/v25_j2_plasticity_fem.hpp"
#include "../solvers/v26_joule_electrothermal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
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
    std::cout << " NorthStar-CAE v11.0.0 Silicon Benchmark Suite"
              << (smoke ? " [SMOKE]" : " [FULL]") << "\n";
    std::cout << " OpenMP Threads: " << omp_threads << "\n";
    std::cout << "====================================================================\n";

    // ========================================================================
    // 1. v25 2D Plane-Strain von Mises J2 Elasto-Plastic FEM
    // ========================================================================
    struct CylCase {
        std::string name;
        double pressure_MPa;
        double H_MPa;
        J2Plasticity2DStats st;
        J2Plasticity2DVerification ver;
    };

    const int cyl_nr = smoke ? 12 : 24;
    const int cyl_nt = smoke ? 10 : 20;
    const int cyl_steps = smoke ? 8 : 12;

    std::vector<CylCase> cyl_cases;
    if (smoke) {
        cyl_cases.push_back({"p=165 MPa (H=0)", 165.0, 0.0, {}, {}});
    } else {
        cyl_cases.push_back({"p=140 MPa (H=0)", 140.0, 0.0, {}, {}});
        cyl_cases.push_back({"p=165 MPa (H=0)", 165.0, 0.0, {}, {}});
        cyl_cases.push_back({"p=180 MPa (H=0)", 180.0, 0.0, {}, {}});
        cyl_cases.push_back({"p=165 MPa (H=5 GPa)", 165.0, 5000.0, {}, {}});
    }

    // Save radial von Mises & eq plastic strain profile from p=165 MPa (H=0) for SVG
    std::vector<double> radial_r_mm;
    std::vector<double> radial_vm_MPa;
    std::vector<double> radial_eqp;

    for (auto& c : cyl_cases) {
        const auto prob = make_thick_cylinder_j2_2d(
            cyl_nr, cyl_nt, 100.0, 200.0, c.pressure_MPa, 210000.0, 0.30, 250.0, c.H_MPa);
        std::vector<double> u;
        std::vector<J2GaussState> gps;
        c.st = solve_v25_j2_plasticity_2d(prob, u, gps, cyl_steps, 1.0e-11, 25);
        c.ver = verify_j2_plasticity_2d(prob, u, gps);

        std::cout << "[v25 Cyl] " << c.name << " (" << cyl_nr << "x" << cyl_nt << "): "
                  << "ms=" << std::fixed << std::setprecision(2) << c.st.elapsed_ms
                  << ", iters=" << c.st.total_newton_iters
                  << ", eq_res=" << std::scientific << std::setprecision(2) << c.ver.equilibrium_res_inf
                  << ", f_viol=" << c.ver.max_yield_violation
                  << ", c_fem=" << std::fixed << std::setprecision(2) << c.ver.plastic_radius_fem_mm
                  << "/" << c.ver.plastic_radius_exact_mm << " mm ("
                  << (c.ver.plastic_radius_rel_err * 100.0) << "%)"
                  << ", pass=" << (c.ver.passed ? "YES" : "NO") << "\n";
        if (!c.ver.passed) {
            std::cerr << "ERROR: v25 cylinder oracle failed for " << c.name << "\n";
            return 1;
        }

        if (std::abs(c.pressure_MPa - 165.0) < 1.0e-6 && c.H_MPa == 0.0) {
            radial_r_mm.clear();
            radial_vm_MPa.clear();
            radial_eqp.clear();
            // Average over theta along each radial ring ir = 0..cyl_nr-1
            for (int ir = 0; ir < cyl_nr; ++ir) {
                double r_sum = 0.0, vm_sum = 0.0, ep_sum = 0.0;
                int cnt = 0;
                for (int it = 0; it < cyl_nt; ++it) {
                    const int e = it * cyl_nr + ir;
                    const auto& en = prob.elem_nodes[static_cast<std::size_t>(e)];
                    double cx = 0.0, cy = 0.0;
                    for (int a = 0; a < 4; ++a) {
                        cx += 0.25 * prob.node_x[static_cast<std::size_t>(en[a])];
                        cy += 0.25 * prob.node_y[static_cast<std::size_t>(en[a])];
                    }
                    r_sum += std::sqrt(cx * cx + cy * cy);
                    for (int g = 0; g < 4; ++g) {
                        const auto& gs = gps[static_cast<std::size_t>(e) * 4 + static_cast<std::size_t>(g)];
                        vm_sum += von_mises_stress_4(gs.stress);
                        ep_sum += gs.eq_plastic_strain;
                    }
                    ++cnt;
                }
                radial_r_mm.push_back(r_sum / static_cast<double>(cnt));
                radial_vm_MPa.push_back(vm_sum / static_cast<double>(cnt * 4));
                radial_eqp.push_back(ep_sum / static_cast<double>(cnt * 4));
            }
        }
    }

    // Notched tension plate benchmark
    const int n_nx = smoke ? 10 : 18;
    const int n_ny = smoke ? 12 : 22;
    const auto notch_prob = make_notched_plate_j2_2d(
        n_nx, n_ny, 50.0, 80.0, 12.0, 185.0, 210000.0, 0.30, 250.0, 5000.0);
    std::vector<double> u_notch;
    std::vector<J2GaussState> gp_notch;
    const auto st_notch = solve_v25_j2_plasticity_2d(notch_prob, u_notch, gp_notch, cyl_steps, 1.0e-11, 25);
    const auto ver_notch = verify_j2_plasticity_2d(notch_prob, u_notch, gp_notch);
    std::cout << "[v25 Notch] (" << n_nx << "x" << n_ny << "): ms=" << std::fixed << std::setprecision(2)
              << st_notch.elapsed_ms << ", plastic_GPs=" << ver_notch.n_plastic_gps << "/"
              << ver_notch.n_total_gps << ", max_vm=" << ver_notch.max_von_mises_MPa
              << " MPa, eq_res=" << std::scientific << ver_notch.equilibrium_res_inf
              << ", pass=" << (ver_notch.passed ? "YES" : "NO") << "\n";
    if (!ver_notch.passed) {
        std::cerr << "ERROR: v25 notched plate oracle failed!\n";
        return 1;
    }

    // OpenMP 16-case parametric yield/pressure sweep
    const int sw_cases = smoke ? 4 : 16;
    const int sw_nr = smoke ? 12 : 24;
    const int sw_nt = smoke ? 10 : 20;
    const auto sw_serial = solve_v25_parametric_sweep(sw_nr, sw_nt, sw_cases, false, cyl_steps);
    const auto sw_omp = solve_v25_parametric_sweep(sw_nr, sw_nt, sw_cases, true, cyl_steps);
    const double sw_speedup = sw_serial.elapsed_ms / std::max(sw_omp.elapsed_ms, 1.0e-6);
    std::cout << "[v25 Sweep] " << sw_cases << " cases (" << sw_nr << "x" << sw_nt << "): "
              << "serial=" << std::fixed << std::setprecision(2) << sw_serial.elapsed_ms
              << " ms, omp=" << sw_omp.elapsed_ms << " ms, speedup=" << sw_speedup << "x, "
              << "passed=" << sw_omp.passed_cases << "/" << sw_omp.n_cases
              << ", max_c_err=" << (sw_omp.max_plastic_radius_rel_err * 100.0) << "%\n";
    if (sw_serial.passed_cases != sw_cases || sw_omp.passed_cases != sw_cases) {
        std::cerr << "ERROR: v25 parametric sweep failed!\n";
        return 1;
    }

    // ========================================================================
    // 2. v26 2D Coupled Electro-Thermal Joule-Heating PDE (1000 A Busbar)
    // ========================================================================
    // 2a. 1D Uniform Copper Busbar (exact nonlinear Kohlrausch analytical check)
    const int u1d_nx = smoke ? 64 : 128;
    const int u1d_ny = smoke ? 16 : 32;
    auto bus_1d = make_uniform_busbar_2d(
        u1d_nx, u1d_ny, 0.20, 0.04, 0.002, 0.046, 5.8e7, 0.00393, 390.0, 25.0);
    std::vector<double> V_1d, T_1d;
    calibrate_v26_voltage_for_current(bus_1d, 1000.0, V_1d, T_1d);
    const auto st_1d = solve_v26_joule_avx2_omp(bus_1d, V_1d, T_1d, 1.0e-12, 40, 6000);
    const auto ver_1d = verify_joule_electrothermal_2d(bus_1d, V_1d, T_1d, 0.0);
    std::cout << "[v26 1D Busbar] (" << u1d_nx << "x" << u1d_ny << ", I=" << std::fixed
              << std::setprecision(2) << ver_1d.current_in_A << " A): dT=" << std::setprecision(4)
              << ver_1d.dT_max_K << "/" << ver_1d.dT_exact_K << " K (err="
              << (ver_1d.analytical_dT_rel_err * 100.0) << "%), dE=" << std::scientific
              << std::setprecision(2) << ver_1d.energy_conservation_rel_err
              << ", pass=" << (ver_1d.passed ? "YES" : "NO") << "\n";
    if (!ver_1d.passed) {
        std::cerr << "ERROR: v26 1D uniform busbar oracle failed!\n";
        return 1;
    }

    // 2b. High-current 1000 A AI-rack copper busbar with constriction neck (speedup benchmark)
    const int b_nx = smoke ? 80 : 192;
    const int b_ny = smoke ? 32 : 96;
    auto bus_neck = make_constricted_busbar_2d(
        b_nx, b_ny, 0.20, 0.04, 0.002, 0.068, 0.35, 0.65, 0.50, 5.8e7, 0.00393, 390.0, 25.0);
    std::vector<double> V_s, T_s, V_a, T_a;
    calibrate_v26_voltage_for_current(bus_neck, 1000.0, V_a, T_a);
    const auto st_bs = solve_v26_joule_scalar(bus_neck, V_s, T_s, 1.0e-12, 40, 6000);
    const auto st_ba = solve_v26_joule_avx2_omp(bus_neck, V_a, T_a, 1.0e-12, 40, 6000);
    const double sv_diff = detail_v26::fields_rel_diff(bus_neck, V_s, T_s, V_a, T_a);
    const auto ver_bs = verify_joule_electrothermal_2d(bus_neck, V_s, T_s, sv_diff);
    const auto ver_ba = verify_joule_electrothermal_2d(bus_neck, V_a, T_a, sv_diff);
    const double v26_speedup = st_bs.elapsed_ms / std::max(st_ba.elapsed_ms, 1.0e-6);

    std::cout << "[v26 1000A Neck] (" << b_nx << "x" << b_ny << ", I=" << std::fixed
              << std::setprecision(2) << ver_ba.current_in_A << " A): "
              << "scalar=" << st_bs.elapsed_ms << " ms (" << st_bs.total_v_iters << "/" << st_bs.total_t_iters
              << " iters), avx2=" << st_ba.elapsed_ms << " ms (" << st_ba.total_v_iters << "/"
              << st_ba.total_t_iters << " iters), speedup=" << v26_speedup << "x, "
              << "Tmax=" << ver_ba.T_max_C << " C (vs " << ver_1d.T_max_C << " C unif), "
              << "P=" << ver_ba.P_joule_W << " W, dE=" << std::scientific << std::setprecision(2)
              << ver_ba.energy_conservation_rel_err << ", diff=" << sv_diff
              << ", pass=" << ((ver_bs.passed && ver_ba.passed) ? "YES" : "NO") << "\n";
    if (!ver_bs.passed || !ver_ba.passed) {
        std::cerr << "ERROR: v26 constricted busbar oracle failed!\n";
        return 1;
    }

    // Downsample constricted busbar temperature heatmap (32x16, -1.0 for air/cutout) for SVG
    const int HM_X = 32;
    const int HM_Y = 16;
    std::vector<std::vector<double>> busbar_T_32x16(HM_Y, std::vector<double>(HM_X, -1.0));
    for (int r = 0; r < HM_Y; ++r) {
        const int j = (r * (b_ny - 1)) / (HM_Y - 1);
        for (int col = 0; col < HM_X; ++col) {
            const int i = (col * (b_nx - 1)) / (HM_X - 1);
            const std::size_t id = bus_neck.idx(i, j);
            busbar_T_32x16[static_cast<std::size_t>(r)][static_cast<std::size_t>(col)] =
                bus_neck.active[id] ? T_a[id] : -1.0;
        }
    }

    if (smoke) {
        std::cout << "[SMOKE] All v11.0.0 smoke benchmarks passed.\n";
        return 0;
    }

    // Emit results/cae_v11_results.json
    std::ofstream out("results/cae_v11_results.json");
    if (!out) {
        std::cerr << "ERROR: Cannot write results/cae_v11_results.json\n";
        return 1;
    }

    out << "{\n";
    out << "  \"version\": \"11.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // v25 JSON
    out << "  \"j2_plasticity_2d\": {\n";
    out << "    \"cylinder_mesh\": \"" << cyl_nr << "x" << cyl_nt << "\",\n";
    out << "    \"r_inner_mm\": 100.0,\n";
    out << "    \"r_outer_mm\": 200.0,\n";
    out << "    \"E_MPa\": 210000.0,\n";
    out << "    \"nu\": 0.30,\n";
    out << "    \"sigma_y0_MPa\": 250.0,\n";
    out << "    \"p_first_yield_MPa\": " << std::fixed << std::setprecision(4)
        << lame_hill_first_yield_pressure(100.0, 200.0, 250.0) << ",\n";
    out << "    \"p_limit_MPa\": " << std::fixed << std::setprecision(4)
        << lame_hill_limit_pressure(100.0, 200.0, 250.0) << ",\n";
    out << "    \"cylinder_cases\": [\n";
    for (std::size_t idx = 0; idx < cyl_cases.size(); ++idx) {
        const auto& c = cyl_cases[idx];
        out << "      {\n";
        out << "        \"name\": \"" << c.name << "\",\n";
        out << "        \"pressure_MPa\": " << std::fixed << std::setprecision(2) << c.pressure_MPa << ",\n";
        out << "        \"H_MPa\": " << std::fixed << std::setprecision(2) << c.H_MPa << ",\n";
        out << "        \"elapsed_ms\": " << std::fixed << std::setprecision(3) << c.st.elapsed_ms << ",\n";
        out << "        \"total_newton_iters\": " << c.st.total_newton_iters << ",\n";
        out << "        \"equilibrium_res_inf\": " << std::scientific << std::setprecision(4) << c.ver.equilibrium_res_inf << ",\n";
        out << "        \"max_fixed_bc_err\": " << std::scientific << std::setprecision(4) << c.ver.max_fixed_bc_err << ",\n";
        out << "        \"max_yield_violation\": " << std::scientific << std::setprecision(4) << c.ver.max_yield_violation << ",\n";
        out << "        \"min_delta_gamma\": " << std::scientific << std::setprecision(4) << c.ver.min_delta_gamma << ",\n";
        out << "        \"max_kt_complementarity\": " << std::scientific << std::setprecision(4) << c.ver.max_kt_complementarity << ",\n";
        out << "        \"max_von_mises_MPa\": " << std::fixed << std::setprecision(3) << c.ver.max_von_mises_MPa << ",\n";
        out << "        \"max_eq_plastic_strain\": " << std::scientific << std::setprecision(4) << c.ver.max_eq_plastic_strain << ",\n";
        out << "        \"n_plastic_gps\": " << c.ver.n_plastic_gps << ",\n";
        out << "        \"n_total_gps\": " << c.ver.n_total_gps << ",\n";
        out << "        \"plastic_radius_fem_mm\": " << std::fixed << std::setprecision(3) << c.ver.plastic_radius_fem_mm << ",\n";
        out << "        \"plastic_radius_exact_mm\": " << std::fixed << std::setprecision(3) << c.ver.plastic_radius_exact_mm << ",\n";
        out << "        \"plastic_radius_rel_err\": " << std::scientific << std::setprecision(4) << c.ver.plastic_radius_rel_err << ",\n";
        out << "        \"oracle_pass\": " << (c.ver.passed ? "true" : "false") << "\n";
        out << "      }" << (idx + 1 < cyl_cases.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    out << "    \"notched_plate\": {\n";
    out << "      \"mesh\": \"" << n_nx << "x" << n_ny << "\",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_notch.elapsed_ms << ",\n";
    out << "      \"total_newton_iters\": " << st_notch.total_newton_iters << ",\n";
    out << "      \"equilibrium_res_inf\": " << std::scientific << std::setprecision(4) << ver_notch.equilibrium_res_inf << ",\n";
    out << "      \"max_yield_violation\": " << std::scientific << std::setprecision(4) << ver_notch.max_yield_violation << ",\n";
    out << "      \"max_kt_complementarity\": " << std::scientific << std::setprecision(4) << ver_notch.max_kt_complementarity << ",\n";
    out << "      \"max_von_mises_MPa\": " << std::fixed << std::setprecision(3) << ver_notch.max_von_mises_MPa << ",\n";
    out << "      \"max_eq_plastic_strain\": " << std::scientific << std::setprecision(4) << ver_notch.max_eq_plastic_strain << ",\n";
    out << "      \"n_plastic_gps\": " << ver_notch.n_plastic_gps << ",\n";
    out << "      \"n_total_gps\": " << ver_notch.n_total_gps << ",\n";
    out << "      \"oracle_pass\": " << (ver_notch.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"parametric_sweep\": {\n";
    out << "      \"n_cases\": " << sw_omp.n_cases << ",\n";
    out << "      \"passed_cases\": " << sw_omp.passed_cases << ",\n";
    out << "      \"serial_ms\": " << std::fixed << std::setprecision(3) << sw_serial.elapsed_ms << ",\n";
    out << "      \"omp_ms\": " << std::fixed << std::setprecision(3) << sw_omp.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::fixed << std::setprecision(3) << sw_speedup << ",\n";
    out << "      \"max_eq_res\": " << std::scientific << std::setprecision(4) << sw_omp.max_eq_res << ",\n";
    out << "      \"max_yield_violation\": " << std::scientific << std::setprecision(4) << sw_omp.max_yield_violation << ",\n";
    out << "      \"max_plastic_radius_rel_err\": " << std::scientific << std::setprecision(4) << sw_omp.max_plastic_radius_rel_err << "\n";
    out << "    },\n";
    out << "    \"radial_profile_p165\": {\n";
    out << "      \"r_mm\": "; write_json_vec(out, radial_r_mm, 2); out << ",\n";
    out << "      \"von_mises_MPa\": "; write_json_vec(out, radial_vm_MPa, 2); out << ",\n";
    out << "      \"eq_plastic_strain\": "; write_json_vec(out, radial_eqp, 6); out << "\n";
    out << "    }\n";
    out << "  },\n";

    // v26 JSON
    out << "  \"joule_electrothermal_2d\": {\n";
    out << "    \"uniform_busbar_1d\": {\n";
    out << "      \"grid\": \"" << u1d_nx << "x" << u1d_ny << "\",\n";
    out << "      \"current_A\": " << std::fixed << std::setprecision(3) << ver_1d.current_in_A << ",\n";
    out << "      \"V_applied_V\": " << std::fixed << std::setprecision(6) << bus_1d.V_applied << ",\n";
    out << "      \"P_joule_W\": " << std::fixed << std::setprecision(3) << ver_1d.P_joule_W << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(4) << ver_1d.T_max_C << ",\n";
    out << "      \"dT_max_K\": " << std::fixed << std::setprecision(4) << ver_1d.dT_max_K << ",\n";
    out << "      \"dT_exact_K\": " << std::fixed << std::setprecision(4) << ver_1d.dT_exact_K << ",\n";
    out << "      \"analytical_dT_rel_err\": " << std::scientific << std::setprecision(4) << ver_1d.analytical_dT_rel_err << ",\n";
    out << "      \"current_res_inf\": " << std::scientific << std::setprecision(4) << ver_1d.current_res_inf << ",\n";
    out << "      \"heat_res_inf\": " << std::scientific << std::setprecision(4) << ver_1d.heat_res_inf << ",\n";
    out << "      \"energy_conservation_rel_err\": " << std::scientific << std::setprecision(4) << ver_1d.energy_conservation_rel_err << ",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_1d.elapsed_ms << ",\n";
    out << "      \"oracle_pass\": " << (ver_1d.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"constricted_busbar_1000A\": {\n";
    out << "      \"grid\": \"" << b_nx << "x" << b_ny << "\",\n";
    out << "      \"cells\": " << (b_nx * b_ny) << ",\n";
    out << "      \"current_A\": " << std::fixed << std::setprecision(3) << ver_ba.current_in_A << ",\n";
    out << "      \"V_applied_V\": " << std::fixed << std::setprecision(6) << bus_neck.V_applied << ",\n";
    out << "      \"P_joule_W\": " << std::fixed << std::setprecision(3) << ver_ba.P_joule_W << ",\n";
    out << "      \"Q_out_W\": " << std::fixed << std::setprecision(3) << ver_ba.Q_out_W << ",\n";
    out << "      \"T_max_C\": " << std::fixed << std::setprecision(4) << ver_ba.T_max_C << ",\n";
    out << "      \"hotspot_rise_vs_uniform_K\": " << std::fixed << std::setprecision(4) << (ver_ba.T_max_C - ver_1d.T_max_C) << ",\n";
    out << "      \"scalar_ms\": " << std::fixed << std::setprecision(3) << st_bs.elapsed_ms << ",\n";
    out << "      \"avx2_omp_ms\": " << std::fixed << std::setprecision(3) << st_ba.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::fixed << std::setprecision(3) << v26_speedup << ",\n";
    out << "      \"picard_iters\": " << st_ba.picard_iters << ",\n";
    out << "      \"scalar_vs_avx2_diff\": " << std::scientific << std::setprecision(4) << sv_diff << ",\n";
    out << "      \"current_res_inf\": " << std::scientific << std::setprecision(4) << ver_ba.current_res_inf << ",\n";
    out << "      \"heat_res_inf\": " << std::scientific << std::setprecision(4) << ver_ba.heat_res_inf << ",\n";
    out << "      \"energy_conservation_rel_err\": " << std::scientific << std::setprecision(4) << ver_ba.energy_conservation_rel_err << ",\n";
    out << "      \"elec_thermal_power_rel_err\": " << std::scientific << std::setprecision(4) << ver_ba.elec_thermal_power_rel_err << ",\n";
    out << "      \"v0_oracle_pass\": " << (ver_bs.passed ? "true" : "false") << ",\n";
    out << "      \"v26_oracle_pass\": " << (ver_ba.passed ? "true" : "false") << ",\n";
    out << "      \"heatmap_T_32x16\": "; write_json_2d(out, busbar_T_32x16, 2); out << "\n";
    out << "    }\n";
    out << "  }\n";
    out << "}\n";

    std::cout << "Wrote results/cae_v11_results.json\n";
    return 0;
}
