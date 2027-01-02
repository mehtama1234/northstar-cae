#include "../oracle/cae_v9_oracle.hpp"
#include "../solvers/v21_3d_magnetostatics.hpp"
#include "../solvers/v22_fracture_j_integral.hpp"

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
    std::cout << " NorthStar-CAE v9.0.0 Silicon Benchmark Suite"
              << (smoke ? " [SMOKE]" : " [FULL]") << "\n";
    std::cout << " OpenMP Threads: " << omp_threads << "\n";
    std::cout << "====================================================================\n";

    // ========================================================================
    // 1. v21 3D Magnetostatic Busbar & Coil Solver (25x25x25 = 15,625 cells)
    // ========================================================================
    const int nx = smoke ? 13 : 25;
    const int ny = smoke ? 13 : 25;
    const int nz = smoke ? 13 : 25;
    const Magnetostatics3DProblem mag_prob = make_busbar_loop_3d(nx, ny, nz, 1000.0, 0.24);

    // Warm up OpenMP thread pool
    std::vector<double> Ax_v21, Ay_v21, Az_v21, Bx_v21, By_v21, Bz_v21;
    (void)solve_v21_mag3d_avx2_rbsor(mag_prob, Ax_v21, Ay_v21, Az_v21, Bx_v21, By_v21, Bz_v21, 1e-11, 10000);

    // Measure v0 scalar Gauss-Seidel baseline vs v21 AVX2+OMP Red-Black SOR
    std::vector<double> Ax_v0, Ay_v0, Az_v0, Bx_v0, By_v0, Bz_v0;
    const auto st_mag_v0 = solve_v0_mag3d_scalar_gs(
        mag_prob, Ax_v0, Ay_v0, Az_v0, Bx_v0, By_v0, Bz_v0, 1e-11, 50000);
    const auto ver_mag_v0 = verify_magnetostatics_3d(
        mag_prob, Ax_v0, Ay_v0, Az_v0, Bx_v0, By_v0, Bz_v0);

    const auto st_mag_v21 = solve_v21_mag3d_avx2_rbsor(
        mag_prob, Ax_v21, Ay_v21, Az_v21, Bx_v21, By_v21, Bz_v21, 1e-11, 10000);
    const auto ver_mag_v21 = verify_magnetostatics_3d(
        mag_prob, Ax_v21, Ay_v21, Az_v21, Bx_v21, By_v21, Bz_v21);

    const double mag_speedup = st_mag_v0.elapsed_ms / std::max(st_mag_v21.elapsed_ms, 1e-6);

    // Analytical coaxial cable inductance & field verification
    const double coax_ri = 0.005;
    const double coax_ro = 0.025;
    const double coax_L_exact = exact_coaxial_inductance_per_m(coax_ri, coax_ro);
    const auto coax_ver = verify_coaxial_analytical(coax_ri, coax_ro, 1000.0, coax_L_exact, 1e-10);

    std::cout << "\n[v21] 3D Magnetostatics (" << nx << "x" << ny << "x" << nz
              << " = " << (nx * ny * nz) << " cells, I = 1,000 A DC Busbar Loop):\n";
    std::cout << "  v0  Scalar GS      : " << std::fixed << std::setprecision(2)
              << st_mag_v0.elapsed_ms << " ms (" << st_mag_v0.iterations << " iters) | res="
              << fmt_sci(ver_mag_v0.poisson_rel_res_inf)
              << " | divB=" << fmt_sci(ver_mag_v0.div_B_rel_inf)
              << " | dU=" << fmt_sci(ver_mag_v0.energy_rel_err)
              << " | oracle=" << (ver_mag_v0.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  v21 AVX2+OMP RBSOR : " << std::fixed << std::setprecision(2)
              << st_mag_v21.elapsed_ms << " ms (" << st_mag_v21.iterations << " iters) | res="
              << fmt_sci(ver_mag_v21.poisson_rel_res_inf)
              << " | divB=" << fmt_sci(ver_mag_v21.div_B_rel_inf)
              << " | dU=" << fmt_sci(ver_mag_v21.energy_rel_err)
              << " | speedup=" << std::setprecision(2) << mag_speedup << "x"
              << " | oracle=" << (ver_mag_v21.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Busbar Inductance  : L = " << std::fixed << std::setprecision(2)
              << (ver_mag_v21.inductance_H * 1e9) << " nH | U_B = "
              << std::setprecision(4) << ver_mag_v21.energy_B << " J | Bz_center = "
              << std::setprecision(3) << (ver_mag_v21.Bz_center_T * 1e3)
              << " mT (free-space Biot-Savart: "
              << (ver_mag_v21.Bz_biot_savart_T * 1e3) << " mT)\n";
    std::cout << "  Coaxial Analytical : L' = " << std::setprecision(2)
              << (coax_ver.L_per_m_exact * 1e9) << " nH/m | rel_err="
              << fmt_sci(coax_ver.L_rel_err) << " | oracle="
              << (coax_ver.passed ? "PASS" : "FAIL") << "\n";

    // Extract mid-plane Bz(x, y, z_mid) in mT for dashboard visualization
    std::vector<std::vector<double>> Bz_slice_mT(
        static_cast<std::size_t>(ny - 1),
        std::vector<double>(static_cast<std::size_t>(nx - 1), 0.0));
    for (int j = 0; j < ny - 1; ++j) {
        for (int i = 0; i < nx - 1; ++i) {
            Bz_slice_mT[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                Bz_v21[mag_prob.idx(i, j, mag_prob.loop_k)] * 1.0e3;
        }
    }

    // ========================================================================
    // 2. v22 2D LEFM Crack-Tip K_I, Domain J-Integral & Paris Fatigue Life
    // ========================================================================
    const int fnx = smoke ? 30 : 50;
    const int fny = smoke ? 36 : 60;
    const std::array<double, 3> canonical_a = {0.20, 0.30, 0.40};
    std::array<Fracture2DStats, 3> canon_stats;
    std::array<Fracture2DVerification, 3> canon_vers;

    std::cout << "\n[v22] 2D LEFM SENT Fracture Mechanics (" << fnx << "x" << fny
              << " Q4 FEM, 4340 Steel, sigma_0=25 MPa, K_IC=60 MPa*sqrt(m)):\n";
    for (int k = 0; k < 3; ++k) {
        const auto fprob = make_sent_fracture_2d(
            canonical_a[static_cast<std::size_t>(k)], fnx, fny);
        std::vector<double> u;
        canon_stats[static_cast<std::size_t>(k)] = solve_v22_fracture_2d(fprob, u);
        canon_vers[static_cast<std::size_t>(k)] = verify_fracture_2d(
            fprob, u,
            canon_stats[static_cast<std::size_t>(k)].J_rings,
            canon_stats[static_cast<std::size_t>(k)].KI_MPa_sqrt_m,
            canon_stats[static_cast<std::size_t>(k)].paris_cycles);
        const auto& st = canon_stats[static_cast<std::size_t>(k)];
        const auto& vr = canon_vers[static_cast<std::size_t>(k)];
        std::cout << "  a/W=" << std::fixed << std::setprecision(2) << st.a_over_W
                  << " | KI=" << std::setprecision(3) << st.KI_MPa_sqrt_m
                  << " vs exact=" << st.KI_exact_MPa_sqrt_m
                  << " MPa*sqrt(m) (err=" << std::setprecision(2) << (vr.KI_rel_err * 100.0)
                  << "%) | J_spread=" << (vr.J_path_spread * 100.0)
                  << "% | SF=" << st.safety_factor
                  << " | Nf=" << std::setprecision(0) << st.paris_cycles
                  << " | eq_res=" << fmt_sci(vr.equilibrium_rel_res_inf)
                  << " | oracle=" << (vr.passed ? "PASS" : "FAIL") << "\n";
    }

    // Parametric crack-length sweep: serial vs 4-core OpenMP
    std::vector<double> sweep_ratios;
    if (smoke) {
        sweep_ratios = {0.20, 0.25, 0.30, 0.35};
    } else {
        for (int s = 0; s < 16; ++s) {
            sweep_ratios.push_back(0.16 + 0.02 * static_cast<double>(s));
        }
    }
    const auto sw_serial = run_v22_crack_sweep(sweep_ratios, fnx, fny, false);
    const auto sw_omp = run_v22_crack_sweep(sweep_ratios, fnx, fny, true);
    const double frac_speedup = sw_serial.elapsed_ms / std::max(sw_omp.elapsed_ms, 1e-6);

    std::cout << "  Parametric Sweep (" << sweep_ratios.size() << " crack lengths):\n";
    std::cout << "    v0  Serial : " << std::fixed << std::setprecision(2)
              << sw_serial.elapsed_ms << " ms | passed=" << sw_serial.passed_cases
              << "/" << sw_serial.n_cases << "\n";
    std::cout << "    v22 OpenMP : " << std::fixed << std::setprecision(2)
              << sw_omp.elapsed_ms << " ms | speedup=" << frac_speedup
              << "x | passed=" << sw_omp.passed_cases << "/" << sw_omp.n_cases
              << " | max_eq_res=" << fmt_sci(sw_omp.max_eq_res)
              << " | max_J_spread=" << std::setprecision(3) << (sw_omp.max_path_spread * 100.0)
              << "% | max_KI_err=" << (sw_omp.max_ki_rel_err * 100.0) << "%\n";

    if (smoke) {
        if (!ver_mag_v0.passed || !ver_mag_v21.passed || !coax_ver.passed ||
            !canon_vers[0].passed || !canon_vers[1].passed || !canon_vers[2].passed ||
            sw_omp.passed_cases != sw_omp.n_cases) {
            std::cerr << "[SMOKE FAIL] One or more v9 oracle checks failed!\n";
            return 1;
        }
        std::cout << "\n[SMOKE PASS] All v9.0.0 oracle checks passed under smoke test.\n";
        return 0;
    }

    // ========================================================================
    // Emit results/cae_v9_results.json
    // ========================================================================
    std::ofstream out("results/cae_v9_results.json");
    out << "{\n";
    out << "  \"version\": \"9.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // v21 3D Magnetostatics JSON
    out << "  \"magnetostatics_3d\": {\n";
    out << "    \"grid\": \"" << nx << "x" << ny << "x" << nz << "\",\n";
    out << "    \"cells\": " << (nx * ny * nz) << ",\n";
    out << "    \"current_A\": 1000.0,\n";
    out << "    \"box_L_m\": 0.24,\n";
    out << "    \"v0_scalar_gs\": {\n";
    out << "      \"iterations\": " << st_mag_v0.iterations << ",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_mag_v0.elapsed_ms << ",\n";
    out << "      \"poisson_rel_res_inf\": " << std::scientific << std::setprecision(6) << ver_mag_v0.poisson_rel_res_inf << ",\n";
    out << "      \"div_B_rel_inf\": " << ver_mag_v0.div_B_rel_inf << ",\n";
    out << "      \"energy_rel_err\": " << ver_mag_v0.energy_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (ver_mag_v0.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"v21_avx2_omp_rbsor\": {\n";
    out << "      \"iterations\": " << st_mag_v21.iterations << ",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_mag_v21.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(2) << mag_speedup << ",\n";
    out << "      \"poisson_rel_res_inf\": " << std::scientific << std::setprecision(6) << ver_mag_v21.poisson_rel_res_inf << ",\n";
    out << "      \"coulomb_gauge_err\": " << ver_mag_v21.coulomb_gauge_err << ",\n";
    out << "      \"div_B_rel_inf\": " << ver_mag_v21.div_B_rel_inf << ",\n";
    out << "      \"energy_J\": " << std::fixed << std::setprecision(6) << ver_mag_v21.energy_J << ",\n";
    out << "      \"energy_B\": " << ver_mag_v21.energy_B << ",\n";
    out << "      \"energy_rel_err\": " << std::scientific << std::setprecision(6) << ver_mag_v21.energy_rel_err << ",\n";
    out << "      \"inductance_nH\": " << std::fixed << std::setprecision(3) << (ver_mag_v21.inductance_H * 1e9) << ",\n";
    out << "      \"B_max_mT\": " << std::setprecision(3) << (ver_mag_v21.B_max_T * 1e3) << ",\n";
    out << "      \"Bz_center_mT\": " << std::setprecision(3) << (ver_mag_v21.Bz_center_T * 1e3) << ",\n";
    out << "      \"Bz_biot_savart_mT\": " << std::setprecision(3) << (ver_mag_v21.Bz_biot_savart_T * 1e3) << ",\n";
    out << "      \"Bz_center_rel_err\": " << std::setprecision(5) << ver_mag_v21.Bz_center_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (ver_mag_v21.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"coaxial_analytical\": {\n";
    out << "      \"r_inner_mm\": 5.0,\n";
    out << "      \"r_outer_mm\": 25.0,\n";
    out << "      \"L_per_m_nH\": " << std::fixed << std::setprecision(3) << (coax_ver.L_per_m_exact * 1e9) << ",\n";
    out << "      \"L_rel_err\": " << std::scientific << std::setprecision(6) << coax_ver.L_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (coax_ver.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"Bz_midplane_mT\": ";
    write_json_2d(out, Bz_slice_mT, 3);
    out << "\n  },\n";

    // v22 2D LEFM Fracture Mechanics JSON
    out << "  \"fracture_2d_lefm\": {\n";
    out << "    \"mesh\": \"" << fnx << "x" << fny << "\",\n";
    out << "    \"ndof\": " << canon_stats[0].ndof << ",\n";
    out << "    \"sigma_0_MPa\": 25.0,\n";
    out << "    \"K_IC_MPa_sqrt_m\": 60.0,\n";
    out << "    \"a_crit_m\": " << std::fixed << std::setprecision(5) << canon_stats[0].a_crit_m << ",\n";
    out << "    \"canonical_cases\": [\n";
    for (int k = 0; k < 3; ++k) {
        const auto& st = canon_stats[static_cast<std::size_t>(k)];
        const auto& vr = canon_vers[static_cast<std::size_t>(k)];
        out << "      {\n";
        out << "        \"a_over_W\": " << std::fixed << std::setprecision(2) << st.a_over_W << ",\n";
        out << "        \"elapsed_ms\": " << std::setprecision(3) << st.elapsed_ms << ",\n";
        out << "        \"equilibrium_rel_res_inf\": " << std::scientific << std::setprecision(6) << vr.equilibrium_rel_res_inf << ",\n";
        out << "        \"J_rings\": [" << std::fixed << std::setprecision(4)
            << st.J_rings[0] << "," << st.J_rings[1] << "," << st.J_rings[2] << "],\n";
        out << "        \"J_mean\": " << std::setprecision(4) << st.J_mean << ",\n";
        out << "        \"J_path_spread\": " << std::scientific << std::setprecision(6) << vr.J_path_spread << ",\n";
        out << "        \"KI_MPa_sqrt_m\": " << std::fixed << std::setprecision(4) << st.KI_MPa_sqrt_m << ",\n";
        out << "        \"KI_exact_MPa_sqrt_m\": " << std::setprecision(4) << st.KI_exact_MPa_sqrt_m << ",\n";
        out << "        \"KI_rel_err\": " << std::scientific << std::setprecision(6) << vr.KI_rel_err << ",\n";
        out << "        \"safety_factor\": " << std::fixed << std::setprecision(4) << st.safety_factor << ",\n";
        out << "        \"paris_cycles\": " << std::setprecision(2) << st.paris_cycles << ",\n";
        out << "        \"paris_rel_err\": " << std::scientific << std::setprecision(6) << vr.paris_rel_err << ",\n";
        out << "        \"oracle_pass\": " << (vr.passed ? "true" : "false") << "\n";
        out << "      }" << (k < 2 ? "," : "") << "\n";
    }
    out << "    ],\n";

    std::vector<double> sw_a, sw_ki_fem, sw_ki_ex, sw_nf;
    for (const auto& c : sw_omp.cases) {
        sw_a.push_back(c.a_over_W);
        sw_ki_fem.push_back(c.KI_MPa_sqrt_m);
        sw_ki_ex.push_back(c.KI_exact_MPa_sqrt_m);
        sw_nf.push_back(c.paris_cycles);
    }
    out << "    \"parametric_sweep\": {\n";
    out << "      \"n_cases\": " << sw_omp.n_cases << ",\n";
    out << "      \"passed_cases\": " << sw_omp.passed_cases << ",\n";
    out << "      \"v0_serial_ms\": " << std::fixed << std::setprecision(2) << sw_serial.elapsed_ms << ",\n";
    out << "      \"v22_omp_ms\": " << std::setprecision(2) << sw_omp.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(2) << frac_speedup << ",\n";
    out << "      \"max_eq_res\": " << std::scientific << std::setprecision(6) << sw_omp.max_eq_res << ",\n";
    out << "      \"max_path_spread\": " << sw_omp.max_path_spread << ",\n";
    out << "      \"max_ki_rel_err\": " << sw_omp.max_ki_rel_err << ",\n";
    out << "      \"a_over_W\": ";
    write_json_vec(out, sw_a, 2);
    out << ",\n";
    out << "      \"KI_fem_MPa_sqrt_m\": ";
    write_json_vec(out, sw_ki_fem, 3);
    out << ",\n";
    out << "      \"KI_exact_MPa_sqrt_m\": ";
    write_json_vec(out, sw_ki_ex, 3);
    out << ",\n";
    out << "      \"paris_cycles\": ";
    write_json_vec(out, sw_nf, 1);
    out << "\n    }\n";
    out << "  }\n";
    out << "}\n";
    out.close();

    std::cout << "\nWrote results/cae_v9_results.json\n";
    return 0;
}
