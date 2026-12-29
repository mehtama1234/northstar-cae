#include "../oracle/cae_v6_oracle.hpp"
#include "../solvers/v15_airfoil_panel.hpp"
#include "../solvers/v16_acoustic_wave_2d.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::oracle;
using namespace northstar::solvers;

namespace {

int g_passed = 0;
int g_failed = 0;

void check(bool cond, const std::string& name) {
    if (cond) {
        std::cout << "  [PASS] " << name << "\n";
        ++g_passed;
    } else {
        std::cerr << "  [FAIL] " << name << "\n";
        ++g_failed;
    }
}

} // namespace

int main() {
    std::cout << "=== NorthStar-CAE v6.0.0 Frozen Oracle Adversarial & Positive Test Suite ===\n";

    // ------------------------------------------------------------------------
    // Part A: 2D Airfoil Vortex-Panel Potential Flow Oracle Tests (Tests 1-8)
    // ------------------------------------------------------------------------
    const AirfoilPanelProblem naca0012 = make_naca0012(120, 4.0);
    std::vector<double> gamma0012, cp0012;
    const auto st0012 = solve_v15_airfoil_panel(naca0012, gamma0012, cp0012);
    const auto ver0012 = verify_airfoil_panel(naca0012, gamma0012, cp0012, st0012.C_L);

    check(st0012.converged && ver0012.passed &&
              ver0012.vn_residual_inf < 1e-12 &&
              ver0012.kutta_err < 1e-12 &&
              ver0012.cl_err < 1e-12 &&
              ver0012.thickness_factor > 1.05 && ver0012.thickness_factor < 1.15,
          "1. Valid NACA 0012 (N=120, alpha=4 deg) accepted & matches thin-airfoil thickness factor");

    const AirfoilPanelProblem naca2412_a0 = make_naca2412(120, 0.0);
    std::vector<double> g2412_0, cp2412_0;
    const auto st2412_0 = solve_v15_airfoil_panel(naca2412_a0, g2412_0, cp2412_0);
    const auto ver2412_0 = verify_airfoil_panel(naca2412_a0, g2412_0, cp2412_0, st2412_0.C_L);

    const AirfoilPanelProblem naca2412_a4 = make_naca2412(120, 4.0);
    std::vector<double> g2412_4, cp2412_4;
    const auto st2412_4 = solve_v15_airfoil_panel(naca2412_a4, g2412_4, cp2412_4);
    const auto ver2412_4 = verify_airfoil_panel(naca2412_a4, g2412_4, cp2412_4, st2412_4.C_L);

    check(ver2412_0.passed && ver2412_4.passed &&
              st2412_0.C_L > 0.20 && st2412_4.C_L > st2412_0.C_L + 0.40,
          "2. Valid cambered NACA 2412 (alpha=0 & 4 deg) accepted with positive zero-alpha camber lift");

    // 3. Violated no-penetration flow tangency BC rejected
    {
        auto g_bad = gamma0012;
        g_bad[40] += 0.05;
        const auto v = verify_airfoil_panel(naca0012, g_bad, cp0012, st0012.C_L);
        check(!v.passed && v.vn_residual_inf > 1e-3,
              "3. Violated no-penetration flow tangency BC rejected");
    }

    // 4. Violated Kutta trailing-edge condition rejected
    {
        auto g_bad = gamma0012;
        g_bad[0] += 1e-4;
        const auto v = verify_airfoil_panel(naca0012, g_bad, cp0012, st0012.C_L);
        check(!v.passed && v.kutta_err > 9e-5,
              "4. Violated Kutta trailing-edge condition (|gamma_1 + gamma_N| > 0) rejected");
    }

    // 5. Wrong lift coefficient C_L rejected
    {
        const auto v = verify_airfoil_panel(naca0012, gamma0012, cp0012, st0012.C_L * 1.05);
        check(!v.passed && v.cl_err > 1e-3,
              "5. Wrong Kutta-Joukowsky C_L rejected");
    }

    // 6. Wrong surface pressure coefficient C_p rejected
    {
        auto cp_bad = cp0012;
        cp_bad[30] += 0.05;
        const auto v = verify_airfoil_panel(naca0012, gamma0012, cp_bad, st0012.C_L);
        check(!v.passed && v.cp_err_inf >= 0.05 - 1e-12,
              "6. Wrong Bernoulli surface pressure coefficient C_p rejected");
    }

    // 7. NaN in airfoil vortex strengths rejected
    {
        auto g_nan = gamma0012;
        g_nan[10] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_airfoil_panel(naca0012, g_nan, cp0012, st0012.C_L);
        check(!v.passed, "7. NaN in airfoil vortex strength vector rejected");
    }

    // 8. Wrong vector length rejected
    {
        auto cp_short = cp0012;
        cp_short.pop_back();
        const auto v = verify_airfoil_panel(naca0012, gamma0012, cp_short, st0012.C_L);
        check(!v.passed, "8. Wrong C_p vector size rejected");
    }

    // ------------------------------------------------------------------------
    // Part B: 2D Acoustic / Ultrasonic NDT Wave Equation Oracle Tests (Tests 9-16)
    // ------------------------------------------------------------------------
    const AcousticWave2DProblem ac64 = make_ultrasonic_ndt_2d(64, 64, 120, 0.50);
    std::vector<double> p0_sc, p1_sc, p0_vx, p1_vx;
    (void)solve_v0_acoustic_scalar(ac64, p0_sc, p1_sc);
    (void)solve_v16_acoustic_avx2_omp(ac64, p0_vx, p1_vx);
    const auto ver_sc = verify_acoustic_wave_2d(ac64, p0_sc, p1_sc);
    const auto ver_vx = verify_acoustic_wave_2d(ac64, p0_vx, p1_vx);

    double max_diff = 0.0;
    for (std::size_t k = 0; k < p1_sc.size(); ++k) {
        max_diff = std::max(max_diff, std::abs(p1_sc[k] - p1_vx[k]));
    }
    check(ver_sc.passed && ver_vx.passed &&
              ver_sc.energy_rel_err < 1e-12 &&
              ver_vx.energy_rel_err < 1e-12 &&
              ver_vx.dirichlet_bc_err_inf == 0.0 &&
              max_diff < 1e-12,
          "9. Valid 2D acoustic NDT wave (64x64, scalar & AVX2+OMP) accepted & bit-consistent");

    const AcousticWave2DProblem ac128 = make_ultrasonic_ndt_2d(128, 128, 400, 0.50);
    std::vector<double> p0_128, p1_128;
    (void)solve_v16_acoustic_avx2_omp(ac128, p0_128, p1_128);
    const auto ver_128 = verify_acoustic_wave_2d(ac128, p0_128, p1_128);

    check(ver_128.passed &&
              ver_128.energy_rel_err < 1e-12 &&
              ver_128.dirichlet_bc_err_inf == 0.0,
          "10. Valid 2D acoustic NDT wave (128x128, 400 steps) accepted with <1e-12 symplectic energy");

    // 11. CFL stability violation rejected
    {
        AcousticWave2DProblem ac_cfl = ac64;
        ac_cfl.dt = 0.80 * ac_cfl.dx(); // exceeds 1/sqrt(2) ~= 0.7071
        const auto v = verify_acoustic_wave_2d(ac_cfl, p0_vx, p1_vx);
        check(!v.passed && v.cfl_number >= v.cfl_limit,
              "11. Acoustic CFL stability violation (c*dt/dx >= 1/sqrt(2)) rejected");
    }

    // 12. Energy-drifting acoustic field (amplified) rejected
    {
        auto p1_drift = p1_vx;
        for (double& val : p1_drift) val *= 1.001;
        const auto v = verify_acoustic_wave_2d(ac64, p0_vx, p1_drift);
        check(!v.passed && v.energy_rel_err > 1e-4,
              "12. Energy-drifting acoustic wavefield (amplified) rejected");
    }

    // 13. Artificially damped acoustic field rejected
    {
        auto p0_damp = p0_vx;
        auto p1_damp = p1_vx;
        for (double& val : p0_damp) val *= 0.999;
        for (double& val : p1_damp) val *= 0.999;
        const auto v = verify_acoustic_wave_2d(ac64, p0_damp, p1_damp);
        check(!v.passed && v.energy_rel_err > 1e-3,
              "13. Artificially damped acoustic wavefield rejected");
    }

    // 14. Broken Dirichlet rigid-wall BC rejected
    {
        auto p1_bc = p1_vx;
        p1_bc[0] = 1.0e-6;
        const auto v = verify_acoustic_wave_2d(ac64, p0_vx, p1_bc);
        check(!v.passed && v.dirichlet_bc_err_inf >= 1.0e-6,
              "14. Broken Dirichlet rigid-wall BC (p_wall != 0) rejected");
    }

    // 15. NaN in acoustic wavefield rejected
    {
        auto p1_nan = p1_vx;
        p1_nan[p1_nan.size() / 2] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_acoustic_wave_2d(ac64, p0_vx, p1_nan);
        check(!v.passed, "15. NaN in acoustic pressure wavefield rejected");
    }

    // 16. Wrong acoustic vector size rejected
    {
        auto p1_short = p1_vx;
        p1_short.pop_back();
        const auto v = verify_acoustic_wave_2d(ac64, p0_vx, p1_short);
        check(!v.passed, "16. Wrong acoustic pressure vector size rejected");
    }

    std::cout << "Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
