#include "../oracle/cae_v9_oracle.hpp"
#include "../solvers/v21_3d_magnetostatics.hpp"
#include "../solvers/v22_fracture_j_integral.hpp"

#include <algorithm>
#include <array>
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
    std::cout << "=== NorthStar-CAE v9.0.0 Frozen Oracle Adversarial & Positive Test Suite ===\n";

    // ========================================================================
    // Part A: 3D Magnetostatic Vector-Potential & Inductance Oracle (Tests 1-10)
    // ========================================================================
    const Magnetostatics3DProblem mag25 = make_busbar_loop_3d(25, 25, 25, 1000.0, 0.24);
    std::vector<double> Ax, Ay, Az, Bx, By, Bz;
    const auto st25 = solve_v21_mag3d_avx2_rbsor(mag25, Ax, Ay, Az, Bx, By, Bz, 1e-11, 10000);
    const auto ver25 = verify_magnetostatics_3d(mag25, Ax, Ay, Az, Bx, By, Bz);
    std::cout << "    [info] v21 3D Busbar (25x25x25, 1000A): iters=" << st25.iterations
              << " time=" << st25.elapsed_ms << "ms"
              << " res=" << ver25.poisson_rel_res_inf
              << " divB=" << ver25.div_B_rel_inf
              << " dU=" << ver25.energy_rel_err
              << " L=" << (ver25.inductance_H * 1e9) << "nH"
              << " Bz_c=" << (ver25.Bz_center_T * 1e3) << "mT"
              << " (BS=" << (ver25.Bz_biot_savart_T * 1e3) << "mT)\n";

    check(ver25.passed &&
              ver25.poisson_rel_res_inf < 1e-10 &&
              ver25.div_B_rel_inf < 1e-12 &&
              ver25.energy_rel_err < 1e-6 &&
              ver25.coulomb_gauge_err < 1e-10 &&
              ver25.inductance_H > 0.0,
          "1. Valid 3D 1000A DC busbar loop (25x25x25) passes oracle (res<1e-10, divB<1e-12, energy<1e-6)");

    // 2. Scalar GS (v0) vs AVX2+OMP RB-SOR (v21) agreement on 17x17x17 grid
    {
        const Magnetostatics3DProblem mag17 = make_busbar_loop_3d(17, 17, 17, 1000.0, 0.24);
        std::vector<double> Ax0, Ay0, Az0, Bx0, By0, Bz0;
        std::vector<double> Ax1, Ay1, Az1, Bx1, By1, Bz1;
        (void)solve_v0_mag3d_scalar_gs(mag17, Ax0, Ay0, Az0, Bx0, By0, Bz0, 1e-11, 50000);
        (void)solve_v21_mag3d_avx2_rbsor(mag17, Ax1, Ay1, Az1, Bx1, By1, Bz1, 1e-11, 10000);
        const auto v0 = verify_magnetostatics_3d(mag17, Ax0, Ay0, Az0, Bx0, By0, Bz0);
        const auto v1 = verify_magnetostatics_3d(mag17, Ax1, Ay1, Az1, Bx1, By1, Bz1);
        double max_diff = 0.0;
        for (std::size_t i = 0; i < Ax0.size(); ++i) {
            max_diff = std::max({max_diff,
                                 std::abs(Ax0[i] - Ax1[i]),
                                 std::abs(Ay0[i] - Ay1[i]),
                                 std::abs(Az0[i] - Az1[i])});
        }
        check(v0.passed && v1.passed && max_diff < 1e-9,
              "2. Scalar GS (v0) and AVX2+OMP RB-SOR (v21) match on 17x17x17 3D magnetostatics");
    }

    // 3. 3D Saddle coil with all 3 components (Jx, Jy, Jz) active passes oracle
    {
        const Magnetostatics3DProblem saddle = make_3d_saddle_coil(17, 17, 17, 1000.0, 0.24);
        std::vector<double> sAx, sAy, sAz, sBx, sBy, sBz;
        (void)solve_v21_mag3d_avx2_rbsor(saddle, sAx, sAy, sAz, sBx, sBy, sBz, 1e-11, 10000);
        const auto vs = verify_magnetostatics_3d(saddle, sAx, sAy, sAz, sBx, sBy, sBz);
        check(vs.passed &&
                  vs.div_J_rel_inf < 1e-14 &&
                  vs.div_B_rel_inf < 1e-12 &&
                  vs.energy_rel_err < 1e-6 &&
                  vs.coulomb_gauge_err < 1e-10,
              "3. 3D saddle coil (active Jx, Jy, Jz) satisfies exact Coulomb gauge, divB=0, energy identity");
    }

    // 4. Exact analytical coaxial cable inductance & field verification + adversarial rejection
    {
        const double ri = 0.005;
        const double ro = 0.025;
        const double L_exact = exact_coaxial_inductance_per_m(ri, ro);
        const auto coax_ok = verify_coaxial_analytical(ri, ro, 1000.0, L_exact, 1e-10);
        const auto coax_bad = verify_coaxial_analytical(ri, ro, 1000.0, L_exact * 1.01, 1e-10);
        check(coax_ok.passed && !coax_bad.passed && coax_ok.L_rel_err < 1e-14,
              "4. Analytical coaxial inductance L'=(mu0/2pi)ln(Ro/Ri) verified & perturbed value rejected");
    }

    // 5. Biot-Savart center Bz agreement & exact linearity with current (2x I -> same L, 4x U)
    {
        const Magnetostatics3DProblem mag2x = make_busbar_loop_3d(25, 25, 25, 2000.0, 0.24);
        std::vector<double> Ax2, Ay2, Az2, Bx2, By2, Bz2;
        (void)solve_v21_mag3d_avx2_rbsor(mag2x, Ax2, Ay2, Az2, Bx2, By2, Bz2, 1e-11, 10000);
        const auto ver2x = verify_magnetostatics_3d(mag2x, Ax2, Ay2, Az2, Bx2, By2, Bz2);
        const double L_rel_diff =
            std::abs(ver2x.inductance_H - ver25.inductance_H) / ver25.inductance_H;
        const double U_ratio = ver2x.energy_B / ver25.energy_B;
        check(ver2x.passed &&
                  ver25.Bz_center_rel_err < 0.25 &&
                  L_rel_diff < 1e-10 &&
                  std::abs(U_ratio - 4.0) < 1e-9,
              "5. Center Bz matches Biot-Savart (<25% PEC box shift) & 2x current gives identical L, 4x U");
    }

    // 6. Adversarial: non-solenoidal B field (div B != 0) rejected
    {
        auto Bz_bad = Bz;
        Bz_bad[mag25.idx(12, 12, 12)] += 1e-4;
        const auto v = verify_magnetostatics_3d(mag25, Ax, Ay, Az, Bx, By, Bz_bad);
        check(!v.passed && v.div_B_rel_inf > 1e-5,
              "6. Adversarial: non-solenoidal B field (div B != 0) rejected");
    }

    // 7. Adversarial: broken Poisson residual (single-edge A perturbation) rejected
    {
        auto Ax_bad = Ax;
        Ax_bad[mag25.idx(12, 12, 12)] += 1e-5;
        std::vector<double> Bx_b, By_b, Bz_b;
        compute_curl_B_3d(mag25, Ax_bad, Ay, Az, Bx_b, By_b, Bz_b);
        const auto v = verify_magnetostatics_3d(mag25, Ax_bad, Ay, Az, Bx_b, By_b, Bz_b);
        check(!v.passed && v.poisson_rel_res_inf > 1e-6,
              "7. Adversarial: broken Poisson equation residual (-laplacian A != mu0 J) rejected");
    }

    // 8. Adversarial: inconsistent energy / scaled B rejected
    {
        auto Bx_s = Bx, By_s = By, Bz_s = Bz;
        for (std::size_t i = 0; i < Bx_s.size(); ++i) {
            Bx_s[i] *= 1.01;
            By_s[i] *= 1.01;
            Bz_s[i] *= 1.01;
        }
        const auto v = verify_magnetostatics_3d(mag25, Ax, Ay, Az, Bx_s, By_s, Bz_s);
        check(!v.passed && v.energy_rel_err > 1e-2 && v.curl_consistency_err > 1e-3,
              "8. Adversarial: scaled B violating energy & curl consistency rejected");
    }

    // 9. Adversarial: PEC tangential BC violation rejected
    {
        auto Ax_bc = Ax;
        Ax_bc[mag25.idx(12, 0, 12)] = 1e-6;
        const auto v = verify_magnetostatics_3d(mag25, Ax_bc, Ay, Az, Bx, By, Bz);
        check(!v.passed && v.pec_bc_err_inf >= 1e-6,
              "9. Adversarial: PEC tangential boundary violation rejected");
    }

    // 10. Adversarial: NaN injection rejected
    {
        auto Ay_nan = Ay;
        Ay_nan[mag25.idx(10, 10, 10)] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_magnetostatics_3d(mag25, Ax, Ay_nan, Az, Bx, By, Bz);
        check(!v.passed && !v.finite_ok,
              "10. Adversarial: NaN injection into 3D magnetostatic vector potential rejected");
    }

    // ========================================================================
    // Part B: 2D LEFM Fracture-Mechanics J-Integral & Paris Fatigue (Tests 11-20)
    // ========================================================================
    const std::array<double, 3> a_ratios = {0.20, 0.30, 0.40};
    std::array<Fracture2DStats, 3> f_stats;
    std::array<Fracture2DVerification, 3> f_vers;
    std::vector<double> u_ref30;
    Fracture2DProblem prob30;

    for (int k = 0; k < 3; ++k) {
        const auto prob = make_sent_fracture_2d(a_ratios[static_cast<std::size_t>(k)], 50, 60);
        std::vector<double> u;
        const auto st = solve_v22_fracture_2d(prob, u);
        const auto ver = verify_fracture_2d(prob, u, st.J_rings, st.KI_MPa_sqrt_m, st.paris_cycles);
        f_stats[static_cast<std::size_t>(k)] = st;
        f_vers[static_cast<std::size_t>(k)] = ver;
        if (k == 1) {
            u_ref30 = u;
            prob30 = prob;
        }
        std::cout << "    [info] v22 SENT a/W=" << a_ratios[static_cast<std::size_t>(k)]
                  << ": time=" << st.elapsed_ms << "ms"
                  << " eq_res=" << ver.equilibrium_rel_res_inf
                  << " J_spread=" << ver.J_path_spread
                  << " KI=" << ver.KI_from_J_MPa_sqrt_m
                  << " (exact=" << ver.KI_exact_MPa_sqrt_m
                  << ", err=" << (ver.KI_rel_err * 100.0) << "%)"
                  << " SF=" << ver.safety_factor
                  << " Nf=" << st.paris_cycles << "\n";
    }

    check(f_vers[0].passed &&
              f_vers[0].equilibrium_rel_res_inf < 1e-11 &&
              f_vers[0].J_path_spread < 0.05 &&
              f_vers[0].KI_rel_err < 0.05 &&
              f_vers[0].paris_rel_err < 1e-9,
          "11. Valid SENT fracture a/W=0.20 passes oracle (eq<1e-11, J-path<5%, KI<5%, Paris<1e-9)");

    check(f_vers[1].passed &&
              f_vers[1].equilibrium_rel_res_inf < 1e-11 &&
              f_vers[1].J_path_spread < 0.05 &&
              f_vers[1].KI_rel_err < 0.05 &&
              f_vers[1].paris_rel_err < 1e-9,
          "12. Valid SENT fracture a/W=0.30 passes oracle (eq<1e-11, J-path<5%, KI<5%, Paris<1e-9)");

    check(f_vers[2].passed &&
              f_vers[2].equilibrium_rel_res_inf < 1e-11 &&
              f_vers[2].J_path_spread < 0.05 &&
              f_vers[2].KI_rel_err < 0.05 &&
              f_vers[2].paris_rel_err < 1e-9,
          "13. Valid SENT fracture a/W=0.40 passes oracle (eq<1e-11, J-path<5%, KI<5%, Paris<1e-9)");

    check(f_stats[0].KI_MPa_sqrt_m < f_stats[1].KI_MPa_sqrt_m &&
              f_stats[1].KI_MPa_sqrt_m < f_stats[2].KI_MPa_sqrt_m &&
              f_stats[0].safety_factor > f_stats[1].safety_factor &&
              f_stats[1].safety_factor > f_stats[2].safety_factor &&
              f_stats[0].paris_cycles > f_stats[1].paris_cycles &&
              f_stats[1].paris_cycles > f_stats[2].paris_cycles &&
              f_stats[2].paris_cycles > 0.0,
          "14. Fracture physics monotonicity: KI increases, safety factor & Paris fatigue life decrease with a/W");

    // 15. OpenMP parametric crack-length sweep matches serial sweep
    {
        const std::vector<double> sweep_a = {0.20, 0.25, 0.30, 0.35, 0.40, 0.45};
        const auto sw_ser = run_v22_crack_sweep(sweep_a, 40, 48, false);
        const auto sw_omp = run_v22_crack_sweep(sweep_a, 40, 48, true);
        double max_ki_diff = 0.0;
        for (std::size_t i = 0; i < sweep_a.size(); ++i) {
            max_ki_diff = std::max(
                max_ki_diff,
                std::abs(sw_ser.cases[i].KI_MPa_sqrt_m - sw_omp.cases[i].KI_MPa_sqrt_m));
        }
        check(sw_ser.passed_cases == 6 &&
                  sw_omp.passed_cases == 6 &&
                  max_ki_diff < 1e-12,
              "15. OpenMP parametric crack-length sweep matches serial sweep to <1e-12 & passes oracle");
    }

    // 16. Adversarial: broken Q4 equilibrium rejected
    {
        auto u_bad = u_ref30;
        const int free_dof = 2 * prob30.node_id(25, 30) + 1;
        u_bad[static_cast<std::size_t>(free_dof)] += 1e-5;
        const auto v = verify_fracture_2d(
            prob30, u_bad, f_stats[1].J_rings, f_stats[1].KI_MPa_sqrt_m, f_stats[1].paris_cycles);
        check(!v.passed && v.equilibrium_rel_res_inf > 1e-4,
              "16. Adversarial: broken 2D Q4 elasticity equilibrium rejected");
    }

    // 17. Adversarial: ligament symmetry BC violation rejected
    {
        auto u_bc = u_ref30;
        const int fixed_dof = 2 * prob30.node_id(prob30.i_tip + 2, 0) + 1;
        u_bc[static_cast<std::size_t>(fixed_dof)] = 1e-7;
        const auto v = verify_fracture_2d(
            prob30, u_bc, f_stats[1].J_rings, f_stats[1].KI_MPa_sqrt_m, f_stats[1].paris_cycles);
        check(!v.passed && v.bc_err_inf >= 1e-7,
              "17. Adversarial: uncracked ligament symmetry BC violation rejected");
    }

    // 18. Adversarial: path-dependent / tampered J-rings rejected
    {
        auto bad_J = f_stats[1].J_rings;
        bad_J[2] *= 1.15;
        const auto v = verify_fracture_2d(
            prob30, u_ref30, bad_J, f_stats[1].KI_MPa_sqrt_m, f_stats[1].paris_cycles);
        check(!v.passed && v.J_report_rel_err > 0.10,
              "18. Adversarial: tampered / path-dependent J-integral ring report rejected");
    }

    // 19. Adversarial: wrong K_I and wrong Paris fatigue cycles rejected
    {
        const auto v_ki = verify_fracture_2d(
            prob30, u_ref30, f_stats[1].J_rings,
            f_stats[1].KI_MPa_sqrt_m * 1.10, f_stats[1].paris_cycles);
        const auto v_paris = verify_fracture_2d(
            prob30, u_ref30, f_stats[1].J_rings,
            f_stats[1].KI_MPa_sqrt_m, f_stats[1].paris_cycles * 1.01);
        check(!v_ki.passed && !v_paris.passed &&
                  v_ki.KI_report_rel_err > 0.05 &&
                  v_paris.paris_rel_err > 1e-3,
              "19. Adversarial: wrong K_I and wrong Paris-law fatigue cycle count rejected");
    }

    // 20. Adversarial: NaN injection into displacement vector rejected
    {
        auto u_nan = u_ref30;
        u_nan[100] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_fracture_2d(
            prob30, u_nan, f_stats[1].J_rings, f_stats[1].KI_MPa_sqrt_m, f_stats[1].paris_cycles);
        check(!v.passed && !v.finite_ok,
              "20. Adversarial: NaN injection into fracture displacement vector rejected");
    }

    std::cout << "Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
