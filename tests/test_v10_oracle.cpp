#include "../oracle/cae_v10_oracle.hpp"
#include "../solvers/v23_natural_convection.hpp"
#include "../solvers/v24_3d_elastodynamics.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

namespace {

int g_pass = 0;
int g_fail = 0;

void check(bool cond, const char* msg) {
    if (cond) {
        ++g_pass;
        std::printf("  [PASS] %s\n", msg);
    } else {
        ++g_fail;
        std::printf("  [FAIL] %s\n", msg);
    }
}

} // namespace

int main() {
    using namespace northstar::oracle;
    using namespace northstar::solvers;

    std::printf("=== NorthStar-CAE v10.0.0 Frozen Oracle & Adversarial Test Suite ===\n");

    // ------------------------------------------------------------------------
    // Part A: v23 2D Natural-Convection Boussinesq Cavity (De Vahl Davis)
    // ------------------------------------------------------------------------
    std::vector<double> psi_1e3, w_1e3, t_1e3;
    const auto p_1e3 = make_natural_convection_2d(41, 41, 1.0e3, 0.71);
    const auto s_1e3 = solve_v23_natural_convection_avx2(p_1e3, psi_1e3, w_1e3, t_1e3, 1.0e-10, 30000);
    const auto v_1e3 = verify_natural_convection_2d(p_1e3, psi_1e3, w_1e3, t_1e3);
    std::printf("    Ra=1e3 (41x41): iters=%d, ms=%.2f, Nu=%.4f (ref=1.118, err=%.2f%%), |psi|max=%.4f, "
                "pRes=%.2e, wRes=%.2e, tRes=%.2e, dNu=%.2e\n",
                s_1e3.outer_iters, s_1e3.elapsed_ms, v_1e3.nu_avg,
                v_1e3.nu_benchmark_rel_err * 100.0, v_1e3.psi_max_abs,
                v_1e3.poisson_res_inf, v_1e3.vorticity_res_inf, v_1e3.energy_res_inf,
                v_1e3.nu_balance_rel_err);
    check(v_1e3.passed && v_1e3.poisson_res_inf < 1e-9 && v_1e3.vorticity_res_inf < 1e-8 &&
              v_1e3.energy_res_inf < 1e-8 && v_1e3.nu_balance_rel_err < 1e-4 &&
              v_1e3.nu_benchmark_rel_err <= 0.03,
          "1. v23 Ra=1e3 (41x41) passes frozen oracle & De Vahl Davis Nu=1.118 (<=3%)");

    std::vector<double> psi_1e4, w_1e4, t_1e4;
    const auto p_1e4 = make_natural_convection_2d(65, 65, 1.0e4, 0.71);
    const auto s_1e4 = solve_v23_natural_convection_avx2(p_1e4, psi_1e4, w_1e4, t_1e4, 1.0e-10, 40000);
    const auto v_1e4 = verify_natural_convection_2d(p_1e4, psi_1e4, w_1e4, t_1e4);
    std::printf("    Ra=1e4 (65x65): iters=%d, ms=%.2f, Nu=%.4f (ref=2.243, err=%.2f%%), |psi|max=%.4f, "
                "pRes=%.2e, wRes=%.2e, tRes=%.2e, dNu=%.2e\n",
                s_1e4.outer_iters, s_1e4.elapsed_ms, v_1e4.nu_avg,
                v_1e4.nu_benchmark_rel_err * 100.0, v_1e4.psi_max_abs,
                v_1e4.poisson_res_inf, v_1e4.vorticity_res_inf, v_1e4.energy_res_inf,
                v_1e4.nu_balance_rel_err);
    check(v_1e4.passed && v_1e4.poisson_res_inf < 1e-9 && v_1e4.vorticity_res_inf < 1e-8 &&
              v_1e4.energy_res_inf < 1e-8 && v_1e4.nu_balance_rel_err < 1e-4 &&
              v_1e4.nu_benchmark_rel_err <= 0.03,
          "2. v23 Ra=1e4 (65x65) passes frozen oracle & De Vahl Davis Nu=2.243 (<=3%)");

    std::vector<double> psi_1e5, w_1e5, t_1e5;
    const auto p_1e5 = make_natural_convection_2d(65, 65, 1.0e5, 0.71);
    const auto s_1e5 = solve_v23_natural_convection_avx2(p_1e5, psi_1e5, w_1e5, t_1e5, 5.0e-10, 40000);
    const auto v_1e5 = verify_natural_convection_2d(p_1e5, psi_1e5, w_1e5, t_1e5);
    std::printf("    Ra=1e5 (65x65): iters=%d, ms=%.2f, Nu=%.4f (ref=4.519, err=%.2f%%), |psi|max=%.4f, "
                "pRes=%.2e, wRes=%.2e, tRes=%.2e, dNu=%.2e\n",
                s_1e5.outer_iters, s_1e5.elapsed_ms, v_1e5.nu_avg,
                v_1e5.nu_benchmark_rel_err * 100.0, v_1e5.psi_max_abs,
                v_1e5.poisson_res_inf, v_1e5.vorticity_res_inf, v_1e5.energy_res_inf,
                v_1e5.nu_balance_rel_err);
    check(v_1e5.passed && v_1e5.poisson_res_inf < 1e-9 && v_1e5.vorticity_res_inf < 1e-8 &&
              v_1e5.energy_res_inf < 1e-8 && v_1e5.nu_balance_rel_err < 1e-4 &&
              v_1e5.nu_benchmark_rel_err <= 0.03,
          "3. v23 Ra=1e5 (65x65) passes frozen oracle & De Vahl Davis Nu=4.519 (<=3%)");

    check(v_1e3.nu_avg < v_1e4.nu_avg && v_1e4.nu_avg < v_1e5.nu_avg &&
              v_1e3.psi_max_abs < v_1e4.psi_max_abs && v_1e4.psi_max_abs < v_1e5.psi_max_abs,
          "4. v23 Monotonic Nusselt & |psi|_max progression across Ra=1e3 < 1e4 < 1e5");

    // Scalar vs AVX2+OpenMP agreement at Ra=1e4 (41x41)
    {
        const auto p_cmp = make_natural_convection_2d(41, 41, 1.0e4, 0.71);
        std::vector<double> ps, ws, ts, pa, wa, ta;
        (void)solve_v23_natural_convection_scalar(p_cmp, ps, ws, ts, 1.0e-10, 40000);
        (void)solve_v23_natural_convection_avx2(p_cmp, pa, wa, ta, 1.0e-10, 40000);
        const auto vs = verify_natural_convection_2d(p_cmp, ps, ws, ts);
        const auto va = verify_natural_convection_2d(p_cmp, pa, wa, ta);
        const double nu_diff = std::abs(vs.nu_avg - va.nu_avg) / va.nu_avg;
        check(vs.passed && va.passed && nu_diff < 1.0e-8,
              "5. v23 Scalar vs AVX2+OpenMP converge to identical Nu_avg (< 1e-8)");
    }

    // Adversarial v23 tests
    {
        // 6. Pure conduction guess (psi=0, omega=0, theta=1-x)
        std::vector<double> pc(p_1e4.n_nodes(), 0.0), wc(p_1e4.n_nodes(), 0.0), tc(p_1e4.n_nodes(), 0.0);
        for (int j = 0; j < p_1e4.ny; ++j)
            for (int i = 0; i < p_1e4.nx; ++i)
                tc[p_1e4.idx(i, j)] = 1.0 - static_cast<double>(i) * p_1e4.hx();
        const auto vc = verify_natural_convection_2d(p_1e4, pc, wc, tc);
        check(!vc.passed, "6. Adversarial: pure conduction guess rejected by v23 oracle");
    }
    {
        // 7. Broken hot/cold wall heat-flux balance
        auto t_bad = t_1e4;
        for (int j = 1; j < p_1e4.ny - 1; ++j) {
            t_bad[p_1e4.idx(1, j)] -= 0.05;
        }
        const auto vb = verify_natural_convection_2d(p_1e4, psi_1e4, w_1e4, t_bad);
        check(!vb.passed && vb.nu_balance_rel_err > 1.0e-3,
              "7. Adversarial: broken hot/cold wall heat-flux balance rejected");
    }
    {
        // 8. Corrupted streamfunction Poisson residual
        auto p_bad = psi_1e4;
        p_bad[p_1e4.idx(p_1e4.nx / 2, p_1e4.ny / 2)] += 1.0e-3;
        const auto vb = verify_natural_convection_2d(p_1e4, p_bad, w_1e4, t_1e4);
        check(!vb.passed && vb.poisson_res_inf > 1.0e-6,
              "8. Adversarial: corrupted streamfunction Poisson residual rejected");
    }
    {
        // 9. Corrupted Woods wall vorticity BC
        auto w_bad = w_1e4;
        w_bad[p_1e4.idx(0, p_1e4.ny / 2)] = 0.0;
        const auto vb = verify_natural_convection_2d(p_1e4, psi_1e4, w_bad, t_1e4);
        check(!vb.passed && vb.wall_omega_err_inf > 1.0e-4,
              "9. Adversarial: corrupted wall vorticity BC rejected");
    }
    {
        // 10. NaN injection into temperature field
        auto t_nan = t_1e4;
        t_nan[p_1e4.idx(10, 10)] = std::numeric_limits<double>::quiet_NaN();
        const auto vn = verify_natural_convection_2d(p_1e4, psi_1e4, w_1e4, t_nan);
        check(!vn.passed && !vn.all_finite,
              "10. Adversarial: NaN injected into v23 thermal field rejected");
    }

    // ------------------------------------------------------------------------
    // Part B: v24 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Solver
    // ------------------------------------------------------------------------
    const auto prob_al = make_elastodynamics_3d(32, 32, 32, 0.01, 69.0e9, 0.33, 2700.0, 0.45);
    const auto wm_al = measure_v24_wave_speeds(prob_al);
    std::printf("    Aluminum 6061-T6: cP=%.2f (exact=%.2f, err=%.3f%%), cS=%.2f (exact=%.2f, err=%.3f%%)\n",
                wm_al.c_P_measured, wm_al.c_P_exact, wm_al.c_P_rel_err * 100.0,
                wm_al.c_S_measured, wm_al.c_S_exact, wm_al.c_S_rel_err * 100.0);
    check(wm_al.c_P_rel_err < 0.03 && wm_al.c_S_rel_err < 0.03 && wm_al.c_P_measured > wm_al.c_S_measured,
          "11. v24 Aluminum 6061-T6 3D P-wave and S-wave speeds match analytical (< 3%)");

    const auto prob_st = make_elastodynamics_3d(32, 32, 32, 0.01, 210.0e9, 0.30, 7850.0, 0.45);
    const auto wm_st = measure_v24_wave_speeds(prob_st);
    std::printf("    Structural Steel: cP=%.2f (exact=%.2f, err=%.3f%%), cS=%.2f (exact=%.2f, err=%.3f%%)\n",
                wm_st.c_P_measured, wm_st.c_P_exact, wm_st.c_P_rel_err * 100.0,
                wm_st.c_S_measured, wm_st.c_S_exact, wm_st.c_S_rel_err * 100.0);
    check(wm_st.c_P_rel_err < 0.03 && wm_st.c_S_rel_err < 0.03 && wm_st.c_P_measured > wm_st.c_S_measured,
          "12. v24 Structural Steel 3D P-wave and S-wave speeds match analytical (< 3%)");

    Elastodynamics3DFields f_scalar, f_avx2;
    const auto es_scalar = solve_v24_elastodynamics_scalar(prob_al, f_scalar, 200, true);
    const auto es_avx2 = solve_v24_elastodynamics_avx2(prob_al, f_avx2, 200, true);
    const double eq_diff = elastodynamics_fields_rel_diff(f_scalar, f_avx2);
    std::printf("    32x32x32 (200 steps): scalar=%.2f ms, avx2+omp=%.2f ms (%.2fx), E_drift=%.2e, eq_diff=%.2e\n",
                es_scalar.elapsed_ms, es_avx2.elapsed_ms,
                es_scalar.elapsed_ms / std::max(es_avx2.elapsed_ms, 1e-6),
                es_avx2.energy_max_rel_drift, eq_diff);
    check(es_avx2.energy_max_rel_drift < 1.0e-11 && es_scalar.energy_max_rel_drift < 1.0e-11,
          "13. v24 Symplectic total elastodynamic energy conservation < 1e-11 over 200 steps");

    check(eq_diff < 1.0e-12,
          "14. v24 Scalar vs AVX2+FMA+OpenMP 3D wavefield equivalence < 1e-12 across all 9 fields");

    const auto ver_al = verify_elastodynamics_3d(
        prob_al, wm_al.c_P_measured, wm_al.c_S_measured, es_avx2.energy_history, f_avx2, eq_diff);
    Elastodynamics3DFields f_st;
    const auto es_st = solve_v24_elastodynamics_avx2(prob_st, f_st, 100, true);
    const auto ver_st = verify_elastodynamics_3d(
        prob_st, wm_st.c_P_measured, wm_st.c_S_measured, es_st.energy_history, f_st, 0.0);
    check(ver_al.passed && ver_st.passed,
          "15. v24 Frozen oracle verify_elastodynamics_3d passes on Aluminum and Steel");

    // Adversarial v24 tests
    {
        // 16. Energy-drifting scheme
        auto e_drift = es_avx2.energy_history;
        e_drift.back() *= (1.0 + 1.0e-6);
        const auto vb = verify_elastodynamics_3d(
            prob_al, wm_al.c_P_measured, wm_al.c_S_measured, e_drift, f_avx2, eq_diff);
        check(!vb.passed && vb.energy_max_rel_drift > 1.0e-7,
              "16. Adversarial: energy-drifting scheme rejected by v24 oracle");
    }
    {
        // 17. Wrong P-wave speed (+5% error)
        const auto vb = verify_elastodynamics_3d(
            prob_al, wm_al.c_P_exact * 1.05, wm_al.c_S_measured, es_avx2.energy_history, f_avx2, eq_diff);
        check(!vb.passed && vb.c_P_rel_err > 0.03,
              "17. Adversarial: wrong P-wave speed (+5%) rejected by v24 oracle");
    }
    {
        // 18. Swapped P/S wave speeds
        const auto vb = verify_elastodynamics_3d(
            prob_al, wm_al.c_S_measured, wm_al.c_P_measured, es_avx2.energy_history, f_avx2, eq_diff);
        check(!vb.passed,
              "18. Adversarial: swapped P/S wave speeds rejected by v24 oracle");
    }
    {
        // 19. Scalar vs AVX2 mismatch (> 1e-12)
        const auto vb = verify_elastodynamics_3d(
            prob_al, wm_al.c_P_measured, wm_al.c_S_measured, es_avx2.energy_history, f_avx2, 1.0e-9);
        check(!vb.passed,
              "19. Adversarial: scalar-vs-AVX2 mismatch (1e-9 > 1e-12) rejected by v24 oracle");
    }
    {
        // 20. NaN injection into stress field
        auto f_nan = f_avx2;
        f_nan.sxy[123] = std::numeric_limits<double>::quiet_NaN();
        const auto vn = verify_elastodynamics_3d(
            prob_al, wm_al.c_P_measured, wm_al.c_S_measured, es_avx2.energy_history, f_nan, eq_diff);
        check(!vn.passed && !vn.all_finite,
              "20. Adversarial: NaN injected into v24 stress field rejected by v24 oracle");
    }

    std::printf("Summary: %d passed, %d failed.\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
