#include "../oracle/cae_v5_oracle.hpp"
#include "../solvers/v13_fsi_aitken.hpp"
#include "../solvers/v14_thermo_mechanical.hpp"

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
    std::cout << "=== NorthStar-CAE v5.0.0 Frozen Oracle Adversarial & Positive Test Suite ===\n";

    // ------------------------------------------------------------------------
    // Part A: Coupled 1D FSI Micro-Channel Oracle Tests (Tests 1–10)
    // ------------------------------------------------------------------------
    const FsiChannelProblem fsi65 = make_ai_microchannel_fsi(65);
    std::vector<double> w65, M65, p65, h65;
    const auto st65 = solve_v13_fsi_aitken(fsi65, w65, M65, p65, h65);
    const auto ver65 = verify_fsi_equilibrium(fsi65, w65, M65, p65, h65);

    check(st65.converged && ver65.passed &&
              ver65.min_gap_m > 0.0 &&
              ver65.fluid_residual_inf < 1e-11 &&
              ver65.beam_residual_inf < 1e-11 &&
              ver65.interface_consistency_err < 1e-11,
          "1. Valid FSI equilibrium (N=65) accepted by frozen v5 oracle");

    const FsiChannelProblem fsi129 = make_ai_microchannel_fsi(129);
    std::vector<double> wf, Mf, pf, hf;
    const auto st_fix = solve_v0_fsi_fixed_relax(fsi129, wf, Mf, pf, hf, 0.25);
    std::vector<double> wa, Ma, pa, ha;
    const auto st_ait = solve_v13_fsi_aitken(fsi129, wa, Ma, pa, ha, 0.25);
    const auto ver_ait = verify_fsi_equilibrium(fsi129, wa, Ma, pa, ha);

    check(st_fix.converged && st_ait.converged && ver_ait.passed &&
              static_cast<double>(st_fix.iterations) / static_cast<double>(st_ait.iterations) >= 3.0,
          "2. Valid FSI equilibrium (N=129) accepted & Aitken >= 3x faster in iterations");

    // 3. Collapsed channel h <= 0 rejected
    {
        auto w_bad = w65;
        auto h_bad = h65;
        w_bad[32] = -fsi65.h0 * 1.05;
        h_bad[32] = fsi65.h0 + w_bad[32];
        const auto v = verify_fsi_equilibrium(fsi65, w_bad, M65, p65, h_bad);
        check(!v.passed && v.min_gap_m <= 0.0, "3. Collapsed channel gap (h <= 0) rejected");
    }

    // 4. Uncoupled rigid-wall linear pressure rejected by FSI oracle
    {
        std::vector<double> p_rigid(static_cast<std::size_t>(fsi65.n_nodes), 0.0);
        for (int i = 0; i < fsi65.n_nodes; ++i) {
            const double xi = static_cast<double>(i) / static_cast<double>(fsi65.n_nodes - 1);
            p_rigid[static_cast<std::size_t>(i)] = fsi65.p_in * (1.0 - xi) + fsi65.p_out * xi;
        }
        const auto v = verify_fsi_equilibrium(fsi65, w65, M65, p_rigid, h65);
        check(!v.passed && v.fluid_residual_inf > 1e-4 && v.interface_consistency_err > 1e-3,
              "4. Uncoupled rigid-wall linear pressure rejected by FSI oracle");
    }

    // 5. Perturbed fluid pressure rejected
    {
        auto p_bad = p65;
        p_bad[32] += 10.0;
        const auto v = verify_fsi_equilibrium(fsi65, w65, M65, p_bad, h65);
        check(!v.passed && v.fluid_residual_inf > 1e-4, "5. Perturbed fluid pressure rejected");
    }

    // 6. Broken beam residual rejected
    {
        auto w_bad = w65;
        auto h_bad = h65;
        w_bad[32] += 1.0e-7;
        h_bad[32] = fsi65.h0 + w_bad[32];
        const auto v = verify_fsi_equilibrium(fsi65, w_bad, M65, p65, h_bad);
        check(!v.passed && v.beam_residual_inf > 1e-4, "6. Broken Euler-Bernoulli beam residual rejected");
    }

    // 7. Broken clamped deflection BC rejected
    {
        auto w_bad = w65;
        auto h_bad = h65;
        w_bad[0] = 1.0e-7;
        h_bad[0] = fsi65.h0 + w_bad[0];
        const auto v = verify_fsi_equilibrium(fsi65, w_bad, M65, p65, h_bad);
        check(!v.passed && v.beam_residual_inf > 1e-4, "7. Broken clamped beam BC (w[0] != 0) rejected");
    }

    // 8. Kinematic interface mismatch (h != h0 + w) rejected
    {
        auto h_bad = h65;
        h_bad[20] += 1.0e-6;
        const auto v = verify_fsi_equilibrium(fsi65, w65, M65, p65, h_bad);
        check(!v.passed && v.interface_consistency_err > 1e-3,
              "8. Kinematic interface mismatch (h != h0 + w) rejected");
    }

    // 9. NaN in FSI fields rejected
    {
        auto w_nan = w65;
        w_nan[10] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_fsi_equilibrium(fsi65, w_nan, M65, p65, h65);
        check(!v.passed, "9. NaN in FSI deflection field rejected");
    }

    // 10. Wrong vector size in FSI oracle rejected
    {
        auto p_short = p65;
        p_short.pop_back();
        const auto v = verify_fsi_equilibrium(fsi65, w65, M65, p_short, h65);
        check(!v.passed, "10. Wrong vector length in FSI oracle rejected");
    }

    // ------------------------------------------------------------------------
    // Part B: 2D Coupled Thermo-Mechanical Oracle Tests (Tests 11–16)
    // ------------------------------------------------------------------------
    const ThermoMechProblem tm16 = make_coldplate_thermo_mech(16, 16);
    std::vector<double> T16, u16;
    const auto tm_st = solve_v14_thermo_mechanical(tm16, T16, u16);
    const auto tm_ver = verify_thermo_mechanical(tm16, T16, u16);

    check(tm_st.converged && tm_ver.passed &&
              tm_ver.thermal.passed &&
              tm_ver.mech_residual_inf < 1e-11 &&
              tm_ver.fixed_bc_err < 1e-13 &&
              tm_ver.max_warpage_m > 0.0 &&
              tm_ver.max_von_mises_MPa > 0.0,
          "11. Valid 2D coupled thermo-mechanical cold-plate (16x16 Q4) accepted");

    // 12. Perturbed temperature field rejected (breaks thermal PDE)
    {
        auto T_bad = T16;
        T_bad[T_bad.size() / 2] += 1.0;
        const auto v = verify_thermo_mechanical(tm16, T_bad, u16);
        check(!v.passed && !v.thermal.passed, "12. Perturbed temperature field rejected by thermal PDE check");
    }

    // 13. Perturbed displacement field rejected (breaks K u = f_th)
    {
        auto u_bad = u16;
        u_bad[u_bad.size() - 2] += 1.0e-5;
        const auto v = verify_thermo_mechanical(tm16, T16, u_bad);
        check(!v.passed && v.mech_residual_inf > 1e-4, "13. Perturbed thermo-mechanical displacement rejected");
    }

    // 14. Wrong thermal load rejected (u solved for 0.95 * f_th(T))
    {
        auto u_wrong_load = u16;
        for (double& val : u_wrong_load) {
            val *= 0.95;
        }
        const auto v = verify_thermo_mechanical(tm16, T16, u_wrong_load);
        check(!v.passed && v.mech_residual_rel > 0.04, "14. Wrong thermal load (0.95 * f_th) rejected");
    }

    // 15. Broken fixed-edge BC rejected
    {
        auto u_bc = u16;
        u_bc[0] = 1.0e-6;
        const auto v = verify_thermo_mechanical(tm16, T16, u_bc);
        check(!v.passed && v.fixed_bc_err >= 1.0e-6, "15. Broken fixed-edge BC (u[0] != 0) rejected");
    }

    // 16. NaN in thermo-mechanical displacement rejected
    {
        auto u_nan = u16;
        u_nan[u_nan.size() / 2] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_thermo_mechanical(tm16, T16, u_nan);
        check(!v.passed, "16. NaN in thermo-mechanical displacement rejected");
    }

    std::cout << "Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
