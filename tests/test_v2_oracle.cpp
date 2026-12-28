#include "../oracle/cfd_modal_oracle.hpp"
#include "../solvers/v4_cfd_navier_stokes.hpp"
#include "../solvers/v5_thermal_3d_multigrid.hpp"
#include "../solvers/v6_structural_modal.hpp"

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
        ++g_passed;
        std::cout << "  [PASS] " << name << "\n";
    } else {
        ++g_failed;
        std::cerr << "  [FAIL] " << name << "\n";
    }
}

} // namespace

int main() {
    std::cout << "Running NorthStar-CAE v2.0.0 Adversarial Multiphysics Oracle Test Suite...\n";

    // ========================================================================
    // A. 2D Incompressible Navier-Stokes CFD Verifier Tests (1-6)
    // ========================================================================
    {
        // Test 1: Trivial quiescent cavity (u_lid = 0, u=v=p=0) -> ACCEPTED
        LidCavityProblem prob{};
        prob.nx = 16;
        prob.ny = 16;
        prob.Re = 100.0;
        prob.u_lid = 0.0;
        std::vector<double> u(static_cast<std::size_t>((prob.nx + 1) * prob.ny), 0.0);
        std::vector<double> v(static_cast<std::size_t>(prob.nx * (prob.ny + 1)), 0.0);
        std::vector<double> p(static_cast<std::size_t>(prob.nx * prob.ny), 0.0);

        const auto res = verify_cfd_navier_stokes(prob, u, v, p);
        check(res.passed && res.div_inf == 0.0 && res.mom_u_inf == 0.0 && res.mom_v_inf == 0.0,
              "Test 1: CFD quiescent cavity exact zero solution ACCEPTED");

        // Test 2: Divergent velocity field -> REJECTED
        std::vector<double> u_div = u;
        u_div[prob.u_idx(8, 8)] = 1e-6;
        const auto res_div = verify_cfd_navier_stokes(prob, u_div, v, p);
        check(!res_div.passed && res_div.div_inf >= 1e-11,
              "Test 2: CFD divergent velocity field REJECTED");

        // Test 3: Broken normal wall BC (u(0, j) != 0) -> REJECTED
        std::vector<double> u_bc = u;
        u_bc[prob.u_idx(0, 5)] = 1e-5;
        const auto res_bc = verify_cfd_navier_stokes(prob, u_bc, v, p);
        check(!res_bc.passed && res_bc.bc_normal_err >= 1e-12,
              "Test 3: CFD broken normal wall BC REJECTED");

        // Test 4: Broken lid BC (zero velocity when u_lid = 1.0) -> REJECTED
        LidCavityProblem prob_lid = prob;
        prob_lid.u_lid = 1.0;
        const auto res_lid = verify_cfd_navier_stokes(prob_lid, u, v, p);
        check(!res_lid.passed && res_lid.mom_u_inf > 1.0,
              "Test 4: CFD broken lid BC (u=0 for u_lid=1.0) REJECTED");

        // Test 5: NaN injection in pressure -> REJECTED
        std::vector<double> p_nan = p;
        p_nan[prob.p_idx(4, 4)] = std::numeric_limits<double>::quiet_NaN();
        const auto res_nan = verify_cfd_navier_stokes(prob, u, v, p_nan);
        check(!res_nan.passed, "Test 5: CFD NaN pressure injection REJECTED");

        // Test 6: Real solved 17x17 Re=50 lid-driven cavity -> ACCEPTED
        LidCavityProblem prob_solve{};
        prob_solve.nx = 17;
        prob_solve.ny = 17;
        prob_solve.Re = 50.0;
        prob_solve.u_lid = 1.0;
        const auto solved = solve_v4_cfd_lid_cavity(prob_solve, 5e-6, 4000);
        check(solved.oracle_check.passed && solved.max_div_all_steps < 1e-11,
              "Test 6: CFD v4 Chorin+Multigrid 17x17 cavity ACCEPTED (div < 1e-11)");
    }

    // ========================================================================
    // B. 3D Steady Heat Conduction Verifier Tests (7-10)
    // ========================================================================
    {
        // Test 7: Exact isothermal 3D field (q_vol = 0, T = T_coolant) -> ACCEPTED
        Thermal3DProblem prob = make_3d_chiplet_stack(9, 9, 9);
        Thermal3DProblem iso = prob;
        std::fill(iso.q_vol.begin(), iso.q_vol.end(), 0.0);
        std::vector<double> T_iso(iso.k.size(), iso.T_coolant);
        const auto res_iso = verify_thermal_3d_pde(iso, T_iso);
        check(res_iso.passed && res_iso.residual_inf < 1e-12,
              "Test 7: 3D thermal exact isothermal field ACCEPTED");

        // Test 8: Valid v5 3D Multigrid solve on 17x17x17 500W chiplet -> ACCEPTED
        Thermal3DProblem prob17 = make_3d_chiplet_stack(17, 17, 17);
        std::vector<double> T17;
        (void)solve_v5_3d_avx2_multigrid(prob17, T17, 5e-13, 40, true);
        const auto res17 = verify_thermal_3d_pde(prob17, T17);
        check(res17.passed && res17.residual_inf < 1e-12 && res17.energy_balance_rel_err < 1e-11,
              "Test 8: 3D thermal v5 Multigrid 17x17x17 500W chiplet ACCEPTED");

        // Test 9: Perturbed 3D thermal field (+1e-5 K at single node) -> REJECTED
        std::vector<double> T_pert = T17;
        T_pert[prob17.idx(8, 8, 8)] += 1e-5;
        const auto res_pert = verify_thermal_3d_pde(prob17, T_pert);
        check(!res_pert.passed && res_pert.residual_inf >= 1e-12,
              "Test 9: 3D thermal perturbed temperature field REJECTED");

        // Test 10: Non-physical negative conductivity in 3D problem -> REJECTED
        Thermal3DProblem bad_k = prob17;
        bad_k.k[bad_k.idx(4, 4, 4)] = -10.0;
        const auto res_badk = verify_thermal_3d_pde(bad_k, T17);
        check(!res_badk.passed, "Test 10: 3D thermal negative conductivity REJECTED");
    }

    // ========================================================================
    // C. 2D Structural Modal Vibration Verifier Tests (11-15)
    // ========================================================================
    {
        const auto mp = make_cantilever_modal(12, 4, 1.0, false);
        const std::vector<double> rho(static_cast<std::size_t>(mp.elast.nelem()), 1.0);
        const auto msolve = solve_v6_structural_modal(mp, rho, 3, 1e-10, 40);

        // Test 11: Valid lowest 3 modes on 12x4 cantilever beam -> ACCEPTED
        check(msolve.oracle_check.passed &&
                  msolve.oracle_check.max_eigen_rel_res < 1e-9 &&
                  msolve.oracle_check.max_ortho_err < 1e-9,
              "Test 11: Modal v6 Subspace Iteration 12x4 cantilever ACCEPTED");

        // Test 12: Wrong eigenvalue (perturb lambda_0 by 1e-4) -> REJECTED
        auto bad_evals = msolve.eigenvalues;
        bad_evals[0] *= (1.0 + 1e-4);
        const auto res_eval = verify_structural_modal(mp, rho, bad_evals, msolve.modes);
        check(!res_eval.passed && res_eval.max_eigen_rel_res >= 1e-9,
              "Test 12: Modal perturbed eigenvalue REJECTED");

        // Test 13: Perturbed mode shape phi_0 -> REJECTED
        auto bad_modes = msolve.modes;
        bad_modes[0][static_cast<std::size_t>(2 * mp.elast.node_id(12, 2) + 1)] += 1e-4;
        const auto res_mode = verify_structural_modal(mp, rho, msolve.eigenvalues, bad_modes);
        check(!res_mode.passed && res_mode.max_eigen_rel_res >= 1e-9,
              "Test 13: Modal perturbed mode shape REJECTED");

        // Test 14: Non-orthogonal modes (mix phi_0 into phi_1) -> REJECTED
        auto non_ortho = msolve.modes;
        for (std::size_t d = 0; d < non_ortho[1].size(); ++d) {
            non_ortho[1][d] += 1e-3 * non_ortho[0][d];
        }
        const auto res_ortho = verify_structural_modal(mp, rho, msolve.eigenvalues, non_ortho);
        check(!res_ortho.passed && res_ortho.max_ortho_err >= 1e-9,
              "Test 14: Modal non-orthogonal modes REJECTED");

        // Test 15: Unsorted eigenvalues / non-zero fixed DOF -> REJECTED
        auto unsorted_evals = msolve.eigenvalues;
        auto unsorted_modes = msolve.modes;
        std::swap(unsorted_evals[0], unsorted_evals[1]);
        std::swap(unsorted_modes[0], unsorted_modes[1]);
        const auto res_unsorted = verify_structural_modal(mp, rho, unsorted_evals, unsorted_modes);
        check(!res_unsorted.passed && !res_unsorted.sorted_positive,
              "Test 15: Modal unsorted eigenvalues REJECTED");

        auto bad_fixed = msolve.modes;
        bad_fixed[0][0] = 1e-4; // clamped left edge DOF 0
        const auto res_fixed = verify_structural_modal(mp, rho, msolve.eigenvalues, bad_fixed);
        check(!res_fixed.passed && res_fixed.max_fixed_dof_err >= 1e-13,
              "Test 16: Modal non-zero fixed DOF REJECTED");
    }

    std::cout << "\nv2 Oracle Test Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
