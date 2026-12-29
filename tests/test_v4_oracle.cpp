#include "../oracle/cae_v4_oracle.hpp"
#include "../solvers/v10_euler_hllc.hpp"
#include "../solvers/v11_maxwell_fdtd.hpp"
#include "../solvers/v12_nonlinear_fem.hpp"

#include <algorithm>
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
    std::cout << "Running NorthStar-CAE v4.0.0 Adversarial Multiphysics Oracle Test Suite...\n";

    // ========================================================================
    // A. 1D Compressible Euler Sod Shock-Tube Riemann Oracle Tests (1-6)
    // ========================================================================
    {
        const SodProblem prob = make_sod_shock_tube(500, 0.20);
        std::vector<double> rho, rhou, E;
        (void)solve_v10_sod_avx2_muscl_hllc(prob, rho, rhou, E, 0.80);
        const auto res = verify_sod_euler(prob, rho, rhou, E);

        // Test 1: Valid v10 AVX2+OpenMP MUSCL-HLLC solve -> ACCEPTED
        check(res.passed && res.mass_rel_err < 1e-11 && res.momentum_rel_err < 1e-11 &&
                  res.energy_rel_err < 1e-11 && res.l1_rho < 0.01 && res.l1_p < 0.01 &&
                  std::abs(res.p_star - 0.30313) < 1e-4 &&
                  std::abs(res.u_star - 0.92745) < 1e-4,
              "Test 1: Sod Euler v10 MUSCL-HLLC 500-cell solve ACCEPTED (exact Riemann p*=0.30313, u*=0.92745)");

        // Test 2: Negative density injection -> REJECTED
        std::vector<double> rho_neg = rho;
        rho_neg[250] = -0.05;
        const auto res_neg_rho = verify_sod_euler(prob, rho_neg, rhou, E);
        check(!res_neg_rho.passed, "Test 2: Sod Euler negative density REJECTED");

        // Test 3: Negative pressure (corrupted low total energy) -> REJECTED
        std::vector<double> E_neg = E;
        E_neg[250] = 0.01;
        const auto res_neg_p = verify_sod_euler(prob, rho, rhou, E_neg);
        check(!res_neg_p.passed, "Test 3: Sod Euler negative pressure REJECTED");

        // Test 4: Broken mass conservation -> REJECTED
        std::vector<double> rho_mass = rho;
        rho_mass[100] += 0.01;
        const auto res_mass = verify_sod_euler(prob, rho_mass, rhou, E);
        check(!res_mass.passed && res_mass.mass_rel_err >= 1e-11,
              "Test 4: Sod Euler broken mass conservation REJECTED");

        // Test 5: Broken total energy conservation -> REJECTED
        std::vector<double> E_cons = E;
        E_cons[100] += 0.01;
        const auto res_energy = verify_sod_euler(prob, rho, rhou, E_cons);
        check(!res_energy.passed && res_energy.energy_rel_err >= 1e-11,
              "Test 5: Sod Euler broken total energy conservation REJECTED");

        // Test 6: Inaccurate shock (un-evolved initial condition at t=0.20) -> REJECTED
        std::vector<double> rho_ic(500), rhou_ic(500, 0.0), E_ic(500);
        for (int i = 0; i < 500; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * prob.dx();
            const bool left = (x < prob.x0);
            rho_ic[static_cast<std::size_t>(i)] = left ? prob.rho_L : prob.rho_R;
            E_ic[static_cast<std::size_t>(i)] = (left ? prob.p_L : prob.p_R) / (prob.gamma - 1.0);
        }
        const auto res_ic = verify_sod_euler(prob, rho_ic, rhou_ic, E_ic);
        check(!res_ic.passed && res_ic.l1_rho > 0.05,
              "Test 6: Sod Euler inaccurate/un-evolved shock profile REJECTED");
    }

    // ========================================================================
    // B. 2D Electromagnetic Yee-Grid Maxwell FDTD Oracle Tests (7-12)
    // ========================================================================
    {
        // Test 7: Valid v11 AVX2+FMA+OpenMP 2D PEC cavity FDTD -> ACCEPTED
        const MaxwellFdtdProblem cav = make_pec_cavity_fdtd(33, 33, 100, 0.5);
        std::vector<double> Ez, Hx, Hy;
        (void)solve_v11_maxwell_avx2_fdtd(cav, Ez, Hx, Hy);
        const auto res_cav = verify_maxwell_fdtd(cav, Ez, Hx, Hy);
        check(res_cav.passed && res_cav.pec_bc_err_inf == 0.0 &&
                  res_cav.energy_rel_err < 1e-12 && res_cav.cfl_number < res_cav.cfl_limit,
              "Test 7: Maxwell FDTD v11 PEC resonant cavity 33x33 ACCEPTED (energy err < 1e-12)");

        // Test 8: Valid v11 AVX2+FMA+OpenMP 2D heterogeneous dielectric waveguide -> ACCEPTED
        const MaxwellFdtdProblem wg = make_dielectric_waveguide_fdtd(33, 33, 100, 0.5);
        std::vector<double> Ez_w, Hx_w, Hy_w;
        (void)solve_v11_maxwell_avx2_fdtd(wg, Ez_w, Hx_w, Hy_w);
        const auto res_wg = verify_maxwell_fdtd(wg, Ez_w, Hx_w, Hy_w);
        check(res_wg.passed && res_wg.pec_bc_err_inf == 0.0 && res_wg.energy_rel_err < 1e-12,
              "Test 8: Maxwell FDTD v11 dielectric slab waveguide 33x33 ACCEPTED (energy err < 1e-12)");

        // Test 9: Broken PEC wall zero-tangential-E BC -> REJECTED
        std::vector<double> Ez_bc = Ez;
        Ez_bc[cav.idx(16, 0)] = 1e-6;
        const auto res_bc = verify_maxwell_fdtd(cav, Ez_bc, Hx, Hy);
        check(!res_bc.passed && res_bc.pec_bc_err_inf >= 1e-13,
              "Test 9: Maxwell FDTD broken PEC wall tangential-E BC REJECTED");

        // Test 10: Energy-drifting FDTD (artificial numerical damping 2%) -> REJECTED
        std::vector<double> Ez_damp = Ez, Hx_damp = Hx, Hy_damp = Hy;
        for (double& v : Ez_damp) v *= 0.98;
        for (double& v : Hx_damp) v *= 0.98;
        for (double& v : Hy_damp) v *= 0.98;
        const auto res_damp = verify_maxwell_fdtd(cav, Ez_damp, Hx_damp, Hy_damp);
        check(!res_damp.passed && res_damp.energy_rel_err > 0.01,
              "Test 10: Maxwell FDTD energy-drifting / damped solution REJECTED");

        // Test 11: CFL stability violation (c*dt/dx > 1/sqrt(2)) -> REJECTED
        MaxwellFdtdProblem bad_cfl = cav;
        bad_cfl.dt = 0.80 * bad_cfl.dx();
        const auto res_cfl = verify_maxwell_fdtd(bad_cfl, Ez, Hx, Hy);
        check(!res_cfl.passed && res_cfl.cfl_number >= res_cfl.cfl_limit,
              "Test 11: Maxwell FDTD CFL-violating timestep REJECTED");

        // Test 12: NaN injection in Ez -> REJECTED
        std::vector<double> Ez_nan = Ez;
        Ez_nan[cav.idx(10, 10)] = std::numeric_limits<double>::quiet_NaN();
        const auto res_nan = verify_maxwell_fdtd(cav, Ez_nan, Hx, Hy);
        check(!res_nan.passed, "Test 12: Maxwell FDTD NaN field injection REJECTED");
    }

    // ========================================================================
    // C. 2D Total Lagrangian Nonlinear Elasticity FEM Oracle Tests (13-18)
    // ========================================================================
    {
        // Test 13: Trivial zero-load zero-displacement equilibrium -> ACCEPTED
        NonlinearFemProblem zprob = make_nonlinear_cantilever_2d(8, 2, 0.0);
        std::vector<double> u0(static_cast<std::size_t>(zprob.ndof()), 0.0);
        const auto res0 = verify_nonlinear_fem(zprob, u0);
        check(res0.passed && res0.residual_inf == 0.0 && res0.max_fixed_bc_err == 0.0 &&
                  std::abs(res0.min_det_F - 1.0) < 1e-15,
              "Test 13: Nonlinear FEM trivial zero-load equilibrium ACCEPTED");

        // Test 14: Valid v12 Consistent Tangent Newton-Raphson large-deflection solve -> ACCEPTED
        const NonlinearFemProblem prob = make_nonlinear_cantilever_2d(8, 2, -1.0);
        std::vector<double> u_nl, u_lin;
        (void)solve_linear_fem_2d(prob, u_lin);
        (void)solve_v12_nonlinear_fem_newton(prob, u_nl, 8, 1e-12, 20);
        const auto res_nl = verify_nonlinear_fem(prob, u_nl);
        const int tip_mid = prob.node_id(prob.nelx, prob.nely / 2);
        const double lin_uy = u_lin[static_cast<std::size_t>(2 * tip_mid + 1)];
        check(res_nl.passed && res_nl.residual_inf < 1e-10 &&
                  res_nl.max_fixed_bc_err < 1e-13 && res_nl.min_det_F > 0.0 &&
                  std::abs(res_nl.tip_uy) < std::abs(lin_uy) && res_nl.tip_ux < -1e-3,
              "Test 14: Nonlinear FEM v12 Newton-Raphson 8x2 cantilever ACCEPTED (geometric stiffening verified)");

        // Test 15: Non-equilibrated linear small-strain displacement -> REJECTED by nonlinear oracle
        const auto res_lin = verify_nonlinear_fem(prob, u_lin);
        check(!res_lin.passed && res_lin.residual_inf > 1.0,
              "Test 15: Nonlinear FEM linear small-strain solution REJECTED under large deflection");

        // Test 16: Perturbed free displacement (+1e-6 m at tip) -> REJECTED
        std::vector<double> u_pert = u_nl;
        u_pert[static_cast<std::size_t>(2 * tip_mid + 1)] += 1e-6;
        const auto res_pert = verify_nonlinear_fem(prob, u_pert);
        check(!res_pert.passed && res_pert.residual_inf >= 1e-10,
              "Test 16: Nonlinear FEM perturbed free displacement REJECTED");

        // Test 17: Broken fixed-face zero-displacement BC -> REJECTED
        std::vector<double> u_bc = u_nl;
        u_bc[0] = 1e-10;
        const auto res_bc = verify_nonlinear_fem(prob, u_bc);
        check(!res_bc.passed && res_bc.max_fixed_bc_err >= 1e-13,
              "Test 17: Nonlinear FEM broken fixed-face BC REJECTED");

        // Test 18: Inverted element (det(F) <= 0) -> REJECTED
        std::vector<double> u_inv = u_nl;
        const int n_flip = prob.node_id(1, 0);
        u_inv[static_cast<std::size_t>(2 * n_flip)] = -2.0 * prob.dx();
        const auto res_inv = verify_nonlinear_fem(prob, u_inv);
        check(!res_inv.passed && res_inv.min_det_F <= 0.0,
              "Test 18: Nonlinear FEM inverted element (det(F) <= 0) REJECTED");
    }

    std::cout << "\nv4 Oracle Test Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
