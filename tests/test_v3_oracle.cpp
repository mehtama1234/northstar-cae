#include "../oracle/cae_v3_oracle.hpp"
#include "../solvers/v7_cht_coldplate.hpp"
#include "../solvers/v8_elasticity_3d_hex8.hpp"
#include "../solvers/v9_helmholtz_waveguide.hpp"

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
    std::cout << "Running NorthStar-CAE v3.0.0 Adversarial Multiphysics Oracle Test Suite...\n";

    // ========================================================================
    // A. 2D Conjugate Heat Transfer (CHT) Verifier Tests (1-6)
    // ========================================================================
    {
        // Test 1: Exact isothermal zero-flux CHT field (q_bottom = 0, T = T_in) -> ACCEPTED
        ChtProblem iso = make_ai_coldplate_cht(17, 17, 0.8);
        std::fill(iso.q_bottom.begin(), iso.q_bottom.end(), 0.0);
        std::vector<double> T_iso(iso.k.size(), iso.T_in);
        const auto res_iso = verify_cht_pde(iso, T_iso);
        check(res_iso.passed && res_iso.residual_inf == 0.0 && res_iso.energy_balance_rel_err == 0.0,
              "Test 1: CHT exact isothermal zero-flux field ACCEPTED");

        // Test 2: Valid v7 AVX2+OpenMP BiCGSTAB solve on 33x33 1000W cold plate -> ACCEPTED
        const ChtProblem prob = make_ai_coldplate_cht(33, 33, 0.8);
        std::vector<double> T33;
        (void)solve_v7_cht_avx2_bicgstab(prob, T33, 5e-13, 300);
        const auto res33 = verify_cht_pde(prob, T33);
        check(res33.passed && res33.residual_inf < 1e-12 &&
                  res33.energy_balance_rel_err < 1e-11 &&
                  std::abs(res33.q_in_watts - 1000.0) < 1e-9,
              "Test 2: CHT v7 BiCGSTAB 33x33 1000W cold plate ACCEPTED (energy balance < 1e-11)");

        // Test 3: Perturbed temperature field (+1e-5 K at single node) -> REJECTED
        std::vector<double> T_pert = T33;
        T_pert[prob.idx(16, 16)] += 1e-5;
        const auto res_pert = verify_cht_pde(prob, T_pert);
        check(!res_pert.passed && res_pert.residual_inf >= 1e-12,
              "Test 3: CHT perturbed interior temperature REJECTED");

        // Test 4: Broken global energy balance (perturb outlet column by +0.5 K) -> REJECTED
        std::vector<double> T_eb = T33;
        for (int j = 0; j < prob.ny; ++j) {
            T_eb[prob.idx(prob.nx - 1, j)] += 0.5;
        }
        const auto res_eb = verify_cht_pde(prob, T_eb);
        check(!res_eb.passed && res_eb.energy_balance_rel_err >= 1e-11,
              "Test 4: CHT broken advective energy balance REJECTED");

        // Test 5: Non-physical negative conductivity -> REJECTED
        ChtProblem bad_k = prob;
        bad_k.k[bad_k.idx(5, 5)] = -1.0;
        const auto res_badk = verify_cht_pde(bad_k, T33);
        check(!res_badk.passed, "Test 5: CHT negative conductivity REJECTED");

        // Test 6: NaN injection in T -> REJECTED
        std::vector<double> T_nan = T33;
        T_nan[prob.idx(10, 10)] = std::numeric_limits<double>::quiet_NaN();
        const auto res_nan = verify_cht_pde(prob, T_nan);
        check(!res_nan.passed, "Test 6: CHT NaN temperature injection REJECTED");
    }

    // ========================================================================
    // B. 3D 8-Node Hexahedral (H8) Linear Elasticity Verifier Tests (7-11)
    // ========================================================================
    {
        const auto prob = make_cantilever_bracket_3d(8, 4, 4, -100.0);
        std::vector<double> u;
        (void)solve_v8_hex8_avx2_pcg(prob, u, 1e-11, 2000);
        const auto res = verify_hex8_elasticity(prob, u);

        // Test 7: Valid v8 3D Hex8 PCG solve -> ACCEPTED
        check(res.passed && res.residual_inf < 1e-10 &&
                  res.max_fixed_bc_err < 1e-13 && res.compliance > 0.0 &&
                  res.max_von_mises_pa > 0.0,
              "Test 7: 3D Hex8 v8 PCG 8x4x4 cantilever ACCEPTED (res < 1e-10, von Mises > 0)");

        // Test 8: Perturbed free displacement u (+1e-9 m at tip) -> REJECTED
        std::vector<double> u_pert = u;
        const int tip_node = prob.node_id(prob.nelx, prob.nely / 2, prob.nelz / 2);
        u_pert[static_cast<std::size_t>(3 * tip_node + 1)] += 1e-9;
        const auto res_pert = verify_hex8_elasticity(prob, u_pert);
        check(!res_pert.passed && res_pert.residual_inf >= 1e-10,
              "Test 8: 3D Hex8 perturbed free displacement REJECTED");

        // Test 9: Broken fixed-face BC (u[0] != 0 on clamped x=0 face) -> REJECTED
        std::vector<double> u_bc = u;
        u_bc[0] = 1e-10;
        const auto res_bc = verify_hex8_elasticity(prob, u_bc);
        check(!res_bc.passed && res_bc.max_fixed_bc_err >= 1e-13,
              "Test 9: 3D Hex8 broken fixed-face zero-displacement BC REJECTED");

        // Test 10: Zero displacement field (non-positive compliance) -> REJECTED
        std::vector<double> u_zero(u.size(), 0.0);
        const auto res_zero = verify_hex8_elasticity(prob, u_zero);
        check(!res_zero.passed && res_zero.compliance <= 0.0,
              "Test 10: 3D Hex8 zero displacement field REJECTED");

        // Test 11: NaN injection in displacement -> REJECTED
        std::vector<double> u_nan = u;
        u_nan[static_cast<std::size_t>(3 * tip_node)] = std::numeric_limits<double>::quiet_NaN();
        const auto res_nan = verify_hex8_elasticity(prob, u_nan);
        check(!res_nan.passed, "Test 11: 3D Hex8 NaN displacement injection REJECTED");
    }

    // ========================================================================
    // C. 2D RF/Acoustic Waveguide Helmholtz Verifier Tests (12-16)
    // ========================================================================
    {
        // Test 12: Trivial zero field (f=0, g_in=0, E=0) -> ACCEPTED
        HelmholtzProblem zprob = make_rf_waveguide_helmholtz(17, 17, 10.0);
        std::fill(zprob.f_re.begin(), zprob.f_re.end(), 0.0);
        std::fill(zprob.f_im.begin(), zprob.f_im.end(), 0.0);
        std::fill(zprob.g_in_re.begin(), zprob.g_in_re.end(), 0.0);
        std::fill(zprob.g_in_im.begin(), zprob.g_in_im.end(), 0.0);
        std::vector<double> Er0(zprob.f_re.size(), 0.0), Ei0(zprob.f_im.size(), 0.0);
        const auto res0 = verify_helmholtz_2d(zprob, Er0, Ei0);
        check(res0.passed && res0.residual_inf == 0.0 && res0.bc_err_inf == 0.0,
              "Test 12: Helmholtz exact trivial zero field ACCEPTED");

        // Test 13: Valid v9 Shifted-Laplacian BiCGSTAB solve on 33x33 waveguide -> ACCEPTED
        const HelmholtzProblem hprob = make_rf_waveguide_helmholtz(33, 33, 10.0);
        std::vector<double> Er, Ei;
        (void)solve_v9_helmholtz_shifted_laplacian_bicgstab(hprob, Er, Ei, 5e-13, 300);
        const auto hres = verify_helmholtz_2d(hprob, Er, Ei);
        check(hres.passed && hres.residual_inf < 1e-12 &&
                  hres.bc_err_inf < 1e-12 && hres.outlet_power > 0.0,
              "Test 13: Helmholtz v9 Shifted-Laplacian BiCGSTAB 33x33 waveguide ACCEPTED");

        // Test 14: Perturbed interior field E_re (+1e-6) -> REJECTED
        std::vector<double> Er_pert = Er;
        Er_pert[hprob.idx(16, 16)] += 1e-6;
        const auto hres_pert = verify_helmholtz_2d(hprob, Er_pert, Ei);
        check(!hres_pert.passed && hres_pert.residual_inf >= 1e-12,
              "Test 14: Helmholtz perturbed interior field REJECTED");

        // Test 15: Broken PEC wall / Dirichlet inlet BC -> REJECTED
        std::vector<double> Er_bc = Er;
        Er_bc[hprob.idx(10, 0)] = 1e-6;
        const auto hres_bc = verify_helmholtz_2d(hprob, Er_bc, Ei);
        check(!hres_bc.passed && hres_bc.bc_err_inf >= 1e-12,
              "Test 15: Helmholtz broken PEC wall Dirichlet BC REJECTED");

        // Test 16: NaN injection in E_im -> REJECTED
        std::vector<double> Ei_nan = Ei;
        Ei_nan[hprob.idx(12, 12)] = std::numeric_limits<double>::quiet_NaN();
        const auto hres_nan = verify_helmholtz_2d(hprob, Er, Ei_nan);
        check(!hres_nan.passed, "Test 16: Helmholtz NaN field injection REJECTED");
    }

    std::cout << "\nv3 Oracle Test Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
