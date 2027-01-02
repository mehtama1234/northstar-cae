#include "../oracle/cae_v11_oracle.hpp"
#include "../solvers/v25_j2_plasticity_fem.hpp"
#include "../solvers/v26_joule_electrothermal.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::oracle;
using namespace northstar::solvers;

namespace {

int g_pass = 0;
int g_fail = 0;

void check(bool cond, const std::string& label, const std::string& detail = "") {
    if (cond) {
        ++g_pass;
        std::cout << "  [PASS] " << label;
        if (!detail.empty()) std::cout << " (" << detail << ")";
        std::cout << "\n";
    } else {
        ++g_fail;
        std::cerr << "  [FAIL] " << label;
        if (!detail.empty()) std::cerr << " (" << detail << ")";
        std::cerr << "\n";
    }
}

} // namespace

int main() {
    std::cout << "=== NorthStar-CAE v11.0.0 Frozen Physics Oracle & Adversarial Test Suite ===\n";

    // ========================================================================
    // PART A: v25 2D Plane-Strain von Mises J2 Elasto-Plasticity FEM Tests
    // ========================================================================
    std::cout << "\n[Part A] v25 2D von Mises J2 Elasto-Plasticity FEM\n";

    // 1. Thick-walled pressurized cylinder (Lame-Hill analytical benchmark, H = 0)
    const auto cyl_prob = make_thick_cylinder_j2_2d(
        20, 16, 100.0, 200.0, 165.0, 210000.0, 0.30, 250.0, 0.0);
    std::vector<double> u_cyl;
    std::vector<J2GaussState> gp_cyl;
    const auto st_cyl = solve_v25_j2_plasticity_2d(cyl_prob, u_cyl, gp_cyl, 12, 1.0e-11, 25);
    const auto ver_cyl = verify_j2_plasticity_2d(cyl_prob, u_cyl, gp_cyl);

    check(
        st_cyl.converged && ver_cyl.passed,
        "1. v25 Lame-Hill cylinder (p=165 MPa, H=0) passes frozen v11 oracle",
        "c_fem=" + std::to_string(ver_cyl.plastic_radius_fem_mm) +
            " mm vs c_exact=" + std::to_string(ver_cyl.plastic_radius_exact_mm) +
            " mm, err=" + std::to_string(ver_cyl.plastic_radius_rel_err * 100.0) +
            "%, eq_res=" + std::to_string(ver_cyl.equilibrium_res_inf) +
            ", f_viol=" + std::to_string(ver_cyl.max_yield_violation) +
            ", kt=" + std::to_string(ver_cyl.max_kt_complementarity));
    check(
        ver_cyl.n_plastic_gps > 0 && ver_cyl.n_plastic_gps < ver_cyl.n_total_gps,
        "2. v25 Lame-Hill cylinder exhibits partial elastoplastic yielding",
        std::to_string(ver_cyl.n_plastic_gps) + "/" + std::to_string(ver_cyl.n_total_gps) + " GPs plastic");
    check(
        ver_cyl.plastic_radius_rel_err < 0.03,
        "3. v25 Lame-Hill plastic radius matches analytical solution within < 3%",
        "rel_err=" + std::to_string(ver_cyl.plastic_radius_rel_err * 100.0) + "%");

    // 4. Hardening cylinder (H = 5000 MPa) reduces plastic strain vs H = 0
    const auto cyl_hard = make_thick_cylinder_j2_2d(
        20, 16, 100.0, 200.0, 165.0, 210000.0, 0.30, 250.0, 5000.0);
    std::vector<double> u_hard;
    std::vector<J2GaussState> gp_hard;
    const auto st_hard = solve_v25_j2_plasticity_2d(cyl_hard, u_hard, gp_hard, 12, 1.0e-11, 25);
    const auto ver_hard = verify_j2_plasticity_2d(cyl_hard, u_hard, gp_hard);
    check(
        st_hard.converged && ver_hard.passed &&
            ver_hard.max_eq_plastic_strain < ver_cyl.max_eq_plastic_strain &&
            ver_hard.max_von_mises_MPa > cyl_hard.sigma_y0,
        "4. v25 Isotropic hardening (H=5000 MPa) passes oracle & raises peak von Mises stress",
        "max_vm=" + std::to_string(ver_hard.max_von_mises_MPa) + " MPa, eq_p=" +
            std::to_string(ver_hard.max_eq_plastic_strain));

    // 5. Notched tension plate with localized plasticity
    const auto notch_prob = make_notched_plate_j2_2d(
        16, 20, 50.0, 80.0, 12.0, 185.0, 210000.0, 0.30, 250.0, 5000.0);
    std::vector<double> u_notch;
    std::vector<J2GaussState> gp_notch;
    const auto st_notch = solve_v25_j2_plasticity_2d(notch_prob, u_notch, gp_notch, 12, 1.0e-11, 25);
    const auto ver_notch = verify_j2_plasticity_2d(notch_prob, u_notch, gp_notch);
    check(
        st_notch.converged && ver_notch.passed && ver_notch.n_plastic_gps > 0,
        "5. v25 Notched tension plate passes frozen v11 oracle with localized plastic zone",
        std::to_string(ver_notch.n_plastic_gps) + "/" + std::to_string(ver_notch.n_total_gps) +
            " GPs plastic, eq_res=" + std::to_string(ver_notch.equilibrium_res_inf));

    // 6. Adversarial: Yield-surface violation (inflate stress above yield)
    {
        auto gp_bad = gp_cyl;
        for (auto& g : gp_bad) {
            if (g.eq_plastic_strain > 0.0) {
                for (double& s : g.stress) s *= 1.05;
                break;
            }
        }
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_cyl, gp_bad);
        check(!vbad.passed && vbad.max_yield_violation > 1.0,
              "6. Adversarial v25: yield-surface violation rejected");
    }

    // 7. Adversarial: Negative plastic multiplier delta_gamma < 0
    {
        auto gp_bad = gp_cyl;
        gp_bad[0].delta_gamma = -1.0e-6;
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_cyl, gp_bad);
        check(!vbad.passed && vbad.min_delta_gamma < 0.0,
              "7. Adversarial v25: negative delta_gamma rejected");
    }

    // 8. Adversarial: KT complementarity violation (delta_gamma > 0 on elastic GP)
    {
        auto gp_bad = gp_cyl;
        for (auto& g : gp_bad) {
            if (g.eq_plastic_strain == 0.0) {
                g.delta_gamma = 1.0e-4;
                break;
            }
        }
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_cyl, gp_bad);
        check(!vbad.passed && vbad.max_kt_complementarity > 1.0e-6,
              "8. Adversarial v25: Kuhn-Tucker complementarity violation rejected");
    }

    // 9. Adversarial: Equilibrium perturbation (perturb free DOF displacement)
    {
        auto u_bad = u_cyl;
        u_bad[0] += 1.0e-3;
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_bad, gp_cyl);
        check(!vbad.passed && vbad.max_constitutive_err > 1.0e-6,
              "9. Adversarial v25: displacement/constitutive mismatch rejected");
    }

    // 10. Adversarial: Fixed-BC violation
    {
        auto u_bad = u_cyl;
        const int fixed_dof = cyl_prob.fixed_dofs[0].first;
        u_bad[static_cast<std::size_t>(fixed_dof)] = 1.0e-6;
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_bad, gp_cyl);
        check(!vbad.passed && vbad.max_fixed_bc_err > 1.0e-9,
              "10. Adversarial v25: fixed-BC violation rejected");
    }

    // 11. Adversarial: NaN injection
    {
        auto u_bad = u_cyl;
        u_bad[2] = std::numeric_limits<double>::quiet_NaN();
        const auto vbad = verify_j2_plasticity_2d(cyl_prob, u_bad, gp_cyl);
        check(!vbad.passed && !vbad.all_finite,
              "11. Adversarial v25: NaN displacement rejected");
    }

    // 12. OpenMP 16-case parametric yield/pressure sweep
    {
        const auto sw = solve_v25_parametric_sweep(16, 12, 16, true, 10);
        check(
            sw.passed_cases == 16 && sw.max_eq_res < 1.0e-10 && sw.max_plastic_radius_rel_err < 0.03,
            "12. v25 OpenMP 16-case parametric sweep passes 16/16",
            "max_c_err=" + std::to_string(sw.max_plastic_radius_rel_err * 100.0) +
                "%, max_eq=" + std::to_string(sw.max_eq_res));
    }

    // ========================================================================
    // PART B: v26 2D Coupled Electro-Thermal Joule-Heating PDE Tests
    // ========================================================================
    std::cout << "\n[Part B] v26 2D Coupled Electro-Thermal Joule-Heating PDE\n";

    // 13. 1D Uniform Copper Busbar matching exact nonlinear Kohlrausch dT_max (< 1%)
    const auto bus_1d = make_uniform_busbar_2d(
        128, 16, 0.20, 0.04, 0.002, 0.046, 5.8e7, 0.00393, 390.0, 25.0);
    std::vector<double> V_1d, T_1d;
    const auto st_1d = solve_v26_joule_avx2_omp(bus_1d, V_1d, T_1d, 1.0e-12, 40, 8000);
    const auto ver_1d = verify_joule_electrothermal_2d(bus_1d, V_1d, T_1d, 0.0);
    check(
        st_1d.converged && ver_1d.passed && ver_1d.analytical_dT_rel_err < 0.01,
        "13. v26 1D uniform copper busbar matches exact nonlinear Kohlrausch dT_max (< 1%)",
        "dT=" + std::to_string(ver_1d.dT_max_K) + " K vs exact=" +
            std::to_string(ver_1d.dT_exact_K) + " K, err=" +
            std::to_string(ver_1d.analytical_dT_rel_err * 100.0) + "%, dE=" +
            std::to_string(ver_1d.energy_conservation_rel_err));

    // 14. Constricted 1000 A AI-rack copper busbar: Scalar vs AVX2+OpenMP equivalence < 1e-12
    auto bus_neck = make_constricted_busbar_2d(
        96, 32, 0.20, 0.04, 0.002, 0.062, 0.35, 0.65, 0.50, 5.8e7, 0.00393, 390.0, 25.0);
    std::vector<double> V_s, T_s, V_a, T_a;
    calibrate_v26_voltage_for_current(bus_neck, 1000.0, V_a, T_a);
    const auto st_ns = solve_v26_joule_scalar(bus_neck, V_s, T_s, 1.0e-12, 40, 8000);
    const auto st_na = solve_v26_joule_avx2_omp(bus_neck, V_a, T_a, 1.0e-12, 40, 8000);
    const double sv_diff = detail_v26::fields_rel_diff(bus_neck, V_s, T_s, V_a, T_a);
    const auto ver_ns = verify_joule_electrothermal_2d(bus_neck, V_s, T_s, sv_diff);
    const auto ver_na = verify_joule_electrothermal_2d(bus_neck, V_a, T_a, sv_diff);
    check(
        st_ns.converged && st_na.converged && ver_ns.passed && ver_na.passed &&
            sv_diff < 1.0e-12 && std::abs(ver_na.current_in_A - 1000.0) < 0.05,
        "14. v26 1000 A constricted copper busbar passes oracle & scalar/AVX2 match < 1e-12",
        "I=" + std::to_string(ver_na.current_in_A) + " A, Tmax=" +
            std::to_string(ver_na.T_max_C) + " C, P=" + std::to_string(ver_na.P_joule_W) +
            " W, diff=" + std::to_string(sv_diff));

    // 15. Constriction neck produces strictly higher hotspot temperature than uniform busbar at 1000 A
    auto bus_unif_1k = make_uniform_busbar_2d(
        96, 32, 0.20, 0.04, 0.002, 0.046, 5.8e7, 0.00393, 390.0, 25.0);
    std::vector<double> Vu1, Tu1;
    calibrate_v26_voltage_for_current(bus_unif_1k, 1000.0, Vu1, Tu1);
    const auto ver_u1 = verify_joule_electrothermal_2d(bus_unif_1k, Vu1, Tu1, 0.0);
    check(
        ver_u1.passed && ver_na.T_max_C > ver_u1.T_max_C + 10.0,
        "15. v26 Constriction neck raises hotspot T_max > 10 K above uniform busbar at 1000 A",
        "neck=" + std::to_string(ver_na.T_max_C) + " C vs uniform=" +
            std::to_string(ver_u1.T_max_C) + " C");

    // 16. Adversarial: Current-continuity perturbation
    {
        auto V_bad = V_a;
        V_bad[bus_neck.idx(48, 16)] += 1.0e-5;
        const auto vbad = verify_joule_electrothermal_2d(bus_neck, V_bad, T_a, 0.0);
        check(!vbad.passed && vbad.current_res_inf > 1.0e-6,
              "16. Adversarial v26: electric potential perturbation rejected");
    }

    // 17. Adversarial: Thermal heat-balance / energy-conservation perturbation
    {
        auto T_bad = T_a;
        T_bad[bus_neck.idx(48, 16)] += 0.5;
        const auto vbad = verify_joule_electrothermal_2d(bus_neck, V_a, T_bad, 0.0);
        check(!vbad.passed && vbad.heat_res_inf > 1.0e-5,
              "17. Adversarial v26: temperature perturbation rejected");
    }

    // 18. Adversarial: Scalar-vs-AVX2 mismatch rejected
    {
        const auto vbad = verify_joule_electrothermal_2d(bus_neck, V_a, T_a, 1.0e-9);
        check(!vbad.passed,
              "18. Adversarial v26: scalar-vs-AVX2 mismatch >= 1e-12 rejected");
    }

    // 19. Adversarial: Non-physical sigma(T) denominator <= 0 rejected
    {
        auto T_bad = T_a;
        T_bad[bus_neck.idx(48, 16)] = -500.0; // 1 + 0.00393 * (-525) < 0
        const auto vbad = verify_joule_electrothermal_2d(bus_neck, V_a, T_bad, 0.0);
        check(!vbad.passed && !vbad.all_finite,
              "19. Adversarial v26: negative sigma(T) rejected");
    }

    // 20. Adversarial: NaN injection rejected
    {
        auto V_bad = V_a;
        V_bad[bus_neck.idx(10, 10)] = std::numeric_limits<double>::quiet_NaN();
        const auto vbad = verify_joule_electrothermal_2d(bus_neck, V_bad, T_a, 0.0);
        check(!vbad.passed && !vbad.all_finite,
              "20. Adversarial v26: NaN voltage rejected");
    }

    std::cout << "\nSummary: " << g_pass << " passed, " << g_fail << " failed.\n";
    return (g_fail == 0) ? 0 : 1;
}
