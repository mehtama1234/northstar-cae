#include "../oracle/cae_v7_oracle.hpp"
#include "../solvers/v17_lbm_karman.hpp"
#include "../solvers/v18_buckling_eigen.hpp"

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
    std::cout << "=== NorthStar-CAE v7.0.0 Frozen Oracle Adversarial & Positive Test Suite ===\n";

    // ------------------------------------------------------------------------
    // Part A: D2Q9 LBM Navier-Stokes Poiseuille & Karman Oracle Tests (1-9)
    // ------------------------------------------------------------------------
    const LbmPoiseuilleProblem pois = make_lbm_poiseuille(32, 32, 8000, 0.15, 0.05);
    std::vector<double> rho_sc, ux_sc, uy_sc;
    std::vector<double> rho_vx, ux_vx, uy_vx;
    (void)solve_v0_lbm_poiseuille_scalar_aos(pois, rho_sc, ux_sc, uy_sc);
    (void)solve_v17_lbm_poiseuille_avx2_omp(pois, rho_vx, ux_vx, uy_vx);
    const auto ver_pois_sc = verify_lbm_poiseuille(pois, rho_sc, ux_sc, uy_sc);
    const auto ver_pois_vx = verify_lbm_poiseuille(pois, rho_vx, ux_vx, uy_vx);

    double pois_diff = 0.0;
    for (std::size_t k = 0; k < ux_sc.size(); ++k) {
        pois_diff = std::max(pois_diff, std::abs(ux_sc[k] - ux_vx[k]));
    }
    check(ver_pois_sc.passed && ver_pois_vx.passed &&
              ver_pois_vx.l2_rel_err < 1e-4 &&
              ver_pois_vx.linf_rel_err < 1e-4 &&
              ver_pois_vx.mass_rel_err < 1e-13 &&
              pois_diff < 1e-13,
          "1. Valid D2Q9 LBM Poiseuille (scalar AoS & AVX2+OMP SoA) matches parabola & mass < 1e-13");

    // 2. Poiseuille mass-drift rejected
    {
        auto rho_bad = rho_vx;
        for (double& r : rho_bad) r *= 1.0001;
        const auto v = verify_lbm_poiseuille(pois, rho_bad, ux_vx, uy_vx);
        check(!v.passed && v.mass_rel_err > 1e-5,
              "2. LBM Poiseuille mass conservation drift rejected");
    }

    // 3. Poiseuille distorted parabolic profile rejected
    {
        auto ux_bad = ux_vx;
        ux_bad[ux_bad.size() / 2] *= 1.05;
        const auto v = verify_lbm_poiseuille(pois, rho_vx, ux_bad, uy_vx);
        check(!v.passed && v.linf_rel_err > 1e-2,
              "3. LBM Poiseuille distorted velocity profile rejected");
    }

    // 4. Poiseuille NaN rejected
    {
        auto ux_nan = ux_vx;
        ux_nan[10] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_lbm_poiseuille(pois, rho_vx, ux_nan, uy_vx);
        check(!v.passed, "4. LBM Poiseuille NaN velocity rejected");
    }

    // 5. Valid Re=100 Circular-Cylinder Karman Vortex Street accepted
    const LbmKarmanProblem karman = make_lbm_karman_re100(240, 64, 7000, 3000);
    std::vector<double> k_rho, k_ux, k_uy, k_cd, k_cl;
    (void)solve_v17_lbm_karman_avx2_omp(karman, k_rho, k_ux, k_uy, k_cd, k_cl);
    const auto ver_karman = verify_lbm_karman(karman, k_rho, k_ux, k_uy, k_cd, k_cl);
    std::cout << "    [info] Karman Re=100: St=" << ver_karman.strouhal
              << " Cd=" << ver_karman.cd_mean
              << " Cl_rms=" << ver_karman.cl_rms
              << " Cl_min=" << ver_karman.cl_min
              << " Cl_max=" << ver_karman.cl_max
              << " crossings=" << ver_karman.zero_crossings << "\n";
    check(ver_karman.passed &&
              ver_karman.strouhal >= 0.14 && ver_karman.strouhal <= 0.22 &&
              ver_karman.cd_mean > 0.0 &&
              ver_karman.cl_rms > 0.02,
          "5. Valid Re=100 Karman vortex street accepted (St in [0.14, 0.22], Cd>0, oscillating Cl)");

    // 6. Non-oscillating (steady zero-lift) Karman history rejected
    {
        std::vector<double> cl_flat(k_cl.size(), 0.0);
        const auto v = verify_lbm_karman(karman, k_rho, k_ux, k_uy, k_cd, cl_flat);
        check(!v.passed, "6. Non-oscillating (zero-lift) Karman wake rejected");
    }

    // 7. Negative drag coefficient rejected
    {
        auto cd_neg = k_cd;
        for (double& c : cd_neg) c = -std::abs(c);
        const auto v = verify_lbm_karman(karman, k_rho, k_ux, k_uy, cd_neg, k_cl);
        check(!v.passed, "7. Unphysical negative drag coefficient rejected");
    }

    // 8. Non-zero velocity inside solid cylinder obstacle rejected
    {
        auto ux_leak = k_ux;
        const int ci = static_cast<int>(karman.cx);
        const int cj = static_cast<int>(karman.cy);
        ux_leak[static_cast<std::size_t>(cj) * static_cast<std::size_t>(karman.nx) + static_cast<std::size_t>(ci)] = 0.05;
        const auto v = verify_lbm_karman(karman, k_rho, ux_leak, k_uy, k_cd, k_cl);
        check(!v.passed && v.solid_vel_inf >= 0.05,
              "8. Non-zero velocity inside solid cylinder obstacle rejected");
    }

    // 9. Wrong LBM field vector size rejected
    {
        auto rho_short = rho_vx;
        rho_short.pop_back();
        const auto v = verify_lbm_poiseuille(pois, rho_short, ux_vx, uy_vx);
        check(!v.passed, "9. Wrong LBM density vector size rejected");
    }

    // ------------------------------------------------------------------------
    // Part B: Structural Buckling Eigenvalue Oracle Tests (10-18)
    // ------------------------------------------------------------------------
    const BucklingColumnProblem col_pp = make_euler_column(ColumnBC::PinnedPinned, 16);
    std::vector<double> phi_pp;
    const auto st_pp = solve_v18_column_buckling(col_pp, phi_pp, 3);
    const auto ver_pp = verify_buckling_column(col_pp, st_pp.critical_loads[0], phi_pp);
    check(st_pp.converged && ver_pp.passed &&
              ver_pp.eigen_rel_res < 1e-11 &&
              ver_pp.analytical_rel_err < 1e-4,
          "10. Valid Pinned-Pinned Euler column (K=1.0) accepted (<1e-11 res, <1e-4 Euler err)");

    const BucklingColumnProblem col_ff = make_euler_column(ColumnBC::FixedFree, 16);
    std::vector<double> phi_ff;
    const auto st_ff = solve_v18_column_buckling(col_ff, phi_ff, 3);
    const auto ver_ff = verify_buckling_column(col_ff, st_ff.critical_loads[0], phi_ff);
    check(st_ff.converged && ver_ff.passed &&
              ver_ff.eigen_rel_res < 1e-11 &&
              ver_ff.analytical_rel_err < 1e-4,
          "11. Valid Fixed-Free Cantilever column (K=2.0) accepted (<1e-11 res, <1e-4 Euler err)");

    const BucklingColumnProblem col_fx = make_euler_column(ColumnBC::FixedFixed, 16);
    std::vector<double> phi_fx;
    const auto st_fx = solve_v18_column_buckling(col_fx, phi_fx, 3);
    const auto ver_fx = verify_buckling_column(col_fx, st_fx.critical_loads[0], phi_fx);
    check(st_fx.converged && ver_fx.passed &&
              ver_fx.eigen_rel_res < 1e-11 &&
              ver_fx.analytical_rel_err < 1e-4,
          "12. Valid Fixed-Fixed Euler column (K=0.5) accepted (<1e-11 res, <1e-4 Euler err)");

    // 13. Valid Simply-Supported Kirchhoff Square Plate (6x6 BFS C^1 elements)
    const BucklingPlateProblem plate = make_kirchhoff_square_plate(6, 1.0, 0.01, 210.0e9, 0.30);
    std::vector<double> phi_pl;
    const auto st_pl = solve_v18_plate_buckling(plate, phi_pl, 3);
    const auto ver_pl = verify_buckling_plate(plate, st_pl.critical_loads[0], phi_pl);
    std::cout << "    [info] Kirchhoff 6x6 plate: N_cr=" << st_pl.critical_loads[0]
              << " exact=" << plate.exact_kirchhoff_ncr()
              << " rel_err=" << ver_pl.analytical_rel_err
              << " eig_res=" << ver_pl.eigen_rel_res << "\n";
    check(st_pl.converged && ver_pl.passed &&
              ver_pl.eigen_rel_res < 1e-11 &&
              ver_pl.analytical_rel_err < 1e-2,
          "13. Valid Simply-Supported Kirchhoff square plate accepted (<1e-11 res, <1e-2 N_cr err)");

    // 14. Tampered buckling eigenvalue rejected
    {
        const auto v = verify_buckling_column(col_pp, st_pp.critical_loads[0] * 1.02, phi_pp);
        check(!v.passed && v.eigen_rel_res > 1e-3,
              "14. Tampered buckling critical load (+2%) rejected");
    }

    // 15. Perturbed buckling mode shape rejected
    {
        auto phi_bad = phi_pp;
        phi_bad[phi_bad.size() / 2] += 0.1;
        const auto v = verify_buckling_column(col_pp, st_pp.critical_loads[0], phi_bad);
        check(!v.passed && v.eigen_rel_res > 1e-3,
              "15. Perturbed buckling eigenvector rejected");
    }

    // 16. Negative/zero buckling load rejected
    {
        const auto v = verify_buckling_column(col_pp, -st_pp.critical_loads[0], phi_pp);
        check(!v.passed, "16. Negative buckling critical load rejected");
    }

    // 17. Zero eigenvector rejected
    {
        std::vector<double> phi_zero(phi_pp.size(), 0.0);
        const auto v = verify_buckling_column(col_pp, st_pp.critical_loads[0], phi_zero);
        check(!v.passed, "17. Trivial zero buckling eigenvector rejected");
    }

    // 18. NaN in buckling eigenvector rejected
    {
        auto phi_nan = phi_pl;
        phi_nan[5] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_buckling_plate(plate, st_pl.critical_loads[0], phi_nan);
        check(!v.passed, "18. NaN in Kirchhoff plate buckling eigenvector rejected");
    }

    std::cout << "Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
