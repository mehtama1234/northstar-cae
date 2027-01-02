#include "../oracle/cae_v8_oracle.hpp"
#include "../solvers/v19_3d_cht_coldplate.hpp"
#include "../solvers/v20_vibro_acoustics.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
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
    std::cout << "=== NorthStar-CAE v8.0.0 Frozen Oracle Adversarial & Positive Test Suite ===\n";

    // ------------------------------------------------------------------------
    // Part A: 3D Conjugate Heat Transfer (CHT) Cold-Plate Oracle Tests (1-9)
    // ------------------------------------------------------------------------
    const Cht3DProblem cht_pin = make_cht3d_coldplate(33, 33, 17, true, 1000.0, 0.06);
    std::vector<double> T_pin;
    const auto st_pin = solve_v19_cht3d_avx2_bicgstab(cht_pin, T_pin, 1e-11, 2000);
    const auto ver_pin = verify_cht3d_pde(cht_pin, T_pin, 1e-10, 1e-10);
    std::cout << "    [info] v19 3D Pin-Fin (33x33x17): iters=" << st_pin.iterations
              << " time=" << st_pin.elapsed_ms << "ms"
              << " rel_res=" << ver_pin.rel_residual_inf
              << " eb_err=" << ver_pin.energy_balance_rel_err
              << " T_max=" << ver_pin.T_max << "C"
              << " T_out=" << ver_pin.T_out_bulk << "C\n";

    check(ver_pin.passed &&
              ver_pin.rel_residual_inf < 1e-11 &&
              ver_pin.energy_balance_rel_err < 1e-11 &&
              ver_pin.monotonic,
          "1. Valid 3D Pin-Fin CHT (33x33x17) passes oracle (res<1e-11, energy<1e-11, monotonic)");

    // 2. Scalar GS vs AVX2+OMP BiCGSTAB agreement on 17x17x9 grid
    {
        const Cht3DProblem small = make_cht3d_coldplate(17, 17, 9, true, 1000.0, 0.06);
        std::vector<double> T_gs, T_avx;
        (void)solve_v0_cht3d_scalar_gs(small, T_gs, 1e-11, 60000);
        (void)solve_v19_cht3d_avx2_bicgstab(small, T_avx, 1e-11, 2000);
        const auto v_gs = verify_cht3d_pde(small, T_gs, 1e-10, 1e-10);
        const auto v_avx = verify_cht3d_pde(small, T_avx, 1e-10, 1e-10);
        double max_diff = 0.0;
        for (std::size_t i = 0; i < T_gs.size(); ++i) {
            max_diff = std::max(max_diff, std::abs(T_gs[i] - T_avx[i]));
        }
        check(v_gs.passed && v_avx.passed && max_diff < 1e-7,
              "2. Scalar GS (v0) and AVX2+OMP BiCGSTAB (v19) match on 3D CHT");
    }

    // 3. Flat Baseplate vs 3D Pin-Fin Cold-Plate comparison
    {
        const Cht3DProblem cht_flat = make_cht3d_coldplate(33, 33, 17, false, 1000.0, 0.06);
        std::vector<double> T_flat;
        (void)solve_v19_cht3d_avx2_bicgstab(cht_flat, T_flat, 1e-11, 2000);
        const auto ver_flat = verify_cht3d_pde(cht_flat, T_flat, 1e-10, 1e-10);
        std::cout << "    [info] v19 Flat Baseplate (33x33x17): T_max=" << ver_flat.T_max
                  << "C vs Pin-Fin T_max=" << ver_pin.T_max
                  << "C (delta=" << (ver_flat.T_max - ver_pin.T_max) << "C)\n";
        check(ver_flat.passed &&
                  ver_pin.T_max < ver_flat.T_max - 5.0 &&
                  std::abs(ver_flat.T_out_bulk - ver_pin.T_out_bulk) < 1e-6,
              "3. 3D Pin-Fin reduces junction T_max vs Flat Baseplate at identical 1000W & mass flow");
    }

    // 4. Adversarial: single-cell temperature perturbation rejected
    {
        auto T_bad = T_pin;
        T_bad[cht_pin.idx(16, 16, 2)] += 1e-4;
        const auto v = verify_cht3d_pde(cht_pin, T_bad, 1e-10, 1e-10);
        check(!v.passed && v.rel_residual_inf > 1e-6,
              "4. 3D CHT single-cell temperature perturbation rejected");
    }

    // 5. Adversarial: uniform shift breaking energy conservation rejected
    {
        auto T_shift = T_pin;
        for (double& t : T_shift) t += 0.1;
        const auto v = verify_cht3d_pde(cht_pin, T_shift, 1e-10, 1e-10);
        check(!v.passed && v.energy_balance_rel_err > 1e-2,
              "5. 3D CHT broken global energy balance rejected");
    }

    // 6. Adversarial: sub-inlet temperature (monotonicity violation) rejected
    {
        auto T_cold = T_pin;
        T_cold[cht_pin.idx(1, 1, 1)] = cht_pin.T_in - 0.5;
        const auto v = verify_cht3d_pde(cht_pin, T_cold, 1e-10, 1e-10);
        check(!v.passed && !v.monotonic,
              "6. 3D CHT unphysical T < T_inlet monotonicity violation rejected");
    }

    // 7. Adversarial: constant ambient T = T_in rejected
    {
        std::vector<double> T_const(cht_pin.n_cells(), cht_pin.T_in);
        const auto v = verify_cht3d_pde(cht_pin, T_const, 1e-10, 1e-10);
        check(!v.passed, "7. 3D CHT trivial constant temperature field rejected");
    }

    // 8. Adversarial: NaN temperature rejected
    {
        auto T_nan = T_pin;
        T_nan[42] = std::numeric_limits<double>::quiet_NaN();
        const auto v = verify_cht3d_pde(cht_pin, T_nan, 1e-10, 1e-10);
        check(!v.passed, "8. 3D CHT NaN temperature rejected");
    }

    // 9. Adversarial: wrong vector size rejected
    {
        std::vector<double> T_short(100, cht_pin.T_in);
        const auto v = verify_cht3d_pde(cht_pin, T_short, 1e-10, 1e-10);
        check(!v.passed, "9. 3D CHT mismatched vector size rejected");
    }

    // ------------------------------------------------------------------------
    // Part B: Coupled 2D Vibro-Acoustic Cavity-Plate Oracle Tests (10-18)
    // ------------------------------------------------------------------------
    const VibroAcousticProblem va_base = make_vibro_acoustic_cavity(12, 9, 0.007, 0.015, 0.005);
    const VibroAcousticMatrices mat_base = assemble_vibro_acoustic_matrices(va_base);

    // 10. Uncoupled analytical resonance frequencies f_1 (plate) and f_11 (cavity)
    {
        double f1_num = 0.0, f11_num = 0.0;
        compute_v20_uncoupled_modes(va_base, mat_base, f1_num, f11_num);
        const auto mver = verify_vibro_acoustic_modes(va_base, f1_num, f11_num, 1e-4);
        std::cout << "    [info] v20 Uncoupled modes: plate f1=" << f1_num
                  << " Hz (exact=" << mver.plate_f1_exact << ", err=" << mver.plate_f1_rel_err
                  << "), cavity f11=" << f11_num
                  << " Hz (exact=" << mver.cavity_f11_exact << ", err=" << mver.cavity_f11_rel_err
                  << ")\n";
        check(mver.passed && mver.plate_f1_rel_err < 1e-4 && mver.cavity_f11_rel_err < 1e-4,
              "10. Uncoupled analytical plate f_1 & 2D cavity f_11 match < 1e-4");
    }

    // 11. Undamped (eta_s=0, eta_f=0) coupled harmonic solve
    {
        const VibroAcousticProblem va_undamp = make_vibro_acoustic_cavity(12, 9, 0.007, 0.0, 0.0);
        const VibroAcousticMatrices mat_undamp = assemble_vibro_acoustic_matrices(va_undamp);
        const auto sol = solve_v20_vibro_acoustic_single(va_undamp, mat_undamp, 300.0);
        const auto ver = verify_vibro_acoustic_harmonic(va_undamp, mat_undamp, 300.0, sol.u, sol.p, sol.spl_db);
        check(ver.passed && ver.coupled_rel_res < 1e-11 && ver.interface_energy_rel_err < 1e-10,
              "11. Undamped coupled vibro-acoustic solve (300 Hz) passes oracle (<1e-11 res)");
    }

    // 12. Damped coupled harmonic solve near mode-splitting frequency (428 Hz)
    const auto sol_428 = solve_v20_vibro_acoustic_single(va_base, mat_base, 428.0);
    const auto ver_428 = verify_vibro_acoustic_harmonic(va_base, mat_base, 428.0, sol_428.u, sol_428.p, sol_428.spl_db);
    std::cout << "    [info] v20 Coupled 428 Hz: rel_res=" << ver_428.coupled_rel_res
              << " pwr_err=" << ver_428.power_balance_rel_err
              << " if_err=" << ver_428.interface_energy_rel_err
              << " SPL=" << ver_428.spl_db << " dB\n";
    check(ver_428.passed &&
              ver_428.coupled_rel_res < 1e-11 &&
              ver_428.power_balance_rel_err < 1e-10 &&
              ver_428.interface_energy_rel_err < 1e-10,
          "12. Damped coupled vibro-acoustic solve (428 Hz) passes residual & power balance");

    // 13. Betti-Maxwell vibro-acoustic reciprocity
    {
        std::complex<double> p_b{0.0, 0.0}, u_a{0.0, 0.0};
        solve_v20_reciprocity_pair(va_base, mat_base, 360.0, 5, 220, p_b, u_a);
        double rec_err = 1.0;
        const bool rec_ok = verify_vibro_acoustic_reciprocity(p_b, u_a, rec_err, 1e-10);
        std::cout << "    [info] v20 Betti-Maxwell reciprocity err=" << rec_err << "\n";
        check(rec_ok && rec_err < 1e-11,
              "13. Exact Betti-Maxwell structural-acoustic reciprocity verified (<1e-11)");
    }

    // 14. Tuned panel stiffness & damping reduces peak SPL across 50-800 Hz sweep
    {
        const auto sw_base = solve_v20_vibro_acoustic_sweep(va_base, mat_base, 50.0, 800.0, 64, true);
        const VibroAcousticProblem va_tuned = make_vibro_acoustic_cavity(12, 9, 0.011, 0.06, 0.005);
        const VibroAcousticMatrices mat_tuned = assemble_vibro_acoustic_matrices(va_tuned);
        const auto sw_tuned = solve_v20_vibro_acoustic_sweep(va_tuned, mat_tuned, 50.0, 800.0, 64, true);
        std::cout << "    [info] v20 Sweep (64 freqs): baseline peak=" << sw_base.peak_spl_db
                  << " dB @ " << sw_base.peak_freq_hz << " Hz, tuned peak=" << sw_tuned.peak_spl_db
                  << " dB @ " << sw_tuned.peak_freq_hz << " Hz (reduction="
                  << (sw_base.peak_spl_db - sw_tuned.peak_spl_db) << " dB)\n";
        check(sw_base.all_oracle_pass && sw_tuned.all_oracle_pass &&
                  sw_base.max_coupled_rel_res < 1e-11 && sw_tuned.max_coupled_rel_res < 1e-11 &&
                  sw_tuned.peak_spl_db < sw_base.peak_spl_db - 5.0,
              "14. Tuned panel stiffness & damping reduces peak cavity SPL (>5 dB) with all 64 freqs passing");
    }

    // 15. Adversarial: uncoupled guess (p = 0) rejected
    {
        std::vector<std::complex<double>> p_zero(sol_428.p.size(), {0.0, 0.0});
        const auto v = verify_vibro_acoustic_harmonic(va_base, mat_base, 428.0, sol_428.u, p_zero);
        check(!v.passed && v.coupled_rel_res > 1e-3,
              "15. Vibro-acoustic uncoupled zero-pressure guess rejected");
    }

    // 16. Adversarial: perturbed structural displacement u rejected
    {
        auto u_bad = sol_428.u;
        u_bad[3] *= 1.001;
        const auto v = verify_vibro_acoustic_harmonic(va_base, mat_base, 428.0, u_bad, sol_428.p);
        check(!v.passed && v.coupled_rel_res > 1e-5,
              "16. Vibro-acoustic perturbed structural displacement u rejected");
    }

    // 17. Adversarial: perturbed acoustic pressure p rejected
    {
        auto p_bad = sol_428.p;
        p_bad[10] += std::complex<double>(0.01, -0.01);
        const auto v = verify_vibro_acoustic_harmonic(va_base, mat_base, 428.0, sol_428.u, p_bad);
        check(!v.passed && v.coupled_rel_res > 1e-6,
              "17. Vibro-acoustic perturbed acoustic pressure p rejected");
    }

    // 18. Adversarial: spoofed SPL & NaN pressure rejected
    {
        const auto v_spl = verify_vibro_acoustic_harmonic(
            va_base, mat_base, 428.0, sol_428.u, sol_428.p, sol_428.spl_db + 0.5);
        auto p_nan = sol_428.p;
        p_nan[5] = {std::numeric_limits<double>::quiet_NaN(), 0.0};
        const auto v_nan = verify_vibro_acoustic_harmonic(va_base, mat_base, 428.0, sol_428.u, p_nan);
        check(!v_spl.passed && !v_nan.passed,
              "18. Vibro-acoustic spoofed SPL and NaN pressure rejected");
    }

    std::cout << "Summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
