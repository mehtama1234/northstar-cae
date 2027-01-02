#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v9.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v9.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 9)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 9, f"Expected version >= 9.0.0, got {ver!r}"
    assert abi >= 9, f"Expected ABI version >= 9, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. 3D Magnetostatics (25x25x25, 1,000 A DC Busbar Loop) via C ABI
    mag = cae.solve_magnetostatics_3d(nx=25, ny=25, nz=25, current_A=1000.0, box_L_m=0.24)
    assert mag.oracle_pass is True, "3D Magnetostatics C ABI oracle failed"
    assert len(mag.Bz) == 25 * 25 * 25
    assert mag.poisson_rel_res < 1e-10, f"Poisson residual too high: {mag.poisson_rel_res}"
    assert mag.div_B_err < 1e-12, f"div B error too high: {mag.div_B_err}"
    assert mag.energy_err < 1e-6, f"Magnetic energy err too high: {mag.energy_err}"
    assert mag.inductance_H > 0.0 and mag.energy_B > 0.0 and mag.elapsed_ms > 0.0
    print(
        f"  [PASS] 2. ns_cae_magnetostatics_3d(25x25x25, 1000A): "
        f"L={mag.inductance_H*1e9:.2f} nH, res={mag.poisson_rel_res:.2e}, "
        f"divB={mag.div_B_err:.2e}, dU={mag.energy_err:.2e}"
    )

    # 3. Current linearity check (2,000 A -> identical L, 4x magnetic energy)
    mag2 = cae.solve_magnetostatics_3d(nx=17, ny=17, nz=17, current_A=2000.0, box_L_m=0.24)
    mag1 = cae.solve_magnetostatics_3d(nx=17, ny=17, nz=17, current_A=1000.0, box_L_m=0.24)
    assert mag1.oracle_pass is True and mag2.oracle_pass is True
    assert abs(mag2.inductance_H - mag1.inductance_H) / mag1.inductance_H < 1e-10
    assert abs(mag2.energy_B / mag1.energy_B - 4.0) < 1e-9
    print(
        f"  [PASS] 3. Current linearity verified: L(2000A)=L(1000A)={mag1.inductance_H*1e9:.2f} nH, "
        f"U(2000A)/U(1000A)={mag2.energy_B/mag1.energy_B:.6f}"
    )

    # 4. 2D LEFM Fracture Mechanics (a/W=0.30, 50x60 Q4 FEM) via C ABI
    fr30 = cae.solve_fracture_j_integral(
        a_over_W=0.30, nx=50, ny=60, sigma_0_Pa=25.0e6, K_IC_Pa=60.0e6
    )
    assert fr30.oracle_pass is True, "2D LEFM Fracture a/W=0.30 C ABI oracle failed"
    assert len(fr30.J_rings) == 3
    assert fr30.eq_res < 1e-11, f"Equilibrium residual too high: {fr30.eq_res}"
    assert fr30.J_path_spread < 0.05, f"J-integral path spread too high: {fr30.J_path_spread}"
    ki_err = abs(fr30.KI_MPa_sqrt_m - fr30.KI_exact_MPa_sqrt_m) / fr30.KI_exact_MPa_sqrt_m
    assert ki_err < 0.05, f"KI relative error too high: {ki_err}"
    assert fr30.safety_factor > 1.0 and fr30.paris_cycles > 1000.0
    print(
        f"  [PASS] 4. ns_cae_fracture_j_integral(a/W=0.30): "
        f"KI={fr30.KI_MPa_sqrt_m:.3f} vs exact={fr30.KI_exact_MPa_sqrt_m:.3f} MPa*sqrt(m) "
        f"(err={ki_err*100:.2f}%), J_spread={fr30.J_path_spread*100:.3f}%, "
        f"SF={fr30.safety_factor:.2f}, Nf={fr30.paris_cycles:.0f}"
    )

    # 5. Monotonic fracture crack-length progression (a/W=0.20 vs 0.40) via C ABI
    fr20 = cae.solve_fracture_j_integral(a_over_W=0.20, nx=50, ny=60)
    fr40 = cae.solve_fracture_j_integral(a_over_W=0.40, nx=50, ny=60)
    assert fr20.oracle_pass is True and fr40.oracle_pass is True
    assert fr20.KI_MPa_sqrt_m < fr30.KI_MPa_sqrt_m < fr40.KI_MPa_sqrt_m
    assert fr20.safety_factor > fr30.safety_factor > fr40.safety_factor
    assert fr20.paris_cycles > fr30.paris_cycles > fr40.paris_cycles > 0.0
    print(
        f"  [PASS] 5. Crack-length monotonicity: KI({fr20.KI_MPa_sqrt_m:.2f} -> "
        f"{fr30.KI_MPa_sqrt_m:.2f} -> {fr40.KI_MPa_sqrt_m:.2f} MPa*sqrt(m)), "
        f"Nf({fr20.paris_cycles:.0f} -> {fr30.paris_cycles:.0f} -> {fr40.paris_cycles:.0f})"
    )

    # 6. Backwards compatibility check (v8 3D CHT & vibro-acoustics still callable in v9 library)
    cht = cae.solve_cht_3d_coldplate(nx=17, ny=17, nz=9, has_pin_fins=True)
    assert cht.oracle_pass is True and cht.rel_residual_inf < 1e-10
    va = cae.solve_vibro_acoustic_sweep(nx_e=8, ny_e=6, n_freqs=16)
    assert va.oracle_pass is True and va.max_rel_res < 1e-11
    print(
        f"  [PASS] 6. Backwards-compatible v8 3D CHT (T_max={cht.T_max:.2f}C) & "
        f"Vibro-Acoustics (peak={va.peak_spl_db:.2f} dB) passed"
    )

    # 7. Invalid argument rejection across v9 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_magnetostatics_3d(nx=5, ny=25, nz=25),         # nx too small
        lambda: cae.solve_magnetostatics_3d(current_A=-100.0),           # negative current
        lambda: cae.solve_magnetostatics_3d(box_L_m=0.0),                # zero box size
        lambda: cae.solve_fracture_j_integral(a_over_W=0.05),            # a/W too small
        lambda: cae.solve_fracture_j_integral(nx=10, ny=60),             # nx too small
        lambda: cae.solve_fracture_j_integral(sigma_0_Pa=-5.0e6),        # negative stress
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 6, f"Expected 6 ValueErrors, caught {bad_caught}"
    print("  [PASS] 7. All 6 invalid-argument v9 C ABI boundary guards returned non-zero error codes")

    print("Summary: 7 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
