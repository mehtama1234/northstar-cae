#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v8.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v8.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 8)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 8, f"Expected version >= 8.0.0, got {ver!r}"
    assert abi >= 8, f"Expected ABI version >= 8, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. 3D CHT Pin-Fin Cold-Plate (33x33x17, 1000 W) via C ABI
    pin = cae.solve_cht_3d_coldplate(
        nx=33, ny=33, nz=17, has_pin_fins=True, total_power_w=1000.0, mass_flow_kg_s=0.06
    )
    assert pin.oracle_pass is True, "3D CHT Pin-Fin C ABI oracle failed"
    assert len(pin.T) == 33 * 33 * 17
    assert pin.rel_residual_inf < 1e-10, f"3D CHT residual too high: {pin.rel_residual_inf}"
    assert pin.energy_err < 1e-10, f"3D CHT energy balance err too high: {pin.energy_err}"
    assert pin.elapsed_ms > 0.0
    print(
        f"  [PASS] 2. ns_cae_cht_3d_coldplate(33x33x17 Pin-Fin): "
        f"T_max={pin.T_max:.2f}C, res={pin.rel_residual_inf:.2e}, eb={pin.energy_err:.2e}"
    )

    # 3. 3D CHT Flat Baseplate vs Pin-Fin comparison via C ABI
    flat = cae.solve_cht_3d_coldplate(
        nx=33, ny=33, nz=17, has_pin_fins=False, total_power_w=1000.0, mass_flow_kg_s=0.06
    )
    assert flat.oracle_pass is True, "3D CHT Flat Baseplate C ABI oracle failed"
    assert pin.T_max < flat.T_max - 5.0, (
        f"Expected Pin-Fin T_max ({pin.T_max:.2f}C) < Flat ({flat.T_max:.2f}C) - 5C"
    )
    assert abs(pin.T_out_bulk - flat.T_out_bulk) < 1e-6
    print(
        f"  [PASS] 3. Pin-Fin reduces junction T_max by {flat.T_max - pin.T_max:.2f}C "
        f"({flat.T_max:.2f}C -> {pin.T_max:.2f}C) at identical 1000 W & 0.06 kg/s"
    )

    # 4. Coupled 2D Vibro-Acoustic Sweep (baseline 7mm panel, 64 freqs 50-800 Hz) via C ABI
    va_base = cae.solve_vibro_acoustic_sweep(
        nx_e=12, ny_e=9, thickness=0.007, eta_s=0.015, f_min_hz=50.0, f_max_hz=800.0, n_freqs=64
    )
    assert va_base.oracle_pass is True, "Vibro-Acoustic baseline sweep C ABI oracle failed"
    assert len(va_base.spl_db) == 64
    assert va_base.max_rel_res < 1e-11, f"Vibro-Acoustic res too high: {va_base.max_rel_res}"
    assert va_base.elapsed_ms > 0.0
    print(
        f"  [PASS] 4. ns_cae_vibro_acoustic_sweep(baseline 7mm): "
        f"peak={va_base.peak_spl_db:.2f} dB @ {va_base.peak_freq_hz:.1f} Hz, max_res={va_base.max_rel_res:.2e}"
    )

    # 5. Tuned panel stiffness & damping reduces peak SPL via C ABI
    va_tuned = cae.solve_vibro_acoustic_sweep(
        nx_e=12, ny_e=9, thickness=0.011, eta_s=0.06, f_min_hz=50.0, f_max_hz=800.0, n_freqs=64
    )
    assert va_tuned.oracle_pass is True, "Vibro-Acoustic tuned sweep C ABI oracle failed"
    assert va_tuned.max_rel_res < 1e-11
    assert va_tuned.peak_spl_db < va_base.peak_spl_db - 5.0
    print(
        f"  [PASS] 5. Tuned panel (11mm, eta_s=0.06) reduces peak SPL by "
        f"{va_base.peak_spl_db - va_tuned.peak_spl_db:.2f} dB ({va_base.peak_spl_db:.2f} -> {va_tuned.peak_spl_db:.2f} dB)"
    )

    # 6. Backwards compatibility check (v7 buckling & LBM symbols still callable in v8 library)
    col = cae.solve_buckling_column(bc_type=0, n_elems=16, length=2.0, E=210.0e9, I=8.0e-6)
    assert col.oracle_pass is True and col.eigen_rel_res < 1e-11
    pois = cae.solve_lbm_poiseuille_2d(nx=32, ny=32, steps=8000, nu=0.15, u_max=0.05)
    assert pois.oracle_pass is True and pois.l2_err < 1e-4
    print(
        f"  [PASS] 6. Backwards-compatible v7 buckling (P_cr={col.P_cr:.1f} N) & "
        f"LBM Poiseuille (L2={pois.l2_err:.2e}) passed"
    )

    # 7. Invalid argument rejection across v8 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_cht_3d_coldplate(nx=4, ny=33, nz=17),             # nx too small
        lambda: cae.solve_cht_3d_coldplate(nx=33, ny=33, nz=17, total_power_w=-10.0),
        lambda: cae.solve_cht_3d_coldplate(nx=33, ny=33, nz=17, mass_flow_kg_s=0.0),
        lambda: cae.solve_vibro_acoustic_sweep(nx_e=2, ny_e=9),             # nx_e too small
        lambda: cae.solve_vibro_acoustic_sweep(thickness=-0.005),           # negative thickness
        lambda: cae.solve_vibro_acoustic_sweep(f_min_hz=500.0, f_max_hz=100.0),  # inverted range
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 6, f"Expected 6 ValueErrors, caught {bad_caught}"
    print("  [PASS] 7. All 6 invalid-argument v8 C ABI boundary guards returned non-zero error codes")

    print("Summary: 7 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
