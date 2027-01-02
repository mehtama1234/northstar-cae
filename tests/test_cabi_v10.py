#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v10.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v10.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 10)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 10, f"Expected version >= 10.0.0, got {ver!r}"
    assert abi >= 10, f"Expected ABI version >= 10, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. 2D Natural Convection Boussinesq Cavity (Ra=1e4, 65x65, Pr=0.71) via C ABI
    nc4 = cae.solve_natural_convection_2d(nx=65, ny=65, Ra=1.0e4, Pr=0.71)
    assert nc4.oracle_pass is True, "2D Natural Convection Ra=1e4 C ABI oracle failed"
    assert len(nc4.theta) == 65 * 65 and len(nc4.psi) == 65 * 65
    assert nc4.poisson_res < 1e-9
    assert nc4.vorticity_res < 1e-8
    assert nc4.energy_res < 1e-8
    nu_bal = abs(nc4.nu_hot - nc4.nu_cold) / nc4.nu_hot
    nu_err = abs(nc4.nu_avg - 2.243) / 2.243
    assert nu_bal < 1e-4, f"Nu heat-flux balance too high: {nu_bal}"
    assert nu_err <= 0.03, f"De Vahl Davis Ra=1e4 Nu err too high: {nu_err}"
    print(
        f"  [PASS] 2. ns_cae_natural_convection_2d(65x65, Ra=1e4): "
        f"Nu={nc4.nu_avg:.4f} (ref=2.243, err={nu_err*100:.2f}%), "
        f"|psi|max={nc4.psi_max:.4f}, dNu={nu_bal:.2e}"
    )

    # 3. Monotonic Rayleigh progression (Ra=1e3 vs Ra=1e4) via C ABI
    nc3 = cae.solve_natural_convection_2d(nx=41, ny=41, Ra=1.0e3, Pr=0.71)
    assert nc3.oracle_pass is True
    assert nc3.nu_avg < nc4.nu_avg and nc3.psi_max < nc4.psi_max
    assert abs(nc3.nu_avg - 1.118) / 1.118 <= 0.03
    print(
        f"  [PASS] 3. Rayleigh monotonicity: Nu(1e3)={nc3.nu_avg:.4f} < Nu(1e4)={nc4.nu_avg:.4f}, "
        f"|psi|max({nc3.psi_max:.3f} < {nc4.psi_max:.3f})"
    )

    # 4. 3D Elastodynamics Staggered-Grid Wave Solver (Aluminum 6061-T6, 32x32x32, 200 steps)
    el_al = cae.solve_elastodynamics_3d(
        nx=32, ny=32, nz=32, steps=200, E_Pa=69.0e9, nu=0.33, rho=2700.0
    )
    assert el_al.oracle_pass is True, "3D Elastodynamics Aluminum C ABI oracle failed"
    assert len(el_al.vx) == 32 * 32 * 32
    cp_err = abs(el_al.c_P_measured - el_al.c_P_exact) / el_al.c_P_exact
    cs_err = abs(el_al.c_S_measured - el_al.c_S_exact) / el_al.c_S_exact
    assert cp_err < 0.03 and cs_err < 0.03
    assert el_al.energy_drift < 1e-11
    assert el_al.mcells_per_sec > 0.0 and el_al.elapsed_ms > 0.0
    print(
        f"  [PASS] 4. ns_cae_elastodynamics_3d(Al 32^3, 200 steps): "
        f"cP={el_al.c_P_measured:.1f}/{el_al.c_P_exact:.1f} m/s ({cp_err*100:.2f}%), "
        f"cS={el_al.c_S_measured:.1f}/{el_al.c_S_exact:.1f} m/s ({cs_err*100:.2f}%), "
        f"dE={el_al.energy_drift:.2e}, {el_al.mcells_per_sec:.1f} Mcells/s"
    )

    # 5. 3D Elastodynamics Structural Steel verification via C ABI
    el_st = cae.solve_elastodynamics_3d(
        nx=32, ny=32, nz=32, steps=100, E_Pa=210.0e9, nu=0.30, rho=7850.0
    )
    assert el_st.oracle_pass is True
    assert el_st.energy_drift < 1e-11
    print(
        f"  [PASS] 5. ns_cae_elastodynamics_3d(Steel 32^3): "
        f"cP={el_st.c_P_measured:.1f} m/s, cS={el_st.c_S_measured:.1f} m/s, dE={el_st.energy_drift:.2e}"
    )

    # 6. Backwards compatibility check (v9 3D Magnetostatics & 2D Fracture still callable in v10 library)
    mag = cae.solve_magnetostatics_3d(nx=17, ny=17, nz=17, current_A=1000.0, box_L_m=0.24)
    assert mag.oracle_pass is True and mag.poisson_rel_res < 1e-10
    fr = cae.solve_fracture_j_integral(a_over_W=0.30, nx=40, ny=48)
    assert fr.oracle_pass is True and fr.eq_res < 1e-11
    print(
        f"  [PASS] 6. Backwards-compatible v9 3D Magnetostatics (L={mag.inductance_H*1e9:.1f} nH) & "
        f"2D Fracture (KI={fr.KI_MPa_sqrt_m:.2f} MPa*sqrt(m)) passed"
    )

    # 7. Invalid argument rejection across v10 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_natural_convection_2d(nx=9, ny=41),             # nx too small
        lambda: cae.solve_natural_convection_2d(Ra=-1e4),                 # negative Ra
        lambda: cae.solve_natural_convection_2d(Pr=0.0),                  # zero Pr
        lambda: cae.solve_elastodynamics_3d(nx=8, ny=32, nz=32),          # nx too small
        lambda: cae.solve_elastodynamics_3d(steps=1),                     # steps too small
        lambda: cae.solve_elastodynamics_3d(nu=0.50),                     # incompressible nu >= 0.499
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 6, f"Expected 6 ValueErrors, caught {bad_caught}"
    print("  [PASS] 7. All 6 invalid-argument v10 C ABI boundary guards returned non-zero error codes")

    print("Summary: 7 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
