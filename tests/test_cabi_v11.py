#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v11.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v11.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI v11 checks
    ver = cae.version()
    abi = cae.abi_version()
    assert ver == "11.0.0", f"Expected version 11.0.0, got {ver!r}"
    assert abi == 11, f"Expected ABI version 11, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. v25 2D von Mises J2 Elasto-Plasticity FEM (Lame-Hill cylinder, p=165 MPa, H=0)
    j2 = cae.solve_j2_plasticity_2d(
        nr=20, ntheta=16, r_inner_mm=100.0, r_outer_mm=200.0,
        pressure_MPa=165.0, sigma_y0_MPa=250.0, H_MPa=0.0,
    )
    assert j2.oracle_pass is True, "v25 J2 Plasticity C ABI oracle failed"
    assert j2.equilibrium_res < 1e-10
    assert j2.max_yield_violation <= 1e-11
    c_err = abs(j2.plastic_radius_fem_mm - j2.plastic_radius_exact_mm) / j2.plastic_radius_exact_mm
    assert c_err < 0.03, f"Lame-Hill plastic radius rel err too high: {c_err}"
    assert j2.max_eq_plastic_strain > 0.0 and j2.elapsed_ms > 0.0
    print(
        f"  [PASS] 2. ns_cae_j2_plasticity_2d(20x16, p=165 MPa): "
        f"c_fem={j2.plastic_radius_fem_mm:.2f}/{j2.plastic_radius_exact_mm:.2f} mm "
        f"(err={c_err*100:.2f}%), eq={j2.equilibrium_res:.2e}, f_viol={j2.max_yield_violation:.2e}"
    )

    # 3. v25 Isotropic Hardening (H = 5000 MPa) raises peak von Mises stress & lowers plastic strain
    j2_h = cae.solve_j2_plasticity_2d(
        nr=20, ntheta=16, r_inner_mm=100.0, r_outer_mm=200.0,
        pressure_MPa=165.0, sigma_y0_MPa=250.0, H_MPa=5000.0,
    )
    assert j2_h.oracle_pass is True
    assert j2_h.max_von_mises_MPa > j2.sigma_y0_MPa
    assert j2_h.max_eq_plastic_strain < j2.max_eq_plastic_strain
    print(
        f"  [PASS] 3. Hardening physics (H=5000 MPa): max_vm={j2_h.max_von_mises_MPa:.2f} MPa, "
        f"eq_p={j2_h.max_eq_plastic_strain:.4e} < {j2.max_eq_plastic_strain:.4e}"
    )

    # 4. v26 2D Coupled Electro-Thermal 1000 A Uniform Copper Busbar (Kohlrausch check)
    et_u = cae.solve_joule_electrothermal_2d(
        nx=96, ny=24, has_constriction=False, target_current_A=1000.0, alpha_T=0.00393,
    )
    assert et_u.oracle_pass is True, "v26 Uniform Busbar C ABI oracle failed"
    assert len(et_u.V) == 96 * 24 and len(et_u.T) == 96 * 24
    assert abs(et_u.current_A - 1000.0) < 0.05
    assert et_u.current_res < 1e-11 and et_u.heat_res < 1e-10 and et_u.energy_err < 1e-10
    print(
        f"  [PASS] 4. ns_cae_joule_electrothermal_2d(uniform 1000 A): "
        f"I={et_u.current_A:.2f} A, Tmax={et_u.T_max_C:.2f} C, P={et_u.P_joule_W:.2f} W, "
        f"dE={et_u.energy_err:.2e}"
    )

    # 5. v26 1000 A Constricted Busbar hotspot exceeds uniform busbar by > 10 K
    et_c = cae.solve_joule_electrothermal_2d(
        nx=96, ny=32, has_constriction=True, target_current_A=1000.0, alpha_T=0.00393,
    )
    assert et_c.oracle_pass is True, "v26 Constricted Busbar C ABI oracle failed"
    assert abs(et_c.current_A - 1000.0) < 0.05
    assert et_c.energy_err < 1e-10
    assert et_c.T_max_C > et_u.T_max_C + 10.0
    print(
        f"  [PASS] 5. ns_cae_joule_electrothermal_2d(constricted 1000 A): "
        f"Tmax={et_c.T_max_C:.2f} C (+{et_c.T_max_C - et_u.T_max_C:.2f} K vs uniform), "
        f"P={et_c.P_joule_W:.2f} W, dE={et_c.energy_err:.2e}"
    )

    # 6. Backwards compatibility check (v10 Natural Convection & 3D Elastodynamics still callable)
    nc = cae.solve_natural_convection_2d(nx=41, ny=41, Ra=1.0e3, Pr=0.71)
    assert nc.oracle_pass is True and abs(nc.nu_avg - 1.118) / 1.118 <= 0.03
    el = cae.solve_elastodynamics_3d(nx=24, ny=24, nz=24, steps=50, E_Pa=69.0e9, nu=0.33, rho=2700.0)
    assert el.oracle_pass is True and el.energy_drift < 1e-11
    print(
        f"  [PASS] 6. Backwards-compatible v10 Natural Convection (Nu={nc.nu_avg:.4f}) & "
        f"3D Elastodynamics (cP={el.c_P_measured:.1f} m/s) passed"
    )

    # 7. Invalid argument rejection across v11 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_j2_plasticity_2d(nr=4, ntheta=16),            # nr too small
        lambda: cae.solve_j2_plasticity_2d(r_inner_mm=200.0, r_outer_mm=100.0),  # r_outer <= r_inner
        lambda: cae.solve_j2_plasticity_2d(pressure_MPa=250.0, H_MPa=0.0),       # exceeds limit pressure
        lambda: cae.solve_joule_electrothermal_2d(nx=8, ny=16),         # nx too small
        lambda: cae.solve_joule_electrothermal_2d(target_current_A=-10.0),       # negative current
        lambda: cae.solve_joule_electrothermal_2d(alpha_T=-0.01),       # negative alpha_T
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 6, f"Expected 6 ValueErrors, caught {bad_caught}"
    print("  [PASS] 7. All 6 invalid-argument v11 C ABI boundary guards returned non-zero error codes")

    print("Summary: 7 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
