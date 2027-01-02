#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v7.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v7.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 7)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 7, f"Expected version >= 7.0.0, got {ver!r}"
    assert abi >= 7, f"Expected ABI version >= 7, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. D2Q9 LBM Poiseuille Channel Flow via C ABI
    pois = cae.solve_lbm_poiseuille_2d(nx=32, ny=32, steps=8000, nu=0.15, u_max=0.05)
    assert pois.oracle_pass is True, "LBM Poiseuille C ABI oracle failed"
    assert len(pois.ux) == 32 * 32
    assert pois.l2_err < 1e-4, f"LBM Poiseuille L2 err too high: {pois.l2_err}"
    assert pois.mass_err < 1e-13, f"LBM Poiseuille mass err too high: {pois.mass_err}"
    assert pois.mlups > 0.0 and pois.elapsed_ms > 0.0
    print(f"  [PASS] 2. ns_cae_lbm_poiseuille_2d(32x32): L2={pois.l2_err:.2e}, mass={pois.mass_err:.2e}, {pois.mlups:.1f} MLUPS")

    # 3. D2Q9 LBM Karman Vortex Street (Re=100) via C ABI
    kar = cae.solve_lbm_karman_2d(nx=240, ny=64, steps=7000, transient_steps=3000)
    assert kar.oracle_pass is True, "LBM Karman C ABI oracle failed"
    assert 0.14 <= kar.strouhal <= 0.22, f"Unexpected Strouhal number: {kar.strouhal}"
    assert kar.cd_mean > 0.0 and kar.cl_rms > 0.02
    assert kar.mlups > 0.0 and kar.elapsed_ms > 0.0
    print(f"  [PASS] 3. ns_cae_lbm_karman_2d(240x64, Re=100): St={kar.strouhal:.4f}, Cd={kar.cd_mean:.3f}, Cl_rms={kar.cl_rms:.3f}, {kar.mlups:.1f} MLUPS")

    # 4. Euler-Bernoulli Column Buckling (all 3 BCs: K=1.0, K=2.0, K=0.5) via C ABI
    for bc_type, label in ((0, "Pinned-Pinned"), (1, "Fixed-Free"), (2, "Fixed-Fixed")):
        col = cae.solve_buckling_column(bc_type=bc_type, n_elems=16, length=2.0, E=210.0e9, I=8.0e-6)
        assert col.oracle_pass is True, f"Column buckling BC={label} C ABI oracle failed"
        assert col.eigen_rel_res < 1e-11, f"Column eigen residual too high: {col.eigen_rel_res}"
        assert col.analytical_rel_err < 1e-4, f"Column Euler err too high: {col.analytical_rel_err}"
    print("  [PASS] 4. ns_cae_buckling_column(K=1.0, 2.0, 0.5) all <1e-11 residual & <1e-4 Euler err")

    # 5. Simply-Supported Kirchhoff Square Plate Buckling via C ABI
    pl = cae.solve_buckling_plate(n_elems=6, side=1.0, thickness=0.01, E=210.0e9, nu=0.30)
    assert pl.oracle_pass is True, "Kirchhoff plate buckling C ABI oracle failed"
    assert pl.eigen_rel_res < 1e-11, f"Plate eigen residual too high: {pl.eigen_rel_res}"
    assert pl.analytical_rel_err < 1e-2, f"Plate N_cr err too high: {pl.analytical_rel_err}"
    print(f"  [PASS] 5. ns_cae_buckling_plate(6x6 BFS): N_cr={pl.N_cr:.1f} N/m (err={pl.analytical_rel_err:.2e}, res={pl.eigen_rel_res:.2e})")

    # 6. Backwards compatibility check (v6 airfoil & acoustic symbols still callable in v7 library)
    af = cae.solve_airfoil_cl(n_panels=120, camber_m=0.0, camber_p=0.0, thickness_t=0.12, alpha_deg=4.0)
    assert af.oracle_pass is True and af.vn_residual_inf < 1e-12
    ac = cae.solve_acoustic_wave_2d(nx=64, ny=64, steps=100)
    assert ac.oracle_pass is True and ac.energy_err < 1e-12
    print(f"  [PASS] 6. Backwards-compatible v6 airfoil (C_L={af.C_L:.4f}) & acoustic (dE/E={ac.energy_err:.2e}) passed")

    # 7. Invalid argument rejection across v7 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_lbm_poiseuille_2d(nx=2, ny=32, steps=100),       # nx too small
        lambda: cae.solve_lbm_poiseuille_2d(nx=32, ny=32, nu=-0.1),        # negative nu
        lambda: cae.solve_lbm_karman_2d(nx=20, ny=64, steps=1000),         # nx too small
        lambda: cae.solve_buckling_column(bc_type=9, n_elems=16),          # invalid BC
        lambda: cae.solve_buckling_plate(n_elems=1, side=1.0),             # too few elems
        lambda: cae.solve_buckling_plate(n_elems=6, nu=0.55),              # invalid Poisson ratio
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 6, f"Expected 6 ValueErrors, caught {bad_caught}"
    print("  [PASS] 7. All 6 invalid-argument v7 C ABI boundary guards returned non-zero error codes")

    print("Summary: 7 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
