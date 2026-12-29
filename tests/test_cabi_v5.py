#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v5.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v5.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 5)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 5, f"Expected version >= 5.0.0, got {ver!r}"
    assert abi >= 5, f"Expected ABI version >= 5, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. 2D Thermal Multigrid via C ABI
    th = cae.solve_thermal_2d(nx=65, ny=65, tol=1e-12)
    assert th.oracle_pass is True, "Thermal C ABI oracle failed"
    assert len(th.T) == 65 * 65
    assert th.residual_inf < 1e-12, f"Thermal residual too high: {th.residual_inf}"
    assert th.T_max > 25.0 and math.isfinite(th.T_max)
    assert th.elapsed_ms > 0.0
    print(f"  [PASS] 2. ns_cae_thermal_mg_2d(65x65): T_max={th.T_max:.2f} C, res={th.residual_inf:.2e}, {th.elapsed_ms:.2f} ms")

    # 3. 1D Compressible Euler Sod Shock-Tube via C ABI
    sod = cae.solve_euler_sod_1d(n_cells=400, t_final=0.20)
    assert sod.oracle_pass is True, "Euler Sod C ABI oracle failed"
    assert len(sod.rho) == 400 and len(sod.p) == 400 and len(sod.u) == 400
    assert min(sod.rho) > 0.0 and min(sod.p) > 0.0
    assert sod.mass_err < 1e-11, f"Mass conservation err too high: {sod.mass_err}"
    assert sod.l1_rho < 0.015, f"L1(rho) too high: {sod.l1_rho}"
    print(f"  [PASS] 3. ns_cae_euler_sod_1d(N=400): mass_err={sod.mass_err:.2e}, L1(rho)={sod.l1_rho:.5f}, {sod.elapsed_ms:.2f} ms")

    # 4. 2D Maxwell Yee FDTD via C ABI
    em = cae.solve_maxwell_fdtd_2d(nx=64, ny=64, steps=100)
    assert em.oracle_pass is True, "Maxwell FDTD C ABI oracle failed"
    assert len(em.Ez) == 64 * 64
    assert em.energy_err < 1e-6, f"FDTD energy err too high: {em.energy_err}"
    print(f"  [PASS] 4. ns_cae_maxwell_fdtd_2d(64x64, 100 steps): energy_err={em.energy_err:.2e}, {em.elapsed_ms:.2f} ms")

    # 5. 1D Coupled FSI Micro-Channel via C ABI
    fsi = cae.solve_fsi_channel(n_nodes=129, p_in=50000.0, p_out=0.0, h0=100.0e-6, EI=0.08)
    assert fsi.oracle_pass is True, "FSI channel C ABI oracle failed"
    assert len(fsi.w) == 129 and len(fsi.p) == 129 and len(fsi.h) == 129
    assert min(fsi.h) > 0.0
    assert fsi.residual_inf < 1e-11, f"FSI residual too high: {fsi.residual_inf}"
    assert fsi.iterations > 0 and fsi.iterations < 40
    assert abs(fsi.p[0] - 50000.0) < 1e-9 and abs(fsi.p[-1] - 0.0) < 1e-9
    print(f"  [PASS] 5. ns_cae_fsi_channel(N=129): iters={fsi.iterations}, w_max={max(fsi.w)*1e6:.2f} um, res={fsi.residual_inf:.2e}, {fsi.elapsed_ms:.2f} ms")

    # 6. Invalid argument rejection across C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_thermal_2d(nx=2, ny=65),
        lambda: cae.solve_euler_sod_1d(n_cells=5, t_final=0.20),
        lambda: cae.solve_maxwell_fdtd_2d(nx=4, ny=64, steps=10),
        lambda: cae.solve_fsi_channel(n_nodes=3, p_in=50000.0, p_out=0.0, h0=100e-6, EI=0.08),
        lambda: cae.solve_fsi_channel(n_nodes=65, p_in=50000.0, p_out=0.0, h0=-1e-4, EI=0.08),
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 5, f"Expected 5 ValueErrors, caught {bad_caught}"
    print("  [PASS] 6. All 5 invalid-argument C ABI boundary guards returned non-zero error codes")

    print("Summary: 6 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
