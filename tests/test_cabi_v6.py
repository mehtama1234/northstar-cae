#!/usr/bin/env python3
"""End-to-end verification tests for NorthStar-CAE v6.0.0 C ABI & Python ctypes SDK."""

from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

from northstar_cae import NorthStarCAE  # noqa: E402


def main() -> int:
    print("=== NorthStar-CAE v6.0.0 C ABI + Python ctypes SDK E2E Test Suite ===")
    cae = NorthStarCAE()

    # 1. Version & ABI checks (backwards-compatible with ABI >= 6)
    ver = cae.version()
    abi = cae.abi_version()
    assert int(ver.split(".")[0]) >= 6, f"Expected version >= 6.0.0, got {ver!r}"
    assert abi >= 6, f"Expected ABI version >= 6, got {abi}"
    print(f"  [PASS] 1. ns_cae_version()={ver}, ns_cae_abi_version()={abi}")

    # 2. 2D Airfoil Vortex-Panel (NACA 0012, alpha=4 deg) via C ABI
    a0012 = cae.solve_airfoil_cl(n_panels=120, camber_m=0.0, camber_p=0.0, thickness_t=0.12, alpha_deg=4.0)
    assert a0012.oracle_pass is True, "NACA 0012 C ABI oracle failed"
    assert len(a0012.Cp) == 120
    assert a0012.vn_residual_inf < 1e-12, f"Airfoil ||v_n||_inf too high: {a0012.vn_residual_inf}"
    assert a0012.kutta_err < 1e-12, f"Airfoil Kutta err too high: {a0012.kutta_err}"
    cl_thin = 2.0 * math.pi * math.sin(math.radians(4.0))
    assert 1.05 * cl_thin < a0012.C_L < 1.15 * cl_thin, f"Unexpected NACA 0012 C_L={a0012.C_L}"
    print(f"  [PASS] 2. ns_cae_airfoil_cl(NACA 0012, 4 deg): C_L={a0012.C_L:.5f}, ||v_n||={a0012.vn_residual_inf:.2e}, Kutta={a0012.kutta_err:.2e}")

    # 3. 2D Cambered Airfoil (NACA 2412, alpha=0 deg & 4 deg) via C ABI
    a2412_0 = cae.solve_airfoil_cl(n_panels=120, camber_m=0.02, camber_p=0.40, thickness_t=0.12, alpha_deg=0.0)
    a2412_4 = cae.solve_airfoil_cl(n_panels=120, camber_m=0.02, camber_p=0.40, thickness_t=0.12, alpha_deg=4.0)
    assert a2412_0.oracle_pass is True and a2412_4.oracle_pass is True
    assert a2412_0.C_L > 0.20, f"Expected positive camber lift at alpha=0, got {a2412_0.C_L}"
    assert a2412_4.C_L > a2412_0.C_L + 0.40
    print(f"  [PASS] 3. ns_cae_airfoil_cl(NACA 2412): C_L(0)={a2412_0.C_L:.5f}, C_L(4)={a2412_4.C_L:.5f}")

    # 4. 2D Acoustic / Ultrasonic NDT Wave Equation via C ABI
    ac = cae.solve_acoustic_wave_2d(nx=128, ny=128, steps=400)
    assert ac.oracle_pass is True, "Acoustic 2D C ABI oracle failed"
    assert len(ac.p) == 128 * 128
    assert ac.energy_err < 1e-12, f"Acoustic symplectic energy err too high: {ac.energy_err}"
    assert ac.bc_err == 0.0, f"Acoustic Dirichlet wall BC err non-zero: {ac.bc_err}"
    assert ac.elapsed_ms > 0.0
    print(f"  [PASS] 4. ns_cae_acoustic_wave_2d(128x128, 400 steps): dE/E={ac.energy_err:.2e}, BC={ac.bc_err:.1e}, {ac.elapsed_ms:.2f} ms")

    # 5. Backwards compatibility check (v5 FSI symbol still callable in v6 library)
    fsi = cae.solve_fsi_channel(n_nodes=65, p_in=50000.0, p_out=0.0, h0=100.0e-6, EI=0.08)
    assert fsi.oracle_pass is True and fsi.residual_inf < 1e-11
    print(f"  [PASS] 5. Backwards-compatible v5 ns_cae_fsi_channel(N=65) passed (res={fsi.residual_inf:.2e})")

    # 6. Invalid argument rejection across v6 C ABI boundary
    bad_caught = 0
    for fn in (
        lambda: cae.solve_airfoil_cl(n_panels=15, alpha_deg=4.0),          # odd panels
        lambda: cae.solve_airfoil_cl(n_panels=8, alpha_deg=4.0),           # too few panels
        lambda: cae.solve_airfoil_cl(n_panels=60, thickness_t=-0.12),      # negative thickness
        lambda: cae.solve_acoustic_wave_2d(nx=8, ny=64, steps=10),         # grid too small
        lambda: cae.solve_acoustic_wave_2d(nx=64, ny=64, steps=0),         # zero steps
    ):
        try:
            fn()
        except ValueError:
            bad_caught += 1
    assert bad_caught == 5, f"Expected 5 ValueErrors, caught {bad_caught}"
    print("  [PASS] 6. All 5 invalid-argument v6 C ABI boundary guards returned non-zero error codes")

    print("Summary: 6 passed, 0 failed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
