"""NorthStar-CAE v11.0.0 — Zero-Dependency Python ctypes SDK for libnorthstar_cae.so."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
import os
from pathlib import Path
from typing import List, Optional


def _default_library_path() -> Path:
    env_path = os.environ.get("NORTHSTAR_CAE_LIB")
    if env_path:
        return Path(env_path)
    repo_root = Path(__file__).resolve().parent.parent.parent
    return repo_root / "lib" / "libnorthstar_cae.so"


@dataclass
class Thermal2DResult:
    nx: int
    ny: int
    T: List[float]
    residual_inf: float
    T_max: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class EulerSodResult:
    n_cells: int
    t_final: float
    rho: List[float]
    p: List[float]
    u: List[float]
    mass_err: float
    l1_rho: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class MaxwellFdtdResult:
    nx: int
    ny: int
    steps: int
    Ez: List[float]
    energy_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class FsiChannelResult:
    n_nodes: int
    w: List[float]
    p: List[float]
    h: List[float]
    residual_inf: float
    iterations: int
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class AirfoilPanelResult:
    n_panels: int
    alpha_deg: float
    Cp: List[float]
    C_L: float
    vn_residual_inf: float
    kutta_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class AcousticWave2DResult:
    nx: int
    ny: int
    steps: int
    p: List[float]
    energy_err: float
    bc_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class LbmPoiseuilleResult:
    nx: int
    ny: int
    steps: int
    ux: List[float]
    l2_err: float
    mass_err: float
    mlups: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class LbmKarmanResult:
    nx: int
    ny: int
    steps: int
    strouhal: float
    cd_mean: float
    cl_rms: float
    mlups: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class BucklingColumnResult:
    bc_type: int
    n_elems: int
    P_cr: float
    P_cr_exact: float
    eigen_rel_res: float
    analytical_rel_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class BucklingPlateResult:
    n_elems: int
    N_cr: float
    N_cr_exact: float
    eigen_rel_res: float
    analytical_rel_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class Cht3DResult:
    nx: int
    ny: int
    nz: int
    has_pin_fins: bool
    T: List[float]
    T_max: float
    T_out_bulk: float
    rel_residual_inf: float
    energy_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class VibroAcousticSweepResult:
    nx_e: int
    ny_e: int
    thickness: float
    eta_s: float
    f_min_hz: float
    f_max_hz: float
    n_freqs: int
    spl_db: List[float]
    peak_spl_db: float
    peak_freq_hz: float
    max_rel_res: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class Magnetostatics3DResult:
    nx: int
    ny: int
    nz: int
    current_A: float
    box_L_m: float
    Bz: List[float]
    inductance_H: float
    energy_B: float
    poisson_rel_res: float
    div_B_err: float
    energy_err: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class Fracture2DResult:
    a_over_W: float
    nx: int
    ny: int
    sigma_0_Pa: float
    K_IC_Pa: float
    J_rings: List[float]
    KI_MPa_sqrt_m: float
    KI_exact_MPa_sqrt_m: float
    J_path_spread: float
    safety_factor: float
    paris_cycles: float
    eq_res: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class NaturalConvection2DResult:
    nx: int
    ny: int
    Ra: float
    Pr: float
    theta: List[float]
    psi: List[float]
    nu_hot: float
    nu_cold: float
    nu_avg: float
    psi_max: float
    poisson_res: float
    vorticity_res: float
    energy_res: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class Elastodynamics3DResult:
    nx: int
    ny: int
    nz: int
    steps: int
    E_Pa: float
    nu: float
    rho: float
    vx: List[float]
    c_P_measured: float
    c_S_measured: float
    c_P_exact: float
    c_S_exact: float
    energy_drift: float
    mcells_per_sec: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class J2Plasticity2DResult:
    nr: int
    ntheta: int
    r_inner_mm: float
    r_outer_mm: float
    pressure_MPa: float
    sigma_y0_MPa: float
    H_MPa: float
    max_von_mises_MPa: float
    max_eq_plastic_strain: float
    plastic_radius_fem_mm: float
    plastic_radius_exact_mm: float
    equilibrium_res: float
    max_yield_violation: float
    elapsed_ms: float
    oracle_pass: bool


@dataclass
class JouleElectroThermal2DResult:
    nx: int
    ny: int
    has_constriction: bool
    target_current_A: float
    alpha_T: float
    V: List[float]
    T: List[float]
    current_A: float
    P_joule_W: float
    T_max_C: float
    current_res: float
    heat_res: float
    energy_err: float
    elapsed_ms: float
    oracle_pass: bool


class NorthStarCAE:
    """Zero-dependency ctypes wrapper around libnorthstar_cae.so."""

    def __init__(self, lib_path: Optional[Path | str] = None) -> None:
        path = Path(lib_path) if lib_path is not None else _default_library_path()
        if not path.is_file():
            raise FileNotFoundError(f"NorthStar-CAE shared library not found at: {path}")
        self._lib = ctypes.CDLL(str(path))
        self._bind_signatures()

    def _bind_signatures(self) -> None:
        c_dbl_p = ctypes.POINTER(ctypes.c_double)
        c_int_p = ctypes.POINTER(ctypes.c_int)

        self._lib.ns_cae_version.argtypes = []
        self._lib.ns_cae_version.restype = ctypes.c_char_p

        self._lib.ns_cae_abi_version.argtypes = []
        self._lib.ns_cae_abi_version.restype = ctypes.c_int

        self._lib.ns_cae_thermal_mg_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_thermal_mg_2d.restype = ctypes.c_int

        self._lib.ns_cae_euler_sod_1d.argtypes = [
            ctypes.c_int, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_euler_sod_1d.restype = ctypes.c_int

        self._lib.ns_cae_maxwell_fdtd_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int,
            c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_maxwell_fdtd_2d.restype = ctypes.c_int

        self._lib.ns_cae_fsi_channel.argtypes = [
            ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_fsi_channel.restype = ctypes.c_int

        self._lib.ns_cae_airfoil_cl.argtypes = [
            ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_airfoil_cl.restype = ctypes.c_int

        self._lib.ns_cae_acoustic_wave_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_acoustic_wave_2d.restype = ctypes.c_int

        self._lib.ns_cae_lbm_poiseuille_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_lbm_poiseuille_2d.restype = ctypes.c_int

        self._lib.ns_cae_lbm_karman_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_lbm_karman_2d.restype = ctypes.c_int

        self._lib.ns_cae_buckling_column.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_buckling_column.restype = ctypes.c_int

        self._lib.ns_cae_buckling_plate.argtypes = [
            ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_buckling_plate.restype = ctypes.c_int

        self._lib.ns_cae_cht_3d_coldplate.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_cht_3d_coldplate.restype = ctypes.c_int

        self._lib.ns_cae_vibro_acoustic_sweep.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_int,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_vibro_acoustic_sweep.restype = ctypes.c_int

        self._lib.ns_cae_magnetostatics_3d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_magnetostatics_3d.restype = ctypes.c_int

        self._lib.ns_cae_fracture_j_integral.argtypes = [
            ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_fracture_j_integral.restype = ctypes.c_int

        self._lib.ns_cae_natural_convection_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_natural_convection_2d.restype = ctypes.c_int

        self._lib.ns_cae_elastodynamics_3d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_elastodynamics_3d.restype = ctypes.c_int

        self._lib.ns_cae_j2_plasticity_2d.argtypes = [
            ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_j2_plasticity_2d.restype = ctypes.c_int

        self._lib.ns_cae_joule_electrothermal_2d.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_double,
            c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_dbl_p, c_int_p,
        ]
        self._lib.ns_cae_joule_electrothermal_2d.restype = ctypes.c_int

    def version(self) -> str:
        raw = self._lib.ns_cae_version()
        return raw.decode("utf-8") if raw is not None else ""

    def abi_version(self) -> int:
        return int(self._lib.ns_cae_abi_version())

    def solve_thermal_2d(self, nx: int = 65, ny: int = 65, tol: float = 1e-12) -> Thermal2DResult:
        n = nx * ny
        T_buf = (ctypes.c_double * max(n, 1))()
        res_inf = ctypes.c_double(0.0)
        t_max = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_thermal_mg_2d(
            nx, ny, tol,
            T_buf if n > 0 else None,
            ctypes.byref(res_inf), ctypes.byref(t_max), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_thermal_mg_2d failed with error code {rc}")
        return Thermal2DResult(
            nx=nx, ny=ny, T=list(T_buf[:n]),
            residual_inf=float(res_inf.value),
            T_max=float(t_max.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_euler_sod_1d(self, n_cells: int = 400, t_final: float = 0.20) -> EulerSodResult:
        rho_buf = (ctypes.c_double * max(n_cells, 1))()
        p_buf = (ctypes.c_double * max(n_cells, 1))()
        u_buf = (ctypes.c_double * max(n_cells, 1))()
        mass_err = ctypes.c_double(0.0)
        l1_rho = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_euler_sod_1d(
            n_cells, t_final,
            rho_buf if n_cells > 0 else None,
            p_buf if n_cells > 0 else None,
            u_buf if n_cells > 0 else None,
            ctypes.byref(mass_err), ctypes.byref(l1_rho), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_euler_sod_1d failed with error code {rc}")
        return EulerSodResult(
            n_cells=n_cells, t_final=t_final,
            rho=list(rho_buf[:n_cells]),
            p=list(p_buf[:n_cells]),
            u=list(u_buf[:n_cells]),
            mass_err=float(mass_err.value),
            l1_rho=float(l1_rho.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_maxwell_fdtd_2d(self, nx: int = 64, ny: int = 64, steps: int = 100) -> MaxwellFdtdResult:
        n = nx * ny
        ez_buf = (ctypes.c_double * max(n, 1))()
        energy_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_maxwell_fdtd_2d(
            nx, ny, steps,
            ez_buf if n > 0 else None,
            ctypes.byref(energy_err), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_maxwell_fdtd_2d failed with error code {rc}")
        return MaxwellFdtdResult(
            nx=nx, ny=ny, steps=steps,
            Ez=list(ez_buf[:n]),
            energy_err=float(energy_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_fsi_channel(
        self,
        n_nodes: int = 129,
        p_in: float = 50000.0,
        p_out: float = 0.0,
        h0: float = 100.0e-6,
        EI: float = 0.08,
    ) -> FsiChannelResult:
        w_buf = (ctypes.c_double * max(n_nodes, 1))()
        p_buf = (ctypes.c_double * max(n_nodes, 1))()
        h_buf = (ctypes.c_double * max(n_nodes, 1))()
        res_inf = ctypes.c_double(0.0)
        iters = ctypes.c_int(0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_fsi_channel(
            n_nodes, p_in, p_out, h0, EI,
            w_buf if n_nodes > 0 else None,
            p_buf if n_nodes > 0 else None,
            h_buf if n_nodes > 0 else None,
            ctypes.byref(res_inf), ctypes.byref(iters), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_fsi_channel failed with error code {rc}")
        return FsiChannelResult(
            n_nodes=n_nodes,
            w=list(w_buf[:n_nodes]),
            p=list(p_buf[:n_nodes]),
            h=list(h_buf[:n_nodes]),
            residual_inf=float(res_inf.value),
            iterations=int(iters.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_airfoil_cl(
        self,
        n_panels: int = 120,
        camber_m: float = 0.0,
        camber_p: float = 0.0,
        thickness_t: float = 0.12,
        alpha_deg: float = 4.0,
    ) -> AirfoilPanelResult:
        cp_buf = (ctypes.c_double * max(n_panels, 1))()
        cl_val = ctypes.c_double(0.0)
        vn_res = ctypes.c_double(0.0)
        kutta_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_airfoil_cl(
            n_panels, camber_m, camber_p, thickness_t, alpha_deg,
            cp_buf if n_panels > 0 else None,
            ctypes.byref(cl_val), ctypes.byref(vn_res), ctypes.byref(kutta_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_airfoil_cl failed with error code {rc}")
        return AirfoilPanelResult(
            n_panels=n_panels,
            alpha_deg=alpha_deg,
            Cp=list(cp_buf[:n_panels]),
            C_L=float(cl_val.value),
            vn_residual_inf=float(vn_res.value),
            kutta_err=float(kutta_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_acoustic_wave_2d(
        self,
        nx: int = 128,
        ny: int = 128,
        steps: int = 400,
    ) -> AcousticWave2DResult:
        n = nx * ny
        p_buf = (ctypes.c_double * max(n, 1))()
        energy_err = ctypes.c_double(0.0)
        bc_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_acoustic_wave_2d(
            nx, ny, steps,
            p_buf if n > 0 else None,
            ctypes.byref(energy_err), ctypes.byref(bc_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_acoustic_wave_2d failed with error code {rc}")
        return AcousticWave2DResult(
            nx=nx, ny=ny, steps=steps,
            p=list(p_buf[:n]),
            energy_err=float(energy_err.value),
            bc_err=float(bc_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_lbm_poiseuille_2d(
        self,
        nx: int = 32,
        ny: int = 32,
        steps: int = 8000,
        nu: float = 0.15,
        u_max: float = 0.05,
    ) -> LbmPoiseuilleResult:
        n = nx * ny
        ux_buf = (ctypes.c_double * max(n, 1))()
        l2_err = ctypes.c_double(0.0)
        mass_err = ctypes.c_double(0.0)
        mlups = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_lbm_poiseuille_2d(
            nx, ny, steps, nu, u_max,
            ux_buf if n > 0 else None,
            ctypes.byref(l2_err), ctypes.byref(mass_err),
            ctypes.byref(mlups), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_lbm_poiseuille_2d failed with error code {rc}")
        return LbmPoiseuilleResult(
            nx=nx, ny=ny, steps=steps,
            ux=list(ux_buf[:n]),
            l2_err=float(l2_err.value),
            mass_err=float(mass_err.value),
            mlups=float(mlups.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_lbm_karman_2d(
        self,
        nx: int = 240,
        ny: int = 64,
        steps: int = 7000,
        transient_steps: int = 3000,
    ) -> LbmKarmanResult:
        strouhal = ctypes.c_double(0.0)
        cd_mean = ctypes.c_double(0.0)
        cl_rms = ctypes.c_double(0.0)
        mlups = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_lbm_karman_2d(
            nx, ny, steps, transient_steps,
            ctypes.byref(strouhal), ctypes.byref(cd_mean), ctypes.byref(cl_rms),
            ctypes.byref(mlups), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_lbm_karman_2d failed with error code {rc}")
        return LbmKarmanResult(
            nx=nx, ny=ny, steps=steps,
            strouhal=float(strouhal.value),
            cd_mean=float(cd_mean.value),
            cl_rms=float(cl_rms.value),
            mlups=float(mlups.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_buckling_column(
        self,
        bc_type: int = 0,
        n_elems: int = 16,
        length: float = 2.0,
        E: float = 210.0e9,
        I: float = 8.0e-6,
    ) -> BucklingColumnResult:
        pcr = ctypes.c_double(0.0)
        exact_pcr = ctypes.c_double(0.0)
        eig_res = ctypes.c_double(0.0)
        ana_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_buckling_column(
            bc_type, n_elems, length, E, I,
            ctypes.byref(pcr), ctypes.byref(exact_pcr),
            ctypes.byref(eig_res), ctypes.byref(ana_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_buckling_column failed with error code {rc}")
        return BucklingColumnResult(
            bc_type=bc_type, n_elems=n_elems,
            P_cr=float(pcr.value),
            P_cr_exact=float(exact_pcr.value),
            eigen_rel_res=float(eig_res.value),
            analytical_rel_err=float(ana_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_buckling_plate(
        self,
        n_elems: int = 6,
        side: float = 1.0,
        thickness: float = 0.01,
        E: float = 210.0e9,
        nu: float = 0.30,
    ) -> BucklingPlateResult:
        ncr = ctypes.c_double(0.0)
        exact_ncr = ctypes.c_double(0.0)
        eig_res = ctypes.c_double(0.0)
        ana_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_buckling_plate(
            n_elems, side, thickness, E, nu,
            ctypes.byref(ncr), ctypes.byref(exact_ncr),
            ctypes.byref(eig_res), ctypes.byref(ana_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_buckling_plate failed with error code {rc}")
        return BucklingPlateResult(
            n_elems=n_elems,
            N_cr=float(ncr.value),
            N_cr_exact=float(exact_ncr.value),
            eigen_rel_res=float(eig_res.value),
            analytical_rel_err=float(ana_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_cht_3d_coldplate(
        self,
        nx: int = 33,
        ny: int = 33,
        nz: int = 17,
        has_pin_fins: bool = True,
        total_power_w: float = 1000.0,
        mass_flow_kg_s: float = 0.06,
    ) -> Cht3DResult:
        n = nx * ny * nz
        T_buf = (ctypes.c_double * max(n, 1))()
        t_max = ctypes.c_double(0.0)
        t_out_bulk = ctypes.c_double(0.0)
        rel_res = ctypes.c_double(0.0)
        energy_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_cht_3d_coldplate(
            nx, ny, nz, 1 if has_pin_fins else 0,
            total_power_w, mass_flow_kg_s,
            T_buf if n > 0 else None,
            ctypes.byref(t_max), ctypes.byref(t_out_bulk),
            ctypes.byref(rel_res), ctypes.byref(energy_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_cht_3d_coldplate failed with error code {rc}")
        return Cht3DResult(
            nx=nx, ny=ny, nz=nz, has_pin_fins=has_pin_fins,
            T=list(T_buf[:n]),
            T_max=float(t_max.value),
            T_out_bulk=float(t_out_bulk.value),
            rel_residual_inf=float(rel_res.value),
            energy_err=float(energy_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_vibro_acoustic_sweep(
        self,
        nx_e: int = 12,
        ny_e: int = 9,
        thickness: float = 0.007,
        eta_s: float = 0.015,
        f_min_hz: float = 50.0,
        f_max_hz: float = 800.0,
        n_freqs: int = 64,
    ) -> VibroAcousticSweepResult:
        spl_buf = (ctypes.c_double * max(n_freqs, 1))()
        peak_spl = ctypes.c_double(0.0)
        peak_freq = ctypes.c_double(0.0)
        max_res = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_vibro_acoustic_sweep(
            nx_e, ny_e, thickness, eta_s, f_min_hz, f_max_hz, n_freqs,
            spl_buf if n_freqs > 0 else None,
            ctypes.byref(peak_spl), ctypes.byref(peak_freq),
            ctypes.byref(max_res), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_vibro_acoustic_sweep failed with error code {rc}")
        return VibroAcousticSweepResult(
            nx_e=nx_e, ny_e=ny_e, thickness=thickness, eta_s=eta_s,
            f_min_hz=f_min_hz, f_max_hz=f_max_hz, n_freqs=n_freqs,
            spl_db=list(spl_buf[:n_freqs]),
            peak_spl_db=float(peak_spl.value),
            peak_freq_hz=float(peak_freq.value),
            max_rel_res=float(max_res.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_magnetostatics_3d(
        self,
        nx: int = 25,
        ny: int = 25,
        nz: int = 25,
        current_A: float = 1000.0,
        box_L_m: float = 0.24,
    ) -> Magnetostatics3DResult:
        n = nx * ny * nz
        bz_buf = (ctypes.c_double * max(n, 1))()
        inductance_H = ctypes.c_double(0.0)
        energy_B = ctypes.c_double(0.0)
        poisson_res = ctypes.c_double(0.0)
        div_B_err = ctypes.c_double(0.0)
        energy_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_magnetostatics_3d(
            nx, ny, nz, current_A, box_L_m,
            bz_buf if n > 0 else None,
            ctypes.byref(inductance_H), ctypes.byref(energy_B),
            ctypes.byref(poisson_res), ctypes.byref(div_B_err),
            ctypes.byref(energy_err), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_magnetostatics_3d failed with error code {rc}")
        return Magnetostatics3DResult(
            nx=nx, ny=ny, nz=nz, current_A=current_A, box_L_m=box_L_m,
            Bz=list(bz_buf[:n]),
            inductance_H=float(inductance_H.value),
            energy_B=float(energy_B.value),
            poisson_rel_res=float(poisson_res.value),
            div_B_err=float(div_B_err.value),
            energy_err=float(energy_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_fracture_j_integral(
        self,
        a_over_W: float = 0.30,
        nx: int = 50,
        ny: int = 60,
        sigma_0_Pa: float = 25.0e6,
        K_IC_Pa: float = 60.0e6,
    ) -> Fracture2DResult:
        j_buf = (ctypes.c_double * 3)()
        ki_val = ctypes.c_double(0.0)
        ki_exact = ctypes.c_double(0.0)
        j_spread = ctypes.c_double(0.0)
        sf = ctypes.c_double(0.0)
        paris_n = ctypes.c_double(0.0)
        eq_res = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_fracture_j_integral(
            a_over_W, nx, ny, sigma_0_Pa, K_IC_Pa,
            j_buf,
            ctypes.byref(ki_val), ctypes.byref(ki_exact),
            ctypes.byref(j_spread), ctypes.byref(sf),
            ctypes.byref(paris_n), ctypes.byref(eq_res),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_fracture_j_integral failed with error code {rc}")
        return Fracture2DResult(
            a_over_W=a_over_W, nx=nx, ny=ny,
            sigma_0_Pa=sigma_0_Pa, K_IC_Pa=K_IC_Pa,
            J_rings=list(j_buf[:3]),
            KI_MPa_sqrt_m=float(ki_val.value),
            KI_exact_MPa_sqrt_m=float(ki_exact.value),
            J_path_spread=float(j_spread.value),
            safety_factor=float(sf.value),
            paris_cycles=float(paris_n.value),
            eq_res=float(eq_res.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_natural_convection_2d(
        self,
        nx: int = 65,
        ny: int = 65,
        Ra: float = 1.0e4,
        Pr: float = 0.71,
    ) -> NaturalConvection2DResult:
        n = nx * ny
        theta_buf = (ctypes.c_double * max(n, 1))()
        psi_buf = (ctypes.c_double * max(n, 1))()
        nu_hot = ctypes.c_double(0.0)
        nu_cold = ctypes.c_double(0.0)
        nu_avg = ctypes.c_double(0.0)
        psi_max = ctypes.c_double(0.0)
        p_res = ctypes.c_double(0.0)
        w_res = ctypes.c_double(0.0)
        t_res = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_natural_convection_2d(
            nx, ny, Ra, Pr,
            theta_buf if n > 0 else None,
            psi_buf if n > 0 else None,
            ctypes.byref(nu_hot), ctypes.byref(nu_cold), ctypes.byref(nu_avg),
            ctypes.byref(psi_max), ctypes.byref(p_res), ctypes.byref(w_res),
            ctypes.byref(t_res), ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_natural_convection_2d failed with error code {rc}")
        return NaturalConvection2DResult(
            nx=nx, ny=ny, Ra=Ra, Pr=Pr,
            theta=list(theta_buf[:n]),
            psi=list(psi_buf[:n]),
            nu_hot=float(nu_hot.value),
            nu_cold=float(nu_cold.value),
            nu_avg=float(nu_avg.value),
            psi_max=float(psi_max.value),
            poisson_res=float(p_res.value),
            vorticity_res=float(w_res.value),
            energy_res=float(t_res.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_elastodynamics_3d(
        self,
        nx: int = 32,
        ny: int = 32,
        nz: int = 32,
        steps: int = 200,
        E_Pa: float = 69.0e9,
        nu: float = 0.33,
        rho: float = 2700.0,
    ) -> Elastodynamics3DResult:
        n = nx * ny * nz
        vx_buf = (ctypes.c_double * max(n, 1))()
        cp_m = ctypes.c_double(0.0)
        cs_m = ctypes.c_double(0.0)
        cp_e = ctypes.c_double(0.0)
        cs_e = ctypes.c_double(0.0)
        e_drift = ctypes.c_double(0.0)
        mcells = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_elastodynamics_3d(
            nx, ny, nz, steps, E_Pa, nu, rho,
            vx_buf if n > 0 else None,
            ctypes.byref(cp_m), ctypes.byref(cs_m),
            ctypes.byref(cp_e), ctypes.byref(cs_e),
            ctypes.byref(e_drift), ctypes.byref(mcells),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_elastodynamics_3d failed with error code {rc}")
        return Elastodynamics3DResult(
            nx=nx, ny=ny, nz=nz, steps=steps, E_Pa=E_Pa, nu=nu, rho=rho,
            vx=list(vx_buf[:n]),
            c_P_measured=float(cp_m.value),
            c_S_measured=float(cs_m.value),
            c_P_exact=float(cp_e.value),
            c_S_exact=float(cs_e.value),
            energy_drift=float(e_drift.value),
            mcells_per_sec=float(mcells.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_j2_plasticity_2d(
        self,
        nr: int = 20,
        ntheta: int = 16,
        r_inner_mm: float = 100.0,
        r_outer_mm: float = 200.0,
        pressure_MPa: float = 165.0,
        sigma_y0_MPa: float = 250.0,
        H_MPa: float = 0.0,
    ) -> J2Plasticity2DResult:
        max_vm = ctypes.c_double(0.0)
        max_eqp = ctypes.c_double(0.0)
        c_fem = ctypes.c_double(0.0)
        c_ex = ctypes.c_double(0.0)
        eq_res = ctypes.c_double(0.0)
        f_viol = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_j2_plasticity_2d(
            nr, ntheta, r_inner_mm, r_outer_mm, pressure_MPa, sigma_y0_MPa, H_MPa,
            ctypes.byref(max_vm), ctypes.byref(max_eqp),
            ctypes.byref(c_fem), ctypes.byref(c_ex),
            ctypes.byref(eq_res), ctypes.byref(f_viol),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_j2_plasticity_2d failed with error code {rc}")
        return J2Plasticity2DResult(
            nr=nr, ntheta=ntheta, r_inner_mm=r_inner_mm, r_outer_mm=r_outer_mm,
            pressure_MPa=pressure_MPa, sigma_y0_MPa=sigma_y0_MPa, H_MPa=H_MPa,
            max_von_mises_MPa=float(max_vm.value),
            max_eq_plastic_strain=float(max_eqp.value),
            plastic_radius_fem_mm=float(c_fem.value),
            plastic_radius_exact_mm=float(c_ex.value),
            equilibrium_res=float(eq_res.value),
            max_yield_violation=float(f_viol.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )

    def solve_joule_electrothermal_2d(
        self,
        nx: int = 96,
        ny: int = 32,
        has_constriction: bool = True,
        target_current_A: float = 1000.0,
        alpha_T: float = 0.00393,
    ) -> JouleElectroThermal2DResult:
        n = nx * ny
        V_buf = (ctypes.c_double * max(n, 1))()
        T_buf = (ctypes.c_double * max(n, 1))()
        curr_A = ctypes.c_double(0.0)
        p_w = ctypes.c_double(0.0)
        t_max = ctypes.c_double(0.0)
        c_res = ctypes.c_double(0.0)
        h_res = ctypes.c_double(0.0)
        e_err = ctypes.c_double(0.0)
        elapsed = ctypes.c_double(0.0)
        ok = ctypes.c_int(0)
        rc = self._lib.ns_cae_joule_electrothermal_2d(
            nx, ny, 1 if has_constriction else 0, target_current_A, alpha_T,
            V_buf if n > 0 else None,
            T_buf if n > 0 else None,
            ctypes.byref(curr_A), ctypes.byref(p_w), ctypes.byref(t_max),
            ctypes.byref(c_res), ctypes.byref(h_res), ctypes.byref(e_err),
            ctypes.byref(elapsed), ctypes.byref(ok),
        )
        if rc != 0:
            raise ValueError(f"ns_cae_joule_electrothermal_2d failed with error code {rc}")
        return JouleElectroThermal2DResult(
            nx=nx, ny=ny, has_constriction=has_constriction,
            target_current_A=target_current_A, alpha_T=alpha_T,
            V=list(V_buf[:n]),
            T=list(T_buf[:n]),
            current_A=float(curr_A.value),
            P_joule_W=float(p_w.value),
            T_max_C=float(t_max.value),
            current_res=float(c_res.value),
            heat_res=float(h_res.value),
            energy_err=float(e_err.value),
            elapsed_ms=float(elapsed.value),
            oracle_pass=bool(ok.value),
        )


__all__ = [
    "NorthStarCAE",
    "Thermal2DResult",
    "EulerSodResult",
    "MaxwellFdtdResult",
    "FsiChannelResult",
    "AirfoilPanelResult",
    "AcousticWave2DResult",
    "LbmPoiseuilleResult",
    "LbmKarmanResult",
    "BucklingColumnResult",
    "BucklingPlateResult",
    "Cht3DResult",
    "VibroAcousticSweepResult",
    "Magnetostatics3DResult",
    "Fracture2DResult",
    "NaturalConvection2DResult",
    "Elastodynamics3DResult",
    "J2Plasticity2DResult",
    "JouleElectroThermal2DResult",
]
