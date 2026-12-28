# NorthStar-CAE v2.0.0

**Hardware-Verified Multiphysics CAE Engine in C++20 (x86_64 AVX2+FMA + OpenMP): 2D/3D Thermal Multigrid, Incompressible Navier-Stokes CFD, Adjoint Topology Optimization & Structural Modal Vibration**

NorthStar-CAE is a self-contained, zero-dependency C++20 computational engineering engine built under a strict **"No Self-Grading" Engineering Contract**: every thermal PDE solve, 2D incompressible CFD solve, 3D chiplet thermal solve, 2D plane-stress elasticity FEM solve, modal eigenpair, and analytical adjoint sensitivity vector is verified against independent, SHA-256 locked FP64 physics oracles (`oracle/pde_oracle.hpp` pinned in `ORACLE.sha256` and `oracle/cfd_modal_oracle.hpp` pinned in `ORACLE_V2.sha256`).

---

## Verified Silicon Results (`x86_64` Intel Xeon, 4 cores, AVX2+FMA, `g++ 13.3.0 -O3 -march=native -fopenmp`)

> `measured_on_silicon: true` | `gpu_measured: false` | Telemetry: [`results/cae_v1_results.json`](results/cae_v1_results.json) & [`results/cae_v2_results.json`](results/cae_v2_results.json) | Interactive Zero-CDN Dashboard: [`site/index.html`](site/index.html)

---

### v2.0.0 Multiphysics Suite (CFD, 3D Thermal Multigrid & Structural Modal Vibration)

#### 1. `v4` 2D Incompressible Navier-Stokes Lid-Driven Cavity (`Re = 100`, `65×65` Staggered MAC Grid)

Chorin incremental pressure projection with AVX2+FMA+OpenMP Geometric Multigrid Pressure-Poisson solver:

- **Exact Incompressibility (every step):** `max ||div(u,v)||_inf = 5.063e-13 < 1e-12` over `3,664` steps (`20,883` V-cycles, `5,169.66 ms` total); final `||div(u,v)||_inf = 9.985e-14`
- **Steady Momentum Conservation & BCs:** `||Ru||_inf = 4.825e-06`, `||Rv||_inf = 4.997e-06`, wall normal BC error `0.000e+00` (**Frozen v2 Oracle: PASS**)
- **Ghia-Ghia-Shin (`Re = 100`) Benchmark Physics Agreement:**
  - `u_min(x = 0.5)`: **`-0.21274`** (Ghia ref: `-0.21090`)
  - `v_max(y = 0.5)`: **`+0.17858`** (Ghia ref: `+0.17527`) | `v_min(y = 0.5)`: **`-0.25292`** (Ghia ref: `-0.24533`)
  - Primary vortex center: **`(0.6154, 0.7385)`** (Ghia ref: `(0.6172, 0.7344)`)
- **Pressure-Poisson Speedup (`v0` Scalar SOR vs `v4` AVX2+Multigrid, `tol = 1e-12`):**
  - **`65×65`:** `80.89 ms` (980 iters) → **`3.01 ms`** (11 V-cycles, **`26.9×` speedup**, `||r||_inf = 1.948e-13`)
  - **`129×129`:** `6,260.10 ms` → **`25.05 ms`** (11 V-cycles, **`249.9×` speedup**, `||r||_inf = 9.192e-13`)

#### 2. `v5` 3D-Stacked Multi-Die AI Chiplet Thermal Solver (`33³` & `65³`, 500 W Exact)

Solving 3D heterogeneous 7-point FVM conduction + interposer microfluidics + cold-plate convection using **precomputed-LU Z-Line Red-Black Thomas AVX2+FMA+OpenMP Full Geometric Multigrid** (eliminating 25:1 chiplet Z-anisotropy) to `||A_3D T - b||_inf < 1e-12` and 3D energy balance `< 1e-11`:

| 3D Grid | Nodes | `v0` 3D Scalar SOR | `v5` 3D AVX2+Z-Line MG | `v5 / v0` | `v5 \|\|r\|\|_inf` | 3D Energy Balance | `T_max` (°C) | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **33×33×33** | 35,937 | 1,068.47 ms (1,860 iters) | **38.26 ms** (13 V-cyc) | **27.9×** | `4.452e-13` | `4.783e-13` | 61.38 | PASS |
| **65×65×65** | 274,625 | 17,129.98 ms (3,600 iters) | **233.21 ms** (13 V-cyc) | **73.5×** | `2.281e-13` | `1.882e-12` | 60.56 | PASS |

#### 3. `v6` 2D Structural Modal Vibration Solver (`Subspace Iteration + SSOR-PCG`, Consistent Q4 Mass)

Extracting the lowest 3 natural frequencies (`lambda_k = omega_k^2`) and `M`-orthonormal mode shapes on the `60×20` Q4 MBB beam (`2,562` DOFs, identical `50%` mass fraction):

| Design (`V = 50%`) | `ω_1` | `ω_2` | `ω_3` | Max Eigenresidual | `M`-Orthogonality Err | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| Uniform MBB (`ρ = 0.50`) | `0.00182` | `0.01036` | `0.01308` | `2.294e-10` | `2.442e-15` | PASS |
| **Topology-Optimized MBB (`v3` SIMP)** | **`0.00372`** | `0.00568` | `0.00903` | `2.006e-10` | `1.110e-15` | PASS |

- **Verified Fundamental Frequency Increase:** **`ω_1 +104.76%`** (**`λ_1 +319.29%`**) at identical mass, with `100%` frozen v2 oracle verification (`< 1e-9`).

---

### v1.0.0 Core Suite (2D Cold-Plate Thermal Multigrid & Adjoint Topology Optimization)

#### 4. 1000 W Multi-Chiplet AI GPU Cold-Plate 2D Thermal PDE Evolution (`v0 → v1 → v2`)

| Grid | Nodes | `v0` Scalar SOR | `v1` AVX2+FMA RB-SOR + OMP | `v2` AVX2+FMA Full Multigrid | `v1 / v0` | `v2 / v0` | `v2 \|\|r\|\|_inf` | Energy Balance | `T_max` (°C) | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **129×129** | 16,641 | 109.93 ms | 19.32 ms | **9.86 ms** | 5.7× | **11.2×** | `8.018e-13` | `2.740e-14` | 87.64 | PASS |
| **257×257** | 66,049 | 881.87 ms | 274.13 ms | **49.82 ms** | 3.2× | **17.7×** | `4.504e-13` | `6.821e-16` | 87.49 | PASS |
| **513×513** | 263,169 | 9,332.41 ms | 1,468.17 ms | **153.19 ms** | 6.4× | **60.9×** | `4.039e-13` | `9.186e-13` | 87.69 | PASS |

#### 5. `v3(a)` & `v3(b)` Adjoint Topology Optimization (`SIMP + Self-Adjoint + OC`)

- **Thermal Cold-Plate (`65×65`, `V = 40%`):** Thermal compliance `225,131.95 → 111,643.77 W·K` (**-50.41%**), Peak `T_max` `339.17 °C → 183.30 °C` (**-155.87 K**), FD sensitivity `max_rel_err = 1.191e-06 < 1e-5` (**PASS**)
- **Structural MBB Beam (`60×20`, `2,562` DOFs, `V = 50%`):** Compliance `1007.022 → 207.478` (**-79.40%**), 45° Overhang OK `94.7%`, FD sensitivity `max_rel_err = 1.929e-07 < 1e-5` (**PASS**)

---

## Repository Structure

```text
northstar-cae/
├── ORACLE.sha256                      # SHA-256 lockfile for v1 oracle/pde_oracle.hpp (bit-exact)
├── ORACLE_V2.sha256                   # SHA-256 lockfile for v2 oracle/cfd_modal_oracle.hpp
├── oracle/
│   ├── pde_oracle.hpp                 # Frozen v1 FP64 2D thermal, Q4 elasticity & FD sensitivity oracle
│   └── cfd_modal_oracle.hpp           # Frozen v2 FP64 CFD MAC, 3D thermal & modal eigenvalue oracle
├── solvers/
│   ├── v0_scalar_sor.hpp              # v1 scalar FP64 2D SOR baseline
│   ├── v1_avx2_rb_sor.hpp             # v1 AVX2+FMA split Red-Black SOR + OpenMP
│   ├── v2_avx2_multigrid.hpp          # v1 AVX2+FMA+OpenMP 2D Full Geometric Multigrid
│   ├── v3_adjoint_topo_opt.hpp        # v1 Thermal & MBB structural adjoint topology optimizers
│   ├── v4_cfd_navier_stokes.hpp       # v2 2D Incompressible Navier-Stokes MAC Chorin + AVX2 MG
│   ├── v5_thermal_3d_multigrid.hpp    # v2 3D Z-Line Red-Black Thomas AVX2+FMA+OpenMP Multigrid
│   └── v6_structural_modal.hpp        # v2 2D Structural Modal Subspace Iteration + SSOR-PCG
├── tests/
│   ├── test_oracle.cpp                # 12 adversarial & positive unit tests for v1 oracle
│   └── test_v2_oracle.cpp             # 16 adversarial & positive unit tests for v2 oracle
├── bench/
│   ├── bench_cae.cpp                  # v1 silicon benchmark & JSON exporter
│   └── bench_cae_v2.cpp               # v2 silicon benchmark & JSON exporter
├── scripts/
│   ├── run_all_gates.sh               # 4-gate v1 + v2 verification & ASan+UBSan audit script
│   └── build_site.py                  # Zero-CDN interactive v1 + v2 SVG dashboard generator
├── results/
│   ├── cae_v1_results.json            # Verified v1 silicon telemetry & field maps
│   └── cae_v2_results.json            # Verified v2 CFD, 3D thermal & modal telemetry
├── site/
│   └── index.html                     # Zero-CDN self-contained interactive SVG dashboard
└── .github/workflows/ci.yml           # GitHub Actions CI running ./scripts/run_all_gates.sh
```

---

## Quickstart & Verification Gates

Run all 4 v1 + v2 engineering gates locally:

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1 (`ORACLE.sha256` + `ORACLE_V2.sha256`):** Verifies both frozen physics oracles are bit-exact and unmodified.
2. **Gate 2 (Zero-Warning Build + 28 Adversarial Oracle Tests):** Compiles with `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` and passes all 12 v1 tests (`tests/test_oracle.cpp`) + all 16 v2 tests (`tests/test_v2_oracle.cpp`).
3. **Gate 3 (Full v1 + v2 Silicon Benchmarks + JSON Contract Audit + Zero-CDN Dashboard):** Runs `bench_cae` and `bench_cae_v2`, audits every residual, energy balance, incompressibility bound, Ghia physics target, 3D speedup (`>= 20×` on `65³`), modal orthogonality (`< 1e-9`), and regenerates Zero-CDN `site/index.html`.
4. **Gate 4 (ASan + UBSan Sanitizer Audit):** Recompiles with `-fsanitize=address,undefined -fno-omit-frame-pointer` and runs `test_oracle`, `test_v2_oracle`, `bench_cae --smoke`, and `bench_cae_v2 --smoke` with zero leaks and zero UB.
