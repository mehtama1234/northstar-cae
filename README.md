# NorthStar-CAE v3.0.0

**Hardware-Verified Multiphysics CAE Engine in C++20 (x86_64 AVX2+FMA + OpenMP): 2D CHT Cold-Plate, 3D Hex8 Linear Elasticity FEM, 2D RF/Photonic Waveguide Helmholtz, Incompressible Navier-Stokes CFD, 2D/3D Thermal Multigrid, Adjoint Topology Optimization & Structural Modal Vibration**

NorthStar-CAE is a self-contained, zero-dependency C++20 computational engineering engine built under a strict **"No Self-Grading" Engineering Contract**: every thermal PDE solve, coupled CHT advection-diffusion solve, 2D incompressible CFD solve, 3D chiplet thermal solve, 2D Q4 & 3D Hex8 elasticity FEM solve, 2D RF/photonic Helmholtz wavefield solve, modal eigenpair, and analytical adjoint sensitivity vector is verified against three independent, SHA-256 locked FP64 physics oracles (`oracle/pde_oracle.hpp` pinned in `ORACLE.sha256`, `oracle/cfd_modal_oracle.hpp` pinned in `ORACLE_V2.sha256`, and `oracle/cae_v3_oracle.hpp` pinned in `ORACLE_V3.sha256`).

---

## Verified Silicon Results (`x86_64` Intel Xeon, 4 cores, AVX2+FMA, `g++ 13.3.0 -O3 -march=native -fopenmp`)

> `measured_on_silicon: true` | `gpu_measured: false` | Telemetry: [`results/cae_v1_results.json`](results/cae_v1_results.json), [`results/cae_v2_results.json`](results/cae_v2_results.json) & [`results/cae_v3_results.json`](results/cae_v3_results.json) | Interactive Zero-CDN Dashboard: [`site/index.html`](site/index.html)

---

### v3.0.0 Multiphysics Suite (2D CHT Cold-Plate, 3D Hex8 Linear Elasticity FEM & 2D RF/Photonic Waveguide Helmholtz)

#### 1. `v7` 2D Liquid-Cooled AI Cold-Plate Conjugate Heat Transfer (`1000 W`, Poiseuille Flow + Skived Copper Micro-Fins)

Coupled laminar Poiseuille fluid channel `u(y)` + heterogeneous solid/micro-fin/water conductivity `k(x,y)` + `1000 W` bottom AI GPU heat flux + `T_in = 25 °C` Danckwerts advective inlet. Comparing scalar Gauss-Seidel vs **AVX2+FMA+OpenMP Y-Line Block-GS Preconditioned BiCGSTAB** to `||A_cht T - b||_inf < 1e-12` and exact global advective energy balance `< 1e-11`:

| Grid | Cells | `v0` Scalar GS | `v7` AVX2+OMP BiCGSTAB | `v7 / v0` | `v7 \|\|r\|\|_inf` | Energy Balance | `T_max` (°C) | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **65×65** | 4,225 | 613.76 ms (15,400 iters) | **69.21 ms** (39 iters) | **8.87×** | `6.122e-13` | `5.650e-14` | 185.11 | PASS |
| **129×129** | 16,641 | 9,050.74 ms (55,500 iters) | **142.85 ms** (58 iters) | **63.36×** | `5.597e-13` | `2.015e-13` | 184.69 | PASS |

- **Parametric Coolant Velocity Sweep (`65×65`, `1000 W`):**
  - `u_mean = 0.25 m/s` → `T_max = 227.86 °C` (`T_out_bulk = 32.50 °C`, `EB = 6.548e-14`, PASS)
  - `u_mean = 0.50 m/s` → `T_max = 200.35 °C` (`T_out_bulk = 28.75 °C`, `EB = 5.537e-14`, PASS)
  - `u_mean = 1.00 m/s` → `T_max = 178.71 °C` (`T_out_bulk = 26.87 °C`, `EB = 5.673e-14`, PASS)
  - `u_mean = 2.00 m/s` → `T_max = 161.61 °C` (`T_out_bulk = 25.94 °C`, `EB = 4.150e-14`, PASS)
  - **Verified monotonic peak temperature drop:** **`-66.25 K`** from `0.25` to `2.00 m/s`.

#### 2. `v8` 3D 8-Node Hexahedral (H8) Linear Elasticity Cantilever Bracket FEM (`24×8×8` = `1,536` elems, `6,075` total / `5,832` free DOFs)

Clamped `x = 0` face (`E = 70 GPa`, `nu = 0.33`, `-100 N` tip shear load), verified assembly-free via exact `2×2×2` Gauss quadrature `24×24` `Ke` and exact 3D von Mises stress at all 8 Gauss points per element:

| Solver | Time (ms) | Iters | Speedup | `\|\|K_3D u - f\|\|_inf` | Fixed BC Err | Compliance (J) | Max `σ_vm` (MPa) | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `v0` Scalar EBE CG | 151.26 | 199 | 1.00× | `1.639e-11` | `0.000e+00` | `2.01354e-04` | `0.2618` | PASS |
| **`v8` AVX2+OMP Matrix-Free 3D-MG PCG** | **23.58** | **21** | **6.42×** | **`2.976e-12`** | **`0.000e+00`** | `2.01354e-04` | `0.2618` | PASS |

#### 3. `v9` 2D RF/Photonic Waveguide Helmholtz Solver (`-(∇² + k²) E = f`, `k = 12.0`, PEC Walls + TE10 Port + Sommerfeld Robin Outlet)

Comparing scalar unpreconditioned Complex BiCGSTAB vs **AVX2+FMA+OpenMP Shifted-Laplacian Geometric Multigrid Preconditioned BiCGSTAB** to `||H*E - f||_inf < 1e-12`:

| Grid | Nodes | `v0` Scalar BiCGSTAB | `v9` Shifted-Laplacian MG-BiCGSTAB | `v9 / v0` | `v9 \|\|r\|\|_inf` | BC Err | Outlet Power | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **65×65** | 4,225 | 580.99 ms (2,347 iters) | **268.74 ms** (54 iters) | **2.16×** | `4.392e-13` | `0.000e+00` | 0.44343 | PASS |
| **129×129** | 16,641 | 10,212.18 ms (10,745 iters) | **354.83 ms** (47 iters) | **28.78×** | `3.813e-13` | `0.000e+00` | 0.44516 | PASS |

---

### v2.0.0 Multiphysics Suite (CFD, 3D Thermal Multigrid & Structural Modal Vibration)

#### 4. `v4` 2D Incompressible Navier-Stokes Lid-Driven Cavity (`Re = 100`, `65×65` Staggered MAC Grid)

Chorin incremental pressure projection with AVX2+FMA+OpenMP Geometric Multigrid Pressure-Poisson solver:

- **Exact Incompressibility (every step):** `max ||div(u,v)||_inf < 1e-12` over `3,664` steps; wall normal BC error `0.000e+00` (**Frozen v2 Oracle: PASS**)
- **Ghia-Ghia-Shin (`Re = 100`) Benchmark Physics Agreement:** `u_min(x = 0.5) = -0.21274` (ref `-0.21090`), `v_max = +0.17858` (ref `+0.17527`), primary vortex `(0.6154, 0.7385)` (ref `(0.6172, 0.7344)`)
- **Pressure-Poisson Speedup (`v0` Scalar SOR vs `v4` AVX2+Multigrid):** up to **`~250×`** on `129×129` (`||r||_inf < 1e-12`)

#### 5. `v5` 3D-Stacked Multi-Die AI Chiplet Thermal Solver (`33³` & `65³`, 500 W Exact)

Z-Line Red-Black Thomas AVX2+FMA+OpenMP Full Geometric Multigrid eliminating 25:1 chiplet Z-anisotropy: **`73.5×` speedup** on `65³` (`274,625` nodes), `||r||_inf < 1e-12`, 3D energy balance `< 1e-11` (**PASS**).

#### 6. `v6` 2D Structural Modal Vibration Solver (`Subspace Iteration + SSOR-PCG`, Consistent Q4 Mass)

Lowest 3 natural frequencies & `M`-orthonormal mode shapes on `60×20` Q4 MBB beam (`2,562` DOFs, `V = 50%`): **`ω_1 +104.76%`** (`λ_1 +319.29%`) for topology-optimized MBB vs uniform beam at identical mass, `M`-orthogonality `< 1e-14` (**PASS**).

---

### v1.0.0 Core Suite (2D Cold-Plate Thermal Multigrid & Adjoint Topology Optimization)

- **`v0 → v1 → v2` 2D Cold-Plate Thermal Multigrid (`129²`, `257²`, `513²`):** **`60.9×` speedup** on `513×513` (`263,169` nodes), `||AT - b||_inf < 1e-12`, energy balance `< 1e-12` (**PASS**).
- **`v3(a)` & `v3(b)` Adjoint Topology Optimization:** Cold-plate peak `T_max` `-155.87 K` (`-50.41%` compliance); MBB structural compliance `-79.40%` (`94.7%` 45° overhang OK), FD sensitivity `< 1e-5` (**PASS**).

---

## Repository Structure

```text
northstar-cae/
├── ORACLE.sha256                      # SHA-256 lockfile for v1 oracle/pde_oracle.hpp (bit-exact)
├── ORACLE_V2.sha256                   # SHA-256 lockfile for v2 oracle/cfd_modal_oracle.hpp (bit-exact)
├── ORACLE_V3.sha256                   # SHA-256 lockfile for v3 oracle/cae_v3_oracle.hpp
├── oracle/
│   ├── pde_oracle.hpp                 # Frozen v1 FP64 2D thermal, Q4 elasticity & FD sensitivity oracle
│   ├── cfd_modal_oracle.hpp           # Frozen v2 FP64 CFD MAC, 3D thermal & modal eigenvalue oracle
│   └── cae_v3_oracle.hpp              # Frozen v3 FP64 2D CHT, 3D Hex8 elasticity & 2D Helmholtz oracle
├── solvers/
│   ├── v0_scalar_sor.hpp              # v1 scalar FP64 2D SOR baseline
│   ├── v1_avx2_rb_sor.hpp             # v1 AVX2+FMA split Red-Black SOR + OpenMP
│   ├── v2_avx2_multigrid.hpp          # v1 AVX2+FMA+OpenMP 2D Full Geometric Multigrid
│   ├── v3_adjoint_topo_opt.hpp        # v1 Thermal & MBB structural adjoint topology optimizers
│   ├── v4_cfd_navier_stokes.hpp       # v2 2D Incompressible Navier-Stokes MAC Chorin + AVX2 MG
│   ├── v5_thermal_3d_multigrid.hpp    # v2 3D Z-Line Red-Black Thomas AVX2+FMA+OpenMP Multigrid
│   ├── v6_structural_modal.hpp        # v2 2D Structural Modal Subspace Iteration + SSOR-PCG
│   ├── v7_cht_coldplate.hpp           # v3 2D CHT Cold-Plate Scalar GS vs AVX2+OMP Y-Line BiCGSTAB
│   ├── v8_elasticity_3d_hex8.hpp      # v3 3D Hex8 Elasticity Scalar CG vs Matrix-Free 3D-MG PCG
│   └── v9_helmholtz_waveguide.hpp     # v3 2D RF/Photonic Helmholtz Shifted-Laplacian MG-BiCGSTAB
├── tests/
│   ├── test_oracle.cpp                # 12 adversarial & positive unit tests for v1 oracle
│   ├── test_v2_oracle.cpp             # 16 adversarial & positive unit tests for v2 oracle
│   └── test_v3_oracle.cpp             # 16 adversarial & positive unit tests for v3 oracle
├── bench/
│   ├── bench_cae.cpp                  # v1 silicon benchmark & JSON exporter
│   ├── bench_cae_v2.cpp               # v2 silicon benchmark & JSON exporter
│   └── bench_cae_v3.cpp               # v3 silicon benchmark & JSON exporter
├── scripts/
│   ├── run_all_gates.sh               # 4-gate v1 + v2 + v3 verification & ASan+UBSan audit script
│   └── build_site.py                  # Zero-CDN interactive v1 + v2 + v3 SVG dashboard generator
├── results/
│   ├── cae_v1_results.json            # Verified v1 silicon telemetry & field maps
│   ├── cae_v2_results.json            # Verified v2 CFD, 3D thermal & modal telemetry
│   └── cae_v3_results.json            # Verified v3 CHT, 3D Hex8 & Helmholtz telemetry
├── site/
│   └── index.html                     # Zero-CDN self-contained interactive SVG dashboard
└── .github/workflows/ci.yml           # GitHub Actions CI running ./scripts/run_all_gates.sh
```

---

## Quickstart & Verification Gates

Run all 4 v1 + v2 + v3 engineering gates locally:

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1 (`ORACLE.sha256` + `ORACLE_V2.sha256` + `ORACLE_V3.sha256`):** Verifies all three frozen physics oracles are bit-exact and unmodified.
2. **Gate 2 (Zero-Warning Build + 44 Adversarial Oracle Tests):** Compiles with `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` and passes all 12 v1 tests (`tests/test_oracle.cpp`), all 16 v2 tests (`tests/test_v2_oracle.cpp`), and all 16 v3 tests (`tests/test_v3_oracle.cpp`).
3. **Gate 3 (Full v1 + v2 + v3 Silicon Benchmarks + JSON Contract Audit + Zero-CDN Dashboard):** Runs `bench_cae`, `bench_cae_v2`, and `bench_cae_v3`, audits every residual, energy balance, incompressibility bound, Ghia target, 3D speedup (`>= 20×`), modal orthogonality (`< 1e-9`), CHT speedup (`>= 8×` on `129²`) & monotonic velocity sweep, 3D Hex8 speedup (`>= 5×`) & von Mises stress, Helmholtz residual (`< 1e-12`), and regenerates Zero-CDN `site/index.html`.
4. **Gate 4 (ASan + UBSan Sanitizer Audit):** Recompiles with `-fsanitize=address,undefined -fno-omit-frame-pointer` and runs all 3 oracle test suites and all 3 `--smoke` benchmarks with zero leaks and zero UB.
