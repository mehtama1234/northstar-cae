# NorthStar-CAE v4.0.0

**Hardware-Verified Multiphysics CAE Engine in C++20 (x86_64 AVX2+FMA + OpenMP): 1D Compressible Euler Shock-Tube (MUSCL-HLLC), 2D Electromagnetic Maxwell Yee-Grid FDTD, 2D Total Lagrangian Nonlinear Elasticity FEM, 2D CHT Cold-Plate, 3D Hex8 Linear Elasticity FEM, 2D RF/Photonic Waveguide Helmholtz, Incompressible Navier-Stokes CFD, 2D/3D Thermal Multigrid, Adjoint Topology Optimization & Structural Modal Vibration**

NorthStar-CAE is a self-contained, zero-dependency C++20 computational engineering engine built under a strict **"No Self-Grading" Engineering Contract**: every compressible shock-tube solve, 2D Maxwell FDTD wavefield, nonlinear large-deformation elasticity equilibrium, coupled CHT advection-diffusion solve, 2D incompressible CFD solve, 2D/3D thermal solve, 2D Q4 & 3D Hex8 elasticity FEM solve, 2D RF/photonic Helmholtz wavefield solve, modal eigenpair, and analytical adjoint sensitivity vector is verified against four independent, SHA-256 locked FP64 physics oracles (`oracle/pde_oracle.hpp` pinned in `ORACLE.sha256`, `oracle/cfd_modal_oracle.hpp` pinned in `ORACLE_V2.sha256`, `oracle/cae_v3_oracle.hpp` pinned in `ORACLE_V3.sha256`, and `oracle/cae_v4_oracle.hpp` pinned in `ORACLE_V4.sha256`).

---

## Verified Silicon Results (`x86_64` Intel Xeon, 4 cores, AVX2+FMA, `g++ 13.3.0 -O3 -march=native -fopenmp`)

> `measured_on_silicon: true` | `gpu_measured: false` | Telemetry: [`results/cae_v1_results.json`](results/cae_v1_results.json), [`results/cae_v2_results.json`](results/cae_v2_results.json), [`results/cae_v3_results.json`](results/cae_v3_results.json) & [`results/cae_v4_results.json`](results/cae_v4_results.json) | Interactive Zero-CDN Dashboard: [`site/index.html`](site/index.html)

---

### v4.0.0 Multiphysics Suite (Compressible Euler MUSCL-HLLC, 2D Maxwell Yee FDTD & 2D Total Lagrangian Nonlinear FEM)

#### 1. `v10` 1D Compressible Euler Sod Shock-Tube (`γ = 1.4`, Exact Riemann `p* = 0.30313`, `u* = 0.92745` at `t = 0.20`)

Comparing scalar 1st-order HLLC finite-volume vs **Temporal Halo-Blocked AVX2+FMA+OpenMP 2nd-Order MUSCL-Hancock (MC Limiter) + Single-Side Blended HLLC**:

| Cells | `v0` Scalar 1st-Order HLLC | `v10` AVX2+OMP MUSCL-HLLC | `v10 / v0` | Mass Err | Momentum Err | Energy Err | `L1(ρ)` | `L1(p)` | Oracle |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **2,000** | 189.66 ms | **36.75 ms** (1,171 steps) | **5.16×** | `4.244e-14` | `4.163e-16` | `4.667e-14` | `0.000294` | `0.000146` | PASS |
| **8,000** | 3,031.27 ms | **327.61 ms** (4,681 steps) | **9.25×** | `2.286e-13` | `5.551e-17` | `1.453e-13` | `0.000098` | `0.000042` | PASS |

- Strict positivity (`min ρ = 0.125 > 0`, `min p = 0.100 > 0`), exact discrete conservation of mass, momentum (including exact boundary pressure impulse `(p_L - p_R) * t_final`), and total energy (`< 1e-12`), and sharp shock/contact capturing (`L1(ρ) = 9.8e-5 < 0.01`).

#### 2. `v11` 2D Electromagnetic Maxwell Yee-Grid FDTD (`TMz: Ez, Hx, Hy`, 400 Steps, `CFL = 0.50 < 0.7071`)

Comparing textbook scalar Yee FDTD vs **L1-Wavefront Row-Padded 2×-Unrolled AVX2+FMA+OpenMP Fused Yee Engine** (zero STLF stalls via register-shifted `Hy_w` & `Ez_e`, double-buffered halo mailboxes):

| Case | Grid | `v0` Scalar FDTD | `v11` AVX2+FMA+OMP | `v11 / v0` | Throughput | Poynting Energy Err | PEC BC Err | Oracle |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **PEC Resonant Cavity** | `128×128` | 43.95 ms | **6.75 ms** | **6.51×** | `970.5 Mcells/s` | `8.704e-15` | `0.000e+00` | PASS |
| **PEC Resonant Cavity** | `256×256` | 196.30 ms | **19.24 ms** | **10.20×** | `1,362.5 Mcells/s` | `1.424e-14` | `0.000e+00` | PASS |
| **Dielectric Slab WG (`ε_r = 4`)** | `128×128` | 45.38 ms | **4.93 ms** | **9.21×** | `1,330.3 Mcells/s` | `4.841e-15` | `0.000e+00` | PASS |

#### 3. `v12` 2D Total Lagrangian Large-Deformation Nonlinear Elasticity Cantilever (`16×4` Q4 = 85 nodes, 170 total / 160 free DOFs)

St. Venant-Kirchhoff hyperelasticity (`E = 0.1 MPa`, `ν = 0.30`, `F_tip = -1.0 N`, `2×2` Gauss quadrature, Green-Lagrange strain `E = ½(FᵀF - I)`, 2nd Piola-Kirchhoff stress `S = λ tr(E) I + 2μ E`) solved with **Exact Consistent Tangent (`K_mat + K_geo`) Newton-Raphson + 8 Load Steps**:

| Formulation | Tip `u_x` (m) | Tip `u_y` (m) | Time (ms) | `\|\|f_int(u) - f_ext\|\|_inf` | Fixed BC Err | `min det(F)` | v4 NL Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| Linear Small-Strain Reference | `0.00000` | `-0.31584` | 0.25 | `1.330e+02` | `0.000e+00` | — | REJECTED |
| **`v12` Total Lagrangian Newton-Raphson** | **`-0.05154`** | **`-0.28896`** | **10.87** (39 iters) | **`2.284e-12`** | **`0.000e+00`** | **`0.9653`** | **PASS** |

- **Verified Large-Deflection Geometric Stiffening:** **`+8.51%`** stiffness increase (`|u_y|` drops from `0.31584 m` to `0.28896 m`) with physical axial foreshortening (`u_x = -0.05154 m`) and textbook quadratic Newton convergence on the final load step: `3.125e-02 → 1.352e+00 → 2.332e-03 → 1.866e-04 → 9.059e-10 → 2.284e-12`.

---

### v3.0.0 Multiphysics Suite (2D CHT Cold-Plate, 3D Hex8 Linear Elasticity FEM & 2D RF/Photonic Waveguide Helmholtz)

- **`v7` 2D Liquid-Cooled AI Cold-Plate CHT (`1000 W`, `129×129`):** **`66.1×` speedup** (`151.19 ms` vs `9,999.59 ms`), `||r||_inf < 1e-12`, advective energy balance `2.074e-13`, verified monotonic `-66.25 K` peak `T_max` drop across coolant velocity sweep (`0.25 → 2.00 m/s`) (**PASS**).
- **`v8` 3D Hex8 Linear Elasticity Cantilever (`24×8×8`, `6,075` DOFs):** **`5.8×` speedup** (`24.29 ms` vs `139.80 ms`), `||K_3D u - f||_inf = 2.976e-12`, `σ_vm,max = 0.2618 MPa`, fixed BC `0.0` (**PASS**).
- **`v9` 2D RF/Photonic Waveguide Helmholtz (`129×129`, `k = 12.0`):** **`32.1×` speedup** (`322.46 ms` vs `10,340.60 ms`), `||HE - f||_inf = 4.164e-13`, BC err `0.0` (**PASS**).

### v2.0.0 Multiphysics Suite (CFD, 3D Thermal Multigrid & Structural Modal Vibration)

- **`v4` 2D Incompressible Navier-Stokes Lid-Driven Cavity (`Re = 100`, `65×65` MAC):** `max ||div||_inf < 1e-12` across `3,664` steps, Ghia-Ghia-Shin match `u_min = -0.21274` (ref `-0.21090`), primary vortex `(0.6154, 0.7385)`, Pressure-Poisson speedup **`241×`** on `129²` (**PASS**).
- **`v5` 3D-Stacked Multi-Die AI Chiplet Thermal (`65³` = `274,625` nodes, `500 W`):** **`77.8×` speedup** (`227.95 ms` vs `17,739.42 ms`), `||r||_inf < 1e-12`, 3D energy balance `1.882e-12` (**PASS**).
- **`v6` 2D Structural Modal Vibration (`60×20` Q4 MBB, `V = 50%`):** **`ω_1 +104.76%`** (`λ_1 +319.29%`) at identical mass, `M`-orthogonality `1.110e-15` (**PASS**).

### v1.0.0 Core Suite (2D Cold-Plate Thermal Multigrid & Adjoint Topology Optimization)

- **`v0 → v1 → v2` 2D Cold-Plate Thermal Multigrid (`129²`, `257²`, `513²`):** **`>60×` speedup** on `513×513` (`263,169` nodes), `||AT - b||_inf < 1e-12`, energy balance `< 1e-12` (**PASS**).
- **`v3(a)` & `v3(b)` Adjoint Topology Optimization:** Cold-plate peak `T_max` `-155.87 K` (`-50.41%` compliance); MBB structural compliance `-79.40%` (`94.7%` 45° overhang OK), FD sensitivity `< 1e-5` (**PASS**).

---

## Repository Structure

```text
northstar-cae/
├── ORACLE.sha256                      # SHA-256 lockfile for v1 oracle/pde_oracle.hpp (bit-exact)
├── ORACLE_V2.sha256                   # SHA-256 lockfile for v2 oracle/cfd_modal_oracle.hpp (bit-exact)
├── ORACLE_V3.sha256                   # SHA-256 lockfile for v3 oracle/cae_v3_oracle.hpp (bit-exact)
├── ORACLE_V4.sha256                   # SHA-256 lockfile for v4 oracle/cae_v4_oracle.hpp
├── oracle/
│   ├── pde_oracle.hpp                 # Frozen v1 FP64 2D thermal, Q4 elasticity & FD sensitivity oracle
│   ├── cfd_modal_oracle.hpp           # Frozen v2 FP64 CFD MAC, 3D thermal & modal eigenvalue oracle
│   ├── cae_v3_oracle.hpp              # Frozen v3 FP64 2D CHT, 3D Hex8 elasticity & 2D Helmholtz oracle
│   └── cae_v4_oracle.hpp              # Frozen v4 FP64 Sod Riemann, 2D Maxwell FDTD & Nonlinear FEM oracle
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
│   ├── v9_helmholtz_waveguide.hpp     # v3 2D RF/Photonic Helmholtz Shifted-Laplacian MG-BiCGSTAB
│   ├── v10_euler_hllc.hpp             # v4 1D Compressible Euler Scalar HLLC vs AVX2+OMP MUSCL-Hancock HLLC
│   ├── v11_maxwell_fdtd.hpp           # v4 2D Maxwell Yee FDTD Scalar vs L1-Wavefront AVX2+FMA+OMP
│   └── v12_nonlinear_fem.hpp          # v4 2D Total Lagrangian Nonlinear Elasticity Consistent-Tangent Newton
├── tests/
│   ├── test_oracle.cpp                # 12 adversarial & positive unit tests for v1 oracle
│   ├── test_v2_oracle.cpp             # 16 adversarial & positive unit tests for v2 oracle
│   ├── test_v3_oracle.cpp             # 16 adversarial & positive unit tests for v3 oracle
│   └── test_v4_oracle.cpp             # 18 adversarial & positive unit tests for v4 oracle
├── bench/
│   ├── bench_cae.cpp                  # v1 silicon benchmark & JSON exporter
│   ├── bench_cae_v2.cpp               # v2 silicon benchmark & JSON exporter
│   ├── bench_cae_v3.cpp               # v3 silicon benchmark & JSON exporter
│   └── bench_cae_v4.cpp               # v4 silicon benchmark & JSON exporter
├── scripts/
│   ├── run_all_gates.sh               # 4-gate v1–v4 verification & ASan+UBSan audit script
│   └── build_site.py                  # Zero-CDN interactive v1–v4 SVG dashboard generator
├── results/
│   ├── cae_v1_results.json            # Verified v1 silicon telemetry & field maps
│   ├── cae_v2_results.json            # Verified v2 CFD, 3D thermal & modal telemetry
│   ├── cae_v3_results.json            # Verified v3 CHT, 3D Hex8 & Helmholtz telemetry
│   └── cae_v4_results.json            # Verified v4 Sod Euler, Maxwell FDTD & Nonlinear FEM telemetry
├── site/
│   └── index.html                     # Zero-CDN self-contained interactive SVG dashboard
└── .github/workflows/ci.yml           # GitHub Actions CI running ./scripts/run_all_gates.sh
```

---

## Quickstart & Verification Gates

Run all 4 v1–v4 engineering gates locally:

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1 (`ORACLE.sha256` through `ORACLE_V4.sha256`):** Verifies all four frozen physics oracles are bit-exact and unmodified.
2. **Gate 2 (Zero-Warning Build + 62 Adversarial Oracle Tests):** Compiles with `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` and passes all 12 v1 tests (`tests/test_oracle.cpp`), 16 v2 tests (`tests/test_v2_oracle.cpp`), 16 v3 tests (`tests/test_v3_oracle.cpp`), and 18 v4 tests (`tests/test_v4_oracle.cpp`).
3. **Gate 3 (Full v1–v4 Silicon Benchmarks + JSON Contract Audit + Zero-CDN Dashboard):** Runs `bench_cae`, `bench_cae_v2`, `bench_cae_v3`, and `bench_cae_v4`, audits every residual, conservation law, speedup bound (`>= 5×` Sod Euler `N=8,000`, `>= 10×` Maxwell FDTD `256²`, `< 1e-11` Nonlinear FEM equilibrium & geometric stiffening), and regenerates Zero-CDN `site/index.html`.
4. **Gate 4 (ASan + UBSan Sanitizer Audit):** Recompiles with `-fsanitize=address,undefined -fno-omit-frame-pointer` and runs all 4 oracle test suites and all 4 `--smoke` benchmarks with zero leaks and zero UB.
