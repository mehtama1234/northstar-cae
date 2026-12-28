# NorthStar-CAE v1.0.0

**Hardware-Verified Multiphysics CAE & Adjoint Topology Optimization in C++20 (x86_64 AVX2+FMA + OpenMP)**

NorthStar-CAE is a self-contained, zero-dependency C++20 computational engineering engine built under a strict **"No Self-Grading" Engineering Contract**: every thermal PDE solve, 2D plane-stress elasticity FEM solve, and analytical adjoint sensitivity vector is verified against an independent, SHA-256 locked FP64 physics oracle (`oracle/pde_oracle.hpp` pinned in `ORACLE.sha256`).

---

## Verified Silicon Results (`x86_64` Intel Xeon, 4 cores, AVX2+FMA, `g++ 13.3.0 -O3 -march=native -fopenmp`)

> `measured_on_silicon: true` | `gpu_measured: false` | Full machine-readable output: [`results/cae_v1_results.json`](results/cae_v1_results.json) | Interactive Zero-CDN Dashboard: [`site/index.html`](site/index.html)

### 1. 1000 W Multi-Chiplet AI GPU Cold-Plate Thermal PDE Solver Evolution

Solving `-div(k(x,y) * t * grad T) + h_conv(x,y) * (T - T_coolant) = q_gpu(x,y)` (vertex-centered conservative FVM, homogeneous Neumann boundaries, exact `Q_in = 1000.0 W`) to discrete residual `||A*T - b||_inf < 1e-12` and global energy balance `|Q_in - Q_out| / Q_in < 1e-11`:

| Grid | Nodes | `v0` Scalar SOR | `v1` AVX2+FMA RB-SOR + OMP | `v2` AVX2+FMA Full Multigrid | `v1 / v0` | `v2 / v0` | `v2 \|\|r\|\|_inf` | Energy Balance | `T_max` (°C) | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **129×129** | 16,641 | 128.24 ms | 19.44 ms | **9.90 ms** | 6.6× | **13.0×** | `8.018e-13` | `2.740e-14` | 87.64 | PASS |
| **257×257** | 66,049 | 871.38 ms | 94.92 ms | **27.66 ms** | 9.2× | **31.5×** | `4.504e-13` | `1.148e-14` | 87.49 | PASS |
| **513×513** | 263,169 | 9,274.39 ms | 615.21 ms | **88.45 ms** | 15.1× | **104.8×** | `4.039e-13` | `9.208e-15` | 87.69 | PASS |

### 2. `v3(a)` AI GPU Cold-Plate Thermal Topology Optimization (`SIMP + Self-Adjoint + OC`)

- **Grid:** `65×65` (4,225 nodes, 45 OC iterations, `321.66 ms` total wall time using `v2` Multigrid inside the loop)
- **Copper Volume Fraction:** `0.400000` (constraint `<= 0.400000 + 1e-6`)
- **Thermal Compliance:** `225,131.95 -> 111,643.77 W·K` (**-50.41%**)
- **Peak Junction Temperature `T_max`:** `339.17 °C -> 183.30 °C` (**-155.87 K**)
- **Frozen Oracle Verification:** `||AT - b||_inf = 3.133e-13 < 1e-12`, Energy Balance `2.103e-14 < 1e-11`
- **Finite-Difference Adjoint Sensitivity Check:** `max_rel_err = 1.191e-06 < 1e-5` (**PASS**)

### 3. `v3(b)` Structural MBB Half-Beam 2D Elasticity Topology Optimization (`Q4 FEM + SSOR-PCG + SIMP + OC`)

- **Mesh:** `60×20` bilinear Q4 elements (`2,562` DOFs, 70 OC iterations, `2,321.67 ms`)
- **Volume Fraction:** `0.499999` (constraint `<= 0.500000 + 1e-6`)
- **Structural Compliance `f^T u`:** `1007.022 -> 207.478` (**-79.40%**)
- **Max von Mises Stress (solid elements):** `1.4629 -> 1.8470`
- **Manufacturability Diagnostics:** Grayness `0.2019` | Checkerboard `0.0173` | 45° Overhang Support `94.7%`
- **Frozen Oracle Verification:** `||Ku - f||_inf = 7.990e-13 < 1e-10`, Energy Consistency `9.633e-12`
- **Finite-Difference Adjoint Sensitivity Check:** `max_rel_err = 1.929e-07 < 1e-5` (**PASS**)

---

## Repository Structure

```text
northstar-cae/
├── ORACLE.sha256                  # SHA-256 lockfile for oracle/pde_oracle.hpp
├── oracle/
│   └── pde_oracle.hpp             # Frozen FP64 thermal PDE, Q4 elasticity FEM & FD sensitivity oracle
├── solvers/
│   ├── v0_scalar_sor.hpp          # Scalar FP64 SOR baseline + conservative FVM stencil builder
│   ├── v1_avx2_rb_sor.hpp         # AVX2+FMA split Red-Black SOR + OpenMP solver
│   ├── v2_avx2_multigrid.hpp      # AVX2+FMA+OpenMP Full Geometric Multigrid (FMG + V-cycles)
│   └── v3_adjoint_topo_opt.hpp    # Thermal cold-plate & structural MBB beam adjoint topology optimizers
├── tests/
│   └── test_oracle.cpp            # 12 adversarial & positive unit tests for the frozen oracle
├── bench/
│   └── bench_cae.cpp              # Full silicon benchmark, oracle verifier & JSON exporter
├── scripts/
│   ├── run_all_gates.sh           # 4-gate hardware verification & ASan+UBSan audit script
│   └── build_site.py              # Zero-CDN dashboard generator
├── results/
│   └── cae_v1_results.json        # Verified silicon telemetry & downsampled field maps
├── site/
│   └── index.html                 # Zero-CDN interactive SVG dashboard
└── .github/workflows/ci.yml       # GitHub Actions CI running all 4 gates
```

---

## Quickstart & Verification Gates

Run all 4 engineering gates locally:

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1 (`ORACLE.sha256`):** Verifies `oracle/pde_oracle.hpp` has not been modified.
2. **Gate 2 (Zero-Warning Build + Adversarial Oracle Suite):** Compiles with `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror` and passes all 12 adversarial unit tests in `tests/test_oracle.cpp`.
3. **Gate 3 (Silicon Benchmark + JSON Contract Audit):** Runs `bench_cae` across `129×129`, `257×257`, `513×513` thermal grids and both `v3` topology optimizers, auditing every residual, energy balance, volume constraint, FD sensitivity error, and speedup threshold, then regenerates `site/index.html`.
4. **Gate 4 (ASan + UBSan Sanitizer Audit):** Recompiles with `-fsanitize=address,undefined -fno-omit-frame-pointer` and runs `test_oracle` and `bench_cae --smoke` with zero leaks and zero UB.
