# NorthStar-CAE v11.0.0

**Hardware-Verified Multiphysics CAE Engine in C++20 (x86_64 AVX2+FMA + OpenMP) + Backwards-Compatible C ABI v11 (`libnorthstar_cae.so`) & Zero-Dep Python `ctypes` SDK: 2D Plane-Strain von Mises $J_2$ Elasto-Plasticity Return-Mapping FEM (Lamé–Hill & Notched Plate), 2D Coupled Electro-Thermal Joule-Heating PDE (1,000 A Copper Busbar with $\sigma(T)$), 2D Natural-Convection Boussinesq Thermal Plume (De Vahl Davis), 3D Elastodynamic Stress-Wave Solver (Virieux Staggered-Grid), 3D Magnetostatics Busbar & Coil, 2D LEFM Fracture-Mechanics J-Integral & Paris Fatigue Life, 3D CHT Pin-Fin Liquid-Cooled Cold-Plate, Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity, D2Q9 LBM Navier-Stokes & Karman Vortex Street, Structural Buckling Eigenvalue (Euler Columns & Kirchhoff Plates), 2D Airfoil Vortex-Panel Aerodynamics, 2D Acoustic / Ultrasonic NDT Wave Engine, Coupled 1D FSI Micro-Channel (Aitken), 2D Coupled Thermo-Mechanical Cold-Plate, 1D Compressible Euler Shock-Tube (MUSCL-HLLC), 2D Maxwell Yee-Grid FDTD, 2D Total Lagrangian Nonlinear FEM, 2D CHT, 3D Hex8 FEM, 2D RF/Photonic Helmholtz, Incompressible CFD, 2D/3D Thermal Multigrid, Adjoint Topology Optimization & Structural Modal Vibration**

NorthStar-CAE is a self-contained, zero-dependency C++20 computational engineering engine built under a strict **"No Self-Grading" Engineering Contract**: every 2D von Mises $J_2$ elasto-plasticity return-mapping FEM solve, 2D coupled electro-thermal Joule-heating solve, 2D natural-convection Boussinesq cavity solve, 3D elastodynamic stress-wave propagation & symplectic energy run, 3D magnetostatic vector-potential/flux/inductance solve, 2D LEFM crack-tip $J$-integral & Paris fatigue life solve, 3D CHT cold-plate solve, coupled 2D vibro-acoustic frequency-response solve, D2Q9 LBM Navier-Stokes Poiseuille/Karman flow solve, linearized structural buckling eigenpair (Euler columns & Kirchhoff plates), 2D airfoil vortex-panel potential-flow lift/pressure solve, 2D acoustic/ultrasonic NDT wavefield, coupled FSI equilibrium, 2D thermo-mechanical thermal-stress solve, compressible shock-tube solve, 2D Maxwell FDTD wavefield, nonlinear large-deformation elasticity equilibrium, coupled CHT advection-diffusion solve, 2D incompressible CFD solve, 2D/3D thermal solve, 2D Q4 & 3D Hex8 elasticity FEM solve, 2D RF/photonic Helmholtz wavefield solve, modal eigenpair, and analytical adjoint sensitivity vector is verified against eleven independent, SHA-256 locked FP64 physics oracles (`ORACLE.sha256` through `ORACLE_V11.sha256`).

---

## Verified Silicon Results (`x86_64` Intel Xeon, 4 cores, AVX2+FMA, `g++ 13.3.0 -O3 -march=native -fopenmp`)

> `measured_on_silicon: true` | `gpu_measured: false` | Telemetry: [`results/cae_v1_results.json`](results/cae_v1_results.json) through [`results/cae_v11_results.json`](results/cae_v11_results.json) | Interactive Zero-CDN Dashboard: [`site/index.html`](site/index.html)

---

### v11.0.0 Multiphysics Suite (2D von Mises $J_2$ Elasto-Plasticity FEM, 2D Coupled Electro-Thermal Joule-Heating Busbar & C ABI v11)

#### 1. `v25` 2D Plane-Strain von Mises $J_2$ Elasto-Plasticity Return-Mapping FEM (`B-bar` Q4 + Consistent Algorithmic Tangent)

Incremental Newton-Raphson with exact radial-return mapping and selective volumetric `B-bar` Q4 elements on an internally pressurized thick-walled steel cylinder (`a = 100 mm`, `b = 200 mm`, `E = 210 GPa`, `ν = 0.30`, `σ_y0 = 250 MPa`, analytical Lamé–Hill first yield `p_y = 108.25 MPa`, limit pressure `p_lim = 200.10 MPa`) and a notched tension plate (`H = 5 GPa`):

| Case (`24×20` Cyl / `18×22` Notch) | `p` (MPa) | `H` (MPa) | `c_FEM / c_Exact` (mm) | Rel Err | Equilibrium `\|\|f_int - f_ext\|\|_inf` | Max Yield Viol `f` | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **Lamé–Hill Cylinder (`p=140`)** | `140` | `0` | `116.65 / 116.84` | **`0.16%`** | `1.62e-11` | `8.53e-14` | **PASS** |
| **Lamé–Hill Cylinder (`p=165`)** | `165` | `0` | `135.38 / 134.82` | **`0.42%`** | `1.78e-11` | `1.14e-13` | **PASS** |
| **Lamé–Hill Cylinder (`p=180`)** | `180` | `0` | `149.96 / 149.77` | **`0.13%`** | `3.31e-11` | `1.14e-13` | **PASS** |
| **Hardening Cylinder (`p=165`)** | `165` | `5,000` | `max σ_vm = 255.14 MPa` | — | `2.43e-11` | `1.14e-13` | **PASS** |
| **Notched Tension Plate** | `185` | `5,000` | `18/1,584 GPs plastic` | — | `4.09e-12` | `< 1e-12` | **PASS** |

- **4-Core OpenMP 16-Case Parametric Yield/Pressure Sweep (`24×20`):** `16/16` oracle-verified (`max c_err = 1.19% < 3%`, `max eq_res < 1e-10`), achieving **`2.47×` OpenMP speedup** (`199.79 ms` vs `492.76 ms` serial).

#### 2. `v26` AVX2+FMA 2D Coupled Electro-Thermal Joule-Heating PDE ($\sigma(T) = \sigma_0 / (1 + \alpha_T (T - T_0))$)

Nonlinear Picard-coupled current-continuity $\nabla\cdot(\sigma(T)\nabla V) = 0$ and thermal diffusion $-\nabla\cdot(k\nabla T) = \sigma(T)|\nabla V|^2$ on a `1,000 A` AI-rack copper busbar (`200 × 40 × 2 mm`, `σ_0 = 5.8e7 S/m`, `α_T = 0.00393 /K`, `k = 390 W/(m·K)`, `T_0 = 25 °C`):

| Configuration | Grid | Current `I` (A) | `P_Joule` (W) | `T_max` (°C) | Energy Conservation `\|P - Q_out\|/P` | Speedup / Analytical | Oracle |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| **1D Uniform Copper Busbar** | `128×32` | `1,000.00` | `47.48` | `63.93` | **`1.71e-13`** | Kohlrausch `ΔT` err **`0.0031%`** (`38.929 / 38.930 K`) | **PASS** |
| **1,000 A Constricted Neck (`50%`)** | `192×96` | `1,000.00` | `70.40` | **`104.67`** (`+40.74 K`) | **`8.66e-13`** | **`3.82×` AVX2+FMA Line-PCG** (`262.86 ms` vs `1,004.56 ms`), diff `1.15e-13` | **PASS** |

#### 3. Backwards-Compatible C ABI v11 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "11.0.0"` and `ns_cae_abi_version() -> 11`, preserves 100% of v5–v10 symbols, and exports **`ns_cae_j2_plasticity_2d`** and **`ns_cae_joule_electrothermal_2d`**, with `tests/test_cabi_v5.py` through `tests/test_cabi_v11.py` (7/7) and 20/20 v11 oracle + adversarial tests passing under ASan+UBSan (0 warnings, 0 leaks, 0 UB).

---

### v10.0.0 Multiphysics Suite (2D Natural-Convection Boussinesq Cavity, 3D Elastodynamics Stress-Wave & C ABI v10)

#### 1. `v23` AVX2+OpenMP 2D Natural-Convection Boussinesq Thermal Plume Solver (De Vahl Davis Benchmark, `Pr = 0.71`)

Coupled streamfunction-vorticity-energy ($\psi, \omega, \theta$) Red-Black SOR with 2nd-order Woods wall vorticity and mirror-ghost adiabatic top/bottom walls on the differentially heated square cavity ($Ra \in \{10^3, 10^4, 10^5\}$):

| Rayleigh `Ra` | Grid | Time (ms) | `Nu_avg` | De Vahl Davis (1983) | Rel Err | `\|\psi\|_max` (ref) | Heat-Flux Balance `\|Nu_h-Nu_c\|/Nu_h` | Poisson Res | Oracle |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`10^3`** | `41×41` | `55.90` | **`1.1161`** | `1.118` | **`0.17%`** | `1.174` (`1.174`) | `1.51e-13` | `4.92e-11` | **PASS** |
| **`10^4`** | `65×65` | `467.14` | **`2.2416`** | `2.243` | **`0.06%`** | `5.075` (`5.071`) | `1.19e-15` | `8.70e-11` | **PASS** |
| **`10^5`** | `65×65` | `1,297.45` | **`4.5288`** | `4.519` | **`0.22%`** | `9.608` (`9.612`) | `9.81e-16` | `3.69e-10` | **PASS** |

- **AVX2+OpenMP vs Scalar Baseline (`65×65`, `Ra = 10^4`):** **`3.15×` speedup** (`486.82 ms` / 3,900 iters vs `1,531.28 ms` / 13,100 iters scalar GS), both passing the frozen v10 oracle (`ORACLE_V10.sha256`).

#### 2. `v24` AVX2+FMA+OpenMP 3D Elastodynamic Velocity-Stress Staggered-Grid Wave Solver (Virieux Leapfrog)

3D Virieux staggered-grid elastodynamics (6 stress + 3 velocity fields per cell) on periodic Aluminum 6061-T6 and Structural Steel solid blocks:

| Material / Benchmark | Grid | `c_P` Meas / Exact (`m/s`) | `c_S` Meas / Exact (`m/s`) | Symplectic `dE/E_0` (200 steps) | Scalar vs AVX2 Diff | Throughput / Speedup | Oracle |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| **Aluminum 6061-T6** (`E=69 GPa, ν=0.33`) | `32×32×32` | `6039.8 / 6153.4` (`1.85%`) | `3038.3 / 3099.6` (`1.98%`) | **`1.73e-14`** | **`2.06e-15`** | `85.5 Mcells/s` | **PASS** |
| **Structural Steel** (`E=210 GPa, ν=0.30`) | `32×32×32` | `5890.2 / 6001.0` (`1.85%`) | `3145.0 / 3207.7` (`1.95%`) | **`2.10e-14`** | `< 1e-14` | — | **PASS** |
| **AVX2+FMA+OMP Throughput** | `48×48×48` | — | — | `< 1e-13` | `< 1e-12` | **`127.4 Mcells/s` (`3.83×` vs scalar)** | **PASS** |

#### 3. Backwards-Compatible C ABI v10 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "10.0.0"` and `ns_cae_abi_version() -> 10`, preserves 100% of v5–v9 symbols, and exports **`ns_cae_natural_convection_2d`** and **`ns_cae_elastodynamics_3d`**, with `tests/test_cabi_v5.py` through `tests/test_cabi_v10.py` (7/7) and 20/20 v10 oracle + adversarial tests passing under ASan+UBSan (0 warnings, 0 leaks, 0 UB).

---

### v9.0.0 Multiphysics Suite (3D Magnetostatics Busbar & Coil, 2D LEFM Fracture J-Integral & Paris Fatigue & C ABI v9)

#### 1. `v21` AVX2+FMA+OpenMP 3D Magnetostatic Busbar & Coil Solver (`25×25×25` = 15,625 cells, `I = 1,000 A`)

3D Yee-edge Cartesian magnetostatics solving Coulomb-gauge vector potential $-\nabla_h^2 \mathbf{A} = \mu_0 \mathbf{J}$ inside a `0.24 m` PEC enclosure (`I = 1,000 A` AI rack DC busbar loop) with exact staggered curl $\mathbf{B} = \nabla_h^+ \times \mathbf{A}$:

| Solver / Check | Time (ms) | Iters | Speedup | Poisson Res | `\|\|div B\|\|/\|\|B\|\|` | Energy Match `\|U_J-U_B\|/U_B` | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`v0` Scalar GS** | 327.03 | 1,456 | 1.00× | `8.553e-12` | `1.719e-16` | `1.147e-11` | **PASS** |
| **`v21` AVX2+OMP RB-SOR** | **31.04** | **112** | **10.53×** | `2.061e-13` | **`1.798e-16`** | **`8.102e-14`** | **PASS** |
| **Analytical Coaxial (`5/25 mm`)** | — | — | — | `L' = 321.89 nH/m` | `rel_err = 0.000e+00` | Busbar `L = 305.57 nH`, `U_B = 0.1528 J` | **PASS** |

- Exact discrete solenoidal flux density (`div B = 1.798e-16`), exact magnetic energy identity (`8.102e-14`), and center flux density `Bz = 8.578 mT` matching free-space Biot-Savart (`9.428 mT`, 9% PEC shield image shift).

#### 2. `v22` 2D LEFM Crack-Tip Stress Intensity (`K_I`), 3-Ring Domain `J`-Integral & Paris Fatigue Life (`50×60` Q4 FEM, `6,222` DOFs)

Upper-half symmetric Single-Edge Notched Tension (SENT) 4340 alloy steel plate (`E = 210 GPa`, `ν = 0.30`, `σ_0 = 25 MPa`, `K_IC = 60 MPa√m`, `a_crit = 0.404 m`) solved via banded Cholesky $L L^T$ with 3-ring Eshelby domain $J$-integral and Paris-law cycle integration ($da/dN = 1.5\times 10^{-11}(\Delta K)^{3.0}$):

| Crack Ratio `a/W` | `K_I` FEM (`MPa√m`) | `K_I` Exact (Tada) | Rel Err | 3-Ring `J` Spread | Safety Factor `K_IC/K_I` | Paris Fatigue `N_f` | Eq Residual | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`0.20`** | `26.559` | `27.083` | `1.93%` | `0.044%` | `2.26` | `257,655` | `6.267e-13` | **PASS** |
| **`0.30`** | `39.553` | `40.170` | `1.54%` | `0.037%` | `1.52` | `62,300` | `1.707e-12` | **PASS** |
| **`0.40`** | `58.083` | `59.076` | `1.68%` | `0.025%` | `1.03` | `1,252` | `3.172e-12` | **PASS** |

- **4-Core OpenMP Parametric Crack-Length Sweep (16 ratios `a/W ∈ [0.16, 0.46]`):** `16/16` oracle-verified (`max eq res = 3.369e-12`, `max J-spread = 0.044%`, `max K_I err = 2.34%`), achieving **`2.17×` OpenMP speedup** (`169.61 ms` vs `367.37 ms` serial).

#### 3. Backwards-Compatible C ABI v9 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "9.0.0"` and `ns_cae_abi_version() -> 9`, preserves 100% of v5–v8 symbols, and exports **`ns_cae_magnetostatics_3d`** and **`ns_cae_fracture_j_integral`**, with `tests/test_cabi_v5.py` (6/6), `tests/test_cabi_v6.py` (6/6), `tests/test_cabi_v7.py` (7/7), `tests/test_cabi_v8.py` (7/7), and `tests/test_cabi_v9.py` (7/7) all passing.

---

### v8.0.0 Multiphysics Suite (3D CHT Pin-Fin Cold-Plate, Coupled 2D Vibro-Acoustic Cavity-Plate & C ABI v8)

#### 1. `v19` AVX2+FMA+OpenMP 3D Conjugate Heat Transfer (CHT) Pin-Fin Liquid-Cooled AI Cold-Plate (`33×33×17`, `1,000 W`)

3D Cartesian finite-volume CHT (`18,513` cells) with bottom `1,000 W` GPU die heat source, copper baseplate + 3D copper pin-fin array (`k = 390 W/(m·K)`), and liquid coolant channels (`k = 0.60 W/(m·K)`, `0.06 kg/s`) solved via **AVX2+FMA+OpenMP Zebra Z-Line-Preconditioned BiCGSTAB**:

| Configuration | Grid | Time (ms) | Iters | Rel Residual `\|\|AT-b\|\|/\|\|b\|\|` | 3D Energy Conservation | Junction `T_max` | Oracle |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| **`v19` 3D Pin-Fin Cold-Plate** | `33×33×17` | **94.52** | 48 | `7.903e-12` | `2.464e-13` | **`166.27 °C`** (`-7.39 °C`) | **PASS** |
| **`v19` Flat Copper Baseplate** | `33×33×17` | 74.39 | 39 | `4.81e-12` | `5.04e-13` | `173.65 °C` | **PASS** |
| **Matched Speedup (`v0` GS vs `v19`)** | `21×21×11` | `2,825.15` → **`35.51`** | `48,650` → `32` | **`79.55×` speedup** | `< 1e-10` (both) | `T_out = 28.99 °C` | **PASS** |

- Exact global 3D energy balance (`2.464e-13`), strict discrete maximum-principle monotonicity (`T_in = 25.00°C <= T(x,y,z) <= T_max`), and verified **`7.39°C` junction `T_max` reduction** for the 3D pin-fin array over a flat baseplate at identical `1,000 W` load and `0.06 kg/s` coolant mass flow.

#### 2. `v20` Coupled 2D Vibro-Acoustic Structural-Plate & Acoustic-Cavity Engine (`50–800 Hz`, 64-Frequency OpenMP Sweep)

Coupled Hermite cubic Euler-Bernoulli panel (`24` DOFs) + 2D `12×9` Q2 biquadratic acoustic cavity (`475` DOFs; `499` total coupled DOFs) with exact 3-point Gauss-Legendre interface matrix `C`, complex banded LU with block equilibration, and 4-core OpenMP sweep:

| Configuration / Check | Key Result | Sweep Time / Speedup | Max Coupled Residual | Oracle |
| :--- | :--- | ---: | ---: | :---: |
| **Uncoupled Analytical Modes** | Plate `f_1 = 107.007 Hz` (`err = 3.256e-06`), Cavity `f_11 = 714.589 Hz` (`err = 7.727e-06`) | — | `< 1e-4` analytical | **PASS** |
| **Betti-Maxwell Reciprocity** | Structural-to-acoustic vs acoustic-to-structural transfer `err = 1.034e-13` | — | `< 1e-11` | **PASS** |
| **Baseline Panel (`7 mm`, `η_s = 0.015`)** | Peak SPL **`129.58 dB @ 419.05 Hz`** (mode splitting near `f_2 ≈ f_10 ≈ 428 Hz`) | **`199.06 ms`** (`2.54×` vs `505.88 ms` serial) | `7.386e-12` | **PASS** |
| **Tuned Panel (`11 mm`, `η_s = 0.060`)** | Peak SPL **`120.68 dB @ 716.67 Hz`** (**`-8.90 dB` peak SPL reduction**) | `198 ms` (64/64 freqs) | `3.376e-12` | **PASS** |

#### 3. Backwards-Compatible C ABI v8 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "8.0.0"` and `ns_cae_abi_version() -> 8`, preserves 100% of v5–v7 symbols, and exports **`ns_cae_cht_3d_coldplate`** and **`ns_cae_vibro_acoustic_sweep`**, with `tests/test_cabi_v5.py` (6/6), `tests/test_cabi_v6.py` (6/6), `tests/test_cabi_v7.py` (7/7), and `tests/test_cabi_v8.py` (7/7) all passing.

---

### v7.0.0 Multiphysics Suite (D2Q9 LBM Navier-Stokes & Karman Vortex Street, Structural Buckling Eigenvalue & C ABI v7)

#### 1. `v17` AVX2+FMA+OpenMP SoA D2Q9 TRT Lattice-Boltzmann Navier-Stokes (`Poiseuille` & `Re = 100` Karman Vortex Street)

Comparing scalar AoS D2Q9 TRT vs **Structure-of-Arrays (SoA) AVX2+FMA+OpenMP Fused Pull-Stream + TRT Collision** with exact Guo forcing, half-way bounce-back walls/cylinder, and Zou-He velocity/pressure boundaries:

| Case | Grid | `v0` Scalar AoS | `v17` AVX2+OMP SoA | `v17 / v0` | Key Physics Verification | Oracle |
| :--- | :--- | ---: | ---: | ---: | :--- | :---: |
| **Poiseuille Channel** | `32×32` (8,000 steps) | `20.89 MLUPS` (392.13 ms) | **`56.88 MLUPS`** (144.02 ms) | **2.72×** | `L2 = 9.456e-06`, `L_inf = 9.755e-06`, `mass = 1.110e-16` | **PASS** |
| **Karman Vortex Street (`Re=100`)** | `240×64` (matched 1,200 steps) | `24.92 MLUPS` (739.57 ms) | **`76.57 MLUPS`** (240.71 ms) | **3.07×** | Full 7,000 steps (`83.95 MLUPS`): `St = 0.1930`, `Cd = 1.6732`, `Cl_rms = 0.2477` | **PASS** |

- Exact discrete mass conservation (`1.110e-16`, 0.5 ULP) and scalar-vs-AVX2 bit-consistency (`2.71e-16`), with alternating Karman vortex shedding (`Cl ∈ [-0.9247, +0.8353]`, Strouhal `St = 0.1930 ∈ [0.14, 0.22]`).

#### 2. `v18` Linearized Eigenvalue Buckling Solver for Columns & Plates (`K_e φ = λ K_g φ`)

Cholesky reduction (`K_e = L Lᵀ`) + Rayleigh-Ritz Cyclic-Jacobi subspace iteration on 2-node Hermite cubic Euler-Bernoulli columns (`N = 16`) and Bogner-Fox-Schmit `C¹` bicubic Kirchhoff plates (`6×6`, 144 free DOFs):

| Structure | FEM Critical Load | Exact Analytical | Analytical Rel Err | Eigen Residual | Oracle |
| :--- | ---: | ---: | ---: | ---: | :---: |
| **Euler Column — Pinned-Pinned (`K = 1.0`)** | `4,145,242.4 N` | `4,145,233.8 N` | `2.060e-06` | `2.363e-12` | **PASS** |
| **Euler Column — Fixed-Free (`K = 2.0`)** | `1,036,308.6 N` | `1,036,308.5 N` | `1.290e-07` | `2.830e-12` | **PASS** |
| **Euler Column — Fixed-Fixed (`K = 0.5`)** | `16,581,478.7 N` | `16,580,935.4 N` | `3.277e-05` | `2.717e-12` | **PASS** |
| **Kirchhoff Square Plate (`6×6` BFS `C¹`)** | `759,239.66 N/m` | `759,200.34 N/m` | `5.179e-05` | `2.773e-12` | **PASS** |

- **OpenMP 64-Geometry Parametric Plate Buckling Sweep (`a/b ∈ [0.6, 2.6]`):** `64/64` oracle-verified (`max eigen res = 4.941e-12`, `max analytical err = 2.619e-03`), achieving **`2.00×`–`2.92×` OpenMP speedup** (`216.18 ms` vs `431.34 ms` serial).

#### 3. Backwards-Compatible C ABI v7 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "7.0.0"` and `ns_cae_abi_version() -> 7`, preserves 100% of v5 & v6 symbols, and exports **`ns_cae_lbm_poiseuille_2d`**, **`ns_cae_lbm_karman_2d`**, **`ns_cae_buckling_column`**, and **`ns_cae_buckling_plate`**, with `tests/test_cabi_v5.py` (6/6), `tests/test_cabi_v6.py` (6/6), and `tests/test_cabi_v7.py` (7/7) all passing.

---

### v6.0.0 Multiphysics Suite (2D Airfoil Vortex-Panel Aerodynamics, 2D Acoustic / Ultrasonic NDT Wave Engine & C ABI v6)

#### 1. `v15` 2D Airfoil Linear-Vortex Panel Aerodynamics (`N = 120` Panels, Closed TE, `α = 0°–8°`)

Exact analytical linear-vortex normal/tangential influence matrices with exact Kutta trailing-edge condition (`|γ_1 + γ_N| = 0`) and Kutta-Joukowsky lift coefficient (`C_L = 2 Γ / (U_∞ c)`) across symmetric **NACA 0012** and cambered **NACA 2412**:

| Airfoil | `α = 0°` | `α = 2°` | `α = 4°` | `α = 6°` | `α = 8°` | `dC_L/dα` (`/rad`) | Max `\|\|v_n\|\|_inf` | Kutta Err | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **NACA 0012** | `0.00000` | `0.24141` | `0.48252` | `0.72304` | `0.96268` | **`6.8956`** | `2.637e-15` | `0.000e+00` | **PASS** |
| **NACA 2412** | **`0.25949`** | `0.50075` | `0.74140` | `0.98115` | `1.21971` | **`6.8779`** | `1.874e-15` | `0.000e+00` | **PASS** |
| Thin-Airfoil `2π sin(α)` | `0.00000` | `0.21928` | `0.43829` | `0.65677` | `0.87445` | `6.2832` | — | — | Ref |

- Symmetric NACA 0012 matches thin-airfoil theory × expected 12% thickness factor (`1.101×`), and cambered NACA 2412 captures exact zero-angle camber lift (`C_L(0°) = 0.25949`) with machine-precision flow tangency (`< 3e-15`) and exact Kutta condition (`0.0`).

#### 2. `v16` 2D Acoustic / Ultrasonic NDT Wave Equation (`p_tt = c(x,y)^2 ∇²p`, 400 Steps, Heterogeneous Inclusion)

Comparing textbook scalar leapfrog vs **2-Row Vertically Fused Temporal-Blocked AVX2+FMA+OpenMP Leapfrog** on a heterogeneous ultrasonic NDT medium (`c_host = 1.0`, circular flaw inclusion `c_incl = 0.55` at `(0.62, 0.50)`, `r = 0.12`, `CFL = 0.50 < 1/√2`):

| Grid | Steps | `v0` Scalar (ms) | `v16` AVX2+FMA+OMP (ms) | `v16 / v0` | Throughput | `\|E(T)-E(0)\|/E(0)` | Dirichlet BC | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`128×128`** | 400 | 16.25 | **2.84** | **5.72×** | `2,306.8 Mcells/s` | `5.130e-15` | `0.000e+00` | **PASS** |
| **`256×256`** | 400 | 66.42 | **8.70** | **7.63×** | **`3,013.4 Mcells/s`** | `1.895e-14` | `0.000e+00` | **PASS** |

- Exact discrete symplectic leapfrog wave-energy conservation (`< 2e-14` over 400 steps through a discontinuous velocity inclusion!) and exact `0.0` Dirichlet rigid-wall BC.

#### 3. Backwards-Compatible C ABI v6 (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK

Bumps `ns_cae_version() -> "6.0.0"` and `ns_cae_abi_version() -> 6`, preserves 100% of v5 symbols (`ns_cae_thermal_mg_2d`, `ns_cae_euler_sod_1d`, `ns_cae_maxwell_fdtd_2d`, `ns_cae_fsi_channel`), and exports **`ns_cae_airfoil_cl`** and **`ns_cae_acoustic_wave_2d`**, with both `tests/test_cabi_v5.py` (6/6) and `tests/test_cabi_v6.py` (6/6) passing.

---

### v5.0.0 Multiphysics Suite (Coupled FSI Aitken, 2D Thermo-Mechanical Cold-Plate & Unified C ABI + Python SDK)

#### 1. `v13` Partitioned Fluid-Structure Interaction (FSI) with Aitken Dynamic Under-Relaxation

Compliant liquid-cooled AI micro-channel (`L = 20 mm`, `h0 = 100 µm`, `p_in = 50 kPa`, `p_out = 0 Pa`, `EI = 0.08 N·m`, clamped-clamped Euler-Bernoulli beam `EI w'''' = p(x)` coupled to 1D Reynolds/Poiseuille viscous lubrication `d/dx(h^3/(12 μ) dp/dx) = 0`, `h(x) = h0 + w(x)`):

| Nodes | `v0` Fixed (`ω=0.25`) | `v13` Aitken Iters | Iter Speedup | Fluid Res | Beam Res | Interface Err | `Q_fsi / Q_rigid` | Oracle |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **129** | 102 iters | **18 iters** | **5.67×** | `2.727e-13` | `4.802e-13` | `7.996e-14` | **3.02×** | PASS |
| **257** | 101 iters | **22 iters** | **4.59×** | `4.783e-13` | `1.979e-12` | `1.532e-13` | **3.01×** | PASS |

- Positive gap everywhere (`min h = 100.0 µm > 0`, peak compliant expansion `w_max = 133.16 µm`), yielding a verified **3.02×** coolant flow-rate enhancement over a rigid channel and **4.6×–5.7×** fewer FSI coupling iterations than fixed under-relaxation.

#### 2. `v14` 2D Coupled Thermo-Mechanical 1000 W AI GPU Cold-Plate (`32×32` Q4, `2,178` DOFs)

Coupling the 1000 W multi-chiplet cold-plate temperature field `T(x,y)` (verified `< 1e-12`) into Q4 plane-stress thermo-elasticity (`E = 117 GPa`, `ν = 0.34`, `α = 16.5 ppm/K`, `T_ref = 25 °C`, left mounting edge clamped) at an identical **40% copper volume fraction**:

| Design (`40% Cu`) | Peak `T_max` (°C) | Peak Warpage (µm) | Peak `σ_vm` (MPa) | `\|\|K u - f_th\|\|_inf` | Fixed BC Err | Oracle |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| Uniform Copper Plate | `336.18` | `167.51` | `250.42` | `1.864e-16` | `0.000e+00` | PASS |
| **Optimized Copper Spreader** | **`191.96`** | **`118.70`** | **`177.06`** | **`1.523e-16`** | **`0.000e+00`** | **PASS** |

- **Verified Coupled Thermo-Mechanical Gains (same copper mass):** peak **`T_max -144.22 K`**, peak thermal von Mises stress **`-29.29%`**, and peak thermal warpage **`-29.14%`**.

#### 3. Unified C ABI (`lib/libnorthstar_cae.so`) & Zero-Dependency Python `ctypes` SDK (`python/northstar_cae`)

Exports `ns_cae_version`, `ns_cae_abi_version`, `ns_cae_thermal_mg_2d`, `ns_cae_euler_sod_1d`, `ns_cae_maxwell_fdtd_2d`, and `ns_cae_fsi_channel` (`-O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror`) with **6/6** E2E Python `ctypes` SDK verification tests (`tests/test_cabi_v5.py`) passing all frozen physics oracles and boundary guards.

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
├── ORACLE_V4.sha256                   # SHA-256 lockfile for v4 oracle/cae_v4_oracle.hpp (bit-exact)
├── ORACLE_V5.sha256                   # SHA-256 lockfile for v5 oracle/cae_v5_oracle.hpp (bit-exact)
├── ORACLE_V6.sha256                   # SHA-256 lockfile for v6 oracle/cae_v6_oracle.hpp
├── oracle/
│   ├── pde_oracle.hpp                 # Frozen v1 FP64 2D thermal, Q4 elasticity & FD sensitivity oracle
│   ├── cfd_modal_oracle.hpp           # Frozen v2 FP64 CFD MAC, 3D thermal & modal eigenvalue oracle
│   ├── cae_v3_oracle.hpp              # Frozen v3 FP64 2D CHT, 3D Hex8 elasticity & 2D Helmholtz oracle
│   ├── cae_v4_oracle.hpp              # Frozen v4 FP64 Sod Riemann, 2D Maxwell FDTD & Nonlinear FEM oracle
│   ├── cae_v5_oracle.hpp              # Frozen v5 FP64 Coupled FSI & 2D Thermo-Mechanical oracle
│   └── cae_v6_oracle.hpp              # Frozen v6 FP64 Airfoil Vortex-Panel & 2D Acoustic NDT Wave oracle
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
│   ├── v12_nonlinear_fem.hpp          # v4 2D Total Lagrangian Nonlinear Elasticity Consistent-Tangent Newton
│   ├── v13_fsi_aitken.hpp             # v5 Partitioned 1D FSI Solver (Fixed Relax vs Aitken Dynamic Relaxation)
│   ├── v14_thermo_mechanical.hpp      # v5 2D Coupled Thermo-Mechanical Cold-Plate Solver (32x32 Q4, 2,178 DOFs)
│   ├── v15_airfoil_panel.hpp          # v6 2D Airfoil Linear-Vortex Panel Solver (NACA 0012 & 2412)
│   └── v16_acoustic_wave_2d.hpp       # v6 2D Acoustic/Ultrasonic NDT Wave Leapfrog (2-Row Fused AVX2+FMA+OMP)
├── cabi/
│   ├── northstar_cae_cabi.h           # Backwards-compatible C ABI v6 header (libnorthstar_cae.so)
│   └── northstar_cae_cabi.cpp         # Shared library exports (v5 symbols + ns_cae_airfoil_cl & ns_cae_acoustic_wave_2d)
├── python/
│   └── northstar_cae/__init__.py      # Zero-dependency Python ctypes SDK for libnorthstar_cae.so (v5–v7)
├── tests/
│   ├── test_oracle.cpp                # 12 adversarial & positive unit tests for v1 oracle
│   ├── test_v2_oracle.cpp             # 16 adversarial & positive unit tests for v2 oracle
│   ├── test_v3_oracle.cpp             # 16 adversarial & positive unit tests for v3 oracle
│   ├── test_v4_oracle.cpp             # 18 adversarial & positive unit tests for v4 oracle
│   ├── test_v5_oracle.cpp             # 16 adversarial & positive unit tests for v5 oracle
│   ├── test_v6_oracle.cpp             # 16 adversarial & positive unit tests for v6 oracle
│   ├── test_v7_oracle.cpp             # 18 adversarial & positive unit tests for v7 oracle
│   ├── test_cabi_v5.py                # 6 backwards-compatibility E2E C ABI v5 + Python SDK tests
│   ├── test_cabi_v6.py                # 6 backwards-compatibility E2E C ABI v6 + Python SDK tests
│   └── test_cabi_v7.py                # 7 E2E C ABI v7 + Python ctypes SDK verification tests
├── bench/
│   ├── bench_cae.cpp                  # v1 silicon benchmark & JSON exporter
│   ├── bench_cae_v2.cpp               # v2 silicon benchmark & JSON exporter
│   ├── bench_cae_v3.cpp               # v3 silicon benchmark & JSON exporter
│   ├── bench_cae_v4.cpp               # v4 silicon benchmark & JSON exporter
│   ├── bench_cae_v5.cpp               # v5 silicon benchmark & JSON exporter
│   ├── bench_cae_v6.cpp               # v6 silicon benchmark & JSON exporter
│   └── bench_cae_v7.cpp               # v7 silicon benchmark & JSON exporter
├── scripts/
│   ├── run_all_gates.sh               # Full v1–v7 verification, C ABI v5–v7 & ASan+UBSan audit script
│   └── build_site.py                  # Zero-CDN interactive v1–v7 SVG dashboard generator
├── results/
│   ├── cae_v1_results.json            # Verified v1 silicon telemetry & field maps
│   ├── cae_v2_results.json            # Verified v2 CFD, 3D thermal & modal telemetry
│   ├── cae_v3_results.json            # Verified v3 CHT, 3D Hex8 & Helmholtz telemetry
│   ├── cae_v4_results.json            # Verified v4 Sod Euler, Maxwell FDTD & Nonlinear FEM telemetry
│   ├── cae_v5_results.json            # Verified v5 FSI Aitken & 2D Thermo-Mechanical telemetry
│   ├── cae_v6_results.json            # Verified v6 Airfoil Panel & 2D Acoustic NDT Wave telemetry
│   └── cae_v7_results.json            # Verified v7 D2Q9 LBM Karman & Structural Buckling telemetry
├── site/
│   └── index.html                     # Zero-CDN self-contained interactive SVG dashboard (v1–v7)
└── .github/workflows/ci.yml           # GitHub Actions CI running ./scripts/run_all_gates.sh
```

---

## Quickstart & Verification Gates

Run all v1–v7 engineering gates locally:

```bash
./scripts/run_all_gates.sh
```

1. **Gate 1 (`ORACLE.sha256` through `ORACLE_V7.sha256`):** Verifies all seven frozen physics oracles are bit-exact and unmodified.
2. **Gate 2 (Zero-Warning Build + 112 Adversarial Oracle Tests + C ABI v5–v7 & Python SDK E2E):** Compiles with `-std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror`, passes all 112 v1–v7 oracle tests, compiles `lib/libnorthstar_cae.so`, and passes `tests/test_cabi_v5.py` (6/6), `tests/test_cabi_v6.py` (6/6), and `tests/test_cabi_v7.py` (7/7).
3. **Gate 3 (Full v1–v7 Silicon Benchmarks + JSON Contract Audit + Zero-CDN Dashboard):** Runs `bench_cae` through `bench_cae_v7`, audits every residual, conservation law, and speedup bound (including v7 Poiseuille `L2/L_inf < 1e-4`, mass `< 1e-13`, Karman `St ∈ [0.14, 0.22]`, Euler column `rel_err < 1e-4`, Kirchhoff plate `rel_err < 1e-2`, buckling eigen residual `< 1e-11`), and regenerates Zero-CDN `site/index.html`.
4. **Gate 4 (ASan + UBSan Sanitizer Audit):** Recompiles with `-fsanitize=address,undefined -fno-omit-frame-pointer` and runs all 7 oracle test suites and all 7 `--smoke` benchmarks with zero leaks and zero UB.
