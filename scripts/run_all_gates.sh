#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

mkdir -p build results lib
export OMP_WAIT_POLICY="${OMP_WAIT_POLICY:-PASSIVE}"

echo "========================================================================"
echo " NorthStar-CAE v11.0.0 — Full Hardware-Verified Engineering Gate Suite"
echo "========================================================================"

echo ""
echo "[GATE 1] Verifying Frozen v1–v11 FP64 Physics Oracle SHA-256..."
sha256sum -c ORACLE.sha256
sha256sum -c ORACLE_V2.sha256
sha256sum -c ORACLE_V3.sha256
sha256sum -c ORACLE_V4.sha256
sha256sum -c ORACLE_V5.sha256
sha256sum -c ORACLE_V6.sha256
sha256sum -c ORACLE_V7.sha256
sha256sum -c ORACLE_V8.sha256
sha256sum -c ORACLE_V9.sha256
sha256sum -c ORACLE_V10.sha256
sha256sum -c ORACLE_V11.sha256

echo ""
echo "[GATE 2] Compiling with -O3 -march=native -fopenmp -Wall -Wextra -Werror (0 warnings) & running v1–v11 adversarial oracle tests + C ABI v5–v11 Python SDK..."
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v2_oracle.cpp -o build/test_v2_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v3_oracle.cpp -o build/test_v3_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v4_oracle.cpp -o build/test_v4_oracle & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v5_oracle.cpp -o build/test_v5_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v6_oracle.cpp -o build/test_v6_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v7_oracle.cpp -o build/test_v7_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v8_oracle.cpp -o build/test_v8_oracle & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v9_oracle.cpp -o build/test_v9_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v10_oracle.cpp -o build/test_v10_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_v11_oracle.cpp -o build/test_v11_oracle & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -fPIC -shared -Wall -Wextra -Werror cabi/northstar_cae_cabi.cpp -o lib/libnorthstar_cae.so & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
./build/test_oracle
./build/test_v2_oracle
./build/test_v3_oracle
./build/test_v4_oracle
./build/test_v5_oracle
./build/test_v6_oracle
./build/test_v7_oracle
./build/test_v8_oracle
./build/test_v9_oracle
./build/test_v10_oracle
./build/test_v11_oracle

echo ""
echo "[GATE 2b] Running Unified C ABI v11 (lib/libnorthstar_cae.so) & Python ctypes SDK E2E tests (v5–v10 backwards-compat + v11)..."
python3 tests/test_cabi_v5.py
python3 tests/test_cabi_v6.py
python3 tests/test_cabi_v7.py
python3 tests/test_cabi_v8.py
python3 tests/test_cabi_v9.py
python3 tests/test_cabi_v10.py
python3 tests/test_cabi_v11.py

echo ""
echo "[GATE 3] Compiling & running full v1–v11 Multiphysics CAE silicon benchmarks..."
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae.cpp -o build/bench_cae & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v2.cpp -o build/bench_cae_v2 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v3.cpp -o build/bench_cae_v3 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v4.cpp -o build/bench_cae_v4 & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v5.cpp -o build/bench_cae_v5 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v6.cpp -o build/bench_cae_v6 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v7.cpp -o build/bench_cae_v7 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v8.cpp -o build/bench_cae_v8 & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
PIDS=()
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v9.cpp -o build/bench_cae_v9 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v10.cpp -o build/bench_cae_v10 & PIDS+=($!)
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae_v11.cpp -o build/bench_cae_v11 & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done
./build/bench_cae
./build/bench_cae_v2
./build/bench_cae_v3
./build/bench_cae_v4
./build/bench_cae_v5
./build/bench_cae_v6
./build/bench_cae_v7
./build/bench_cae_v8
./build/bench_cae_v9
./build/bench_cae_v10
./build/bench_cae_v11

python3 - <<'PY'
import json

# Audit v1 results
with open("results/cae_v1_results.json", "r", encoding="utf-8") as f:
    d1 = json.load(f)
assert d1["measured_on_silicon"] is True
assert d1["gpu_measured"] is False
for row in d1["thermal_solver_benchmarks"]:
    for key in ("v0_scalar_sor", "v1_avx2_rb_sor", "v2_avx2_multigrid"):
        s = row[key]
        assert s["oracle_pass"] is True, f"{row['grid']} {key} oracle failed"
        assert s["residual_inf"] < 1e-12, f"{row['grid']} {key} residual >= 1e-12"
        assert s["energy_balance_rel_err"] < 1e-11, f"{row['grid']} {key} energy balance >= 1e-11"
    if row["nodes"] >= 257 * 257:
        assert row["v2_avx2_multigrid"]["speedup_vs_v0"] >= 10.0

th = d1["thermal_topology_opt"]
assert th["oracle_pass"] is True and th["fd_sensitivity_pass"] is True
assert th["residual_inf"] < 1e-12 and th["energy_balance_rel_err"] < 1e-11
assert th["fd_sensitivity_max_rel_err"] < 1e-5
assert th["final_vol_frac"] <= th["target_vol_frac"] + 1e-6

st = d1["structural_mbb_topology_opt"]
assert st["oracle_pass"] is True and st["fd_sensitivity_pass"] is True
assert st["residual_inf"] < 1e-10 and st["fd_sensitivity_max_rel_err"] < 1e-5
assert st["final_vol_frac"] <= st["target_vol_frac"] + 1e-6
assert st["final_compliance"] < st["initial_compliance"] * 0.5

# Audit v2 results
with open("results/cae_v2_results.json", "r", encoding="utf-8") as f:
    d2 = json.load(f)
assert d2["version"] == "2.0.0"
assert d2["measured_on_silicon"] is True
assert d2["gpu_measured"] is False

cfd = d2["cfd_lid_cavity"]
assert cfd["oracle_pass"] is True
assert cfd["max_div_all_steps"] < 1e-11
assert cfd["final_div_inf"] < 1e-12
assert cfd["bc_normal_err"] < 1e-12
assert cfd["mom_u_inf"] < 1e-5 and cfd["mom_v_inf"] < 1e-5
assert abs(cfd["u_centerline_min"] - (-0.21090)) < 0.015
assert abs(cfd["vortex_x"] - 0.6172) < 0.03 and abs(cfd["vortex_y"] - 0.7344) < 0.03

for row in d2["thermal_3d_benchmarks"]:
    for key in ("v0_3d_sor", "v5_3d_multigrid"):
        s = row[key]
        assert s["oracle_pass"] is True, f"3D {row['grid']} {key} oracle failed"
        assert s["residual_inf"] < 1e-12, f"3D {row['grid']} {key} residual >= 1e-12"
        assert s["energy_balance_rel_err"] < 1e-11, f"3D {row['grid']} {key} energy balance >= 1e-11"
    if row["nodes"] >= 65 ** 3:
        assert row["v5_3d_multigrid"]["speedup_vs_v0"] >= 20.0, "65^3 speedup < 20x"

mod = d2["structural_modal"]
for key in ("uniform_mbb", "optimized_mbb"):
    m = mod[key]
    assert m["oracle_pass"] is True
    assert m["max_eigen_rel_res"] < 1e-9
    assert m["max_rayleigh_rel_err"] < 1e-9
    assert m["max_ortho_err"] < 1e-9
assert mod["optimized_mbb"]["angular_frequencies"][0] > mod["uniform_mbb"]["angular_frequencies"][0]
assert mod["omega1_gain_pct"] > 0.0

# Audit v3 results
with open("results/cae_v3_results.json", "r", encoding="utf-8") as f:
    d3 = json.load(f)
assert d3["version"] == "3.0.0"
assert d3["measured_on_silicon"] is True
assert d3["gpu_measured"] is False

cht = d3["cht_coldplate"]
for row in cht["benchmarks"]:
    for key in ("v0_scalar_gs", "v7_avx2_bicgstab"):
        s = row[key]
        assert s["oracle_pass"] is True, f"CHT {row['grid']} {key} oracle failed"
        assert s["residual_inf"] < 1e-12, f"CHT {row['grid']} {key} residual >= 1e-12"
        assert s["energy_balance_rel_err"] < 1e-11, f"CHT {row['grid']} {key} energy balance >= 1e-11"
    if row["cells"] >= 129 * 129:
        assert row["v7_avx2_bicgstab"]["speedup_vs_v0"] >= 8.0, "CHT 129x129 speedup < 8x"

sw = cht["velocity_sweep"]
assert len(sw) >= 3
for i, item in enumerate(sw):
    assert item["oracle_pass"] is True
    assert item["residual_inf"] < 1e-12 and item["energy_balance_rel_err"] < 1e-11
    if i > 0:
        assert item["T_max_C"] < sw[i - 1]["T_max_C"], "CHT sweep T_max did not drop"

h8 = d3["elasticity_3d_hex8"]
for key in ("v0_scalar_cg", "v8_avx2_pcg"):
    s = h8[key]
    assert s["oracle_pass"] is True
    assert s["residual_inf"] < 1e-10
    assert s["max_fixed_bc_err"] < 1e-13
assert h8["compliance_J"] > 0.0 and h8["max_von_mises_MPa"] > 0.0
assert h8["v8_avx2_pcg"]["speedup_vs_v0"] >= 5.0, "Hex8 speedup < 5x"

helm = d3["helmholtz_waveguide"]
for row in helm["benchmarks"]:
    for key in ("v0_scalar_bicgstab", "v9_shifted_laplacian"):
        s = row[key]
        assert s["oracle_pass"] is True, f"Helmholtz {row['grid']} {key} oracle failed"
        assert s["residual_inf"] < 1e-12, f"Helmholtz {row['grid']} {key} residual >= 1e-12"
        assert s["bc_err_inf"] < 1e-12, f"Helmholtz {row['grid']} {key} bc err >= 1e-12"

# Audit v4 results
with open("results/cae_v4_results.json", "r", encoding="utf-8") as f:
    d4 = json.load(f)
assert d4["version"] == "4.0.0"
assert d4["measured_on_silicon"] is True
assert d4["gpu_measured"] is False

sod = d4["sod_euler"]
for row in sod["benchmarks"]:
    for key in ("v0_scalar_hllc", "v10_avx2_muscl_hllc"):
        s = row[key]
        assert s["oracle_pass"] is True, f"Sod {row['cells']} {key} oracle failed"
        assert s["mass_rel_err"] < 1e-11
        assert s["momentum_rel_err"] < 1e-11
        assert s["energy_rel_err"] < 1e-11
    v10 = row["v10_avx2_muscl_hllc"]
    assert v10["mass_rel_err"] < 1e-12 and v10["energy_rel_err"] < 1e-12
    assert v10["l1_rho"] < 0.01 and v10["l1_p"] < 0.01
    if row["cells"] >= 8000:
        assert v10["speedup_vs_v0"] >= 5.0, "Sod N=8000 speedup < 5x"

fdtd = d4["maxwell_fdtd"]
for row in fdtd["benchmarks"]:
    for key in ("v0_scalar_fdtd", "v11_avx2_fdtd"):
        s = row[key]
        assert s["oracle_pass"] is True, f"FDTD {row['case']} {key} oracle failed"
        assert s["energy_rel_err"] < 1e-6
        assert s["pec_bc_err_inf"] < 1e-13
    if row["cells"] >= 256 * 256:
        assert row["v11_avx2_fdtd"]["speedup_vs_v0"] >= 7.0, "FDTD 256x256 speedup < 7x"

nlf = d4["nonlinear_fem"]
assert nlf["linear_ref"]["nl_oracle_pass"] is False
v12 = nlf["v12_newton_raphson"]
assert v12["oracle_pass"] is True
assert v12["residual_inf"] < 1e-11
assert v12["max_fixed_bc_err"] < 1e-13
assert v12["min_det_F"] > 0.0
assert v12["geometric_stiffening_pct"] > 0.0

# Audit v5 results
with open("results/cae_v5_results.json", "r", encoding="utf-8") as f:
    d5 = json.load(f)
assert d5["version"] == "5.0.0"
assert d5["measured_on_silicon"] is True
assert d5["gpu_measured"] is False

fsi = d5["fsi_channel"]
assert len(fsi["benchmarks"]) >= 2
for row in fsi["benchmarks"]:
    for key in ("v0_fixed_relax", "v13_aitken"):
        s = row[key]
        assert s["oracle_pass"] is True, f"FSI N={row['n_nodes']} {key} oracle failed"
        assert s["fluid_residual_inf"] < 1e-11
        assert s["beam_residual_inf"] < 1e-11
        assert s["interface_consistency_err"] < 1e-11
    a = row["v13_aitken"]
    assert a["iter_speedup_vs_v0"] >= 3.0, f"FSI N={row['n_nodes']} Aitken speedup < 3x"
    assert a["min_gap_um"] > 0.0

tm = d5["thermo_mechanical"]
assert tm["ndof"] == 2178
for key in ("uniform_plate", "optimized_copper"):
    m = tm[key]
    assert m["oracle_pass"] is True, f"Thermo-Mech {key} oracle failed"
    assert m["thermal_residual_inf"] < 1e-12
    assert m["energy_balance_rel_err"] < 1e-11
    assert m["mech_residual_inf"] < 1e-11
    assert m["fixed_bc_err"] < 1e-13
assert tm["optimized_copper"]["T_max_C"] < tm["uniform_plate"]["T_max_C"]
assert tm["optimized_copper"]["max_von_mises_MPa"] < tm["uniform_plate"]["max_von_mises_MPa"]
assert tm["optimized_copper"]["max_warpage_um"] < tm["uniform_plate"]["max_warpage_um"]

# Audit v6 results
with open("results/cae_v6_results.json", "r", encoding="utf-8") as f:
    d6 = json.load(f)
assert d6["version"] == "6.0.0"
assert d6["measured_on_silicon"] is True
assert d6["gpu_measured"] is False

af = d6["airfoil_panel"]
assert af["n_panels"] == 120
assert len(af["airfoils"]) == 2
for a in af["airfoils"]:
    assert len(a["polar"]) == 5
    for pt in a["polar"]:
        assert pt["oracle_pass"] is True, f"Airfoil {a['name']} alpha={pt['alpha_deg']} oracle failed"
        assert pt["vn_residual_inf"] < 1e-12
        assert pt["kutta_err"] < 1e-12
    assert 6.5 < a["dcl_dalpha_rad"] < 7.2
assert af["airfoils"][1]["polar"][0]["C_L"] > 0.20  # NACA 2412 camber lift at alpha=0

ac = d6["acoustic_wave_2d"]
assert len(ac["benchmarks"]) >= 2
for row in ac["benchmarks"]:
    for key in ("v0_scalar_leapfrog", "v16_avx2_omp"):
        s = row[key]
        assert s["oracle_pass"] is True, f"Acoustic {row['grid']} {key} oracle failed"
        assert s["energy_rel_err"] < 1e-12
        assert s["dirichlet_bc_err_inf"] == 0.0
    if row["cells"] >= 256 * 256:
        assert row["v16_avx2_omp"]["speedup_vs_v0"] >= 6.0, "Acoustic 256x256 speedup < 6x"

# Audit v7 results
with open("results/cae_v7_results.json", "r", encoding="utf-8") as f:
    d7 = json.load(f)
assert d7["version"] == "7.0.0"
assert d7["measured_on_silicon"] is True
assert d7["gpu_measured"] is False

lbm = d7["lbm_navier_stokes"]
pois = lbm["poiseuille"]
for key in ("v0_scalar_aos", "v17_avx2_omp"):
    s = pois[key]
    assert s["oracle_pass"] is True, f"LBM Poiseuille {key} oracle failed"
    assert s["l2_rel_err"] < 1e-4 and s["linf_rel_err"] < 1e-4
    assert s["mass_rel_err"] < 1e-13
assert pois["scalar_vs_avx2_diff"] < 1e-12

kar = lbm["karman_re100"]["v17_avx2_omp"]
assert kar["oracle_pass"] is True, "LBM Karman Re=100 oracle failed"
assert 0.14 <= kar["strouhal"] <= 0.22
assert kar["cd_mean"] > 0.0 and kar["cl_rms"] > 0.02
assert kar["speedup_vs_v0"] >= 2.0, f"LBM Karman speedup too low: {kar['speedup_vs_v0']}"

buck = d7["buckling_eigen"]
assert len(buck["columns"]) == 3
for col in buck["columns"]:
    assert col["oracle_pass"] is True, f"Column {col['name']} oracle failed"
    assert col["eigen_rel_res"] < 1e-11
    assert col["analytical_rel_err"] < 1e-4
pl = buck["plate_square"]
assert pl["oracle_pass"] is True, "Kirchhoff square plate oracle failed"
assert pl["eigen_rel_res"] < 1e-11
assert pl["analytical_rel_err"] < 1e-2
sw = buck["parametric_sweep"]
assert sw["passed_cases"] == sw["n_cases"] and sw["n_cases"] >= 64
assert sw["max_eigen_rel_res"] < 1e-11
assert sw["speedup_vs_v0"] >= 1.5

# Audit v8 results
with open("results/cae_v8_results.json", "r", encoding="utf-8") as f:
    d8 = json.load(f)
assert d8["version"] == "8.0.0"
assert d8["measured_on_silicon"] is True
assert d8["gpu_measured"] is False

c3d = d8["cht_3d_coldplate"]
assert c3d["cells"] == 33 * 33 * 17
assert c3d["v0_scalar_gs_pinfin"]["oracle_pass"] is True
assert c3d["v19_avx2_omp_speedup_grid"]["oracle_pass"] is True
assert c3d["v19_avx2_omp_speedup_grid"]["speedup_vs_v0"] >= 10.0
for key in ("v19_avx2_omp_pinfin", "v19_avx2_omp_flat"):
    s = c3d[key]
    assert s["oracle_pass"] is True, f"3D CHT {key} oracle failed"
    assert s["rel_residual_inf"] < 1e-10
    assert s["energy_balance_rel_err"] < 1e-10
    assert s["monotonic"] is True
assert c3d["v19_avx2_omp_pinfin"]["T_max_C"] < c3d["v19_avx2_omp_flat"]["T_max_C"] - 5.0

va = d8["vibro_acoustics"]
assert va["n_freqs"] == 64
assert va["uncoupled_modes"]["oracle_pass"] is True
assert va["uncoupled_modes"]["plate_f1_rel_err"] < 1e-4
assert va["uncoupled_modes"]["cavity_f11_rel_err"] < 1e-4
assert va["reciprocity_pass"] is True and va["reciprocity_rel_err"] < 1e-10
assert va["v0_serial_sweep"]["oracle_pass"] is True
assert va["v20_baseline_7mm"]["oracle_pass"] is True
assert va["v20_tuned_11mm"]["oracle_pass"] is True
assert va["v20_baseline_7mm"]["max_coupled_rel_res"] < 1e-11
assert va["v20_tuned_11mm"]["max_coupled_rel_res"] < 1e-11
assert va["v20_baseline_7mm"]["speedup_vs_v0"] >= 1.25
assert va["peak_spl_reduction_db"] > 5.0

# Audit v9 results
with open("results/cae_v9_results.json", "r", encoding="utf-8") as f:
    d9 = json.load(f)
assert d9["version"] == "9.0.0"
assert d9["measured_on_silicon"] is True
assert d9["gpu_measured"] is False

mag = d9["magnetostatics_3d"]
assert mag["cells"] == 25 * 25 * 25
assert mag["v0_scalar_gs"]["oracle_pass"] is True
m21 = mag["v21_avx2_omp_rbsor"]
assert m21["oracle_pass"] is True
assert m21["poisson_rel_res_inf"] < 1e-10
assert m21["div_B_rel_inf"] < 1e-12
assert m21["energy_rel_err"] < 1e-6
assert m21["speedup_vs_v0"] >= 3.0, f"v21 magnetostatics speedup too low: {m21['speedup_vs_v0']}"
assert mag["coaxial_analytical"]["oracle_pass"] is True
assert mag["coaxial_analytical"]["L_rel_err"] < 1e-10

fr = d9["fracture_2d_lefm"]
assert len(fr["canonical_cases"]) == 3
for c in fr["canonical_cases"]:
    assert c["oracle_pass"] is True, f"Fracture a/W={c['a_over_W']} oracle failed"
    assert c["equilibrium_rel_res_inf"] < 1e-11
    assert c["J_path_spread"] < 0.05
    assert c["KI_rel_err"] < 0.05
    assert c["paris_rel_err"] < 1e-9
assert fr["canonical_cases"][0]["KI_MPa_sqrt_m"] < fr["canonical_cases"][1]["KI_MPa_sqrt_m"] < fr["canonical_cases"][2]["KI_MPa_sqrt_m"]
assert fr["canonical_cases"][0]["paris_cycles"] > fr["canonical_cases"][1]["paris_cycles"] > fr["canonical_cases"][2]["paris_cycles"] > 0.0
fsw = fr["parametric_sweep"]
assert fsw["passed_cases"] == fsw["n_cases"] and fsw["n_cases"] >= 16
assert fsw["max_eq_res"] < 1e-11
assert fsw["max_path_spread"] < 0.05
assert fsw["max_ki_rel_err"] < 0.05
assert fsw["speedup_vs_v0"] >= 1.2, f"v22 fracture sweep speedup too low: {fsw['speedup_vs_v0']}"

# Audit v10 results
with open("results/cae_v10_results.json", "r", encoding="utf-8") as f:
    d10 = json.load(f)
assert d10["version"] == "10.0.0"
assert d10["measured_on_silicon"] is True
assert d10["gpu_measured"] is False

nc = d10["natural_convection_2d"]
assert len(nc["benchmark_cases"]) == 3
for c in nc["benchmark_cases"]:
    assert c["oracle_pass"] is True, f"NatConv Ra={c['Ra']} oracle failed"
    assert c["poisson_res_inf"] < 1e-9
    assert c["vorticity_res_inf"] < 1e-8
    assert c["energy_res_inf"] < 1e-8
    assert c["nu_balance_rel_err"] < 1e-4
    assert c["nu_benchmark_rel_err"] <= 0.03
assert nc["benchmark_cases"][0]["nu_avg"] < nc["benchmark_cases"][1]["nu_avg"] < nc["benchmark_cases"][2]["nu_avg"]
assert nc["speedup_benchmark"]["v0_oracle_pass"] is True and nc["speedup_benchmark"]["v23_oracle_pass"] is True
assert nc["speedup_benchmark"]["speedup_vs_v0"] >= 2.0, f"v23 speedup too low: {nc['speedup_benchmark']['speedup_vs_v0']}"

el = d10["elastodynamics_3d"]
al = el["aluminum_6061"]
assert al["oracle_pass"] is True
assert al["c_P_rel_err"] < 0.03 and al["c_S_rel_err"] < 0.03
assert al["energy_max_rel_drift"] < 1e-11
assert al["scalar_vs_avx2_rel_diff"] < 1e-12
assert el["steel_structural"]["oracle_pass"] is True
assert el["throughput_benchmarks"][-1]["speedup_vs_v0"] >= 3.0, f"v24 speedup too low: {el['throughput_benchmarks'][-1]['speedup_vs_v0']}"

# Audit v11 results
with open("results/cae_v11_results.json", "r", encoding="utf-8") as f:
    d11 = json.load(f)
assert d11["version"] == "11.0.0"
assert d11["measured_on_silicon"] is True
assert d11["gpu_measured"] is False

j2 = d11["j2_plasticity_2d"]
assert len(j2["cylinder_cases"]) == 4
for c in j2["cylinder_cases"]:
    assert c["oracle_pass"] is True, f"v25 cylinder {c['name']} oracle failed"
    assert c["equilibrium_res_inf"] < 1e-10
    assert c["max_yield_violation"] <= 1e-11
    assert c["min_delta_gamma"] >= 0.0
    assert c["max_kt_complementarity"] < 1e-11
    if c["H_MPa"] == 0.0:
        assert c["plastic_radius_rel_err"] < 0.03
assert j2["notched_plate"]["oracle_pass"] is True
assert j2["notched_plate"]["equilibrium_res_inf"] < 1e-10
jsw = j2["parametric_sweep"]
assert jsw["passed_cases"] == jsw["n_cases"] and jsw["n_cases"] >= 16
assert jsw["speedup_vs_v0"] >= 2.0, f"v25 sweep speedup too low: {jsw['speedup_vs_v0']}"

et = d11["joule_electrothermal_2d"]
eu = et["uniform_busbar_1d"]
assert eu["oracle_pass"] is True
assert eu["analytical_dT_rel_err"] < 0.01
assert eu["current_res_inf"] < 1e-11 and eu["heat_res_inf"] < 1e-10
assert eu["energy_conservation_rel_err"] < 1e-10
en = et["constricted_busbar_1000A"]
assert en["v0_oracle_pass"] is True and en["v26_oracle_pass"] is True
assert en["current_res_inf"] < 1e-11 and en["heat_res_inf"] < 1e-10
assert en["energy_conservation_rel_err"] < 1e-10
assert en["scalar_vs_avx2_diff"] < 1e-12
assert en["speedup_vs_v0"] >= 2.5, f"v26 speedup too low: {en['speedup_vs_v0']}"

print("[GATE 3 JSON AUDIT] results/cae_v1_results.json through cae_v11_results.json verified against all physics & speedup contracts.")
PY

python3 scripts/build_site.py
python3 - <<'PY'
html = open("site/index.html", "r", encoding="utf-8").read()
assert "http://" not in html and "https://" not in html, "Zero-CDN violation in site/index.html!"
assert "NorthStar-CAE v11.0.0" in html
assert "j2plast-svg" in html and "joule-svg" in html
assert "natconv-svg" in html and "elasto3d-svg" in html
assert "mag3d-svg" in html and "fracture-svg" in html
assert "cht3d-svg" in html and "vibro-svg" in html
assert "lbm-svg" in html and "buckling-svg" in html
assert "airfoil-svg" in html and "acoustic-svg" in html
print("[GATE 3 DASHBOARD AUDIT] site/index.html verified Zero-CDN self-contained (v1–v11).")
PY

echo ""
echo "[GATE 4] ASan + UBSan Sanitizer Audit on v1–v11 oracle tests & smoke benchmarks..."
ASAN_FLAGS="-std=c++20 -O2 -g -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -Wall -Wextra -Werror"

PIDS=()
g++ $ASAN_FLAGS tests/test_oracle.cpp -o build/test_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v2_oracle.cpp -o build/test_v2_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v3_oracle.cpp -o build/test_v3_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v4_oracle.cpp -o build/test_v4_oracle_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

PIDS=()
g++ $ASAN_FLAGS tests/test_v5_oracle.cpp -o build/test_v5_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v6_oracle.cpp -o build/test_v6_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v7_oracle.cpp -o build/test_v7_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v8_oracle.cpp -o build/test_v8_oracle_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

PIDS=()
g++ $ASAN_FLAGS tests/test_v9_oracle.cpp -o build/test_v9_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v10_oracle.cpp -o build/test_v10_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS tests/test_v11_oracle.cpp -o build/test_v11_oracle_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae.cpp -o build/bench_cae_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

PIDS=()
g++ $ASAN_FLAGS bench/bench_cae_v2.cpp -o build/bench_cae_v2_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v3.cpp -o build/bench_cae_v3_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v4.cpp -o build/bench_cae_v4_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v5.cpp -o build/bench_cae_v5_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

PIDS=()
g++ $ASAN_FLAGS bench/bench_cae_v6.cpp -o build/bench_cae_v6_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v7.cpp -o build/bench_cae_v7_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v8.cpp -o build/bench_cae_v8_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v9.cpp -o build/bench_cae_v9_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

PIDS=()
g++ $ASAN_FLAGS bench/bench_cae_v10.cpp -o build/bench_cae_v10_asan & PIDS+=($!)
g++ $ASAN_FLAGS bench/bench_cae_v11.cpp -o build/bench_cae_v11_asan & PIDS+=($!)
for pid in "${PIDS[@]}"; do wait "$pid"; done

export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1
./build/test_oracle_asan
./build/test_v2_oracle_asan
./build/test_v3_oracle_asan
./build/test_v4_oracle_asan
./build/test_v5_oracle_asan
./build/test_v6_oracle_asan
./build/test_v7_oracle_asan
./build/test_v8_oracle_asan
./build/test_v9_oracle_asan
./build/test_v10_oracle_asan
./build/test_v11_oracle_asan
./build/bench_cae_asan --smoke
./build/bench_cae_v2_asan --smoke
./build/bench_cae_v3_asan --smoke
./build/bench_cae_v4_asan --smoke
./build/bench_cae_v5_asan --smoke
./build/bench_cae_v6_asan --smoke
./build/bench_cae_v7_asan --smoke
./build/bench_cae_v8_asan --smoke
./build/bench_cae_v9_asan --smoke
./build/bench_cae_v10_asan --smoke
./build/bench_cae_v11_asan --smoke

echo ""
echo "========================================================================"
echo " ALL GATES PASSED (v1–v11 oracles, C ABI v11 + Python SDK, 0 warnings, 0 sanitizer errors)"
echo "========================================================================"
