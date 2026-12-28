#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

mkdir -p build results

echo "========================================================================"
echo " NorthStar-CAE v1.0.0 — Full Hardware-Verified Engineering Gate Suite"
echo "========================================================================"

echo ""
echo "[GATE 1] Verifying Frozen FP64 Physics Oracle SHA-256..."
sha256sum -c ORACLE.sha256

echo ""
echo "[GATE 2] Compiling with -O3 -march=native -fopenmp -Wall -Wextra -Werror (0 warnings) & running adversarial oracle tests..."
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle
./build/test_oracle

echo ""
echo "[GATE 3] Compiling & running full Multiphysics CAE + Adjoint Topology Optimization silicon benchmark..."
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra -Werror bench/bench_cae.cpp -o build/bench_cae
./build/bench_cae

python3 - <<'PY'
import json, sys
with open("results/cae_v1_results.json", "r", encoding="utf-8") as f:
    d = json.load(f)
assert d["measured_on_silicon"] is True
assert d["gpu_measured"] is False
for row in d["thermal_solver_benchmarks"]:
    for key in ("v0_scalar_sor", "v1_avx2_rb_sor", "v2_avx2_multigrid"):
        s = row[key]
        assert s["oracle_pass"] is True, f"{row['grid']} {key} oracle failed"
        assert s["residual_inf"] < 1e-12, f"{row['grid']} {key} residual >= 1e-12"
        assert s["energy_balance_rel_err"] < 1e-11, f"{row['grid']} {key} energy balance >= 1e-11"
    if row["nodes"] >= 257 * 257:
        assert row["v2_avx2_multigrid"]["speedup_vs_v0"] >= 10.0

th = d["thermal_topology_opt"]
assert th["oracle_pass"] is True and th["fd_sensitivity_pass"] is True
assert th["residual_inf"] < 1e-12
assert th["energy_balance_rel_err"] < 1e-11
assert th["fd_sensitivity_max_rel_err"] < 1e-5
assert th["final_vol_frac"] <= th["target_vol_frac"] + 1e-6

st = d["structural_mbb_topology_opt"]
assert st["oracle_pass"] is True and st["fd_sensitivity_pass"] is True
assert st["residual_inf"] < 1e-10
assert st["fd_sensitivity_max_rel_err"] < 1e-5
assert st["final_vol_frac"] <= st["target_vol_frac"] + 1e-6
assert st["final_compliance"] < st["initial_compliance"] * 0.5
print("[GATE 3 JSON AUDIT] results/cae_v1_results.json verified against all physics & speedup contracts.")
PY
python3 scripts/build_site.py

echo ""
echo "[GATE 4] ASan + UBSan Sanitizer Audit on test_oracle & bench_cae --smoke..."
g++ -std=c++20 -O2 -g -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer \
    -Wall -Wextra -Werror tests/test_oracle.cpp -o build/test_oracle_asan
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 \
    ./build/test_oracle_asan

g++ -std=c++20 -O2 -g -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer \
    -Wall -Wextra -Werror bench/bench_cae.cpp -o build/bench_cae_asan
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 \
    ./build/bench_cae_asan --smoke

echo ""
echo "========================================================================"
echo " ALL 4 GATES PASSED (0 warnings, 0 sanitizer errors, oracle verified)"
echo "========================================================================"
