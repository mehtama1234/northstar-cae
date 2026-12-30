#include "../oracle/cae_v7_oracle.hpp"
#include "../solvers/v17_lbm_karman.hpp"
#include "../solvers/v18_buckling_eigen.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif

using namespace northstar::oracle;
using namespace northstar::solvers;

namespace {

std::string fmt_sci(double v) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(3) << v;
    return oss.str();
}

void write_json_vec(std::ofstream& out, const std::vector<double>& v, int prec) {
    out << "[";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i > 0) out << ",";
        out << std::fixed << std::setprecision(prec) << v[i];
    }
    out << "]";
}

void write_json_2d_downsample(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int out_nx,
    int out_ny,
    int prec) {
    out << "[";
    for (int oj = 0; oj < out_ny; ++oj) {
        if (oj > 0) out << ",";
        const int j = (oj * (ny - 1)) / std::max(out_ny - 1, 1);
        out << "[";
        for (int oi = 0; oi < out_nx; ++oi) {
            if (oi > 0) out << ",";
            const int i = (oi * (nx - 1)) / std::max(out_nx - 1, 1);
            out << std::fixed << std::setprecision(prec)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

struct ColumnBenchRow {
    std::string name;
    double k_factor = 1.0;
    int n_elems = 16;
    int ndof = 0;
    int iterations = 0;
    double elapsed_ms = 0.0;
    double pcr_fem = 0.0;
    double pcr_exact = 0.0;
    double eigen_rel_res = 0.0;
    double rayleigh_rel_err = 0.0;
    double analytical_rel_err = 0.0;
    bool oracle_pass = false;
    std::vector<double> mode_w;
};

std::vector<double> extract_column_deflection(const BucklingColumnProblem& prob, const std::vector<double>& phi) {
    const int n_nodes = prob.n_elems + 1;
    const int full_ndof = 2 * n_nodes;
    std::vector<bool> constrained(static_cast<std::size_t>(full_ndof), false);
    if (prob.bc == ColumnBC::PinnedPinned) {
        constrained[0] = true;
        constrained[static_cast<std::size_t>(2 * prob.n_elems)] = true;
    } else if (prob.bc == ColumnBC::FixedFree) {
        constrained[0] = true;
        constrained[1] = true;
    } else {
        constrained[0] = true;
        constrained[1] = true;
        constrained[static_cast<std::size_t>(2 * prob.n_elems)] = true;
        constrained[static_cast<std::size_t>(2 * prob.n_elems + 1)] = true;
    }
    std::vector<double> full(static_cast<std::size_t>(full_ndof), 0.0);
    std::size_t idx = 0;
    for (int d = 0; d < full_ndof; ++d) {
        if (!constrained[static_cast<std::size_t>(d)] && idx < phi.size()) {
            full[static_cast<std::size_t>(d)] = phi[idx++];
        }
    }
    std::vector<double> w(static_cast<std::size_t>(n_nodes), 0.0);
    double wmax = 0.0;
    for (int i = 0; i < n_nodes; ++i) {
        w[static_cast<std::size_t>(i)] = full[static_cast<std::size_t>(2 * i)];
        wmax = std::max(wmax, std::abs(w[static_cast<std::size_t>(i)]));
    }
    if (wmax > 0.0) {
        // Normalize sign so peak deflection is positive
        double signed_peak = 0.0;
        for (double v : w) {
            if (std::abs(v) == wmax) { signed_peak = v; break; }
        }
        const double scale = (signed_peak < 0.0 ? -1.0 : 1.0) / wmax;
        for (double& v : w) v *= scale;
    }
    return w;
}

} // namespace

int main(int argc, char** argv) {
    bool smoke = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--smoke") == 0) smoke = true;
    }

    int omp_threads = 1;
#if defined(_OPENMP)
    omp_threads = omp_get_max_threads();
#endif

    std::cout << "=====================================================================\n";
    std::cout << " NorthStar-CAE v7.0.0 — Multiphysics Silicon Benchmark Suite\n";
    std::cout << " OpenMP Threads: " << omp_threads << (smoke ? " [SMOKE MODE]" : "") << "\n";
    std::cout << "=====================================================================\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // 1. v17 D2Q9 LBM Navier-Stokes: Poiseuille Channel Verification
    // ------------------------------------------------------------------------
    const LbmPoiseuilleProblem pois = make_lbm_poiseuille(
        32, 32, smoke ? 1200 : 8000, 0.15, 0.05);
    std::vector<double> p_r0, p_u0, p_v0, p_r17, p_u17, p_v17;
    const auto st_p0 = solve_v0_lbm_poiseuille_scalar_aos(pois, p_r0, p_u0, p_v0);
    const auto st_p17 = solve_v17_lbm_poiseuille_avx2_omp(pois, p_r17, p_u17, p_v17);
    const auto ver_p0 = verify_lbm_poiseuille(pois, p_r0, p_u0, p_v0);
    const auto ver_p17 = verify_lbm_poiseuille(pois, p_r17, p_u17, p_v17);
    double pois_diff = 0.0;
    for (std::size_t k = 0; k < p_u0.size(); ++k) {
        pois_diff = std::max(pois_diff, std::abs(p_u0[k] - p_u17[k]));
    }
    const double pois_speedup = st_p0.elapsed_ms / std::max(st_p17.elapsed_ms, 1e-6);
    std::cout << "\n[v17-A] D2Q9 LBM Poiseuille (" << pois.nx << "x" << pois.ny << ", " << pois.steps << " steps):\n";
    std::cout << "  v0 Scalar AoS: " << std::fixed << std::setprecision(2) << st_p0.elapsed_ms
              << " ms (" << st_p0.mlups << " MLUPS)\n";
    std::cout << "  v17 AVX2+OMP:  " << st_p17.elapsed_ms << " ms (" << st_p17.mlups
              << " MLUPS, " << pois_speedup << "x) | L2=" << fmt_sci(ver_p17.l2_rel_err)
              << " Linf=" << fmt_sci(ver_p17.linf_rel_err)
              << " mass=" << fmt_sci(ver_p17.mass_rel_err)
              << " | oracle=" << (ver_p17.passed ? "PASS" : "FAIL") << "\n";
    if (!smoke && (!ver_p0.passed || !ver_p17.passed)) all_ok = false;

    // ------------------------------------------------------------------------
    // 2. v17 D2Q9 LBM Karman Vortex Street (Re=100) + Matched-Step Speedup
    // ------------------------------------------------------------------------
    const int k_nx = smoke ? 120 : 240;
    const int k_ny = smoke ? 32 : 64;
    const int bench_steps = smoke ? 120 : 1200;
    const LbmKarmanProblem kar_bench = make_lbm_karman_re100(k_nx, k_ny, bench_steps, bench_steps / 2);
    std::vector<double> kb_r0, kb_u0, kb_v0, kb_cd0, kb_cl0;
    std::vector<double> kb_r17, kb_u17, kb_v17, kb_cd17, kb_cl17;
    const auto st_kb0 = solve_v0_lbm_karman_scalar_aos(kar_bench, kb_r0, kb_u0, kb_v0, kb_cd0, kb_cl0);
    const auto st_kb17 = solve_v17_lbm_karman_avx2_omp(kar_bench, kb_r17, kb_u17, kb_v17, kb_cd17, kb_cl17);
    const double kar_speedup = st_kb0.elapsed_ms / std::max(st_kb17.elapsed_ms, 1e-6);

    const LbmKarmanProblem kar_full = make_lbm_karman_re100(
        k_nx, k_ny, smoke ? 400 : 7000, smoke ? 200 : 3000);
    std::vector<double> kf_r, kf_u, kf_v, kf_cd, kf_cl;
    const auto st_kf = solve_v17_lbm_karman_avx2_omp(kar_full, kf_r, kf_u, kf_v, kf_cd, kf_cl);
    const auto ver_kf = verify_lbm_karman(kar_full, kf_r, kf_u, kf_v, kf_cd, kf_cl);

    std::cout << "\n[v17-B] D2Q9 LBM Karman Vortex Street (Re=100, " << k_nx << "x" << k_ny << "):\n";
    std::cout << "  Matched " << bench_steps << "-step bench: v0=" << st_kb0.elapsed_ms
              << " ms (" << st_kb0.mlups << " MLUPS) vs v17=" << st_kb17.elapsed_ms
              << " ms (" << st_kb17.mlups << " MLUPS) -> " << kar_speedup << "x\n";
    std::cout << "  Full " << kar_full.steps << "-step physics: " << st_kf.elapsed_ms
              << " ms (" << st_kf.mlups << " MLUPS) | St=" << std::setprecision(4) << ver_kf.strouhal
              << " Cd=" << ver_kf.cd_mean << " Cl_rms=" << ver_kf.cl_rms
              << " Cl=[" << ver_kf.cl_min << ", " << ver_kf.cl_max << "]"
              << " | oracle=" << (ver_kf.passed ? "PASS" : "FAIL") << "\n";
    if (!smoke && !ver_kf.passed) all_ok = false;

    // Compute vorticity omega_z = dv/dx - du/dy for dashboard visualization
    std::vector<double> vort(static_cast<std::size_t>(k_nx) * static_cast<std::size_t>(k_ny), 0.0);
    for (int j = 0; j < k_ny; ++j) {
        const int js = (j == 0) ? (k_ny - 1) : (j - 1);
        const int jn = (j == k_ny - 1) ? 0 : (j + 1);
        for (int i = 1; i < k_nx - 1; ++i) {
            const std::size_t idx = static_cast<std::size_t>(j) * static_cast<std::size_t>(k_nx) + static_cast<std::size_t>(i);
            if (kar_full.is_solid(i, j)) {
                vort[idx] = 0.0;
            } else {
                const double dvdx = 0.5 * (kf_v[idx + 1] - kf_v[idx - 1]);
                const double dudy = 0.5 * (kf_u[static_cast<std::size_t>(jn) * static_cast<std::size_t>(k_nx) + static_cast<std::size_t>(i)] -
                                           kf_u[static_cast<std::size_t>(js) * static_cast<std::size_t>(k_nx) + static_cast<std::size_t>(i)]);
                vort[idx] = dvdx - dudy;
            }
        }
    }

    // ------------------------------------------------------------------------
    // 3. v18 Linearized Structural Buckling Eigenvalue Solver
    // ------------------------------------------------------------------------
    std::vector<ColumnBenchRow> col_rows;
    const std::pair<std::string, ColumnBC> col_specs[3] = {
        {"Pinned-Pinned (K=1.0)", ColumnBC::PinnedPinned},
        {"Fixed-Free Cantilever (K=2.0)", ColumnBC::FixedFree},
        {"Fixed-Fixed (K=0.5)", ColumnBC::FixedFixed},
    };
    std::cout << "\n[v18-A] Euler-Bernoulli Column Buckling (N=16 Hermite Cubic Elements):\n";
    for (const auto& sp : col_specs) {
        const auto prob = make_euler_column(sp.second, 16, 2.0, 210.0e9, 8.0e-6);
        std::vector<double> phi;
        const auto st = solve_v18_column_buckling(prob, phi, 3);
        const double lam = st.critical_loads.empty() ? 0.0 : st.critical_loads[0];
        const auto ver = verify_buckling_column(prob, lam, phi);

        ColumnBenchRow row{};
        row.name = sp.first;
        row.k_factor = prob.k_factor();
        row.n_elems = prob.n_elems;
        row.ndof = st.ndof;
        row.iterations = st.iterations;
        row.elapsed_ms = st.elapsed_ms;
        row.pcr_fem = lam;
        row.pcr_exact = prob.exact_euler_pcr();
        row.eigen_rel_res = ver.eigen_rel_res;
        row.rayleigh_rel_err = ver.rayleigh_rel_err;
        row.analytical_rel_err = ver.analytical_rel_err;
        row.oracle_pass = ver.passed;
        row.mode_w = extract_column_deflection(prob, phi);
        col_rows.push_back(row);

        std::cout << "  " << sp.first << ": P_cr=" << std::fixed << std::setprecision(1) << lam
                  << " N (exact " << row.pcr_exact << " N, rel_err=" << fmt_sci(ver.analytical_rel_err)
                  << ", eig_res=" << fmt_sci(ver.eigen_rel_res) << ") | oracle="
                  << (ver.passed ? "PASS" : "FAIL") << "\n";
        if (!ver.passed) all_ok = false;
    }

    // Kirchhoff Square Plate Buckling (6x6 BFS C^1 bicubic)
    const auto plate = make_kirchhoff_square_plate(6, 1.0, 0.01, 210.0e9, 0.30);
    std::vector<double> phi_pl;
    const auto st_pl = solve_v18_plate_buckling(plate, phi_pl, 3);
    const double ncr_pl = st_pl.critical_loads.empty() ? 0.0 : st_pl.critical_loads[0];
    const auto ver_pl = verify_buckling_plate(plate, ncr_pl, phi_pl);
    std::cout << "\n[v18-B] Kirchhoff Square Plate Buckling (6x6 BFS C^1 Bicubic, ndof=" << st_pl.ndof << "):\n";
    std::cout << "  N_cr=" << std::fixed << std::setprecision(2) << ncr_pl
              << " N/m (exact 4*pi^2*D/b^2=" << plate.exact_kirchhoff_ncr()
              << " N/m, rel_err=" << fmt_sci(ver_pl.analytical_rel_err)
              << ", eig_res=" << fmt_sci(ver_pl.eigen_rel_res) << ") | oracle="
              << (ver_pl.passed ? "PASS" : "FAIL") << "\n";
    if (!ver_pl.passed) all_ok = false;

    // OpenMP Multi-Geometry Parametric Plate Buckling Sweep
    const int n_sweep = smoke ? 8 : 64;
    const auto sweep_cases = make_parametric_plate_sweep(n_sweep);
    std::vector<double> ncr_s0, ncr_s18;
    const auto sw_v0 = run_v0_buckling_sweep_scalar(sweep_cases, ncr_s0);
    const auto sw_v18 = run_v18_buckling_sweep_omp(sweep_cases, ncr_s18);
    const double sw_speedup = sw_v0.elapsed_ms / std::max(sw_v18.elapsed_ms, 1e-6);
    std::cout << "\n[v18-C] OpenMP Parametric Plate Buckling Sweep (" << n_sweep << " geometries):\n";
    std::cout << "  v0 Serial: " << std::fixed << std::setprecision(2) << sw_v0.elapsed_ms
              << " ms | v18 OpenMP: " << sw_v18.elapsed_ms << " ms -> " << sw_speedup
              << "x | passed=" << sw_v18.passed_cases << "/" << sw_v18.n_cases
              << " max_res=" << fmt_sci(sw_v18.max_eigen_rel_res)
              << " max_err=" << fmt_sci(sw_v18.max_analytical_rel_err) << "\n";
    if (sw_v18.passed_cases != sw_v18.n_cases) all_ok = false;

    if (smoke) {
        std::cout << "\n[SMOKE COMPLETE] all_ok=" << (all_ok ? "true" : "false") << "\n";
        return all_ok ? 0 : 1;
    }

    // ------------------------------------------------------------------------
    // Write results/cae_v7_results.json
    // ------------------------------------------------------------------------
    std::ofstream out("results/cae_v7_results.json");
    if (!out) {
        std::cerr << "[ERROR] Could not open results/cae_v7_results.json for writing.\n";
        return 1;
    }

    // Poiseuille profile vectors
    std::vector<double> y_norm(static_cast<std::size_t>(pois.ny));
    std::vector<double> ux_exact(static_cast<std::size_t>(pois.ny));
    std::vector<double> ux_lbm(static_cast<std::size_t>(pois.ny));
    const double H = static_cast<double>(pois.ny);
    for (int j = 0; j < pois.ny; ++j) {
        const double y = static_cast<double>(j) + 0.5;
        y_norm[static_cast<std::size_t>(j)] = y / H;
        ux_exact[static_cast<std::size_t>(j)] = 4.0 * pois.u_max * y * (H - y) / (H * H);
        ux_lbm[static_cast<std::size_t>(j)] =
            p_u17[static_cast<std::size_t>(j) * static_cast<std::size_t>(pois.nx) + static_cast<std::size_t>(pois.nx / 2)];
    }

    // Sampled Karman Cl(t) and Cd(t) post-transient history (160 points)
    const int n_hist_pts = 160;
    std::vector<double> hist_step(static_cast<std::size_t>(n_hist_pts));
    std::vector<double> hist_cl(static_cast<std::size_t>(n_hist_pts));
    std::vector<double> hist_cd(static_cast<std::size_t>(n_hist_pts));
    const std::size_t s0 = static_cast<std::size_t>(kar_full.transient_steps);
    const std::size_t win = kf_cl.size() - s0;
    for (int k = 0; k < n_hist_pts; ++k) {
        const std::size_t idx = s0 + (static_cast<std::size_t>(k) * (win - 1)) / static_cast<std::size_t>(n_hist_pts - 1);
        hist_step[static_cast<std::size_t>(k)] = static_cast<double>(idx);
        hist_cl[static_cast<std::size_t>(k)] = kf_cl[idx];
        hist_cd[static_cast<std::size_t>(k)] = kf_cd[idx];
    }

    // Parametric sweep buckling coefficient k_c = N_cr * b^2 / (pi^2 D)
    constexpr double kPi = 3.14159265358979323846;
    std::vector<double> sw_aspect(static_cast<std::size_t>(n_sweep));
    std::vector<double> sw_kc_fem(static_cast<std::size_t>(n_sweep));
    std::vector<double> sw_kc_exact(static_cast<std::size_t>(n_sweep));
    for (int k = 0; k < n_sweep; ++k) {
        BucklingPlateProblem pr{};
        pr.nx_elems = sweep_cases[static_cast<std::size_t>(k)].n_elems;
        pr.ny_elems = sweep_cases[static_cast<std::size_t>(k)].n_elems;
        pr.a = sweep_cases[static_cast<std::size_t>(k)].a;
        pr.b = sweep_cases[static_cast<std::size_t>(k)].b;
        pr.thickness = sweep_cases[static_cast<std::size_t>(k)].thickness;
        pr.E = 210.0e9;
        pr.nu = 0.30;
        const double denom = (kPi * kPi * pr.flexural_rigidity_D()) / (pr.b * pr.b);
        sw_aspect[static_cast<std::size_t>(k)] = pr.a / pr.b;
        sw_kc_fem[static_cast<std::size_t>(k)] = ncr_s18[static_cast<std::size_t>(k)] / denom;
        sw_kc_exact[static_cast<std::size_t>(k)] = pr.exact_kirchhoff_ncr() / denom;
    }

    out << "{\n";
    out << "  \"version\": \"7.0.0\",\n";
    out << "  \"measured_on_silicon\": true,\n";
    out << "  \"gpu_measured\": false,\n";
    out << "  \"omp_threads\": " << omp_threads << ",\n";

    // LBM block
    out << "  \"lbm_navier_stokes\": {\n";
    out << "    \"poiseuille\": {\n";
    out << "      \"grid\": \"" << pois.nx << "x" << pois.ny << "\",\n";
    out << "      \"nx\": " << pois.nx << ",\n";
    out << "      \"ny\": " << pois.ny << ",\n";
    out << "      \"steps\": " << pois.steps << ",\n";
    out << "      \"nu\": " << std::fixed << std::setprecision(4) << pois.nu << ",\n";
    out << "      \"u_max\": " << pois.u_max << ",\n";
    out << "      \"scalar_vs_avx2_diff\": " << std::scientific << std::setprecision(6) << pois_diff << ",\n";
    out << "      \"v0_scalar_aos\": {\n";
    out << "        \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_p0.elapsed_ms << ",\n";
    out << "        \"mlups\": " << std::setprecision(2) << st_p0.mlups << ",\n";
    out << "        \"l2_rel_err\": " << std::scientific << std::setprecision(6) << ver_p0.l2_rel_err << ",\n";
    out << "        \"linf_rel_err\": " << ver_p0.linf_rel_err << ",\n";
    out << "        \"mass_rel_err\": " << ver_p0.mass_rel_err << ",\n";
    out << "        \"oracle_pass\": " << (ver_p0.passed ? "true" : "false") << "\n";
    out << "      },\n";
    out << "      \"v17_avx2_omp\": {\n";
    out << "        \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_p17.elapsed_ms << ",\n";
    out << "        \"mlups\": " << std::setprecision(2) << st_p17.mlups << ",\n";
    out << "        \"speedup_vs_v0\": " << std::setprecision(3) << pois_speedup << ",\n";
    out << "        \"l2_rel_err\": " << std::scientific << std::setprecision(6) << ver_p17.l2_rel_err << ",\n";
    out << "        \"linf_rel_err\": " << ver_p17.linf_rel_err << ",\n";
    out << "        \"mass_rel_err\": " << ver_p17.mass_rel_err << ",\n";
    out << "        \"oracle_pass\": " << (ver_p17.passed ? "true" : "false") << "\n";
    out << "      },\n";
    out << "      \"y_norm\": "; write_json_vec(out, y_norm, 4); out << ",\n";
    out << "      \"ux_exact\": "; write_json_vec(out, ux_exact, 6); out << ",\n";
    out << "      \"ux_lbm\": "; write_json_vec(out, ux_lbm, 6); out << "\n";
    out << "    },\n";

    out << "    \"karman_re100\": {\n";
    out << "      \"grid\": \"" << k_nx << "x" << k_ny << "\",\n";
    out << "      \"nx\": " << k_nx << ",\n";
    out << "      \"ny\": " << k_ny << ",\n";
    out << "      \"reynolds\": " << std::fixed << std::setprecision(1) << kar_full.reynolds << ",\n";
    out << "      \"diameter\": " << kar_full.diameter << ",\n";
    out << "      \"u_inlet\": " << std::setprecision(4) << kar_full.u_inlet << ",\n";
    out << "      \"bench_steps\": " << bench_steps << ",\n";
    out << "      \"full_steps\": " << kar_full.steps << ",\n";
    out << "      \"v0_scalar_aos\": {\n";
    out << "        \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_kb0.elapsed_ms << ",\n";
    out << "        \"mlups\": " << std::setprecision(2) << st_kb0.mlups << "\n";
    out << "      },\n";
    out << "      \"v17_avx2_omp\": {\n";
    out << "        \"bench_elapsed_ms\": " << std::fixed << std::setprecision(3) << st_kb17.elapsed_ms << ",\n";
    out << "        \"bench_mlups\": " << std::setprecision(2) << st_kb17.mlups << ",\n";
    out << "        \"speedup_vs_v0\": " << std::setprecision(3) << kar_speedup << ",\n";
    out << "        \"full_elapsed_ms\": " << std::setprecision(3) << st_kf.elapsed_ms << ",\n";
    out << "        \"full_mlups\": " << std::setprecision(2) << st_kf.mlups << ",\n";
    out << "        \"strouhal\": " << std::setprecision(4) << ver_kf.strouhal << ",\n";
    out << "        \"cd_mean\": " << std::setprecision(4) << ver_kf.cd_mean << ",\n";
    out << "        \"cl_rms\": " << std::setprecision(4) << ver_kf.cl_rms << ",\n";
    out << "        \"cl_min\": " << std::setprecision(4) << ver_kf.cl_min << ",\n";
    out << "        \"cl_max\": " << std::setprecision(4) << ver_kf.cl_max << ",\n";
    out << "        \"zero_crossings\": " << ver_kf.zero_crossings << ",\n";
    out << "        \"oracle_pass\": " << (ver_kf.passed ? "true" : "false") << "\n";
    out << "      },\n";
    out << "      \"history_step\": "; write_json_vec(out, hist_step, 0); out << ",\n";
    out << "      \"history_cl\": "; write_json_vec(out, hist_cl, 4); out << ",\n";
    out << "      \"history_cd\": "; write_json_vec(out, hist_cd, 4); out << ",\n";
    out << "      \"vorticity_grid\": "; write_json_2d_downsample(out, vort, k_nx, k_ny, 60, 24, 4); out << "\n";
    out << "    }\n";
    out << "  },\n";

    // Buckling block
    out << "  \"buckling_eigen\": {\n";
    out << "    \"columns\": [\n";
    for (std::size_t i = 0; i < col_rows.size(); ++i) {
        const auto& r = col_rows[i];
        out << "      {\n";
        out << "        \"name\": \"" << r.name << "\",\n";
        out << "        \"k_factor\": " << std::fixed << std::setprecision(2) << r.k_factor << ",\n";
        out << "        \"n_elems\": " << r.n_elems << ",\n";
        out << "        \"ndof\": " << r.ndof << ",\n";
        out << "        \"iterations\": " << r.iterations << ",\n";
        out << "        \"elapsed_ms\": " << std::setprecision(3) << r.elapsed_ms << ",\n";
        out << "        \"P_cr_fem\": " << std::setprecision(2) << r.pcr_fem << ",\n";
        out << "        \"P_cr_exact\": " << std::setprecision(2) << r.pcr_exact << ",\n";
        out << "        \"eigen_rel_res\": " << std::scientific << std::setprecision(6) << r.eigen_rel_res << ",\n";
        out << "        \"rayleigh_rel_err\": " << r.rayleigh_rel_err << ",\n";
        out << "        \"analytical_rel_err\": " << r.analytical_rel_err << ",\n";
        out << "        \"oracle_pass\": " << (r.oracle_pass ? "true" : "false") << ",\n";
        out << "        \"mode_w\": "; write_json_vec(out, r.mode_w, 4); out << "\n";
        out << "      }" << (i + 1 < col_rows.size() ? "," : "") << "\n";
    }
    out << "    ],\n";
    out << "    \"plate_square\": {\n";
    out << "      \"mesh\": \"6x6 BFS C1\",\n";
    out << "      \"ndof\": " << st_pl.ndof << ",\n";
    out << "      \"iterations\": " << st_pl.iterations << ",\n";
    out << "      \"elapsed_ms\": " << std::fixed << std::setprecision(3) << st_pl.elapsed_ms << ",\n";
    out << "      \"N_cr_fem\": " << std::setprecision(2) << ncr_pl << ",\n";
    out << "      \"N_cr_exact\": " << std::setprecision(2) << plate.exact_kirchhoff_ncr() << ",\n";
    out << "      \"eigen_rel_res\": " << std::scientific << std::setprecision(6) << ver_pl.eigen_rel_res << ",\n";
    out << "      \"rayleigh_rel_err\": " << ver_pl.rayleigh_rel_err << ",\n";
    out << "      \"analytical_rel_err\": " << ver_pl.analytical_rel_err << ",\n";
    out << "      \"oracle_pass\": " << (ver_pl.passed ? "true" : "false") << "\n";
    out << "    },\n";
    out << "    \"parametric_sweep\": {\n";
    out << "      \"n_cases\": " << sw_v18.n_cases << ",\n";
    out << "      \"passed_cases\": " << sw_v18.passed_cases << ",\n";
    out << "      \"v0_serial_ms\": " << std::fixed << std::setprecision(3) << sw_v0.elapsed_ms << ",\n";
    out << "      \"v18_omp_ms\": " << std::setprecision(3) << sw_v18.elapsed_ms << ",\n";
    out << "      \"speedup_vs_v0\": " << std::setprecision(3) << sw_speedup << ",\n";
    out << "      \"max_eigen_rel_res\": " << std::scientific << std::setprecision(6) << sw_v18.max_eigen_rel_res << ",\n";
    out << "      \"max_analytical_rel_err\": " << sw_v18.max_analytical_rel_err << ",\n";
    out << "      \"aspect_ratios\": "; write_json_vec(out, sw_aspect, 3); out << ",\n";
    out << "      \"kc_fem\": "; write_json_vec(out, sw_kc_fem, 4); out << ",\n";
    out << "      \"kc_exact\": "; write_json_vec(out, sw_kc_exact, 4); out << "\n";
    out << "    }\n";
    out << "  }\n";
    out << "}\n";
    out.close();

    std::cout << "\nWrote results/cae_v7_results.json (all_ok=" << (all_ok ? "true" : "false") << ")\n";
    return all_ok ? 0 : 1;
}
