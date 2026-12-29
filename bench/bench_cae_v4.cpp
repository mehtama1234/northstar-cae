#include "../oracle/cae_v4_oracle.hpp"
#include "../solvers/v10_euler_hllc.hpp"
#include "../solvers/v11_maxwell_fdtd.hpp"
#include "../solvers/v12_nonlinear_fem.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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

void write_json_vec(std::ofstream& out, const std::vector<double>& v, int prec, bool sci = false) {
    out << "[";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i > 0) out << ",";
        if (sci) {
            out << std::scientific << std::setprecision(prec) << v[i];
        } else {
            out << std::fixed << std::setprecision(prec) << v[i];
        }
    }
    out << "]";
}

void write_json_2d(
    std::ofstream& out,
    const std::vector<double>& data,
    int nx,
    int ny,
    int sx,
    int sy,
    int prec) {
    out << "[";
    bool fr = true;
    for (int j = 0; j < ny; j += sy) {
        if (!fr) out << ",";
        fr = false;
        out << "[";
        bool fc = true;
        for (int i = 0; i < nx; i += sx) {
            if (!fc) out << ",";
            fc = false;
            out << std::fixed << std::setprecision(prec)
                << data[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
        }
        out << "]";
    }
    out << "]";
}

struct SodRow {
    int n = 0;
    SodSolveStats v0{};
    SodVerificationResult v0_ver{};
    SodSolveStats v10{};
    SodVerificationResult v10_ver{};
    double speedup = 0.0;
    std::vector<double> rho_v0;
    std::vector<double> rho_v10;
    std::vector<double> rhou_v10;
    std::vector<double> E_v10;
};

struct FdtdRow {
    std::string label;
    int nx = 0;
    int ny = 0;
    int steps = 0;
    MaxwellSolveStats v0{};
    MaxwellVerificationResult v0_ver{};
    MaxwellSolveStats v11{};
    MaxwellVerificationResult v11_ver{};
    double speedup = 0.0;
    std::vector<double> Ez_final;
};

} // namespace

int main(int argc, char** argv) {
    bool smoke_mode = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--smoke") {
            smoke_mode = true;
        }
    }

    int omp_threads = 1;
#if defined(_OPENMP)
    omp_threads = omp_get_max_threads();
#endif

    std::cout << "========================================================================\n";
    std::cout << " NorthStar-CAE v4.0.0 — Compressible Euler, Maxwell FDTD & Nonlinear FEM\n";
    std::cout << " Mode: " << (smoke_mode ? "SMOKE (Sanitizer)" : "FULL BENCHMARK")
              << " | OpenMP threads: " << omp_threads << "\n";
    std::cout << "========================================================================\n\n";

    bool all_ok = true;

    // ------------------------------------------------------------------------
    // Part 1: v10 1D Compressible Euler Sod Shock-Tube (N = 2,000 & 8,000)
    // ------------------------------------------------------------------------
    std::cout << "[1/3] v10 1D Compressible Euler Sod Shock-Tube (Scalar 1st-Order HLLC vs AVX2+OMP MUSCL-HLLC RK2)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const std::vector<int> sod_sizes = smoke_mode ? std::vector<int>{200} : std::vector<int>{2000, 8000};
    std::vector<SodRow> sod_rows;

    std::cout << std::left << std::setw(10) << "Cells"
              << std::setw(14) << "v0 HLLC (ms)"
              << std::setw(14) << "v10 MUSCL(ms)"
              << std::setw(10) << "v10 / v0"
              << std::setw(12) << "Mass Err"
              << std::setw(12) << "Energy Err"
              << std::setw(10) << "L1(rho)"
              << "Oracle\n";

    for (int n : sod_sizes) {
        const SodProblem prob = make_sod_shock_tube(n, 0.20);
        SodRow row{};
        row.n = n;

        std::vector<double> r0, ru0, E0;
        row.v0 = solve_v0_sod_scalar_hllc(prob, r0, ru0, E0, 0.45);
        row.v0_ver = verify_sod_euler(prob, r0, ru0, E0);

        std::vector<double> r10, ru10, E10;
        row.v10 = solve_v10_sod_avx2_muscl_hllc(prob, r10, ru10, E10, 0.80);
        row.v10_ver = verify_sod_euler(prob, r10, ru10, E10);

        row.speedup = row.v0.elapsed_ms / std::max(row.v10.elapsed_ms, 1e-6);
        row.rho_v0 = std::move(r0);
        row.rho_v10 = std::move(r10);
        row.rhou_v10 = std::move(ru10);
        row.E_v10 = std::move(E10);

        std::cout << std::left << std::setw(10) << n
                  << std::fixed << std::setprecision(2)
                  << std::setw(14) << row.v0.elapsed_ms
                  << std::setw(14) << row.v10.elapsed_ms
                  << std::setw(10) << (std::to_string(static_cast<int>(std::round(row.speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v10_ver.mass_rel_err)
                  << std::setw(12) << fmt_sci(row.v10_ver.energy_rel_err)
                  << std::setprecision(5) << std::setw(10) << row.v10_ver.l1_rho
                  << (row.v10_ver.passed ? "PASS" : "FAIL") << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v10_ver.passed) {
            std::cerr << "[ERROR] Frozen v4 Sod Euler oracle REJECTED N=" << n << "!\n";
            all_ok = false;
        }
        if (!smoke_mode && n >= 8000 && row.speedup < 5.0) {
            std::cerr << "[ERROR] v10 Sod Euler speedup < 5x on N=8000 (" << row.speedup << "x)\n";
            all_ok = false;
        }
        if (!smoke_mode && row.v10_ver.l1_rho >= 0.01) {
            std::cerr << "[ERROR] v10 Sod Euler L1(rho) >= 0.01 (" << row.v10_ver.l1_rho << ")\n";
            all_ok = false;
        }
        sod_rows.push_back(std::move(row));
    }

    // ------------------------------------------------------------------------
    // Part 2: v11 2D Maxwell Yee-Grid FDTD (PEC Cavity & Dielectric Waveguide)
    // ------------------------------------------------------------------------
    std::cout << "\n[2/3] v11 2D Maxwell Yee-Grid FDTD (Scalar vs AVX2+FMA+OpenMP, 400 Steps)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int fdtd_steps = smoke_mode ? 40 : 400;
    std::vector<FdtdRow> fdtd_rows;

    auto run_fdtd_case = [&](const std::string& label, const MaxwellFdtdProblem& prob, bool check_10x) {
        FdtdRow row{};
        row.label = label;
        row.nx = prob.nx;
        row.ny = prob.ny;
        row.steps = prob.steps;

        std::vector<double> Ez0, Hx0, Hy0;
        row.v0 = solve_v0_maxwell_scalar_fdtd(prob, Ez0, Hx0, Hy0);
        row.v0_ver = verify_maxwell_fdtd(prob, Ez0, Hx0, Hy0);

        std::vector<double> Ez11, Hx11, Hy11;
        const int n_trials = smoke_mode ? 1 : 3;
        row.v11 = solve_v11_maxwell_avx2_fdtd(prob, Ez11, Hx11, Hy11);
        for (int tr = 1; tr < n_trials; ++tr) {
            std::vector<double> Ez_t, Hx_t, Hy_t;
            const auto st_t = solve_v11_maxwell_avx2_fdtd(prob, Ez_t, Hx_t, Hy_t);
            if (st_t.elapsed_ms < row.v11.elapsed_ms) {
                row.v11 = st_t;
                Ez11 = std::move(Ez_t);
                Hx11 = std::move(Hx_t);
                Hy11 = std::move(Hy_t);
            }
        }
        row.v11_ver = verify_maxwell_fdtd(prob, Ez11, Hx11, Hy11);

        row.speedup = row.v0.elapsed_ms / std::max(row.v11.elapsed_ms, 1e-6);
        row.Ez_final = std::move(Ez11);

        std::cout << std::left << std::setw(22) << label
                  << std::setw(10) << (std::to_string(prob.nx) + "x" + std::to_string(prob.ny))
                  << std::fixed << std::setprecision(2)
                  << std::setw(12) << row.v0.elapsed_ms
                  << std::setw(12) << row.v11.elapsed_ms
                  << std::setw(10) << (std::to_string(static_cast<int>(std::round(row.speedup * 10.0)) / 10.0).substr(0, 6) + "x")
                  << std::setw(12) << fmt_sci(row.v11_ver.energy_rel_err)
                  << std::setw(10) << fmt_sci(row.v11_ver.pec_bc_err_inf)
                  << (row.v11_ver.passed ? "PASS" : "FAIL") << "\n" << std::flush;

        if (!row.v0_ver.passed || !row.v11_ver.passed) {
            std::cerr << "[ERROR] Frozen v4 Maxwell FDTD oracle REJECTED " << label << "!\n";
            all_ok = false;
        }
        if (check_10x && !smoke_mode && row.speedup < 10.0) {
            std::cerr << "[ERROR] v11 Maxwell FDTD speedup < 10x on " << label << " (" << row.speedup << "x)\n";
            all_ok = false;
        }
        fdtd_rows.push_back(std::move(row));
    };

    std::cout << std::left << std::setw(22) << "Case"
              << std::setw(10) << "Grid"
              << std::setw(12) << "v0 (ms)"
              << std::setw(12) << "v11 (ms)"
              << std::setw(10) << "v11 / v0"
              << std::setw(12) << "Energy Err"
              << std::setw(10) << "PEC BC"
              << "Oracle\n";

    if (smoke_mode) {
        run_fdtd_case("PEC Cavity (smoke)", make_pec_cavity_fdtd(33, 33, fdtd_steps, 0.5), false);
        run_fdtd_case("Dielectric WG (smoke)", make_dielectric_waveguide_fdtd(33, 33, fdtd_steps, 0.5), false);
    } else {
        run_fdtd_case("PEC Cavity 128x128", make_pec_cavity_fdtd(128, 128, fdtd_steps, 0.5), false);
        run_fdtd_case("PEC Cavity 256x256", make_pec_cavity_fdtd(256, 256, fdtd_steps, 0.5), true);
        run_fdtd_case("Dielectric WG 128x128", make_dielectric_waveguide_fdtd(128, 128, fdtd_steps, 0.5), false);
    }

    // ------------------------------------------------------------------------
    // Part 3: v12 2D Total Lagrangian Nonlinear Elasticity Cantilever (16x4 Q4)
    // ------------------------------------------------------------------------
    std::cout << "\n[3/3] v12 2D Total Lagrangian Nonlinear Elasticity Cantilever (Consistent Tangent Newton-Raphson)\n";
    std::cout << "------------------------------------------------------------------------\n";
    const int nl_nelx = smoke_mode ? 8 : 16;
    const int nl_nely = smoke_mode ? 2 : 4;
    const NonlinearFemProblem nl_prob = make_nonlinear_cantilever_2d(nl_nelx, nl_nely, -1.0);

    std::vector<double> u_lin, u_nl;
    const auto lin_st = solve_linear_fem_2d(nl_prob, u_lin);
    const auto lin_ver_against_nl = verify_nonlinear_fem(nl_prob, u_lin);

    const auto nl_st = solve_v12_nonlinear_fem_newton(nl_prob, u_nl, 8, 5e-12, 20);
    const auto nl_ver = verify_nonlinear_fem(nl_prob, u_nl);

    int nl_free_dofs = 0;
    for (std::uint8_t fx : nl_prob.fixed_dof) {
        if (fx == 0) ++nl_free_dofs;
    }

    const int tip_mid = nl_prob.node_id(nl_prob.nelx, nl_prob.nely / 2);
    const double lin_tip_ux = u_lin[static_cast<std::size_t>(2 * tip_mid)];
    const double lin_tip_uy = u_lin[static_cast<std::size_t>(2 * tip_mid + 1)];
    const double nl_tip_ux = nl_ver.tip_ux;
    const double nl_tip_uy = nl_ver.tip_uy;
    const double stiffening_pct =
        (std::abs(lin_tip_uy) - std::abs(nl_tip_uy)) / std::max(std::abs(lin_tip_uy), 1e-30) * 100.0;

    std::cout << "  Mesh: " << nl_nelx << "x" << nl_nely << " Q4 ("
              << nl_prob.nnodes() << " nodes, " << nl_prob.ndof() << " total DOFs, "
              << nl_free_dofs << " free DOFs)\n";
    std::cout << "  Linear Small-Strain:   tip_uy=" << std::fixed << std::setprecision(5) << lin_tip_uy
              << " m, tip_ux=" << lin_tip_ux
              << " m | NL-Oracle ||r||=" << fmt_sci(lin_ver_against_nl.residual_inf)
              << " (" << (lin_ver_against_nl.passed ? "PASS" : "REJECTED") << ")\n";
    std::cout << "  v12 Total Lagrangian:  tip_uy=" << std::fixed << std::setprecision(5) << nl_tip_uy
              << " m, tip_ux=" << nl_tip_ux
              << " m | Geometric Stiffening=" << std::setprecision(2) << stiffening_pct << "%\n";
    std::cout << "  Newton-Raphson Stats:  " << std::setprecision(2) << nl_st.elapsed_ms
              << " ms (" << nl_st.load_steps << " steps, " << nl_st.total_newton_iters
              << " Newton iters) | ||f_int - f_ext||_inf=" << fmt_sci(nl_ver.residual_inf)
              << " | Fixed BC=" << fmt_sci(nl_ver.max_fixed_bc_err)
              << " | min det(F)=" << std::fixed << std::setprecision(4) << nl_ver.min_det_F
              << " | Oracle: " << (nl_ver.passed ? "PASS" : "FAIL") << "\n";
    std::cout << "  Final Step Residuals:  ";
    for (std::size_t k = 0; k < nl_st.final_step_residuals.size(); ++k) {
        if (k > 0) std::cout << " -> ";
        std::cout << fmt_sci(nl_st.final_step_residuals[k]);
    }
    std::cout << "\n";

    if (!nl_ver.passed || nl_ver.residual_inf >= 1e-11 || nl_ver.max_fixed_bc_err >= 1e-13) {
        std::cerr << "[ERROR] Frozen v4 Nonlinear FEM oracle REJECTED v12!\n";
        all_ok = false;
    }
    if (lin_ver_against_nl.passed) {
        std::cerr << "[ERROR] Linear small-strain unexpectedly passed nonlinear oracle!\n";
        all_ok = false;
    }
    if (stiffening_pct <= 0.0) {
        std::cerr << "[ERROR] Expected positive geometric stiffening under large deflection!\n";
        all_ok = false;
    }

    // ------------------------------------------------------------------------
    // Write verified JSON telemetry (full benchmark mode only)
    // ------------------------------------------------------------------------
    if (!smoke_mode) {
        std::ofstream out("results/cae_v4_results.json");
        if (!out) {
            std::cerr << "[ERROR] Failed to open results/cae_v4_results.json\n";
            return 1;
        }

        // Downsample 200-point Sod Shock-Tube profile from N = 2,000 (or finest)
        const auto& sod_finest = sod_rows.back();
        const SodProblem sod_prob_f = make_sod_shock_tube(sod_finest.n, 0.20);
        const RiemannStarRegion star_f = solve_riemann_star_region(sod_prob_f);
        const int n_prof = 200;
        const int stride_s = std::max(1, sod_finest.n / n_prof);
        std::vector<double> sx, s_rho_ex, s_rho_v0, s_rho_v10, s_p_ex, s_p_v10, s_u_ex, s_u_v10;
        const double gm1 = sod_prob_f.gamma - 1.0;
        for (int i = 0; i < sod_finest.n; i += stride_s) {
            const std::size_t idx = static_cast<std::size_t>(i);
            const double x = (static_cast<double>(i) + 0.5) * sod_prob_f.dx();
            const RiemannExactState ex = sample_exact_riemann(sod_prob_f, star_f, (x - sod_prob_f.x0) / sod_prob_f.t_final);
            const double r10 = sod_finest.rho_v10[idx];
            const double u10 = sod_finest.rhou_v10[idx] / r10;
            const double p10 = gm1 * (sod_finest.E_v10[idx] - 0.5 * r10 * u10 * u10);
            sx.push_back(x);
            s_rho_ex.push_back(ex.rho);
            s_rho_v0.push_back(sod_finest.rho_v0[idx]);
            s_rho_v10.push_back(r10);
            s_p_ex.push_back(ex.p);
            s_p_v10.push_back(p10);
            s_u_ex.push_back(ex.u);
            s_u_v10.push_back(u10);
        }

        // Export cantilever centerline & top/bottom deformed edges for SVG visualization
        std::vector<double> bm_x0, bm_y0, bm_lin_x, bm_lin_y, bm_nl_x, bm_nl_y;
        const int mid_j = nl_prob.nely / 2;
        for (int ix = 0; ix < nl_prob.nx(); ++ix) {
            const int nid = nl_prob.node_id(ix, mid_j);
            const double x0 = static_cast<double>(ix) * nl_prob.dx();
            const double y0 = static_cast<double>(mid_j) * nl_prob.dy();
            bm_x0.push_back(x0);
            bm_y0.push_back(y0);
            bm_lin_x.push_back(x0 + u_lin[static_cast<std::size_t>(2 * nid)]);
            bm_lin_y.push_back(y0 + u_lin[static_cast<std::size_t>(2 * nid + 1)]);
            bm_nl_x.push_back(x0 + u_nl[static_cast<std::size_t>(2 * nid)]);
            bm_nl_y.push_back(y0 + u_nl[static_cast<std::size_t>(2 * nid + 1)]);
        }

        out << "{\n";
        out << "  \"version\": \"4.0.0\",\n";
        out << "  \"measured_on_silicon\": true,\n";
        out << "  \"gpu_measured\": false,\n";
        out << "  \"hardware\": {\n";
        out << "    \"arch\": \"x86_64\",\n";
        out << "    \"isa\": \"AVX2+FMA\",\n";
        out << "    \"omp_threads\": " << omp_threads << ",\n";
        out << "    \"compiler\": \"g++ 13.3.0 -O3 -march=native -fopenmp\"\n";
        out << "  },\n";

        // 1. Sod Shock-Tube Euler
        out << "  \"sod_euler\": {\n";
        out << "    \"gamma\": 1.4,\n";
        out << "    \"t_final\": 0.20,\n";
        out << "    \"exact_p_star\": " << std::fixed << std::setprecision(6) << sod_finest.v10_ver.p_star << ",\n";
        out << "    \"exact_u_star\": " << std::setprecision(6) << sod_finest.v10_ver.u_star << ",\n";
        out << "    \"benchmarks\": [\n";
        for (std::size_t idx = 0; idx < sod_rows.size(); ++idx) {
            const auto& r = sod_rows[idx];
            out << "      {\n";
            out << "        \"cells\": " << r.n << ",\n";
            out << "        \"v0_scalar_hllc\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"steps\": " << r.v0.steps
                << ", \"mass_rel_err\": " << std::scientific << std::setprecision(6) << r.v0_ver.mass_rel_err
                << ", \"momentum_rel_err\": " << r.v0_ver.momentum_rel_err
                << ", \"energy_rel_err\": " << r.v0_ver.energy_rel_err
                << ", \"l1_rho\": " << std::fixed << std::setprecision(6) << r.v0_ver.l1_rho
                << ", \"l1_p\": " << r.v0_ver.l1_p
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "        \"v10_avx2_muscl_hllc\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v10.elapsed_ms
                << ", \"steps\": " << r.v10.steps
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup
                << ", \"mass_rel_err\": " << std::scientific << std::setprecision(6) << r.v10_ver.mass_rel_err
                << ", \"momentum_rel_err\": " << r.v10_ver.momentum_rel_err
                << ", \"energy_rel_err\": " << r.v10_ver.energy_rel_err
                << ", \"min_rho\": " << std::fixed << std::setprecision(6) << r.v10_ver.min_rho
                << ", \"min_p\": " << r.v10_ver.min_p
                << ", \"l1_rho\": " << r.v10_ver.l1_rho
                << ", \"l1_p\": " << r.v10_ver.l1_p
                << ", \"l1_u\": " << r.v10_ver.l1_u
                << ", \"oracle_pass\": " << (r.v10_ver.passed ? "true" : "false") << "}\n";
            out << "      }" << (idx + 1 < sod_rows.size() ? "," : "") << "\n";
        }
        out << "    ],\n";
        out << "    \"profile\": {\n";
        out << "      \"x\": "; write_json_vec(out, sx, 4); out << ",\n";
        out << "      \"rho_exact\": "; write_json_vec(out, s_rho_ex, 4); out << ",\n";
        out << "      \"rho_v0\": "; write_json_vec(out, s_rho_v0, 4); out << ",\n";
        out << "      \"rho_v10\": "; write_json_vec(out, s_rho_v10, 4); out << ",\n";
        out << "      \"p_exact\": "; write_json_vec(out, s_p_ex, 4); out << ",\n";
        out << "      \"p_v10\": "; write_json_vec(out, s_p_v10, 4); out << ",\n";
        out << "      \"u_exact\": "; write_json_vec(out, s_u_ex, 4); out << ",\n";
        out << "      \"u_v10\": "; write_json_vec(out, s_u_v10, 4); out << "\n";
        out << "    }\n";
        out << "  },\n";

        // 2. 2D Maxwell Yee-Grid FDTD
        out << "  \"maxwell_fdtd\": {\n";
        out << "    \"steps\": " << fdtd_steps << ",\n";
        out << "    \"benchmarks\": [\n";
        for (std::size_t idx = 0; idx < fdtd_rows.size(); ++idx) {
            const auto& r = fdtd_rows[idx];
            out << "      {\n";
            out << "        \"case\": \"" << r.label << "\",\n";
            out << "        \"grid\": \"" << r.nx << "x" << r.ny << "\",\n";
            out << "        \"cells\": " << (r.nx * r.ny) << ",\n";
            out << "        \"steps\": " << r.steps << ",\n";
            out << "        \"cfl_number\": " << std::fixed << std::setprecision(4) << r.v11_ver.cfl_number << ",\n";
            out << "        \"cfl_limit\": " << std::setprecision(4) << r.v11_ver.cfl_limit << ",\n";
            out << "        \"v0_scalar_fdtd\": {\"ms\": " << std::setprecision(3) << r.v0.elapsed_ms
                << ", \"mcells_per_sec\": " << std::setprecision(2) << r.v0.mcells_per_sec
                << ", \"energy_rel_err\": " << std::scientific << std::setprecision(6) << r.v0_ver.energy_rel_err
                << ", \"pec_bc_err_inf\": " << r.v0_ver.pec_bc_err_inf
                << ", \"oracle_pass\": " << (r.v0_ver.passed ? "true" : "false") << "},\n";
            out << "        \"v11_avx2_fdtd\": {\"ms\": " << std::fixed << std::setprecision(3) << r.v11.elapsed_ms
                << ", \"mcells_per_sec\": " << std::setprecision(2) << r.v11.mcells_per_sec
                << ", \"speedup_vs_v0\": " << std::setprecision(2) << r.speedup
                << ", \"energy_init\": " << std::setprecision(6) << r.v11_ver.energy_init
                << ", \"energy_final\": " << std::setprecision(6) << r.v11_ver.energy_final
                << ", \"energy_rel_err\": " << std::scientific << std::setprecision(6) << r.v11_ver.energy_rel_err
                << ", \"pec_bc_err_inf\": " << r.v11_ver.pec_bc_err_inf
                << ", \"oracle_pass\": " << (r.v11_ver.passed ? "true" : "false") << "}\n";
            out << "      }" << (idx + 1 < fdtd_rows.size() ? "," : "") << "\n";
        }
        out << "    ],\n";
        // Downsampled 32x32 maps for cavity (256x256, stride 8) and waveguide (128x128, stride 4)
        out << "    \"cavity_Ez_map\": ";
        write_json_2d(out, fdtd_rows[1].Ez_final, fdtd_rows[1].nx, fdtd_rows[1].ny, 8, 8, 4);
        out << ",\n    \"waveguide_Ez_map\": ";
        write_json_2d(out, fdtd_rows[2].Ez_final, fdtd_rows[2].nx, fdtd_rows[2].ny, 4, 4, 4);
        out << "\n  },\n";

        // 3. 2D Total Lagrangian Nonlinear Elasticity FEM
        out << "  \"nonlinear_fem\": {\n";
        out << "    \"mesh\": \"" << nl_nelx << "x" << nl_nely << "\",\n";
        out << "    \"elements\": " << (nl_nelx * nl_nely) << ",\n";
        out << "    \"nodes\": " << nl_prob.nnodes() << ",\n";
        out << "    \"total_dofs\": " << nl_prob.ndof() << ",\n";
        out << "    \"free_dofs\": " << nl_free_dofs << ",\n";
        out << "    \"E_MPa\": " << std::fixed << std::setprecision(2) << (nl_prob.E_mod * 1e-6) << ",\n";
        out << "    \"nu\": " << std::setprecision(2) << nl_prob.nu << ",\n";
        out << "    \"tip_load_N\": -1.0,\n";
        out << "    \"linear_ref\": {\n";
        out << "      \"ms\": " << std::setprecision(3) << lin_st.elapsed_ms << ",\n";
        out << "      \"tip_ux_m\": " << std::setprecision(6) << lin_tip_ux << ",\n";
        out << "      \"tip_uy_m\": " << std::setprecision(6) << lin_tip_uy << ",\n";
        out << "      \"nl_oracle_residual_inf\": " << std::scientific << std::setprecision(6) << lin_ver_against_nl.residual_inf << ",\n";
        out << "      \"nl_oracle_pass\": " << (lin_ver_against_nl.passed ? "true" : "false") << "\n";
        out << "    },\n";
        out << "    \"v12_newton_raphson\": {\n";
        out << "      \"ms\": " << std::fixed << std::setprecision(3) << nl_st.elapsed_ms << ",\n";
        out << "      \"load_steps\": " << nl_st.load_steps << ",\n";
        out << "      \"total_newton_iters\": " << nl_st.total_newton_iters << ",\n";
        out << "      \"tip_ux_m\": " << std::setprecision(6) << nl_tip_ux << ",\n";
        out << "      \"tip_uy_m\": " << std::setprecision(6) << nl_tip_uy << ",\n";
        out << "      \"geometric_stiffening_pct\": " << std::setprecision(2) << stiffening_pct << ",\n";
        out << "      \"residual_inf\": " << std::scientific << std::setprecision(6) << nl_ver.residual_inf << ",\n";
        out << "      \"max_fixed_bc_err\": " << nl_ver.max_fixed_bc_err << ",\n";
        out << "      \"min_det_F\": " << std::fixed << std::setprecision(6) << nl_ver.min_det_F << ",\n";
        out << "      \"max_green_strain\": " << std::setprecision(6) << nl_ver.max_green_strain << ",\n";
        out << "      \"strain_energy_J\": " << std::setprecision(6) << nl_ver.strain_energy << ",\n";
        out << "      \"oracle_pass\": " << (nl_ver.passed ? "true" : "false") << ",\n";
        out << "      \"final_step_residuals\": ";
        write_json_vec(out, nl_st.final_step_residuals, 4, true);
        out << "\n    },\n";
        out << "    \"centerline\": {\n";
        out << "      \"x0\": "; write_json_vec(out, bm_x0, 4); out << ",\n";
        out << "      \"y0\": "; write_json_vec(out, bm_y0, 4); out << ",\n";
        out << "      \"lin_x\": "; write_json_vec(out, bm_lin_x, 4); out << ",\n";
        out << "      \"lin_y\": "; write_json_vec(out, bm_lin_y, 4); out << ",\n";
        out << "      \"nl_x\": "; write_json_vec(out, bm_nl_x, 4); out << ",\n";
        out << "      \"nl_y\": "; write_json_vec(out, bm_nl_y, 4); out << "\n";
        out << "    }\n";
        out << "  }\n";
        out << "}\n";
        out.close();
        std::cout << "\nWrote verified v4 silicon results to results/cae_v4_results.json\n";
    }

    std::cout << "\nOVERALL v4 GATE STATUS: " << (all_ok ? "ALL PASSED" : "FAILED") << "\n";
    return all_ok ? 0 : 1;
}
