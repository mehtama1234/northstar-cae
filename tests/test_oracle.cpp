#include "../oracle/pde_oracle.hpp"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace northstar::oracle;

namespace {

// Small dense Gaussian elimination with partial pivoting (for oracle unit test ground truth only)
std::vector<double> dense_solve(std::vector<std::vector<double>> A, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        double maxv = std::abs(A[k][k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(A[i][k]) > maxv) {
                maxv = std::abs(A[i][k]);
                piv = i;
            }
        }
        if (piv != k) {
            std::swap(A[k], A[piv]);
            std::swap(b[k], b[piv]);
        }
        const double diag = A[k][k];
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = A[i][k] / diag;
            A[i][k] = 0.0;
            for (std::size_t j = k + 1; j < n; ++j) {
                A[i][j] -= factor * A[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    std::vector<double> x(n, 0.0);
    for (std::size_t ii = n; ii-- > 0;) {
        double s = b[ii];
        for (std::size_t j = ii + 1; j < n; ++j) {
            s -= A[ii][j] * x[j];
        }
        x[ii] = s / A[ii][ii];
    }
    return x;
}

std::vector<double> solve_thermal_exact(const ThermalProblem& prob) {
    const std::size_t n = static_cast<std::size_t>(prob.nx) * static_cast<std::size_t>(prob.ny);
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0.0));
    std::vector<double> b(n, 0.0);
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double t = prob.thickness;

    for (int j = 0; j < prob.ny; ++j) {
        const double wy = prob.wy(j);
        for (int i = 0; i < prob.nx; ++i) {
            const std::size_t id = prob.idx(i, j);
            const double wx = prob.wx(i);
            const double dA = wx * wy * dx * dy;
            double aP = prob.h_conv[id] * dA;
            if (i > 0) {
                const std::size_t nb = prob.idx(i - 1, j);
                const double G = harmonic_k(prob.k[id], prob.k[nb]) * t * (wy * dy) / dx;
                aP += G;
                A[id][nb] -= G;
            }
            if (i + 1 < prob.nx) {
                const std::size_t nb = prob.idx(i + 1, j);
                const double G = harmonic_k(prob.k[id], prob.k[nb]) * t * (wy * dy) / dx;
                aP += G;
                A[id][nb] -= G;
            }
            if (j > 0) {
                const std::size_t nb = prob.idx(i, j - 1);
                const double G = harmonic_k(prob.k[id], prob.k[nb]) * t * (wx * dx) / dy;
                aP += G;
                A[id][nb] -= G;
            }
            if (j + 1 < prob.ny) {
                const std::size_t nb = prob.idx(i, j + 1);
                const double G = harmonic_k(prob.k[id], prob.k[nb]) * t * (wx * dx) / dy;
                aP += G;
                A[id][nb] -= G;
            }
            A[id][id] = aP;
            b[id] = prob.q_gpu[id] * dA + prob.h_conv[id] * dA * prob.T_coolant;
        }
    }
    return dense_solve(std::move(A), std::move(b));
}

std::vector<double> solve_elasticity_exact(const ElasticityProblem& prob, const std::vector<double>& rho) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    std::vector<int> free_map(ndof, -1);
    std::size_t nfree = 0;
    for (std::size_t i = 0; i < ndof; ++i) {
        if (prob.fixed_dof[i] == 0) {
            free_map[i] = static_cast<int>(nfree++);
        }
    }

    const auto KE = q4_unit_stiffness(prob.nu);
    std::vector<std::vector<double>> K(nfree, std::vector<double>(nfree, 0.0));
    std::vector<double> rhs(nfree, 0.0);
    for (std::size_t i = 0; i < ndof; ++i) {
        if (free_map[i] >= 0) {
            rhs[static_cast<std::size_t>(free_map[i])] = prob.f[i];
        }
    }

    for (int ey = 0; ey < prob.nely; ++ey) {
        for (int ex = 0; ex < prob.nelx; ++ex) {
            const double re = rho[static_cast<std::size_t>(prob.elem_id(ex, ey))];
            const double Ee = prob.Emin + (prob.E0 - prob.Emin) * std::pow(re, prob.penal);
            const auto dofs = prob.elem_dofs(ex, ey);
            for (int a = 0; a < 8; ++a) {
                const int fa = free_map[static_cast<std::size_t>(dofs[a])];
                if (fa < 0) continue;
                for (int b = 0; b < 8; ++b) {
                    const int fb = free_map[static_cast<std::size_t>(dofs[b])];
                    if (fb < 0) continue;
                    K[static_cast<std::size_t>(fa)][static_cast<std::size_t>(fb)] += Ee * KE[a][b];
                }
            }
        }
    }

    const auto uf = dense_solve(std::move(K), std::move(rhs));
    std::vector<double> u(ndof, 0.0);
    for (std::size_t i = 0; i < ndof; ++i) {
        if (free_map[i] >= 0) {
            u[i] = uf[static_cast<std::size_t>(free_map[i])];
        }
    }
    return u;
}

int g_passed = 0;
int g_failed = 0;

void check(const std::string& name, bool cond) {
    if (cond) {
        ++g_passed;
        std::cout << "[PASS] " << name << "\n";
    } else {
        ++g_failed;
        std::cerr << "[FAIL] " << name << "\n";
    }
}

} // namespace

int main() {
    // 1. Uniform exact thermal solution accepted
    {
        ThermalProblem prob{};
        prob.nx = 9;
        prob.ny = 9;
        const std::size_t n = 81;
        prob.k.assign(n, 200.0);
        prob.h_conv.assign(n, 2500.0);
        prob.q_gpu.assign(n, 50000.0);
        std::vector<double> T(n, prob.T_coolant + 50000.0 / 2500.0);
        auto res = verify_thermal_pde(prob, T);
        check("01_thermal_uniform_exact_accepted",
              res.passed && res.residual_inf < 1e-13 && res.energy_balance_rel_err < 1e-13);

        // 2. Adversarial: perturbed temperature field rejected
        auto T_pert = T;
        T_pert[40] += 1e-4;
        auto res_pert = verify_thermal_pde(prob, T_pert);
        check("02_thermal_perturbed_field_rejected", !res_pert.passed && res_pert.residual_inf > 1e-12);

        // 3. Adversarial: broken global energy balance rejected (constant offset)
        auto T_shift = T;
        for (double& v : T_shift) v += 0.01;
        auto res_shift = verify_thermal_pde(prob, T_shift);
        check("03_thermal_broken_energy_balance_rejected",
              !res_shift.passed && res_shift.energy_balance_rel_err > 1e-11);

        // 4. Adversarial: NaN temperature rejected
        auto T_nan = T;
        T_nan[12] = std::numeric_limits<double>::quiet_NaN();
        auto res_nan = verify_thermal_pde(prob, T_nan);
        check("04_thermal_nan_field_rejected", !res_nan.passed);
    }

    // 5. Heterogeneous 1000 W AI GPU cold plate exact solve accepted
    {
        auto prob = make_ai_gpu_coldplate(9, 9);
        auto T = solve_thermal_exact(prob);
        auto res = verify_thermal_pde(prob, T);
        check("05_thermal_heterogeneous_exact_accepted",
              res.passed && std::abs(res.q_in_watts - 1000.0) < 1e-9 && res.T_max > prob.T_coolant);
    }

    // 6-10. 2D Q4 Elasticity FEM tests on 4x2 MBB beam
    {
        auto prob = make_mbb_beam(4, 2, 0.5);
        std::vector<double> rho(static_cast<std::size_t>(prob.nelem()), 0.5);
        auto u = solve_elasticity_exact(prob, rho);
        auto res = verify_elasticity_fem(prob, rho, u);
        check("06_elasticity_exact_mbb_accepted",
              res.passed && res.residual_inf < 1e-12 && res.volume_ok && res.max_von_mises > 0.0);

        // 7. Adversarial: perturbed free displacement rejected
        auto u_pert = u;
        const int free_dof = 2 * prob.node_id(2, 1) + 1;
        u_pert[static_cast<std::size_t>(free_dof)] += 1e-6;
        auto res_pert = verify_elasticity_fem(prob, rho, u_pert);
        check("07_elasticity_perturbed_displacement_rejected",
              !res_pert.passed && res_pert.residual_inf > 1e-10);

        // 8. Adversarial: fixed DOF violation rejected
        auto u_fix = u;
        u_fix[static_cast<std::size_t>(2 * prob.node_id(0, 0))] = 1e-5;
        auto res_fix = verify_elasticity_fem(prob, rho, u_fix);
        check("08_elasticity_fixed_dof_violation_rejected", !res_fix.passed && res_fix.fixed_dof_err > 1e-13);

        // 9. Adversarial: volume fraction violation rejected
        std::vector<double> rho_heavy(static_cast<std::size_t>(prob.nelem()), 0.65);
        auto u_heavy = solve_elasticity_exact(prob, rho_heavy);
        auto res_heavy = verify_elasticity_fem(prob, rho_heavy, u_heavy);
        check("09_elasticity_volume_violation_rejected", !res_heavy.passed && !res_heavy.volume_ok);

        // 10. Adversarial: out-of-bounds negative density rejected
        auto rho_neg = rho;
        rho_neg[0] = -0.1;
        auto res_neg = verify_elasticity_fem(prob, rho_neg, u);
        check("10_elasticity_negative_density_rejected", !res_neg.passed);

        // 11. Adjoint sensitivity exact analytical vs FD accepted
        const auto KE = q4_unit_stiffness(prob.nu);
        std::vector<double> dc(static_cast<std::size_t>(prob.nelem()), 0.0);
        for (int ey = 0; ey < prob.nely; ++ey) {
            for (int ex = 0; ex < prob.nelx; ++ex) {
                const int eid = prob.elem_id(ex, ey);
                const auto dofs = prob.elem_dofs(ex, ey);
                double ueKu = 0.0;
                for (int a = 0; a < 8; ++a) {
                    double s = 0.0;
                    for (int b = 0; b < 8; ++b) {
                        s += KE[a][b] * u[static_cast<std::size_t>(dofs[b])];
                    }
                    ueKu += u[static_cast<std::size_t>(dofs[a])] * s;
                }
                const double re = rho[static_cast<std::size_t>(eid)];
                dc[static_cast<std::size_t>(eid)] =
                    -prob.penal * (prob.E0 - prob.Emin) * std::pow(re, prob.penal - 1.0) * ueKu;
            }
        }
        auto eval_c = [&](const std::vector<double>& r_vec) {
            auto u_loc = solve_elasticity_exact(prob, r_vec);
            double c = 0.0;
            for (std::size_t i = 0; i < u_loc.size(); ++i) c += prob.f[i] * u_loc[i];
            return c;
        };
        std::vector<std::size_t> samples = {0, 2, 5, 7};
        auto sres = verify_adjoint_sensitivity_fd(rho, dc, samples, eval_c, 1e-6, 1e-5);
        check("11_adjoint_sensitivity_exact_accepted", sres.passed && sres.max_rel_err < 1e-7);

        // 12. Adversarial: corrupted sensitivity rejected
        auto dc_bad = dc;
        dc_bad[2] *= 1.05;
        auto sres_bad = verify_adjoint_sensitivity_fd(rho, dc_bad, samples, eval_c, 1e-6, 1e-5);
        check("12_adjoint_sensitivity_corrupted_rejected", !sres_bad.passed && sres_bad.max_rel_err > 1e-5);
    }

    std::cout << "Oracle tests summary: " << g_passed << " passed, " << g_failed << " failed.\n";
    return (g_failed == 0) ? 0 : 1;
}
