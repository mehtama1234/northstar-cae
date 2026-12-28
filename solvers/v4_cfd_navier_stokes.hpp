#pragma once

#include "../oracle/cfd_modal_oracle.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace northstar::solvers {

namespace cfd_detail {

inline std::vector<double> dense_solve_small_cfd(
    std::vector<std::vector<double>> A,
    std::vector<double> b) {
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
        if (std::abs(diag) < 1e-30) continue;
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
        x[ii] = (std::abs(A[ii][ii]) > 1e-30) ? (s / A[ii][ii]) : 0.0;
    }
    return x;
}

// Cell-centered 5-point Neumann Poisson level with split Red-Black AVX2 smoother
struct PoissonLevel {
    int nx = 0;
    int ny = 0;
    int stride = 0; // padded half-row width

    // Full-grid face conductances (symmetric):
    // gw(i,j) connects (i-1,j)-(i,j), ge(i,j) connects (i,j)-(i+1,j)
    // gs(i,j) connects (i,j-1)-(i,j), gn(i,j) connects (i,j)-(i,j+1)
    std::vector<double> gw, ge, gs, gn, inv_ap;

    // Split Red-Black buffers: color c in {0 (red: (i+j)%2==0), 1 (black: (i+j)%2==1)}
    std::vector<double> rb_gw[2], rb_ge[2], rb_gs[2], rb_gn[2], rb_inv_ap[2];
    std::vector<double> rb_x[2], rb_b[2];

    [[nodiscard]] inline int row_count(int j, int c) const noexcept {
        const int start = (j ^ c) & 1;
        return (start < nx) ? ((nx - 1 - start) / 2 + 1) : 0;
    }

    [[nodiscard]] inline std::size_t rb_off(int j, int k) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(stride) +
               static_cast<std::size_t>(k);
    }

    void init_from_conductances(
        int nx_,
        int ny_,
        std::vector<double> gw_,
        std::vector<double> ge_,
        std::vector<double> gs_,
        std::vector<double> gn_) {
        nx = nx_;
        ny = ny_;
        stride = ((nx + 1) / 2 + 4 + 3) & ~3; // 4-double padded for AVX2
        gw = std::move(gw_);
        ge = std::move(ge_);
        gs = std::move(gs_);
        gn = std::move(gn_);

        const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
        inv_ap.assign(n, 0.0);
        for (std::size_t id = 0; id < n; ++id) {
            const double ap = gw[id] + ge[id] + gs[id] + gn[id];
            inv_ap[id] = (ap > 0.0) ? (1.0 / ap) : 0.0;
        }

        const std::size_t rbsz = static_cast<std::size_t>(ny) * static_cast<std::size_t>(stride);
        for (int c = 0; c < 2; ++c) {
            rb_gw[c].assign(rbsz, 0.0);
            rb_ge[c].assign(rbsz, 0.0);
            rb_gs[c].assign(rbsz, 0.0);
            rb_gn[c].assign(rbsz, 0.0);
            rb_inv_ap[c].assign(rbsz, 0.0);
            rb_x[c].assign(rbsz, 0.0);
            rb_b[c].assign(rbsz, 0.0);
        }

        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int c = (i + j) & 1;
                const int k = i / 2;
                const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                       static_cast<std::size_t>(i);
                const std::size_t off = rb_off(j, k);
                rb_gw[c][off] = gw[id];
                rb_ge[c][off] = ge[id];
                rb_gs[c][off] = gs[id];
                rb_gn[c][off] = gn[id];
                rb_inv_ap[c][off] = inv_ap[id];
            }
        }
    }

    void pack_rhs(const std::vector<double>& rhs) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int c = (i + j) & 1;
                rb_b[c][rb_off(j, i / 2)] =
                    rhs[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                        static_cast<std::size_t>(i)];
            }
        }
    }

    void zero_x() {
        std::fill(rb_x[0].begin(), rb_x[0].end(), 0.0);
        std::fill(rb_x[1].begin(), rb_x[1].end(), 0.0);
    }

    void unpack_x(std::vector<double>& x) const {
        x.resize(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int c = (i + j) & 1;
                x[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                  static_cast<std::size_t>(i)] = rb_x[c][rb_off(j, i / 2)];
            }
        }
    }

    // AVX2+FMA Red-Black Gauss-Seidel / SOR smoother (omega = 1.0 for MG)
    void smooth_rb(int sweeps, double omega = 1.0, bool use_omp = true) {
        for (int s = 0; s < sweeps; ++s) {
            for (int c = 0; c < 2; ++c) {
                const int o = 1 - c;
                #pragma omp parallel for schedule(static) if (use_omp && ny >= 96)
                for (int j = 0; j < ny; ++j) {
                    const int start = (j ^ c) & 1;
                    const int cnt = row_count(j, c);
                    const std::size_t row_off = static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
                    const std::size_t row_s = (j > 0) ? (row_off - static_cast<std::size_t>(stride)) : row_off;
                    const std::size_t row_n = (j + 1 < ny) ? (row_off + static_cast<std::size_t>(stride)) : row_off;

                    double* xc = rb_x[c].data() + row_off;
                    const double* bc = rb_b[c].data() + row_off;
                    const double* gwc = rb_gw[c].data() + row_off;
                    const double* gec = rb_ge[c].data() + row_off;
                    const double* gsc = rb_gs[c].data() + row_off;
                    const double* gnc = rb_gn[c].data() + row_off;
                    const double* invp = rb_inv_ap[c].data() + row_off;

                    const double* xo = rb_x[o].data() + row_off;
                    const double* xos = rb_x[o].data() + row_s;
                    const double* xon = rb_x[o].data() + row_n;

                    // If start == 0: i = 2k -> left neighbor is (2k-1) -> index k-1 in xo, right is (2k+1) -> index k in xo
                    // If start == 1: i = 2k+1 -> left neighbor is (2k) -> index k in xo, right is (2k+2) -> index k+1 in xo
                    const int k_begin = (start == 0) ? 1 : 0;
                    const int k_end = (start == 0) ? cnt : std::max(0, cnt - 1);

                    // Left boundary element if start == 0 (k = 0, i = 0, gw = 0)
                    if (start == 0 && cnt > 0) {
                        const double rhs_val = bc[0] + gec[0] * xo[0] + gsc[0] * xos[0] + gnc[0] * xon[0];
                        const double gs_val = rhs_val * invp[0];
                        xc[0] = (omega == 1.0) ? gs_val : (xc[0] + omega * (gs_val - xc[0]));
                    }

                    int k = k_begin;
                    const int w_shift = (start == 0) ? -1 : 0;
                    const int e_shift = (start == 0) ? 0 : 1;

#if defined(__AVX2__)
                    const __m256d v_om = _mm256_set1_pd(omega);
                    for (; k + 4 <= k_end; k += 4) {
                        __m256d acc = _mm256_loadu_pd(bc + k);
                        acc = _mm256_fmadd_pd(_mm256_loadu_pd(gwc + k), _mm256_loadu_pd(xo + k + w_shift), acc);
                        acc = _mm256_fmadd_pd(_mm256_loadu_pd(gec + k), _mm256_loadu_pd(xo + k + e_shift), acc);
                        acc = _mm256_fmadd_pd(_mm256_loadu_pd(gsc + k), _mm256_loadu_pd(xos + k), acc);
                        acc = _mm256_fmadd_pd(_mm256_loadu_pd(gnc + k), _mm256_loadu_pd(xon + k), acc);
                        __m256d gs_v = _mm256_mul_pd(acc, _mm256_loadu_pd(invp + k));
                        if (omega != 1.0) {
                            __m256d cur = _mm256_loadu_pd(xc + k);
                            gs_v = _mm256_fmadd_pd(v_om, _mm256_sub_pd(gs_v, cur), cur);
                        }
                        _mm256_storeu_pd(xc + k, gs_v);
                    }
#endif
                    for (; k < k_end; ++k) {
                        const double rhs_val = bc[k] +
                                               gwc[k] * xo[k + w_shift] +
                                               gec[k] * xo[k + e_shift] +
                                               gsc[k] * xos[k] +
                                               gnc[k] * xon[k];
                        const double gs_val = rhs_val * invp[k];
                        xc[k] = (omega == 1.0) ? gs_val : (xc[k] + omega * (gs_val - xc[k]));
                    }

                    // Right boundary element if start == 1 (k = cnt - 1)
                    if (start == 1 && cnt > 0) {
                        const int kl = cnt - 1;
                        const int i_pos = 2 * kl + 1;
                        const double e_term = (i_pos + 1 < nx) ? (gec[kl] * xo[kl + 1]) : 0.0;
                        const double rhs_val = bc[kl] + gwc[kl] * xo[kl] + e_term +
                                               gsc[kl] * xos[kl] + gnc[kl] * xon[kl];
                        const double gs_val = rhs_val * invp[kl];
                        xc[kl] = (omega == 1.0) ? gs_val : (xc[kl] + omega * (gs_val - xc[kl]));
                    }
                }
            }
        }
    }

    // Compute full-grid residual r = b - A*x and return ||r||_inf
    double compute_residual(std::vector<double>& r) const {
        r.resize(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        double max_r = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int c = (i + j) & 1;
                const int o = 1 - c;
                const int k = i / 2;
                const std::size_t off = rb_off(j, k);
                const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                       static_cast<std::size_t>(i);
                const double xc = rb_x[c][off];
                const double ap = gw[id] + ge[id] + gs[id] + gn[id];
                double nb = 0.0;
                if (i > 0) nb += gw[id] * rb_x[o][rb_off(j, (i - 1) / 2)];
                if (i + 1 < nx) nb += ge[id] * rb_x[o][rb_off(j, (i + 1) / 2)];
                if (j > 0) nb += gs[id] * rb_x[o][rb_off(j - 1, k)];
                if (j + 1 < ny) nb += gn[id] * rb_x[o][rb_off(j + 1, k)];
                const double res = rb_b[c][off] - (ap * xc - nb);
                r[id] = res;
                max_r = std::max(max_r, std::abs(res));
            }
        }
        return max_r;
    }

    void subtract_mean() {
        double sum = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int c = 0; c < 2; ++c) {
                const int cnt = row_count(j, c);
                const double* xp = rb_x[c].data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
                for (int k = 0; k < cnt; ++k) sum += xp[k];
            }
        }
        const double mean = sum / static_cast<double>(nx * ny);
        for (int j = 0; j < ny; ++j) {
            for (int c = 0; c < 2; ++c) {
                const int cnt = row_count(j, c);
                double* xp = rb_x[c].data() + static_cast<std::size_t>(j) * static_cast<std::size_t>(stride);
                for (int k = 0; k < cnt; ++k) xp[k] -= mean;
            }
        }
    }
};

// Galerkin Cell-Centered Multigrid Solver for 2D MAC Pressure-Poisson (-Lap_N p = rhs)
class MacPoissonMultigrid {
public:
    std::vector<PoissonLevel> levels;
    std::vector<std::vector<double>> coarse_A;
    std::vector<double> tmp_res;

    void build(int nx, int ny, double dx, double dy) {
        levels.clear();
        const double gx0 = 1.0 / (dx * dx);
        const double gy0 = 1.0 / (dy * dy);

        const std::size_t n0 = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
        std::vector<double> gw(n0, 0.0), ge(n0, 0.0), gs(n0, 0.0), gn(n0, 0.0);
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                       static_cast<std::size_t>(i);
                if (i > 0) gw[id] = gx0;
                if (i + 1 < nx) ge[id] = gx0;
                if (j > 0) gs[id] = gy0;
                if (j + 1 < ny) gn[id] = gy0;
            }
        }

        PoissonLevel lvl0;
        lvl0.init_from_conductances(nx, ny, std::move(gw), std::move(ge), std::move(gs), std::move(gn));
        levels.push_back(std::move(lvl0));

        // Coarsen via exact Galerkin A_c = P^T A_f P (piecewise-constant P)
        while (levels.back().nx > 5 && levels.back().ny > 5) {
            const auto& f = levels.back();
            const int nxc = (f.nx + 1) / 2;
            const int nyc = (f.ny + 1) / 2;
            const std::size_t nc = static_cast<std::size_t>(nxc) * static_cast<std::size_t>(nyc);
            std::vector<double> cgw(nc, 0.0), cge(nc, 0.0), cgs(nc, 0.0), cgn(nc, 0.0);

            for (int jc = 0; jc < nyc; ++jc) {
                for (int ic = 0; ic < nxc; ++ic) {
                    const std::size_t cid = static_cast<std::size_t>(jc) * static_cast<std::size_t>(nxc) +
                                            static_cast<std::size_t>(ic);
                    // East face between ic and ic+1 crosses fine x = 2*ic+1 -> 2*ic+2
                    if (ic + 1 < nxc) {
                        const int ifx = 2 * ic + 1;
                        double g_sum = 0.0;
                        for (int dy_i = 0; dy_i < 2; ++dy_i) {
                            const int jfy = 2 * jc + dy_i;
                            if (jfy < f.ny && ifx < f.nx) {
                                g_sum += f.ge[static_cast<std::size_t>(jfy) * static_cast<std::size_t>(f.nx) +
                                              static_cast<std::size_t>(ifx)];
                            }
                        }
                        const double g_coarse = 0.5 * g_sum;
                        cge[cid] = g_coarse;
                        cgw[cid + 1] = g_coarse;
                    }
                    // North face between jc and jc+1 crosses fine y = 2*jc+1 -> 2*jc+2
                    if (jc + 1 < nyc) {
                        const int jfy = 2 * jc + 1;
                        double g_sum = 0.0;
                        for (int dx_i = 0; dx_i < 2; ++dx_i) {
                            const int ifx = 2 * ic + dx_i;
                            if (ifx < f.nx && jfy < f.ny) {
                                g_sum += f.gn[static_cast<std::size_t>(jfy) * static_cast<std::size_t>(f.nx) +
                                              static_cast<std::size_t>(ifx)];
                            }
                        }
                        const double g_coarse = 0.5 * g_sum;
                        cgn[cid] = g_coarse;
                        cgs[cid + static_cast<std::size_t>(nxc)] = g_coarse;
                    }
                }
            }

            PoissonLevel lvlc;
            lvlc.init_from_conductances(nxc, nyc, std::move(cgw), std::move(cge), std::move(cgs), std::move(cgn));
            levels.push_back(std::move(lvlc));
        }

        // Prebuild dense matrix for coarsest level (pin cell 0 to 0 for Neumann gauge)
        const auto& cl = levels.back();
        const std::size_t nc = static_cast<std::size_t>(cl.nx) * static_cast<std::size_t>(cl.ny);
        coarse_A.assign(nc, std::vector<double>(nc, 0.0));
        for (int j = 0; j < cl.ny; ++j) {
            for (int i = 0; i < cl.nx; ++i) {
                const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(cl.nx) +
                                       static_cast<std::size_t>(i);
                if (id == 0) {
                    coarse_A[0][0] = 1.0;
                    continue;
                }
                coarse_A[id][id] = cl.gw[id] + cl.ge[id] + cl.gs[id] + cl.gn[id];
                if (i > 0) coarse_A[id][id - 1] = -cl.gw[id];
                if (i + 1 < cl.nx) coarse_A[id][id + 1] = -cl.ge[id];
                if (j > 0) coarse_A[id][id - static_cast<std::size_t>(cl.nx)] = -cl.gs[id];
                if (j + 1 < cl.ny) coarse_A[id][id + static_cast<std::size_t>(cl.nx)] = -cl.gn[id];
            }
        }
    }

    void vcycle(std::size_t l, bool use_omp) {
        if (l + 1 == levels.size()) {
            auto& cl = levels[l];
            const std::size_t nc = static_cast<std::size_t>(cl.nx) * static_cast<std::size_t>(cl.ny);
            std::vector<double> rhs(nc, 0.0);
            for (int j = 0; j < cl.ny; ++j) {
                for (int i = 0; i < cl.nx; ++i) {
                    const int c = (i + j) & 1;
                    rhs[static_cast<std::size_t>(j) * static_cast<std::size_t>(cl.nx) +
                        static_cast<std::size_t>(i)] = cl.rb_b[c][cl.rb_off(j, i / 2)];
                }
            }
            rhs[0] = 0.0;
            const auto sol = dense_solve_small_cfd(coarse_A, rhs);
            double mean = 0.0;
            for (double v : sol) mean += v;
            mean /= static_cast<double>(nc);
            for (int j = 0; j < cl.ny; ++j) {
                for (int i = 0; i < cl.nx; ++i) {
                    const int c = (i + j) & 1;
                    cl.rb_x[c][cl.rb_off(j, i / 2)] =
                        sol[static_cast<std::size_t>(j) * static_cast<std::size_t>(cl.nx) +
                            static_cast<std::size_t>(i)] - mean;
                }
            }
            return;
        }

        auto& fine = levels[l];
        auto& coarse = levels[l + 1];

        fine.smooth_rb(2, 1.0, use_omp);

        std::vector<double> res;
        (void)fine.compute_residual(res);

        // Restrict R = P^T (conservative sum)
        std::vector<double> c_rhs(
            static_cast<std::size_t>(coarse.nx) * static_cast<std::size_t>(coarse.ny), 0.0);
        for (int jf = 0; jf < fine.ny; ++jf) {
            const int jc = jf / 2;
            const std::size_t f_row = static_cast<std::size_t>(jf) * static_cast<std::size_t>(fine.nx);
            const std::size_t c_row = static_cast<std::size_t>(jc) * static_cast<std::size_t>(coarse.nx);
            for (int ifx = 0; ifx < fine.nx; ++ifx) {
                c_rhs[c_row + static_cast<std::size_t>(ifx / 2)] += res[f_row + static_cast<std::size_t>(ifx)];
            }
        }
        coarse.pack_rhs(c_rhs);
        coarse.zero_x();

        vcycle(l + 1, use_omp);

        // Prolongate P (piecewise-constant add)
        for (int jf = 0; jf < fine.ny; ++jf) {
            const int jc = jf / 2;
            for (int ifx = 0; ifx < fine.nx; ++ifx) {
                const int ic = ifx / 2;
                const int cf = (ifx + jf) & 1;
                const int cc = (ic + jc) & 1;
                fine.rb_x[cf][fine.rb_off(jf, ifx / 2)] +=
                    coarse.rb_x[cc][coarse.rb_off(jc, ic / 2)];
            }
        }

        fine.smooth_rb(2, 1.0, use_omp);
    }

    int solve(
        const std::vector<double>& rhs,
        std::vector<double>& p,
        double tol = 1e-13,
        int max_cycles = 40,
        bool zero_init = true,
        bool use_omp = true) {
        auto& fine = levels[0];
        fine.pack_rhs(rhs);
        if (zero_init) {
            fine.zero_x();
        } else {
            for (int j = 0; j < fine.ny; ++j) {
                for (int i = 0; i < fine.nx; ++i) {
                    const int c = (i + j) & 1;
                    fine.rb_x[c][fine.rb_off(j, i / 2)] =
                        p[static_cast<std::size_t>(j) * static_cast<std::size_t>(fine.nx) +
                          static_cast<std::size_t>(i)];
                }
            }
        }

        int cyc = 0;
        for (cyc = 1; cyc <= max_cycles; ++cyc) {
            vcycle(0, use_omp);
            fine.subtract_mean();
            const double r_inf = fine.compute_residual(tmp_res);
            if (r_inf < tol) break;
        }
        fine.unpack_x(p);
        return cyc;
    }
};

} // namespace cfd_detail

struct PressurePoissonBenchResult {
    int nx = 0;
    int ny = 0;
    double v0_sor_ms = 0.0;
    int v0_sor_iters = 0;
    double v0_res_inf = 0.0;
    double v4_mg_ms = 0.0;
    int v4_mg_cycles = 0;
    double v4_res_inf = 0.0;
    double speedup_vs_v0 = 0.0;
};

// Apples-to-apples benchmark: v0 scalar SOR vs v4 AVX2+Multigrid on MAC Pressure-Poisson
inline PressurePoissonBenchResult benchmark_pressure_poisson(
    int nx,
    int ny,
    double tol = 1e-12) {
    PressurePoissonBenchResult res{};
    res.nx = nx;
    res.ny = ny;
    const double dx = 1.0 / static_cast<double>(nx);
    const double dy = 1.0 / static_cast<double>(ny);
    const double gx = 1.0 / (dx * dx);
    const double gy = 1.0 / (dy * dy);

    // Zero-mean smooth + high-frequency compatible RHS
    const std::size_t n = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    std::vector<double> rhs(n, 0.0);
    double sum = 0.0;
    constexpr double pi = 3.14159265358979323846;
    for (int j = 0; j < ny; ++j) {
        const double y = (static_cast<double>(j) + 0.5) * dy;
        for (int i = 0; i < nx; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * dx;
            const double val = std::cos(pi * x) * std::cos(2.0 * pi * y) +
                               0.5 * std::cos(3.0 * pi * x) * std::cos(pi * y);
            rhs[static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                static_cast<std::size_t>(i)] = val;
            sum += val;
        }
    }
    const double mean = sum / static_cast<double>(n);
    for (double& v : rhs) v -= mean;

    // 1. v0 Scalar SOR
    std::vector<double> p0(n, 0.0);
    const double rho_j = 0.5 * (std::cos(pi / static_cast<double>(nx)) +
                                std::cos(pi / static_cast<double>(ny)));
    const double omega = std::min(1.93, 2.0 / (1.0 + std::sqrt(std::max(1e-12, 1.0 - rho_j * rho_j))));

    const auto t0 = std::chrono::steady_clock::now();
    int it0 = 0;
    double r0_inf = 1e30;
    const int max_sor = 20000;
    for (it0 = 1; it0 <= max_sor; ++it0) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                       static_cast<std::size_t>(i);
                double ap = 0.0;
                double nb = 0.0;
                if (i > 0) { ap += gx; nb += gx * p0[id - 1]; }
                if (i + 1 < nx) { ap += gx; nb += gx * p0[id + 1]; }
                if (j > 0) { ap += gy; nb += gy * p0[id - static_cast<std::size_t>(nx)]; }
                if (j + 1 < ny) { ap += gy; nb += gy * p0[id + static_cast<std::size_t>(nx)]; }
                const double gs = (rhs[id] + nb) / ap;
                p0[id] += omega * (gs - p0[id]);
            }
        }
        if ((it0 % 10) == 0 || it0 == max_sor) {
            double p0_mean = 0.0;
            for (double v : p0) p0_mean += v;
            p0_mean /= static_cast<double>(n);
            for (double& v : p0) v -= p0_mean;

            r0_inf = 0.0;
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                           static_cast<std::size_t>(i);
                    double ap = 0.0;
                    double nb = 0.0;
                    if (i > 0) { ap += gx; nb += gx * p0[id - 1]; }
                    if (i + 1 < nx) { ap += gx; nb += gx * p0[id + 1]; }
                    if (j > 0) { ap += gy; nb += gy * p0[id - static_cast<std::size_t>(nx)]; }
                    if (j + 1 < ny) { ap += gy; nb += gy * p0[id + static_cast<std::size_t>(nx)]; }
                    r0_inf = std::max(r0_inf, std::abs(rhs[id] - (ap * p0[id] - nb)));
                }
            }
            if (r0_inf < tol) break;
        }
    }
    const auto t1 = std::chrono::steady_clock::now();
    res.v0_sor_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.v0_sor_iters = it0;
    res.v0_res_inf = r0_inf;

    // 2. v4 AVX2+OpenMP Geometric Multigrid (include build + solve)
    const auto t2 = std::chrono::steady_clock::now();
    cfd_detail::MacPoissonMultigrid mg;
    mg.build(nx, ny, dx, dy);
    std::vector<double> p4(n, 0.0);
    const int cyc = mg.solve(rhs, p4, tol, 40, true, true);
    const auto t3 = std::chrono::steady_clock::now();

    double r4_inf = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t id = static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) +
                                   static_cast<std::size_t>(i);
            double ap = 0.0;
            double nb = 0.0;
            if (i > 0) { ap += gx; nb += gx * p4[id - 1]; }
            if (i + 1 < nx) { ap += gx; nb += gx * p4[id + 1]; }
            if (j > 0) { ap += gy; nb += gy * p4[id - static_cast<std::size_t>(nx)]; }
            if (j + 1 < ny) { ap += gy; nb += gy * p4[id + static_cast<std::size_t>(nx)]; }
            r4_inf = std::max(r4_inf, std::abs(rhs[id] - (ap * p4[id] - nb)));
        }
    }

    res.v4_mg_ms = std::chrono::duration<double, std::milli>(t3 - t2).count();
    res.v4_mg_cycles = cyc;
    res.v4_res_inf = r4_inf;
    res.speedup_vs_v0 = res.v0_sor_ms / std::max(res.v4_mg_ms, 1e-6);
    return res;
}

struct CfdSolveResult {
    int nx = 0;
    int ny = 0;
    double Re = 100.0;
    int time_steps = 0;
    double elapsed_ms = 0.0;
    double max_div_all_steps = 0.0;
    int total_mg_cycles = 0;

    std::vector<double> u;
    std::vector<double> v;
    std::vector<double> p;
    std::vector<double> u_centerline_y;
    std::vector<double> u_centerline_val;
    std::vector<double> v_centerline_x;
    std::vector<double> v_centerline_val;
    std::vector<double> speed_map; // nx*ny cell-centered |u|

    oracle::CfdVerificationResult oracle_check{};
};

// Solve 2D Incompressible Navier-Stokes Lid-Driven Cavity via Chorin Incremental Projection + Multigrid
inline CfdSolveResult solve_v4_cfd_lid_cavity(
    const oracle::LidCavityProblem& prob,
    double mom_tol = 5e-6,
    int max_steps = 12000) {
    const auto t0 = std::chrono::steady_clock::now();

    const int nx = prob.nx;
    const int ny = prob.ny;
    const double dx = prob.dx();
    const double dy = prob.dy();
    const double inv_dx = 1.0 / dx;
    const double inv_dy = 1.0 / dy;
    const double inv_dx2 = inv_dx * inv_dx;
    const double inv_dy2 = inv_dy * inv_dy;
    const double nu_visc = 1.0 / prob.Re;

    // Stable explicit time step: CFL & viscous diffusion limit
    const double h_min = std::min(dx, dy);
    const double dt_diff = 0.22 * prob.Re * h_min * h_min;
    const double dt_cfl = 0.45 * h_min / std::max(std::abs(prob.u_lid), 1.0);
    const double dt = std::min(dt_diff, dt_cfl);
    const double inv_dt = 1.0 / dt;

    const std::size_t nu = static_cast<std::size_t>(nx + 1) * static_cast<std::size_t>(ny);
    const std::size_t nv = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny + 1);
    const std::size_t np = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);

    std::vector<double> u(nu, 0.0), u_star(nu, 0.0);
    std::vector<double> v(nv, 0.0), v_star(nv, 0.0);
    std::vector<double> p(np, 0.0), dp(np, 0.0), rhs(np, 0.0);

    cfd_detail::MacPoissonMultigrid mg;
    mg.build(nx, ny, dx, dy);

    double max_div_all = 0.0;
    int total_cyc = 0;
    int step = 0;

    auto u_at = [&](int i, int j) -> double {
        if (j < 0) return 2.0 * prob.u_bottom - u[prob.u_idx(i, 0)];
        if (j >= ny) return 2.0 * prob.u_lid - u[prob.u_idx(i, ny - 1)];
        return u[prob.u_idx(i, j)];
    };
    auto v_at = [&](int i, int j) -> double {
        if (i < 0) return 2.0 * prob.v_left - v[prob.v_idx(0, j)];
        if (i >= nx) return 2.0 * prob.v_right - v[prob.v_idx(nx - 1, j)];
        return v[prob.v_idx(i, j)];
    };

    // Pressure-Poisson residual tolerance so ||div(u^{n+1})||_inf < 1e-12 at every step
    const double poisson_tol = 5e-13 * inv_dt;

    for (step = 1; step <= max_steps; ++step) {
        double max_ru = 0.0;
        double max_rv = 0.0;

        // 1. Tentative u* (incremental pressure projection)
        #pragma omp parallel for reduction(max:max_ru) schedule(static) if (ny >= 96)
        for (int j = 0; j < ny; ++j) {
            u_star[prob.u_idx(0, j)] = 0.0;
            u_star[prob.u_idx(nx, j)] = 0.0;
            for (int i = 1; i < nx; ++i) {
                const double u_c = u[prob.u_idx(i, j)];
                const double u_r = u[prob.u_idx(i + 1, j)];
                const double u_l = u[prob.u_idx(i - 1, j)];
                const double u_t = u_at(i, j + 1);
                const double u_b = u_at(i, j - 1);

                const double ue = 0.5 * (u_c + u_r);
                const double uw = 0.5 * (u_l + u_c);
                const double du2_dx = (ue * ue - uw * uw) * inv_dx;

                const double un = 0.5 * (u_c + u_t);
                const double us = 0.5 * (u_b + u_c);
                const double vn = 0.5 * (v[prob.v_idx(i - 1, j + 1)] + v[prob.v_idx(i, j + 1)]);
                const double vs = 0.5 * (v[prob.v_idx(i - 1, j)] + v[prob.v_idx(i, j)]);
                const double duv_dy = (un * vn - us * vs) * inv_dy;

                const double lap_u = (u_r - 2.0 * u_c + u_l) * inv_dx2 +
                                     (u_t - 2.0 * u_c + u_b) * inv_dy2;
                const double dp_dx = (p[prob.p_idx(i, j)] - p[prob.p_idx(i - 1, j)]) * inv_dx;

                const double ru = (du2_dx + duv_dy) + dp_dx - nu_visc * lap_u;
                max_ru = std::max(max_ru, std::abs(ru));
                u_star[prob.u_idx(i, j)] = u_c - dt * ru;
            }
        }

        // 2. Tentative v*
        #pragma omp parallel for reduction(max:max_rv) schedule(static) if (ny >= 96)
        for (int j = 1; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const double v_c = v[prob.v_idx(i, j)];
                const double v_t = v[prob.v_idx(i, j + 1)];
                const double v_b = v[prob.v_idx(i, j - 1)];
                const double v_r = v_at(i + 1, j);
                const double v_l = v_at(i - 1, j);

                const double vn = 0.5 * (v_c + v_t);
                const double vs = 0.5 * (v_b + v_c);
                const double dv2_dy = (vn * vn - vs * vs) * inv_dy;

                const double ve = 0.5 * (v_c + v_r);
                const double vw = 0.5 * (v_l + v_c);
                const double ue = 0.5 * (u[prob.u_idx(i + 1, j - 1)] + u[prob.u_idx(i + 1, j)]);
                const double uw = 0.5 * (u[prob.u_idx(i, j - 1)] + u[prob.u_idx(i, j)]);
                const double duv_dx = (ue * ve - uw * vw) * inv_dx;

                const double lap_v = (v_r - 2.0 * v_c + v_l) * inv_dx2 +
                                     (v_t - 2.0 * v_c + v_b) * inv_dy2;
                const double dp_dy = (p[prob.p_idx(i, j)] - p[prob.p_idx(i, j - 1)]) * inv_dy;

                const double rv = (duv_dx + dv2_dy) + dp_dy - nu_visc * lap_v;
                max_rv = std::max(max_rv, std::abs(rv));
                v_star[prob.v_idx(i, j)] = v_c - dt * rv;
            }
        }
        for (int i = 0; i < nx; ++i) {
            v_star[prob.v_idx(i, 0)] = 0.0;
            v_star[prob.v_idx(i, ny)] = 0.0;
        }

        // Check steady-state convergence BEFORE projection if already converged
        if (step > 50 && std::max(max_ru, max_rv) < mom_tol) {
            break;
        }

        // 3. Pressure-Poisson RHS: (-Lap_N) dp = -(1/dt) * div(u*, v*)
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const double div_star =
                    (u_star[prob.u_idx(i + 1, j)] - u_star[prob.u_idx(i, j)]) * inv_dx +
                    (v_star[prob.v_idx(i, j + 1)] - v_star[prob.v_idx(i, j)]) * inv_dy;
                rhs[prob.p_idx(i, j)] = -inv_dt * div_star;
            }
        }

        const int cyc = mg.solve(rhs, dp, poisson_tol, 35, true, false);
        total_cyc += cyc;

        // 4. Projection step: strictly divergence-free (u, v) and update pressure p
        for (int j = 0; j < ny; ++j) {
            u[prob.u_idx(0, j)] = 0.0;
            u[prob.u_idx(nx, j)] = 0.0;
            for (int i = 1; i < nx; ++i) {
                u[prob.u_idx(i, j)] =
                    u_star[prob.u_idx(i, j)] -
                    dt * (dp[prob.p_idx(i, j)] - dp[prob.p_idx(i - 1, j)]) * inv_dx;
            }
        }
        for (int j = 1; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                v[prob.v_idx(i, j)] =
                    v_star[prob.v_idx(i, j)] -
                    dt * (dp[prob.p_idx(i, j)] - dp[prob.p_idx(i, j - 1)]) * inv_dy;
            }
        }
        for (int i = 0; i < nx; ++i) {
            v[prob.v_idx(i, 0)] = 0.0;
            v[prob.v_idx(i, ny)] = 0.0;
        }
        double p_sum = 0.0;
        for (std::size_t idx = 0; idx < np; ++idx) {
            p[idx] += dp[idx];
            p_sum += p[idx];
        }
        const double p_mean = p_sum / static_cast<double>(np);
        for (double& pv : p) pv -= p_mean;

        // Verify exact discrete incompressibility at every step
        double step_div = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const double d =
                    (u[prob.u_idx(i + 1, j)] - u[prob.u_idx(i, j)]) * inv_dx +
                    (v[prob.v_idx(i, j + 1)] - v[prob.v_idx(i, j)]) * inv_dy;
                step_div = std::max(step_div, std::abs(d));
            }
        }
        max_div_all = std::max(max_div_all, step_div);
    }

    const auto t1 = std::chrono::steady_clock::now();

    CfdSolveResult out{};
    out.nx = nx;
    out.ny = ny;
    out.Re = prob.Re;
    out.time_steps = step;
    out.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    out.max_div_all_steps = max_div_all;
    out.total_mg_cycles = total_cyc;

    // Extract centerline velocity profiles & speed magnitude map
    const int i_mid = nx / 2;
    out.u_centerline_y.reserve(static_cast<std::size_t>(ny));
    out.u_centerline_val.reserve(static_cast<std::size_t>(ny));
    for (int j = 0; j < ny; ++j) {
        out.u_centerline_y.push_back((static_cast<double>(j) + 0.5) * dy);
        const double um = (nx % 2 == 0)
            ? u[prob.u_idx(i_mid, j)]
            : 0.5 * (u[prob.u_idx(i_mid, j)] + u[prob.u_idx(i_mid + 1, j)]);
        out.u_centerline_val.push_back(um);
    }

    const int j_mid = ny / 2;
    out.v_centerline_x.reserve(static_cast<std::size_t>(nx));
    out.v_centerline_val.reserve(static_cast<std::size_t>(nx));
    for (int i = 0; i < nx; ++i) {
        out.v_centerline_x.push_back((static_cast<double>(i) + 0.5) * dx);
        const double vm = (ny % 2 == 0)
            ? v[prob.v_idx(i, j_mid)]
            : 0.5 * (v[prob.v_idx(i, j_mid)] + v[prob.v_idx(i, j_mid + 1)]);
        out.v_centerline_val.push_back(vm);
    }

    out.speed_map.resize(np, 0.0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double uc = 0.5 * (u[prob.u_idx(i, j)] + u[prob.u_idx(i + 1, j)]);
            const double vc = 0.5 * (v[prob.v_idx(i, j)] + v[prob.v_idx(i, j + 1)]);
            out.speed_map[prob.p_idx(i, j)] = std::sqrt(uc * uc + vc * vc);
        }
    }

    out.oracle_check = oracle::verify_cfd_navier_stokes(prob, u, v, p, 1e-11, std::max(mom_tol * 2.0, 1e-5), 1e-12);
    out.u = std::move(u);
    out.v = std::move(v);
    out.p = std::move(p);
    return out;
}

} // namespace northstar::solvers
