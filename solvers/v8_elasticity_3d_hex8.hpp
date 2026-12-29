#pragma once

#include "../oracle/cae_v3_oracle.hpp"

#include <algorithm>
#include <array>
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

struct Hex8SolveStats {
    double elapsed_ms = 0.0;
    int iterations = 0;
    double residual_inf = 0.0;
};

namespace detail_hex8 {

inline void apply_hex8_matvec_scalar(
    const oracle::Hex8ElasticityProblem& prob,
    const std::array<std::array<double, 24>, 24>& Ke,
    const std::vector<double>& x,
    std::vector<double>& y) {
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());
    y.assign(ndof, 0.0);

    for (int ez = 0; ez < prob.nelz; ++ez) {
        for (int ey = 0; ey < prob.nely; ++ey) {
            for (int ex = 0; ex < prob.nelx; ++ex) {
                const auto dofs = prob.elem_dofs(ex, ey, ez);
                std::array<double, 24> xe{};
                for (int a = 0; a < 24; ++a) {
                    xe[a] = x[static_cast<std::size_t>(dofs[a])];
                }
                for (int a = 0; a < 24; ++a) {
                    double s = 0.0;
                    for (int b = 0; b < 24; ++b) {
                        s += Ke[a][b] * xe[b];
                    }
                    y[static_cast<std::size_t>(dofs[a])] += s;
                }
            }
        }
    }

    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] != 0) y[d] = 0.0;
    }
}

struct Block3x3 {
    double m[9];
};

inline Block3x3 invert_3x3(const Block3x3& a) noexcept {
    const double a00 = a.m[0], a01 = a.m[1], a02 = a.m[2];
    const double a10 = a.m[3], a11 = a.m[4], a12 = a.m[5];
    const double a20 = a.m[6], a21 = a.m[7], a22 = a.m[8];

    const double c00 = a11 * a22 - a12 * a21;
    const double c01 = -(a10 * a22 - a12 * a20);
    const double c02 = a10 * a21 - a11 * a20;
    const double c10 = -(a01 * a22 - a02 * a21);
    const double c11 = a00 * a22 - a02 * a20;
    const double c12 = -(a00 * a21 - a01 * a20);
    const double c20 = a01 * a12 - a02 * a11;
    const double c21 = -(a00 * a12 - a02 * a10);
    const double c22 = a00 * a11 - a01 * a10;

    const double det = a00 * c00 + a01 * c01 + a02 * c02;
    const double inv_det = (std::abs(det) > 1e-30) ? (1.0 / det) : 0.0;
    Block3x3 inv{};
    inv.m[0] = c00 * inv_det;
    inv.m[1] = c10 * inv_det;
    inv.m[2] = c20 * inv_det;
    inv.m[3] = c01 * inv_det;
    inv.m[4] = c11 * inv_det;
    inv.m[5] = c21 * inv_det;
    inv.m[6] = c02 * inv_det;
    inv.m[7] = c12 * inv_det;
    inv.m[8] = c22 * inv_det;
    return inv;
}

// Matrix-Free 27-Point Node-Centric Stencil derived directly from 24x24 Hex8 Ke.
// Only 27 boundary/interior node classes exist on any uniform brick mesh (52 KB total),
// algebraically identical to element-by-element K_3D * u with zero global matrix assembly.
struct Hex8NodeStencil {
    // class_id in [0, 26]: (cz * 3 + cy) * 3 + cx, where c = 0 (min), 1 (interior), 2 (max)
    // off_id in [0, 26]: ((dz + 1) * 3 + (dy + 1)) * 3 + (dx + 1)
    std::array<std::array<Block3x3, 27>, 27> A{};
    std::array<Block3x3, 27> invD{};
    // Compact active neighbor list per node class (dx, dy, dz, off_id)
    std::array<int, 27> n_nb{};
    std::array<std::array<int, 27>, 27> nb_dx{};
    std::array<std::array<int, 27>, 27> nb_dy{};
    std::array<std::array<int, 27>, 27> nb_dz{};
    std::array<std::array<int, 27>, 27> nb_off{};
};

inline int local_node_from_bits(int bx, int by, int bz) noexcept {
    // Matches Hex8ElasticityProblem::elem_dofs local ordering
    static constexpr int lut[2][2][2] = {
        {{0, 4}, {3, 7}},
        {{1, 5}, {2, 6}},
    };
    return lut[bx][by][bz];
}

inline Hex8NodeStencil build_node_stencil(const std::array<std::array<double, 24>, 24>& Ke) noexcept {
    Hex8NodeStencil st{};
    for (int cz = 0; cz < 3; ++cz) {
        for (int cy = 0; cy < 3; ++cy) {
            for (int cx = 0; cx < 3; ++cx) {
                const int cid = (cz * 3 + cy) * 3 + cx;
                for (int off = 0; off < 27; ++off) {
                    st.A[static_cast<std::size_t>(cid)][static_cast<std::size_t>(off)] =
                        Block3x3{{0, 0, 0, 0, 0, 0, 0, 0, 0}};
                }
                // Incident element offsets (ox, oy, oz) in {-1, 0}
                const int ox_lo = (cx == 0) ? 0 : -1;
                const int ox_hi = (cx == 2) ? -1 : 0;
                const int oy_lo = (cy == 0) ? 0 : -1;
                const int oy_hi = (cy == 2) ? -1 : 0;
                const int oz_lo = (cz == 0) ? 0 : -1;
                const int oz_hi = (cz == 2) ? -1 : 0;

                for (int oz = oz_lo; oz <= oz_hi; ++oz) {
                    for (int oy = oy_lo; oy <= oy_hi; ++oy) {
                        for (int ox = ox_lo; ox <= ox_hi; ++ox) {
                            // Local corner of self node inside element (ox, oy, oz)
                            const int sx = -ox;
                            const int sy = -oy;
                            const int sz = -oz;
                            const int a_self = local_node_from_bits(sx, sy, sz);
                            for (int bz = 0; bz < 2; ++bz) {
                                for (int by = 0; by < 2; ++by) {
                                    for (int bx = 0; bx < 2; ++bx) {
                                        const int a_nb = local_node_from_bits(bx, by, bz);
                                        const int dx = ox + bx;
                                        const int dy = oy + by;
                                        const int dz = oz + bz;
                                        const int off = ((dz + 1) * 3 + (dy + 1)) * 3 + (dx + 1);
                                        auto& blk = st.A[static_cast<std::size_t>(cid)]
                                                        [static_cast<std::size_t>(off)];
                                        for (int r = 0; r < 3; ++r) {
                                            for (int c = 0; c < 3; ++c) {
                                                blk.m[3 * r + c] += Ke[3 * a_self + r][3 * a_nb + c];
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                // Diagonal block is off = 13 (dx=0, dy=0, dz=0)
                st.invD[static_cast<std::size_t>(cid)] =
                    invert_3x3(st.A[static_cast<std::size_t>(cid)][13]);

                int cnt = 0;
                for (int dz = -1; dz <= 1; ++dz) {
                    if ((cz == 0 && dz < 0) || (cz == 2 && dz > 0)) continue;
                    for (int dy = -1; dy <= 1; ++dy) {
                        if ((cy == 0 && dy < 0) || (cy == 2 && dy > 0)) continue;
                        for (int dx = -1; dx <= 1; ++dx) {
                            if ((cx == 0 && dx < 0) || (cx == 2 && dx > 0)) continue;
                            const int off = ((dz + 1) * 3 + (dy + 1)) * 3 + (dx + 1);
                            st.nb_dx[static_cast<std::size_t>(cid)][static_cast<std::size_t>(cnt)] = dx;
                            st.nb_dy[static_cast<std::size_t>(cid)][static_cast<std::size_t>(cnt)] = dy;
                            st.nb_dz[static_cast<std::size_t>(cid)][static_cast<std::size_t>(cnt)] = dz;
                            st.nb_off[static_cast<std::size_t>(cid)][static_cast<std::size_t>(cnt)] = off;
                            ++cnt;
                        }
                    }
                }
                st.n_nb[static_cast<std::size_t>(cid)] = cnt;
            }
        }
    }
    return st;
}

inline void apply_hex8_stencil_matvec_avx2(
    const oracle::Hex8ElasticityProblem& prob,
    const Hex8NodeStencil& st,
    const std::vector<double>& x,
    std::vector<double>& y) {
    const int nnx = prob.nnx();
    const int nny = prob.nny();
    const int nnz = prob.nnz();
    const int stride_y = nnx;
    const int stride_z = nnx * nny;
    const double* xp = x.data();
    double* yp = y.data();
    const std::uint8_t* fix = prob.fixed_dof.data();

#if defined(_OPENMP)
#pragma omp parallel for collapse(2) schedule(static) if (prob.nnode() >= 8192)
#endif
    for (int iz = 0; iz < nnz; ++iz) {
        for (int iy = 0; iy < nny; ++iy) {
            const int cz = (iz == 0) ? 0 : ((iz == nnz - 1) ? 2 : 1);
            const int cy = (iy == 0) ? 0 : ((iy == nny - 1) ? 2 : 1);
            for (int ix = 0; ix < nnx; ++ix) {
                const int nid = (iz * nny + iy) * nnx + ix;
                const int d0 = 3 * nid;
                if (fix[d0] && fix[d0 + 1] && fix[d0 + 2]) {
                    yp[d0] = 0.0;
                    yp[d0 + 1] = 0.0;
                    yp[d0 + 2] = 0.0;
                    continue;
                }
                const int cx = (ix == 0) ? 0 : ((ix == nnx - 1) ? 2 : 1);
                const int cid = (cz * 3 + cy) * 3 + cx;
                const int nnb = st.n_nb[static_cast<std::size_t>(cid)];
                const auto& A_cls = st.A[static_cast<std::size_t>(cid)];
                const auto& dxs = st.nb_dx[static_cast<std::size_t>(cid)];
                const auto& dys = st.nb_dy[static_cast<std::size_t>(cid)];
                const auto& dzs = st.nb_dz[static_cast<std::size_t>(cid)];
                const auto& offs = st.nb_off[static_cast<std::size_t>(cid)];

                double s0 = 0.0, s1 = 0.0, s2 = 0.0;
                for (int k = 0; k < nnb; ++k) {
                    const int nb_id = nid + dzs[static_cast<std::size_t>(k)] * stride_z +
                                      dys[static_cast<std::size_t>(k)] * stride_y +
                                      dxs[static_cast<std::size_t>(k)];
                    const int nd = 3 * nb_id;
                    const double x0 = xp[nd];
                    const double x1 = xp[nd + 1];
                    const double x2 = xp[nd + 2];
                    const double* m = A_cls[static_cast<std::size_t>(offs[static_cast<std::size_t>(k)])].m;
                    s0 += m[0] * x0 + m[1] * x1 + m[2] * x2;
                    s1 += m[3] * x0 + m[4] * x1 + m[5] * x2;
                    s2 += m[6] * x0 + m[7] * x1 + m[8] * x2;
                }
                yp[d0] = fix[d0] ? 0.0 : s0;
                yp[d0 + 1] = fix[d0 + 1] ? 0.0 : s1;
                yp[d0 + 2] = fix[d0 + 2] ? 0.0 : s2;
            }
        }
    }
}

// Symmetric 3x3 Block-GS sweeps (fwd_only=true for pre-smooth, false for post-smooth)
inline void smooth_hex8_block_gs(
    const oracle::Hex8ElasticityProblem& prob,
    const Hex8NodeStencil& st,
    const std::vector<double>& rhs,
    std::vector<double>& u,
    bool forward,
    int sweeps = 1,
    bool zero_init = false) {
    const int nnx = prob.nnx();
    const int nny = prob.nny();
    const int nnz = prob.nnz();
    const int stride_y = nnx;
    const int stride_z = nnx * nny;
    const double* rp = rhs.data();
    double* up = u.data();
    const std::uint8_t* fix = prob.fixed_dof.data();

    for (int sw = 0; sw < sweeps; ++sw) {
        const bool lower_only = (zero_init && forward && sw == 0);
        const int z_start = forward ? 0 : (nnz - 1);
        const int z_end = forward ? nnz : -1;
        const int z_step = forward ? 1 : -1;
        const int y_start = forward ? 0 : (nny - 1);
        const int y_end = forward ? nny : -1;
        const int y_step = forward ? 1 : -1;
        const int x_start = forward ? 0 : (nnx - 1);
        const int x_end = forward ? nnx : -1;
        const int x_step = forward ? 1 : -1;

        for (int iz = z_start; iz != z_end; iz += z_step) {
            const int cz = (iz == 0) ? 0 : ((iz == nnz - 1) ? 2 : 1);
            for (int iy = y_start; iy != y_end; iy += y_step) {
                const int cy = (iy == 0) ? 0 : ((iy == nny - 1) ? 2 : 1);
                for (int ix = x_start; ix != x_end; ix += x_step) {
                    const int nid = (iz * nny + iy) * nnx + ix;
                    const int d0 = 3 * nid;
                    if (fix[d0] && fix[d0 + 1] && fix[d0 + 2]) continue;

                    const int cx = (ix == 0) ? 0 : ((ix == nnx - 1) ? 2 : 1);
                    const int cid = (cz * 3 + cy) * 3 + cx;
                    const int nnb = st.n_nb[static_cast<std::size_t>(cid)];
                    const auto& A_cls = st.A[static_cast<std::size_t>(cid)];
                    const auto& dxs = st.nb_dx[static_cast<std::size_t>(cid)];
                    const auto& dys = st.nb_dy[static_cast<std::size_t>(cid)];
                    const auto& dzs = st.nb_dz[static_cast<std::size_t>(cid)];
                    const auto& offs = st.nb_off[static_cast<std::size_t>(cid)];

                    double b0 = rp[d0], b1 = rp[d0 + 1], b2 = rp[d0 + 2];
                    for (int k = 0; k < nnb; ++k) {
                        const int off = offs[static_cast<std::size_t>(k)];
                        if (lower_only && off >= 13) break;
                        if (off == 13) continue;
                        const int nd = 3 * (nid + dzs[static_cast<std::size_t>(k)] * stride_z +
                                            dys[static_cast<std::size_t>(k)] * stride_y +
                                            dxs[static_cast<std::size_t>(k)]);
                        const double u0 = up[nd], u1 = up[nd + 1], u2 = up[nd + 2];
                        const double* m = A_cls[static_cast<std::size_t>(off)].m;
                        b0 -= m[0] * u0 + m[1] * u1 + m[2] * u2;
                        b1 -= m[3] * u0 + m[4] * u1 + m[5] * u2;
                        b2 -= m[6] * u0 + m[7] * u1 + m[8] * u2;
                    }
                    const double* id = st.invD[static_cast<std::size_t>(cid)].m;
                    up[d0] = fix[d0] ? 0.0 : (id[0] * b0 + id[1] * b1 + id[2] * b2);
                    up[d0 + 1] = fix[d0 + 1] ? 0.0 : (id[3] * b0 + id[4] * b1 + id[5] * b2);
                    up[d0 + 2] = fix[d0 + 2] ? 0.0 : (id[6] * b0 + id[7] * b1 + id[8] * b2);
                }
            }
        }
    }
}

struct Hex8MgLevel {
    oracle::Hex8ElasticityProblem prob{};
    Hex8NodeStencil st{};
    std::vector<double> u;
    std::vector<double> rhs;
    std::vector<double> res;
};

inline std::vector<Hex8MgLevel> build_hex8_mg_hierarchy(
    const oracle::Hex8ElasticityProblem& fine_prob) {
    std::vector<Hex8MgLevel> levels;
    oracle::Hex8ElasticityProblem cur = fine_prob;
    while (true) {
        Hex8MgLevel lv{};
        lv.prob = cur;
        const auto Ke = oracle::hex8_elem_stiffness(cur.hx(), cur.hy(), cur.hz(), cur.E, cur.nu);
        lv.st = build_node_stencil(Ke);
        const std::size_t ndof = static_cast<std::size_t>(cur.ndof());
        lv.u.assign(ndof, 0.0);
        lv.rhs.assign(ndof, 0.0);
        lv.res.assign(ndof, 0.0);
        levels.push_back(std::move(lv));

        if ((cur.nelx % 2 != 0) || (cur.nely % 2 != 0) || (cur.nelz % 2 != 0) ||
            cur.nelx < 4 || cur.nely < 2 || cur.nelz < 2) {
            break;
        }
        oracle::Hex8ElasticityProblem coarse{};
        coarse.nelx = cur.nelx / 2;
        coarse.nely = cur.nely / 2;
        coarse.nelz = cur.nelz / 2;
        coarse.Lx = cur.Lx;
        coarse.Ly = cur.Ly;
        coarse.Lz = cur.Lz;
        coarse.E = cur.E;
        coarse.nu = cur.nu;
        const std::size_t cndof = static_cast<std::size_t>(coarse.ndof());
        coarse.fixed_dof.assign(cndof, 0);
        coarse.f.assign(cndof, 0.0);
        // Inherit fixed DOFs from fine grid at coincident coarse nodes
        for (int iz = 0; iz < coarse.nnz(); ++iz) {
            for (int iy = 0; iy < coarse.nny(); ++iy) {
                for (int ix = 0; ix < coarse.nnx(); ++ix) {
                    const int cnid = coarse.node_id(ix, iy, iz);
                    const int fnid = cur.node_id(2 * ix, 2 * iy, 2 * iz);
                    for (int c = 0; c < 3; ++c) {
                        coarse.fixed_dof[static_cast<std::size_t>(3 * cnid + c)] =
                            cur.fixed_dof[static_cast<std::size_t>(3 * fnid + c)];
                    }
                }
            }
        }
        cur = std::move(coarse);
    }
    return levels;
}

// Exact Galerkin adjoint restriction R = P^T (no scaling factor: P^T K_f P == K_c exactly in 3D!)
inline void restrict_hex8_pt(const Hex8MgLevel& fine, Hex8MgLevel& coarse) {
    const int fnx = fine.prob.nnx();
    const int fny = fine.prob.nny();
    const int fnz = fine.prob.nnz();
    const int cnx = coarse.prob.nnx();
    const int cny = coarse.prob.nny();
    const int cnz = coarse.prob.nnz();

    coarse.rhs.assign(coarse.rhs.size(), 0.0);
    const double* rf = fine.res.data();
    double* rc = coarse.rhs.data();
    const std::uint8_t* cfix = coarse.prob.fixed_dof.data();

    for (int iz = 0; iz < cnz; ++iz) {
        const int fz = 2 * iz;
        for (int iy = 0; iy < cny; ++iy) {
            const int fy = 2 * iy;
            for (int ix = 0; ix < cnx; ++ix) {
                const int fx = 2 * ix;
                const int cnid = coarse.prob.node_id(ix, iy, iz);
                const int cd0 = 3 * cnid;
                if (cfix[cd0] && cfix[cd0 + 1] && cfix[cd0 + 2]) continue;

                double s0 = 0.0, s1 = 0.0, s2 = 0.0;
                for (int dz = -1; dz <= 1; ++dz) {
                    const int kz = fz + dz;
                    if (kz < 0 || kz >= fnz) continue;
                    const double wz = (dz == 0) ? 1.0 : 0.5;
                    for (int dy = -1; dy <= 1; ++dy) {
                        const int ky = fy + dy;
                        if (ky < 0 || ky >= fny) continue;
                        const double wy = wz * ((dy == 0) ? 1.0 : 0.5);
                        for (int dx = -1; dx <= 1; ++dx) {
                            const int kx = fx + dx;
                            if (kx < 0 || kx >= fnx) continue;
                            const double w = wy * ((dx == 0) ? 1.0 : 0.5);
                            const int fd0 = 3 * ((kz * fny + ky) * fnx + kx);
                            s0 += w * rf[fd0];
                            s1 += w * rf[fd0 + 1];
                            s2 += w * rf[fd0 + 2];
                        }
                    }
                }
                rc[cd0] = cfix[cd0] ? 0.0 : s0;
                rc[cd0 + 1] = cfix[cd0 + 1] ? 0.0 : s1;
                rc[cd0 + 2] = cfix[cd0 + 2] ? 0.0 : s2;
            }
        }
    }
}

// Trilinear prolongation u_f += P * u_c
inline void prolong_add_hex8(const Hex8MgLevel& coarse, Hex8MgLevel& fine) {
    const int fnx = fine.prob.nnx();
    const int fny = fine.prob.nny();
    const int fnz = fine.prob.nnz();
    const int cnx = coarse.prob.nnx();
    const int cny = coarse.prob.nny();
    const double* uc = coarse.u.data();
    double* uf = fine.u.data();
    const std::uint8_t* ffix = fine.prob.fixed_dof.data();

    for (int fz = 0; fz < fnz; ++fz) {
        const int cz0 = fz / 2;
        const int cz1 = std::min(cz0 + (fz & 1), coarse.prob.nnz() - 1);
        const double tz = (fz & 1) ? 0.5 : 0.0;
        for (int fy = 0; fy < fny; ++fy) {
            const int cy0 = fy / 2;
            const int cy1 = std::min(cy0 + (fy & 1), cny - 1);
            const double ty = (fy & 1) ? 0.5 : 0.0;
            for (int fx = 0; fx < fnx; ++fx) {
                const int fd0 = 3 * ((fz * fny + fy) * fnx + fx);
                if (ffix[fd0] && ffix[fd0 + 1] && ffix[fd0 + 2]) continue;

                const int cx0 = fx / 2;
                const int cx1 = std::min(cx0 + (fx & 1), cnx - 1);
                const double tx = (fx & 1) ? 0.5 : 0.0;

                const int c000 = 3 * ((cz0 * cny + cy0) * cnx + cx0);
                const int c100 = 3 * ((cz0 * cny + cy0) * cnx + cx1);
                const int c010 = 3 * ((cz0 * cny + cy1) * cnx + cx0);
                const int c110 = 3 * ((cz0 * cny + cy1) * cnx + cx1);
                const int c001 = 3 * ((cz1 * cny + cy0) * cnx + cx0);
                const int c101 = 3 * ((cz1 * cny + cy0) * cnx + cx1);
                const int c011 = 3 * ((cz1 * cny + cy1) * cnx + cx0);
                const int c111 = 3 * ((cz1 * cny + cy1) * cnx + cx1);

                const double w000 = (1.0 - tx) * (1.0 - ty) * (1.0 - tz);
                const double w100 = tx * (1.0 - ty) * (1.0 - tz);
                const double w010 = (1.0 - tx) * ty * (1.0 - tz);
                const double w110 = tx * ty * (1.0 - tz);
                const double w001 = (1.0 - tx) * (1.0 - ty) * tz;
                const double w101 = tx * (1.0 - ty) * tz;
                const double w011 = (1.0 - tx) * ty * tz;
                const double w111 = tx * ty * tz;

                for (int comp = 0; comp < 3; ++comp) {
                    if (ffix[fd0 + comp]) continue;
                    uf[fd0 + comp] +=
                        w000 * uc[c000 + comp] + w100 * uc[c100 + comp] +
                        w010 * uc[c010 + comp] + w110 * uc[c110 + comp] +
                        w001 * uc[c001 + comp] + w101 * uc[c101 + comp] +
                        w011 * uc[c011 + comp] + w111 * uc[c111 + comp];
                }
            }
        }
    }
}

inline void vcycle_hex8_sym(std::vector<Hex8MgLevel>& levels, std::size_t lv_idx) {
    auto& lv = levels[lv_idx];
    if (lv_idx + 1 == levels.size()) {
        // Coarse-grid symmetric solve
        smooth_hex8_block_gs(lv.prob, lv.st, lv.rhs, lv.u, true, 6, true);
        smooth_hex8_block_gs(lv.prob, lv.st, lv.rhs, lv.u, false, 6, false);
        return;
    }
    // Pre-smooth (forward 3x3 Block-GS from zero initial guess)
    smooth_hex8_block_gs(lv.prob, lv.st, lv.rhs, lv.u, true, 1, true);

    // Residual r = rhs - K * u
    apply_hex8_stencil_matvec_avx2(lv.prob, lv.st, lv.u, lv.res);
    const std::size_t ndof = lv.u.size();
    for (std::size_t d = 0; d < ndof; ++d) {
        lv.res[d] = (lv.prob.fixed_dof[d] != 0) ? 0.0 : (lv.rhs[d] - lv.res[d]);
    }

    auto& coarse = levels[lv_idx + 1];
    restrict_hex8_pt(lv, coarse);
    std::fill(coarse.u.begin(), coarse.u.end(), 0.0);
    vcycle_hex8_sym(levels, lv_idx + 1);
    prolong_add_hex8(coarse, lv);

    // Post-smooth (backward 3x3 Block-GS for exact SPD symmetry)
    smooth_hex8_block_gs(lv.prob, lv.st, lv.rhs, lv.u, false, 1);
}

inline double dot_avx2(const std::vector<double>& a, const std::vector<double>& b) {
    const std::size_t n = a.size();
    const double* pa = a.data();
    const double* pb = b.data();
    std::size_t i = 0;
    double sum = 0.0;
#if defined(__AVX2__)
    __m256d vsum = _mm256_setzero_pd();
    for (; i + 4 <= n; i += 4) {
        vsum = _mm256_fmadd_pd(_mm256_loadu_pd(pa + i), _mm256_loadu_pd(pb + i), vsum);
    }
    alignas(32) double tmp[4];
    _mm256_store_pd(tmp, vsum);
    sum += (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#endif
    for (; i < n; ++i) sum += pa[i] * pb[i];
    return sum;
}

inline double dot_vec(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    const std::size_t n = a.size();
    for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

} // namespace detail_hex8

// Baseline v0: Scalar Element-by-Element Conjugate Gradient (single-threaded)
inline Hex8SolveStats solve_v0_hex8_scalar_cg(
    const oracle::Hex8ElasticityProblem& prob,
    std::vector<double>& u,
    double tol = 2e-11,
    int max_iters = 5000) {
    const auto t0 = std::chrono::steady_clock::now();
    const auto Ke = oracle::hex8_elem_stiffness(prob.hx(), prob.hy(), prob.hz(), prob.E, prob.nu);
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());

    u.assign(ndof, 0.0);
    std::vector<double> r = prob.f;
    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] != 0) r[d] = 0.0;
    }
    std::vector<double> p = r;
    std::vector<double> Ap(ndof, 0.0);

    double rr = detail_hex8::dot_vec(r, r);
    double res_inf = 0.0;
    for (double v : r) res_inf = std::max(res_inf, std::abs(v));

    int iter = 0;
    for (iter = 1; iter <= max_iters && res_inf >= tol; ++iter) {
        detail_hex8::apply_hex8_matvec_scalar(prob, Ke, p, Ap);
        const double pAp = detail_hex8::dot_vec(p, Ap);
        if (pAp <= 1e-300) break;
        const double alpha = rr / pAp;

        double rr_new = 0.0;
        res_inf = 0.0;
        for (std::size_t d = 0; d < ndof; ++d) {
            u[d] += alpha * p[d];
            r[d] -= alpha * Ap[d];
            rr_new += r[d] * r[d];
            res_inf = std::max(res_inf, std::abs(r[d]));
        }
        if (res_inf < tol) {
            detail_hex8::apply_hex8_matvec_scalar(prob, Ke, u, Ap);
            double true_res = 0.0;
            rr_new = 0.0;
            for (std::size_t d = 0; d < ndof; ++d) {
                r[d] = (prob.fixed_dof[d] != 0) ? 0.0 : (prob.f[d] - Ap[d]);
                rr_new += r[d] * r[d];
                true_res = std::max(true_res, std::abs(r[d]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            p = r;
            rr = rr_new;
            continue;
        }
        const double beta = rr_new / std::max(rr, 1e-300);
        for (std::size_t d = 0; d < ndof; ++d) {
            p[d] = r[d] + beta * p[d];
        }
        rr = rr_new;
    }

    const auto t1 = std::chrono::steady_clock::now();
    Hex8SolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

// Evolved v8: AVX2+FMA+OpenMP Matrix-Free 27-Point Stencil + 3D Geometric Multigrid PCG
inline Hex8SolveStats solve_v8_hex8_avx2_pcg(
    const oracle::Hex8ElasticityProblem& prob,
    std::vector<double>& u,
    double tol = 2e-11,
    int max_iters = 500) {
    const auto t0 = std::chrono::steady_clock::now();
    auto levels = detail_hex8::build_hex8_mg_hierarchy(prob);
    const auto& st = levels[0].st;
    const std::size_t ndof = static_cast<std::size_t>(prob.ndof());

    auto apply_mg_precond = [&](const std::vector<double>& rv, std::vector<double>& zv) {
        levels[0].rhs = rv;
        std::fill(levels[0].u.begin(), levels[0].u.end(), 0.0);
        detail_hex8::vcycle_hex8_sym(levels, 0);
        zv = levels[0].u;
    };

    u.assign(ndof, 0.0);
    std::vector<double> r = prob.f;
    for (std::size_t d = 0; d < ndof; ++d) {
        if (prob.fixed_dof[d] != 0) r[d] = 0.0;
    }

    std::vector<double> z(ndof, 0.0);
    apply_mg_precond(r, z);
    std::vector<double> p = z;
    std::vector<double> Ap(ndof, 0.0);

    double rz = detail_hex8::dot_avx2(r, z);
    double res_inf = 0.0;
    for (double v : r) res_inf = std::max(res_inf, std::abs(v));

    int iter = 0;
    for (iter = 1; iter <= max_iters && res_inf >= tol; ++iter) {
        detail_hex8::apply_hex8_stencil_matvec_avx2(prob, st, p, Ap);
        const double pAp = detail_hex8::dot_avx2(p, Ap);
        if (pAp <= 1e-300) break;
        const double alpha = rz / pAp;

        res_inf = 0.0;
        double* up = u.data();
        double* rp = r.data();
        const double* pp = p.data();
        const double* App = Ap.data();
        for (std::size_t d = 0; d < ndof; ++d) {
            up[d] += alpha * pp[d];
            rp[d] -= alpha * App[d];
            res_inf = std::max(res_inf, std::abs(rp[d]));
        }

        if (res_inf < tol) {
            detail_hex8::apply_hex8_stencil_matvec_avx2(prob, st, u, Ap);
            double true_res = 0.0;
            for (std::size_t d = 0; d < ndof; ++d) {
                rp[d] = (prob.fixed_dof[d] != 0) ? 0.0 : (prob.f[d] - App[d]);
                true_res = std::max(true_res, std::abs(rp[d]));
            }
            res_inf = true_res;
            if (res_inf < tol) break;
            apply_mg_precond(r, z);
            p = z;
            rz = detail_hex8::dot_avx2(r, z);
            continue;
        }

        apply_mg_precond(r, z);
        const double rz_new = detail_hex8::dot_avx2(r, z);
        const double beta = rz_new / std::max(rz, 1e-300);
        const double* zp = z.data();
        double* pm = p.data();
        for (std::size_t d = 0; d < ndof; ++d) {
            pm[d] = zp[d] + beta * pm[d];
        }
        rz = rz_new;
    }

    const auto t1 = std::chrono::steady_clock::now();
    Hex8SolveStats stats{};
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats.iterations = iter;
    stats.residual_inf = res_inf;
    return stats;
}

} // namespace northstar::solvers
