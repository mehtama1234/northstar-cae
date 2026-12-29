#pragma once

#include "../oracle/cae_v4_oracle.hpp"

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

struct SodSolveStats {
    double elapsed_ms = 0.0;
    int steps = 0;
    double final_time = 0.0;
};

namespace detail_euler {

inline void hllc_flux_scalar(
    double rL, double uL, double pL, double EL,
    double rR, double uR, double pR, double ER,
    double gamma,
    double& f_rho, double& f_rhou, double& f_E) noexcept {
    const double aL = std::sqrt(gamma * pL / rL);
    const double aR = std::sqrt(gamma * pR / rR);

    const double srL = std::sqrt(rL);
    const double srR = std::sqrt(rR);
    const double inv_sr = 1.0 / (srL + srR);
    const double u_roe = (srL * uL + srR * uR) * inv_sr;
    const double HL = (EL + pL) / rL;
    const double HR = (ER + pR) / rR;
    const double H_roe = (srL * HL + srR * HR) * inv_sr;
    const double a_roe_sq = std::max((gamma - 1.0) * (H_roe - 0.5 * u_roe * u_roe), 1e-14);
    const double a_roe = std::sqrt(a_roe_sq);

    const double SL = std::min(uL - aL, u_roe - a_roe);
    const double SR = std::max(uR + aR, u_roe + a_roe);

    if (0.0 <= SL) {
        f_rho = rL * uL;
        f_rhou = rL * uL * uL + pL;
        f_E = uL * (EL + pL);
        return;
    }
    if (0.0 >= SR) {
        f_rho = rR * uR;
        f_rhou = rR * uR * uR + pR;
        f_E = uR * (ER + pR);
        return;
    }

    const double num = pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR);
    const double den = rL * (SL - uL) - rR * (SR - uR);
    const double S_star = num / den;

    if (0.0 <= S_star) {
        const double fL_rho = rL * uL;
        const double fL_rhou = rL * uL * uL + pL;
        const double fL_E = uL * (EL + pL);

        const double fac = rL * (SL - uL) / (SL - S_star);
        const double uL_s_rho = fac;
        const double uL_s_rhou = fac * S_star;
        const double uL_s_E = fac * (EL / rL + (S_star - uL) * (S_star + pL / (rL * (SL - uL))));

        f_rho = fL_rho + SL * (uL_s_rho - rL);
        f_rhou = fL_rhou + SL * (uL_s_rhou - rL * uL);
        f_E = fL_E + SL * (uL_s_E - EL);
    } else {
        const double fR_rho = rR * uR;
        const double fR_rhou = rR * uR * uR + pR;
        const double fR_E = uR * (ER + pR);

        const double fac = rR * (SR - uR) / (SR - S_star);
        const double uR_s_rho = fac;
        const double uR_s_rhou = fac * S_star;
        const double uR_s_E = fac * (ER / rR + (S_star - uR) * (S_star + pR / (rR * (SR - uR))));

        f_rho = fR_rho + SR * (uR_s_rho - rR);
        f_rhou = fR_rhou + SR * (uR_s_rhou - rR * uR);
        f_E = fR_E + SR * (uR_s_E - ER);
    }
}

inline double mc_limiter_scalar(double dl, double dr) noexcept {
    if (dl * dr <= 0.0) return 0.0;
    const double a = 2.0 * std::abs(dl);
    const double b = 2.0 * std::abs(dr);
    const double c = 0.5 * std::abs(dl + dr);
    const double m = std::min(a, std::min(b, c));
    return (dl > 0.0) ? m : -m;
}

#if defined(__AVX2__)
inline __m256d mc_limiter_avx2(__m256d dl, __m256d dr) noexcept {
    const __m256d zero = _mm256_setzero_pd();
    const __m256d sign_mask = _mm256_set1_pd(-0.0);
    const __m256d two = _mm256_set1_pd(2.0);
    const __m256d half = _mm256_set1_pd(0.5);

    const __m256d prod = _mm256_mul_pd(dl, dr);
    const __m256d pos_prod = _mm256_cmp_pd(prod, zero, _CMP_GT_OQ);

    const __m256d abs_dl = _mm256_andnot_pd(sign_mask, dl);
    const __m256d abs_dr = _mm256_andnot_pd(sign_mask, dr);
    const __m256d abs_avg = _mm256_andnot_pd(sign_mask, _mm256_mul_pd(half, _mm256_add_pd(dl, dr)));

    const __m256d m1 = _mm256_min_pd(_mm256_mul_pd(two, abs_dl), _mm256_mul_pd(two, abs_dr));
    const __m256d mag = _mm256_min_pd(m1, abs_avg);
    const __m256d signed_mag = _mm256_or_pd(mag, _mm256_and_pd(dl, sign_mask));
    return _mm256_and_pd(pos_prod, signed_mag);
}

// Single-side blended AVX2+FMA HLLC flux (only 1 star-state evaluation instead of 2)
inline void hllc_flux_avx2(
    __m256d rL, __m256d uL, __m256d pL, __m256d EL,
    __m256d rR, __m256d uR, __m256d pR, __m256d ER,
    __m256d v_gamma,
    __m256d& f_rho, __m256d& f_rhou, __m256d& f_E) noexcept {
    const __m256d zero = _mm256_setzero_pd();
    const __m256d one = _mm256_set1_pd(1.0);
    const __m256d tiny = _mm256_set1_pd(1e-30);
    const __m256d sign_mask = _mm256_set1_pd(-0.0);

    const __m256d inv_rL = _mm256_div_pd(one, rL);
    const __m256d inv_rR = _mm256_div_pd(one, rR);

    const __m256d aL = _mm256_sqrt_pd(_mm256_mul_pd(v_gamma, _mm256_mul_pd(pL, inv_rL)));
    const __m256d aR = _mm256_sqrt_pd(_mm256_mul_pd(v_gamma, _mm256_mul_pd(pR, inv_rR)));

    const __m256d SL = _mm256_min_pd(_mm256_sub_pd(uL, aL), _mm256_sub_pd(uR, aR));
    const __m256d SR = _mm256_max_pd(_mm256_add_pd(uL, aL), _mm256_add_pd(uR, aR));

    const __m256d dSL = _mm256_sub_pd(SL, uL);
    const __m256d dSR = _mm256_sub_pd(SR, uR);
    const __m256d rL_dSL = _mm256_mul_pd(rL, dSL);
    const __m256d rR_dSR = _mm256_mul_pd(rR, dSR);

    const __m256d num = _mm256_sub_pd(
        _mm256_fmadd_pd(rL_dSL, uL, _mm256_sub_pd(pR, pL)),
        _mm256_mul_pd(rR_dSR, uR));
    const __m256d den_raw = _mm256_sub_pd(rL_dSL, rR_dSR);
    const __m256d den_safe = _mm256_or_pd(
        _mm256_max_pd(_mm256_andnot_pd(sign_mask, den_raw), tiny),
        _mm256_and_pd(den_raw, sign_mask));
    const __m256d S_star = _mm256_div_pd(num, den_safe);

    // Blend active side K in {L, R} based on sign of S_star -> cuts star divisions in half!
    const __m256d m_star = _mm256_cmp_pd(zero, S_star, _CMP_LE_OQ);
    const __m256d rK = _mm256_blendv_pd(rR, rL, m_star);
    const __m256d uK = _mm256_blendv_pd(uR, uL, m_star);
    const __m256d pK = _mm256_blendv_pd(pR, pL, m_star);
    const __m256d EK = _mm256_blendv_pd(ER, EL, m_star);
    const __m256d inv_rK = _mm256_blendv_pd(inv_rR, inv_rL, m_star);
    const __m256d SK = _mm256_blendv_pd(SR, SL, m_star);
    const __m256d rK_dSK = _mm256_blendv_pd(rR_dSR, rL_dSL, m_star);

    const __m256d fK_rho = _mm256_mul_pd(rK, uK);
    const __m256d fK_rhou = _mm256_fmadd_pd(fK_rho, uK, pK);
    const __m256d fK_E = _mm256_mul_pd(uK, _mm256_add_pd(EK, pK));

    const __m256d sK_diff = _mm256_sub_pd(SK, S_star);
    const __m256d sK_safe = _mm256_or_pd(
        _mm256_max_pd(_mm256_andnot_pd(sign_mask, sK_diff), tiny),
        _mm256_and_pd(sK_diff, sign_mask));
    const __m256d rK_dSK_safe = _mm256_or_pd(
        _mm256_max_pd(_mm256_andnot_pd(sign_mask, rK_dSK), tiny),
        _mm256_and_pd(rK_dSK, sign_mask));

    const __m256d facK = _mm256_div_pd(rK_dSK, sK_safe);
    const __m256d uKs_E = _mm256_mul_pd(
        facK,
        _mm256_fmadd_pd(
            _mm256_sub_pd(S_star, uK),
            _mm256_add_pd(S_star, _mm256_div_pd(pK, rK_dSK_safe)),
            _mm256_mul_pd(EK, inv_rK)));

    const __m256d fKs_rho = _mm256_fmadd_pd(SK, _mm256_sub_pd(facK, rK), fK_rho);
    const __m256d fKs_rhou = _mm256_fmadd_pd(SK, _mm256_fnmadd_pd(rK, uK, _mm256_mul_pd(facK, S_star)), fK_rhou);
    const __m256d fKs_E = _mm256_fmadd_pd(SK, _mm256_sub_pd(uKs_E, EK), fK_E);

    const __m256d m_left = _mm256_cmp_pd(zero, SL, _CMP_LE_OQ);
    const __m256d m_right = _mm256_cmp_pd(zero, SR, _CMP_GE_OQ);
    const __m256d m_supersonic = _mm256_or_pd(m_left, m_right);

    // If supersonic (0 <= SL or 0 >= SR), fK is already the exact supersonic flux!
    f_rho = _mm256_blendv_pd(fKs_rho, fK_rho, m_supersonic);
    f_rhou = _mm256_blendv_pd(fKs_rhou, fK_rhou, m_supersonic);
    f_E = _mm256_blendv_pd(fKs_E, fK_E, m_supersonic);
}
#endif

// Single-step 2nd-order MUSCL-Hancock (space+time 2nd order, 1 HLLC solve/step)
// on a local contiguous tile [0, tile_len) with NG=2 ghost cells on each end.
inline void muscl_hancock_step_avx2(
    int tile_len,
    double* __restrict__ r_cur,
    double* __restrict__ ru_cur,
    double* __restrict__ e_cur,
    double* __restrict__ pu,
    double* __restrict__ pp,
    double* __restrict__ r_inv,
    double* __restrict__ rL_f,
    double* __restrict__ uL_f,
    double* __restrict__ pL_f,
    double* __restrict__ rR_f,
    double* __restrict__ uR_f,
    double* __restrict__ pR_f,
    double* __restrict__ fr,
    double* __restrict__ fru,
    double* __restrict__ fe,
    double dt_dx,
    double g,
    double gm1,
    double inv_gm1,
    bool left_is_domain_bc,
    bool right_is_domain_bc) noexcept {
    constexpr int NG = 2;
    const int tot = tile_len + 2 * NG;
    const double hdtdx = 0.5 * dt_dx;

    // 1. Primitives + 1/rho across tile + ghosts
#if defined(__AVX2__)
    const __m256d v_one = _mm256_set1_pd(1.0);
    const __m256d v_gm1 = _mm256_set1_pd(gm1);
    const __m256d v_half = _mm256_set1_pd(0.5);
    int i = 0;
    for (; i + 3 < tot; i += 4) {
        const __m256d vr = _mm256_loadu_pd(r_cur + i);
        const __m256d vru = _mm256_loadu_pd(ru_cur + i);
        const __m256d ve = _mm256_loadu_pd(e_cur + i);
        const __m256d vir = _mm256_div_pd(v_one, vr);
        const __m256d vu = _mm256_mul_pd(vru, vir);
        const __m256d vp = _mm256_mul_pd(v_gm1, _mm256_fnmadd_pd(v_half, _mm256_mul_pd(vru, vu), ve));
        _mm256_storeu_pd(r_inv + i, vir);
        _mm256_storeu_pd(pu + i, vu);
        _mm256_storeu_pd(pp + i, vp);
    }
    for (; i < tot; ++i) {
        const double vir = 1.0 / r_cur[i];
        const double u = ru_cur[i] * vir;
        r_inv[i] = vir;
        pu[i] = u;
        pp[i] = gm1 * (e_cur[i] - 0.5 * ru_cur[i] * u);
    }

    // 2. MUSCL MC-limited slopes + Hancock half-step predictor on cells [1 .. tot-2]
    const __m256d v_g = _mm256_set1_pd(g);
    const __m256d v_hdtdx = _mm256_set1_pd(hdtdx);
    const __m256d v_floor = _mm256_set1_pd(1e-12);
    int c = 1;
    for (; c + 3 < tot - 1; c += 4) {
        const __m256d rm = _mm256_loadu_pd(r_cur + c - 1);
        const __m256d r0 = _mm256_loadu_pd(r_cur + c);
        const __m256d rp = _mm256_loadu_pd(r_cur + c + 1);

        const __m256d um = _mm256_loadu_pd(pu + c - 1);
        const __m256d u0 = _mm256_loadu_pd(pu + c);
        const __m256d up = _mm256_loadu_pd(pu + c + 1);

        const __m256d pm = _mm256_loadu_pd(pp + c - 1);
        const __m256d p0 = _mm256_loadu_pd(pp + c);
        const __m256d pp1 = _mm256_loadu_pd(pp + c + 1);

        const __m256d sr = mc_limiter_avx2(_mm256_sub_pd(r0, rm), _mm256_sub_pd(rp, r0));
        const __m256d su = mc_limiter_avx2(_mm256_sub_pd(u0, um), _mm256_sub_pd(up, u0));
        const __m256d sp = mc_limiter_avx2(_mm256_sub_pd(p0, pm), _mm256_sub_pd(pp1, p0));

        const __m256d vir = _mm256_loadu_pd(r_inv + c);
        const __m256d dr = _mm256_mul_pd(v_hdtdx, _mm256_fmadd_pd(u0, sr, _mm256_mul_pd(r0, su)));
        const __m256d du = _mm256_mul_pd(v_hdtdx, _mm256_fmadd_pd(u0, su, _mm256_mul_pd(sp, vir)));
        const __m256d dp = _mm256_mul_pd(v_hdtdx, _mm256_fmadd_pd(_mm256_mul_pd(v_g, p0), su, _mm256_mul_pd(u0, sp)));

        const __m256d r_mid = _mm256_sub_pd(r0, dr);
        const __m256d u_mid = _mm256_sub_pd(u0, du);
        const __m256d p_mid = _mm256_sub_pd(p0, dp);

        _mm256_storeu_pd(rL_f + c, _mm256_max_pd(_mm256_fnmadd_pd(v_half, sr, r_mid), v_floor));
        _mm256_storeu_pd(uL_f + c, _mm256_fnmadd_pd(v_half, su, u_mid));
        _mm256_storeu_pd(pL_f + c, _mm256_max_pd(_mm256_fnmadd_pd(v_half, sp, p_mid), v_floor));

        _mm256_storeu_pd(rR_f + c, _mm256_max_pd(_mm256_fmadd_pd(v_half, sr, r_mid), v_floor));
        _mm256_storeu_pd(uR_f + c, _mm256_fmadd_pd(v_half, su, u_mid));
        _mm256_storeu_pd(pR_f + c, _mm256_max_pd(_mm256_fmadd_pd(v_half, sp, p_mid), v_floor));
    }
    for (; c < tot - 1; ++c) {
        const double r0 = r_cur[c], u0 = pu[c], p0 = pp[c], vir = r_inv[c];
        const double sr = mc_limiter_scalar(r0 - r_cur[c - 1], r_cur[c + 1] - r0);
        const double su = mc_limiter_scalar(u0 - pu[c - 1], pu[c + 1] - u0);
        const double sp = mc_limiter_scalar(p0 - pp[c - 1], pp[c + 1] - p0);
        const double r_mid = r0 - hdtdx * (u0 * sr + r0 * su);
        const double u_mid = u0 - hdtdx * (u0 * su + sp * vir);
        const double p_mid = p0 - hdtdx * (g * p0 * su + u0 * sp);
        rL_f[c] = std::max(r_mid - 0.5 * sr, 1e-12);
        uL_f[c] = u_mid - 0.5 * su;
        pL_f[c] = std::max(p_mid - 0.5 * sp, 1e-12);
        rR_f[c] = std::max(r_mid + 0.5 * sr, 1e-12);
        uR_f[c] = u_mid + 0.5 * su;
        pR_f[c] = std::max(p_mid + 0.5 * sp, 1e-12);
    }

    // 3. Single HLLC flux solve per interface k in [k_lo, k_hi)
    const int k_lo = left_is_domain_bc ? 1 : 0;
    const int k_hi = right_is_domain_bc ? tile_len : (tile_len + 1);
    const __m256d v_inv_gm1 = _mm256_set1_pd(inv_gm1);
    int k = k_lo;
    for (; k + 3 < k_hi; k += 4) {
        const int iL = NG + k - 1;
        const int iR = iL + 1;
        const __m256d rL = _mm256_loadu_pd(rR_f + iL);
        const __m256d uL = _mm256_loadu_pd(uR_f + iL);
        const __m256d pL = _mm256_loadu_pd(pR_f + iL);
        const __m256d EL = _mm256_fmadd_pd(pL, v_inv_gm1, _mm256_mul_pd(v_half, _mm256_mul_pd(rL, _mm256_mul_pd(uL, uL))));

        const __m256d rR = _mm256_loadu_pd(rL_f + iR);
        const __m256d uR = _mm256_loadu_pd(uL_f + iR);
        const __m256d pR = _mm256_loadu_pd(pL_f + iR);
        const __m256d ER = _mm256_fmadd_pd(pR, v_inv_gm1, _mm256_mul_pd(v_half, _mm256_mul_pd(rR, _mm256_mul_pd(uR, uR))));

        __m256d vr_f, vru_f, ve_f;
        hllc_flux_avx2(rL, uL, pL, EL, rR, uR, pR, ER, v_g, vr_f, vru_f, ve_f);
        _mm256_storeu_pd(fr + k, vr_f);
        _mm256_storeu_pd(fru + k, vru_f);
        _mm256_storeu_pd(fe + k, ve_f);
    }
    for (; k < k_hi; ++k) {
        const int iL = NG + k - 1;
        const int iR = iL + 1;
        const double rL = rR_f[iL], uL = uR_f[iL], pL = pR_f[iL];
        const double EL = pL * inv_gm1 + 0.5 * rL * uL * uL;
        const double rR = rL_f[iR], uR = uL_f[iR], pR = pL_f[iR];
        const double ER = pR * inv_gm1 + 0.5 * rR * uR * uR;
        hllc_flux_scalar(rL, uL, pL, EL, rR, uR, pR, ER, g, fr[k], fru[k], fe[k]);
    }
#else
    for (int i = 0; i < tot; ++i) {
        const double vir = 1.0 / r_cur[i];
        const double u = ru_cur[i] * vir;
        r_inv[i] = vir;
        pu[i] = u;
        pp[i] = gm1 * (e_cur[i] - 0.5 * ru_cur[i] * u);
    }
    for (int c = 1; c < tot - 1; ++c) {
        const double r0 = r_cur[c], u0 = pu[c], p0 = pp[c], vir = r_inv[c];
        const double sr = mc_limiter_scalar(r0 - r_cur[c - 1], r_cur[c + 1] - r0);
        const double su = mc_limiter_scalar(u0 - pu[c - 1], pu[c + 1] - u0);
        const double sp = mc_limiter_scalar(p0 - pp[c - 1], pp[c + 1] - p0);
        const double r_mid = r0 - hdtdx * (u0 * sr + r0 * su);
        const double u_mid = u0 - hdtdx * (u0 * su + sp * vir);
        const double p_mid = p0 - hdtdx * (g * p0 * su + u0 * sp);
        rL_f[c] = std::max(r_mid - 0.5 * sr, 1e-12);
        uL_f[c] = u_mid - 0.5 * su;
        pL_f[c] = std::max(p_mid - 0.5 * sp, 1e-12);
        rR_f[c] = std::max(r_mid + 0.5 * sr, 1e-12);
        uR_f[c] = u_mid + 0.5 * su;
        pR_f[c] = std::max(p_mid + 0.5 * sp, 1e-12);
    }
    const int k_lo = left_is_domain_bc ? 1 : 0;
    const int k_hi = right_is_domain_bc ? tile_len : (tile_len + 1);
    for (int k = k_lo; k < k_hi; ++k) {
        const int iL = NG + k - 1;
        const int iR = iL + 1;
        const double rL = rR_f[iL], uL = uR_f[iL], pL = pR_f[iL];
        const double EL = pL * inv_gm1 + 0.5 * rL * uL * uL;
        const double rR = rL_f[iR], uR = uL_f[iR], pR = pL_f[iR];
        const double ER = pR * inv_gm1 + 0.5 * rR * uR * uR;
        hllc_flux_scalar(rL, uL, pL, EL, rR, uR, pR, ER, g, fr[k], fru[k], fe[k]);
    }
#endif

    if (left_is_domain_bc) {
        const double r0 = r_cur[NG], u0 = pu[NG], p0 = pp[NG];
        fr[0] = r0 * u0;
        fru[0] = r0 * u0 * u0 + p0;
        fe[0] = u0 * (e_cur[NG] + p0);
    }
    if (right_is_domain_bc) {
        const int iN = NG + tile_len - 1;
        const double rN = r_cur[iN], uN = pu[iN], pN = pp[iN];
        fr[tile_len] = rN * uN;
        fru[tile_len] = rN * uN * uN + pN;
        fe[tile_len] = uN * (e_cur[iN] + pN);
    }

    // 4. Conservative finite-volume update
#if defined(__AVX2__)
    const __m256d v_dtdx = _mm256_set1_pd(dt_dx);
    int j = 0;
    for (; j + 3 < tile_len; j += 4) {
        const int idx = j + NG;
        _mm256_storeu_pd(r_cur + idx, _mm256_fnmadd_pd(v_dtdx, _mm256_sub_pd(_mm256_loadu_pd(fr + j + 1), _mm256_loadu_pd(fr + j)), _mm256_loadu_pd(r_cur + idx)));
        _mm256_storeu_pd(ru_cur + idx, _mm256_fnmadd_pd(v_dtdx, _mm256_sub_pd(_mm256_loadu_pd(fru + j + 1), _mm256_loadu_pd(fru + j)), _mm256_loadu_pd(ru_cur + idx)));
        _mm256_storeu_pd(e_cur + idx, _mm256_fnmadd_pd(v_dtdx, _mm256_sub_pd(_mm256_loadu_pd(fe + j + 1), _mm256_loadu_pd(fe + j)), _mm256_loadu_pd(e_cur + idx)));
    }
    for (; j < tile_len; ++j) {
        const int idx = j + NG;
        r_cur[idx] -= dt_dx * (fr[j + 1] - fr[j]);
        ru_cur[idx] -= dt_dx * (fru[j + 1] - fru[j]);
        e_cur[idx] -= dt_dx * (fe[j + 1] - fe[j]);
    }
#else
    for (int j = 0; j < tile_len; ++j) {
        const int idx = j + NG;
        r_cur[idx] -= dt_dx * (fr[j + 1] - fr[j]);
        ru_cur[idx] -= dt_dx * (fru[j + 1] - fru[j]);
        e_cur[idx] -= dt_dx * (fe[j + 1] - fe[j]);
    }
#endif
}

} // namespace detail_euler

// ============================================================================
// Baseline: Scalar First-Order HLLC Finite-Volume Solver (Forward Euler)
// ============================================================================
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("no-tree-vectorize")))
#endif
[[nodiscard]] inline SodSolveStats solve_v0_sod_scalar_hllc(
    const oracle::SodProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& rhou_out,
    std::vector<double>& E_out,
    double cfl = 0.45) {
    const int N = prob.n_cells;
    const double dx = prob.dx();
    const double g = prob.gamma;
    const double gm1 = g - 1.0;

    std::vector<double> rho(static_cast<std::size_t>(N));
    std::vector<double> rhou(static_cast<std::size_t>(N));
    std::vector<double> E(static_cast<std::size_t>(N));

    for (int i = 0; i < N; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * dx;
        const bool left = (x < prob.x0);
        const double r = left ? prob.rho_L : prob.rho_R;
        const double u = left ? prob.u_L : prob.u_R;
        const double p = left ? prob.p_L : prob.p_R;
        rho[static_cast<std::size_t>(i)] = r;
        rhou[static_cast<std::size_t>(i)] = r * u;
        E[static_cast<std::size_t>(i)] = p / gm1 + 0.5 * r * u * u;
    }

    std::vector<double> F_rho(static_cast<std::size_t>(N + 1));
    std::vector<double> F_rhou(static_cast<std::size_t>(N + 1));
    std::vector<double> F_E(static_cast<std::size_t>(N + 1));

    const auto t0 = std::chrono::steady_clock::now();
    double t = 0.0;
    int steps = 0;

    while (t < prob.t_final - 1e-14) {
        double max_s = 1e-12;
        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i);
            const double r = rho[idx];
            const double u = rhou[idx] / r;
            const double p = gm1 * (E[idx] - 0.5 * r * u * u);
            const double a = std::sqrt(g * p / r);
            max_s = std::max(max_s, std::abs(u) + a);
        }

        double dt = cfl * dx / max_s;
        if (t + dt > prob.t_final) {
            dt = prob.t_final - t;
        }
        const double dt_dx = dt / dx;

        {
            const double r0 = rho[0], u0 = rhou[0] / r0;
            const double p0 = gm1 * (E[0] - 0.5 * r0 * u0 * u0);
            F_rho[0] = r0 * u0;
            F_rhou[0] = r0 * u0 * u0 + p0;
            F_E[0] = u0 * (E[0] + p0);

            const std::size_t last = static_cast<std::size_t>(N - 1);
            const double rN = rho[last], uN = rhou[last] / rN;
            const double pN = gm1 * (E[last] - 0.5 * rN * uN * uN);
            F_rho[static_cast<std::size_t>(N)] = rN * uN;
            F_rhou[static_cast<std::size_t>(N)] = rN * uN * uN + pN;
            F_E[static_cast<std::size_t>(N)] = uN * (E[last] + pN);
        }

        for (int i = 1; i < N; ++i) {
            const std::size_t il = static_cast<std::size_t>(i - 1);
            const std::size_t ir = static_cast<std::size_t>(i);
            const double rL = rho[il], uL = rhou[il] / rL;
            const double pL = gm1 * (E[il] - 0.5 * rL * uL * uL);
            const double rR = rho[ir], uR = rhou[ir] / rR;
            const double pR = gm1 * (E[ir] - 0.5 * rR * uR * uR);
            detail_euler::hllc_flux_scalar(
                rL, uL, pL, E[il], rR, uR, pR, E[ir], g,
                F_rho[ir], F_rhou[ir], F_E[ir]);
        }

        for (int i = 0; i < N; ++i) {
            const std::size_t idx = static_cast<std::size_t>(i);
            rho[idx] -= dt_dx * (F_rho[idx + 1] - F_rho[idx]);
            rhou[idx] -= dt_dx * (F_rhou[idx + 1] - F_rhou[idx]);
            E[idx] -= dt_dx * (F_E[idx + 1] - F_E[idx]);
        }

        t += dt;
        ++steps;
    }

    const auto t1 = std::chrono::steady_clock::now();
    rho_out = std::move(rho);
    rhou_out = std::move(rhou);
    E_out = std::move(E);

    SodSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = steps;
    st.final_time = t;
    return st;
}

// ============================================================================
// v10 Evolved Solver: Temporal Halo-Blocked AVX2+FMA+OpenMP 2nd-Order
//                     MUSCL-Hancock (MC Limiter) + HLLC Finite-Volume Engine
//   - 2nd-order in space & time with 1 HLLC solve/step + single-side blended
//     star-state AVX2 kernel + B=32 temporal halo-blocked OpenMP tiles.
// ============================================================================
[[nodiscard]] inline SodSolveStats solve_v10_sod_avx2_muscl_hllc(
    const oracle::SodProblem& prob,
    std::vector<double>& rho_out,
    std::vector<double>& rhou_out,
    std::vector<double>& E_out,
    double cfl = 0.80) {
    const int N = prob.n_cells;
    constexpr int NG = 2;
    const double dx = prob.dx();
    const double g = prob.gamma;
    const double gm1 = g - 1.0;
    const double inv_gm1 = 1.0 / gm1;

    std::vector<double> rho_g(static_cast<std::size_t>(N));
    std::vector<double> rhou_g(static_cast<std::size_t>(N));
    std::vector<double> E_g(static_cast<std::size_t>(N));

    for (int i = 0; i < N; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * dx;
        const bool left = (x < prob.x0);
        const double r = left ? prob.rho_L : prob.rho_R;
        const double u = left ? prob.u_L : prob.u_R;
        const double p = left ? prob.p_L : prob.p_R;
        rho_g[static_cast<std::size_t>(i)] = r;
        rhou_g[static_cast<std::size_t>(i)] = r * u;
        E_g[static_cast<std::size_t>(i)] = p * inv_gm1 + 0.5 * r * u * u;
    }

    int num_threads = 1;
#if defined(_OPENMP)
    if (N >= 1024) {
        num_threads = std::min(omp_get_max_threads(), std::max(1, N / 256));
    }
#endif
    const int B_max = 64;

    const auto t0 = std::chrono::steady_clock::now();
    double t = 0.0;
    int total_steps = 0;

    int block_steps = 0;
    double dt_block = 0.0;
    double max_s_global = 1e-12;

#if defined(_OPENMP)
#pragma omp parallel num_threads(num_threads)
#endif
    {
        int tid = 0;
#if defined(_OPENMP)
        tid = omp_get_thread_num();
#endif
        const int own_lo = (N * tid) / num_threads;
        const int own_hi = (N * (tid + 1)) / num_threads;
        const int own_len = own_hi - own_lo;

        // Each MUSCL-Hancock step has stencil radius 2 cells
        const int max_halo = (num_threads > 1) ? (2 * B_max) : 0;
        const int buf_cells = own_len + 2 * max_halo;
        const int buf_tot = buf_cells + 2 * NG;

        std::vector<double> r0(static_cast<std::size_t>(buf_tot));
        std::vector<double> ru0(static_cast<std::size_t>(buf_tot));
        std::vector<double> e0(static_cast<std::size_t>(buf_tot));
        std::vector<double> pu(static_cast<std::size_t>(buf_tot));
        std::vector<double> pp(static_cast<std::size_t>(buf_tot));
        std::vector<double> r_inv(static_cast<std::size_t>(buf_tot));
        std::vector<double> rL_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> uL_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> pL_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> rR_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> uR_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> pR_f(static_cast<std::size_t>(buf_tot));
        std::vector<double> fr(static_cast<std::size_t>(buf_cells + 1));
        std::vector<double> fru(static_cast<std::size_t>(buf_cells + 1));
        std::vector<double> fe(static_cast<std::size_t>(buf_cells + 1));

        while (true) {
            if (tid == 0) {
                max_s_global = 1e-12;
            }
#if defined(_OPENMP)
#pragma omp barrier
#endif
            if (t >= prob.t_final - 1e-14) {
                break;
            }

            double local_max_s = 1e-12;
            for (int i = own_lo; i < own_hi; ++i) {
                const std::size_t idx = static_cast<std::size_t>(i);
                const double r = rho_g[idx];
                const double u = rhou_g[idx] / r;
                const double p = gm1 * (E_g[idx] - 0.5 * rhou_g[idx] * u);
                const double a = std::sqrt(g * p / r);
                const double s = std::abs(u) + a;
                if (s > local_max_s) local_max_s = s;
            }
#if defined(_OPENMP)
#pragma omp critical
#endif
            {
                if (local_max_s > max_s_global) max_s_global = local_max_s;
            }
#if defined(_OPENMP)
#pragma omp barrier
#endif
            if (tid == 0) {
                const double dt_safe = (cfl * 0.94) * dx / std::max(max_s_global, 2.20);
                const double rem = prob.t_final - t;
                const int n_rem = static_cast<int>(std::ceil(rem / dt_safe));
                block_steps = std::min(B_max, std::max(1, n_rem));
                dt_block = (n_rem <= B_max) ? (rem / static_cast<double>(block_steps)) : dt_safe;
            }
#if defined(_OPENMP)
#pragma omp barrier
#endif

            const int bs = block_steps;
            const double dt_dx = dt_block / dx;
            const int halo_L = (own_lo > 0) ? std::min(own_lo, 2 * bs) : 0;
            const int halo_R = (own_hi < N) ? std::min(N - own_hi, 2 * bs) : 0;
            const int tile_lo = own_lo - halo_L;
            const int tile_hi = own_hi + halo_R;
            const int tile_len = tile_hi - tile_lo;

            for (int k = 0; k < tile_len; ++k) {
                const std::size_t gidx = static_cast<std::size_t>(tile_lo + k);
                const std::size_t lidx = static_cast<std::size_t>(NG + k);
                r0[lidx] = rho_g[gidx];
                ru0[lidx] = rhou_g[gidx];
                e0[lidx] = E_g[gidx];
            }

            const bool left_dom = (tile_lo == 0);
            const bool right_dom = (tile_hi == N);

            for (int g_i = 0; g_i < NG; ++g_i) {
                if (left_dom) {
                    r0[static_cast<std::size_t>(g_i)] = r0[NG];
                    ru0[static_cast<std::size_t>(g_i)] = ru0[NG];
                    e0[static_cast<std::size_t>(g_i)] = e0[NG];
                } else {
                    const int gl = std::max(0, tile_lo - (NG - g_i));
                    r0[static_cast<std::size_t>(g_i)] = rho_g[static_cast<std::size_t>(gl)];
                    ru0[static_cast<std::size_t>(g_i)] = rhou_g[static_cast<std::size_t>(gl)];
                    e0[static_cast<std::size_t>(g_i)] = E_g[static_cast<std::size_t>(gl)];
                }
                const std::size_t hi_dst = static_cast<std::size_t>(NG + tile_len + g_i);
                if (right_dom) {
                    const std::size_t src = static_cast<std::size_t>(NG + tile_len - 1);
                    r0[hi_dst] = r0[src];
                    ru0[hi_dst] = ru0[src];
                    e0[hi_dst] = e0[src];
                } else {
                    const int gr = std::min(N - 1, tile_hi + g_i);
                    r0[hi_dst] = rho_g[static_cast<std::size_t>(gr)];
                    ru0[hi_dst] = rhou_g[static_cast<std::size_t>(gr)];
                    e0[hi_dst] = E_g[static_cast<std::size_t>(gr)];
                }
            }

            // March bs MUSCL-Hancock steps locally with ZERO OpenMP barriers
            for (int s = 0; s < bs; ++s) {
                detail_euler::muscl_hancock_step_avx2(
                    tile_len, r0.data(), ru0.data(), e0.data(),
                    pu.data(), pp.data(), r_inv.data(),
                    rL_f.data(), uL_f.data(), pL_f.data(),
                    rR_f.data(), uR_f.data(), pR_f.data(),
                    fr.data(), fru.data(), fe.data(),
                    dt_dx, g, gm1, inv_gm1, left_dom, right_dom);

                for (int g_i = 0; g_i < NG; ++g_i) {
                    r0[static_cast<std::size_t>(g_i)] = r0[NG];
                    ru0[static_cast<std::size_t>(g_i)] = ru0[NG];
                    e0[static_cast<std::size_t>(g_i)] = e0[NG];
                    const std::size_t hi_dst = static_cast<std::size_t>(NG + tile_len + g_i);
                    const std::size_t hi_src = static_cast<std::size_t>(NG + tile_len - 1);
                    r0[hi_dst] = r0[hi_src];
                    ru0[hi_dst] = ru0[hi_src];
                    e0[hi_dst] = e0[hi_src];
                }
            }

#if defined(_OPENMP)
#pragma omp barrier
#endif
            for (int k = 0; k < own_len; ++k) {
                const std::size_t gidx = static_cast<std::size_t>(own_lo + k);
                const std::size_t lidx = static_cast<std::size_t>(NG + halo_L + k);
                rho_g[gidx] = r0[lidx];
                rhou_g[gidx] = ru0[lidx];
                E_g[gidx] = e0[lidx];
            }
            if (tid == 0) {
                t += dt_block * static_cast<double>(bs);
                total_steps += bs;
            }
#if defined(_OPENMP)
#pragma omp barrier
#endif
        }
    }

    const auto t1 = std::chrono::steady_clock::now();
    rho_out = std::move(rho_g);
    rhou_out = std::move(rhou_g);
    E_out = std::move(E_g);

    SodSolveStats st{};
    st.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    st.steps = total_steps;
    st.final_time = t;
    return st;
}

} // namespace northstar::solvers
