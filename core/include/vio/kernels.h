/* Numeric kernels of the window BA (dev_plan 4: "SoA arrays + length", pure functions).
 *
 * Each kernel is the scalar reference implementation; a DSP port replaces it with an
 * intrinsic version and checks against core/tests. SoA buffers use a stride L (a
 * multiple of LANES): component c of element i is at buf[c * L + i].
 *
 * Pose blocks are ordered (w_x, w_y, w_z, v_x, v_y, v_z), see ba.h.
 */
#ifndef VIO_KERNELS_H
#define VIO_KERNELS_H

#include <stdint.h>

#include "vio/real.h"

namespace vio {
namespace kern {

/* Residuals and Jacobians of the n target observations of one point.
 * in : Rth[9L]  R_th = R_t R_h^T for each observation's (host, target) pair
 *      tth[3L]  t_th = t_t - R_th t_h
 *      tt[3L]   t_t
 *      u[L], v[L] observed normalized coordinates
 *      bx, by   host bearing; rho inverse depth; th[3] host translation
 * out: r[2L], Jr[2L] (d r / d rho), Jh[12L] (rows 0,1 x 6, host pose),
 *      Jt[12L] (target pose), z[L] = X'_z (cheirality: > 0 with rho > 0)
 */
inline void obs_linearize(int n, int L, const float *Rth, const float *tth, const float *tt,
                          const float *u, const float *v, float bx, float by, float rho_f,
                          const float *th, float *r, float *Jr, float *Jh, float *Jt, float *z)
{
    const real rho = rho_f;
    const real c0 = real(bx) - rho * th[0];
    const real c1 = real(by) - rho * th[1];
    const real c2 = real(1.0f) - rho * th[2];
    for (int i = 0; i < n; i++) {
        const real R0 = Rth[0 * L + i], R1 = Rth[1 * L + i], R2 = Rth[2 * L + i];
        const real R3 = Rth[3 * L + i], R4 = Rth[4 * L + i], R5 = Rth[5 * L + i];
        const real R6 = Rth[6 * L + i], R7 = Rth[7 * L + i], R8 = Rth[8 * L + i];
        // A = R_th c = R_t Y (Y = rho * point in world), X' = A + rho t_t
        const real A0 = R0 * c0 + R1 * c1 + R2 * c2;
        const real A1 = R3 * c0 + R4 * c1 + R5 * c2;
        const real A2 = R6 * c0 + R7 * c1 + R8 * c2;
        const real X0 = A0 + rho * tt[0 * L + i];
        const real X1 = A1 + rho * tt[1 * L + i];
        const real X2 = A2 + rho * tt[2 * L + i];
        const real iz = real(1.0f) / X2;
        const real px = X0 * iz, py = X1 * iz;
        r[0 * L + i] = to_f(px - u[i]);
        r[1 * L + i] = to_f(py - v[i]);
        z[i] = to_f(X2);
        // d proj / d X' = [p0; p1],  p0 = iz (1, 0, -px),  p1 = iz (0, 1, -py)
        const real pxz = px * iz, pyz = py * iz;
        // M = P R_th
        const real M00 = iz * R0 - pxz * R6, M01 = iz * R1 - pxz * R7, M02 = iz * R2 - pxz * R8;
        const real M10 = iz * R3 - pyz * R6, M11 = iz * R4 - pyz * R7, M12 = iz * R5 - pyz * R8;
        // host rotation: row m -> m x c ; host translation: -rho M
        Jh[0 * L + i] = to_f(M01 * c2 - M02 * c1);
        Jh[1 * L + i] = to_f(M02 * c0 - M00 * c2);
        Jh[2 * L + i] = to_f(M00 * c1 - M01 * c0);
        Jh[3 * L + i] = to_f(-(rho * M00));
        Jh[4 * L + i] = to_f(-(rho * M01));
        Jh[5 * L + i] = to_f(-(rho * M02));
        Jh[6 * L + i] = to_f(M11 * c2 - M12 * c1);
        Jh[7 * L + i] = to_f(M12 * c0 - M10 * c2);
        Jh[8 * L + i] = to_f(M10 * c1 - M11 * c0);
        Jh[9 * L + i] = to_f(-(rho * M10));
        Jh[10 * L + i] = to_f(-(rho * M11));
        Jh[11 * L + i] = to_f(-(rho * M12));
        // target rotation: row p -> A x p ; target translation: rho p
        // p0 = (iz, 0, -pxz):  A x p0 = (A1*(-pxz) - A2*0, A2*iz - A0*(-pxz), A0*0 - A1*iz)
        Jt[0 * L + i] = to_f(-(A1 * pxz));
        Jt[1 * L + i] = to_f(A2 * iz + A0 * pxz);
        Jt[2 * L + i] = to_f(-(A1 * iz));
        Jt[3 * L + i] = to_f(rho * iz);
        Jt[4 * L + i] = 0.0f;
        Jt[5 * L + i] = to_f(-(rho * pxz));
        // p1 = (0, iz, -pyz):  A x p1 = (A1*(-pyz) - A2*iz, A2*0 - A0*(-pyz), A0*iz - A1*0)
        Jt[6 * L + i] = to_f(-(A1 * pyz) - A2 * iz);
        Jt[7 * L + i] = to_f(A0 * pyz);
        Jt[8 * L + i] = to_f(A0 * iz);
        Jt[9 * L + i] = 0.0f;
        Jt[10 * L + i] = to_f(rho * iz);
        Jt[11 * L + i] = to_f(-(rho * pyz));
        // inverse depth: P t_th
        Jr[0 * L + i] = to_f(iz * tth[0 * L + i] - pxz * tth[2 * L + i]);
        Jr[1 * L + i] = to_f(iz * tth[1 * L + i] - pyz * tth[2 * L + i]);
    }
}

/* Huber IRLS weighting of the n observations of one point, in place.
 * s = |r|^2; w = 1 if s <= delta^2 else delta / sqrt(s); r and all Jacobian rows are
 * scaled by sqrt(w), so the normal equations carry w (iteratively reweighted least
 * squares on the Huber cost rho(s) = s or 2 delta sqrt(s) - delta^2). */
inline void obs_huber_weight(int n, int L, float delta_f, float *r, float *Jr, float *Jh, float *Jt)
{
    const real delta = delta_f, d2 = delta * delta;
    for (int i = 0; i < n; i++) {
        const real r0 = r[i], r1 = r[L + i];
        const real sq = r0 * r0 + r1 * r1;
        const bool out = sq > d2;
        const real nrm = vsqrt(vmax(sq, d2));  // >= delta, no division by ~0
        const real sw = vselect(out, vsqrt(delta / nrm), real(1.0f));
        r[i] = to_f(r0 * sw);
        r[L + i] = to_f(r1 * sw);
        Jr[i] = to_f(real(Jr[i]) * sw);
        Jr[L + i] = to_f(real(Jr[L + i]) * sw);
        for (int k = 0; k < 12; k++) {
            Jh[k * L + i] = to_f(real(Jh[k * L + i]) * sw);
            Jt[k * L + i] = to_f(real(Jt[k * L + i]) * sw);
        }
    }
}

/* Constant weight (sqrt information) on residuals and Jacobians: r, J <- w r, w J. */
inline void obs_scale(int n, int L, float w_f, float *r, float *Jr, float *Jh, float *Jt)
{
    const real w = w_f;
    for (int i = 0; i < n; i++) {
        r[i] = to_f(real(r[i]) * w);
        r[L + i] = to_f(real(r[L + i]) * w);
        Jr[i] = to_f(real(Jr[i]) * w);
        Jr[L + i] = to_f(real(Jr[L + i]) * w);
        for (int k = 0; k < 12; k++) {
            Jh[k * L + i] = to_f(real(Jh[k * L + i]) * w);
            Jt[k * L + i] = to_f(real(Jt[k * L + i]) * w);
        }
    }
}

/* Residuals only (cost evaluation). Same inputs as obs_linearize; returns the sum of
 * rho(|r|^2) (plain squared norm if delta <= 0, Huber otherwise) and writes z[L]. */
inline real obs_residual(int n, int L, const float *Rth, const float *tt, const float *u,
                         const float *v, float bx, float by, float rho_f, const float *th,
                         float *z, float delta_f = 0.0f)
{
    const bool robust = delta_f > 0.0f;
    const real delta = delta_f, d2 = delta * delta;
    const real rho = rho_f;
    const real c0 = real(bx) - rho * th[0];
    const real c1 = real(by) - rho * th[1];
    const real c2 = real(1.0f) - rho * th[2];
    real sse = 0.0f;
    for (int i = 0; i < n; i++) {
        const real X0 = real(Rth[0 * L + i]) * c0 + real(Rth[1 * L + i]) * c1 + real(Rth[2 * L + i]) * c2 + rho * tt[0 * L + i];
        const real X1 = real(Rth[3 * L + i]) * c0 + real(Rth[4 * L + i]) * c1 + real(Rth[5 * L + i]) * c2 + rho * tt[1 * L + i];
        const real X2 = real(Rth[6 * L + i]) * c0 + real(Rth[7 * L + i]) * c1 + real(Rth[8 * L + i]) * c2 + rho * tt[2 * L + i];
        const real iz = real(1.0f) / X2;
        const real r0 = X0 * iz - u[i];
        const real r1 = X1 * iz - v[i];
        const real sq = r0 * r0 + r1 * r1;
        if (robust) {
            const bool out = sq > d2;
            sse += vselect(out, real(2.0f) * delta * vsqrt(vmax(sq, d2)) - d2, sq);
        } else {
            sse += sq;
        }
        z[i] = to_f(X2);
    }
    return sse;
}

/* Accumulate one point's observations into the reduced system and form its
 * pose-point coupling W (not stored globally).
 *   vh      : host var offset (6 * var index) or -1 if the host is fixed
 *   vt[n]   : target var offsets or -1
 *   S       : nv x nv, upper triangle used (row <= col)
 *   g_s     : reduced rhs (gradient, gets the Schur correction later)
 *   g_c     : undamped pose gradient J_c^T r (kept for the model cost)
 *   d_c     : diag(J_c^T J_c) (kept for damping)
 * out: hpp = sum Jr^T Jr, bp = sum Jr^T r, wh[6] = sum Jh^T Jr, wt[6n] = Jt_i^T Jr_i
 */
inline void point_accumulate(int n, int L, const float *r, const float *Jr, const float *Jh,
                             const float *Jt, int vh, const int *vt, int nv, float *S,
                             float *g_s, float *g_c, float *d_c, float *hpp_out,
                             float *bp_out, float *wh, float *wt)
{
    real hpp = 0.0f, bp = 0.0f;
    real wha[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    for (int i = 0; i < n; i++) {
        const real r0 = r[i], r1 = r[L + i];
        const real j0 = Jr[i], j1 = Jr[L + i];
        hpp += j0 * j0 + j1 * j1;
        bp += j0 * r0 + j1 * r1;
        real h0[6], h1[6], t0[6], t1[6];
        for (int a = 0; a < 6; a++) {
            h0[a] = Jh[a * L + i]; h1[a] = Jh[(6 + a) * L + i];
            t0[a] = Jt[a * L + i]; t1[a] = Jt[(6 + a) * L + i];
        }
        for (int a = 0; a < 6; a++) {
            wha[a] += h0[a] * j0 + h1[a] * j1;
            wt[6 * i + a] = to_f(t0[a] * j0 + t1[a] * j1);
        }
        const int t = vt[i];
        if (vh >= 0) {
            for (int a = 0; a < 6; a++) {
                const int row = (vh + a) * nv;
                for (int b = a; b < 6; b++) S[row + vh + b] = to_f(real(S[row + vh + b]) + h0[a] * h0[b] + h1[a] * h1[b]);
                g_s[vh + a] = to_f(real(g_s[vh + a]) + h0[a] * r0 + h1[a] * r1);
                g_c[vh + a] = to_f(real(g_c[vh + a]) + h0[a] * r0 + h1[a] * r1);
                d_c[vh + a] = to_f(real(d_c[vh + a]) + h0[a] * h0[a] + h1[a] * h1[a]);
            }
        }
        if (t >= 0) {
            for (int a = 0; a < 6; a++) {
                const int row = (t + a) * nv;
                for (int b = a; b < 6; b++) S[row + t + b] = to_f(real(S[row + t + b]) + t0[a] * t0[b] + t1[a] * t1[b]);
                g_s[t + a] = to_f(real(g_s[t + a]) + t0[a] * r0 + t1[a] * r1);
                g_c[t + a] = to_f(real(g_c[t + a]) + t0[a] * r0 + t1[a] * r1);
                d_c[t + a] = to_f(real(d_c[t + a]) + t0[a] * t0[a] + t1[a] * t1[a]);
            }
        }
        if (vh >= 0 && t >= 0) {  // cross block, stored in the upper triangle
            for (int a = 0; a < 6; a++)
                for (int b = 0; b < 6; b++) {
                    const real hb = h0[a] * t0[b] + h1[a] * t1[b];  // (Jh^T Jt)_ab
                    const int idx = (vh < t) ? (vh + a) * nv + (t + b) : (t + b) * nv + (vh + a);
                    S[idx] = to_f(real(S[idx]) + hb);
                }
        }
    }
    *hpp_out = to_f(hpp);
    *bp_out = to_f(bp);
    for (int a = 0; a < 6; a++) wh[a] = to_f(wha[a]);
}

/* Pose-point coupling of one point without touching the reduced system
 * (back-substitution when W is not stored). Outputs as in point_accumulate. */
inline void point_coupling(int n, int L, const float *r, const float *Jr, const float *Jh,
                           const float *Jt, float *hpp_out, float *bp_out, float *wh, float *wt)
{
    real hpp = 0.0f, bp = 0.0f;
    real wha[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    for (int i = 0; i < n; i++) {
        const real j0 = Jr[i], j1 = Jr[L + i];
        hpp += j0 * j0 + j1 * j1;
        bp += j0 * real(r[i]) + j1 * real(r[L + i]);
        for (int a = 0; a < 6; a++) {
            wha[a] += real(Jh[a * L + i]) * j0 + real(Jh[(6 + a) * L + i]) * j1;
            wt[6 * i + a] = to_f(real(Jt[a * L + i]) * j0 + real(Jt[(6 + a) * L + i]) * j1);
        }
    }
    *hpp_out = to_f(hpp);
    *bp_out = to_f(bp);
    for (int a = 0; a < 6; a++) wh[a] = to_f(wha[a]);
}

/* Schur correction of one point: S -= W inv W^T, g_s -= W inv bp, over the touched
 * pose blocks {host} U {targets}. */
inline void schur_rank1(int n, int vh, const int *vt, const float *wh, const float *wt,
                        float inv_f, float bp_f, int nv, float *S, float *g_s)
{
    const real inv = inv_f, bp = bp_f;
    const int m = n + 1;
    for (int p = 0; p < m; p++) {
        const int vp = (p == 0) ? vh : vt[p - 1];
        if (vp < 0) continue;
        const float *Wp = (p == 0) ? wh : wt + 6 * (p - 1);
        real ws[6];
        for (int a = 0; a < 6; a++) {
            ws[a] = real(Wp[a]) * inv;
            g_s[vp + a] = to_f(real(g_s[vp + a]) - ws[a] * bp);
        }
        for (int q = p; q < m; q++) {
            const int vq = (q == 0) ? vh : vt[q - 1];
            if (vq < 0) continue;
            const float *Wq = (q == 0) ? wh : wt + 6 * (q - 1);
            if (vp == vq) {
                for (int a = 0; a < 6; a++)
                    for (int b = a; b < 6; b++) {
                        const int idx = (vp + a) * nv + vp + b;
                        S[idx] = to_f(real(S[idx]) - ws[a] * Wq[b]);
                    }
            } else {
                for (int a = 0; a < 6; a++)
                    for (int b = 0; b < 6; b++) {
                        const int idx = (vp < vq) ? (vp + a) * nv + (vq + b) : (vq + b) * nv + (vp + a);
                        S[idx] = to_f(real(S[idx]) - ws[a] * Wq[b]);
                    }
            }
        }
    }
}

/* In-place LDL^T of a symmetric n x n matrix whose upper triangle is filled.
 * On return the strict lower triangle holds L (unit diagonal), d[j] = D_j and
 * inv_d[j] = 1 / D_j. tmp is n floats of scratch.
 * Returns 0, or -1 if a pivot is not positive/finite (matrix not positive definite). */
inline int ldlt_factor(int n, float *A, float *d, float *inv_d, float *tmp)
{
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++) A[i * n + j] = A[j * n + i];
    for (int j = 0; j < n; j++) {
        // tmp[k] = L_jk D_k
        real dj = A[j * n + j];
        for (int k = 0; k < j; k++) {
            const real ljk = A[j * n + k];
            const real t = ljk * d[k];
            tmp[k] = to_f(t);
            dj -= ljk * t;
        }
        if (!(dj > real(0.0f)) || !is_finite(dj)) return -1;
        const real id = real(1.0f) / dj;
        d[j] = to_f(dj);
        inv_d[j] = to_f(id);
        for (int i = j + 1; i < n; i++) {
            real s = A[i * n + j];
            for (int k = 0; k < j; k++) s -= real(A[i * n + k]) * tmp[k];
            A[i * n + j] = to_f(s * id);
        }
    }
    return 0;
}

/* Solve (L D L^T) x = b in place (x overwrites b). */
inline void ldlt_solve(int n, const float *A, const float *inv_d, float *b)
{
    for (int i = 0; i < n; i++) {
        real s = b[i];
        for (int k = 0; k < i; k++) s -= real(A[i * n + k]) * b[k];
        b[i] = to_f(s);
    }
    for (int i = 0; i < n; i++) b[i] = to_f(real(b[i]) * inv_d[i]);
    for (int i = n - 1; i >= 0; i--) {
        real s = b[i];
        for (int k = i + 1; k < n; k++) s -= real(A[k * n + i]) * b[k];
        b[i] = to_f(s);
    }
}

/* LDL^T restricted to the envelope: row i of the lower triangle is structurally zero left
 * of column first[i] (first[i] <= i), and fill stays inside the envelope. Same result as
 * ldlt_factor; the ops skipped are those with a zero factor. */
inline int ldlt_factor_env(int n, float *A, const int *first, float *d, float *inv_d, float *tmp)
{
    for (int i = 0; i < n; i++)
        for (int j = first[i]; j < i; j++) A[i * n + j] = A[j * n + i];
    for (int j = 0; j < n; j++) {
        const int fj = first[j];
        real dj = A[j * n + j];
        for (int k = fj; k < j; k++) {
            const real ljk = A[j * n + k];
            const real t = ljk * d[k];
            tmp[k] = to_f(t);
            dj -= ljk * t;
        }
        if (!(dj > real(0.0f)) || !is_finite(dj)) return -1;
        const real id = real(1.0f) / dj;
        d[j] = to_f(dj);
        inv_d[j] = to_f(id);
        for (int i = j + 1; i < n; i++) {
            const int fi = first[i];
            if (fi > j) continue;
            real s = A[i * n + j];
            for (int k = fi > fj ? fi : fj; k < j; k++) s -= real(A[i * n + k]) * tmp[k];
            A[i * n + j] = to_f(s * id);
        }
    }
    return 0;
}

inline void ldlt_solve_env(int n, const float *A, const int *first, const float *inv_d, float *b)
{
    for (int i = 0; i < n; i++) {
        real s = b[i];
        for (int k = first[i]; k < i; k++) s -= real(A[i * n + k]) * b[k];
        b[i] = to_f(s);
    }
    for (int i = 0; i < n; i++) b[i] = to_f(real(b[i]) * inv_d[i]);
    for (int i = n - 1; i >= 0; i--) {
        real s = b[i];
        for (int k = i + 1; k < n; k++)
            if (first[k] <= i) s -= real(A[k * n + i]) * b[k];
        b[i] = to_f(s);
    }
}

/* Point back-substitution: d_rho = -(bp + sum_p W_p^T dc_p) * inv. */
inline float point_backsub(int n, int vh, const int *vt, const float *wh, const float *wt,
                           float inv, float bp, const float *dc)
{
    real s = bp;
    if (vh >= 0)
        for (int a = 0; a < 6; a++) s += real(wh[a]) * dc[vh + a];
    for (int i = 0; i < n; i++) {
        if (vt[i] < 0) continue;
        for (int a = 0; a < 6; a++) s += real(wt[6 * i + a]) * dc[vt[i] + a];
    }
    return to_f(-(s * inv));
}

/* R <- Exp(w) R (Rodrigues), R row-major 3x3. */
inline void rotate_left(const float *w, float *R)
{
    const real wx = w[0], wy = w[1], wz = w[2];
    const real th2 = wx * wx + wy * wy + wz * wz;
    const bool small = th2 < real(1e-8f);
    const real th = vsqrt(vselect(small, real(1.0f), th2));
    // A = sin(th)/th, B = (1 - cos(th))/th^2, series for small angles
    const real A = vselect(small, real(1.0f) - th2 * real(1.0f / 6.0f), vsin(th) / th);
    const real B = vselect(small, real(0.5f) - th2 * real(1.0f / 24.0f), (real(1.0f) - vcos(th)) / th2);
    // E = I + A K + B K^2, K = [w]x
    const real E00 = real(1.0f) - B * (wy * wy + wz * wz), E11 = real(1.0f) - B * (wx * wx + wz * wz),
               E22 = real(1.0f) - B * (wx * wx + wy * wy);
    const real bxy = B * wx * wy, bxz = B * wx * wz, byz = B * wy * wz;
    const real E01 = bxy - A * wz, E10 = bxy + A * wz;
    const real E02 = bxz + A * wy, E20 = bxz - A * wy;
    const real E12 = byz - A * wx, E21 = byz + A * wx;
    real out[9];
    for (int c = 0; c < 3; c++) {
        const real r0 = R[c], r1 = R[3 + c], r2 = R[6 + c];
        out[c] = E00 * r0 + E01 * r1 + E02 * r2;
        out[3 + c] = E10 * r0 + E11 * r1 + E12 * r2;
        out[6 + c] = E20 * r0 + E21 * r1 + E22 * r2;
    }
    for (int k = 0; k < 9; k++) R[k] = to_f(out[k]);
}

}  // namespace kern
}  // namespace vio

#endif
