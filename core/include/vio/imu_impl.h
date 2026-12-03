/* IMU preintegration and factor kernels, templated on the compute type T.
 *
 * The core instantiates T = vio::real (float, or the counting wrapper); unit tests also
 * instantiate T = double on vio::imu::PreintT<double> as a reference. See vio/imu.h for
 * conventions. Header-only on purpose: one code path for both precisions.
 */
#ifndef VIO_IMU_IMPL_H
#define VIO_IMU_IMPL_H

#include "vio/imu.h"
#include "vio/real.h"

namespace vio {
namespace imu {

template <class S>
struct PreintT {
    VIO_IMU_PREINT_FIELDS(S)
};

// Value stored back into a float/double field.
template <class T>
inline T raw(T x) { return x; }
#ifdef VIO_OPCOUNT
inline float raw(cfloat x) { return x.v; }
#endif

// ---- small 3x3 helpers (row-major) ------------------------------------------------
template <class T>
inline void skew(const T *w, T *M)
{
    M[0] = T(0.0f); M[1] = -w[2];    M[2] = w[1];
    M[3] = w[2];    M[4] = T(0.0f);  M[5] = -w[0];
    M[6] = -w[1];   M[7] = w[0];     M[8] = T(0.0f);
}
template <class T>
inline void eye(T *M)
{
    for (int i = 0; i < 9; i++) M[i] = T((i % 4 == 0) ? 1.0f : 0.0f);
}
template <class T>
inline void mm(const T *A, const T *B, T *C)  // C = A B
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
}
template <class T>
inline void mtm(const T *A, const T *B, T *C)  // C = A^T B
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) C[3 * i + j] = A[i] * B[j] + A[3 + i] * B[3 + j] + A[6 + i] * B[6 + j];
}
template <class T>
inline void mmt(const T *A, const T *B, T *C)  // C = A B^T
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            C[3 * i + j] = A[3 * i] * B[3 * j] + A[3 * i + 1] * B[3 * j + 1] + A[3 * i + 2] * B[3 * j + 2];
}
template <class T>
inline void mv(const T *A, const T *x, T *y)  // y = A x
{
    for (int i = 0; i < 3; i++) y[i] = A[3 * i] * x[0] + A[3 * i + 1] * x[1] + A[3 * i + 2] * x[2];
}
template <class T>
inline void mtv(const T *A, const T *x, T *y)  // y = A^T x
{
    for (int i = 0; i < 3; i++) y[i] = A[i] * x[0] + A[3 + i] * x[1] + A[6 + i] * x[2];
}

// ---- SO(3) -------------------------------------------------------------------------
// Coefficients of Exp / Jr / Jr^-1 in forms that stay accurate in float near 0:
//   Exp(w)   = I + a [w] + b [w]^2,      a = sin t / t, b = (1 - cos t) / t^2 = 2 sin^2(t/2) / t^2
//   Jr(w)    = I - b [w] + c [w]^2,      c = (t - sin t) / t^3
//   Jr^-1(w) = I + [w]/2 + d [w]^2,      d = 1/t^2 - (1 + cos t) / (2 t sin t)
template <class T>
inline void so3_coeffs(const T *w, T &a, T &b, T &c, T &d)
{
    const T t2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    if (t2 < T(1e-4f)) {  // t < 0.01: series (relative error < 1e-9)
        a = T(1.0f) - t2 * T(1.0f / 6.0f);
        b = T(0.5f) - t2 * T(1.0f / 24.0f);
        c = T(1.0f / 6.0f) - t2 * T(1.0f / 120.0f);
        d = T(1.0f / 12.0f) + t2 * T(1.0f / 720.0f);
        return;
    }
    const T t = vsqrt(t2);
    const T s = vsin(t), co = vcos(t), sh = vsin(T(0.5f) * t);
    a = s / t;
    b = T(2.0f) * sh * sh / t2;
    c = (t - s) / (t2 * t);
    d = T(1.0f) / t2 - (T(1.0f) + co) / (T(2.0f) * t * s);
}
// M = I + p [w] + q [w]^2
template <class T>
inline void so3_poly(const T *w, T p, T q, T *M)
{
    T W[9], W2[9];
    skew(w, W);
    mm(W, W, W2);
    for (int i = 0; i < 9; i++) M[i] = T((i % 4 == 0) ? 1.0f : 0.0f) + p * W[i] + q * W2[i];
}
template <class T>
inline void so3_exp(const T *w, T *R)
{
    T a, b, c, d;
    so3_coeffs(w, a, b, c, d);
    so3_poly(w, a, b, R);
}
template <class T>
inline void so3_jr(const T *w, T *J)
{
    T a, b, c, d;
    so3_coeffs(w, a, b, c, d);
    so3_poly(w, -b, c, J);
}
template <class T>
inline void so3_jr_inv(const T *w, T *J)
{
    T a, b, c, d;
    so3_coeffs(w, a, b, c, d);
    so3_poly(w, T(0.5f), d, J);
}
// Log for rotations away from pi (residuals near identity).
template <class T>
inline void so3_log(const T *R, T *w)
{
    const T v[3] = {T(0.5f) * (R[7] - R[5]), T(0.5f) * (R[2] - R[6]), T(0.5f) * (R[3] - R[1])};
    const T s2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const T co = T(0.5f) * (R[0] + R[4] + R[8] - T(1.0f));
    T k = T(1.0f) + s2 * T(1.0f / 6.0f);  // t / sin t, series for small angles
    if (s2 >= T(1e-4f)) {
        const T s = vsqrt(s2);
        k = vatan2(s, co) / s;
    }
    for (int i = 0; i < 3; i++) w[i] = k * v[i];
}

// ---- preintegration ---------------------------------------------------------------
template <class T, class P, class A>
void preint_reset(P &p, const A *ba, const A *bg, const ImuNoise &n, const A *acc0, const A *gyr0)
{
    p.dt = 0;
    for (int i = 0; i < 9; i++) {
        const bool d = (i % 4 == 0);
        p.dR[i] = d ? 1 : 0;
        p.J_R_bg[i] = p.J_v_ba[i] = p.J_v_bg[i] = p.J_p_ba[i] = p.J_p_bg[i] = 0;
    }
    for (int i = 0; i < 81; i++) p.cov[i] = p.Linv[i] = 0;
    for (int i = 0; i < 3; i++) {
        p.dv[i] = p.dp[i] = 0;
        p.ba[i] = ba[i];
        p.bg[i] = bg[i];
        p.acc_prev[i] = acc0[i];
        p.gyr_prev[i] = gyr0[i];
    }
    p.acc_n = n.acc_n;
    p.gyr_n = n.gyr_n;
    p.acc_w = n.acc_w;
    p.gyr_w = n.gyr_w;
    p.num_samples = 0;
    p.finalized = 0;
}

template <class T, class P, class A>
void preint_add(P &p, const A *acc, const A *gyr, A dt_in)
{
    const T dt = dt_in, h = T(0.5f), dt2 = dt * dt;
    T w[3], a[3], wdt[3];
    for (int i = 0; i < 3; i++) {
        w[i] = h * (T(p.gyr_prev[i]) + T(gyr[i])) - T(p.bg[i]);
        a[i] = h * (T(p.acc_prev[i]) + T(acc[i])) - T(p.ba[i]);
        wdt[i] = w[i] * dt;
    }
    // rotation at the middle of the interval: the averaged acceleration is rotated by
    // R_m = dR Exp(w dt / 2) (midpoint), so the step error stays O(dt^2) under rotation
    T R[9], E[9], Jr1[9], Eh[9], Jrh[9], Rm[9], Ra[3], Ax[9], RAx[9], wh[3];
    for (int i = 0; i < 9; i++) R[i] = p.dR[i];
    for (int i = 0; i < 3; i++) wh[i] = h * wdt[i];
    so3_exp(wdt, E);
    so3_jr(wdt, Jr1);
    so3_exp(wh, Eh);
    so3_jr(wh, Jrh);
    mm(R, Eh, Rm);
    mv(Rm, a, Ra);
    skew(a, Ax);
    mm(Rm, Ax, RAx);  // R_m [a]x
    T EhT[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) EhT[3 * i + j] = Eh[3 * j + i];
    T RAxE[9];
    mm(RAx, EhT, RAxE);  // R_m [a]x Eh^T: sensitivity of R_m a to dtheta
    // bias Jacobians, from the old dR / J values
    {
        T Jvba[9], Jvbg[9], Jrbg[9], Jm[9], tmp[9];
        for (int i = 0; i < 9; i++) {
            Jvba[i] = p.J_v_ba[i];
            Jvbg[i] = p.J_v_bg[i];
            Jrbg[i] = p.J_R_bg[i];
        }
        mtm(Eh, Jrbg, Jm);  // J of R_m w.r.t. b_g: Eh^T J_R_bg - Jr(w dt / 2) dt / 2
        for (int i = 0; i < 9; i++) Jm[i] = Jm[i] - Jrh[i] * h * dt;
        mm(RAx, Jm, tmp);  // R_m [a]x J_Rm_bg
        for (int i = 0; i < 9; i++) {
            p.J_p_ba[i] = raw(T(p.J_p_ba[i]) + Jvba[i] * dt - h * Rm[i] * dt2);
            p.J_p_bg[i] = raw(T(p.J_p_bg[i]) + Jvbg[i] * dt - h * tmp[i] * dt2);
            p.J_v_ba[i] = raw(Jvba[i] - Rm[i] * dt);
            p.J_v_bg[i] = raw(Jvbg[i] - tmp[i] * dt);
        }
    }
    {
        T Jrbg[9], tmp[9];
        for (int i = 0; i < 9; i++) Jrbg[i] = p.J_R_bg[i];
        mtm(E, Jrbg, tmp);
        for (int i = 0; i < 9; i++) p.J_R_bg[i] = raw(tmp[i] - Jr1[i] * dt);
    }
    // covariance of [theta, v, p]: cov <- A cov A^T + Q with the block structure of
    //   A = [E^T 0 0; Mv I 0; h dt Mv  dt I  I],  Mv = -R_m [a]x Eh^T dt
    // (10 3x3 products instead of two dense 9x9 products).
    {
        T C[3][3][9];  // C[a][b] = 3x3 block (a, b) of cov
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) C[a][b][3 * i + j] = p.cov[9 * (3 * a + i) + 3 * b + j];
        T Mv[9], MvT[9], X[3][3][9], Y[9];
        for (int i = 0; i < 9; i++) Mv[i] = -RAxE[i] * dt;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) MvT[3 * i + j] = Mv[3 * j + i];
        const T hdt = h * dt;
        // X = A cov
        for (int b = 0; b < 3; b++) {
            mtm(E, C[0][b], X[0][b]);
            mm(Mv, C[0][b], Y);
            for (int i = 0; i < 9; i++) {
                X[1][b][i] = Y[i] + C[1][b][i];
                X[2][b][i] = hdt * Y[i] + dt * C[1][b][i] + C[2][b][i];
            }
        }
        // Q = X A^T: Q_i0 = X_i0 E, Q_i1 = X_i0 Mv^T + X_i1, Q_i2 = h dt X_i0 Mv^T + dt X_i1 + X_i2
        T Q[3][3][9], Z[9];
        mm(X[0][0], E, Q[0][0]);
        mm(X[0][0], MvT, Z);
        for (int i = 0; i < 9; i++) {
            Q[0][1][i] = Z[i] + X[0][1][i];
            Q[0][2][i] = hdt * Z[i] + dt * X[0][1][i] + X[0][2][i];
        }
        mm(X[1][0], MvT, Z);
        for (int i = 0; i < 9; i++) {
            Q[1][1][i] = Z[i] + X[1][1][i];
            Q[1][2][i] = hdt * Z[i] + dt * X[1][1][i] + X[1][2][i];
        }
        mm(X[2][0], MvT, Z);
        for (int i = 0; i < 9; i++) Q[2][2][i] = hdt * Z[i] + dt * X[2][1][i] + X[2][2][i];
        // noise: theta Jr Jr^T qg; v/p from B_a = [dR dt; dR dt^2/2] (dR dR^T = I)
        const T qg = T(p.gyr_n) * T(p.gyr_n) * dt, qa = T(p.acc_n) * T(p.acc_n) * dt;
        T JJ[9];
        mmt(Jr1, Jr1, JJ);
        const T qvp = h * dt * qa, qpp = T(0.25f) * dt2 * qa;
        for (int i = 0; i < 3; i++) {
            const int d = 4 * i;
            for (int j = 0; j < 3; j++) Q[0][0][3 * i + j] = Q[0][0][3 * i + j] + JJ[3 * i + j] * qg;
            Q[1][1][d] = Q[1][1][d] + qa;
            Q[1][2][d] = Q[1][2][d] + qvp;
            Q[2][2][d] = Q[2][2][d] + qpp;
        }
        // upper blocks are computed; the diagonal blocks are symmetrized, the lower copied
        for (int a = 0; a < 3; a++)
            for (int b = a; b < 3; b++)
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) {
                        const int r = 3 * a + i, c = 3 * b + j;
                        if (a == b && j < i) continue;
                        const T v = Q[a][b][3 * i + j];
                        p.cov[9 * r + c] = raw(v);
                        p.cov[9 * c + r] = raw(v);
                    }
    }
    // state
    for (int i = 0; i < 3; i++) {
        p.dp[i] = raw(T(p.dp[i]) + T(p.dv[i]) * dt + h * Ra[i] * dt2);
        p.dv[i] = raw(T(p.dv[i]) + Ra[i] * dt);
    }
    T Rn[9];
    mm(R, E, Rn);
    for (int i = 0; i < 9; i++) p.dR[i] = raw(Rn[i]);
    p.dt = raw(T(p.dt) + dt);
    for (int i = 0; i < 3; i++) {
        p.acc_prev[i] = acc[i];
        p.gyr_prev[i] = gyr[i];
    }
    p.num_samples++;
    p.finalized = 0;
}

// Linv = L^-1 with cov = L L^T. Returns -1 if cov is not positive definite.
template <class T, class P>
int preint_finalize(P &p)
{
    T L[81], Li[81];
    for (int i = 0; i < 81; i++) L[i] = Li[i] = T(0.0f);
    for (int j = 0; j < 9; j++) {
        T d = p.cov[9 * j + j];
        for (int k = 0; k < j; k++) d -= L[9 * j + k] * L[9 * j + k];
        if (!(d > T(0.0f))) return -1;
        const T ljj = vsqrt(d), inv = T(1.0f) / ljj;
        L[9 * j + j] = ljj;
        for (int i = j + 1; i < 9; i++) {
            T s = p.cov[9 * i + j];
            for (int k = 0; k < j; k++) s -= L[9 * i + k] * L[9 * j + k];
            L[9 * i + j] = s * inv;
        }
    }
    for (int j = 0; j < 9; j++) {  // forward substitution, column j of L^-1
        Li[9 * j + j] = T(1.0f) / L[9 * j + j];
        for (int i = j + 1; i < 9; i++) {
            T s = T(0.0f);
            for (int k = j; k < i; k++) s += L[9 * i + k] * Li[9 * k + j];
            Li[9 * i + j] = -s / L[9 * i + i];
        }
    }
    for (int i = 0; i < 81; i++) p.Linv[i] = raw(Li[i]);
    p.finalized = 1;
    return 0;
}

// ---- factor -----------------------------------------------------------------------
// State of one keyframe as the BA stores it: camera pose world->camera (R_cw, t_cw),
// world velocity of the body, biases.
template <class V>
struct KfState {
    const V *Rcw, *tcw, *v, *ba, *bg;
};

// Whitened residual r[15] and, if J != nullptr, its Jacobian J[15 x 30] (row-major) with
// columns [w_i, dt_i, v_i, ba_i, bg_i, w_j, dt_j, v_j, ba_j, bg_j], where (w, dt) is the
// BA camera pose update R_cw <- Exp(w) R_cw, t_cw <- t_cw + dt.
template <class T, class P, class V>
void factor_eval(const P &pre, const KfState<V> &si, const KfState<V> &sj, const V *Rbc_in, const V *pbc_in,
                 const V *G_in, T *r, T *J)
{
    const T h = T(0.5f), dt = pre.dt;
    T Rbc[9], pcb[3], G[3];
    {
        T pbc[3];
        for (int i = 0; i < 9; i++) Rbc[i] = Rbc_in[i];
        for (int i = 0; i < 3; i++) {
            pbc[i] = pbc_in[i];
            G[i] = G_in[i];
        }
        mtv(Rbc, pbc, pcb);
        for (int i = 0; i < 3; i++) pcb[i] = -pcb[i];
    }
    // body poses: R_wb = R_cw^T R_bc^T, p_wb = R_cw^T (p_cb - t_cw)
    T Rwc[2][9], Rwb[2][9], pwb[2][3], x[2][3];
    const KfState<V> *st[2] = {&si, &sj};
    for (int k = 0; k < 2; k++) {
        T Rcw[9];
        for (int i = 0; i < 9; i++) Rcw[i] = st[k]->Rcw[i];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) Rwc[k][3 * i + j] = Rcw[3 * j + i];
        mmt(Rwc[k], Rbc, Rwb[k]);
        for (int i = 0; i < 3; i++) x[k][i] = pcb[i] - T(st[k]->tcw[i]);
        mv(Rwc[k], x[k], pwb[k]);
    }
    T vi[3], vj[3], dba[3], dbg[3];
    for (int i = 0; i < 3; i++) {
        vi[i] = si.v[i];
        vj[i] = sj.v[i];
        dba[i] = T(si.ba[i]) - T(pre.ba[i]);
        dbg[i] = T(si.bg[i]) - T(pre.bg[i]);
    }
    T JRbg[9], Jvba[9], Jvbg[9], Jpba[9], Jpbg[9], dR[9];
    for (int i = 0; i < 9; i++) {
        JRbg[i] = pre.J_R_bg[i];
        Jvba[i] = pre.J_v_ba[i];
        Jvbg[i] = pre.J_v_bg[i];
        Jpba[i] = pre.J_p_ba[i];
        Jpbg[i] = pre.J_p_bg[i];
        dR[i] = pre.dR[i];
    }
    // corrected preintegration
    T phi[3], Eb[9], dRc[9], dvc[3], dpc[3];
    mv(JRbg, dbg, phi);
    so3_exp(phi, Eb);
    mm(dR, Eb, dRc);
    {
        T t1[3], t2[3], t3[3], t4[3];
        mv(Jvba, dba, t1);
        mv(Jvbg, dbg, t2);
        mv(Jpba, dba, t3);
        mv(Jpbg, dbg, t4);
        for (int i = 0; i < 3; i++) {
            dvc[i] = T(pre.dv[i]) + t1[i] + t2[i];
            dpc[i] = T(pre.dp[i]) + t3[i] + t4[i];
        }
    }
    // residuals (unwhitened): [theta, v, p, ba, bg]
    T e[15], RiRj[9], Em[9], av[3], ap[3], Ria_v[3], Ria_p[3];
    mtm(Rwb[0], Rwb[1], RiRj);
    mtm(dRc, RiRj, Em);
    so3_log(Em, e);
    for (int i = 0; i < 3; i++) {
        av[i] = vj[i] - vi[i] + G[i] * dt;
        ap[i] = pwb[1][i] - pwb[0][i] - vi[i] * dt + h * G[i] * dt * dt;
    }
    mtv(Rwb[0], av, Ria_v);
    mtv(Rwb[0], ap, Ria_p);
    for (int i = 0; i < 3; i++) {
        e[3 + i] = Ria_v[i] - dvc[i];
        e[6 + i] = Ria_p[i] - dpc[i];
        e[9 + i] = T(sj.ba[i]) - T(si.ba[i]);
        e[12 + i] = T(sj.bg[i]) - T(si.bg[i]);
    }
    const T wa = T(1.0f) / (T(pre.acc_w) * vsqrt(dt)), wg = T(1.0f) / (T(pre.gyr_w) * vsqrt(dt));
    for (int i = 0; i < 9; i++) {
        T s = T(0.0f);
        for (int k = 0; k <= i; k++) s += T(pre.Linv[9 * i + k]) * e[k];
        r[i] = s;
    }
    for (int i = 0; i < 3; i++) {
        r[9 + i] = wa * e[9 + i];
        r[12 + i] = wg * e[12 + i];
    }
    if (!J) return;

    // body Jacobian Jb[15 x 30], columns [phi_i, p_i, v_i, ba_i, bg_i, phi_j, p_j, ...]
    T Jb[15 * 30];
    for (int i = 0; i < 15 * 30; i++) Jb[i] = T(0.0f);
    auto put = [&](int row, int col, const T *M, T sgn) {
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) Jb[30 * (row + a) + col + b] = sgn * M[3 * a + b];
    };
    T Jri[9], RjRi[9], t9[9], t9b[9];
    so3_jr_inv(e, Jri);
    mtm(Rwb[1], Rwb[0], RjRi);
    mm(Jri, RjRi, t9);
    put(0, 0, t9, T(-1.0f));  // dtheta/dphi_i
    put(0, 15, Jri, T(1.0f));  // dtheta/dphi_j
    {
        T Ee[9], Jrphi[9], EtJr[9];
        so3_exp(e, Ee);
        so3_jr(phi, Jrphi);
        mtm(Ee, Jrphi, EtJr);
        mm(EtJr, JRbg, t9b);
        mm(Jri, t9b, t9);
        put(0, 12, t9, T(-1.0f));  // dtheta/dbg_i
    }
    T Sk[9], Rit[9];
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++) Rit[3 * a + b] = Rwb[0][3 * b + a];
    skew(Ria_v, Sk);
    put(3, 0, Sk, T(1.0f));     // dv/dphi_i
    put(3, 6, Rit, T(-1.0f));   // dv/dv_i
    put(3, 21, Rit, T(1.0f));   // dv/dv_j
    put(3, 9, Jvba, T(-1.0f));  // dv/dba_i
    put(3, 12, Jvbg, T(-1.0f)); // dv/dbg_i
    skew(Ria_p, Sk);
    put(6, 0, Sk, T(1.0f));     // dp/dphi_i
    put(6, 3, Rit, T(-1.0f));   // dp/dp_i
    put(6, 18, Rit, T(1.0f));   // dp/dp_j
    for (int i = 0; i < 9; i++) t9[i] = Rit[i] * dt;
    put(6, 6, t9, T(-1.0f));    // dp/dv_i
    put(6, 9, Jpba, T(-1.0f));  // dp/dba_i
    put(6, 12, Jpbg, T(-1.0f)); // dp/dbg_i
    for (int a = 0; a < 3; a++) {
        Jb[30 * (9 + a) + 9 + a] = T(-1.0f);
        Jb[30 * (9 + a) + 24 + a] = T(1.0f);
        Jb[30 * (12 + a) + 12 + a] = T(-1.0f);
        Jb[30 * (12 + a) + 27 + a] = T(1.0f);
    }
    // camera pose columns: [phi; dp_wb] = [[-R_bc, 0], [R_wc [x]x, -R_wc]] [w; dt]
    T Jc[15 * 30];
    for (int i = 0; i < 15 * 30; i++) Jc[i] = Jb[i];
    for (int k = 0; k < 2; k++) {
        const int c0 = 15 * k;
        T X[9], RX[9];
        skew(x[k], X);
        mm(Rwc[k], X, RX);
        for (int row = 0; row < 15; row++) {
            const T *jp = Jb + 30 * row + c0, *jq = Jb + 30 * row + c0 + 3;
            for (int b = 0; b < 3; b++) {
                T sw = T(0.0f), st_ = T(0.0f);
                for (int a = 0; a < 3; a++) {
                    sw += -jp[a] * Rbc[3 * a + b] + jq[a] * RX[3 * a + b];
                    st_ += -jq[a] * Rwc[k][3 * a + b];
                }
                Jc[30 * row + c0 + b] = sw;
                Jc[30 * row + c0 + 3 + b] = st_;
            }
        }
    }
    // whitening
    for (int col = 0; col < 30; col++) {
        for (int i = 8; i >= 0; i--) {
            T s = T(0.0f);
            for (int k = 0; k <= i; k++) s += T(pre.Linv[9 * i + k]) * Jc[30 * k + col];
            J[30 * i + col] = s;
        }
        for (int i = 0; i < 3; i++) {
            J[30 * (9 + i) + col] = wa * Jc[30 * (9 + i) + col];
            J[30 * (12 + i) + col] = wg * Jc[30 * (12 + i) + col];
        }
    }
}

}  // namespace imu
}  // namespace vio

#endif
