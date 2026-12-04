// P3P (Lambda Twist), PnP RANSAC and acceptance gate (relocalization core). Written from
// Persson & Nordberg, "Lambda Twist: An Accurate Fast Robust Perspective Three Point (P3P)
// Solver" (ECCV 2018) and the RANSAC / MSAC literature; no external code.
#include "vio/pnp.h"

#include <math.h>
#include <string.h>

#include "vio/opcount.h"
#include "vio/pose_only.h"
#include "vio/real.h"

using vio::PhaseScope;
using vio::real;
using vio::to_f;
using vio::vabs;
using vio::vsqrt;

namespace {

inline float fa(real x) { return fabsf(to_f(x)); }

real dot3(const real *a, const real *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void cross3(const real *a, const real *b, real *c)
{
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

void sub3(const real *a, const real *b, real *c)
{
    c[0] = a[0] - b[0];
    c[1] = a[1] - b[1];
    c[2] = a[2] - b[2];
}

void scale3(real *a, real s)
{
    a[0] = a[0] * s;
    a[1] = a[1] * s;
    a[2] = a[2] * s;
}

real det3(const real *M)
{
    return M[0] * (M[4] * M[8] - M[5] * M[7]) - M[1] * (M[3] * M[8] - M[5] * M[6]) + M[2] * (M[3] * M[7] - M[4] * M[6]);
}

// quadratic form a^T M b, M symmetric 3x3
real qform(const real *M, const real *a, const real *b)
{
    real Mb[3];
    for (int i = 0; i < 3; i++) Mb[i] = M[3 * i] * b[0] + M[3 * i + 1] * b[1] + M[3 * i + 2] * b[2];
    return dot3(a, Mb);
}

// One real root of c3 x^3 + c2 x^2 + c1 x + c0 (|c3| not small against the rest), polished by
// Newton. With three real roots the one nearest zero is taken: the degenerate conic then stays
// closest to the leading pencil member, which the caller pairs with the farther member.
real cubic_root(real c3, real c2, real c1, real c0)
{
    const real a = c2 / c3, b = c1 / c3, c = c0 / c3;
    const real Q = (a * a - real(3.0f) * b) * real(1.0f / 9.0f);
    const real Rr = (real(2.0f) * a * a * a - real(9.0f) * a * b + real(27.0f) * c) * real(1.0f / 54.0f);
    const real Q3 = Q * Q * Q, R2 = Rr * Rr;
    const real a3 = a * real(1.0f / 3.0f);
    real x;
    if (to_f(R2) < to_f(Q3)) {  // three real roots (Q > 0)
        const real sq = vsqrt(Q);
        real ct = Rr / (sq * sq * sq);
        if (to_f(ct) > 1.0f) ct = real(1.0f);
        if (to_f(ct) < -1.0f) ct = real(-1.0f);
        const real th = vio::vatan2(vsqrt(real(1.0f) - ct * ct), ct) * real(1.0f / 3.0f);
        const real m2 = real(-2.0f) * sq;
        const real x0 = m2 * vio::vcos(th) - a3;
        const real x1 = m2 * vio::vcos(th + real(2.09439510f)) - a3;
        const real x2 = m2 * vio::vcos(th - real(2.09439510f)) - a3;
        x = x0;
        if (fa(x1) < fa(x)) x = x1;
        if (fa(x2) < fa(x)) x = x2;
    } else {
        const real s = vsqrt(R2 - Q3) + vabs(Rr);
        real A = vio::vcbrt(s);
        if (to_f(Rr) > 0.0f) A = -A;
        const real B = fa(A) > 0.0f ? Q / A : real(0.0f);
        x = A + B - a3;
    }
    for (int it = 0; it < 3; it++) {
        const real f = ((x + a) * x + b) * x + c;
        const real df = (real(3.0f) * x + real(2.0f) * a) * x + b;
        if (!(fa(df) > 1e-30f)) break;
        x = x - f / df;
    }
    return x;
}

// unit vector spanning the null space of a rank-2 symmetric 3x3 (largest cross of two rows);
// returns the squared norm of that cross product before normalization
real null_vec(const real *M, real *e)
{
    real c[3][3];
    cross3(M, M + 3, c[0]);
    cross3(M, M + 6, c[1]);
    cross3(M + 3, M + 6, c[2]);
    real best = dot3(c[0], c[0]);
    int k = 0;
    for (int i = 1; i < 3; i++) {
        const real n = dot3(c[i], c[i]);
        if (to_f(n) > to_f(best)) best = n, k = i;
    }
    if (!(to_f(best) > 0.0f)) {
        e[0] = real(1.0f), e[1] = real(0.0f), e[2] = real(0.0f);
        return best;
    }
    const real inv = real(1.0f) / vsqrt(best);
    for (int i = 0; i < 3; i++) e[i] = c[k][i] * inv;
    return best;
}

struct P3PCtx {
    real y[3][3], x[3][3];
    real a12, a13, a23, b12, b13, b23, kscale;
    real Xinv[9];  // inverse of [d12 d13 d12xd13] (columns)
    int count;
    real (*R)[9];
    real (*t)[3];
};

// depth ray w (direction of lambda) -> scaled, refined depths -> pose
void add_ray(P3PCtx &c, const real *w)
{
    if (c.count >= 4) return;
    const real q12 = w[0] * w[0] + w[1] * w[1] + c.b12 * w[0] * w[1];
    const real q13 = w[0] * w[0] + w[2] * w[2] + c.b13 * w[0] * w[2];
    const real q23 = w[1] * w[1] + w[2] * w[2] + c.b23 * w[1] * w[2];
    const real num = c.a12 * q12 + c.a13 * q13 + c.a23 * q23;
    const real den = q12 * q12 + q13 * q13 + q23 * q23;
    if (!(to_f(num) > 0.0f) || !(to_f(den) > 1e-30f)) return;
    real k = vsqrt(num / den);
    if (to_f(w[0] + w[1] + w[2]) < 0.0f) k = -k;
    real L[3] = {w[0] * k, w[1] * k, w[2] * k};
    if (!(to_f(L[0]) > 0.0f && to_f(L[1]) > 0.0f && to_f(L[2]) > 0.0f)) return;
    // Gauss-Newton on the three distance equations
    for (int it = 0; it < 5; it++) {
        const real r0 = L[0] * L[0] + L[1] * L[1] + c.b12 * L[0] * L[1] - c.a12;
        const real r1 = L[0] * L[0] + L[2] * L[2] + c.b13 * L[0] * L[2] - c.a13;
        const real r2 = L[1] * L[1] + L[2] * L[2] + c.b23 * L[1] * L[2] - c.a23;
        if (fa(r0) + fa(r1) + fa(r2) < 1e-7f) break;
        const real J[9] = {real(2.0f) * L[0] + c.b12 * L[1], real(2.0f) * L[1] + c.b12 * L[0], real(0.0f),
                           real(2.0f) * L[0] + c.b13 * L[2], real(0.0f), real(2.0f) * L[2] + c.b13 * L[0],
                           real(0.0f), real(2.0f) * L[1] + c.b23 * L[2], real(2.0f) * L[2] + c.b23 * L[1]};
        const real dJ = det3(J);
        if (!(fa(dJ) > 1e-12f)) break;
        const real id = real(1.0f) / dJ;
        // Cramer: solve J d = -r
        const real mr0 = -r0, mr1 = -r1, mr2 = -r2;
        const real M0[9] = {mr0, J[1], J[2], mr1, J[4], J[5], mr2, J[7], J[8]};
        const real M1[9] = {J[0], mr0, J[2], J[3], mr1, J[5], J[6], mr2, J[8]};
        const real M2[9] = {J[0], J[1], mr0, J[3], J[4], mr1, J[6], J[7], mr2};
        L[0] = L[0] + det3(M0) * id;
        L[1] = L[1] + det3(M1) * id;
        L[2] = L[2] + det3(M2) * id;
    }
    if (!(to_f(L[0]) > 0.0f && to_f(L[1]) > 0.0f && to_f(L[2]) > 0.0f)) return;
    {  // converged? (a ray from a clamped discriminant or a poor root may not be a solution)
        const real r0 = L[0] * L[0] + L[1] * L[1] + c.b12 * L[0] * L[1] - c.a12;
        const real r1 = L[0] * L[0] + L[2] * L[2] + c.b13 * L[0] * L[2] - c.a13;
        const real r2 = L[1] * L[1] + L[2] * L[2] + c.b23 * L[1] * L[2] - c.a23;
        if (fa(r0) + fa(r1) + fa(r2) > 1e-4f * (1.0f + to_f(c.a13) + to_f(c.a23))) return;
    }
    // camera points, then R = [Y12 Y13 Y12xY13] [d12 d13 d12xd13]^-1, t = Y1 - R x1
    real Y[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Y[i][j] = c.y[i][j] * L[i] * c.kscale;
    real cA[3], cB[3], cC[3];
    sub3(Y[0], Y[1], cA);
    sub3(Y[0], Y[2], cB);
    cross3(cA, cB, cC);
    real *R = c.R[c.count];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) R[3 * i + j] = cA[i] * c.Xinv[j] + cB[i] * c.Xinv[3 + j] + cC[i] * c.Xinv[6 + j];
    // re-orthonormalize the rows (noise leaves R slightly off SO(3))
    real *r0 = R, *r1 = R + 3, *r2 = R + 6;
    scale3(r0, real(1.0f) / vsqrt(dot3(r0, r0)));
    const real d01 = dot3(r0, r1);
    for (int i = 0; i < 3; i++) r1[i] = r1[i] - d01 * r0[i];
    scale3(r1, real(1.0f) / vsqrt(dot3(r1, r1)));
    cross3(r0, r1, r2);
    real *t = c.t[c.count];
    for (int i = 0; i < 3; i++) t[i] = Y[0][i] - (R[3 * i] * c.x[0][0] + R[3 * i + 1] * c.x[0][1] + R[3 * i + 2] * c.x[0][2]);
    c.count++;
}

// cut the plane through the origin with normal v with the conic C, add the rays
void cut_plane(P3PCtx &c, const real *v, const real *C)
{
    // basis of the plane: u1 = v x (axis least aligned with v), u2 = v x u1
    const float av[3] = {fa(v[0]), fa(v[1]), fa(v[2])};
    const int ax = av[0] <= av[1] && av[0] <= av[2] ? 0 : (av[1] <= av[2] ? 1 : 2);
    real e[3] = {real(0.0f), real(0.0f), real(0.0f)};
    e[ax] = real(1.0f);
    real u1[3], u2[3];
    cross3(v, e, u1);
    scale3(u1, real(1.0f) / vsqrt(dot3(u1, u1)));
    cross3(v, u1, u2);
    scale3(u2, real(1.0f) / vsqrt(dot3(u2, u2)));
    const real A = qform(C, u1, u1), B = qform(C, u1, u2), Cc = qform(C, u2, u2);
    real disc = B * B - A * Cc;
    // near a double root float32 cancellation (cubic root, D0) can push disc below zero although the
    // rays exist: such a disc is clamped to zero (double root) and Gauss-Newton on the depths snaps
    // onto the solution; rays that do not converge are dropped in add_ray
    const float tol = 0.5f * (to_f(B * B) + fabsf(to_f(A * Cc)));
    if (to_f(disc) < -tol) return;
    if (to_f(disc) < 0.0f) disc = real(0.0f);
    const real sq = vsqrt(disc);
    const real q = to_f(B) >= 0.0f ? -(B + sq) : -(B - sq);
    const bool dbl = !(to_f(sq) > 0.0f);
    real w[3];
    if (fa(A) >= fa(Cc)) {  // alpha / beta roots of A t^2 + 2 B t + Cc, beta = 1
        if (!(fa(A) > 0.0f)) return;
        const real t1 = q / A;
        for (int i = 0; i < 3; i++) w[i] = t1 * u1[i] + u2[i];
        add_ray(c, w);
        if (!dbl && fa(q) > 0.0f) {
            const real t2 = Cc / q;
            for (int i = 0; i < 3; i++) w[i] = t2 * u1[i] + u2[i];
            add_ray(c, w);
        }
    } else {  // beta / alpha roots of Cc s^2 + 2 B s + A, alpha = 1
        const real s1 = q / Cc;
        for (int i = 0; i < 3; i++) w[i] = u1[i] + s1 * u2[i];
        add_ray(c, w);
        if (!dbl && fa(q) > 0.0f) {
            const real s2 = A / q;
            for (int i = 0; i < 3; i++) w[i] = u1[i] + s2 * u2[i];
            add_ray(c, w);
        }
    }
}

int p3p_real(const real y[3][3], const real x[3][3], real R[4][9], real t[4][3])
{
    P3PCtx c;
    memcpy(c.y, y, sizeof(c.y));
    memcpy(c.x, x, sizeof(c.x));
    c.count = 0;
    c.R = R;
    c.t = t;
    real d12[3], d13[3], d23[3], nx[3];
    sub3(x[0], x[1], d12);
    sub3(x[0], x[2], d13);
    sub3(x[1], x[2], d23);
    const real A12 = dot3(d12, d12), A13 = dot3(d13, d13), A23 = dot3(d23, d23);
    cross3(d12, d13, nx);
    const real detX = dot3(nx, nx);  // = det [d12 d13 nx]
    if (!(to_f(detX) > 1e-8f * to_f(A12 * A13))) return 0;  // collinear world points
    // inverse of the column matrix [d12 d13 nx]: rows (d13 x nx, nx x d12, d12 x d13) / det
    const real idet = real(1.0f) / detX;
    cross3(d13, nx, c.Xinv);
    cross3(nx, d12, c.Xinv + 3);
    for (int i = 0; i < 3; i++) c.Xinv[6 + i] = nx[i];
    for (int i = 0; i < 9; i++) c.Xinv[i] = c.Xinv[i] * idet;
    // normalized distances (a12 = 1): depths come out in units of |d12|
    const real s = real(1.0f) / A12;
    c.kscale = vsqrt(A12);
    c.a12 = real(1.0f), c.a13 = A13 * s, c.a23 = A23 * s;
    c.b12 = real(-2.0f) * dot3(y[0], y[1]);
    c.b13 = real(-2.0f) * dot3(y[0], y[2]);
    c.b23 = real(-2.0f) * dot3(y[1], y[2]);
    const real a12 = c.a12, a13 = c.a13, a23 = c.a23, h12 = c.b12 * real(0.5f), h13 = c.b13 * real(0.5f),
               h23 = c.b23 * real(0.5f);
    // D1 = a13 M12 - a12 M13, D2 = a23 M13 - a13 M23 (M_ij: the quadric of equation ij)
    const real D1[9] = {a13 - a12, a13 * h12, -(a12 * h13), a13 * h12, a13, real(0.0f), -(a12 * h13), real(0.0f), -a12};
    const real D2[9] = {a23, real(0.0f), a23 * h13, real(0.0f), -a13, -(a13 * h23), a23 * h13, -(a13 * h23), a23 - a13};
    real Dp[9], Dm[9];
    for (int i = 0; i < 9; i++) Dp[i] = D1[i] + D2[i], Dm[i] = D1[i] - D2[i];
    const real c3 = det3(D2), c0 = det3(D1), p1 = det3(Dp), m1 = det3(Dm);
    const real c2 = (p1 + m1) * real(0.5f) - c0, c1 = (p1 - m1) * real(0.5f) - c3;
    real D0[9];
    const real *C;
    if (fa(c3) >= fa(c0)) {
        if (!(fa(c3) > 0.0f)) return 0;
        const real g = cubic_root(c3, c2, c1, c0);
        for (int i = 0; i < 9; i++) D0[i] = D1[i] + g * D2[i];
        C = fa(g) > 1.0f ? D1 : D2;
    } else {
        const real mu = cubic_root(c0, c1, c2, c3);
        for (int i = 0; i < 9; i++) D0[i] = mu * D1[i] + D2[i];
        C = fa(mu) > 1.0f ? D2 : D1;
    }
    // D0 = sigma1 e1 e1^T + sigma2 e2 e2^T (third eigenvalue 0, eigenvector e3)
    real e3[3];
    real fro = real(0.0f);
    for (int i = 0; i < 9; i++) fro = fro + D0[i] * D0[i];
    const real n3 = null_vec(D0, e3);
    const real T = D0[0] + D0[4] + D0[8];
    const real Mm = D0[0] * D0[4] - D0[1] * D0[1] + D0[0] * D0[8] - D0[2] * D0[2] + D0[4] * D0[8] - D0[5] * D0[5];
    if (!(to_f(n3) > 1e-12f * to_f(fro * fro))) {  // rank 1: D0 = sigma e e^T, one plane e^T L = 0
        int k = 0;
        real best = dot3(D0, D0);
        for (int i = 1; i < 3; i++) {
            const real nn = dot3(D0 + 3 * i, D0 + 3 * i);
            if (to_f(nn) > to_f(best)) best = nn, k = i;
        }
        real v[3] = {D0[3 * k], D0[3 * k + 1], D0[3 * k + 2]};
        cut_plane(c, v, C);
        return c.count;
    }
    if (to_f(Mm) > 1e-6f * to_f(T * T)) {  // definite on the complement of e3: L ~ e3 only
        add_ray(c, e3);
        return c.count;
    }
    real disc = T * T - real(4.0f) * Mm;
    if (to_f(disc) < 0.0f) disc = real(0.0f);
    const real sq = vsqrt(disc);
    real s1 = (T + sq) * real(0.5f), s2 = (T - sq) * real(0.5f);
    if (fa(s2) > fa(s1)) {
        const real tmp = s1;
        s1 = s2;
        s2 = tmp;
    }
    real Ms[9], e1[3], e2[3];
    for (int i = 0; i < 9; i++) Ms[i] = D0[i];
    Ms[0] = Ms[0] - s1, Ms[4] = Ms[4] - s1, Ms[8] = Ms[8] - s1;
    null_vec(Ms, e1);
    cross3(e3, e1, e2);
    const real r = -s2 / s1;
    if (!(to_f(r) > 1e-7f)) {  // sigma2 ~ 0: one plane e1^T L = 0
        cut_plane(c, e1, C);
        return c.count;
    }
    const real ss = vsqrt(r);
    real v[3];
    for (int i = 0; i < 3; i++) v[i] = e1[i] - ss * e2[i];
    cut_plane(c, v, C);
    for (int i = 0; i < 3; i++) v[i] = e1[i] + ss * e2[i];
    cut_plane(c, v, C);
    return c.count;
}

unsigned xorshift(unsigned &s)
{
    s ^= s << 13;
    s ^= s >> 17;
    s ^= s << 5;
    return s;
}

struct Hyp {
    real R[9], t[3];
    float c[3];  // camera centre in the world
    int support;
    float cost;
};

void centre_of(Hyp &h)
{
    for (int i = 0; i < 3; i++)
        h.c[i] = -(to_f(h.R[i]) * to_f(h.t[0]) + to_f(h.R[3 + i]) * to_f(h.t[1]) + to_f(h.R[6 + i]) * to_f(h.t[2]));
}

// distinctness of two hypotheses (control path, plain float)
bool distinct(const Hyp &a, const Hyp &b, float cos_rot, float dist2)
{
    float tr = 0.0f;
    for (int i = 0; i < 9; i++) tr += to_f(a.R[i]) * to_f(b.R[i]);
    const float cs = 0.5f * (tr - 1.0f);
    const float dx = a.c[0] - b.c[0], dy = a.c[1] - b.c[1], dz = a.c[2] - b.c[2];
    return cs < cos_rot || dx * dx + dy * dy + dz * dz > dist2;
}

struct Data {
    int n;
    const float *fx, *fy, *fz, *X, *Y, *Z;
};

// bearing error sin^2 of match i under (R, t); negative when the point is behind the camera
real err2(const Data &d, int i, const real *R, const real *t)
{
    const real X = real(d.X[i]), Y = real(d.Y[i]), Z = real(d.Z[i]);
    const real p0 = R[0] * X + R[1] * Y + R[2] * Z + t[0];
    const real p1 = R[3] * X + R[4] * Y + R[5] * Z + t[1];
    const real p2 = R[6] * X + R[7] * Y + R[8] * Z + t[2];
    const real dt = p0 * real(d.fx[i]) + p1 * real(d.fy[i]) + p2 * real(d.fz[i]);
    if (!(to_f(dt) > 0.0f)) return real(-1.0f);
    const real nn = p0 * p0 + p1 * p1 + p2 * p2;
    return real(1.0f) - dt * dt / nn;
}

// MSAC score over all matches; mark (optional) gets the inliers
int score(const Data &d, const real *R, const real *t, float thr2, float *cost, unsigned char *mark)
{
    int sup = 0;
    real cst = real(0.0f);
    const real T2 = real(thr2);
    for (int i = 0; i < d.n; i++) {
        const real e = err2(d, i, R, t);
        const bool in = to_f(e) >= 0.0f && to_f(e) < thr2;
        if (in) {
            sup++;
            cst = cst + e;
        } else {
            cst = cst + T2;
        }
        if (mark) mark[i] = in;
    }
    *cost = to_f(cst);
    return sup;
}

// Rotation R_t (camera <- gravity-aligned frame) with R_t e_z = up (unit world up in the camera
// frame); its yaw is arbitrary, the solver's yaw absorbs it.
void tilt_basis(const real *up_in, real *Rt)
{
    real up[3] = {up_in[0], up_in[1], up_in[2]};
    scale3(up, real(1.0f) / vsqrt(dot3(up, up)));
    const float au[3] = {fa(up[0]), fa(up[1]), fa(up[2])};
    const int ax = au[0] <= au[1] && au[0] <= au[2] ? 0 : (au[1] <= au[2] ? 1 : 2);
    real e[3] = {real(0.0f), real(0.0f), real(0.0f)};
    e[ax] = real(1.0f);
    real c0[3], c1[3];
    cross3(up, e, c1);
    scale3(c1, real(1.0f) / vsqrt(dot3(c1, c1)));
    cross3(c1, up, c0);
    for (int i = 0; i < 3; i++) Rt[3 * i] = c0[i], Rt[3 * i + 1] = c1[i], Rt[3 * i + 2] = up[i];
}

// Gravity-aligned 2-point absolute pose (4-DoF: yaw + position). g: bearings rotated into the
// gravity-aligned camera frame (g = R_tᵀ f), x: world points (z up). Unknowns c = cos(yaw),
// s = sin(yaw), t' with  g_i ~ Rz(yaw) x_i + t'.  Each match gives two linear equations
// u.(Rz x + t') = 0 for u spanning the plane orthogonal to g_i (well conditioned for any bearing,
// fisheye included): [a b u] [c s t'] = -u_z z. The 4x3 block of t' has a left null vector n
// (signed 3x3 minors); n eliminates t' and leaves one line a c + b s = d, cut with c^2 + s^2 = 1:
// up to 2 solutions, then t' from the least-squares normal equations. Written from the geometry
// (the known-vertical P2P of Kukelova et al. 2010 / Sweeney et al. 2014 solves the same problem).
int up2pt_real(const real g[2][3], const real x[2][3], real cs[2][2], real tp[2][3])
{
    real A[4][5], dd[4];
    for (int i = 0; i < 2; i++) {
        const real *v = g[i];
        const float av[3] = {fa(v[0]), fa(v[1]), fa(v[2])};
        const int ax = av[0] <= av[1] && av[0] <= av[2] ? 0 : (av[1] <= av[2] ? 1 : 2);
        real e[3] = {real(0.0f), real(0.0f), real(0.0f)};
        e[ax] = real(1.0f);
        real u[2][3];
        cross3(v, e, u[0]);
        scale3(u[0], real(1.0f) / vsqrt(dot3(u[0], u[0])));
        cross3(v, u[0], u[1]);
        scale3(u[1], real(1.0f) / vsqrt(dot3(u[1], u[1])));
        for (int k = 0; k < 2; k++) {
            real *row = A[2 * i + k];
            const real *w = u[k];
            row[0] = w[0] * x[i][0] + w[1] * x[i][1];
            row[1] = w[1] * x[i][0] - w[0] * x[i][1];
            row[2] = w[0], row[3] = w[1], row[4] = w[2];
            dd[2 * i + k] = -(w[2] * x[i][2]);
        }
    }
    // left null vector of the t' block: n_i = (-1)^i det(rows != i)
    real nv[4];
    for (int i = 0; i < 4; i++) {
        real M[9];
        int r = 0;
        for (int j = 0; j < 4; j++) {
            if (j == i) continue;
            M[3 * r] = A[j][2], M[3 * r + 1] = A[j][3], M[3 * r + 2] = A[j][4];
            r++;
        }
        const real dm = det3(M);
        nv[i] = (i & 1) ? -dm : dm;
    }
    const real al = nv[0] * A[0][0] + nv[1] * A[1][0] + nv[2] * A[2][0] + nv[3] * A[3][0];
    const real be = nv[0] * A[0][1] + nv[1] * A[1][1] + nv[2] * A[2][1] + nv[3] * A[3][1];
    const real ga = nv[0] * dd[0] + nv[1] * dd[1] + nv[2] * dd[2] + nv[3] * dd[3];
    const real r2 = al * al + be * be;
    if (!(to_f(r2) > 1e-20f)) return 0;
    real disc = r2 - ga * ga;
    if (to_f(disc) < -1e-3f * to_f(r2)) return 0;  // the line misses the unit circle (beyond noise)
    if (to_f(disc) < 0.0f) disc = real(0.0f);
    const real sq = vsqrt(disc), ir2 = real(1.0f) / r2;
    // normal equations of the t' block (shared by both solutions)
    real N[9];
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            N[3 * a + b] = A[0][2 + a] * A[0][2 + b] + A[1][2 + a] * A[1][2 + b] + A[2][2 + a] * A[2][2 + b] +
                           A[3][2 + a] * A[3][2 + b];
    const real dN = det3(N);
    if (!(fa(dN) > 1e-12f)) return 0;
    const real idN = real(1.0f) / dN;
    int ns = 0;
    for (int k = 0; k < 2; k++) {
        if (k == 1 && !(to_f(sq) > 0.0f)) break;  // double root
        const real sg = real(k == 0 ? 1.0f : -1.0f);
        const real c = (al * ga - sg * be * sq) * ir2, s = (be * ga + sg * al * sq) * ir2;
        real rhs[3] = {real(0.0f), real(0.0f), real(0.0f)};
        for (int j = 0; j < 4; j++) {
            const real res = dd[j] - A[j][0] * c - A[j][1] * s;
            for (int a = 0; a < 3; a++) rhs[a] = rhs[a] + A[j][2 + a] * res;
        }
        const real M0[9] = {rhs[0], N[1], N[2], rhs[1], N[4], N[5], rhs[2], N[7], N[8]};
        const real M1[9] = {N[0], rhs[0], N[2], N[3], rhs[1], N[5], N[6], rhs[2], N[8]};
        const real M2[9] = {N[0], N[1], rhs[0], N[3], N[4], rhs[1], N[6], N[7], rhs[2]};
        cs[ns][0] = c, cs[ns][1] = s;
        tp[ns][0] = det3(M0) * idN, tp[ns][1] = det3(M1) * idN, tp[ns][2] = det3(M2) * idN;
        ns++;
    }
    return ns;
}

const int kList = 8;

}  // namespace

extern "C" int vio_p3p(const float y[9], const float x[9], float R[4][9], float t[4][3])
{
    PhaseScope ps(VIO_PHASE_RELOC_PNP);
    real yy[3][3], xx[3][3], Rr[4][9], tr[4][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) yy[i][j] = real(y[3 * i + j]), xx[i][j] = real(x[3 * i + j]);
    const int ns = p3p_real(yy, xx, Rr, tr);
    for (int k = 0; k < ns; k++) {
        for (int i = 0; i < 9; i++) R[k][i] = to_f(Rr[k][i]);
        for (int i = 0; i < 3; i++) t[k][i] = to_f(tr[k][i]);
    }
    return ns;
}

extern "C" void vio_pnp_default_options(PnpOptions *o, float focal)
{
    o->thr = 2.0f / focal;
    o->max_iter = 2000;
    o->rival_iter = 500;
    o->min_iter = 50;
    o->confidence = 0.9999f;
    o->seed = 12345u;
    o->refine = 1;
    o->min_inliers = 20;
    o->min_ratio = 0.1f;
    o->rival_ratio = 2.0f;
    o->rival_rot_deg = 10.0f;
    o->rival_dist = 0.5f;
    o->max_sigma_rot = 1.0f;
    o->max_sigma_pos = 0.10f;
    o->max_tilt_deg = 2.0f;
    o->tilt_sigma_deg = 0.5f;
}

extern "C" int vio_p2p_up(const float up_c[3], const float y[6], const float x[6], float R[2][9], float t[2][3])
{
    PhaseScope ps(VIO_PHASE_RELOC_PNP);
    const real up[3] = {real(up_c[0]), real(up_c[1]), real(up_c[2])};
    real Rt[9], g[2][3], xx[2][3], cs[2][2], tp[2][3];
    tilt_basis(up, Rt);
    for (int k = 0; k < 2; k++) {
        const real f[3] = {real(y[3 * k]), real(y[3 * k + 1]), real(y[3 * k + 2])};
        for (int j = 0; j < 3; j++) g[k][j] = Rt[j] * f[0] + Rt[3 + j] * f[1] + Rt[6 + j] * f[2];
        for (int j = 0; j < 3; j++) xx[k][j] = real(x[3 * k + j]);
    }
    const int ns = up2pt_real(g, xx, cs, tp);
    for (int k = 0; k < ns; k++) {
        const real c = cs[k][0], s = cs[k][1];
        const real Rz[9] = {c, -s, real(0.0f), s, c, real(0.0f), real(0.0f), real(0.0f), real(1.0f)};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++)
                R[k][3 * i + j] = to_f(Rt[3 * i] * Rz[j] + Rt[3 * i + 1] * Rz[3 + j] + Rt[3 * i + 2] * Rz[6 + j]);
            t[k][i] = to_f(Rt[3 * i] * tp[k][0] + Rt[3 * i + 1] * tp[k][1] + Rt[3 * i + 2] * tp[k][2]);
        }
    }
    return ns;
}

namespace {

int pnp_impl(int n, const float *fx, const float *fy, const float *fz, const float *X, const float *Y, const float *Z,
             const VioCamera *cam, const float *u, const float *v, const float *up_c, float R_wc[9], float p_wc[3],
             unsigned char *inlier, VioArena *arena, const PnpOptions *opt, PnpReport *rep)
{
    PhaseScope ps(VIO_PHASE_RELOC_PNP);
    PnpReport r;
    memset(&r, 0, sizeof(r));
    PnpOptions o;
    if (opt)
        o = *opt;
    else
        vio_pnp_default_options(&o, cam ? cam->fx : 450.0f);
    auto done = [&](int st) {
        r.status = st;
        if (rep) *rep = r;
        return st;
    };
    if (n < 0 || !fx || !fy || !fz || !X || !Y || !Z || !R_wc || !p_wc || !(o.thr > 0.0f)) return done(-1);
    // sample size: P3P + 1 check, or gravity-aligned 2 points + 1 check
    const int K = up_c ? 3 : 4;
    if (n < K) return done(-3);
    real Rt[9];
    if (up_c) {
        const real up[3] = {real(up_c[0]), real(up_c[1]), real(up_c[2])};
        if (!(to_f(dot3(up, up)) > 0.5f)) return done(-1);
        tilt_basis(up, Rt);
    }
    const Data d = {n, fx, fy, fz, X, Y, Z};
    const float thr2 = o.thr * o.thr;
    // hypotheses of the gravity-aligned solver carry the IMU tilt error: they are scored with the
    // threshold widened by it (2 sigma), the final inliers after the 6-DoF refine with thr
    const float tilt_rad = 2.0f * o.tilt_sigma_deg * 3.14159265f / 180.0f;
    const float thr2h = up_c ? thr2 + tilt_rad * tilt_rad : thr2;
    const float sep = 1.0f - 0.5f * (5.0f * o.thr) * (5.0f * o.thr);  // min bearing separation in a sample (cos)
    const float cos_rot = cosf(o.rival_rot_deg * 3.14159265f / 180.0f), dist2 = o.rival_dist * o.rival_dist;
    unsigned seed = o.seed ? o.seed : 1u;
    Hyp list[kList];
    int nl = 0, best = -1;
    // keep the best hypothesis per distinct pose; returns true when h became the overall best
    auto consider = [&](const Hyp &h) {
        int same = -1;
        for (int k = 0; k < nl; k++)
            if (!distinct(h, list[k], cos_rot, dist2)) {
                same = k;
                break;
            }
        int slot = -1;
        if (same >= 0) {
            if (h.cost < list[same].cost) slot = same;
        } else if (nl < kList) {
            slot = nl++;
        } else {
            int worst = 0;
            for (int k = 1; k < nl; k++)
                if (list[k].cost > list[worst].cost) worst = k;
            if (h.cost < list[worst].cost) slot = worst;
        }
        if (slot < 0) return false;
        list[slot] = h;
        best = 0;
        for (int k = 1; k < nl; k++)
            if (list[k].cost < list[best].cost) best = k;
        return best == slot;
    };
    // samples needed to draw K inliers at inlier rate w with the configured confidence
    auto needed = [&](double w) -> long {
        double w4 = w * w * w;
        if (K == 4) w4 *= w;
        if (w4 >= 1.0) return 0;
        if (w4 < 1e-9) return o.max_iter;
        return (long)ceil(log(1.0 - o.confidence) / log(1.0 - w4));
    };
    // one sample of 4 matches (P3P on 3, the 4th checks); with ref, only matches that are outliers
    // of ref are drawn (rival search)
    const Hyp *ref = nullptr;
    auto draw = [&]() {
        for (;;) {
            const int i = (int)(xorshift(seed) % (unsigned)n);
            if (!ref) return i;
            const real e = err2(d, i, ref->R, ref->t);
            if (!(to_f(e) >= 0.0f && to_f(e) < thr2h)) return i;
        }
    };
    auto sample = [&]() {
        int id[4];
        for (int k = 0; k < K; k++) {
            for (;;) {
                id[k] = draw();
                bool dup = false;
                for (int j = 0; j < k; j++) dup |= id[j] == id[k];
                if (!dup) break;
            }
        }
        bool improved = false;
        const int m = K - 1;  // matches the minimal solver uses; id[m] checks
        real yy[3][3], xx[3][3];
        for (int k = 0; k < m; k++) {
            yy[k][0] = real(fx[id[k]]), yy[k][1] = real(fy[id[k]]), yy[k][2] = real(fz[id[k]]);
            xx[k][0] = real(X[id[k]]), xx[k][1] = real(Y[id[k]]), xx[k][2] = real(Z[id[k]]);
        }
        for (int a = 0; a < m; a++)
            for (int b = a + 1; b < m; b++)
                if (to_f(dot3(yy[a], yy[b])) > sep) return false;  // bearings too close: ill-conditioned sample
        real Rs[4][9], ts[4][3];
        int ns;
        if (up_c) {
            real g[2][3], cs[2][2], tp[2][3];
            for (int k = 0; k < 2; k++)
                for (int j = 0; j < 3; j++) g[k][j] = Rt[j] * yy[k][0] + Rt[3 + j] * yy[k][1] + Rt[6 + j] * yy[k][2];
            ns = up2pt_real(g, xx, cs, tp);
            for (int k = 0; k < ns; k++) {  // R = R_t Rz(yaw), t = R_t t'
                const real c = cs[k][0], sn = cs[k][1];
                for (int i = 0; i < 3; i++) {
                    Rs[k][3 * i] = Rt[3 * i] * c + Rt[3 * i + 1] * sn;
                    Rs[k][3 * i + 1] = Rt[3 * i + 1] * c - Rt[3 * i] * sn;
                    Rs[k][3 * i + 2] = Rt[3 * i + 2];
                    ts[k][i] = Rt[3 * i] * tp[k][0] + Rt[3 * i + 1] * tp[k][1] + Rt[3 * i + 2] * tp[k][2];
                }
            }
        } else {
            ns = p3p_real(yy, xx, Rs, ts);
        }
        for (int s = 0; s < ns; s++) {
            const real e4 = err2(d, id[m], Rs[s], ts[s]);
            if (!(to_f(e4) >= 0.0f && to_f(e4) < 4.0f * thr2h)) continue;  // the check match disagrees
            Hyp h;
            memcpy(h.R, Rs[s], sizeof(h.R));
            memcpy(h.t, ts[s], sizeof(h.t));
            h.support = score(d, h.R, h.t, thr2h, &h.cost, nullptr);
            centre_of(h);
            r.hypotheses++;
            improved |= consider(h);
        }
        return improved;
    };
    long need = o.max_iter;
    int it = 0;
    for (; it < o.max_iter && (it < o.min_iter || it < need); it++)
        if (sample()) need = needed((double)list[best].support / n);
    // rival search: sample only among the outliers of the best model, so a second structure that
    // explains them (repetitive scene, a look-alike place) is found with few samples; the budget
    // targets a rival of best / rival_ratio support
    if (best >= 0 && o.rival_iter > 0) {
        const Hyp hb0 = list[best];
        const int nout = n - hb0.support;
        const double target = (double)hb0.support / (o.rival_ratio > 1.0f ? o.rival_ratio : 1.0f);
        if (nout >= K && target <= nout) {
            ref = &hb0;
            long nr = needed(target / nout);
            if (nr > o.rival_iter) nr = o.rival_iter;
            if (nr < 10) nr = 10;
            for (long k = 0; k < nr; k++, it++) sample();
            r.rival_samples = (int)nr;
            ref = nullptr;
        }
    }
    r.iterations = it;
    if (best < 0) return done(-4);
    const Hyp &hb = list[best];
    r.ransac_inliers = hb.support;
    int rk = -1;
    for (int k = 0; k < nl; k++)
        if (k != best && distinct(list[k], hb, cos_rot, dist2) && list[k].support > r.rival_inliers) {
            r.rival_inliers = list[k].support;
            rk = k;
        }
    if (rk >= 0) {  // diagnostics: how far the rival is, and how many of its inliers the best does not explain
        const Hyp &hr = list[rk];
        float tr = 0.0f;
        for (int i = 0; i < 9; i++) tr += to_f(hr.R[i]) * to_f(hb.R[i]);
        const float cs = fmaxf(-1.0f, fminf(1.0f, 0.5f * (tr - 1.0f)));
        r.rival_rot_deg = acosf(cs) * 57.2957795f;
        const float dx = hr.c[0] - hb.c[0], dy = hr.c[1] - hb.c[1], dz = hr.c[2] - hb.c[2];
        r.rival_dist = sqrtf(dx * dx + dy * dy + dz * dz);
        int ex = 0;
        for (int i = 0; i < n; i++) {
            const real eb = err2(d, i, hb.R, hb.t), er = err2(d, i, hr.R, hr.t);
            const bool ib = to_f(eb) >= 0.0f && to_f(eb) < thr2h, ir = to_f(er) >= 0.0f && to_f(er) < thr2h;
            ex += ir && !ib;
        }
        r.rival_exclusive = ex;
    }
    real Rcw[9], tcw[3];
    memcpy(Rcw, hb.R, sizeof(Rcw));
    memcpy(tcw, hb.t, sizeof(tcw));
    const size_t mark0 = arena ? vio_arena_mark(arena) : 0;
    unsigned char *mk = inlier;
    if (!mk && arena) mk = (unsigned char *)vio_arena_alloc(arena, (size_t)n, 16);
    int ninl = hb.support;
    bool refined = false, refine_failed = false;
    // pose-only GN from (R, t) on its inliers (scored with thr2h), in place; returns the inliers
    // at thr after the refine (marked in mark), or -1 if the refine failed, -2 out of memory
    auto refine = [&](real *R, real *t, unsigned char *mark, PoReport *pr) -> int {
        float cst;
        const int m = score(d, R, t, thr2h, &cst, mark);
        const size_t mk1 = vio_arena_mark(arena);
        float *buf = (float *)vio_arena_alloc(arena, sizeof(float) * 5 * (size_t)m + 64, 64);
        unsigned char *pin = (unsigned char *)vio_arena_alloc(arena, (size_t)m + 16, 16);
        if (!buf || !pin) {
            vio_arena_release(arena, mk1);
            return -2;
        }
        float *sX = buf, *sY = buf + m, *sZ = buf + 2 * m, *su = buf + 3 * m, *sv = buf + 4 * m;
        int k = 0;
        for (int i = 0; i < n; i++)
            if (mark[i]) sX[k] = X[i], sY[k] = Y[i], sZ[k] = Z[i], su[k] = u[i], sv[k] = v[i], k++;
        float Rwb[9], pwb[3];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) Rwb[3 * i + j] = to_f(R[3 * j + i]);
        for (int i = 0; i < 3; i++)
            pwb[i] = -(Rwb[3 * i] * to_f(t[0]) + Rwb[3 * i + 1] * to_f(t[1]) + Rwb[3 * i + 2] * to_f(t[2]));
        static const float I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, Z3[3] = {0, 0, 0};
        PoOptions po;
        vio_po_default_options(&po);
        const int st = vio_pose_only(cam, I3, Z3, k, sX, sY, sZ, su, sv, nullptr, Rwb, pwb, pin, arena, &po, pr);
        vio_arena_release(arena, mk1);
        if (st != 0) return -1;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) R[3 * i + j] = real(Rwb[3 * j + i]);
        for (int i = 0; i < 3; i++)
            t[i] = -(R[3 * i] * real(pwb[0]) + R[3 * i + 1] * real(pwb[1]) + R[3 * i + 2] * real(pwb[2]));
        return score(d, R, t, thr2, &cst, mark);
    };
    const bool can_refine = o.refine && cam && u && v && arena && mk;
    if (can_refine) {
        PoReport pr;
        const int nr = refine(Rcw, tcw, mk, &pr);
        if (nr == -2) {
            vio_arena_release(arena, mark0);
            return done(-2);
        }
        if (nr >= 0) {
            refined = true;
            ninl = nr;
            r.rms_px = pr.final_rms;
            // a-posteriori variance factor: the GN covariance assumes 1 px noise (vio_pose_only
            // sigma_px); real maps carry point errors, seen as a larger RMS, so the sigmas are
            // scaled by max(1, rms) (EuRoC maps: 0.4 m wrong poses passed the 0.10 m gate unscaled)
            const float vf = fmaxf(1.0f, pr.final_rms);
            r.sigma_rot_deg = vf * sqrtf(fmaxf(0.0f, pr.cov[0] + pr.cov[7] + pr.cov[14])) * 57.2957795f;
            r.sigma_pos = vf * sqrtf(fmaxf(0.0f, pr.cov[21] + pr.cov[28] + pr.cov[35]));
        } else {
            refine_failed = true;
        }
    } else if (mk) {
        float cst;
        ninl = score(d, Rcw, tcw, thr2, &cst, mk);
    }
    // the rival gets the same refine: hypotheses are scored with the widened threshold (gravity
    // mode: ~8 px for 0.5 deg tilt sigma), where a pose 10 deg / 0.5 m off the best still explains
    // the same matches; refined, such a rival falls onto the best pose (not distinct, no rival),
    // while a real second structure keeps its own support at thr. Compared on final inliers.
    bool rival_refined = false;
    if (rk >= 0 && refined) {
        unsigned char *mr = (unsigned char *)vio_arena_alloc(arena, (size_t)n, 16);
        if (mr) {
            Hyp h = list[rk];
            PoReport pr;
            const int nr = refine(h.R, h.t, mr, &pr);
            if (nr >= 0) {
                rival_refined = true;
                Hyp b;
                memcpy(b.R, Rcw, sizeof(b.R));
                memcpy(b.t, tcw, sizeof(b.t));
                centre_of(b);
                centre_of(h);
                r.rival_inliers = distinct(h, b, cos_rot, dist2) ? nr : 0;
            }
        }
    }
    const int rival_ref = rival_refined ? ninl : r.ransac_inliers;
    r.inliers = ninl;
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) R_wc[3 * i + j] = to_f(Rcw[3 * j + i]);
    for (int i = 0; i < 3; i++)
        p_wc[i] = -(R_wc[3 * i] * to_f(tcw[0]) + R_wc[3 * i + 1] * to_f(tcw[1]) + R_wc[3 * i + 2] * to_f(tcw[2]));
    if (ninl < o.min_inliers)
        r.reject_reason = 1;
    else if ((float)ninl < o.min_ratio * n)
        r.reject_reason = 2;
    else if ((float)r.rival_inliers * o.rival_ratio > (float)rival_ref)
        r.reject_reason = 3;
    else if (refine_failed)
        r.reject_reason = 4;
    else if (refined && (r.sigma_rot_deg > o.max_sigma_rot || r.sigma_pos > o.max_sigma_pos))
        r.reject_reason = 5;
    if (up_c) {  // gravity consistency: the camera's up from the final pose (R_cw e_z) vs the IMU's
        real up[3] = {real(up_c[0]), real(up_c[1]), real(up_c[2])};
        scale3(up, real(1.0f) / vsqrt(dot3(up, up)));
        const real cz = Rcw[2] * up[0] + Rcw[5] * up[1] + Rcw[8] * up[2];
        r.tilt_err_deg = acosf(fminf(1.0f, fmaxf(-1.0f, to_f(cz)))) * 57.2957795f;
        if (r.reject_reason == 0 && r.tilt_err_deg > o.max_tilt_deg) r.reject_reason = 6;
    }
    r.accepted = r.reject_reason == 0;
    if (arena) vio_arena_release(arena, mark0);
    return done(0);
}

}  // namespace

extern "C" int vio_pnp_ransac(int n, const float *fx, const float *fy, const float *fz, const float *X, const float *Y,
                              const float *Z, const VioCamera *cam, const float *u, const float *v, float R_wc[9],
                              float p_wc[3], unsigned char *inlier, VioArena *arena, const PnpOptions *opt,
                              PnpReport *rep)
{
    return pnp_impl(n, fx, fy, fz, X, Y, Z, cam, u, v, nullptr, R_wc, p_wc, inlier, arena, opt, rep);
}

extern "C" int vio_pnp_ransac_up(int n, const float *fx, const float *fy, const float *fz, const float *X,
                                 const float *Y, const float *Z, const float up_c[3], const VioCamera *cam,
                                 const float *u, const float *v, float R_wc[9], float p_wc[3], unsigned char *inlier,
                                 VioArena *arena, const PnpOptions *opt, PnpReport *rep)
{
    if (!up_c) {
        if (rep) {
            memset(rep, 0, sizeof(*rep));
            rep->status = -1;
        }
        return -1;
    }
    return pnp_impl(n, fx, fy, fz, X, Y, Z, cam, u, v, up_c, R_wc, p_wc, inlier, arena, opt, rep);
}
