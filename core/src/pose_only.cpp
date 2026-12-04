// Per-frame pose-only Gauss-Newton (dev_plan E4). No external code.
#include "vio/pose_only.h"

#include <string.h>

#include "vio/camera_impl.h"
#include "vio/opcount.h"
#include "vio/real.h"

using vio::real;
using vio::to_f;
using vio::vsqrt;

using vio::PhaseScope;

namespace {

void so3_exp(const real *w, real *R)
{
    const real th2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    real a, b;
    if (to_f(th2) < 1e-8f) {
        a = real(1.0f) - th2 / real(6.0f);
        b = real(0.5f) - th2 / real(24.0f);
    } else {
        const real th = vsqrt(th2);
        a = vio::vsin(th) / th;
        b = (real(1.0f) - vio::vcos(th)) / th2;
    }
    const real x = w[0], y = w[1], z = w[2];
    R[0] = real(1.0f) - b * (y * y + z * z);
    R[1] = -a * z + b * x * y;
    R[2] = a * y + b * x * z;
    R[3] = a * z + b * x * y;
    R[4] = real(1.0f) - b * (x * x + z * z);
    R[5] = -a * x + b * y * z;
    R[6] = -a * y + b * x * z;
    R[7] = a * x + b * y * z;
    R[8] = real(1.0f) - b * (x * x + y * y);
}

// rotation vector of R (small-angle safe enough for prior residuals: |angle| < pi)
void so3_log(const real *R, real *w)
{
    const real tr = R[0] + R[4] + R[8];
    real c = (tr - real(1.0f)) * real(0.5f);
    if (to_f(c) > 1.0f) c = real(1.0f);
    if (to_f(c) < -1.0f) c = real(-1.0f);
    const float cf = to_f(c);
    real k;
    if (cf > 0.9999f) {
        k = real(0.5f);  // th / (2 sin th) -> 1/2
    } else {
        const real th = vio::vatan2(vsqrt(real(1.0f) - c * c), c);
        k = th / (real(2.0f) * vio::vsin(th));
    }
    w[0] = (R[7] - R[5]) * k;
    w[1] = (R[2] - R[6]) * k;
    w[2] = (R[3] - R[1]) * k;
}

// 6x6 Cholesky solve; A overwritten by L, false if not positive definite
bool chol6(real *A, real *b)
{
    for (int j = 0; j < 6; j++) {
        real d = A[j * 6 + j];
        for (int k = 0; k < j; k++) d -= A[j * 6 + k] * A[j * 6 + k];
        if (!(to_f(d) > 1e-12f)) return false;
        const real l = vsqrt(d), il = real(1.0f) / l;
        A[j * 6 + j] = l;
        for (int i = j + 1; i < 6; i++) {
            real x = A[i * 6 + j];
            for (int k = 0; k < j; k++) x -= A[i * 6 + k] * A[j * 6 + k];
            A[i * 6 + j] = x * il;
        }
    }
    if (b) {
        for (int i = 0; i < 6; i++) {
            real x = b[i];
            for (int k = 0; k < i; k++) x -= A[i * 6 + k] * b[k];
            b[i] = x / A[i * 6 + i];
        }
        for (int i = 5; i >= 0; i--) {
            real x = b[i];
            for (int k = i + 1; k < 6; k++) x -= A[k * 6 + i] * b[k];
            b[i] = x / A[i * 6 + i];
        }
    }
    return true;
}

struct Ctx {
    const VioCamera *cam;
    const float *Rbc, *pbc;
    int n;
    const float *X, *Y, *Z, *u, *v;
    const PoPrior *prior;
    const PoOptions *o;
    const unsigned char *active;
};

// weighted cost, and (if H) the normal equations at (R, p); *used, *sq = plain pixel SSE
real linearize(const Ctx &c, const real *R, const real *p, real *H, real *g, int *used, real *sq)
{
    if (H) {
        for (int i = 0; i < 36; i++) H[i] = real(0.0f);
        for (int i = 0; i < 6; i++) g[i] = real(0.0f);
    }
    real cost = real(0.0f), sse = real(0.0f);
    int cnt = 0;
    const real is = real(1.0f) / real(c.o->sigma_px), hub = real(c.o->huber_px);
    // R_cb = R_bc^T, t_cb = -R_bc^T p_bc
    real Rcb[9], tcb[3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rcb[3 * i + j] = real(c.Rbc[3 * j + i]);
    for (int i = 0; i < 3; i++)
        tcb[i] = -(Rcb[3 * i] * real(c.pbc[0]) + Rcb[3 * i + 1] * real(c.pbc[1]) + Rcb[3 * i + 2] * real(c.pbc[2]));
    for (int k = 0; k < c.n; k++) {
        if (c.active && !c.active[k]) continue;
        const real d[3] = {real(c.X[k]) - p[0], real(c.Y[k]) - p[1], real(c.Z[k]) - p[2]};
        real pb[3], pc[3];
        for (int i = 0; i < 3; i++) pb[i] = R[i] * d[0] + R[3 + i] * d[1] + R[6 + i] * d[2];  // R^T d
        for (int i = 0; i < 3; i++) pc[i] = Rcb[3 * i] * pb[0] + Rcb[3 * i + 1] * pb[1] + Rcb[3 * i + 2] * pb[2] + tcb[i];
        real uv[2], Jp[6];
        if (!vio::cam::project<real>(*c.cam, pc, uv, H ? Jp : nullptr)) continue;
        const real r0 = (uv[0] - real(c.u[k])) * is, r1 = (uv[1] - real(c.v[k])) * is;
        const real e2 = r0 * r0 + r1 * r1;
        sse += e2;
        cnt++;
        // Huber on the residual norm
        real w = real(1.0f);
        if (to_f(e2) > to_f(hub * hub)) {
            const real e = vsqrt(e2);
            w = hub / e;
            cost += real(2.0f) * hub * e - hub * hub;
        } else {
            cost += e2;
        }
        if (!H) continue;
        // d pc / d x = R_cb [ [pb]x , -R^T ]
        real A[6];  // (Jp R_cb) 2x3
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 3; j++)
                A[3 * i + j] = (Jp[3 * i] * Rcb[j] + Jp[3 * i + 1] * Rcb[3 + j] + Jp[3 * i + 2] * Rcb[6 + j]) * is;
        real J[12];
        for (int i = 0; i < 2; i++) {
            const real *a = A + 3 * i;
            // a [pb]x = (pb x a)^T ... a . (pb x e_j): column j of [pb]x is pb x e_j
            J[6 * i + 0] = a[1] * pb[2] - a[2] * pb[1];
            J[6 * i + 1] = a[2] * pb[0] - a[0] * pb[2];
            J[6 * i + 2] = a[0] * pb[1] - a[1] * pb[0];
            // -a R^T
            for (int j = 0; j < 3; j++) J[6 * i + 3 + j] = -(a[0] * R[3 * j] + a[1] * R[3 * j + 1] + a[2] * R[3 * j + 2]);
        }
        const real res[2] = {r0, r1};
        for (int i = 0; i < 2; i++)
            for (int x = 0; x < 6; x++) {
                const real wj = w * J[6 * i + x];
                g[x] += wj * res[i];
                for (int y = x; y < 6; y++) H[6 * x + y] += wj * J[6 * i + y];
            }
    }
    if (c.prior && c.prior->use) {
        // r_p = [Log(R_p^T R), p - p_p]; Jacobian ~ I (first order)
        real Rp[9], E[9], rp[6];
        for (int i = 0; i < 9; i++) Rp[i] = real(c.prior->R[i]);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) E[3 * i + j] = Rp[i] * R[j] + Rp[3 + i] * R[3 + j] + Rp[6 + i] * R[6 + j];
        so3_log(E, rp);
        for (int i = 0; i < 3; i++) rp[3 + i] = p[i] - real(c.prior->p[i]);
        for (int i = 0; i < 6; i++) {
            real hr = real(0.0f);
            for (int j = 0; j < 6; j++) hr += real(c.prior->H[6 * i + j]) * rp[j];
            cost += rp[i] * hr;
            if (H) {
                g[i] += hr;
                for (int j = i; j < 6; j++) H[6 * i + j] += real(c.prior->H[6 * i + j]);
            }
        }
    }
    if (H)
        for (int x = 0; x < 6; x++)
            for (int y = 0; y < x; y++) H[6 * x + y] = H[6 * y + x];
    *used = cnt;
    *sq = sse;
    return cost;
}

int solve(const Ctx &c, real *R, real *p, PoReport *rep)
{
    real H[36], g[6], sq;
    int used;
    real cost = linearize(c, R, p, H, g, &used, &sq);
    for (int it = 0; it < c.o->max_iter; it++) {
        real A[36], d[6];
        memcpy(A, H, sizeof(A));
        for (int i = 0; i < 6; i++) d[i] = -g[i];
        if (!chol6(A, d)) return -3;
        real E[9], Rn[9], pn[3];
        so3_exp(d, E);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) Rn[3 * i + j] = R[3 * i] * E[j] + R[3 * i + 1] * E[3 + j] + R[3 * i + 2] * E[6 + j];
        for (int i = 0; i < 3; i++) pn[i] = p[i] + d[3 + i];
        real Hn[36], gn[6], sqn;
        int usedn;
        const real cn = linearize(c, Rn, pn, Hn, gn, &usedn, &sqn);
        rep->iterations++;
        if (to_f(cn) > to_f(cost)) break;  // no decrease: keep the previous pose
        memcpy(R, Rn, sizeof(Rn));
        memcpy(p, pn, sizeof(pn));
        memcpy(H, Hn, sizeof(Hn));
        memcpy(g, gn, sizeof(gn));
        cost = cn;
        used = usedn;
        sq = sqn;
        const real step = vsqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) +
                          vsqrt(d[3] * d[3] + d[4] * d[4] + d[5] * d[5]) / real(c.o->depth_scale);
        if (to_f(step) < c.o->eps) break;
    }
    rep->used = used;
    rep->final_rms = used ? to_f(vsqrt(sq / real(float(used)))) * c.o->sigma_px : 0.0f;
    // covariance = H^-1 (columns by solving with unit vectors)
    real L[36];
    memcpy(L, H, sizeof(L));
    if (!chol6(L, nullptr)) return -3;
    for (int j = 0; j < 6; j++) {
        real e[6];
        for (int i = 0; i < 6; i++) e[i] = real(i == j ? 1.0f : 0.0f);
        for (int i = 0; i < 6; i++) {
            real x = e[i];
            for (int k = 0; k < i; k++) x -= L[i * 6 + k] * e[k];
            e[i] = x / L[i * 6 + i];
        }
        for (int i = 5; i >= 0; i--) {
            real x = e[i];
            for (int k = i + 1; k < 6; k++) x -= L[k * 6 + i] * e[k];
            e[i] = x / L[i * 6 + i];
        }
        for (int i = 0; i < 6; i++) rep->cov[6 * i + j] = to_f(e[i]);
    }
    return 0;
}
}  // namespace

extern "C" void vio_po_default_options(PoOptions *o)
{
    o->max_iter = 5;
    o->sigma_px = 1.0f;
    o->huber_px = 1.5f;
    o->outlier_px = 3.0f;
    o->second_pass = 1;
    o->eps = 1e-6f;
    o->depth_scale = 2.0f;
}

extern "C" int vio_pose_only(const VioCamera *cam, const float R_bc[9], const float p_bc[3], int n, const float *X,
                             const float *Y, const float *Z, const float *u, const float *v, const PoPrior *prior,
                             float R_wb[9], float p_wb[3], unsigned char *inlier, VioArena *arena, const PoOptions *o,
                             PoReport *rep)
{
    memset(rep, 0, sizeof(*rep));
    if (!cam || !R_bc || !p_bc || n < 0 || !o || (n > 0 && (!X || !Y || !Z || !u || !v))) return rep->status = -1;
    PhaseScope ps(VIO_PHASE_POSE_ONLY);
    const size_t mark = arena ? vio_arena_mark(arena) : 0;
    unsigned char *act = nullptr;
    if (n > 0) {
        act = arena ? static_cast<unsigned char *>(vio_arena_alloc(arena, n, 64)) : nullptr;
        if (!act) return rep->status = -2;
        memset(act, 1, n);
    }
    Ctx c = {cam, R_bc, p_bc, n, X, Y, Z, u, v, prior, o, act};
    real R[9], p[3];
    for (int i = 0; i < 9; i++) R[i] = real(R_wb[i]);
    for (int i = 0; i < 3; i++) p[i] = real(p_wb[i]);
    {
        int used;
        real sq;
        linearize(c, R, p, nullptr, nullptr, &used, &sq);
        rep->initial_rms = used ? to_f(vsqrt(sq / real(float(used)))) * o->sigma_px : 0.0f;
    }
    int st = solve(c, R, p, rep);
    // outliers: pixel residual above outlier_px at the pass-1 solution (or not projectable)
    real Rcb[9], tcb[3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rcb[3 * i + j] = real(R_bc[3 * j + i]);
    for (int i = 0; i < 3; i++)
        tcb[i] = -(Rcb[3 * i] * real(p_bc[0]) + Rcb[3 * i + 1] * real(p_bc[1]) + Rcb[3 * i + 2] * real(p_bc[2]));
    int outl = 0;
    const float thr2 = o->outlier_px * o->outlier_px;
    for (int k = 0; k < n && st == 0; k++) {
        const real d[3] = {real(X[k]) - p[0], real(Y[k]) - p[1], real(Z[k]) - p[2]};
        real pb[3], pc[3], uv[2];
        for (int i = 0; i < 3; i++) pb[i] = R[i] * d[0] + R[3 + i] * d[1] + R[6 + i] * d[2];
        for (int i = 0; i < 3; i++) pc[i] = Rcb[3 * i] * pb[0] + Rcb[3 * i + 1] * pb[1] + Rcb[3 * i + 2] * pb[2] + tcb[i];
        bool ok = vio::cam::project<real>(*cam, pc, uv, nullptr);
        if (ok) {
            const real e0 = uv[0] - real(u[k]), e1 = uv[1] - real(v[k]);
            ok = to_f(e0 * e0 + e1 * e1) <= thr2;
        }
        act[k] = ok ? 1 : 0;
        outl += ok ? 0 : 1;
    }
    rep->outliers = outl;
    if (st == 0 && o->second_pass && outl > 0) {
        st = solve(c, R, p, rep);  // iterations accumulate over both passes
    }
    if (st == 0) {
        for (int i = 0; i < 9; i++) R_wb[i] = to_f(R[i]);
        for (int i = 0; i < 3; i++) p_wb[i] = to_f(p[i]);
    }
    if (inlier && act) memcpy(inlier, act, n);
    if (arena) vio_arena_release(arena, mark);
    return rep->status = st;
}
