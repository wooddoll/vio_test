// Gyro-compensated 2-point RANSAC (dev_plan E4). Written from the epipolar geometry; no
// external code.
#include "vio/ransac2pt.h"

#include <math.h>

#include "vio/opcount.h"
#include "vio/real.h"

using vio::PhaseScope;
using vio::real;
using vio::to_f;
using vio::vsqrt;

namespace {

real dot3(const real *a, const real *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void cross3(const real *a, const real *b, real *c)
{
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

unsigned xorshift(unsigned &s)
{
    s ^= s << 13;
    s ^= s >> 17;
    s ^= s << 5;
    return s;
}

// error of track (g, f2) for unit t: |f2 . (t x g)| / |t x g|
real epi_err(const real *t, const real *g, const real *f2)
{
    real c[3];
    cross3(t, g, c);
    const real n2 = dot3(c, c);
    if (!(to_f(n2) > 1e-12f)) return real(0.0f);  // on the epipole: no constraint
    const real e = dot3(f2, c);
    return vio::vabs(e) / vsqrt(n2);
}

// unit eigenvector of the smallest eigenvalue of a symmetric 3x3 (cyclic Jacobi)
void smallest_eigvec(const real *M, real *v)
{
    real A[9], V[9];
    for (int i = 0; i < 9; i++) A[i] = M[i], V[i] = real((i % 4) == 0 ? 1.0f : 0.0f);
    for (int sweep = 0; sweep < 8; sweep++) {
        const float off = fabsf(to_f(A[1])) + fabsf(to_f(A[2])) + fabsf(to_f(A[5]));
        const float diag = fabsf(to_f(A[0])) + fabsf(to_f(A[4])) + fabsf(to_f(A[8]));
        if (off <= 1e-9f * diag) break;
        for (int p = 0; p < 2; p++)
            for (int q = p + 1; q < 3; q++) {
                const real apq = A[3 * p + q];
                if (fabsf(to_f(apq)) < 1e-20f) continue;
                const real th = (A[3 * q + q] - A[3 * p + p]) / (real(2.0f) * apq);
                const real sg = real(to_f(th) >= 0.0f ? 1.0f : -1.0f);
                const real tt = sg / (vio::vabs(th) + vsqrt(th * th + real(1.0f)));
                const real c = real(1.0f) / vsqrt(tt * tt + real(1.0f)), s = tt * c;
                for (int k = 0; k < 3; k++) {  // A <- A J (columns p, q)
                    const real akp = A[3 * k + p], akq = A[3 * k + q];
                    A[3 * k + p] = c * akp - s * akq;
                    A[3 * k + q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; k++) {  // A <- J^T A (rows p, q)
                    const real apk = A[3 * p + k], aqk = A[3 * q + k];
                    A[3 * p + k] = c * apk - s * aqk;
                    A[3 * q + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; k++) {
                    const real vkp = V[3 * k + p], vkq = V[3 * k + q];
                    V[3 * k + p] = c * vkp - s * vkq;
                    V[3 * k + q] = s * vkp + c * vkq;
                }
            }
    }
    int m = 0;
    for (int i = 1; i < 3; i++)
        if (to_f(A[4 * i]) < to_f(A[4 * m])) m = i;
    for (int k = 0; k < 3; k++) v[k] = V[3 * k + m];
}

}  // namespace

extern "C" void vio_r2_default_options(R2Options *o, float focal)
{
    o->thr = 2.0f / focal;
    o->max_iter = 100;
    o->confidence = 0.999f;
    o->prefer_rot = 0.95f;
    o->rot_scale = 1.5f;
    o->seed = 12345u;
    o->refine = 1;
}

extern "C" int vio_ransac_2pt(int n, const float (*f1)[3], const float (*f2)[3], const float R_21[9],
                              unsigned char *inlier, float t[3], const R2Options *opt, R2Report *rep)
{
    PhaseScope ps(VIO_PHASE_FRONTEND_TRACK);
    R2Report r = {};
    r.status = -1;
    if (rep) *rep = r;
    if (n < 0 || (n > 0 && (!f1 || !f2 || !inlier)) || !R_21 || !opt) return -1;
    for (int i = 0; i < n; i++) inlier[i] = 0;
    if (n < 2) {
        r.status = -2;
        if (rep) *rep = r;
        return -2;
    }
    const real thr = real(opt->thr), thr_r = real(opt->thr * opt->rot_scale);
    // rotation-only model: f2 = g within thr (sine of the angle via the cross product)
    int nrot = 0;
    for (int i = 0; i < n; i++) {
        real g[3], f[3] = {real(f2[i][0]), real(f2[i][1]), real(f2[i][2])}, c[3];
        for (int k = 0; k < 3; k++)
            g[k] = real(R_21[3 * k]) * real(f1[i][0]) + real(R_21[3 * k + 1]) * real(f1[i][1]) +
                   real(R_21[3 * k + 2]) * real(f1[i][2]);
        cross3(g, f, c);
        nrot += to_f(dot3(c, c)) <= to_f(thr_r * thr_r) && to_f(dot3(g, f)) > 0.0f;
    }
    r.rot_inliers = nrot;

    unsigned s = opt->seed ? opt->seed : 1u;
    int best = -1;
    real bt[3] = {real(0.0f), real(0.0f), real(0.0f)};
    int need = opt->max_iter;
    int it = 0;
    auto g_of = [&](int i, real *g) {
        for (int k = 0; k < 3; k++)
            g[k] = real(R_21[3 * k]) * real(f1[i][0]) + real(R_21[3 * k + 1]) * real(f1[i][1]) +
                   real(R_21[3 * k + 2]) * real(f1[i][2]);
    };
    for (; it < need && it < opt->max_iter; it++) {
        const int a = (int)(xorshift(s) % (unsigned)n);
        int b = (int)(xorshift(s) % (unsigned)(n - 1));
        if (b >= a) b++;
        real ga[3], gb[3], na[3], nb[3], tt[3];
        g_of(a, ga), g_of(b, gb);
        const real fa[3] = {real(f2[a][0]), real(f2[a][1]), real(f2[a][2])};
        const real fb[3] = {real(f2[b][0]), real(f2[b][1]), real(f2[b][2])};
        cross3(ga, fa, na);
        cross3(gb, fb, nb);
        cross3(na, nb, tt);
        const real tn2 = dot3(tt, tt);
        if (!(to_f(tn2) > 1e-20f)) continue;
        const real inv = real(1.0f) / vsqrt(tn2);
        for (int k = 0; k < 3; k++) tt[k] = tt[k] * inv;
        int cnt = 0;
        for (int i = 0; i < n; i++) {
            real g[3];
            g_of(i, g);
            const real f[3] = {real(f2[i][0]), real(f2[i][1]), real(f2[i][2])};
            cnt += to_f(epi_err(tt, g, f)) <= to_f(thr);
        }
        if (cnt > best) {
            best = cnt;
            for (int k = 0; k < 3; k++) bt[k] = tt[k];
            const double w = (double)cnt / n;
            const double p2 = w * w;
            if (p2 >= 1.0) {
                need = it + 1;
            } else if (p2 > 0.0) {
                const double k = log(1.0 - opt->confidence) / log(1.0 - p2);
                need = (int)ceil(k) < opt->max_iter ? (int)ceil(k) : opt->max_iter;
            }
        }
    }
    r.iterations = it;
    const bool rot = best < 0 || (float)nrot >= opt->prefer_rot * (float)best;
    if (rot) {
        for (int i = 0; i < n; i++) {
            real g[3], c[3];
            g_of(i, g);
            const real f[3] = {real(f2[i][0]), real(f2[i][1]), real(f2[i][2])};
            cross3(g, f, c);
            inlier[i] = to_f(dot3(c, c)) <= to_f(thr_r * thr_r) && to_f(dot3(g, f)) > 0.0f;
        }
        r.inliers = nrot;
        r.rotation_only = 1;
        if (t) t[0] = t[1] = t[2] = 0.0f;
    } else {
        int rounds = opt->refine ? 2 : 0;
        for (;;) {
            int cnt = 0;
            real M[9] = {real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f),
                         real(0.0f)};
            for (int i = 0; i < n; i++) {
                real g[3], nn[3];
                g_of(i, g);
                const real f[3] = {real(f2[i][0]), real(f2[i][1]), real(f2[i][2])};
                inlier[i] = to_f(epi_err(bt, g, f)) <= to_f(thr);
                cnt += inlier[i];
                if (inlier[i] && rounds > 0) {
                    cross3(g, f, nn);
                    for (int p = 0; p < 3; p++)
                        for (int q = 0; q < 3; q++) M[3 * p + q] = M[3 * p + q] + nn[p] * nn[q];
                }
            }
            r.inliers = cnt;
            if (rounds-- <= 0 || cnt < 3) break;
            real v[3];
            smallest_eigvec(M, v);
            if (to_f(dot3(v, bt)) < 0.0f)
                for (int k = 0; k < 3; k++) v[k] = -v[k];
            for (int k = 0; k < 3; k++) bt[k] = v[k];
        }
        if (t)
            for (int k = 0; k < 3; k++) t[k] = to_f(bt[k]);
    }
    r.status = 0;
    if (rep) *rep = r;
    return 0;
}
