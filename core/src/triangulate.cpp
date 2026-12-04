// Multi-view triangulation and the inverse-depth seed filter (dev_plan E4). Written from the
// geometry and from Vogiatzis & Hernandez 2011; no external code.
#include "vio/triangulate.h"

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

real angle3(const real *a, const real *b)
{
    real c[3];
    cross3(a, b, c);
    return vio::vatan2(vsqrt(dot3(c, c)), dot3(a, b));
}

bool finite_n(const float *x, int n)
{
    for (int i = 0; i < n; i++)
        if (!isfinite(x[i])) return false;
    return true;
}

}  // namespace

extern "C" int vio_triangulate(int n, const float (*R_wc)[9], const float (*p_wc)[3], const float (*f)[3], int iters,
                               float X[3], TriReport *rep)
{
    PhaseScope ps(VIO_PHASE_DEPTH_FILTER);
    TriReport r = {};
    r.status = -1;
    if (rep) *rep = r;
    if (n < 2 || n > VIO_TRI_MAX_VIEWS || !R_wc || !p_wc || !f || !X) return -1;
    real fw[VIO_TRI_MAX_VIEWS][3], c[VIO_TRI_MAX_VIEWS][3], w[VIO_TRI_MAX_VIEWS];
    for (int i = 0; i < n; i++) {
        if (!finite_n(R_wc[i], 9) || !finite_n(p_wc[i], 3) || !finite_n(f[i], 3)) return -1;
        real q[3];
        for (int k = 0; k < 3; k++)
            q[k] = real(R_wc[i][3 * k]) * real(f[i][0]) + real(R_wc[i][3 * k + 1]) * real(f[i][1]) +
                   real(R_wc[i][3 * k + 2]) * real(f[i][2]);
        const real nq = dot3(q, q);
        if (!(to_f(nq) > 1e-12f)) return -1;
        const real s = real(1.0f) / vsqrt(nq);
        for (int k = 0; k < 3; k++) {
            fw[i][k] = q[k] * s;
            c[i][k] = real(p_wc[i][k]) - real(p_wc[0][k]);  // relative to the first centre
        }
        w[i] = real(1.0f);
    }
    real par = real(0.0f);
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) par = vio::vmax(par, angle3(fw[i], fw[j]));
    r.parallax_deg = to_f(par) * (180.0f / 3.14159265f);

    real Y[3] = {real(0.0f), real(0.0f), real(0.0f)};
    if (iters < 0) iters = 0;
    for (int it = 0; it <= iters; it++) {
        // A = sum w (I - f f^T), b = sum w (I - f f^T) c
        real A[6] = {real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f), real(0.0f)};  // xx xy xz yy yz zz
        real b[3] = {real(0.0f), real(0.0f), real(0.0f)};
        for (int i = 0; i < n; i++) {
            const real *g = fw[i];
            const real fc = dot3(g, c[i]);
            A[0] = A[0] + w[i] * (real(1.0f) - g[0] * g[0]);
            A[1] = A[1] - w[i] * g[0] * g[1];
            A[2] = A[2] - w[i] * g[0] * g[2];
            A[3] = A[3] + w[i] * (real(1.0f) - g[1] * g[1]);
            A[4] = A[4] - w[i] * g[1] * g[2];
            A[5] = A[5] + w[i] * (real(1.0f) - g[2] * g[2]);
            for (int k = 0; k < 3; k++) b[k] = b[k] + w[i] * (c[i][k] - g[k] * fc);
        }
        // symmetric 3x3 inverse by cofactors
        const real c00 = A[3] * A[5] - A[4] * A[4], c01 = A[2] * A[4] - A[1] * A[5], c02 = A[1] * A[4] - A[2] * A[3];
        const real c11 = A[0] * A[5] - A[2] * A[2], c12 = A[1] * A[2] - A[0] * A[4], c22 = A[0] * A[3] - A[1] * A[1];
        const real det = A[0] * c00 + A[1] * c01 + A[2] * c02;
        const real tr3 = (A[0] + A[3] + A[5]) * real(1.0f / 3.0f);
        if (!(to_f(det) > 1e-8f * to_f(tr3 * tr3 * tr3))) {
            r.status = -2;
            if (rep) *rep = r;
            return -2;
        }
        const real id = real(1.0f) / det;
        Y[0] = (c00 * b[0] + c01 * b[1] + c02 * b[2]) * id;
        Y[1] = (c01 * b[0] + c11 * b[1] + c12 * b[2]) * id;
        Y[2] = (c02 * b[0] + c12 * b[1] + c22 * b[2]) * id;
        if (it == iters) break;
        // re-weight by 1 / depth^2: perpendicular distance / depth ~ angular error
        for (int i = 0; i < n; i++) {
            const real d[3] = {Y[0] - c[i][0], Y[1] - c[i][1], Y[2] - c[i][2]};
            const real z = dot3(d, fw[i]);
            const real z2 = vio::vmax(z * z, real(1e-4f));
            w[i] = real(1.0f) / z2;
        }
    }
    real sum = real(0.0f), mx = real(0.0f);
    bool front = true;
    for (int i = 0; i < n; i++) {
        const real d[3] = {Y[0] - c[i][0], Y[1] - c[i][1], Y[2] - c[i][2]};
        const real z = dot3(d, fw[i]);
        if (!(to_f(z) > 0.0f)) front = false;
        const real a = angle3(d, fw[i]);
        sum = sum + a * a;
        mx = vio::vmax(mx, a);
        if (i == 0) r.depth0 = to_f(z);
    }
    for (int k = 0; k < 3; k++) X[k] = to_f(Y[k] + real(p_wc[0][k]));
    r.rms_angle = to_f(vsqrt(sum / real((float)n)));
    r.max_angle = to_f(mx);
    r.status = front ? 0 : -3;
    if (!finite_n(X, 3)) r.status = -2;
    if (rep) *rep = r;
    return r.status;
}

extern "C" int vio_depth_from_two(const float f_r[3], const float R_rc[9], const float t_rc[3], const float f_c[3],
                                  float *depth)
{
    PhaseScope ps(VIO_PHASE_DEPTH_FILTER);
    // z f_r = t + l R f_c in the least-squares sense
    const real fr[3] = {real(f_r[0]), real(f_r[1]), real(f_r[2])}, t[3] = {real(t_rc[0]), real(t_rc[1]), real(t_rc[2])};
    real g[3];
    for (int k = 0; k < 3; k++)
        g[k] = real(R_rc[3 * k]) * real(f_c[0]) + real(R_rc[3 * k + 1]) * real(f_c[1]) + real(R_rc[3 * k + 2]) * real(f_c[2]);
    const real nr = dot3(fr, fr), ng = dot3(g, g), cg = dot3(fr, g);
    const real det = nr * ng - cg * cg;
    if (!(to_f(det) > 1e-8f * to_f(nr * ng))) return 0;
    const real b0 = dot3(fr, t), b1 = -dot3(g, t);
    // [nr -cg; -cg ng] [z l] = [b0 b1]
    const real z = (ng * b0 + cg * b1) / det, l = (cg * b0 + nr * b1) / det;
    if (!(to_f(z) > 0.0f) || !(to_f(l) > 0.0f)) return 0;
    *depth = to_f(z * vsqrt(nr));  // metric depth along the (possibly unnormalised) ray
    return isfinite(*depth) ? 1 : 0;
}

extern "C" float vio_depth_tau_inv(const float f_r[3], const float t_rc[3], float z, float px_angle)
{
    PhaseScope ps(VIO_PHASE_DEPTH_FILTER);
    const real f[3] = {real(f_r[0]), real(f_r[1]), real(f_r[2])}, t[3] = {real(t_rc[0]), real(t_rc[1]), real(t_rc[2])};
    const real zz = real(z);
    const real a[3] = {f[0] * zz - t[0], f[1] * zz - t[1], f[2] * zz - t[2]}, mt[3] = {-t[0], -t[1], -t[2]};
    const real tn = vsqrt(dot3(t, t));
    const real alpha = angle3(f, t), beta = angle3(a, mt);
    const real bp = beta + real(px_angle);
    const real gp = real(3.14159265f) - alpha - bp;
    if (!(to_f(gp) > 1e-6f) || !(to_f(tn) > 0.0f)) return 1e6f;  // no baseline: uninformative
    const real zp = tn * vio::vsin(bp) / vio::vsin(gp);
    const real tau = zp - zz;
    const real lo = vio::vmax(zz - tau, real(1e-6f));
    const real ti = real(0.5f) * (real(1.0f) / lo - real(1.0f) / (zz + tau));
    const float out = to_f(ti);
    return isfinite(out) && out > 0.0f ? out : 1e6f;
}

extern "C" void vio_depth_seed_init(VioDepthSeed *s, float depth_mean, float depth_min)
{
    s->mu = 1.0f / depth_mean;
    s->range = 1.0f / depth_min;
    s->sigma2 = s->range * s->range / 36.0f;
    s->a = 10.0f;
    s->b = 10.0f;
    s->updates = 0;
}

extern "C" int vio_depth_seed_update(VioDepthSeed *s, float x, float tau)
{
    PhaseScope ps(VIO_PHASE_DEPTH_FILTER);
    const real mu = real(s->mu), sg2 = real(s->sigma2), a = real(s->a), b = real(s->b), xx = real(x);
    const real tau2 = real(tau) * real(tau);
    const real ns2 = sg2 + tau2;
    const real s2 = real(1.0f) / (real(1.0f) / sg2 + real(1.0f) / tau2);
    const real m = s2 * (mu / sg2 + xx / tau2);
    const real dx = xx - mu;
    real C1 = a / (a + b) * vio::vexp(real(-0.5f) * dx * dx / ns2) / vsqrt(real(6.2831853f) * ns2);
    real C2 = b / (a + b) / real(s->range);
    const real nC = C1 + C2;
    if (!(to_f(nC) > 0.0f)) return -1;
    C1 = C1 / nC;
    C2 = C2 / nC;
    const real ab1 = a + b + real(1.0f), ab2 = a + b + real(2.0f);
    const real F = C1 * (a + real(1.0f)) / ab1 + C2 * a / ab1;
    const real E = C1 * (a + real(1.0f)) * (a + real(2.0f)) / (ab1 * ab2) + C2 * a * (a + real(1.0f)) / (ab1 * ab2);
    const real mu_n = C1 * m + C2 * mu;
    const real sg2_n = C1 * (s2 + m * m) + C2 * (sg2 + mu * mu) - mu_n * mu_n;
    const real a_n = (E - F) / (F - E / F);
    const real b_n = a_n * (real(1.0f) - F) / F;
    const float o[4] = {to_f(mu_n), to_f(sg2_n), to_f(a_n), to_f(b_n)};
    if (!finite_n(o, 4) || !(o[1] > 0.0f) || !(o[2] > 0.0f) || !(o[3] > 0.0f)) return -1;
    s->mu = o[0], s->sigma2 = o[1], s->a = o[2], s->b = o[3];
    s->updates++;
    return 0;
}

extern "C" int vio_depth_seed_status(const VioDepthSeed *s, float conv_ratio, float min_inlier, float drop_inlier)
{
    const float inl = s->a / (s->a + s->b);
    if (inl < drop_inlier) return -1;
    if (sqrtf(s->sigma2) < s->range / conv_ratio && inl >= min_inlier) return 1;
    return 0;
}
