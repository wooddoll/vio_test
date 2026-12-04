// Sparse image alignment (dev_plan E5). Formulation: Forster, Pizzoli, Scaramuzza, "SVO: Fast
// Semi-Direct Monocular Visual Odometry", ICRA 2014 (sparse model-based image alignment,
// inverse compositional, coarse to fine), plus an affine brightness model. No external code.
#include "vio/sparse_align.h"

#include <math.h>
#include <string.h>

namespace {

const int P = VIO_SA_PATCH, PP = VIO_SA_PATCH * VIO_SA_PATCH;

inline float sample(const VioImage &im, float x, float y)  // bilinear, caller checks bounds
{
    const int x0 = (int)x, y0 = (int)y;
    const float ax = x - (float)x0, ay = y - (float)y0;
    const uint8_t *r0 = im.data + y0 * im.stride + x0, *r1 = r0 + im.stride;
    return (1.0f - ay) * ((1.0f - ax) * r0[0] + ax * r0[1]) + ay * ((1.0f - ax) * r1[0] + ax * r1[1]);
}

inline bool inside(const VioImage &im, float x, float y, float m)
{
    return x >= m && y >= m && x < (float)im.width - 1.0f - m && y < (float)im.height - 1.0f - m;
}

inline void rot_apply(const float *R, const float *p, float *q)
{
    for (int k = 0; k < 3; k++) q[k] = R[3 * k] * p[0] + R[3 * k + 1] * p[1] + R[3 * k + 2] * p[2];
}

void so3_exp(const float *w, float *R)
{
    const float th2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    float a, b;
    if (th2 < 1e-8f) {
        a = 1.0f - th2 / 6.0f;
        b = 0.5f - th2 / 24.0f;
    } else {
        const float th = sqrtf(th2);
        a = sinf(th) / th;
        b = (1.0f - cosf(th)) / th2;
    }
    const float x = w[0], y = w[1], z = w[2];
    R[0] = 1.0f - b * (y * y + z * z);
    R[1] = -a * z + b * x * y;
    R[2] = a * y + b * x * z;
    R[3] = a * z + b * x * y;
    R[4] = 1.0f - b * (x * x + z * z);
    R[5] = -a * x + b * y * z;
    R[6] = -a * y + b * x * z;
    R[7] = a * x + b * y * z;
    R[8] = 1.0f - b * (x * x + y * y);
}

// level-l pixel of camera point p (false if not projectable)
inline bool proj_l(const VioCamera *cam, const float *p, float s, float *uv)
{
    if (!vio_cam_project(cam, p, uv)) return false;
    uv[0] = (uv[0] + 0.5f) * s - 0.5f;
    uv[1] = (uv[1] + 0.5f) * s - 0.5f;
    return true;
}

// Cholesky solve of the m x m system A x = b (A row-major, overwritten). false if not PD.
bool chol_solve(int m, float *A, float *b)
{
    for (int j = 0; j < m; j++) {
        float d = A[j * m + j];
        for (int k = 0; k < j; k++) d -= A[j * m + k] * A[j * m + k];
        if (!(d > 1e-12f)) return false;
        const float l = sqrtf(d);
        A[j * m + j] = l;
        for (int i = j + 1; i < m; i++) {
            float x = A[i * m + j];
            for (int k = 0; k < j; k++) x -= A[i * m + k] * A[j * m + k];
            A[i * m + j] = x / l;
        }
    }
    for (int i = 0; i < m; i++) {
        float x = b[i];
        for (int k = 0; k < i; k++) x -= A[i * m + k] * b[k];
        b[i] = x / A[i * m + i];
    }
    for (int i = m - 1; i >= 0; i--) {
        float x = b[i];
        for (int k = i + 1; k < m; k++) x -= A[k * m + i] * b[k];
        b[i] = x / A[i * m + i];
    }
    return true;
}

struct Level {
    float s;
    // per point
    float *p;      // 3: reference camera point
    float *M;      // 6: d(uv_l)/dp at p (2x3)
    float *c;      // 2: reference patch centre (level px)
    uint8_t *ok;   // reference patch inside the image
    // per patch pixel (n x 16)
    float *Ir, *gx, *gy;
};

// residuals, weights and normal equations for the current pose; returns the weighted cost
// (Huber), the plain sum of squares in *sse and the number of patches used in *used
float accumulate(const VioCamera *cam, const VioImage &cur, const Level &L, int n, const float *R, const float *t,
                 float alpha, float beta, const SaOptions *o, float *H, float *g, float *sse, int *used, int np)
{
    const float offs[P] = {-1.5f, -0.5f, 0.5f, 1.5f};
    if (H) {
        memset(H, 0, sizeof(float) * np * np);
        memset(g, 0, sizeof(float) * np);
    }
    float cost = 0.0f, sq = 0.0f;
    int cnt = 0;
    for (int i = 0; i < n; i++) {
        if (!L.ok[i]) continue;
        const float *p = L.p + 3 * i;
        float q[3], uv[2];
        rot_apply(R, p, q);
        q[0] += t[0], q[1] += t[1], q[2] += t[2];
        if (!proj_l(cam, q, L.s, uv)) continue;
        if (!inside(cur, uv[0] - 1.5f, uv[1] - 1.5f, 0.0f) || !inside(cur, uv[0] + 1.5f, uv[1] + 1.5f, 0.0f)) continue;
        cnt++;
        const float *M = L.M + 6 * i;
        for (int k = 0; k < PP; k++) {
            const int j = i * PP + k;
            const float ir = L.Ir[j];
            const float r = sample(cur, uv[0] + offs[k % P], uv[1] + offs[k / P]) - ((1.0f + alpha) * ir + beta);
            const float ar = fabsf(r);
            float w = 1.0f;
            if (o->huber > 0.0f && ar > o->huber) w = o->huber / ar;
            cost += o->huber > 0.0f && ar > o->huber ? o->huber * (2.0f * ar - o->huber) : r * r;
            sq += r * r;
            if (!H) continue;
            // J = [-(a), -(p x a), -Ir, -1],  a = g^T M (reference side, inverse compositional)
            const float a0 = L.gx[j] * M[0] + L.gy[j] * M[3], a1 = L.gx[j] * M[1] + L.gy[j] * M[4],
                        a2 = L.gx[j] * M[2] + L.gy[j] * M[5];
            float J[8];
            J[0] = -a0;
            J[1] = -a1;
            J[2] = -a2;
            J[3] = -(p[1] * a2 - p[2] * a1);
            J[4] = -(p[2] * a0 - p[0] * a2);
            J[5] = -(p[0] * a1 - p[1] * a0);
            J[6] = -ir;
            J[7] = -1.0f;
            for (int x = 0; x < np; x++) {
                const float wx = w * J[x];
                g[x] += wx * r;
                for (int y = x; y < np; y++) H[x * np + y] += wx * J[y];
            }
        }
    }
    if (H)
        for (int x = 0; x < np; x++)
            for (int y = 0; y < x; y++) H[x * np + y] = H[y * np + x];
    *sse = sq;
    *used = cnt;
    return cost;
}
}  // namespace

extern "C" int vio_pyramid_build(const VioImage *base, int levels, VioArena *arena, VioImage *out)
{
    if (levels < 1) return 0;
    out[0] = *base;
    int l = 1;
    for (; l < levels; l++) {
        const VioImage &a = out[l - 1];
        const int w = a.width / 2, h = a.height / 2;
        if (w < 16 || h < 16) break;
        uint8_t *buf = static_cast<uint8_t *>(vio_arena_alloc(arena, (size_t)w * h, 64));
        if (!buf) break;
        for (int y = 0; y < h; y++) {
            const uint8_t *r0 = a.data + 2 * y * a.stride, *r1 = r0 + a.stride;
            for (int x = 0; x < w; x++)
                buf[y * w + x] = (uint8_t)((r0[2 * x] + r0[2 * x + 1] + r1[2 * x] + r1[2 * x + 1] + 2) >> 2);
        }
        out[l] = VioImage{buf, w, h, w};
    }
    return l;
}

extern "C" void vio_sa_default_options(SaOptions *o)
{
    o->max_level = 4;
    o->min_level = 1;
    o->max_iter = 30;
    o->eps = 1e-5f;
    o->affine = 1;
    o->huber = 10.0f;
}

extern "C" int vio_sparse_align(const VioCamera *cam, const VioImage *ref_pyr, const VioImage *cur_pyr, int n,
                                const float *u, const float *v, const float *z, float R_cr[9], float t_cr[3],
                                VioArena *arena, const SaOptions *o, SaReport *rep)
{
    memset(rep, 0, sizeof(*rep));
    if (!cam || !ref_pyr || !cur_pyr || n <= 0 || !o || o->max_level >= VIO_SA_MAX_LEVELS || o->min_level < 0 ||
        o->min_level > o->max_level)
        return rep->status = -1;
    const size_t mark = vio_arena_mark(arena);
    Level L;
    L.p = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * 3 * n, 64));
    L.M = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * 6 * n, 64));
    L.c = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * 2 * n, 64));
    L.ok = static_cast<uint8_t *>(vio_arena_alloc(arena, n, 64));
    L.Ir = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * PP * n, 64));
    L.gx = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * PP * n, 64));
    L.gy = static_cast<float *>(vio_arena_alloc(arena, sizeof(float) * PP * n, 64));
    if (!L.p || !L.M || !L.c || !L.ok || !L.Ir || !L.gx || !L.gy) {
        vio_arena_release(arena, mark);
        return rep->status = -2;
    }
    // reference points (level independent)
    float zsum = 0.0f;
    int zn = 0;
    for (int i = 0; i < n; i++) {
        float f[3];
        const float uv[2] = {u[i], v[i]};
        L.ok[i] = 0;
        if (!(z[i] > 0.0f) || !vio_cam_unproject(cam, uv, f) || !(f[2] > 1e-6f)) {
            L.p[3 * i] = L.p[3 * i + 1] = L.p[3 * i + 2] = 0.0f;
            continue;
        }
        const float k = z[i] / f[2];
        L.p[3 * i] = f[0] * k;
        L.p[3 * i + 1] = f[1] * k;
        L.p[3 * i + 2] = z[i];
        zsum += z[i];
        zn++;
    }
    const float zmean = zn ? zsum / (float)zn : 1.0f;
    float alpha = 0.0f, beta = 0.0f;
    const int np = o->affine ? 8 : 6;
    const float offs[P] = {-1.5f, -0.5f, 0.5f, 1.5f};
    int status = 0;
    float sse = 0.0f;
    int used = 0;
    for (int lev = o->max_level; lev >= o->min_level; lev--) {
        const VioImage &ref = ref_pyr[lev], &cur = cur_pyr[lev];
        L.s = 1.0f / (float)(1 << lev);
        // reference patches, gradients, projection Jacobians (once per level)
        int valid = 0;
        for (int i = 0; i < n; i++) {
            const float *p = L.p + 3 * i;
            if (!(p[2] > 0.0f)) {
                L.ok[i] = 0;
                continue;
            }
            float c[2];
            L.ok[i] = proj_l(cam, p, L.s, c) && inside(ref, c[0] - 1.5f, c[1] - 1.5f, 1.0f) &&
                      inside(ref, c[0] + 1.5f, c[1] + 1.5f, 1.0f);
            if (!L.ok[i]) continue;
            L.c[2 * i] = c[0];
            L.c[2 * i + 1] = c[1];
            for (int a = 0; a < 3; a++) {  // numeric d(uv_l)/dp, central differences
                const float h = 1e-4f * (fabsf(p[2]) + 1e-3f);
                float pp[3] = {p[0], p[1], p[2]}, pm[3] = {p[0], p[1], p[2]}, up[2], um[2];
                pp[a] += h;
                pm[a] -= h;
                if (!proj_l(cam, pp, L.s, up) || !proj_l(cam, pm, L.s, um)) {
                    L.ok[i] = 0;
                    break;
                }
                L.M[6 * i + a] = (up[0] - um[0]) / (2.0f * h);
                L.M[6 * i + 3 + a] = (up[1] - um[1]) / (2.0f * h);
            }
            if (!L.ok[i]) continue;
            for (int k = 0; k < PP; k++) {
                const float x = c[0] + offs[k % P], y = c[1] + offs[k / P];
                const int j = i * PP + k;
                L.Ir[j] = sample(ref, x, y);
                L.gx[j] = 0.5f * (sample(ref, x + 1.0f, y) - sample(ref, x - 1.0f, y));
                L.gy[j] = 0.5f * (sample(ref, x, y + 1.0f) - sample(ref, x, y - 1.0f));
            }
            valid++;
        }
        float H[64], g[64];
        float cost = accumulate(cam, cur, L, n, R_cr, t_cr, alpha, beta, o, H, g, &sse, &used, np);
        rep->patches[lev] = used;
        if (used < 6 || valid < 6) {
            status = -3;
            break;
        }
        for (int it = 0; it < o->max_iter; it++) {
            float A[64], d[8];
            memcpy(A, H, sizeof(float) * np * np);
            for (int x = 0; x < np; x++) d[x] = -g[x];
            if (!chol_solve(np, A, d)) break;
            // T <- T exp(-xi): R' = R exp(-w), t' = t - R V(-w) v ~ t - R v (first order)
            const float mw[3] = {-d[3], -d[4], -d[5]};
            float E[9], Rn[9], tn[3], Rv[3];
            so3_exp(mw, E);
            for (int r = 0; r < 3; r++)
                for (int cc = 0; cc < 3; cc++)
                    Rn[3 * r + cc] = R_cr[3 * r] * E[cc] + R_cr[3 * r + 1] * E[3 + cc] + R_cr[3 * r + 2] * E[6 + cc];
            const float dv[3] = {d[0], d[1], d[2]};
            rot_apply(R_cr, dv, Rv);
            for (int k = 0; k < 3; k++) tn[k] = t_cr[k] - Rv[k];
            const float an = o->affine ? alpha + d[6] : alpha, bn = o->affine ? beta + d[7] : beta;
            float sse_n;
            int used_n;
            float Hn[64], gn[64];
            const float cn = accumulate(cam, cur, L, n, Rn, tn, an, bn, o, Hn, gn, &sse_n, &used_n, np);
            rep->iterations[lev]++;
            // accept only a decrease of the mean cost over the patches that stayed visible
            if (used_n < 6 || cn / (float)used_n > cost / (float)used) break;
            memcpy(R_cr, Rn, sizeof(Rn));
            memcpy(t_cr, tn, sizeof(tn));
            alpha = an;
            beta = bn;
            cost = cn;
            sse = sse_n;
            used = used_n;
            memcpy(H, Hn, sizeof(Hn));
            memcpy(g, gn, sizeof(gn));
            const float step = sqrtf(d[3] * d[3] + d[4] * d[4] + d[5] * d[5]) +
                               sqrtf(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / zmean;
            if (step < o->eps) break;
        }
    }
    rep->alpha = alpha;
    rep->beta = beta;
    rep->final_rms = used ? sqrtf(sse / (float)(used * PP)) : 0.0f;
    vio_arena_release(arena, mark);
    return rep->status = status;
}
