// 2D z-band occupancy, distance transforms and costmap (local mapping track). Written from
// Felzenszwalb & Huttenlocher, "Distance Transforms of Sampled Functions" (2012) and the
// classic Chamfer sweeps (Borgefors 1986); no external code.
#include "vio/esdf2d.h"

#include <math.h>
#include <string.h>

#include "vio/opcount.h"
#include "vio/real.h"

using vio::PhaseScope;
using vio::real;
using vio::to_f;

namespace {

const float kInf = 1e20f;

// 1D squared distance transform of f (n samples) into d (lower envelope of parabolas); v (n ints),
// z (n + 1) scratch. Infinite samples are kInf: their parabolas lose every intersection.
void edt1d(const real *f, int n, real *d, int *v, real *z)
{
    int k = 0;
    v[0] = 0;
    z[0] = real(-3e38f);  // finite sentinels (fast-math safe)
    z[1] = real(3e38f);
    for (int q = 1; q < n; q++) {
        real s;
        for (;;) {
            const int p = v[k];
            s = ((f[q] + real((float)(q * q))) - (f[p] + real((float)(p * p)))) / real((float)(2 * (q - p)));
            if (to_f(s) <= to_f(z[k])) {
                k--;  // z[0] = -3e38 stops this at k = 0
                continue;
            }
            break;
        }
        k++;
        v[k] = q;
        z[k] = s;
        z[k + 1] = real(3e38f);
    }
    k = 0;
    for (int q = 0; q < n; q++) {
        while (to_f(z[k + 1]) < (float)q) k++;
        const real dq = real((float)(q - v[k]));
        d[q] = dq * dq + f[v[k]];
    }
}

// squared EDT of a binary map (obstacle = 1) in grid units
void edt2d(int w, int h, const uint8_t *obst, real *out, real *f, real *d, int *v, real *z)
{
    for (int x = 0; x < w; x++) {  // columns
        for (int y = 0; y < h; y++) f[y] = obst[y * w + x] ? real(0.0f) : real(kInf);
        edt1d(f, h, d, v, z);
        for (int y = 0; y < h; y++) out[y * w + x] = d[y];
    }
    for (int y = 0; y < h; y++) {  // rows
        for (int x = 0; x < w; x++) f[x] = out[y * w + x];
        edt1d(f, w, d, v, z);
        for (int x = 0; x < w; x++) out[y * w + x] = d[x];
    }
}

void chamfer2d(int w, int h, const uint8_t *obst, int mask, real *dd)
{
    const real a = real(1.0f), b = real(1.41421356f), c = real(2.23606798f);
    for (int i = 0; i < w * h; i++) dd[i] = obst[i] ? real(0.0f) : real(kInf);
    struct Off {
        int dx, dy;
        real wgt;
    };
    const Off fwd[] = {{-1, 0, a}, {-1, -1, b}, {0, -1, a}, {1, -1, b}, {-2, -1, c}, {-1, -2, c}, {1, -2, c}, {2, -1, c}};
    const int nf = mask == 5 ? 8 : 4;
    for (int pass = 0; pass < 2; pass++) {
        const int sgn = pass == 0 ? 1 : -1;
        for (int yy = 0; yy < h; yy++) {
            const int y = pass == 0 ? yy : h - 1 - yy;
            for (int xx = 0; xx < w; xx++) {
                const int x = pass == 0 ? xx : w - 1 - xx;
                real best = dd[y * w + x];
                for (int k = 0; k < nf; k++) {
                    const int nx = x + sgn * fwd[k].dx, ny = y + sgn * fwd[k].dy;
                    if (nx < 0 || ny < 0 || nx >= w || ny >= h) continue;
                    const real cand = dd[ny * w + nx] + fwd[k].wgt;
                    if (to_f(cand) < to_f(best)) best = cand;
                }
                dd[y * w + x] = best;
            }
        }
    }
}

}  // namespace

extern "C" int vio_tsdf_zband(const VioTsdf *m, const VioGrid2D *g, float zmin, float zmax, float occ_dist,
                              int min_weight, int min_hits, uint8_t *cells, VioArena *scratch, VioZbandStats *st)
{
    PhaseScope ps(VIO_PHASE_ESDF);
    if (min_hits < 1) min_hits = 1;
    if (!m || !g || !cells || g->width < 1 || g->height < 1 || !(g->res > 0.0f) || !(zmax > zmin) || !scratch) return -1;
    const int W = g->width, H = g->height;
    const size_t mark = vio_arena_mark(scratch);
    // per cell: observed flag | occupied flag, and the sign of the last observed voxel per (cell, z) is
    // tracked through the column order inside a block only (sign changes across block borders are
    // caught by |sdf| <= occ_dist, since a crossing leaves a voxel within half a voxel of the surface)
    memset(cells, VIO_CELL_UNKNOWN, (size_t)W * H);
    const VioTsdfConfig &c = m->cfg;
    const int B = c.block, NV = B * B * B;
    const float bl = c.voxel * B, tr = c.trunc / 32767.0f;
    int nb = 0;
    for (int id = 0; id < m->nblocks; id++) {
        const float bx0 = m->coord[id][0] * bl, by0 = m->coord[id][1] * bl, bz0 = m->coord[id][2] * bl;
        if (bz0 + bl < zmin || bz0 > zmax || bx0 + bl < g->ox || by0 + bl < g->oy || bx0 > g->ox + W * g->res ||
            by0 > g->oy + H * g->res)
            continue;
        nb++;
        const VioTsdfVoxel *vb = m->vox + (size_t)id * NV;
        const int k0 = (int)fmaxf(0.0f, ceilf((zmin - bz0) / c.voxel - 0.5f));
        const int k1 = (int)fminf((float)(B - 1), floorf((zmax - bz0) / c.voxel - 0.5f));
        for (int j = 0; j < B; j++) {
            const int cy = (int)floorf((by0 + (j + 0.5f) * c.voxel - g->oy) / g->res);
            if (cy < 0 || cy >= H) continue;
            for (int i = 0; i < B; i++) {
                const int cx = (int)floorf((bx0 + (i + 0.5f) * c.voxel - g->ox) / g->res);
                if (cx < 0 || cx >= W) continue;
                uint8_t &cell = cells[cy * W + cx];
                if (cell == VIO_CELL_OCC) continue;
                int prev = 0;  // sign of the previous observed voxel below in this block column
                for (int k = k0; k <= k1; k++) {
                    const VioTsdfVoxel &v = vb[(k * B + j) * B + i];
                    if (v.hits >= min_hits) {  // endpoint evidence: a measured surface point in this voxel
                        cell = VIO_CELL_OCC;
                        break;
                    }
                    if (v.w == 0) {
                        prev = 0;
                        continue;
                    }
                    // occupancy evidence counts from one observation, free space needs min_weight:
                    // a doubtful cell errs towards an obstacle (grazing views of horizontal surfaces
                    // see the voxels around them only a few times)
                    const real sdf = real((float)v.sdf) * real(tr);
                    const int sg = to_f(sdf) >= 0.0f ? 1 : -1;
                    if (to_f(vio::vabs(sdf)) <= occ_dist || (prev && sg != prev)) {
                        cell = VIO_CELL_OCC;
                        break;
                    }
                    if (sg > 0 && v.w >= min_weight) cell = VIO_CELL_FREE;  // behind a surface is never free
                    prev = sg;
                }
            }
        }
    }
    VioZbandStats s = {};
    s.blocks = nb;
    for (int i = 0; i < W * H; i++) {
        s.occupied += cells[i] == VIO_CELL_OCC;
        s.free_cells += cells[i] == VIO_CELL_FREE;
        s.unknown += cells[i] == VIO_CELL_UNKNOWN;
    }
    if (st) *st = s;
    vio_arena_release(scratch, mark);
    return 0;
}

extern "C" int vio_esdf2d(const VioGrid2D *g, const uint8_t *cells, int unknown_is_obstacle, int signed_dist, int method,
                          float *dist, VioArena *scratch)
{
    PhaseScope ps(VIO_PHASE_ESDF);
    if (!g || !cells || !dist || !scratch || g->width < 1 || g->height < 1 || (method != 0 && method != 3 && method != 5))
        return -1;
    const int W = g->width, H = g->height, N = W * H, L = W > H ? W : H;
    const size_t mark = vio_arena_mark(scratch);
    uint8_t *obst = (uint8_t *)vio_arena_alloc(scratch, (size_t)N, 64);
    real *d2 = (real *)vio_arena_alloc(scratch, sizeof(real) * N, 64);
    real *d2n = signed_dist ? (real *)vio_arena_alloc(scratch, sizeof(real) * N, 64) : nullptr;
    real *f = (real *)vio_arena_alloc(scratch, sizeof(real) * L, 64);
    real *d = (real *)vio_arena_alloc(scratch, sizeof(real) * L, 64);
    real *z = (real *)vio_arena_alloc(scratch, sizeof(real) * (L + 1), 64);
    int *v = (int *)vio_arena_alloc(scratch, sizeof(int) * L, 64);
    if (!obst || !d2 || (signed_dist && !d2n) || !f || !d || !z || !v) {
        vio_arena_release(scratch, mark);
        return -2;
    }
    for (int i = 0; i < N; i++)
        obst[i] = cells[i] == VIO_CELL_OCC || (unknown_is_obstacle && cells[i] == VIO_CELL_UNKNOWN);
    const real res = real(g->res);
    auto run = [&](const uint8_t *o, real *out) {
        if (method == 0) {
            edt2d(W, H, o, out, f, d, v, z);
            for (int i = 0; i < N; i++) out[i] = to_f(out[i]) >= kInf ? real(INFINITY) : vio::vsqrt(out[i]) * res;
        } else {
            chamfer2d(W, H, o, method, out);
            for (int i = 0; i < N; i++) out[i] = to_f(out[i]) >= kInf ? real(INFINITY) : out[i] * res;
        }
    };
    run(obst, d2);
    if (signed_dist) {
        for (int i = 0; i < N; i++) obst[i] = !obst[i];
        run(obst, d2n);
        for (int i = 0; i < N; i++)
            if (!obst[i]) d2[i] = -d2n[i];  // obstacle cell: minus the distance to free space
    }
    for (int i = 0; i < N; i++) dist[i] = to_f(d2[i]);
    vio_arena_release(scratch, mark);
    return 0;
}

extern "C" void vio_costmap2d(const VioGrid2D *g, const uint8_t *cells, const float *dist, float inscribed_r,
                              float inflation_r, float cost_scale, uint8_t *cost)
{
    PhaseScope ps(VIO_PHASE_ESDF);
    const int N = g->width * g->height;
    for (int i = 0; i < N; i++) {
        const float dd = dist[i];
        if (cells[i] == VIO_CELL_OCC || dd <= 0.0f) {
            cost[i] = 254;
        } else if (dd <= inscribed_r) {
            cost[i] = 253;
        } else if (dd <= inflation_r) {
            const float cc = 252.0f * to_f(vio::vexp(real(-cost_scale * (dd - inscribed_r))));
            cost[i] = (uint8_t)(cc < 1.0f ? 1 : (int)cc);
        } else {
            cost[i] = cells[i] == VIO_CELL_UNKNOWN ? 255 : 0;
        }
        if (cells[i] == VIO_CELL_UNKNOWN && cost[i] < 253) cost[i] = 255;
    }
}
