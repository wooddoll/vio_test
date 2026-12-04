// Voxel-centric projective TSDF (local mapping track). Written from the KinectFusion / voxel
// hashing formulation (Newcombe 2011, Niessner 2013); no external code.
#include "vio/tsdf.h"

#include <math.h>
#include <string.h>

#include "vio/opcount.h"
#include "vio/real.h"

using vio::PhaseScope;
using vio::real;
using vio::to_f;

namespace {

inline uint32_t hash3(int x, int y, int z)
{
    return (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u;
}

inline int floor_div(float a, float s) { return (int)floorf(a / s); }

int find(const VioTsdf *m, int x, int y, int z)
{
    const uint32_t mask = (uint32_t)m->hash_size - 1u;
    for (uint32_t h = hash3(x, y, z) & mask, n = 0; n < (uint32_t)m->hash_size; h = (h + 1u) & mask, n++) {
        const int32_t id = m->hash[h];
        if (id < 0) return -1;
        if (m->coord[id][0] == x && m->coord[id][1] == y && m->coord[id][2] == z) return id;
    }
    return -1;
}

// find or allocate; -1 when the pool is full or the coordinates do not fit int16
int find_or_add(VioTsdf *m, int x, int y, int z, bool *added)
{
    *added = false;
    if (x < -32767 || x > 32767 || y < -32767 || y > 32767 || z < -32767 || z > 32767) return -1;
    const uint32_t mask = (uint32_t)m->hash_size - 1u;
    uint32_t h = hash3(x, y, z) & mask;
    for (uint32_t n = 0; n < (uint32_t)m->hash_size; h = (h + 1u) & mask, n++) {
        const int32_t id = m->hash[h];
        if (id < 0) break;
        if (m->coord[id][0] == x && m->coord[id][1] == y && m->coord[id][2] == z) return id;
    }
    if (m->nblocks >= m->cfg.max_blocks || m->hash[h] >= 0) return -1;
    const int id = m->nblocks++;
    m->coord[id][0] = (int16_t)x, m->coord[id][1] = (int16_t)y, m->coord[id][2] = (int16_t)z;
    const int nv = m->cfg.block * m->cfg.block * m->cfg.block;
    memset(m->vox + (size_t)id * nv, 0, sizeof(VioTsdfVoxel) * nv);
    m->stamp[id] = 0;
    m->hash[h] = id;
    *added = true;
    return id;
}

void rebuild_hash(VioTsdf *m)
{
    for (int i = 0; i < m->hash_size; i++) m->hash[i] = -1;
    const uint32_t mask = (uint32_t)m->hash_size - 1u;
    for (int id = 0; id < m->nblocks; id++) {
        uint32_t h = hash3(m->coord[id][0], m->coord[id][1], m->coord[id][2]) & mask;
        while (m->hash[h] >= 0) h = (h + 1u) & mask;
        m->hash[h] = id;
    }
}

int hash_size_for(int max_blocks)
{
    int s = 1;
    while (s < 2 * max_blocks) s <<= 1;
    return s;
}

}  // namespace

extern "C" void vio_tsdf_default_config(VioTsdfConfig *c)
{
    c->voxel = 0.05f;
    c->block = 8;
    c->trunc = 0.15f;
    c->max_blocks = 4096;
    c->max_weight = 64;
    c->min_depth = 0.2f;
    c->max_depth = 4.0f;
    c->carve = 1;
    c->pixel_step = 4;
    c->hit_step = 2;
}

extern "C" size_t vio_tsdf_bytes(const VioTsdfConfig *c)
{
    const size_t nb = (size_t)c->max_blocks, nv = (size_t)c->block * c->block * c->block;
    return (size_t)hash_size_for(c->max_blocks) * 4 + nb * (6 + 4 + 4) + nb * nv * sizeof(VioTsdfVoxel) + 5 * 64;
}

extern "C" int vio_tsdf_init(VioTsdf *m, const VioTsdfConfig *c, VioArena *arena)
{
    memset(m, 0, sizeof(*m));
    if (!c || !arena || (c->block != 8 && c->block != 16) || !(c->voxel > 0.0f) || !(c->trunc >= c->voxel) ||
        c->max_blocks < 1 || c->max_weight < 1 || c->max_weight > 255 || c->pixel_step < 1 || c->hit_step < 1)
        return -1;
    m->cfg = *c;
    m->hash_size = hash_size_for(c->max_blocks);
    const size_t nv = (size_t)c->block * c->block * c->block;
    m->hash = (int32_t *)vio_arena_alloc(arena, sizeof(int32_t) * m->hash_size, 64);
    m->coord = (int16_t(*)[3])vio_arena_alloc(arena, sizeof(int16_t) * 3 * c->max_blocks, 64);
    m->stamp = (uint32_t *)vio_arena_alloc(arena, sizeof(uint32_t) * c->max_blocks, 64);
    m->touched = (int32_t *)vio_arena_alloc(arena, sizeof(int32_t) * c->max_blocks, 64);
    m->vox = (VioTsdfVoxel *)vio_arena_alloc(arena, sizeof(VioTsdfVoxel) * nv * c->max_blocks, 64);
    if (!m->hash || !m->coord || !m->stamp || !m->touched || !m->vox) return -2;
    vio_tsdf_clear(m);
    return 0;
}

extern "C" void vio_tsdf_clear(VioTsdf *m)
{
    m->nblocks = 0;
    m->frame = 0;
    for (int i = 0; i < m->hash_size; i++) m->hash[i] = -1;
}

extern "C" int vio_tsdf_integrate(VioTsdf *m, const VioDepthCam *cam, const uint16_t *depth, int stride_px,
                                  float depth_scale, const float R_wc[9], const float p_wc[3], VioArena *scratch,
                                  VioTsdfStats *st)
{
    PhaseScope ps(VIO_PHASE_TSDF);
    VioTsdfStats s = {};
    (void)scratch;  // reserved (per-frame image buffers)
    if (!m || !m->hash || !cam || !depth || !R_wc || !p_wc || stride_px < cam->width || !(depth_scale > 0.0f)) return -1;
    for (int i = 0; i < 9; i++)
        if (!isfinite(R_wc[i])) return -1;
    for (int i = 0; i < 3; i++)
        if (!isfinite(p_wc[i])) return -1;
    const VioTsdfConfig &c = m->cfg;
    const int B = c.block, NV = B * B * B;
    const float bl = c.voxel * B;
    m->frame++;
    if (m->frame == 0) m->frame = 1;  // stamps of new blocks are 0
    int ntouched = 0;

    // 1. allocation: walk the rays of subsampled pixels
    for (int v = c.pixel_step / 2; v < cam->height; v += c.pixel_step)
        for (int u = c.pixel_step / 2; u < cam->width; u += c.pixel_step) {
            const float d = depth[(size_t)v * stride_px + u] * depth_scale;
            if (!(d >= c.min_depth && d <= c.max_depth)) continue;
            const float rx = (u - cam->cx) / cam->fx, ry = (v - cam->cy) / cam->fy;
            const float rn = sqrtf(rx * rx + ry * ry + 1.0f);
            const float wx = R_wc[0] * rx + R_wc[1] * ry + R_wc[2], wy = R_wc[3] * rx + R_wc[4] * ry + R_wc[5],
                        wz = R_wc[6] * rx + R_wc[7] * ry + R_wc[8];
            const float z0 = c.carve ? c.min_depth : fmaxf(c.min_depth, d - c.trunc / rn);
            const float z1 = d + c.trunc / rn;
            const float dz = 0.5f * bl / rn;  // half a block along the ray
            int lx = 1 << 30, ly = 0, lz = 0;
            for (float z = z0;; z += dz) {
                const float zz = z < z1 ? z : z1;
                const int bx = floor_div(p_wc[0] + wx * zz, bl), by = floor_div(p_wc[1] + wy * zz, bl),
                          bz = floor_div(p_wc[2] + wz * zz, bl);
                if (bx != lx || by != ly || bz != lz) {
                    lx = bx, ly = by, lz = bz;
                    bool added;
                    const int id = find_or_add(m, bx, by, bz, &added);
                    if (id < 0) {
                        s.dropped++;
                    } else {
                        s.blocks_new += added;
                        if (m->stamp[id] != m->frame) {
                            m->stamp[id] = m->frame;
                            m->touched[ntouched++] = id;
                        }
                    }
                }
                if (zz >= z1) break;
            }
        }
    // 1b. endpoint evidence: the voxel containing each measured point (every hit_step-th pixel;
    // scatter, independent of the viewing angle, unlike the projective distance, which misses
    // grazing horizontal surfaces). Only blocks allocated above are touched.
    for (int v = c.hit_step / 2; v < cam->height; v += c.hit_step)
        for (int u = c.hit_step / 2; u < cam->width; u += c.hit_step) {
            const float d = depth[(size_t)v * stride_px + u] * depth_scale;
            if (!(d >= c.min_depth && d <= c.max_depth)) continue;
            const float rx = (u - cam->cx) / cam->fx, ry = (v - cam->cy) / cam->fy;
            const float ex = p_wc[0] + (R_wc[0] * rx + R_wc[1] * ry + R_wc[2]) * d,
                        ey = p_wc[1] + (R_wc[3] * rx + R_wc[4] * ry + R_wc[5]) * d,
                        ez = p_wc[2] + (R_wc[6] * rx + R_wc[7] * ry + R_wc[8]) * d;
            const int gx = floor_div(ex, c.voxel), gy = floor_div(ey, c.voxel), gz = floor_div(ez, c.voxel);
            const int bx = gx >= 0 ? gx / B : -((-gx + B - 1) / B), by = gy >= 0 ? gy / B : -((-gy + B - 1) / B),
                      bz = gz >= 0 ? gz / B : -((-gz + B - 1) / B);
            bool added;
            const int id = find_or_add(m, bx, by, bz, &added);
            if (id < 0) {
                s.dropped++;
                continue;
            }
            s.blocks_new += added;
            if (m->stamp[id] != m->frame) {
                m->stamp[id] = m->frame;
                m->touched[ntouched++] = id;
            }
            VioTsdfVoxel &vx = m->vox[(size_t)id * NV + ((gz - bz * B) * B + (gy - by * B)) * B + (gx - bx * B)];
            if (vx.hits < 255) vx.hits++;
            s.hits++;
        }
    s.blocks_marked = ntouched;

    // 2. update every voxel of the marked blocks
    // camera frame of a world point: R_wc^T (p - p_wc); voxel steps are the rows of R_wc^T * voxel
    const real Rt[9] = {real(R_wc[0]), real(R_wc[3]), real(R_wc[6]), real(R_wc[1]), real(R_wc[4]),
                        real(R_wc[7]), real(R_wc[2]), real(R_wc[5]), real(R_wc[8])};
    const real vs = real(c.voxel), fx = real(cam->fx), fy = real(cam->fy), cx = real(cam->cx), cy = real(cam->cy);
    const real inv_tr = real(1.0f / c.trunc), dsc = real(depth_scale);
    const real step[3][3] = {{Rt[0] * vs, Rt[3] * vs, Rt[6] * vs},   // +x voxel in camera frame
                             {Rt[1] * vs, Rt[4] * vs, Rt[7] * vs},   // +y
                             {Rt[2] * vs, Rt[5] * vs, Rt[8] * vs}};  // +z
    const float mind = c.min_depth, maxd = c.max_depth;
    for (int t = 0; t < ntouched; t++) {
        const int id = m->touched[t];
        VioTsdfVoxel *vb = m->vox + (size_t)id * NV;
        // centre of voxel (0,0,0) of the block in the camera frame
        const real o[3] = {real(m->coord[id][0] * bl + 0.5f * c.voxel - p_wc[0]),
                           real(m->coord[id][1] * bl + 0.5f * c.voxel - p_wc[1]),
                           real(m->coord[id][2] * bl + 0.5f * c.voxel - p_wc[2])};
        real pc0[3];
        for (int a = 0; a < 3; a++) pc0[a] = Rt[3 * a] * o[0] + Rt[3 * a + 1] * o[1] + Rt[3 * a + 2] * o[2];
        for (int k = 0; k < B; k++)
            for (int j = 0; j < B; j++) {
                real p[3];
                for (int a = 0; a < 3; a++) p[a] = pc0[a] + step[2][a] * real((float)k) + step[1][a] * real((float)j);
                VioTsdfVoxel *row = vb + (k * B + j) * B;
                for (int i = 0; i < B; i++, p[0] = p[0] + step[0][0], p[1] = p[1] + step[0][1], p[2] = p[2] + step[0][2]) {
                    const float zf = to_f(p[2]);
                    if (!(zf > mind)) continue;
                    const real iz = real(1.0f) / p[2];
                    const float uf = to_f(fx * p[0] * iz + cx), vf = to_f(fy * p[1] * iz + cy);
                    // 2x2 pixels around the projection: all valid and within trunc of each other, else
                    // the voxel sits on a depth discontinuity (silhouette) and its nearest pixel may see
                    // the background through the object: skip (a free-space vote inside an obstacle)
                    if (!(uf >= 0.0f) || !(vf >= 0.0f) || uf >= (float)(cam->width - 1) || vf >= (float)(cam->height - 1)) continue;
                    const int u0 = (int)uf, v0 = (int)vf;
                    const uint16_t *r0 = depth + (size_t)v0 * stride_px + u0, *r1 = r0 + stride_px;
                    const uint16_t q00 = r0[0], q01 = r0[1], q10 = r1[0], q11 = r1[1];
                    if (!q00 || !q01 || !q10 || !q11) continue;
                    const uint16_t lo = q00 < q01 ? q00 : q01, lo2 = q10 < q11 ? q10 : q11, hi = q00 > q01 ? q00 : q01,
                                   hi2 = q10 > q11 ? q10 : q11;
                    const uint16_t qmin = lo < lo2 ? lo : lo2, qmax = hi > hi2 ? hi : hi2;
                    if ((float)(qmax - qmin) * depth_scale > c.trunc) continue;
                    const uint16_t raw = (uf - u0 < 0.5f) ? (vf - v0 < 0.5f ? q00 : q10) : (vf - v0 < 0.5f ? q01 : q11);
                    const real d = real((float)raw) * dsc;
                    const float df = to_f(d);
                    if (!(df >= mind && df <= maxd)) continue;
                    real sdf = (d - p[2]) * inv_tr;  // projective distance (along the camera z) / trunc
                    if (to_f(sdf) < -1.0f) continue;  // behind the surface (along the ray): unobserved
                    VioTsdfVoxel &vx = row[i];
                    if (to_f(sdf) >= 1.0f) {
                        sdf = real(1.0f);
                        if (vx.hits) vx.hits--;  // seen through: endpoint evidence decays (moved objects)
                    }
                    const int w = vx.w;
                    const real old = real(vx.sdf * (1.0f / 32767.0f));
                    const real nw = real((float)(w + 1));
                    const real avg = (old * real((float)w) + sdf) / nw;
                    vx.sdf = (int16_t)lrintf(to_f(avg) * 32767.0f);
                    vx.w = (uint8_t)(w + 1 < c.max_weight ? w + 1 : c.max_weight);
                    s.voxels_updated++;
                }
            }
    }
    s.nblocks = m->nblocks;
    if (st) *st = s;
    return 0;
}

extern "C" int vio_tsdf_query(const VioTsdf *m, const float p[3], float *sdf, int *w)
{
    const VioTsdfConfig &c = m->cfg;
    const int B = c.block;
    const int gx = floor_div(p[0], c.voxel), gy = floor_div(p[1], c.voxel), gz = floor_div(p[2], c.voxel);
    const int bx = gx >= 0 ? gx / B : -((-gx + B - 1) / B), by = gy >= 0 ? gy / B : -((-gy + B - 1) / B),
              bz = gz >= 0 ? gz / B : -((-gz + B - 1) / B);
    const int id = find(m, bx, by, bz);
    if (id < 0) return 0;
    const VioTsdfVoxel &v = m->vox[(size_t)id * B * B * B + ((gz - bz * B) * B + (gy - by * B)) * B + (gx - bx * B)];
    if (!v.w && !v.hits) return 0;
    if (sdf) *sdf = v.sdf * (c.trunc / 32767.0f);
    if (w) *w = v.w;
    return 1;
}

extern "C" int vio_tsdf_evict(VioTsdf *m, const float centre[3], float radius)
{
    const VioTsdfConfig &c = m->cfg;
    const float bl = c.voxel * c.block;
    const size_t nv = (size_t)c.block * c.block * c.block;
    int kept = 0, dropped = 0;
    for (int id = 0; id < m->nblocks; id++) {
        const float x = (m->coord[id][0] + 0.5f) * bl - centre[0], y = (m->coord[id][1] + 0.5f) * bl - centre[1];
        if (x * x + y * y > radius * radius) {
            dropped++;
            continue;
        }
        if (kept != id) {
            memcpy(m->coord[kept], m->coord[id], sizeof(m->coord[0]));
            memcpy(m->vox + kept * nv, m->vox + (size_t)id * nv, sizeof(VioTsdfVoxel) * nv);
            m->stamp[kept] = m->stamp[id];
        }
        kept++;
    }
    m->nblocks = kept;
    if (dropped) rebuild_hash(m);
    return dropped;
}
