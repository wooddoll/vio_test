// Local mapping track: projective TSDF -> 2D z-band occupancy -> ESDF / costmap on a synthetic
// room rendered analytically (walls, floor, a pillar, a low box and a table top above the band).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <random>
#include <vector>

#include "vio/arena.h"
#include "vio/esdf2d.h"
#include "vio/opcount.h"
#include "vio/tsdf.h"

static int g_fail = 0;
#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                       \
            std::printf("\n");                              \
            g_fail++;                                       \
        }                                                   \
    } while (0)

// ---- scene: room [-3,3] x [-2.5,2.5] x [0,2.5], pillar r 0.3 at (1.2, 0.6), box [-1.4,-0.8]x[-1.2,-0.7]x[0,0.35],
// table top [0.6,1.6]x[-1.8,-1.0] at z 0.70..0.75 (inside a 0.1..1.0 band), shelf z 1.4..1.45 (above the band)
struct Box {
    double lo[3], hi[3];
};
static const Box kBoxes[] = {{{-1.4, -1.2, 0.0}, {-0.8, -0.7, 0.35}},
                             {{0.6, -1.8, 0.70}, {1.6, -1.0, 0.75}},
                             {{-2.9, 1.5, 1.40}, {-1.5, 2.4, 1.45}}};
static const double kPx = 1.2, kPy = 0.6, kPr = 0.3;

static double ray_box(const double *o, const double *d, const Box &b)
{
    double t0 = 0, t1 = 1e9;
    for (int a = 0; a < 3; a++) {
        if (std::fabs(d[a]) < 1e-12) {
            if (o[a] < b.lo[a] || o[a] > b.hi[a]) return 1e9;
            continue;
        }
        double ta = (b.lo[a] - o[a]) / d[a], tb = (b.hi[a] - o[a]) / d[a];
        if (ta > tb) std::swap(ta, tb);
        t0 = std::fmax(t0, ta), t1 = std::fmin(t1, tb);
    }
    return t0 <= t1 && t0 > 1e-9 ? t0 : 1e9;
}

static double ray_scene(const double *o, const double *d)
{
    double t = 1e9;
    // room: inside of the box, the far side along each axis
    const double lo[3] = {-3, -2.5, 0}, hi[3] = {3, 2.5, 2.5};
    for (int a = 0; a < 3; a++) {
        if (d[a] > 1e-12) t = std::fmin(t, (hi[a] - o[a]) / d[a]);
        if (d[a] < -1e-12) t = std::fmin(t, (lo[a] - o[a]) / d[a]);
    }
    // pillar (infinite in z, room limits it)
    const double ox = o[0] - kPx, oy = o[1] - kPy;
    const double A = d[0] * d[0] + d[1] * d[1], Bq = 2 * (ox * d[0] + oy * d[1]), C = ox * ox + oy * oy - kPr * kPr;
    const double disc = Bq * Bq - 4 * A * C;
    if (A > 1e-12 && disc >= 0) {
        const double tc = (-Bq - std::sqrt(disc)) / (2 * A);
        if (tc > 1e-9) t = std::fmin(t, tc);
    }
    for (const Box &b : kBoxes) t = std::fmin(t, ray_box(o, d, b));
    return t;
}

// true distance to the nearest surface (for the TSDF accuracy check)
static double dist_scene(const double *p)
{
    double dmin = std::fmin(std::fmin(p[0] + 3, 3 - p[0]), std::fmin(p[1] + 2.5, 2.5 - p[1]));
    dmin = std::fmin(dmin, std::fmin(p[2], 2.5 - p[2]));
    dmin = std::fmin(dmin, std::fabs(std::hypot(p[0] - kPx, p[1] - kPy) - kPr));
    for (const Box &b : kBoxes) {
        double out2 = 0, in = 1e9;
        for (int a = 0; a < 3; a++) {
            const double e = std::fmax(b.lo[a] - p[a], p[a] - b.hi[a]);
            if (e > 0) out2 += e * e;
            in = std::fmin(in, -e);
        }
        dmin = std::fmin(dmin, out2 > 0 ? std::sqrt(out2) : in);
    }
    return dmin;
}

// is the 2D cell (x, y) +- half occupied by something in z [z0, z1]? (ground truth for the band map)
static bool occupied_truth(double x, double y, double h, double z0, double z1)
{
    if (x - h < -3 + 1e-9 || x + h > 3 - 1e-9 || y - h < -2.5 + 1e-9 || y + h > 2.5 - 1e-9) return true;  // walls
    const double cx = std::fmax(x - h, std::fmin(kPx, x + h)), cy = std::fmax(y - h, std::fmin(kPy, y + h));
    if (std::hypot(cx - kPx, cy - kPy) <= kPr) return true;
    for (const Box &b : kBoxes)
        if (b.hi[2] >= z0 && b.lo[2] <= z1 && x + h >= b.lo[0] && x - h <= b.hi[0] && y + h >= b.lo[1] && y - h <= b.hi[1])
            return true;
    return false;
}

struct Cam {
    VioDepthCam c;
    std::vector<uint16_t> depth;
};

static void rot_zyx(double yaw, double pitch, float *R)
{
    // camera: z forward, x right, y down; body: robot heading yaw, camera pitched down by pitch
    const double cy = std::cos(yaw), sy = std::sin(yaw), cp = std::cos(pitch), sp = std::sin(pitch);
    const double fwd[3] = {cy * cp, sy * cp, -sp}, right[3] = {sy, -cy, 0};
    const double down[3] = {fwd[1] * right[2] - fwd[2] * right[1], fwd[2] * right[0] - fwd[0] * right[2],
                            fwd[0] * right[1] - fwd[1] * right[0]};
    for (int i = 0; i < 3; i++) R[3 * i] = (float)right[i], R[3 * i + 1] = (float)down[i], R[3 * i + 2] = (float)fwd[i];
}

static void render(Cam &cam, const float *R, const float *p, double noise, std::mt19937 &rng)
{
    std::normal_distribution<double> N(0, 1);
    cam.depth.assign((size_t)cam.c.width * cam.c.height, 0);
    for (int v = 0; v < cam.c.height; v++)
        for (int u = 0; u < cam.c.width; u++) {
            const double rc[3] = {(u - cam.c.cx) / cam.c.fx, (v - cam.c.cy) / cam.c.fy, 1.0};
            double d[3], o[3] = {p[0], p[1], p[2]};
            for (int i = 0; i < 3; i++) d[i] = R[3 * i] * rc[0] + R[3 * i + 1] * rc[1] + R[3 * i + 2] * rc[2];
            const double t = ray_scene(o, d);  // t is the z depth since rc.z = 1
            if (t > 5.0) continue;
            const double z = t * (1.0 + noise * t * N(rng));  // D435-like: sigma grows with z^2
            cam.depth[(size_t)v * cam.c.width + u] = (uint16_t)std::lround(z * 1000.0);
        }
}

static std::vector<unsigned char> g_mem(64u << 20);

static void build_map(VioTsdf &m, VioArena &arena, const VioTsdfConfig &cfg, double noise, double *ms_ops, int *frames)
{
    vio_arena_init(&arena, g_mem.data(), g_mem.size());
    CHECK(vio_tsdf_init(&m, &cfg, &arena) == 0, "tsdf init");
    Cam cam;
    cam.c = {320, 240, 260.0f, 260.0f, 159.5f, 119.5f};
    std::mt19937 rng(9);
    int n = 0;
    VioTsdfStats st = {};
    long vox = 0;
    // robot path: a loop around the room interior, camera at 0.9 m pitched 15 deg down, turning
    for (int k = 0; k < 72; k++) {
        const double a = 2 * M_PI * k / 72.0;
        const float p[3] = {(float)(-0.5 + 1.2 * std::cos(a)), (float)(0.2 + 0.9 * std::sin(a)), 0.9f};
        float R[9];
        rot_zyx(3.0 * a, 15.0 * M_PI / 180, R);
        render(cam, R, p, noise, rng);
        vio_tsdf_integrate(&m, &cam.c, cam.depth.data(), cam.c.width, 0.001f, R, p, &arena, &st);
        vox += st.voxels_updated;
        n++;
        CHECK(st.dropped == 0, "pool full");
    }
    *frames = n;
    *ms_ops = (double)vox / n;
}

static void test_tsdf_and_band(int block)
{
    VioTsdfConfig cfg;
    vio_tsdf_default_config(&cfg);
    cfg.block = block;
    cfg.max_blocks = block == 8 ? 6000 : 1000;
    VioTsdf m;
    VioArena arena;
    double vox_per_frame;
    int frames;
    vio_opcount_reset();
    build_map(m, arena, cfg, 0.002, &vox_per_frame, &frames);
    const VioOpCount ot = vio_opcount_table()[VIO_PHASE_TSDF];
    // surface accuracy: voxels the map places within one voxel of a surface vs the true distance
    const int B = cfg.block, NV = B * B * B;
    const float bl = cfg.voxel * B;
    double sum = 0, mx = 0;
    long nsurf = 0, nobs = 0, nfar_wrong = 0;
    for (int id = 0; id < m.nblocks; id++)
        for (int k = 0; k < B; k++)
            for (int j = 0; j < B; j++)
                for (int i = 0; i < B; i++) {
                    const VioTsdfVoxel &v = m.vox[(size_t)id * NV + (k * B + j) * B + i];
                    if (v.w < 3) continue;
                    nobs++;
                    const double p[3] = {m.coord[id][0] * bl + (i + 0.5) * cfg.voxel, m.coord[id][1] * bl + (j + 0.5) * cfg.voxel,
                                         m.coord[id][2] * bl + (k + 0.5) * cfg.voxel};
                    const double sdf = v.sdf * (cfg.trunc / 32767.0);
                    const double dt = dist_scene(p);
                    if (std::fabs(sdf) < 0.5 * cfg.voxel) {
                        nsurf++;
                        sum += std::fabs(dt);
                        mx = std::fmax(mx, std::fabs(dt));
                    } else if (sdf >= cfg.trunc * 0.99 && dt < 0.5 * cfg.voxel) {
                        nfar_wrong++;  // "free" right on a surface
                    }
                }
    std::printf("tsdf %2d^3: %d frames 320x240, %d blocks (%.1f MB of %.1f MB pool), %.0f voxel updates/frame; "
                "voxels with |sdf| < voxel/2: %ld, true distance mean %.1f mm max %.1f mm; free-on-surface %ld of %ld observed\n",
                B, frames, m.nblocks, m.nblocks * NV * 4.0 / 1e6, cfg.max_blocks * NV * 4.0 / 1e6, vox_per_frame, nsurf,
                1e3 * sum / nsurf, 1e3 * mx, nfar_wrong, nobs);
    if (vio_opcount_enabled())
        std::printf("   tsdf ops per frame: mul %.0f add %.0f div %.0f other %.0f (per voxel update: mul %.1f)\n",
                    (double)ot.mul / frames, (double)ot.add / frames, (double)ot.div / frames, (double)ot.other / frames,
                    (double)ot.mul / (vox_per_frame * frames));
    CHECK(sum / nsurf < 0.5 * cfg.voxel && mx < 2.0 * cfg.voxel, "surface accuracy");
    CHECK(nfar_wrong < nobs / 1000, "free voxels on surfaces");

    // query consistency and eviction
    float sdf0;
    int w0;
    const float q[3] = {2.97f, 0.1f, 0.5f};  // just inside the +x wall
    const int has = vio_tsdf_query(&m, q, &sdf0, &w0);
    CHECK(has && std::fabs(sdf0 - 0.03f) < 0.03f, "query near the wall: has %d sdf %.3f", has, sdf0);

    // z-band 0.1..1.0 m into a 128 x 128 grid at 5 cm, centred on the room
    VioGrid2D g = {128, 128, 0.05f, -3.2f, -3.2f};
    std::vector<uint8_t> cells(128 * 128), cost(128 * 128);
    std::vector<float> dist(128 * 128), dch(128 * 128);
    VioZbandStats zs;
    vio_opcount_reset();
    vio_tsdf_zband(&m, &g, 0.1f, 1.0f, 0.5f * cfg.voxel + 0.01f, 3, 2, cells.data(), &arena, &zs);
    const VioOpCount oz = vio_opcount_table()[VIO_PHASE_ESDF];
    // false obstacle: occupied cell farther than trunc + one cell from any obstacle (projective
    // TSDFs thicken surfaces behind occluding edges by up to trunc: conservative, accepted).
    // dangerous miss: a cell containing an obstacle that the map calls FREE with no occupied
    // neighbour (a hole in the boundary); unknown is left to the planner's unknown policy.
    const double tol = cfg.trunc + g.res;
    int fp = 0, fp_near = 0, holes = 0, unknown_obst = 0, unknown_in = 0, nobst = 0;
    for (int y = 0; y < 128; y++)
        for (int x = 0; x < 128; x++) {
            const double cx = g.ox + (x + 0.5) * g.res, cy = g.oy + (y + 0.5) * g.res;
            if (std::fabs(cx) > 3.0 || std::fabs(cy) > 2.5) continue;  // outside the room
            const bool truth = occupied_truth(cx, cy, 0.0, 0.1, 1.0);  // cell centre inside an obstacle
            const uint8_t c = cells[y * 128 + x];
            if (c == VIO_CELL_OCC && !occupied_truth(cx, cy, 0.5 * g.res + g.res, 0.1, 1.0)) {
                if (occupied_truth(cx, cy, 0.5 * g.res + tol, 0.1, 1.0)) fp_near++;
                else {
                    fp++;
                    if (getenv("MAP_DEBUG") && fp % 20 == 1) { std::printf("  false occ at (%.3f, %.3f):", cx, cy); for (float zz = 0.125f; zz < 1.0f; zz += 0.05f) { const float q3[3] = {(float)cx, (float)cy, zz}; float sd = 0; int ww = 0; if (vio_tsdf_query(&m, q3, &sd, &ww)) std::printf(" %.2f:%+.3f/%d", zz, sd, ww); } std::printf("\n"); }
                }
            }
            if (truth) {
                nobst++;
                unknown_obst += c == VIO_CELL_UNKNOWN;
                bool occ_nb = false;
                for (int dy = -1; dy <= 1; dy++)
                    for (int dx = -1; dx <= 1; dx++) {
                        const int xx = x + dx, yy = y + dy;
                        if (xx >= 0 && yy >= 0 && xx < 128 && yy < 128 && cells[yy * 128 + xx] == VIO_CELL_OCC) occ_nb = true;
                    }
                if (c == VIO_CELL_FREE && !occ_nb) {
                    holes++;
                    if (getenv("MAP_DEBUG")) { std::printf("  hole at (%.3f, %.3f):", cx, cy); for (float zz = 0.125f; zz < 1.0f; zz += 0.05f) { const float q3[3] = {(float)cx, (float)cy, zz}; float sd = 0; int ww = 0; if (vio_tsdf_query(&m, q3, &sd, &ww)) std::printf(" %.2f:%+.3f/%d", zz, sd, ww); } std::printf("\n"); }
                }
            }
            unknown_in += c == VIO_CELL_UNKNOWN && !occupied_truth(cx, cy, 1.5 * g.res, 0.1, 1.0);
        }
    std::printf("z-band 0.1-1.0 m, 128x128 @ 5 cm: %d blocks scanned, occupied %d, free %d; obstacle cells %d: holes (free, "
                "no occupied neighbour) %d, unknown %d; false occupied beyond trunc %d (within trunc behind edges %d); "
                "unknown free space in the room %d",
                zs.blocks, zs.occupied, zs.free_cells, nobst, holes, unknown_obst, fp, fp_near, unknown_in);
    if (vio_opcount_enabled()) std::printf(", ops mul %llu add %llu other %llu", (unsigned long long)oz.mul,
                                           (unsigned long long)oz.add, (unsigned long long)oz.other);
    std::printf("\n");
    if (getenv("MAP_DEBUG"))
        for (float qx : {1.525f, 1.375f, 1.075f}) {
            const float qy = qx > 1.4f ? -1.225f : (qx > 1.2f ? 0.325f : 0.525f);
            std::printf("  column (%.3f, %.3f):", qx, qy);
            for (float zz = 0.125f; zz < 1.0f; zz += 0.05f) {
                const float q3[3] = {qx, qy, zz};
                float sd = 0;
                int ww = 0;
                if (vio_tsdf_query(&m, q3, &sd, &ww)) std::printf(" z%.3f:%+.3f/%d", zz, sd, ww);
            }
            std::printf("\n");
        }
    CHECK(fp == 0, "false obstacles beyond trunc");
    CHECK(holes == 0, "obstacle cells seen as free");
    // the shelf at 1.4 m is above the band and must not appear
    int shelf = 0;
    for (int y = 0; y < 128; y++)
        for (int x = 0; x < 128; x++) {
            const double cx = g.ox + (x + 0.5) * g.res, cy = g.oy + (y + 0.5) * g.res;
            if (cx > -2.8 && cx < -1.6 && cy > 1.6 && cy < 2.3 && cells[y * 128 + x] == VIO_CELL_OCC) shelf++;
        }
    CHECK(shelf == 0, "shelf above the band projected (%d cells)", shelf);

    // distance field and costmap
    vio_opcount_reset();
    CHECK(vio_esdf2d(&g, cells.data(), 0, 1, 0, dist.data(), &arena) == 0, "esdf");
    const VioOpCount oe = vio_opcount_table()[VIO_PHASE_ESDF];
    vio_esdf2d(&g, cells.data(), 0, 1, 5, dch.data(), &arena);
    vio_costmap2d(&g, cells.data(), dist.data(), 0.18f, 0.6f, 5.0f, cost.data());
    // distance at the room centre-ish free cell vs truth (nearest obstacle in the band)
    const int xi = (int)((-0.2 - g.ox) / g.res), yi = (int)((0.2 - g.oy) / g.res);
    const double cx = g.ox + (xi + 0.5) * g.res, cy = g.oy + (yi + 0.5) * g.res;
    const double dtrue = std::fmin(std::hypot(cx - kPx, cy - kPy) - kPr,
                                   std::hypot(std::fmax(0.0, std::fmax(-1.4 - cx, cx + 0.8)), std::fmax(0.0, std::fmax(-1.2 - cy, cy + 0.7))));
    std::printf("esdf: cell (%.2f, %.2f): %.3f m (truth %.3f), costmap %d; arena peak %.1f MB",
                cx, cy, dist[yi * 128 + xi], dtrue, cost[yi * 128 + xi], arena.peak / 1e6);
    if (vio_opcount_enabled()) std::printf("; exact EDT ops mul %llu add %llu div %llu sqrt %llu", (unsigned long long)oe.mul,
                                           (unsigned long long)oe.add, (unsigned long long)oe.div, (unsigned long long)oe.sqrt);
    std::printf("\n");
    CHECK(std::fabs(dist[yi * 128 + xi] - dtrue) < 1.5 * g.res, "esdf vs truth");

    // eviction: keep 1.5 m around (-1, 0); a kept voxel reads the same afterwards
    const float keep[3] = {-1.0f, 0.0f, 0.9f}, qk[3] = {-1.42f, -1.0f, 0.2f};
    float sa = 0, sb = 0;
    int wa = 0, wb = 0;
    const int ha = vio_tsdf_query(&m, qk, &sa, &wa);
    const int before = m.nblocks, dropped = vio_tsdf_evict(&m, keep, 1.5f);
    const int hb = vio_tsdf_query(&m, qk, &sb, &wb);
    std::printf("evict: %d -> %d blocks, kept voxel %s\n", before, m.nblocks, ha == hb && sa == sb && wa == wb ? "unchanged" : "CHANGED");
    CHECK(dropped > 0 && m.nblocks == before - dropped && ha == hb && sa == sb && wa == wb, "eviction");
    const float far[3] = {2.97f, 0.1f, 0.5f};
    CHECK(!vio_tsdf_query(&m, far, nullptr, nullptr), "evicted block still found");
}

static void test_edt_exact()
{
    // random obstacles: exact EDT vs brute force; Chamfer errors
    std::mt19937 rng(4);
    std::uniform_real_distribution<double> U(0, 1);
    static unsigned char mem[4 << 20];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    const int W = 96, H = 64;
    VioGrid2D g = {W, H, 0.05f, 0, 0};
    std::vector<uint8_t> cells(W * H);
    for (auto &c : cells) c = U(rng) < 0.01 ? VIO_CELL_OCC : VIO_CELL_FREE;
    std::vector<float> de(W * H), d3(W * H), d5(W * H);
    vio_esdf2d(&g, cells.data(), 0, 0, 0, de.data(), &arena);
    vio_esdf2d(&g, cells.data(), 0, 0, 3, d3.data(), &arena);
    vio_esdf2d(&g, cells.data(), 0, 0, 5, d5.data(), &arena);
    double emax = 0, r3 = 0, r5 = 0, m3 = 0, m5 = 0;
    for (int y = 0; y < H; y++)
        for (int x = 0; x < W; x++) {
            double best = 1e9;
            for (int yy = 0; yy < H; yy++)
                for (int xx = 0; xx < W; xx++)
                    if (cells[yy * W + xx] == VIO_CELL_OCC) best = std::fmin(best, std::hypot(xx - x, yy - y));
            best *= g.res;
            const int i = y * W + x;
            emax = std::fmax(emax, std::fabs(de[i] - best));
            if (best > 0) {
                r3 = std::fmax(r3, (d3[i] - best) / best), r5 = std::fmax(r5, (d5[i] - best) / best);
                m3 += (d3[i] - best) / best, m5 += (d5[i] - best) / best;
            }
        }
    std::printf("EDT %dx%d, 1%% obstacles: exact vs brute force max |error| %.2e m; Chamfer over-estimate 3x3 mean %.1f%% max %.1f%%, "
                "5x5 mean %.1f%% max %.1f%%\n",
                W, H, emax, 100 * m3 / (W * H), 100 * r3, 100 * m5 / (W * H), 100 * r5);
    CHECK(emax < 1e-5, "exact EDT");
    CHECK(r5 < r3 && r5 < 0.1, "Chamfer 5x5 should beat 3x3 and stay within 10%%");
    // signed: inside a solid block, minus the distance to free space
    std::fill(cells.begin(), cells.end(), (uint8_t)VIO_CELL_FREE);
    for (int y = 20; y < 40; y++)
        for (int x = 30; x < 60; x++) cells[y * W + x] = VIO_CELL_OCC;
    vio_esdf2d(&g, cells.data(), 0, 1, 0, de.data(), &arena);
    CHECK(std::fabs(de[30 * W + 45] + 10 * g.res) < 1e-5 && std::fabs(de[30 * W + 20] - 10 * g.res) < 1e-5,
          "signed distance (%.3f, %.3f)", de[30 * W + 45], de[30 * W + 20]);
    // no obstacle: infinite
    std::fill(cells.begin(), cells.end(), (uint8_t)VIO_CELL_FREE);
    vio_esdf2d(&g, cells.data(), 0, 0, 0, de.data(), &arena);
    CHECK(std::isinf(de[0]), "no obstacle -> inf");
    CHECK(arena.used == 0, "scratch released");
}

int main()
{
    test_edt_exact();
    test_tsdf_and_band(8);
    test_tsdf_and_band(16);
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all mapping tests passed\n");
    return 0;
}
