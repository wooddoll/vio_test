/* Local mapping, step 1 (TODO "병행 트랙: 로컬 매핑"): voxel-centric projective TSDF.
 *
 * Fixed-size voxel blocks (B^3 voxels, B = 8 or 16) from a fixed pool allocated once from an
 * arena, found through an open-addressing hash of the block coordinates. Every depth frame:
 *   1. allocation: subsampled depth pixels walk their ray through the truncation band around the
 *      measured depth (or, with carve, from min_depth to the band: free space becomes observed),
 *      marking the blocks they cross;
 *   2. update: every voxel of the marked blocks is projected into the depth image (pinhole,
 *      nearest pixel) and gets the truncated projective distance d - z (|.| <= trunc, voxels
 *      more than trunc behind the surface are left alone) as a running weighted average.
 * Memory access is regular (block by block, voxel by voxel); no per-voxel allocation.
 *   3. endpoint evidence: the voxel containing the measured point of every hit_step-th pixel counts a
 *      hit. Projective distances (a gather along the camera z) place the voxels around a surface
 *      seen at a grazing angle far from it, so thin horizontal surfaces (a table top seen from
 *      0.15 m above, a sofa's underside from a low camera) vanish from the band; endpoints do not.
 *      (A normal-corrected plane distance was tried and rejected: it invents surfaces beyond edges
 *      and under grazing surfaces.)
 * Voxel = int16 TSDF (scaled by trunc) + uint8 weight + uint8 hits: 4 bytes.
 *
 * World frame z is up (gravity-aligned), which the 2D z-band projection (vio/esdf2d.h) relies on.
 * Local map: vio_tsdf_evict drops the blocks outside a radius around the robot (streaming).
 */
#ifndef VIO_TSDF_H
#define VIO_TSDF_H

#include <stddef.h>
#include <stdint.h>

#include "vio/arena.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct VioTsdfConfig {
    float voxel;       /* voxel edge, m (0.05) */
    int block;         /* voxels per block edge: 8 or 16 (8) */
    float trunc;       /* truncation distance, m (0.15 = 3 voxels) */
    int max_blocks;    /* pool capacity (4096: 8 MB with 8^3 blocks) */
    int max_weight;    /* weight cap (<= 255): the average then follows changes like an EMA (64) */
    float min_depth, max_depth; /* depth measurements used, m (0.2, 4.0) */
    int carve;         /* allocate along the ray from min_depth, so free space is observed (1) */
    int pixel_step;    /* allocation uses every pixel_step-th pixel in u and v (4) */
    int hit_step;      /* endpoint evidence uses every hit_step-th pixel (2) */
} VioTsdfConfig;
void vio_tsdf_default_config(VioTsdfConfig *c);

typedef struct VioTsdfVoxel {
    int16_t sdf;   /* TSDF / trunc * 32767 */
    uint8_t w;     /* projective observations, capped at max_weight; 0 = unobserved */
    uint8_t hits;  /* depth endpoints that fell in this voxel (saturating), minus one per frame the
                      voxel is seen through (sdf at +trunc) */
} VioTsdfVoxel;

typedef struct VioTsdf {
    VioTsdfConfig cfg;
    int nblocks;
    int hash_size;          /* power of two >= 2 max_blocks */
    int32_t *hash;          /* block index or -1 */
    int16_t (*coord)[3];    /* block coordinates (floor(p / (voxel B))) */
    VioTsdfVoxel *vox;      /* max_blocks * B^3, block-major, x fastest */
    uint32_t *stamp;        /* frame of the last allocation mark (dedupe) */
    int32_t *touched;       /* blocks marked in the current frame */
    uint32_t frame;
} VioTsdf;

typedef struct VioDepthCam {
    int width, height;
    float fx, fy, cx, cy; /* pinhole of the (rectified, aligned) depth image */
} VioDepthCam;

typedef struct VioTsdfStats {
    int blocks_marked;    /* blocks touched by the allocation */
    int blocks_new;
    int dropped;          /* marks lost because the pool was full */
    long voxels_updated;
    int hits;             /* endpoints recorded */
    int nblocks;          /* blocks in the map after the frame */
} VioTsdfStats;

/* Bytes the map takes from the arena for this configuration. */
size_t vio_tsdf_bytes(const VioTsdfConfig *c);
/* 0 ok, -1 bad config, -2 arena too small. */
int vio_tsdf_init(VioTsdf *m, const VioTsdfConfig *c, VioArena *arena);
void vio_tsdf_clear(VioTsdf *m);

/* depth: width x height, row stride stride_px, depth_scale metres per unit (0.001 for mm),
 * 0 = invalid. R_wc, p_wc: camera-to-world. scratch: reserved for per-frame image buffers
 * (reserved, may be null). Returns 0, -1. */
int vio_tsdf_integrate(VioTsdf *m, const VioDepthCam *cam, const uint16_t *depth, int stride_px, float depth_scale,
                       const float R_wc[9], const float p_wc[3], VioArena *scratch, VioTsdfStats *st);

/* Voxel containing p: 1 and *sdf (metres, within +-trunc), *w if allocated and observed or hit, else 0. */
int vio_tsdf_query(const VioTsdf *m, const float p[3], float *sdf, int *w);

/* Drop the blocks whose centre is farther than radius (horizontal distance) from centre;
 * the pool is compacted and the hash rebuilt. Returns the number dropped. */
int vio_tsdf_evict(VioTsdf *m, const float centre[3], float radius);

#ifdef __cplusplus
}
#endif
#endif
