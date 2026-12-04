/* Local mapping, step 2 (TODO "병행 트랙: 로컬 매핑"): 2D z-band occupancy from the TSDF, 2D
 * Euclidean distance field, Nav2-style costmap.
 *
 * z-band: the voxels with z in [zmin, zmax] (the robot body's height band, above the floor)
 * are scattered into a 2D grid (block by block, no per-cell hash lookups):
 *   occupied  some voxel in the column holds >= min_hits depth endpoints, or is observed within
 *             occ_dist of a surface (|sdf| <= occ_dist), or a sign change between two observed
 *             voxels stacked in z (occupancy evidence counts from one observation)
 *   free      some voxel observed (weight >= min_weight) in front of a surface (sdf > occ_dist),
 *             and not occupied; voxels behind a surface (inside objects) never make a cell free
 *   unknown   nothing observed
 * Distance: exact squared EDT (Felzenszwalb & Huttenlocher 2012, separable 1D lower envelope
 * of parabolas), or the Chamfer approximation (3x3: 1, sqrt2; 5x5: + sqrt5) in two sweeps.
 * Costmap values follow Nav2 (0 free ... 253 inscribed, 254 lethal, 255 unknown).
 */
#ifndef VIO_ESDF2D_H
#define VIO_ESDF2D_H

#include <stdint.h>

#include "vio/arena.h"
#include "vio/tsdf.h"

#ifdef __cplusplus
extern "C" {
#endif

enum { VIO_CELL_UNKNOWN = 0, VIO_CELL_FREE = 1, VIO_CELL_OCC = 2 };

typedef struct VioGrid2D {
    int width, height;  /* cells (128 x 128) */
    float res;          /* m per cell (0.05) */
    float ox, oy;       /* world x, y of the corner of cell (0, 0) */
} VioGrid2D;

typedef struct VioZbandStats {
    int blocks;         /* blocks overlapping the band and the grid */
    int occupied, free_cells, unknown;
} VioZbandStats;

/* cells: width x height, row-major (row = y). Returns 0, -1 on bad input. */
int vio_tsdf_zband(const VioTsdf *m, const VioGrid2D *g, float zmin, float zmax, float occ_dist, int min_weight,
                   int min_hits, uint8_t *cells, VioArena *scratch, VioZbandStats *st);

/* Distance in metres from every cell to the nearest obstacle cell (occupied, plus unknown when
 * unknown_is_obstacle). With signed_dist, obstacle cells get minus the distance to the nearest
 * non-obstacle cell. No obstacle at all: every distance is +INFINITY.
 * method 0 exact EDT, 3 Chamfer 3x3, 5 Chamfer 5x5. Returns 0, -1 input, -2 scratch. */
int vio_esdf2d(const VioGrid2D *g, const uint8_t *cells, int unknown_is_obstacle, int signed_dist, int method,
               float *dist, VioArena *scratch);

/* Nav2 inflation from the distance field: occupied 254, within inscribed_r 253, then
 * 252 exp(-cost_scale (d - inscribed_r)) up to inflation_r, 0 beyond; unknown cells stay 255. */
void vio_costmap2d(const VioGrid2D *g, const uint8_t *cells, const float *dist, float inscribed_r, float inflation_r,
                   float cost_scale, uint8_t *cost);

#ifdef __cplusplus
}
#endif
#endif
