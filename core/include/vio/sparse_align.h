/* Sparse image alignment (dev_plan E5, SVO-style; Forster et al. 2014): the pose of the
 * current frame relative to a reference frame whose points have known depth, from the
 * photometric error of small patches around those points, coarse to fine over an image
 * pyramid, with an affine brightness model I_cur = (1 + alpha) I_ref + beta.
 *
 * Inverse compositional: patch intensities, gradients and the 8 Jacobian rows (6 pose,
 * alpha, beta) are computed once per level on the reference image; each iteration only
 * samples the current image, forms weighted normal equations (Huber on the intensity
 * residual) and solves 8x8. Pose update T_cr <- T_cr exp(-xi) (xi on the reference side).
 *
 * Written from the paper's formulation; no external code. float32, no allocation outside the
 * arena, C API (dev_plan 1.2 / 4).
 */
#ifndef VIO_SPARSE_ALIGN_H
#define VIO_SPARSE_ALIGN_H

#include <stdint.h>

#include "vio/arena.h"
#include "vio/camera.h"

#ifdef __cplusplus
extern "C" {
#endif

#define VIO_SA_MAX_LEVELS 6
#define VIO_SA_PATCH 4 /* patch side (pixels at the level) */

typedef struct VioImage {
    const uint8_t *data;
    int width, height, stride;
} VioImage;

/* Pyramid by 2x2 box averaging: level 0 = base (not copied), level l has size
 * floor(size_{l-1} / 2). Pixel buffers for levels 1.. come from the arena. Returns the number
 * of levels built (<= levels; stops when a side would drop below 16). */
int vio_pyramid_build(const VioImage *base, int levels, VioArena *arena, VioImage *out);

typedef struct SaOptions {
    int max_level, min_level; /* coarse-to-fine from max_level down to min_level (4 .. 1) */
    int max_iter;             /* per level */
    float eps;                /* stop when |xi| (rad, m scaled by mean depth) < eps */
    int affine;               /* estimate alpha, beta (else fixed at 0) */
    float huber;              /* intensity units; <= 0: least squares */
} SaOptions;
void vio_sa_default_options(SaOptions *o);

typedef struct SaReport {
    int status;               /* 0 ok, -1 input, -2 arena, -3 too few patches (< 6 at a level) */
    int iterations[VIO_SA_MAX_LEVELS];
    int patches[VIO_SA_MAX_LEVELS]; /* patches inside both images at the level */
    float final_rms;          /* intensity RMS at the finest level */
    float alpha, beta;
} SaReport;

/* ref_pyr / cur_pyr: pyramids (vio_pyramid_build) with >= max_level + 1 levels. Points: n
 * pixels (level 0) in the reference image with depth z (> 0, reference camera frame).
 * cam: level-0 model; level l uses pixel coordinates (u + 0.5) / 2^l - 0.5.
 * R_cr, t_cr: in = initial guess (e.g. IMU prediction), out = estimate; p_cur = R_cr p_ref + t_cr. */
int vio_sparse_align(const VioCamera *cam, const VioImage *ref_pyr, const VioImage *cur_pyr, int n, const float *u,
                     const float *v, const float *z, float R_cr[9], float t_cr[3], VioArena *arena,
                     const SaOptions *opt, SaReport *rep);

#ifdef __cplusplus
}
#endif
#endif
