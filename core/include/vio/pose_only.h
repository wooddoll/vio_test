/* Per-frame pose-only Gauss-Newton (dev_plan E4): landmarks fixed, body pose T_wb of the
 * current frame from the reprojection residuals of its tracked points plus an IMU-prediction
 * prior, Huber on the pixel residual, then outlier marking and an optional re-solve without
 * them (considerations 5: robust in point-starved frames, leaning on the prior there).
 *
 * Perturbation: R_wb <- R_wb exp(dtheta), p_wb <- p_wb + dp, x = [dtheta, dp].
 * Prior: r_p = [Log(R_pᵀ R_wb), p_wb - p_p], cost r_pᵀ H_p r_p (H_p: 6x6 information, e.g.
 * the inverse of the propagated IMU covariance). The interface takes "pose of the latest
 * BA keyframe + IMU propagation" as that prior, so an asynchronous BA can feed it later.
 */
#ifndef VIO_POSE_ONLY_H
#define VIO_POSE_ONLY_H

#include "vio/arena.h"
#include "vio/camera.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct PoOptions {
    int max_iter;       /* per pass (5) */
    float sigma_px;     /* pixel noise (1.0): residuals are divided by it */
    float huber_px;     /* Huber threshold on the pixel residual (1.5 px, after sigma) */
    float outlier_px;   /* residual above this after pass 1 marks an outlier (3 px) */
    int second_pass;    /* re-solve without the outliers (1) */
    float eps;          /* stop when |dtheta| + |dp| / depth_scale < eps (1e-6) */
    float depth_scale;  /* metres, for the stop test (2) */
} PoOptions;
void vio_po_default_options(PoOptions *o);

typedef struct PoPrior {
    int use;
    float R[9], p[3]; /* predicted R_wb, p_wb */
    float H[36];      /* information, row-major, order [dtheta, dp] */
} PoPrior;

typedef struct PoReport {
    int status;        /* 0 ok, -1 input, -2 arena, -3 singular (too few points and no prior) */
    int iterations;
    int used;          /* points with a valid projection in the last pass */
    int outliers;
    float initial_rms, final_rms; /* pixel RMS over the used inliers */
    float cov[36];     /* covariance of [dtheta, dp] at the solution (inverse of the GN Hessian) */
} PoReport;

/* n landmarks (world X, Y, Z) observed at pixels (u, v); T_bc = camera-to-body (R_bc, p_bc).
 * R_wb, p_wb: in = initial guess (usually the prior), out = estimate. inlier (optional, n):
 * 1 for points kept, 0 for outliers or points not projectable. */
int vio_pose_only(const VioCamera *cam, const float R_bc[9], const float p_bc[3], int n, const float *X, const float *Y,
                  const float *Z, const float *u, const float *v, const PoPrior *prior, float R_wb[9], float p_wb[3],
                  unsigned char *inlier, VioArena *arena, const PoOptions *opt, PoReport *rep);

#ifdef __cplusplus
}
#endif
#endif
