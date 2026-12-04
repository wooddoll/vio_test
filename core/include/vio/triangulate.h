/* Multi-view triangulation and a light inverse-depth filter (dev_plan E4, considerations 5).
 *
 * vio_triangulate: n >= 2 views of one point. Midpoint in the least-squares sense
 * (sum of squared perpendicular distances to the rays), then re-weighted by 1/depth_i^2 so
 * the cost approximates the sum of squared angular errors (2-3 iterations). Everything is
 * computed relative to the first camera centre to keep float32 precise. The report gives
 * what the caller needs to accept a landmark: parallax, angular rms, cheirality.
 *
 * VioDepthSeed: the Gaussian x Beta-uniform inverse-depth filter of Vogiatzis & Hernandez
 * (2011) as used by SVO, written from the paper. A point is initialised at a new keyframe and
 * updated from each later frame; it becomes a landmark when its inverse-depth sigma drops below
 * range / conv_ratio, and is dropped when its inlier probability falls.
 */
#ifndef VIO_TRIANGULATE_H
#define VIO_TRIANGULATE_H

#ifdef __cplusplus
extern "C" {
#endif

#define VIO_TRI_MAX_VIEWS 32

typedef struct TriReport {
    int status;          /* 0 ok, -1 input, -2 degenerate (rays parallel), -3 behind a camera */
    float parallax_deg;  /* largest angle between two rays */
    float rms_angle;     /* rms angular residual, radians (x focal = pixels) */
    float max_angle;     /* largest angular residual, radians */
    float depth0;        /* depth along the first view's ray */
} TriReport;

/* R_wc[i] (9, row-major), p_wc[i] (3): camera-to-world of view i; f[i] (3): unit bearing in the
 * camera frame. X: world point out. iters: re-weighting iterations (2). */
int vio_triangulate(int n, const float (*R_wc)[9], const float (*p_wc)[3], const float (*f)[3], int iters, float X[3],
                    TriReport *rep);

/* Depth of the point along the reference ray f_r (reference camera frame) from one more view:
 * t_rc, R_rc = pose of the current camera in the reference frame, f_c its bearing. Returns 0 if
 * the rays are near parallel or the depth is not positive. */
int vio_depth_from_two(const float f_r[3], const float R_rc[9], const float t_rc[3], const float f_c[3], float *depth);

/* Inverse-depth standard deviation of a depth measurement z along f_r with baseline t_rc for an
 * angular error px_angle (1 px: 2 atan(1 / (2 focal))). */
float vio_depth_tau_inv(const float f_r[3], const float t_rc[3], float z, float px_angle);

typedef struct VioDepthSeed {
    float mu;      /* inverse depth mean */
    float sigma2;  /* inverse depth variance */
    float a, b;    /* Beta parameters (inlier / outlier evidence) */
    float range;   /* inverse depth range (1 / min depth) */
    int updates;
} VioDepthSeed;

void vio_depth_seed_init(VioDepthSeed *s, float depth_mean, float depth_min);
/* One measurement: inverse depth x with standard deviation tau. Returns 0, or -1 when the
 * update is not finite (the seed is then left unchanged). */
int vio_depth_seed_update(VioDepthSeed *s, float x, float tau);
/* 1 converged (sqrt(sigma2) < range / conv_ratio and inlier probability >= min_inlier),
 * -1 to drop (inlier probability < drop_inlier), 0 still updating. */
int vio_depth_seed_status(const VioDepthSeed *s, float conv_ratio, float min_inlier, float drop_inlier);

#ifdef __cplusplus
}
#endif
#endif
