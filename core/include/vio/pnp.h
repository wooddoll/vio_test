/* Relocalization core (dev_plan E7, target products: relocalization against a saved map):
 * P3P (Lambda Twist), PnP RANSAC over 2D-3D matches, pose-only verification and an
 * acceptance gate that prefers "no answer" to a wrong answer (stability first).
 *
 * P3P: Persson & Nordberg, "Lambda Twist" (ECCV 2018). With bearings y_i and world points x_i,
 * the depths lambda satisfy  |l_i y_i - l_j y_j|^2 = |x_i - x_j|^2  (three quadrics). Two
 * homogeneous combinations D1, D2 of them form a pencil; a real root gamma of the cubic
 * det(D1 + gamma D2) = 0 gives a degenerate conic D0, which factors into two planes through
 * the origin. Each plane cut with the other conic gives up to two depth rays, scaled by the
 * distance equations: up to 4 solutions, refined by Gauss-Newton on the three equations, then
 * R, t from the three camera points. Written from the paper; no external code.
 *
 * RANSAC: samples of 4 matches (P3P on 3, the 4th disambiguates), MSAC score on the bearing
 * error sin^2(angle) (fisheye-safe), adaptive stop. Distinct hypotheses (rotation or centre far
 * apart) are kept in a small list, so a pose that explains the matches about as well as the best
 * one (repetitive structure, planar ambiguity, a wrong place that looks alike) is reported. After
 * the main loop a rival search samples only among the best model's outliers, so a second
 * structure is found reliably instead of by chance.
 *
 * Verification: pose-only GN (vio/pose_only.h, camera = body) on the inliers in pixels, inliers
 * re-marked with the refined pose, then accepted only if
 *   inliers >= min_inliers and >= min_ratio n, no distinct rival above best / rival_ratio,
 *   and the pose covariance from the GN Hessian within max_sigma_rot / max_sigma_pos.
 *
 * Frames: R_cw, t_cw map world to camera (P_c = R_cw P_w + t_cw); outputs are camera-to-world
 * R_wc, p_wc like vio_pose_only's T_wb.
 */
#ifndef VIO_PNP_H
#define VIO_PNP_H

#include "vio/arena.h"
#include "vio/camera.h"

#ifdef __cplusplus
extern "C" {
#endif

/* y: 3 unit bearings (camera frame, row i = y_i), x: 3 world points (row i = x_i).
 * R[k] (row-major), t[k]: world to camera. Returns the number of solutions (0..4). */
int vio_p3p(const float y[9], const float x[9], float R[4][9], float t[4][3]);

typedef struct PnpOptions {
    float thr;           /* inlier threshold, sine of the bearing angle (2 px / focal) */
    int max_iter;        /* cap on samples (2000) */
    int min_iter;        /* samples drawn even after an early confident model (50): rivals get a chance */
    float confidence;    /* adaptive stop (0.9999) */
    int rival_iter;      /* cap on the rival search among the best model's outliers (500), 0 = off */
    unsigned seed;
    int refine;          /* pose-only GN on the inliers when cam and pixels are given (1) */
    int min_inliers;     /* acceptance (20) */
    float min_ratio;     /* acceptance: inliers / n (0.1) */
    float rival_ratio;   /* acceptance: best support >= rival_ratio * distinct rival support (2.0) */
    float rival_rot_deg; /* hypotheses are distinct when the rotation differs by more (10 deg) */
    float rival_dist;    /* ... or the camera centre by more (0.5, world units) */
    float max_sigma_rot; /* acceptance: rotation sigma, deg (1.0), needs refine */
    float max_sigma_pos; /* acceptance: position sigma, world units (0.10), needs refine */
    float max_tilt_deg;  /* acceptance (vio_pnp_ransac_up): final pose's up vs the IMU's (2.0 deg) */
    float tilt_sigma_deg; /* vio_pnp_ransac_up: IMU attitude error, 1 sigma (0.5 deg); hypotheses are
                            scored with thr widened by 2 sigma, final inliers with thr */
} PnpOptions;
void vio_pnp_default_options(PnpOptions *o, float focal);

typedef struct PnpReport {
    int status;          /* 0 ran (see accepted), -1 input, -2 arena, -3 too few matches, -4 no model */
    int accepted;        /* the pose passed every acceptance test */
    int reject_reason;   /* 0 none, 1 inliers, 2 ratio, 3 rival, 4 refine failed, 5 covariance, 6 tilt */
    int iterations;      /* samples drawn, rival search included */
    int rival_samples;   /* samples of the rival search */
    int hypotheses;      /* P3P solutions scored on all matches */
    int ransac_inliers;  /* support of the best RANSAC model */
    int rival_inliers;   /* support of the best distinct hypothesis (0 if none) */
    int rival_exclusive; /* of those, matches that are not inliers of the best model */
    float rival_rot_deg, rival_dist; /* rotation angle and centre distance of that rival to the best */
    int inliers;         /* final, after refine and re-marking */
    float rms_px;        /* pose-only RMS over the inliers (refine), else 0 */
    float sigma_rot_deg, sigma_pos; /* from the pose-only covariance (refine), else 0 */
    float tilt_err_deg;  /* vio_pnp_ransac_up: angle between the final pose's up and up_c */
} PnpReport;

/* n matches: unit bearings (fx, fy, fz) and world points (X, Y, Z), SoA. cam, u, v (the pixels
 * of the bearings) are needed for refine, else may be null. R_wc, p_wc: out. inlier (n, optional).
 * arena: scratch for the refine. */
int vio_pnp_ransac(int n, const float *fx, const float *fy, const float *fz, const float *X, const float *Y,
                   const float *Z, const VioCamera *cam, const float *u, const float *v, float R_wc[9], float p_wc[3],
                   unsigned char *inlier, VioArena *arena, const PnpOptions *opt, PnpReport *rep);

/* Gravity-aligned 2-point absolute pose (4-DoF): up_c = unit world up (z, against gravity) in the
 * camera frame, from the IMU attitude (roll/pitch); y: 2 unit bearings, x: 2 world points (z up).
 * R, t: world to camera with R e_z = up_c exactly. Returns the number of solutions (0..2). */
int vio_p2p_up(const float up_c[3], const float y[6], const float x[6], float R[2][9], float t[2][3]);

/* vio_pnp_ransac with the gravity direction known: samples of 3 (2-point solver + 1 check), so
 * the samples needed drop from w^-4 to w^-3 and the tilt is never guessed. The refine is the same
 * 6-DoF pose-only GN (the tilt is not forced), then the final pose's up must agree with up_c
 * within max_tilt_deg (a wrong pose that fits the matches seldom keeps the gravity right). */
int vio_pnp_ransac_up(int n, const float *fx, const float *fy, const float *fz, const float *X, const float *Y,
                      const float *Z, const float up_c[3], const VioCamera *cam, const float *u, const float *v,
                      float R_wc[9], float p_wc[3], unsigned char *inlier, VioArena *arena, const PnpOptions *opt,
                      PnpReport *rep);

#ifdef __cplusplus
}
#endif
#endif
