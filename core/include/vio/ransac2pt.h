/* Gyro-compensated 2-point RANSAC (dev_plan E4, considerations 5: outlier rejection of the tracks
 * before they reach pose-only / BA, without OpenCV's 5- or 8-point fundamental matrix).
 *
 * With the inter-frame rotation R_21 known from the gyro, f2 ~ R_21 f1 + t, and the epipolar
 * constraint f2 . (t x g) = 0 (g = R_21 f1) is linear in t: t . (g x f2) = 0. Two tracks give
 * t = n1 x n2 (n_i = g_i x f2_i), so RANSAC needs only ~16 samples for 99% at 50% outliers.
 * The error is the sine of the angle between f2 and the epipolar plane through t and g.
 *
 * Near-pure rotation (or a tiny baseline) makes t unobservable and any t fits; the rotation-only
 * model (f2 = g within the threshold) is then preferred unless a translation model explains
 * clearly more tracks, so outliers are not absorbed by a random t.
 *
 * An epipolar test cannot reject a wrong match displaced along its epipolar line; with 2 px and
 * wrong matches 5-40 px off that is ~10% of them, the same for any epipolar method (5-, 8-point).
 *
 * The gyro rotation's error (bias, time offset) enters the residual directly; the threshold has
 * to cover it (a 0.1 deg rotation error is ~0.8 px at f = 458).
 */
#ifndef VIO_RANSAC2PT_H
#define VIO_RANSAC2PT_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct R2Options {
    float thr;           /* inlier threshold, sine of the angle (2 px / focal) */
    int max_iter;        /* cap on samples (100) */
    float confidence;    /* stop when this sure of the best model (0.999) */
    float prefer_rot;    /* rotation-only wins when it keeps >= this fraction of the best t model (0.95) */
    float rot_scale;     /* rotation-only threshold = rot_scale * thr: it tests a 2D residual, the
                            epipolar test a 1D one (1.5: 3 sigma in 2D vs 2 sigma in 1D) */
    unsigned seed;       /* deterministic sampling */
    int refine;          /* least-squares t over the inliers, then re-mark (1) */
} R2Options;
void vio_r2_default_options(R2Options *o, float focal);

typedef struct R2Report {
    int status;          /* 0 ok, -1 input, -2 too few tracks */
    int inliers;
    int iterations;
    int rotation_only;   /* 1 when the rotation-only model was chosen (t = 0) */
    int rot_inliers;     /* inliers of the rotation-only model, for reference */
} R2Report;

/* f1[i], f2[i]: unit bearings of track i in the previous / current camera frame. R_21: rotation
 * previous -> current camera (gyro + extrinsics). inlier (n) out; t (3, unit, current frame) out
 * unless rotation_only. */
int vio_ransac_2pt(int n, const float (*f1)[3], const float (*f2)[3], const float R_21[9], unsigned char *inlier,
                   float t[3], const R2Options *opt, R2Report *rep);

#ifdef __cplusplus
}
#endif
#endif
