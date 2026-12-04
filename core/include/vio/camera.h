/* Camera models (dev_plan E4): projection / unprojection in float32, no dependencies.
 *
 * Pixel coordinates are those of the raw (distorted) image; the frontend tracks there and
 * converts only the tracked points (no full-image undistortion).
 *
 *   VIO_CAM_RADTAN  pinhole + radial-tangential (k1, k2, p1, p2), EuRoC
 *   VIO_CAM_KB4     Kannala-Brandt equidistant (k1..k4 on theta), UZH-FPV
 */
#ifndef VIO_CAMERA_H
#define VIO_CAMERA_H

#ifdef __cplusplus
extern "C" {
#endif

enum { VIO_CAM_RADTAN = 0, VIO_CAM_KB4 = 1 };

typedef struct VioCamera {
    int model;
    int width, height;
    float fx, fy, cx, cy;
    float d[4]; /* radtan: k1 k2 p1 p2; kb4: k1 k2 k3 k4 */
} VioCamera;

/* Point p (camera frame) -> pixel uv. Returns 0 if the point cannot be projected (behind the
 * camera for radtan, beyond the model's angle for kb4, or non-finite); uv is then untouched. */
int vio_cam_project(const VioCamera *cam, const float p[3], float uv[2]);

/* Same, with J = d uv / d p (2x3 row-major, analytic). */
int vio_cam_project_jac(const VioCamera *cam, const float p[3], float uv[2], float J[6]);

/* Pixel uv -> unit bearing f (camera frame). Iterative inverse of the distortion (radtan:
 * Gauss-Newton on the normalized point, kb4: Newton on theta). Returns 0 if it did not
 * converge (|residual| > 1e-3 px after the iterations) or the pixel is outside the model. */
int vio_cam_unproject(const VioCamera *cam, const float uv[2], float f[3]);

/* Batch forms (SoA): n points; ok[i] = return value of the scalar call. */
void vio_cam_project_n(const VioCamera *cam, int n, const float *x, const float *y, const float *z, float *u,
                       float *v, unsigned char *ok);
void vio_cam_unproject_n(const VioCamera *cam, int n, const float *u, const float *v, float *fx, float *fy,
                         float *fz, unsigned char *ok);

#ifdef __cplusplus
}
#endif
#endif
