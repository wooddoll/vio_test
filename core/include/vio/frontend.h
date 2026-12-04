/* Per-frame frontend helpers without image-processing dependencies (dev_plan E4).
 *
 * - gyro rotation between two frames and the rotation-only KLT starting points
 *   (unproject -> R -> project, distortion included: considerations 5)
 * - one-pass lagged global brightness normalization (HISTLAG_S4E, reports/X_clahe.md)
 *
 * KLT and corner detection themselves use OpenCV in frontend/ (dev_plan E4: the DSP code is
 * rewritten anyway; core keeps the parts that are not image processing).
 */
#ifndef VIO_FRONTEND_H
#define VIO_FRONTEND_H

#include <stdint.h>

#include "vio/camera.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Body rotation over [0, t_end] from gyro samples (rad/s, body frame) at times t[i]
 * (seconds relative to the start, increasing; the first sample at or before 0, the last at
 * or after t_end), bias bg subtracted: R = prod exp((w - bg) dt), midpoint in time, samples
 * linearly interpolated at the interval ends. Returns 0 (and identity) if the samples do not
 * cover [0, t_end]. R row-major, R_{b0 b1} (maps vectors of the later body frame into the
 * earlier one). */
int vio_gyro_rotation(int n, const float *t, const float (*w)[3], const float bg[3], float t_end, float R[9]);

/* Camera rotation R_{c1 c0} (maps bearings of frame 0 into frame 1) from the body rotation
 * R_{b0 b1} and the camera-to-body rotation R_bc: R_{c1 c0} = R_bc^T R_{b0 b1}^T R_bc. */
void vio_cam_rotation(const float R_b0b1[9], const float R_bc[9], float R_c1c0[9]);

/* Rotation-only prediction (points at infinity): uv1 = project(R_{c1 c0} unproject(uv0)).
 * ok[i] = 0 when unprojection/projection fails or the prediction leaves the image by more
 * than `margin` pixels; uv1 is then a copy of uv0. */
void vio_predict_rotation(const VioCamera *cam, const float R_c1c0[9], int n, const float *u0, const float *v0,
                          float margin, float *u1, float *v1, unsigned char *ok);

/* One-pass lagged histogram equalization: out = lut[in] with the LUT of the previous frames,
 * while the histogram of a 4x4 subsample of `in` is accumulated; then
 * hist <- ema * hist + (1 - ema) * h and the LUT is rebuilt from hist. The first frame
 * bootstraps the LUT from its own histogram. */
typedef struct VioHistLut {
    float hist[256];
    uint8_t lut[256];
    int frames;
} VioHistLut;
void vio_histlut_init(VioHistLut *s);
void vio_histlut_apply(VioHistLut *s, const uint8_t *in, int width, int height, int stride, uint8_t *out,
                       int out_stride, float ema);

#ifdef __cplusplus
}
#endif
#endif
