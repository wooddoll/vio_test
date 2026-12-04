// Per-frame frontend helpers (dev_plan E4). No external code.
#include "vio/frontend.h"

#include <math.h>
#include <string.h>

namespace {

void mat_mul(const float *A, const float *B, float *C)  // C = A B (3x3, C may not alias)
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
}

void so3_exp(const float *phi, float *R)
{
    const float th2 = phi[0] * phi[0] + phi[1] * phi[1] + phi[2] * phi[2];
    float a, b;  // R = I + a [phi]x + b [phi]x^2
    if (th2 < 1e-8f) {
        a = 1.0f - th2 / 6.0f;
        b = 0.5f - th2 / 24.0f;
    } else {
        const float th = sqrtf(th2);
        a = sinf(th) / th;
        b = (1.0f - cosf(th)) / th2;
    }
    const float x = phi[0], y = phi[1], z = phi[2];
    R[0] = 1.0f - b * (y * y + z * z);
    R[1] = -a * z + b * x * y;
    R[2] = a * y + b * x * z;
    R[3] = a * z + b * x * y;
    R[4] = 1.0f - b * (x * x + z * z);
    R[5] = -a * x + b * y * z;
    R[6] = -a * y + b * x * z;
    R[7] = a * x + b * y * z;
    R[8] = 1.0f - b * (x * x + y * y);
}

void gyro_at(int n, const float *t, const float (*w)[3], int i, float tq, float *out)
{
    // linear interpolation between samples i and i+1 (clamped)
    if (i + 1 >= n || t[i + 1] <= t[i]) {
        memcpy(out, w[i], sizeof(float) * 3);
        return;
    }
    const float a = (tq - t[i]) / (t[i + 1] - t[i]);
    for (int k = 0; k < 3; k++) out[k] = w[i][k] + a * (w[i + 1][k] - w[i][k]);
}
}  // namespace

extern "C" int vio_gyro_rotation(int n, const float *t, const float (*w)[3], const float bg[3], float t_end,
                                 float R[9])
{
    static const float I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    memcpy(R, I, sizeof(I));
    if (n < 1 || t[0] > 0.0f || t[n - 1] < t_end) return 0;
    float acc[9];
    memcpy(acc, I, sizeof(I));
    for (int i = 0; i + 1 < n; i++) {
        const float a = t[i] > 0.0f ? t[i] : 0.0f, b = t[i + 1] < t_end ? t[i + 1] : t_end;
        if (b <= a) continue;
        float wa[3], wb[3], phi[3], dR[9], tmp[9];
        gyro_at(n, t, w, i, a, wa);
        gyro_at(n, t, w, i, b, wb);
        for (int k = 0; k < 3; k++) phi[k] = (0.5f * (wa[k] + wb[k]) - bg[k]) * (b - a);
        so3_exp(phi, dR);
        mat_mul(acc, dR, tmp);
        memcpy(acc, tmp, sizeof(tmp));
    }
    memcpy(R, acc, sizeof(acc));
    return 1;
}

extern "C" void vio_cam_rotation(const float R_b0b1[9], const float R_bc[9], float R_c1c0[9])
{
    // R_c1c0 = R_bc^T R_b0b1^T R_bc
    float A[9], RbcT[9], RbT[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            RbcT[3 * i + j] = R_bc[3 * j + i];
            RbT[3 * i + j] = R_b0b1[3 * j + i];
        }
    mat_mul(RbT, R_bc, A);
    mat_mul(RbcT, A, R_c1c0);
}

extern "C" void vio_predict_rotation(const VioCamera *cam, const float R[9], int n, const float *u0,
                                     const float *v0, float margin, float *u1, float *v1, unsigned char *ok)
{
    for (int i = 0; i < n; i++) {
        const float uv0[2] = {u0[i], v0[i]};
        float f[3], g[3], uv[2];
        u1[i] = u0[i];
        v1[i] = v0[i];
        ok[i] = 0;
        if (!vio_cam_unproject(cam, uv0, f)) continue;
        for (int k = 0; k < 3; k++) g[k] = R[3 * k] * f[0] + R[3 * k + 1] * f[1] + R[3 * k + 2] * f[2];
        if (!vio_cam_project(cam, g, uv)) continue;
        if (uv[0] < -margin || uv[1] < -margin || uv[0] > cam->width - 1 + margin ||
            uv[1] > cam->height - 1 + margin)
            continue;
        u1[i] = uv[0];
        v1[i] = uv[1];
        ok[i] = 1;
    }
}

namespace {
void build_lut(const float *hist, uint8_t *lut)
{
    float total = 0.0f;
    for (int i = 0; i < 256; i++) total += hist[i];
    if (!(total > 0.0f)) {
        for (int i = 0; i < 256; i++) lut[i] = (uint8_t)i;
        return;
    }
    float cdf = 0.0f;
    for (int i = 0; i < 256; i++) {
        cdf += hist[i];
        const float v = 255.0f * cdf / total + 0.5f;
        lut[i] = (uint8_t)(v > 255.0f ? 255.0f : v);
    }
}
}  // namespace

extern "C" void vio_histlut_init(VioHistLut *s)
{
    memset(s->hist, 0, sizeof(s->hist));
    for (int i = 0; i < 256; i++) s->lut[i] = (uint8_t)i;
    s->frames = 0;
}

extern "C" void vio_histlut_apply(VioHistLut *s, const uint8_t *in, int width, int height, int stride,
                                  uint8_t *out, int out_stride, float ema)
{
    float h[256];
    memset(h, 0, sizeof(h));
    if (s->frames == 0) {  // bootstrap: this frame's own subsampled histogram
        for (int y = 0; y < height; y += 4)
            for (int x = 0; x < width; x += 4) h[in[y * stride + x]] += 1.0f;
        memcpy(s->hist, h, sizeof(h));
        build_lut(s->hist, s->lut);
        memset(h, 0, sizeof(h));
    }
    // one pass: map with the current LUT, accumulate the 4x4-subsampled histogram
    for (int y = 0; y < height; y++) {
        const uint8_t *src = in + y * stride;
        uint8_t *dst = out + y * out_stride;
        for (int x = 0; x < width; x++) dst[x] = s->lut[src[x]];
        if ((y & 3) == 0)
            for (int x = 0; x < width; x += 4) h[src[x]] += 1.0f;
    }
    if (s->frames > 0)
        for (int i = 0; i < 256; i++) s->hist[i] = ema * s->hist[i] + (1.0f - ema) * h[i];
    build_lut(s->hist, s->lut);
    s->frames++;
}
