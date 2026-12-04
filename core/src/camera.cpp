// Camera models (dev_plan E4). Written from the model definitions (Kannala & Brandt 2006,
// Brown-Conrady radial-tangential); no external code.
#include "vio/camera.h"

#include <math.h>

namespace {

bool finite3(const float *p) { return isfinite(p[0]) && isfinite(p[1]) && isfinite(p[2]); }

// radtan: normalized (x, y) -> distorted (xd, yd) and the 2x2 Jacobian d(xd, yd)/d(x, y)
void radtan_distort(const float *d, float x, float y, float *xd, float *yd, float *J)
{
    const float k1 = d[0], k2 = d[1], p1 = d[2], p2 = d[3];
    const float r2 = x * x + y * y, rad = 1.0f + r2 * (k1 + r2 * k2);
    *xd = x * rad + 2.0f * p1 * x * y + p2 * (r2 + 2.0f * x * x);
    *yd = y * rad + p1 * (r2 + 2.0f * y * y) + 2.0f * p2 * x * y;
    if (J) {
        const float dr = k1 + 2.0f * k2 * r2;  // d rad / d r2
        J[0] = rad + 2.0f * x * x * dr + 2.0f * p1 * y + 6.0f * p2 * x;
        J[1] = 2.0f * x * y * dr + 2.0f * p1 * x + 2.0f * p2 * y;
        J[2] = J[1];
        J[3] = rad + 2.0f * y * y * dr + 6.0f * p1 * y + 2.0f * p2 * x;
    }
}

// kb4: theta -> theta_d = theta (1 + k1 t^2 + k2 t^4 + k3 t^6 + k4 t^8) and its derivative
float kb4_theta_d(const float *k, float t, float *dt)
{
    const float t2 = t * t;
    const float poly = 1.0f + t2 * (k[0] + t2 * (k[1] + t2 * (k[2] + t2 * k[3])));
    if (dt) *dt = 1.0f + t2 * (3.0f * k[0] + t2 * (5.0f * k[1] + t2 * (7.0f * k[2] + t2 * 9.0f * k[3])));
    return t * poly;
}

const float kKb4MaxTheta = 1.65f;  // ~95 deg: beyond that the polynomial is not calibrated
}  // namespace

extern "C" int vio_cam_project(const VioCamera *cam, const float p[3], float uv[2])
{
    if (!finite3(p)) return 0;
    if (cam->model == VIO_CAM_KB4) {
        const float r = sqrtf(p[0] * p[0] + p[1] * p[1]);
        const float t = atan2f(r, p[2]);
        if (t > kKb4MaxTheta) return 0;
        const float td = kb4_theta_d(cam->d, t, nullptr);
        // r -> 0: td / r -> 1 / z (theta ~ r / z)
        const float s = r > 1e-8f ? td / r : 1.0f / p[2];
        uv[0] = cam->fx * p[0] * s + cam->cx;
        uv[1] = cam->fy * p[1] * s + cam->cy;
        return 1;
    }
    if (!(p[2] > 1e-6f)) return 0;
    const float x = p[0] / p[2], y = p[1] / p[2];
    float xd, yd;
    radtan_distort(cam->d, x, y, &xd, &yd, nullptr);
    uv[0] = cam->fx * xd + cam->cx;
    uv[1] = cam->fy * yd + cam->cy;
    return 1;
}

extern "C" int vio_cam_unproject(const VioCamera *cam, const float uv[2], float f[3])
{
    const float mx = (uv[0] - cam->cx) / cam->fx, my = (uv[1] - cam->cy) / cam->fy;
    if (!isfinite(mx) || !isfinite(my)) return 0;
    const float tol = 1e-3f / (cam->fx > cam->fy ? cam->fx : cam->fy);  // 1e-3 px
    if (cam->model == VIO_CAM_KB4) {
        const float td = sqrtf(mx * mx + my * my);
        float t = td;  // Newton on theta_d(t) = td from t = td
        bool ok = td < 1e-8f;
        for (int it = 0; it < 10 && !ok; it++) {
            float dt;
            const float e = kb4_theta_d(cam->d, t, &dt) - td;
            if (fabsf(e) < tol) {
                ok = true;
                break;
            }
            if (!(dt > 1e-6f)) return 0;
            t -= e / dt;
            if (t < 0.0f) t = 0.0f;
        }
        if (!ok && fabsf(kb4_theta_d(cam->d, t, nullptr) - td) >= tol) return 0;
        if (t > kKb4MaxTheta) return 0;
        const float s = td > 1e-8f ? sinf(t) / td : 1.0f;
        f[0] = mx * s;
        f[1] = my * s;
        f[2] = cosf(t);
        return 1;
    }
    // radtan: Gauss-Newton on (x, y) with distort(x, y) = (mx, my), start at (mx, my)
    float x = mx, y = my;
    bool ok = false;
    for (int it = 0; it < 20; it++) {
        float xd, yd, J[4];
        radtan_distort(cam->d, x, y, &xd, &yd, J);
        const float ex = xd - mx, ey = yd - my;
        if (fabsf(ex) < tol && fabsf(ey) < tol) {
            ok = true;
            break;
        }
        const float det = J[0] * J[3] - J[1] * J[2];
        if (!(fabsf(det) > 1e-8f)) return 0;
        x -= (J[3] * ex - J[1] * ey) / det;
        y -= (-J[2] * ex + J[0] * ey) / det;
    }
    if (!ok) return 0;
    const float n = 1.0f / sqrtf(x * x + y * y + 1.0f);
    f[0] = x * n;
    f[1] = y * n;
    f[2] = n;
    return 1;
}

extern "C" void vio_cam_project_n(const VioCamera *cam, int n, const float *x, const float *y, const float *z,
                                  float *u, float *v, unsigned char *ok)
{
    for (int i = 0; i < n; i++) {
        const float p[3] = {x[i], y[i], z[i]};
        float uv[2] = {u[i], v[i]};
        ok[i] = (unsigned char)vio_cam_project(cam, p, uv);
        u[i] = uv[0];
        v[i] = uv[1];
    }
}

extern "C" void vio_cam_unproject_n(const VioCamera *cam, int n, const float *u, const float *v, float *fx,
                                    float *fy, float *fz, unsigned char *ok)
{
    for (int i = 0; i < n; i++) {
        const float uv[2] = {u[i], v[i]};
        float f[3] = {0.0f, 0.0f, 0.0f};
        ok[i] = (unsigned char)vio_cam_unproject(cam, uv, f);
        fx[i] = f[0];
        fy[i] = f[1];
        fz[i] = f[2];
    }
}
