/* Camera projection with its Jacobian, templated on the compute type (vio::real in the core:
 * float or the op-counting wrapper; double in tests). See vio/camera.h for the models.
 */
#ifndef VIO_CAMERA_IMPL_H
#define VIO_CAMERA_IMPL_H

#include "vio/camera.h"
#include "vio/real.h"

namespace vio {
namespace cam {

const float kKb4MaxTheta = 1.65f;  // ~95 deg: beyond that the polynomial is not calibrated

// p (camera frame) -> uv; J (optional, 2x3 row-major) = d uv / d p. false if not projectable.
template <class T>
bool project(const VioCamera &c, const T *p, T *uv, T *J)
{
    if (c.model == VIO_CAM_KB4) {
        const T r2 = p[0] * p[0] + p[1] * p[1];
        if (to_f(r2) < 1e-16f) {  // on the axis: pinhole limit
            if (!(to_f(p[2]) > 1e-6f)) return false;
            const T iz = T(1.0f) / p[2];
            uv[0] = T(c.fx) * p[0] * iz + T(c.cx);
            uv[1] = T(c.fy) * p[1] * iz + T(c.cy);
            if (J) {
                J[0] = T(c.fx) * iz, J[1] = T(0.0f), J[2] = -T(c.fx) * p[0] * iz * iz;
                J[3] = T(0.0f), J[4] = T(c.fy) * iz, J[5] = -T(c.fy) * p[1] * iz * iz;
            }
            return true;
        }
        const T r = vsqrt(r2);
        const T th = vatan2(r, p[2]);
        if (to_f(th) > kKb4MaxTheta) return false;
        const T t2 = th * th;
        const T k1 = T(c.d[0]), k2 = T(c.d[1]), k3 = T(c.d[2]), k4 = T(c.d[3]);
        const T poly = T(1.0f) + t2 * (k1 + t2 * (k2 + t2 * (k3 + t2 * k4)));
        const T td = th * poly;
        const T ir = T(1.0f) / r, s = td * ir;
        uv[0] = T(c.fx) * p[0] * s + T(c.cx);
        uv[1] = T(c.fy) * p[1] * s + T(c.cy);
        if (J) {
            // s = td(th) / r, th = atan2(r, z): ds/dp = (td' dth/dp - s dr/dp) / r
            const T dtd = T(1.0f) + t2 * (T(3.0f) * k1 + t2 * (T(5.0f) * k2 + t2 * (T(7.0f) * k3 + t2 * T(9.0f) * k4)));
            const T n2 = r2 + p[2] * p[2], in2 = T(1.0f) / n2;
            const T a = (dtd * p[2] * in2 - s) * ir * ir;  // d s / d x = a x, d s / d y = a y
            const T dsz = -dtd * r * in2 * ir;             // d s / d z
            J[0] = T(c.fx) * (s + p[0] * a * p[0]);
            J[1] = T(c.fx) * p[0] * a * p[1];
            J[2] = T(c.fx) * p[0] * dsz;
            J[3] = T(c.fy) * p[1] * a * p[0];
            J[4] = T(c.fy) * (s + p[1] * a * p[1]);
            J[5] = T(c.fy) * p[1] * dsz;
        }
        return true;
    }
    if (!(to_f(p[2]) > 1e-6f)) return false;
    const T iz = T(1.0f) / p[2];
    const T x = p[0] * iz, y = p[1] * iz;
    const T k1 = T(c.d[0]), k2 = T(c.d[1]), p1 = T(c.d[2]), p2 = T(c.d[3]);
    const T r2 = x * x + y * y, rad = T(1.0f) + r2 * (k1 + r2 * k2);
    const T xd = x * rad + T(2.0f) * p1 * x * y + p2 * (r2 + T(2.0f) * x * x);
    const T yd = y * rad + p1 * (r2 + T(2.0f) * y * y) + T(2.0f) * p2 * x * y;
    uv[0] = T(c.fx) * xd + T(c.cx);
    uv[1] = T(c.fy) * yd + T(c.cy);
    if (J) {
        const T dr = k1 + T(2.0f) * k2 * r2;
        const T a = rad + T(2.0f) * x * x * dr + T(2.0f) * p1 * y + T(6.0f) * p2 * x;  // d xd / d x
        const T b = T(2.0f) * x * y * dr + T(2.0f) * p1 * x + T(2.0f) * p2 * y;          // d xd / d y = d yd / d x
        const T d = rad + T(2.0f) * y * y * dr + T(6.0f) * p1 * y + T(2.0f) * p2 * x;  // d yd / d y
        // d(x, y)/dp = [iz, 0, -x iz; 0, iz, -y iz]
        const T ax = T(c.fx) * iz, ay = T(c.fy) * iz;
        J[0] = ax * a, J[1] = ax * b, J[2] = -ax * (a * x + b * y);
        J[3] = ay * b, J[4] = ay * d, J[5] = -ay * (b * x + d * y);
    }
    return true;
}

}  // namespace cam
}  // namespace vio
#endif
