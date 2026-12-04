/* Hot-path scalar type.
 *
 * Normal build: vio::real is float.
 * Instrumented build (VIO_OPCOUNT): vio::real is cfloat, a float wrapper that counts
 * every arithmetic operation into the current phase (opcount.h). Kernels are written
 * once against vio::real, so counts follow the code exactly.
 *
 * Buffers are stored as float; loads/stores between float and real are not counted.
 */
#ifndef VIO_REAL_H
#define VIO_REAL_H

#include <cmath>

#include "vio/opcount.h"

namespace vio {

#ifdef VIO_OPCOUNT

struct cfloat {
    float v;
    cfloat() = default;
    constexpr cfloat(float x) : v(x) {}  // NOLINT: implicit on purpose (literals, loads)
    cfloat &operator+=(cfloat o) { opc_add(); v += o.v; return *this; }
    cfloat &operator-=(cfloat o) { opc_add(); v -= o.v; return *this; }
    cfloat &operator*=(cfloat o) { opc_mul(); v *= o.v; return *this; }
    cfloat &operator/=(cfloat o) { opc_div(); v /= o.v; return *this; }
};
inline cfloat operator+(cfloat a, cfloat b) { opc_add(); return cfloat(a.v + b.v); }
inline cfloat operator-(cfloat a, cfloat b) { opc_add(); return cfloat(a.v - b.v); }
inline cfloat operator*(cfloat a, cfloat b) { opc_mul(); return cfloat(a.v * b.v); }
inline cfloat operator/(cfloat a, cfloat b) { opc_div(); return cfloat(a.v / b.v); }
inline cfloat operator-(cfloat a) { return cfloat(-a.v); } /* sign flip: free */
inline bool operator<(cfloat a, cfloat b) { opc_other(); return a.v < b.v; }
inline bool operator>(cfloat a, cfloat b) { opc_other(); return a.v > b.v; }
inline bool operator<=(cfloat a, cfloat b) { opc_other(); return a.v <= b.v; }
inline bool operator>=(cfloat a, cfloat b) { opc_other(); return a.v >= b.v; }
inline cfloat vsqrt(cfloat a) { opc_sqrt(); return cfloat(std::sqrt(a.v)); }
inline cfloat vsin(cfloat a) { opc_other(); return cfloat(std::sin(a.v)); }
inline cfloat vcos(cfloat a) { opc_other(); return cfloat(std::cos(a.v)); }
inline cfloat vabs(cfloat a) { opc_other(); return cfloat(std::fabs(a.v)); }
inline cfloat vmin(cfloat a, cfloat b) { opc_other(); return cfloat(a.v < b.v ? a.v : b.v); }
inline cfloat vmax(cfloat a, cfloat b) { opc_other(); return cfloat(a.v > b.v ? a.v : b.v); }
inline cfloat vselect(bool c, cfloat a, cfloat b) { opc_other(); return c ? a : b; }
inline cfloat vatan2(cfloat y, cfloat x) { opc_other(); return cfloat(std::atan2(y.v, x.v)); }
inline cfloat vexp(cfloat a) { opc_other(); return cfloat(std::exp(a.v)); }
inline cfloat vcbrt(cfloat a) { opc_other(); return cfloat(std::cbrt(a.v)); }
inline float to_f(cfloat a) { return a.v; }
inline bool is_finite(cfloat a) { opc_other(); return std::isfinite(a.v); }
using real = cfloat;

#else

inline float vsqrt(float a) { return std::sqrt(a); }
inline float vsin(float a) { return std::sin(a); }
inline float vcos(float a) { return std::cos(a); }
inline float vabs(float a) { return std::fabs(a); }
inline float vmin(float a, float b) { return a < b ? a : b; }
inline float vmax(float a, float b) { return a > b ? a : b; }
inline float vselect(bool c, float a, float b) { return c ? a : b; }
inline float vatan2(float y, float x) { return std::atan2(y, x); }
inline float vexp(float a) { return std::exp(a); }
inline float vcbrt(float a) { return std::cbrt(a); }
inline float to_f(float a) { return a; }
inline bool is_finite(float a) { return std::isfinite(a); }
using real = float;

#endif

/* double overloads: reference implementations in tests instantiate the same templates */
inline double vsqrt(double a) { return std::sqrt(a); }
inline double vsin(double a) { return std::sin(a); }
inline double vcos(double a) { return std::cos(a); }
inline double vabs(double a) { return std::fabs(a); }
inline double vatan2(double y, double x) { return std::atan2(y, x); }
inline double vselect(bool c, double a, double b) { return c ? a : b; }
inline double to_d(double a) { return a; }

}  // namespace vio

#endif
