// E8 pipeline: small double-precision 3D helpers for the assembly layer (initialization,
// state bookkeeping). Row-major 3x3. The hot path stays in core (float32).
#ifndef VIO_PIPELINE_GEOM_H
#define VIO_PIPELINE_GEOM_H

#include <algorithm>
#include <cmath>

namespace vio {
namespace pipe {
namespace g3 {

inline void eye(double *M)
{
    for (int i = 0; i < 9; i++) M[i] = (i % 4 == 0) ? 1.0 : 0.0;
}
inline void mm(const double *A, const double *B, double *C)  // C = A B (C may not alias)
{
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) C[3 * r + c] = A[3 * r] * B[c] + A[3 * r + 1] * B[3 + c] + A[3 * r + 2] * B[6 + c];
}
inline void mtm(const double *A, const double *B, double *C)  // C = A^T B
{
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) C[3 * r + c] = A[r] * B[c] + A[3 + r] * B[3 + c] + A[6 + r] * B[6 + c];
}
inline bool inv3(const double *A, double *B)  // B = A^-1 (3x3); false if singular
{
    const double c0 = A[4] * A[8] - A[5] * A[7], c1 = A[5] * A[6] - A[3] * A[8], c2 = A[3] * A[7] - A[4] * A[6];
    const double det = A[0] * c0 + A[1] * c1 + A[2] * c2;
    if (!(std::abs(det) > 1e-300)) return false;
    const double id = 1.0 / det;
    B[0] = c0 * id, B[1] = (A[2] * A[7] - A[1] * A[8]) * id, B[2] = (A[1] * A[5] - A[2] * A[4]) * id;
    B[3] = c1 * id, B[4] = (A[0] * A[8] - A[2] * A[6]) * id, B[5] = (A[2] * A[3] - A[0] * A[5]) * id;
    B[6] = c2 * id, B[7] = (A[1] * A[6] - A[0] * A[7]) * id, B[8] = (A[0] * A[4] - A[1] * A[3]) * id;
    return true;
}
inline void mmt(const double *A, const double *B, double *C)  // C = A B^T
{
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++)
            C[3 * r + c] = A[3 * r] * B[3 * c] + A[3 * r + 1] * B[3 * c + 1] + A[3 * r + 2] * B[3 * c + 2];
}
inline void mv(const double *A, const double *x, double *y)
{
    for (int r = 0; r < 3; r++) y[r] = A[3 * r] * x[0] + A[3 * r + 1] * x[1] + A[3 * r + 2] * x[2];
}
inline void mtv(const double *A, const double *x, double *y)
{
    for (int r = 0; r < 3; r++) y[r] = A[r] * x[0] + A[3 + r] * x[1] + A[6 + r] * x[2];
}
inline void skew(const double *w, double *M)
{
    M[0] = 0, M[1] = -w[2], M[2] = w[1];
    M[3] = w[2], M[4] = 0, M[5] = -w[0];
    M[6] = -w[1], M[7] = w[0], M[8] = 0;
}
inline double dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline double norm(const double *a) { return std::sqrt(dot(a, a)); }
inline void cross(const double *a, const double *b, double *c)
{
    c[0] = a[1] * b[2] - a[2] * b[1], c[1] = a[2] * b[0] - a[0] * b[2], c[2] = a[0] * b[1] - a[1] * b[0];
}
inline void exp_so3(const double *w, double *R)
{
    const double t2 = dot(w, w), t = std::sqrt(t2);
    double a, b;
    if (t < 1e-6) {
        a = 1.0 - t2 / 6.0, b = 0.5 - t2 / 24.0;
    } else {
        a = std::sin(t) / t, b = (1.0 - std::cos(t)) / t2;
    }
    double K[9], K2[9];
    skew(w, K);
    mm(K, K, K2);
    eye(R);
    for (int i = 0; i < 9; i++) R[i] += a * K[i] + b * K2[i];
}
inline void log_so3(const double *R, double *w)
{
    double c = 0.5 * (R[0] + R[4] + R[8] - 1.0);
    c = c > 1.0 ? 1.0 : (c < -1.0 ? -1.0 : c);
    const double t = std::acos(c);
    const double v[3] = {R[7] - R[5], R[2] - R[6], R[3] - R[1]};
    if (t < 1e-6) {
        for (int i = 0; i < 3; i++) w[i] = 0.5 * v[i];
        return;
    }
    if (t > M_PI - 1e-4) {  // near pi: axis from the largest diagonal
        int k = (R[0] >= R[4] && R[0] >= R[8]) ? 0 : (R[4] >= R[8] ? 1 : 2);
        double ax[3];
        ax[k] = std::sqrt(std::max(0.0, 0.5 * (R[4 * k] + 1.0)));
        for (int j = 0; j < 3; j++)
            if (j != k) ax[j] = (R[3 * k + j] + R[3 * j + k]) / (4.0 * std::max(ax[k], 1e-12));  // R = 2 n n^T - I
        const double n = norm(ax);
        for (int i = 0; i < 3; i++) w[i] = t * ax[i] / n;
        return;
    }
    const double s = t / (2.0 * std::sin(t));
    for (int i = 0; i < 3; i++) w[i] = s * v[i];
}
inline double rot_angle_deg(const double *A, const double *B)  // angle of A^T B
{
    double C[9];
    mtm(A, B, C);
    double c = 0.5 * (C[0] + C[4] + C[8] - 1.0);
    c = c > 1.0 ? 1.0 : (c < -1.0 ? -1.0 : c);
    return std::acos(c) * 180.0 / M_PI;
}
// Rotation R with R * a = b direction (minimal rotation), a and b any length
inline void rot_between(const double *a, const double *b, double *R)
{
    double an[3], bn[3], ax[3];
    const double na = norm(a), nb = norm(b);
    for (int i = 0; i < 3; i++) an[i] = a[i] / na, bn[i] = b[i] / nb;
    cross(an, bn, ax);
    const double s = norm(ax), c = dot(an, bn);
    if (s < 1e-12) {
        if (c > 0) {
            eye(R);
        } else {  // 180 deg about any axis orthogonal to a
            double o[3] = {1, 0, 0};
            if (std::fabs(an[0]) > 0.9) o[0] = 0, o[1] = 1;
            cross(an, o, ax);
            const double n = norm(ax);
            for (double &x : ax) x *= M_PI / n;
            exp_so3(ax, R);
        }
        return;
    }
    const double th = std::atan2(s, c);
    for (double &x : ax) x *= th / s;
    exp_so3(ax, R);
}
// Yaw (about world z) of a rotation R_wb: heading of the body x axis projected on the xy plane
inline double yaw_of(const double *R) { return std::atan2(R[3], R[0]); }
inline void rot_z(double yaw, double *R)
{
    const double c = std::cos(yaw), s = std::sin(yaw);
    R[0] = c, R[1] = -s, R[2] = 0, R[3] = s, R[4] = c, R[5] = 0, R[6] = 0, R[7] = 0, R[8] = 1;
}

}  // namespace g3
}  // namespace pipe
}  // namespace vio
#endif
