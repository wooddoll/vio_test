// E8 pipeline: visual-inertial initialization from a window of keyframes in motion
// (reports/E8.md 3.6).
//
// Linear closed form after Martinelli (IJCV 2014) and Kaiser, Martinelli, Fontana, Scaramuzza
// (RA-L 2017), written from the papers: in the frame of the first keyframe's body, with the
// rotations and the position increments from IMU preintegration,
//   p_i = v_0 t_i - G_0 t_i^2 / 2 + dp_0i,   R_i = dR_0i,
// and every bearing f_ij of point X_j in keyframe i gives [f_ij]x R_ci^T (X_j - c_i) = 0,
// linear in (v_0, G_0, X_j). The points are eliminated per point (3x3 Schur), leaving a 6x6
// system; then |G_0| is fixed to the gravity norm (2-DoF tangent refinement) with weights
// 1 / distance so that the residuals are angles. The gyro bias is found by minimizing that
// angular cost over b_g (first-order preintegration correction, numerical Newton steps);
// the accelerometer bias is left at zero for the bundle adjustment.
//
// Gyro bias: the relative rotation of each consecutive keyframe pair is found from vision
// alone (Kneip & Lynen, ICCV 2013: the smallest eigenvalue of sum n n^T, n = f_i x R f_j,
// minimized over R from the gyro rotation), then b_g is fitted to those rotations by robust
// least squares on the first-order corrected preintegrated rotations (the structure of the
// VINS-Mono gyro bias step, with the eigenvalue rotations in place of an SfM).
#ifndef VIO_PIPELINE_VI_INIT_H
#define VIO_PIPELINE_VI_INIT_H

#include <array>
#include <unordered_map>
#include <vector>

#include "keyframes.h"
#include "vio/imu.h"

namespace vio {
namespace pipe {

struct InitKf {
    double t;
    std::vector<KfObs> obs;
    ImuPreint pre0;  // from the first keyframe to this one (unused for the first), biases ba = 0, bg = bg_lin
};

struct InitOptions {
    double g_norm = 9.81007;
    int min_obs = 3;              // keyframes a point must be seen in
    int min_points = 25;
    double max_g_ratio_err = 0.3; // unconstrained |G_0| / g_norm within 1 +- this
    double focal = 460.0;         // reported residuals in px
    double robust_px = 3.0;       // Cauchy scale of the angular residuals
    bool estimate_bg = true;
    double max_bg = 0.2;          // rad/s, beyond: fail
    double min_parallax_px = 20;  // median rotation-compensated parallax over the window
};

struct InitResult {
    int status = -1;  // 0 ok, -1 too few points, -2 singular, -3 gravity norm, -4 bias, -5 parallax
    double bg[3] = {0, 0, 0};
    double g_ratio = 0;   // unconstrained |G_0| / g_norm (before the norm is fixed)
    double rms_px = 0;    // angular rms of the final linear solution x focal
    int n_points = 0, n_obs = 0;
    int n_rot_pairs = 0;  // keyframe pairs whose visual rotation entered the gyro bias fit
    double parallax_px = 0;  // median rotation-compensated parallax (px)
    double path_m = 0;    // estimated path length over the window (m)
    double cond = 0;      // condition estimate of the reduced 6x6 system (largest / smallest pivot)
    double G0[3] = {0, 0, 0}, v0[3] = {0, 0, 0};  // first body frame
    // gravity-aligned world (z up, yaw of the first body = 0, origin at the first body)
    std::vector<Pose> T_wb;
    std::vector<std::array<double, 3>> v;
    std::unordered_map<int, std::array<double, 3>> X;
};

int vi_init_linear(const std::vector<InitKf> &kfs, const double R_bc[9], const double p_bc[3], const double bg_lin[3],
                   const InitOptions &o, InitResult *res);

}  // namespace pipe
}  // namespace vio
#endif
