/* Compile-time size limits for the core library (dev_plan 1.2). C compatible. */
#ifndef VIO_CONFIG_H
#define VIO_CONFIG_H

#define VIO_MAX_KF 11            /* keyframes in the window */
#define VIO_MAX_MAP_KF 8         /* fixed map keyframes a window problem may add (covisibility BA) */
#define VIO_MAX_BA_KF (VIO_MAX_KF + VIO_MAX_MAP_KF) /* keyframes in one BA problem */
#define VIO_MAX_FEAT_PER_FRAME 200
#define VIO_MAX_LANDMARKS 300    /* points in one window problem */

#ifndef VIO_LANES
#define VIO_LANES 16             /* SIMD width; SoA buffers are padded to a multiple of it */
#endif

/* A point is observed at most once per keyframe; its host observation defines it,
 * so it has at most VIO_MAX_KF - 1 target observations. */
#define VIO_MAX_OBS_PER_POINT (VIO_MAX_KF - 1)
#define VIO_MAX_POSE_VARS ((VIO_MAX_KF - 1) * 6) /* one keyframe is fixed (gauge) */

#ifdef __cplusplus
namespace vio {
constexpr int MAX_KF = VIO_MAX_KF;
constexpr int MAX_MAP_KF = VIO_MAX_MAP_KF;
constexpr int MAX_BA_KF = VIO_MAX_BA_KF;
constexpr int MAX_LANDMARKS = VIO_MAX_LANDMARKS;
constexpr int LANES = VIO_LANES;
constexpr int MAX_OBS_PER_POINT = VIO_MAX_OBS_PER_POINT;
constexpr int MAX_POSE_VARS = VIO_MAX_POSE_VARS;
constexpr int pad_lanes(int n) { return (n + LANES - 1) / LANES * LANES; }
}  // namespace vio
#endif

#endif
