// E8 pipeline, keyframe manager (reports/E8.md 3.4): keyframe decision, sliding window of
// keyframes with their observations, landmark triangulation from the window poses.
//
// Poses are given from outside (GT oracle in M2, the estimator later). The manager owns the
// association track id -> landmark and the per-keyframe observations the estimator will use.
#ifndef VIO_PIPELINE_KEYFRAMES_H
#define VIO_PIPELINE_KEYFRAMES_H

#include <deque>
#include <unordered_map>
#include <vector>

#include "frontend.h"

namespace vio {
namespace pipe {

struct Pose {
    double R[9];  // world <- frame, row-major
    double p[3];
};

struct KfOptions {
    int window = 11;
    float focal = 460.0f;           // px per normalized unit (thresholds in px)
    float min_parallax_px = 10.0f;  // rotation-compensated mean parallax to the last KF (VINS keyframe_parallax)
    float min_tracked_ratio = 0.5f; // KF when fewer of the last KF's tracks survive
    int min_tracked = 40;
    double max_interval = 1.0;      // s, bounds the preintegration interval
    double min_interval = 0.0;      // s, no keyframe sooner (except when tracking collapses)
    // landmark acceptance
    float tri_min_parallax_deg = 1.0f;
    float tri_max_rms_px = 1.5f;
    float min_depth = 0.1f, max_depth = 40.0f;
};

struct KfObs {
    int id;
    float x, y;  // normalized
};

struct Keyframe {
    long index;  // frame index
    double t;
    Pose T_wc;
    std::vector<KfObs> obs;
};

struct Landmark {
    float X[3];
    int n_kf = 0;    // window keyframes it was triangulated from
    float rms_px = 0;
    long last_kf = -1;
};

struct KfDecision {
    bool is_kf = false;
    int reason = 0;  // bit 1 parallax, 2 tracked, 4 interval, 8 first
    float parallax_px = 0;
    int common = 0;  // tracks shared with the last KF
};

class KeyframeManager {
public:
    explicit KeyframeManager(const KfOptions &o) : opt_(o) {}
    // R_wc of the current frame is needed to compensate the rotation in the parallax test.
    KfDecision decide(const FrameObs &fo, const Pose &T_wc) const;
    // Insert the frame as a keyframe and triangulate the tracks seen in >= 2 window KFs
    // (all of them when retriangulate_all, else only the tracks without a landmark). With
    // auto_pop the oldest keyframe is dropped when the window is over its size; otherwise the
    // caller pops it (after marginalizing it).
    void add_keyframe(long index, const FrameObs &fo, const Pose &T_wc, bool auto_pop = true, bool retriangulate_all = true);
    void pop_oldest() { if (!win_.empty()) win_.pop_front(); }
    // Move the newest keyframe to this frame (time and observations), pose unchanged: the
    // device is still (zero-velocity hold).
    void refresh_newest(long index, const FrameObs &fo);
    void set_pose(int i, const Pose &T_wc) { win_[i].T_wc = T_wc; }
    void set_landmark(int id, const float X[3], int n_kf);
    void erase_landmark(int id) { lm_.erase(id); }
    void clear() { win_.clear(); lm_.clear(); }
    const std::deque<Keyframe> &window() const { return win_; }
    const std::unordered_map<int, Landmark> &landmarks() const { return lm_; }
    int tri_attempts() const { return tri_try_; }
    int tri_accepted() const { return tri_ok_; }

private:
    void triangulate(bool all);

public:
    // landmarks last solved or triangulated before window keyframe `before` (outside the BA point budget, or tracks
    // that ended): triangulated again from the current window poses into *L (a copy of landmarks(); the window's own
    // landmarks are not changed). Returns the number refreshed
    int refresh_stale(long before, std::unordered_map<int, Landmark> *L) const;

private:
    KfOptions opt_;
    std::deque<Keyframe> win_;
    std::unordered_map<int, Landmark> lm_;
    int tri_try_ = 0, tri_ok_ = 0;
};

// T_wc = T_wb * T_bc
Pose compose(const Pose &a, const Pose &b);
Pose pose_from(const double q_wxyz[4], const double p[3]);
Pose pose_from_T(const double T[16]);
// Reprojection of world point X into the frame (normalized coords); false if behind.
bool project_norm(const Pose &T_wc, const float X[3], float *x, float *y);

}  // namespace pipe
}  // namespace vio
#endif
