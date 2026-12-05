// E8 pipeline, estimator (reports/E8.md 3.5, 3.6): keyframe-only visual-inertial sliding
// window on core's BA and marginalization, with the linear visual-inertial initialization.
//
// Per frame: frontend -> IMU propagation from the newest keyframe state (the output pose until
// M4 adds the per-frame pose-only tracker) -> keyframe decision. Per keyframe: marginalize the
// oldest keyframe when the window is full -> add the keyframe -> triangulate new tracks ->
// BA (IMU factors between consecutive keyframes, prior, shared bias) -> write back.
#ifndef VIO_PIPELINE_ESTIMATOR_H
#define VIO_PIPELINE_ESTIMATOR_H

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include <opencv2/features2d.hpp>

#include "frontend.h"
#include "imu_hist.h"
#include "keyframes.h"
#include "map.h"
#include "posegraph.h"
#include "vi_init.h"
#include "vio/ba.h"

namespace vio {
namespace pipe {

struct EstimatorOptions {
    FrontendOptions fe;
    KfOptions kf;
    InitOptions init;
    MapOptions map;  // M6 map re-association (E8_MAP=0 turns it off, for controls on the same binary)
    // initialization gates (reports/E8.md 8, M3: from the init harness on 11 sequences)
    double init_max_rms_px = 1.5;
    double init_max_cond = 50.0;
    int init_min_points = 30;
    double init_min_path_m = 0.2;     // the window must move (scale and depths observable)
    double init_ba_max_rms_px = 2.0;   // after the refinement BA
    double init_sigma_ba = 0.2, init_sigma_bg = 0.02;  // bias prior at initialization
    double init_max_ba = 0.5;          // |ba| after the refinement BA
    // static initialization (reports/E8.md 3.6): IMU still over static_window s and the image
    // still (mean track motion per frame below static_px) for as long
    bool static_init = true;
    double static_window = 1.0;
    double static_acc_std = 0.1;    // m/s^2, norm of the per-axis standard deviations
    double static_gyr_std = 0.01;   // rad/s
    double static_px = 0.5;         // px per frame
    double static_sigma_bg = 0.005, static_sigma_v = 0.02;
    bool zero_velocity_hold = true;  // while still: newest keyframe moved to the frame, v = 0, no IMU propagation
    double hold_window = 0.3;        // s of image stillness before the hold starts
    double hold_px = 0.3;            // px per frame (mean track motion)
    // VINS-style per-sample noise (yaml of the comparison runs)
    double acc_n = 0.1, gyr_n = 0.01, acc_w = 0.001, gyr_w = 0.0001;
    double g_norm = 9.81007;
    double kf_min_interval = 0.1;  // s: keyframes at most 10 Hz (VINS estimator rate)
    // solver (baseline configuration of the VINS adapter runs, scripts/run_kidnap.sh BASE)
    int iters = 10;
    double huber_px = 1.5;
    int free_gauge = 2;
    int marg_sqrt = 1;
    int gauge_project = 3;
    double marg_vision_pivot = 1e-4;  // vision Cholesky pivots kept above this x diagonal (core default 1e-6 broke
                                      // down in float32 on 2 of the M5 runs, reports/E8.md M5)  // FEJ projection (reports/eval_rpe.md gauge study, 2026-12-04)
    // per-frame pose-only tracking (M4): landmarks fixed, IMU propagation as the prior
    bool tracker = true;
    int tracker_min_points = 15;
    double po_sigma_rot = 0.001, po_sigma_rot_rate = 0.002;  // rad, rad/s since the keyframe (gyro is accurate short-term)
    double po_sigma_pos = 0.02, po_sigma_pos_rate = 0.2;    // m, m/s since the keyframe
    // health (adapter 1a gate, reports/E7.md; EuRoC MAV speeds, the ground-robot version uses wheels)
    double probation_s = 8.0;       // output untrusted after every initialization
    double probation_speed = 3.5;   // m/s, failure after probation_strikes keyframe solves above it (2.5 of the adapter gate
                                    // flagged MH_03 re-initialized at a true 2.6 m/s, reports/E8.md M4)
    int probation_strikes = 3;
    double fail_speed = 4.0;        // m/s at a keyframe solve: failure
    double jump_speed = 5.0;        // m/s between consecutive outputs, jump_strikes in a row: failure
    int jump_strikes = 3;
    int degraded_n = 3;             // failures within degraded_window s: degraded
    double max_frame_gap = 0.5;     // s between frames: sensor gap, reset
    int starve_points = 30;         // full window solving on fewer BA points than this ...
    double starve_s = 2.0;          // ... for longer than this while the image moves: failure (static starts
                                    // have no points for up to 9 s; moving clean runs at most 0.6 s)
    double degraded_window = 30.0;
    // hard state limits (any time)
    double max_speed = 10.0;  // m/s
    double max_bias_a = 1.0, max_bias_g = 0.5;
};

enum class EstState { INIT, VIO };

struct EstFrameOut {
    bool have_pose = false;
    double t = 0;
    double q_wb[4] = {1, 0, 0, 0};  // w x y z
    double p[3] = {0, 0, 0}, v[3] = {0, 0, 0};
    bool is_kf = false;
    int n_track = 0, n_landmarks = 0;
    // last solve
    int ba_status = 0, ba_iters = 0, ba_points = 0, ba_obs = 0, prior_dim = 0;
    double ba_initial = 0, ba_final = 0, t_ba_ms = 0, t_marg_ms = 0, t_fe_ms = 0;
    bool marginalized = false;
    bool reset = false;          // a failure reset the estimator in this frame
    bool initialized_now = false;
    int init_kind = 0;           // 1 dynamic, 2 static (with initialized_now)
    bool hold = false;           // zero-velocity hold in this frame
    int health = 2;              // 0 normal, 1 probation, 2 initializing, 3 degraded
    int po_used = 0, po_outliers = 0, po_status = -9;  // pose-only of this frame (-9: not run)
    double po_rms = 0;
};

class Estimator {
public:
    Estimator(const VioCamera &cam, const double T_bc[16], double imu_rate, const EstimatorOptions &o);
    ~Estimator();
    void process(const cv::Mat &img, double t, const std::vector<ImuSample> &imu, EstFrameOut *out);
    EstState state() const { return st_; }
    // event log lines (failure / init), drained by the runner
    std::vector<std::string> &events() { return ev_; }
    int n_resets() const { return n_resets_; }
    int n_marg_retries() const { return n_marg_retry_; }
    std::string map_summary() const;
    // window keyframes (time, body pose) after the latest accepted initialization's BA
    const std::vector<std::pair<double, Pose>> &init_window() const { return init_win_; }

private:
    struct KfState {
        double v[3];
        float ba[3], bg[3];
    };
    void reset(const char *why, double t);
    void process_(const cv::Mat &img, double t, const std::vector<ImuSample> &imu, EstFrameOut *out);
    bool corr_update(double t, const AssocStats &st, bool set_target);  // agreement of two accepted PnP poses (mode 1: sets the target)
    Pose corr_pose() const;                                             // map frame <- raw (current target)
    void covis_step(double t);                                          // mode 2: covis BA after a keyframe entered the map
    void corr_apply(EstFrameOut *out);
    Pose kf_pose(int k) const;
    Pose map_kf(int k) const;                     // map keyframe pose in the window frame (mode 3 alignment)
    void map_x(const float *X, double *Y) const;  // map point in the window frame
    bool have_md_ = false;                        // mode 3 alignment: window <- map, 4-DoF (yaw, t)
    double md_yaw_ = 0, md_t_[3] = {0, 0, 0};
    long n_vio_marg_ = 0, n_lba_stale_ = 0;  // marginalizations in VIO state (lba_skip); stale landmarks refreshed
    long n_md_ = 0, n_rt_ = 0, n_rt_mat_ = 0, n_lba_ = 0, sum_lba_drop_ = 0, sum_lba_loc_ = 0, sum_lba_fix_ = 0;
    double sum_lba_ms_ = 0;  // window keyframe k, or the map keyframe in slot k - N
    std::vector<std::vector<std::pair<int, int>>> pt_kfs_;  // map point -> (map keyframe, index in its obs), built incrementally
    size_t pt_kfs_n_ = 0;
    long n_mv_pts_ = 0, n_mv_obs_ = 0;
    void absorb_jump(const Pose &Tpre, const Pose &Tpost);  // map mode 3 output smoothing                 // map mode 1: rate-limited correction of the output
    bool try_init(double t);
    bool try_static_init(double t, const FrameObs &fo);
    bool imu_still(double t, double window, double *acc_std, double *gyr_std, double ma[3], double mg[3]) const;
    void set_bias_prior(double sig_ba, double sig_bg, double sig_v);
    bool solve(EstFrameOut *out, bool init_ba);
    bool marginalize_oldest(EstFrameOut *out);
    void build_problem(bool with_map = false);
    void make_feat(const FrameObs &fo);   // descriptors of the keyframe just added (feat_)
    void map_step(EstFrameOut *out);      // re-association of the newest keyframe (after its solve)
    Pose host_pose(int q) const;          // host keyframe pose of problem point q (window or map)
    bool preint_window();  // IMU factors between consecutive keyframes at the current biases
    bool propagate(double t, double R_wb[9], double p[3], double v[3]);
    bool track_pose(const FrameObs &fo, double t, double R[9], double p[3], EstFrameOut *out);
    Pose body_of(int i) const;
    bool sane() const;
    bool debug_at(double t) const;

    VioCamera cam_;
    double T_bc_[16];
    Pose Tbc_, Tcb_;
    float R_bc_f_[9], p_bc_f_[3];
    EstimatorOptions o_;
    ImuNoise noise_;
    Frontend fe_;
    KeyframeManager km_;
    ImuHistory ih_;
    EstState st_ = EstState::INIT;
    std::vector<KfState> ks_;           // parallel to the keyframe window (VIO)
    std::vector<ImuFactor> imu_;        // between window keyframes i-1, i (VIO)
    double Rg_[9];                      // INIT: gyro-integrated rotation (bias estimate bg_init_)
    float bg_init_[3] = {0, 0, 0};
    double t_last_ = -1.0, t_init_ = 0.0;
    // health
    int prob_strikes_ = 0, jump_strikes_ = 0;
    double starve_since_ = -1.0;
    bool had_points_ = false;
    double last_out_t_ = -1.0, last_out_p_[3] = {0, 0, 0};
    std::vector<double> fail_times_;
    bool health_check(double t, EstFrameOut *out);
    char fail_why_[96] = {0};
    long frame_ = 0;
    // BA problem buffers
    std::vector<uint8_t> host_;
    std::vector<float> px_, py_, ou_, ov_, rho_;
    std::vector<int32_t> begin_;
    std::vector<uint8_t> okf_;
    std::vector<int> pid_;              // landmark id of each problem point
    BaState bs_;
    BaPrior prior_;
    bool have_prior_ = false;
    std::vector<unsigned char> mem_;
    std::vector<std::string> ev_;
    int n_resets_ = 0;
    int n_marg_retry_ = 0;
    // map (M6)
    Map map_;
    PoseGraph pg_;  // mode 1 pose graph over the map keyframes (o_.map.pg)
    long n_pg_opt_ = 0, n_pg_loop_ = 0, n_pg_skip_ = 0, n_pg_gate_ = 0;
    long n_lf_call_ = 0, n_lf_try_ = 0, n_lf_ok_ = 0, lf_rej_[4] = {0, 0, 0, 0};
    double sum_lf_ms_ = 0, max_lf_ms_ = 0;
    double sum_pg_ms_ = 0, max_pg_ms_ = 0;
    void pg_add_node();
    void pg_loop(const AssocStats &st, const std::vector<std::pair<int, int>> &links, int src);
    std::unordered_map<long, std::vector<KfFeat>> feat_;  // window keyframe index -> features with descriptors
    std::unordered_map<int, int> assoc_;                  // track id -> map point
    struct MapObs {
        int mp;
        float x, y;
    };
    std::unordered_map<long, std::vector<KfFeat>> orbfeat_;  // v2: window keyframe -> ORB pyramid detections
    std::unordered_map<long, std::vector<MapObs>> mobs_;     // v2: window keyframe -> matched map points
    cv::Ptr<cv::ORB> orb2_;
    cv::Ptr<cv::ORB> orb_;
    const cv::Mat *img_ = nullptr;                        // image of the frame being processed
    std::vector<uint8_t> kf_fixed_;
    std::vector<int> map_host_;                           // problem map keyframe j -> map keyframe
    int nmap_ = 0;                                        // map keyframes in the current problem
    long n_assoc_try_ = 0, n_assoc_ok_ = 0, n_assoc_links_ = 0, n_assoc_drop_ = 0, n_map_solves_ = 0, sum_map_pts_ = 0;
    long rej_[4] = {0, 0, 0, 0};
    // map mode 1 output correction: p_map = Rz(yaw) p_raw + t
    struct Corr {
        double yaw = 0, t[3] = {0, 0, 0};
    };
    Corr corr_, corr_target_, corr_last_;
    bool have_corr_ = false;
    bool have_raw_p_ = false;
    double raw_p_[3] = {0, 0, 0};  // previous raw output position (distance travelled)
    double corr_last_t_ = -1e9;
    long n_corr_set_ = 0, n_corr_disagree_ = 0;
    long n_cba_ = 0, n_cba_ok_ = 0, n_cba_bound_ = 0, n_prox_ = 0, n_follow_ = 0;
    long n_cbc_ = 0, n_cbc_wb_ = 0;
    double sum_cbc_ms_ = 0, max_cbc_ms_ = 0;
    int mat_only_env_ = 0;
    int xp_raw_env_ = 1;
    long n_tl_ = 0, n_tl_kf_ = 0, n_tl_wb_ = 0, n_tl_cand_ = 0, n_absorb_ = 0;
    std::unordered_map<long, std::vector<std::pair<int, int>>> xlinks_;  // window keyframe -> (ORB detection, map point) relinks
    long n_xp_proj_ = 0, n_xp_new_ = 0, n_xp_link_ = 0, n_xp_ = 0;
    double sum_xp_ms_ = 0;
    // feature warm-up (reports/E8.md feature count): base density until feat_warm_s after the
    // initialization, then feat_max / feat_mindist (300 features reset 3/33 runs right after init)
    double feat_warm_s_ = -1.0;
    int feat_max_ = 0;
    float feat_mindist_ = 0.0f;
    bool feat_dense_ = false;
    double cba_ok_t_ = -1e9;
    std::vector<std::pair<double, Pose>> init_win_;
    // image stillness: previous frame tracks and the time the image became still
    std::unordered_map<int, std::pair<float, float>> prev_uv_;
    double still_since_ = -1.0, hold_since_ = -1.0;
};

}  // namespace pipe
}  // namespace vio
#endif
