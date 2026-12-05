#include "estimator.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>

#include "geom.h"
#include "vio/hamming.h"
#include "vio/pose_only.h"

namespace vio {
namespace pipe {
namespace {

double ms_since(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

Pose inverse(const Pose &T)
{
    Pose I;
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) I.R[3 * r + c] = T.R[3 * c + r];
    g3::mv(I.R, T.p, I.p);
    for (double &x : I.p) x = -x;
    return I;
}

void quat_of(const double *R, double *q)  // w x y z
{
    const double tr = R[0] + R[4] + R[8];
    if (tr > 0) {
        const double s = std::sqrt(tr + 1.0) * 2;
        q[0] = 0.25 * s, q[1] = (R[7] - R[5]) / s, q[2] = (R[2] - R[6]) / s, q[3] = (R[3] - R[1]) / s;
    } else if (R[0] > R[4] && R[0] > R[8]) {
        const double s = std::sqrt(1.0 + R[0] - R[4] - R[8]) * 2;
        q[0] = (R[7] - R[5]) / s, q[1] = 0.25 * s, q[2] = (R[1] + R[3]) / s, q[3] = (R[2] + R[6]) / s;
    } else if (R[4] > R[8]) {
        const double s = std::sqrt(1.0 + R[4] - R[0] - R[8]) * 2;
        q[0] = (R[2] - R[6]) / s, q[1] = (R[1] + R[3]) / s, q[2] = 0.25 * s, q[3] = (R[5] + R[7]) / s;
    } else {
        const double s = std::sqrt(1.0 + R[8] - R[0] - R[4]) * 2;
        q[0] = (R[3] - R[1]) / s, q[1] = (R[2] + R[6]) / s, q[2] = (R[5] + R[7]) / s, q[3] = 0.25 * s;
    }
}

}  // namespace

Estimator::Estimator(const VioCamera &cam, const double T_bc[16], double imu_rate, const EstimatorOptions &o)
    : cam_(cam), o_(o), fe_(cam, T_bc, o.fe), km_(o.kf), mem_(32u << 20)
{
    KfOptions ko = o.kf;
    ko.min_interval = o.kf_min_interval;
    km_ = KeyframeManager(ko);
    if (const char *e = std::getenv("E8_VPIV")) o_.marg_vision_pivot = std::atof(e);  // experiments
    if (const char *e = std::getenv("E8_MAP")) o_.map.enable = std::atoi(e) != 0;
    if (const char *e = std::getenv("E8_MAP_ORIENT")) o_.map.oriented = std::atoi(e) != 0;
    if (const char *e = std::getenv("E8_MAP_V2")) o_.map.v2 = std::atoi(e) != 0;
    if (o_.map.v2) o_.map.oriented = true;
    if (const char *e = std::getenv("E8_MAP_MODE")) o_.map.mode = std::atoi(e);
    if (const char *e = std::getenv("E8_PG"))  // on, loop sigma m, loop sigma deg, sequential sigma per m, huber, sequential yaw sigma deg per m
        std::sscanf(e, "%d,%lf,%lf,%lf,%lf,%lf,%lf", &o_.map.pg, &o_.map.pg_loop_sp, &o_.map.pg_loop_sth_deg, &o_.map.pg_sp_per_m, &o_.map.pg_huber,
                    &o_.map.pg_sth_per_m_deg, &o_.map.pg_gate_yaw_deg);
    if (const char *e = std::getenv("E8_LF"))  // pose-free loop search: on, every, vote hamming, min votes, min inliers, max dp, max drot
        std::sscanf(e, "%d,%d,%d,%d,%d,%lf,%lf,%f,%d", &o_.map.lf, &o_.map.lf_every, &o_.map.lf_vote_ham, &o_.map.lf_min_votes, &o_.map.lf_min_inl,
                    &o_.map.lf_max_dp, &o_.map.lf_max_drot_deg, &o_.map.lf_thr_px, &o_.map.lf_mih);
    if (const char *e = std::getenv("E8_MAP_MINAGE")) o_.map.min_age_s = std::atof(e);
    if (const char *e = std::getenv("E8_PROX"))  // experiments: radius px, separation px, max Hamming
        o_.map.prox = std::sscanf(e, "%f,%f,%d,%lf", &o_.map.prox_px, &o_.map.prox_sep_px, &o_.map.prox_max_hamming, &o_.map.prox_follow_s) >= 1;
    if (const char *e = std::getenv("E8_CBA"))  // experiments: free keyframes, min age s, min links, sigma rot rad, sigma pos m, min link points, max sigma yaw deg, max sigma pos m
        std::sscanf(e, "%d,%lf,%d,%lf,%lf,%d,%lf,%lf", &o_.map.cba_free, &o_.map.cba_min_age, &o_.map.cba_min_links, &o_.map.cba_sig_rot, &o_.map.cba_sig_pos,
                    &o_.map.cba_min_link_pts, &o_.map.cba_max_sig_yaw_deg, &o_.map.cba_max_sig_pos);
    if (const char *e = std::getenv("E8_XPTS"))  // experiments: ORB features, previous keyframes, projection keyframes, max Hamming
        o_.map.xpts = std::sscanf(e, "%d,%d,%d,%d,%d,%f", &o_.map.xp_features, &o_.map.xp_prev, &o_.map.xp_proj_kf, &o_.map.xp_hamming, &xp_raw_env_,
                                  &o_.map.xp_min_par_deg) >= 1;
    o_.map.xp_raw = xp_raw_env_ != 0;
    if (std::getenv("E8_XP_FUSE")) o_.map.xp_fuse = true;
    if (const char *e = std::getenv("E8_TL"))  // mode 3: radius px, outlier px, min matches, max map points per problem
        std::sscanf(e, "%f,%f,%d,%d,%f,%d,%d", &o_.map.tl_px, &o_.map.tl_out_px, &o_.map.tl_min, &o_.map.tl_max_pts, &o_.map.tl_pnp_px,
                    &o_.map.tl_wb, &o_.map.tl_gate);
    if (o_.map.mode == 3) o_.map.max_map_points = o_.map.tl_max_pts;
    if (const char *e = std::getenv("E8_LBA_REL")) std::sscanf(e, "%lf,%lf", &o_.map.lba_rel_t, &o_.map.lba_rel_r);
    if (const char *e = std::getenv("E8_LBA"))  // map local BA: local keyframes, min shared points, fixed keyframes, iterations
        std::sscanf(e, "%d,%d,%d,%d,%d,%d", &o_.map.lba_n_local, &o_.map.lba_min_shared, &o_.map.lba_n_fixed, &o_.map.lba_iters, &o_.map.lba_refresh,
                    &o_.map.lba_skip);
    if (const char *e = std::getenv("E8_RT"))  // re-triangulation: min inlier views, min parallax deg, max px, max sigma m; tracking mature only
        std::sscanf(e, "%d,%lf,%lf,%lf,%d", &o_.map.rt_min_obs, &o_.map.rt_min_par_deg, &o_.map.rt_max_px, &o_.map.rt_max_sig, &o_.map.tl_mature);
    if (const char *e = std::getenv("E8_TL_ALIGN")) std::sscanf(e, "%d,%lf", &o_.map.tl_align, &o_.map.tl_align_gain);
    if (const char *e = std::getenv("E8_TL_REHOST")) o_.map.tl_rehost = std::atoi(e);
    if (const char *e = std::getenv("E8_TL_GAUGE")) o_.map.tl_gauge = std::atoi(e);
    if (const char *e = std::getenv("E8_TL_MV")) std::sscanf(e, "%d,%d,%d", &o_.map.tl_mv_min, &o_.map.tl_mv_max, &o_.map.tl_mv_prior);
    if (const char *e = std::getenv("E8_TL_NOBS")) o_.map.tl_min_nobs = std::atoi(e);
    if (const char *e = std::getenv("E8_TL_SMOOTH")) std::sscanf(e, "%lf,%lf", &o_.map.tl_step_m, &o_.map.tl_step_deg);
    if (const char *e = std::getenv("E8_FEATW"))  // experiments: dense KLT max features, min distance px, seconds after init
        std::sscanf(e, "%d,%f,%lf", &feat_max_, &feat_mindist_, &feat_warm_s_);
    if (const char *e = std::getenv("E8_CBC"))  // continuous covis BA: neighbours max, min shared points, mature only, mature n_obs, mature sigma m
        o_.map.cba_cont = std::sscanf(e, "%d,%d,%d,%d,%lf,%lf,%lf,%d", &o_.map.cba_nb_max, &o_.map.cba_nb_min, &mat_only_env_, &o_.map.mat_nobs, &o_.map.mat_sig,
                                      &o_.map.cba_ref_sig_rot, &o_.map.cba_ref_sig_pos, &o_.map.cba_min_obs) >= 1;
    o_.map.mat_only = mat_only_env_ != 0;
    if (const char *e = std::getenv("E8_MAPCORR"))  // experiments: agree m, agree deg, agree s, step m, step deg
        std::sscanf(e, "%lf,%lf,%lf,%lf,%lf", &o_.map.agree_dp, &o_.map.agree_drot_deg, &o_.map.agree_s, &o_.map.step_m, &o_.map.step_deg);
    if (const char *e = std::getenv("E8_MAPOPT"))  // experiments: search px, max Hamming, ratio, PnP threshold px
        std::sscanf(e, "%f,%d,%f,%f,%d,%f", &o_.map.search_px, &o_.map.max_hamming, &o_.map.ratio, &o_.map.pnp_thr_px,
                    &o_.map.pnp_min_inliers, &o_.map.min_inlier_ratio);
    std::memcpy(T_bc_, T_bc, sizeof T_bc_);
    Tbc_ = pose_from_T(T_bc);
    Tcb_ = inverse(Tbc_);
    for (int i = 0; i < 9; i++) R_bc_f_[i] = (float)Tbc_.R[i];
    for (int i = 0; i < 3; i++) p_bc_f_[i] = (float)Tbc_.p[i];
    noise_ = noise_from_vins(o.acc_n, o.gyr_n, o.acc_w, o.gyr_w, imu_rate);
    g3::eye(Rg_);
    std::memset(&bs_, 0, sizeof bs_);
    std::memset(&prior_, 0, sizeof prior_);
}

Estimator::~Estimator() = default;

Pose Estimator::body_of(int i) const { return compose(km_.window()[i].T_wc, Tcb_); }

void Estimator::reset(const char *why, double t)
{
    fail_times_.push_back(t);
    prob_strikes_ = jump_strikes_ = 0;
    last_out_t_ = -1.0;
    starve_since_ = -1.0;
    had_points_ = false;
    char buf[256];
    std::snprintf(buf, sizeof buf, "core backend: failure detected at %.6f (%s), reset\n", t, why);
    ev_.push_back(buf);
    if (!ks_.empty()) std::memcpy(bg_init_, ks_.back().bg, sizeof bg_init_);
    st_ = EstState::INIT;
    km_.clear();
    ks_.clear();
    imu_.clear();
    map_.clear();  // a new world frame (relocalization into the old map: M6 later)
    pg_.clear();
    assoc_.clear();
    feat_.clear();
    orbfeat_.clear();
    mobs_.clear();
    have_corr_ = false;  // the map is gone with the world frame
    have_raw_p_ = false;
    corr_ = corr_target_ = corr_last_ = Corr();
    corr_last_t_ = -1e9;
    have_prior_ = false;
    g3::eye(Rg_);
    n_resets_++;
}

bool Estimator::sane() const
{
    for (const auto &k : ks_) {
        const double vn = g3::norm(k.v);
        double na = 0, ng = 0;
        for (int a = 0; a < 3; a++) na += k.ba[a] * k.ba[a], ng += k.bg[a] * k.bg[a];
        if (!std::isfinite(vn) || !std::isfinite(na) || !std::isfinite(ng)) return false;
        if (vn > o_.max_speed || std::sqrt(na) > o_.max_bias_a || std::sqrt(ng) > o_.max_bias_g) return false;
    }
    return true;
}

bool Estimator::preint_window()
{
    const auto &W = km_.window();
    imu_.resize(W.size() > 0 ? W.size() - 1 : 0);
    for (size_t i = 0; i + 1 < W.size(); i++) {
        imu_[i].kf_i = (int)i, imu_[i].kf_j = (int)i + 1;
        if (!ih_.preintegrate(W[i].t, W[i + 1].t, ks_[i].ba, ks_[i].bg, noise_, &imu_[i].pre)) return false;
    }
    return true;
}

bool Estimator::propagate(double t, double R[9], double p[3], double v[3])
{
    const auto &W = km_.window();
    if (W.empty()) return false;
    const int n = (int)W.size() - 1;
    const Pose Tb = body_of(n);
    const KfState &k = ks_[n];
    const double dt = t - W[n].t;
    if (dt <= 1e-6) {
        std::memcpy(R, Tb.R, sizeof(double) * 9);
        std::memcpy(p, Tb.p, sizeof(double) * 3);
        std::memcpy(v, k.v, sizeof(double) * 3);
        return true;
    }
    ImuPreint P;
    if (!ih_.preintegrate(W[n].t, t, k.ba, k.bg, noise_, &P, false)) return false;
    double dR[9], dp[3], dv[3], Rdp[3], Rdv[3];
    for (int i = 0; i < 9; i++) dR[i] = P.dR[i];
    for (int i = 0; i < 3; i++) dp[i] = P.dp[i], dv[i] = P.dv[i];
    g3::mm(Tb.R, dR, R);
    g3::mv(Tb.R, dp, Rdp);
    g3::mv(Tb.R, dv, Rdv);
    const double G[3] = {0, 0, o_.g_norm};
    for (int a = 0; a < 3; a++) {
        v[a] = k.v[a] + Rdv[a] - G[a] * dt;
        p[a] = Tb.p[a] + k.v[a] * dt - 0.5 * G[a] * dt * dt + Rdp[a];
    }
    return true;
}

// Pose-only refinement of the propagated pose (R, p in/out) from the tracked landmarks.
// Returns true when the result was taken.
bool Estimator::track_pose(const FrameObs &fo, double t, double R[9], double p[3], EstFrameOut *out)
{
    const auto &L = km_.landmarks();
    std::vector<float> X, Y, Z, u, v;
    for (const auto &o : fo.obs) {
        auto it = L.find(o.id);
        if (it == L.end()) continue;
        X.push_back(it->second.X[0]), Y.push_back(it->second.X[1]), Z.push_back(it->second.X[2]);
        u.push_back(o.u), v.push_back(o.v);
    }
    if ((int)X.size() < o_.tracker_min_points) return false;
    const double dt = std::max(0.0, t - km_.window().back().t);
    const double sr = o_.po_sigma_rot + o_.po_sigma_rot_rate * dt, sp = o_.po_sigma_pos + o_.po_sigma_pos_rate * dt;
    PoPrior pr;
    std::memset(&pr, 0, sizeof pr);
    pr.use = 1;
    for (int i = 0; i < 9; i++) pr.R[i] = (float)R[i];
    for (int i = 0; i < 3; i++) pr.p[i] = (float)p[i];
    for (int i = 0; i < 3; i++) pr.H[7 * i] = (float)(1.0 / (sr * sr)), pr.H[7 * (i + 3)] = (float)(1.0 / (sp * sp));
    float Rf[9], pf[3];
    std::memcpy(Rf, pr.R, sizeof Rf);
    std::memcpy(pf, pr.p, sizeof pf);
    PoOptions po;
    vio_po_default_options(&po);
    PoReport rep;
    VioArena arena;
    vio_arena_init(&arena, mem_.data(), mem_.size());
    const int st = vio_pose_only(&cam_, R_bc_f_, p_bc_f_, (int)X.size(), X.data(), Y.data(), Z.data(), u.data(), v.data(), &pr, Rf, pf,
                                 nullptr, &arena, &po, &rep);
    out->po_status = st, out->po_used = rep.used, out->po_outliers = rep.outliers, out->po_rms = rep.final_rms;
    if (st != 0 || rep.used - rep.outliers < o_.tracker_min_points) return false;
    // reject a result far from the prediction (5 sigma): a wrong solution is worse than the IMU
    double Rd[9], Rp[9], w[3];
    for (int i = 0; i < 9; i++) Rd[i] = Rf[i];
    g3::mtm(R, Rd, Rp);
    g3::log_so3(Rp, w);
    const double dp[3] = {pf[0] - p[0], pf[1] - p[1], pf[2] - p[2]};
    if (g3::norm(w) > 5 * sr || g3::norm(dp) > 5 * sp) {
        out->po_status = -10;
        return false;
    }
    for (int i = 0; i < 9; i++) R[i] = Rf[i];
    for (int i = 0; i < 3; i++) p[i] = pf[i];
    return true;
}

void Estimator::build_problem(bool with_map)
{
    const auto &W = km_.window();
    const auto &L = km_.landmarks();
    const int N = (int)W.size();
    struct View {
        int k;
        float x, y;
    };
    std::unordered_map<int, std::vector<View>> views;
    const bool use_map = with_map && o_.map.enable && (!assoc_.empty() || !mobs_.empty());
    std::unordered_map<int, std::vector<View>> mviews;  // map point -> window observations
    for (int k = 0; k < N; k++)
        for (const auto &o : W[k].obs) {
            if (use_map) {
                auto it = assoc_.find(o.id);
                if (it != assoc_.end()) {  // this track is the map point's: observations go there
                    mviews[it->second].push_back({k, o.x, o.y});
                    continue;
                }
            }
            if (L.count(o.id)) views[o.id].push_back({k, o.x, o.y});
        }
    if (use_map)
        for (int k = 0; k < N; k++) {
            auto it = mobs_.find(W[k].index);
            if (it == mobs_.end()) continue;
            for (const auto &m : it->second) mviews[m.mp].push_back({k, m.x, m.y});
        }
    struct Cand {
        int id, n;
    };
    std::vector<Cand> cand;
    for (auto &e : views)
        if (e.second.size() >= 2) cand.push_back({e.first, (int)e.second.size()});
    std::sort(cand.begin(), cand.end(), [](const Cand &a, const Cand &b) { return a.n != b.n ? a.n > b.n : a.id < b.id; });
    host_.clear(), px_.clear(), py_.clear(), rho_.clear(), begin_.clear(), okf_.clear(), ou_.clear(), ov_.clear(), pid_.clear();
    begin_.push_back(0);
    const int max_win = use_map ? VIO_MAX_LANDMARKS - o_.map.max_map_points : VIO_MAX_LANDMARKS;
    for (const auto &c : cand) {
        if ((int)host_.size() >= max_win) break;
        const auto &vs = views[c.id];
        const Landmark &lm = L.at(c.id);
        const Pose &Th = W[vs[0].k].T_wc;
        float x, y;
        if (!project_norm(Th, lm.X, &x, &y)) continue;
        double d[3] = {lm.X[0] - Th.p[0], lm.X[1] - Th.p[1], lm.X[2] - Th.p[2]}, cpt[3];
        g3::mtv(Th.R, d, cpt);
        if (!(cpt[2] > 0.05)) continue;
        host_.push_back((uint8_t)vs[0].k);
        px_.push_back(vs[0].x), py_.push_back(vs[0].y);
        rho_.push_back((float)(1.0 / cpt[2]));
        pid_.push_back(c.id);
        for (size_t m = 1; m < vs.size(); m++) okf_.push_back((uint8_t)vs[m].k), ou_.push_back(vs[m].x), ov_.push_back(vs[m].y);
        begin_.push_back((int32_t)okf_.size());
    }
    // map points: hosted in their (fixed) map keyframes, the most observed hosts first
    nmap_ = 0;
    map_host_.clear();
    if (use_map && !mviews.empty() && o_.map.mode == 3 && o_.map.tl_mv_min > 0) {
        // multi-view: index the observations of every map point in the map keyframes (incremental, keyframes are appended)
        const auto &MK = map_.keyframes();
        if (pt_kfs_.size() < map_.points().size()) pt_kfs_.resize(map_.points().size());
        for (; pt_kfs_n_ < MK.size(); pt_kfs_n_++)
            for (size_t i = 0; i < MK[pt_kfs_n_].obs.size(); i++) {
                const int pt = MK[pt_kfs_n_].obs[i].pt;
                if (pt >= (int)pt_kfs_.size()) pt_kfs_.resize(pt + 1);
                pt_kfs_[pt].push_back({(int)pt_kfs_n_, (int)i});
            }
        auto views_of = [&](int pt, std::vector<std::pair<int, int>> &out) {  // (map kf, obs index), host first when observed
            out.clear();
            if (pt >= (int)pt_kfs_.size()) return;
            for (const auto &e : pt_kfs_[pt]) {
                const auto &ob = MK[e.first].obs;
                if (e.second < (int)ob.size() && ob[e.second].pt == pt && !(o_.map.tl_mv_prior && ob[e.second].prior)) out.push_back(e);
            }
        };
        // slots: the map keyframes seeing the most window-observed map points (weighted by window observations)
        std::unordered_map<int, int> score;
        std::vector<std::pair<int, int>> vv;
        for (const auto &e : mviews) {
            views_of(e.first, vv);
            if ((int)vv.size() + 1 < o_.map.tl_mv_min) continue;
            const MapPoint &pq = map_.points()[e.first];
            const int h = pq.host;
            const bool h_ok = o_.map.tl_mv_prior ? !pq.host_prior : W.back().t - MK[h].t >= o_.map.min_age_s;
            if ((int)vv.size() + (h_ok ? 1 : 0) < o_.map.tl_mv_min) continue;
            if (h_ok) score[h] += (int)e.second.size();
            for (const auto &v : vv)  // without the prior rule: map keyframes younger than min_age_s are skipped
                if (v.first != h && (o_.map.tl_mv_prior || W.back().t - MK[v.first].t >= o_.map.min_age_s)) score[v.first] += (int)e.second.size();
        }
        std::vector<std::pair<int, int>> ks(score.begin(), score.end());
        std::sort(ks.begin(), ks.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
        std::unordered_map<int, int> slot;
        for (const auto &k : ks) {
            if ((int)map_host_.size() >= VIO_MAX_MAP_KF) break;
            slot[k.first] = N + (int)map_host_.size();
            map_host_.push_back(k.first);
        }
        std::vector<std::pair<int, int>> mp;
        for (const auto &e : mviews) mp.push_back({e.first, (int)e.second.size()});
        std::sort(mp.begin(), mp.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
        for (const auto &e : mp) {
            if ((int)host_.size() >= VIO_MAX_LANDMARKS) break;
            const MapPoint &q = map_.points()[e.first];
            // fixed views in slots: (slot, x, y); the original host first when slotted
            std::vector<std::array<float, 3>> fv;
            if (slot.count(q.host) && !(o_.map.tl_mv_prior && q.host_prior)) fv.push_back({(float)slot[q.host], q.hx, q.hy});
            views_of(e.first, vv);
            for (const auto &v : vv) {
                if (v.first == q.host || !slot.count(v.first)) continue;
                bool dup = false;  // one observation per keyframe
                for (const auto &f : fv) dup |= (int)f[0] == slot[v.first];
                if (!dup) fv.push_back({(float)slot[v.first], MK[v.first].obs[v.second].x, MK[v.first].obs[v.second].y});
            }
            if ((int)fv.size() < o_.map.tl_mv_min) continue;
            if ((int)fv.size() > o_.map.tl_mv_max) fv.resize(o_.map.tl_mv_max);
            if (o_.map.tl_rehost) {  // host in the oldest observing window keyframe (free pose): no fixed view is a hard constraint
                const auto &vs = mviews[e.first];
                const int hk = vs[0].k;
                const Pose &Th = W[hk].T_wc;
                double Xa[3];
                map_x(q.X, Xa);
                double d[3] = {Xa[0] - Th.p[0], Xa[1] - Th.p[1], Xa[2] - Th.p[2]}, cpt[3];
                g3::mtv(Th.R, d, cpt);
                if (!(cpt[2] > 0.05)) continue;
                host_.push_back((uint8_t)hk);
                px_.push_back(vs[0].x), py_.push_back(vs[0].y);
                rho_.push_back((float)(1.0 / cpt[2]));
                pid_.push_back(-(e.first + 1));
                const int nfix = std::min((int)fv.size(), VIO_MAX_OBS_PER_POINT - 1);
                for (int i = 0; i < nfix; i++) okf_.push_back((uint8_t)fv[i][0]), ou_.push_back(fv[i][1]), ov_.push_back(fv[i][2]);
                const int room = VIO_MAX_OBS_PER_POINT - nfix;
                const size_t m0 = std::max<size_t>(1, (int)vs.size() - 1 > room ? vs.size() - room : 1);
                for (size_t m = m0; m < vs.size(); m++) okf_.push_back((uint8_t)vs[m].k), ou_.push_back(vs[m].x), ov_.push_back(vs[m].y);
                begin_.push_back((int32_t)okf_.size());
                n_mv_pts_++, n_mv_obs_ += nfix;
                continue;
            }
            const int hs = (int)fv[0][0];
            const Pose Th = map_kf(map_host_[hs - N]);
            double Xa[3];
            map_x(q.X, Xa);
            double d[3] = {Xa[0] - Th.p[0], Xa[1] - Th.p[1], Xa[2] - Th.p[2]}, cpt[3];
            g3::mtv(Th.R, d, cpt);
            if (!(cpt[2] > 0.05)) continue;
            host_.push_back((uint8_t)hs);
            px_.push_back(fv[0][1]), py_.push_back(fv[0][2]);
            rho_.push_back((float)(1.0 / cpt[2]));
            pid_.push_back(-(e.first + 1));
            const int nfix = (int)fv.size() - 1;
            if (std::getenv("E8_TL_DBG")) {  // map self-consistency: the stored point in its fixed views
                for (const auto &f : fv) {
                    const Pose &Tk = MK[map_host_[(int)f[0] - N]].T_wc;
                    float x, y;
                    const double e = project_norm(Tk, q.X, &x, &y) ? o_.kf.focal * std::hypot(x - f[1], y - f[2]) : 1e3;
                    std::fprintf(stderr, "mvres %.2f %.1f %d\n", e, W.back().t - MK[map_host_[(int)f[0] - N]].t, (int)(&f - &fv[0]));
                }
            }
            for (int i = 1; i <= nfix; i++) okf_.push_back((uint8_t)fv[i][0]), ou_.push_back(fv[i][1]), ov_.push_back(fv[i][2]);
            const auto &vs = mviews[e.first];
            const int room = VIO_MAX_OBS_PER_POINT - nfix;
            for (size_t m = (int)vs.size() > room ? vs.size() - room : 0; m < vs.size(); m++)
                okf_.push_back((uint8_t)vs[m].k), ou_.push_back(vs[m].x), ov_.push_back(vs[m].y);
            begin_.push_back((int32_t)okf_.size());
            n_mv_pts_++, n_mv_obs_ += nfix;
        }
        nmap_ = (int)map_host_.size();
        if (std::getenv("E8_TL_DBG") && nmap_ > 0) {
            std::string l = "mvkf " + std::to_string(W.back().t);
            int npts = 0;
            for (int q : pid_) npts += q < 0;
            l += " pts " + std::to_string(npts) + " kf";
            for (int k : map_host_) l += " " + std::to_string(MK[k].t);
            std::fprintf(stderr, "%s\n", l.c_str());
        }
    } else if (use_map && !mviews.empty()) {
        std::unordered_map<int, int> per_host;
        for (const auto &e : mviews) per_host[map_.points()[e.first].host] += (int)e.second.size();
        std::vector<std::pair<int, int>> hosts(per_host.begin(), per_host.end());
        std::sort(hosts.begin(), hosts.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
        std::unordered_map<int, int> slot;
        for (const auto &h : hosts) {
            if ((int)map_host_.size() >= VIO_MAX_MAP_KF) break;
            slot[h.first] = N + (int)map_host_.size();
            map_host_.push_back(h.first);
        }
        std::vector<std::pair<int, int>> mp;  // (map point, observations)
        for (const auto &e : mviews)
            if (slot.count(map_.points()[e.first].host)) mp.push_back({e.first, (int)e.second.size()});
        std::sort(mp.begin(), mp.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first < b.first; });
        for (const auto &e : mp) {
            if ((int)host_.size() >= VIO_MAX_LANDMARKS) break;
            const MapPoint &q = map_.points()[e.first];
            const Pose Th = map_kf(q.host);
            double Xa[3];
            map_x(q.X, Xa);
            double d[3] = {Xa[0] - Th.p[0], Xa[1] - Th.p[1], Xa[2] - Th.p[2]}, cpt[3];
            g3::mtv(Th.R, d, cpt);
            if (!(cpt[2] > 0.05)) continue;
            host_.push_back((uint8_t)slot[q.host]);
            px_.push_back(q.hx), py_.push_back(q.hy);
            rho_.push_back((float)(1.0 / cpt[2]));
            pid_.push_back(-(e.first + 1));  // map point marker
            const auto &vs = mviews[e.first];  // at most VIO_MAX_OBS_PER_POINT targets: the newest
            for (size_t m = vs.size() > VIO_MAX_OBS_PER_POINT ? vs.size() - VIO_MAX_OBS_PER_POINT : 0; m < vs.size(); m++)
                okf_.push_back((uint8_t)vs[m].k), ou_.push_back(vs[m].x), ov_.push_back(vs[m].y);
            begin_.push_back((int32_t)okf_.size());
        }
        nmap_ = (int)map_host_.size();
    }
    kf_fixed_.assign(N + nmap_, 0);
    for (int j = 0; j < nmap_; j++) {
        kf_fixed_[N + j] = 1;
        const Pose T = map_kf(map_host_[j]);
        double t[3];
        for (int i = 0; i < 9; i++) bs_.R[N + j][i] = (float)T.R[3 * (i % 3) + i / 3];
        g3::mtv(T.R, T.p, t);
        for (int i = 0; i < 3; i++) bs_.t[N + j][i] = (float)(-t[i]), bs_.v[N + j][i] = 0, bs_.ba[N + j][i] = 0, bs_.bg[N + j][i] = 0;
    }
    for (int k = 0; k < N; k++) {
        const Pose &T = W[k].T_wc;
        double t[3];
        for (int i = 0; i < 9; i++) bs_.R[k][i] = (float)T.R[3 * (i % 3) + i / 3];  // R_cw = R_wc^T
        g3::mtv(T.R, T.p, t);
        for (int i = 0; i < 3; i++) bs_.t[k][i] = (float)(-t[i]);
        for (int i = 0; i < 3; i++) bs_.v[k][i] = (float)ks_[k].v[i], bs_.ba[k][i] = ks_[k].ba[i], bs_.bg[k][i] = ks_[k].bg[i];
    }
    static float no_points = 0.0f;  // the solver wants a non-null array also without points
    bs_.inv_depth = rho_.empty() ? &no_points : rho_.data();
}

namespace {
void fill_problem(BaProblem *P, int N, const std::vector<uint8_t> &host, const std::vector<float> &px, const std::vector<float> &py,
                  const std::vector<int32_t> &begin, const std::vector<uint8_t> &okf, const std::vector<float> &ou,
                  const std::vector<float> &ov, const std::vector<ImuFactor> &imu, double g, const float *Rbc, const float *pbc,
                  float focal, const BaPrior *prior)
{
    std::memset(P, 0, sizeof *P);
    P->num_kf = N;
    P->num_points = (int)host.size();
    P->num_obs = (int)okf.size();
    P->point_host = host.data();
    P->point_x = px.data();
    P->point_y = py.data();
    P->point_obs_begin = begin.data();
    P->obs_kf = okf.data();
    P->obs_u = ou.data();
    P->obs_v = ov.data();
    P->num_imu = (int)imu.size();
    P->imu = imu.data();
    P->gravity[0] = 0, P->gravity[1] = 0, P->gravity[2] = (float)g;
    std::memcpy(P->R_bc, Rbc, sizeof(float) * 9);
    std::memcpy(P->p_bc, pbc, sizeof(float) * 3);
    P->vision_weight = focal / 1.5f;
    P->imu_shared_bias = 1;
    P->prior = prior;
}
}  // namespace

// debug lines per keyframe solve: E8_DEBUG=<s> for the first s after each initialization,
// E8_DEBUG_AT=<t0>,<t1> for an absolute time range
bool Estimator::debug_at(double t) const
{
    if (const char *e = std::getenv("E8_DEBUG"))
        if (t - t_init_ < std::atof(e)) return true;
    if (const char *e = std::getenv("E8_DEBUG_AT")) {
        double a = 0, b = 0;
        if (std::sscanf(e, "%lf,%lf", &a, &b) == 2 && t >= a && t <= b) return true;
    }
    return false;
}

Pose Estimator::map_kf(int k) const
{
    const Pose &T = map_.keyframes()[k].T_wc;
    if (!(o_.map.tl_align && have_md_)) return T;
    const double c = std::cos(md_yaw_), sn = std::sin(md_yaw_), Rz[9] = {c, -sn, 0, sn, c, 0, 0, 0, 1};
    Pose A;
    g3::mm(Rz, T.R, A.R);
    g3::mv(Rz, T.p, A.p);
    for (int a = 0; a < 3; a++) A.p[a] += md_t_[a];
    return A;
}

void Estimator::map_x(const float *X, double *Y) const
{
    if (!(o_.map.tl_align && have_md_)) {
        for (int a = 0; a < 3; a++) Y[a] = X[a];
        return;
    }
    const double c = std::cos(md_yaw_), sn = std::sin(md_yaw_);
    Y[0] = c * X[0] - sn * X[1] + md_t_[0];
    Y[1] = sn * X[0] + c * X[1] + md_t_[1];
    Y[2] = X[2] + md_t_[2];
}

Pose Estimator::kf_pose(int k) const
{
    const int N = (int)km_.window().size();
    return k < N ? km_.window()[k].T_wc : map_kf(map_host_[k - N]);
}

Pose Estimator::host_pose(int q) const
{
    const int h = host_[q];
    const int N = (int)km_.window().size();
    return h < N ? km_.window()[h].T_wc : map_kf(map_host_[h - N]);
}

void Estimator::make_feat(const FrameObs &fo)
{
    if (!o_.map.enable) return;
    const long idx = km_.window().back().index;
    std::vector<KfFeat> &F = feat_[idx];
    F.clear();
    std::vector<cv::KeyPoint> kp;
    for (size_t i = 0; i < fo.obs.size(); i++) {
        const auto &o = fo.obs[i];
        KfFeat f;
        f.id = o.id, f.u = o.u, f.v = o.v, f.x = o.x, f.y = o.y;
        F.push_back(f);
        float ang = 0.0f;  // upright unless oriented (intensity centroid over a radius-15 disc, as ORB)
        if (o_.map.oriented && img_) {
            const int cu = (int)std::lround(o.u), cv0 = (int)std::lround(o.v), R = 15;
            if (cu >= R && cv0 >= R && cu < img_->cols - R && cv0 < img_->rows - R) {
                double m10 = 0, m01 = 0;
                for (int dy = -R; dy <= R; dy++) {
                    const uint8_t *row = img_->ptr<uint8_t>(cv0 + dy);
                    const int w = (int)std::sqrt((double)(R * R - dy * dy));
                    for (int dx = -w; dx <= w; dx++) m10 += dx * row[cu + dx], m01 += dy * row[cu + dx];
                }
                ang = (float)(std::atan2(m01, m10) * 180.0 / M_PI);
                if (ang < 0) ang += 360.0f;
            }
        }
        kp.emplace_back(cv::Point2f(o.u, o.v), 31.0f, ang, 0.0f, 0, (int)i);  // level 0
    }
    if (!img_ || kp.empty()) return;
    if (orb_.empty()) orb_ = cv::ORB::create(500);
    cv::Mat desc;
    orb_->compute(*img_, kp, desc);  // drops keypoints near the border
    for (int r = 0; r < desc.rows && r < (int)kp.size(); r++) {
        KfFeat &f = F[kp[r].class_id];
        std::memcpy(f.desc.data(), desc.ptr<uint8_t>(r), 32);
        f.has_desc = true;
    }
    if (std::getenv("E8_DESC_SELFTEST") && km_.window().size() >= 2) {  // same track, previous keyframe
        auto pt = feat_.find(km_.window()[km_.window().size() - 2].index);
        if (pt != feat_.end()) {
            std::unordered_map<int, const KfFeat *> prev;
            for (const auto &f : pt->second)
                if (f.has_desc) prev[f.id] = &f;
            long sum = 0, n = 0;
            for (const auto &f : F) {
                auto it = prev.find(f.id);
                if (!f.has_desc || it == prev.end()) continue;
                sum += vio_hamming256(f.desc.data(), it->second->desc.data()), n++;
            }
            char b[120];
            std::snprintf(b, sizeof b, "desc selftest: %ld tracks, mean Hamming %.1f\n", n, n ? double(sum) / n : 0.0);
            ev_.push_back(b);
        }
    }
    if ((o_.map.v2 || o_.map.xpts || o_.map.mode == 3) && img_) {  // ORB pyramid detections of this keyframe (matched against the map / extra points)
        if (orb2_.empty())
            orb2_ = (o_.map.xpts || o_.map.mode == 3) ? cv::ORB::create(o_.map.xp_features, o_.map.xp_scale, 8) : cv::ORB::create(o_.map.v2_features, o_.map.v2_scale, o_.map.v2_levels);
        std::vector<cv::KeyPoint> dk;
        cv::Mat dd;
        orb2_->detectAndCompute(*img_, cv::noArray(), dk, dd);
        const int n = (int)dk.size();
        std::vector<float> uu(n), vv(n), bx(n), by(n), bz(n);
        std::vector<unsigned char> okb(n);
        for (int i = 0; i < n; i++) uu[i] = dk[i].pt.x, vv[i] = dk[i].pt.y;
        if (n) vio_cam_unproject_n(&cam_, n, uu.data(), vv.data(), bx.data(), by.data(), bz.data(), okb.data());
        std::vector<KfFeat> &O = orbfeat_[idx];
        O.clear();
        for (int i = 0; i < n && i < dd.rows; i++) {
            if (!okb[i] || !(bz[i] > 0)) continue;
            static const int max_oct = std::getenv("E8_XP_MAXOCT") ? std::atoi(std::getenv("E8_XP_MAXOCT")) : 99;
            if (dk[i].octave > max_oct) continue;
            KfFeat f;
            f.id = -(int)O.size() - 1;  // -(vector index + 1)
            f.u = uu[i], f.v = vv[i], f.x = bx[i] / bz[i], f.y = by[i] / bz[i];
            f.octave = dk[i].octave;
            std::memcpy(f.desc.data(), dd.ptr<uint8_t>(i), 32);
            f.has_desc = true;
            O.push_back(f);
        }
    }
    // features of keyframes no longer in the window are not needed
    auto in_window = [&](long ix) {
        for (const auto &k : km_.window())
            if (k.index == ix) return true;
        return false;
    };
    for (auto it = feat_.begin(); it != feat_.end();) it = in_window(it->first) ? std::next(it) : feat_.erase(it);
    for (auto it = orbfeat_.begin(); it != orbfeat_.end();) it = in_window(it->first) ? std::next(it) : orbfeat_.erase(it);
    for (auto it = xlinks_.begin(); it != xlinks_.end();) it = in_window(it->first) ? std::next(it) : xlinks_.erase(it);
    for (auto it = mobs_.begin(); it != mobs_.end();) it = in_window(it->first) ? std::next(it) : mobs_.erase(it);
}

void Estimator::map_step(EstFrameOut *out)
{
    (void)out;
    if (!o_.map.enable) return;
    const auto &W = km_.window();
    // associations of tracks that left the window are no longer needed
    {
        std::unordered_map<int, char> live;
        for (const auto &k : W)
            for (const auto &o : k.obs) live[o.id] = 1;
        for (auto it = assoc_.begin(); it != assoc_.end();) it = live.count(it->first) ? std::next(it) : assoc_.erase(it);
    }
    if (o_.map.mode == 3) {  // replacement structure: local map tracking into this keyframe
        auto ot = orbfeat_.find(W.back().index);
        if (ot == orbfeat_.end() || map_.points().empty()) return;
        const auto &D = ot->second;
        std::vector<char> ok(D.size(), 1);
        const float tr = o_.map.xp_track_px / o_.kf.focal;
        for (size_t i = 0; i < D.size(); i++)  // detections next to a KLT feature belong to its track
            for (const auto &ob : W.back().obs)
                if (std::abs(ob.x - D[i].x) < tr && std::abs(ob.y - D[i].y) < tr) {
                    ok[i] = 0;
                    break;
                }
        std::vector<std::pair<int, int>> m;
        Pose Tm = W.back().T_wc;  // the VIO pose in the map frame (through the alignment)
        if (o_.map.tl_align && have_md_) {
            const double c = std::cos(md_yaw_), sn = std::sin(md_yaw_), RzT[9] = {c, sn, 0, -sn, c, 0, 0, 0, 1};
            const double d[3] = {W.back().T_wc.p[0] - md_t_[0], W.back().T_wc.p[1] - md_t_[1], W.back().T_wc.p[2] - md_t_[2]};
            g3::mm(RzT, W.back().T_wc.R, Tm.R);
            g3::mv(RzT, d, Tm.p);
        }
        int n = map_.track_local(Tm, W.back().t, D, ok, km_.landmarks(), o_.map, o_.kf.focal, &m);
        const int n0 = n;
        Pose Tp;
        if (n > 0 && o_.map.tl_pnp_px > 0)
            n = map_.pnp_filter(Tm, (unsigned)(W.back().index * 2654435761u), D, cam_, o_.map, o_.map.tl_pnp_px, o_.map.tl_max_dp, o_.map.tl_max_drot, mem_, &m, &Tp);
        if (n > 0 && o_.map.tl_align && o_.map.tl_pnp_px > 0) {  // window <- map from the accepted PnP pose: T_vio = Dm T_pnp
            const Pose &T = W.back().T_wc;
            double Rd[9];
            g3::mmt(T.R, Tp.R, Rd);
            const double yaw = std::atan2(Rd[3], Rd[0]);
            const double c = std::cos(yaw), sn = std::sin(yaw);
            const double t[3] = {T.p[0] - (c * Tp.p[0] - sn * Tp.p[1]), T.p[1] - (sn * Tp.p[0] + c * Tp.p[1]), T.p[2] - Tp.p[2]};
            const double g = have_md_ ? o_.map.tl_align_gain : 1.0;
            md_yaw_ += g * std::remainder(yaw - md_yaw_, 2 * M_PI);
            for (int a = 0; a < 3; a++) md_t_[a] += g * (t[a] - md_t_[a]);
            have_md_ = true;
            n_md_++;
        }
        n_tl_cand_ += n0;
        auto &mo = mobs_[W.back().index];
        auto &xl = xlinks_[W.back().index];
        for (const auto &e : m) {
            mo.push_back({e.second, D[e.first].x, D[e.first].y}), xl.push_back(e);
            const MapPoint &p = map_.points()[e.second];
            char c[200];  // tools/covis_check.py, tag 7
            std::snprintf(c, sizeof c, "covis assoc %.6f %.6f %.6f %.6f %.6f %.6f 7\n", map_.keyframes()[p.host].t, p.hx, p.hy, W.back().t, D[e.first].x, D[e.first].y);
            ev_.push_back(c);
        }
        n_tl_ += n, n_tl_kf_ += n > 0, n_assoc_try_++;
        char b[160];
        std::snprintf(b, sizeof b, "estimator: map track at %.6f: %d observations (%d matches)\n", W.back().t, n, n0);
        ev_.push_back(b);
        return;
    }
    auto ft = o_.map.v2 ? orbfeat_.find(W.back().index) : feat_.find(W.back().index);
    if (ft == (o_.map.v2 ? orbfeat_.end() : feat_.end()) || map_.points().empty()) return;
    std::vector<KfFeat> comb;  // extra points: KLT features and ORB detections (ids -(i+1)) of this keyframe
    const std::vector<KfFeat> *FV = &ft->second;
    if (o_.map.xpts) {
        comb = ft->second;
        auto ot = orbfeat_.find(W.back().index);
        if (ot != orbfeat_.end()) comb.insert(comb.end(), ot->second.begin(), ot->second.end());
        FV = &comb;
    }
    std::vector<std::pair<int, int>> links;
    AssocStats st;
    static const bool log_cand = std::getenv("E8_MAP_LOGCAND") != nullptr;
    Keyframe cur = W.back();
    if (o_.map.mode == 2) {  // the map is in the corrected frame (continuous covis BA: the refined frame of the last map keyframe)
        Pose C = corr_pose();
        if (o_.map.cba_cont && !map_.keyframes().empty()) C = compose(map_.keyframes().back().T_wc, inverse(map_.keyframes().back().T_raw));
        cur.T_wc = compose(C, cur.T_wc);
    }
    map_.associate(cur, *FV, cam_, o_.map, km_.landmarks(), assoc_, mem_, &links, &st, log_cand ? &ev_ : nullptr);
    bool lf_used = false;
    if (links.empty() && o_.map.mode == 1 && o_.map.lf && (n_lf_call_++ % o_.map.lf_every) == 0) {  // pose-free loop search
        AssocStats s2;
        std::vector<std::pair<int, int>> l2;
        map_.associate_free(cur, *FV, cam_, o_.map, km_.landmarks(), mem_, &l2, &s2);
        n_lf_try_++, sum_lf_ms_ += s2.ms, max_lf_ms_ = std::max(max_lf_ms_, s2.ms);
        lf_rej_[std::min(3, std::max(0, s2.reject))]++;
        static const bool lfdbg = std::getenv("E8_LF_DBG") != nullptr;
        if (lfdbg)
            std::fprintf(stderr, "lfdbg %.3f cand %d votes %d kf %d kft %.3f matches %d inl %d rej %d ms %.2f vote %.2f match %.2f\n", W.back().t, s2.candidates, s2.votes,
                         s2.vote_kf, s2.vote_kf >= 0 ? map_.keyframes()[s2.vote_kf].t : 0.0, s2.matches, s2.inliers, s2.reject, s2.ms, s2.ms_vote, s2.ms_match);
        if (s2.reject >= 2 || !l2.empty()) {
            char b[240];
            std::snprintf(b, sizeof b, "estimator: map free at %.6f: votes %d kf %d (t %.6f) matches %d inliers %d dp %.3f drot %.2f reject %d (%.2f ms)\n", W.back().t,
                          s2.votes, s2.vote_kf, s2.vote_kf >= 0 ? map_.keyframes()[s2.vote_kf].t : 0.0, s2.matches, s2.inliers, s2.dp, s2.drot_deg, s2.reject, s2.ms);
            ev_.push_back(b);
        }
        if (!l2.empty()) links = l2, st = s2, n_lf_ok_++, lf_used = true;
    }
    if (st.candidates == 0) return;
    n_assoc_try_++;
    rej_[st.reject]++;
    if (st.reject >= 2) {
        char b[220];
        std::snprintf(b, sizeof b, "estimator: map reject at %.6f: matches %d ransac %d inliers %d reason %d rms %.2f sigma %.3f m %.2f deg dp %.3f drot %.2f\n",
                      W.back().t, st.matches, st.ransac_inliers, st.inliers, st.reject == 2 ? st.pnp_reason : 9, st.pnp_rms, st.sigma_pos, st.sigma_rot,
                      st.dp, st.drot_deg);
        ev_.push_back(b);
    }
    if (links.empty() && o_.map.mode == 2 && o_.map.prox && o_.map.prox_follow_s > 0 && have_corr_ && W.back().t - cba_ok_t_ < o_.map.prox_follow_s) {
        // (D) stage 2 continued: the corrected pose predicts the map well enough for proximity links alone
        const int np = map_.proximity(cur.T_wc, W.back().t, *FV, cam_, o_.map, km_.landmarks(), assoc_, &links);
        n_follow_ += np;
        for (const auto &l : links) {
            assoc_[l.first] = l.second;
            map_.points()[l.second].n_assoc++;
            n_assoc_links_++;
            const MapPoint &p = map_.points()[l.second];
            for (const auto &x : *FV)
                if (x.id == l.first) {
                    char b[200];
                    std::snprintf(b, sizeof b, "covis assoc %.6f %.6f %.6f %.6f %.6f %.6f 2\n", map_.keyframes()[p.host].t, p.hx, p.hy, W.back().t, x.x, x.y);
                    ev_.push_back(b);
                }
        }
        if (np > 0) {
            char b[120];
            std::snprintf(b, sizeof b, "estimator: map follow at %.6f: %d proximity links\n", W.back().t, np);
            ev_.push_back(b);
        }
        return;
    }
    if (links.empty()) return;
    n_assoc_ok_++;
    const size_t n_pnp_links = links.size();
    if (o_.map.mode >= 1) {
        const bool agree = corr_update(W.back().t, st, o_.map.mode == 1 && !o_.map.pg);
        if (o_.map.mode == 1 && o_.map.pg && agree) pg_loop(st, links, lf_used ? 1 : 0);
        if (o_.map.mode == 2 && !agree) return;  // links only after two agreeing accepted PnP poses
        if (o_.map.mode == 2 && o_.map.prox) {  // (D) stage 2: proximity association under the PnP pose
            Pose Tp;
            std::memcpy(Tp.R, st.R_wc, sizeof Tp.R);
            std::memcpy(Tp.p, st.p_wc, sizeof Tp.p);
            const size_t n0 = links.size();
            const int np = map_.proximity(Tp, W.back().t, *FV, cam_, o_.map, km_.landmarks(), assoc_, &links);
            n_prox_ += np;
            char b[160];
            std::snprintf(b, sizeof b, "estimator: map proximity at %.6f: %zu pnp links + %d proximity\n", W.back().t, n0, np);
            ev_.push_back(b);
        }
    }
    for (size_t li = 0; li < links.size(); li++) {
        const auto &l = links[li];
        if (o_.map.mode == 1) {
        } else if (o_.map.v2 && o_.map.mode == 0) {  // an observation of the map point in this keyframe only
            for (const auto &x : *FV)
                if (x.id == l.first) mobs_[W.back().index].push_back({l.second, x.x, x.y});
        } else if (l.first < 0) {  // ORB detection: becomes an observation when the keyframe enters the map
            xlinks_[W.back().index].push_back({-l.first - 1, l.second});
        } else {
            assoc_[l.first] = l.second;
        }
        n_assoc_links_++;
        MapPoint &p = map_.points()[l.second];
        p.n_assoc++;
        const KfFeat *f = nullptr;
        for (const auto &x : *FV)
            if (x.id == l.first) f = &x;
        if (!f) continue;
        char b[200];  // tools/covis_check.py format (normalized coordinates)
        std::snprintf(b, sizeof b, "covis assoc %.6f %.6f %.6f %.6f %.6f %.6f %d\n", map_.keyframes()[p.host].t, p.hx, p.hy, W.back().t, f->x, f->y,
                      li >= n_pnp_links ? 1 : 0);  // last field: 1 proximity link
        ev_.push_back(b);
    }
    char b[200];
    std::snprintf(b, sizeof b, "estimator: map assoc at %.6f: candidates %d matches %d inliers %d dp %.3f m drot %.2f deg, %zu links\n",
                  W.back().t, st.candidates, st.matches, st.inliers, st.dp, st.drot_deg, links.size());
    ev_.push_back(b);
}

namespace {
double yaw_of(const double *R) { return std::atan2(R[3], R[0]); }
}  // namespace

void Estimator::pg_add_node()
{
    if (pg_.size() + 1 != (int)map_.keyframes().size()) {  // keep nodes and map keyframes 1:1
        n_pg_skip_++;
        return;
    }
    const Pose B = compose(map_.keyframes().back().T_raw, Tcb_);
    const double d2r = M_PI / 180.0;
    pg_.add_node(yaw_of(B.R), B.p, o_.map.pg_nseq, o_.map.pg_sp_per_m, o_.map.pg_sp_min, o_.map.pg_sth_per_m_deg * d2r, o_.map.pg_sth_min_deg * d2r);
}

void Estimator::pg_loop(const AssocStats &st, const std::vector<std::pair<int, int>> &links, int src)
{
    const int L = pg_.size() - 1;
    if (L < 1) return;
    // the old node: the map keyframe hosting most of the linked points
    std::unordered_map<int, int> cnt;
    for (const auto &l : links) cnt[map_.points()[l.second].host]++;
    int m = -1, best = 0;
    for (const auto &c : cnt)
        if (c.second > best || (c.second == best && c.first < m)) m = c.first, best = c.second;
    if (m < 0 || m > L || L - m < o_.map.pg_min_gap) return;
    // newest node in the map frame: PnP pose of the newest window keyframe, carried back with the raw relative motion
    Pose P;
    std::memcpy(P.R, st.R_wc, sizeof P.R);
    std::memcpy(P.p, st.p_wc, sizeof P.p);
    const Pose Bp = compose(P, Tcb_), Bn = compose(km_.window().back().T_wc, Tcb_), BL = compose(map_.keyframes()[L].T_raw, Tcb_);
    const Pose BLm = compose(compose(Bp, inverse(Bn)), BL);
    const double thm = pg_.th_raw(m), *pm = pg_.p_raw(m), c = std::cos(thm), s = std::sin(thm);
    const double d[3] = {BLm.p[0] - pm[0], BLm.p[1] - pm[1], BLm.p[2] - pm[2]};
    const double dp[3] = {c * d[0] + s * d[1], -s * d[0] + c * d[1], d[2]};
    const double dth = std::remainder(yaw_of(BLm.R) - thm, 2 * M_PI);
    if (o_.map.pg_gate_yaw_deg > 0) {  // yaw consistency with the graph (VIO yaw drift is small; wrong loops are mostly yaw errors)
        const double inno = std::remainder(dth - (pg_.th(L) - pg_.th(m)), 2 * M_PI) * 180.0 / M_PI;
        if (std::abs(inno) > o_.map.pg_gate_yaw_deg) {
            n_pg_gate_++;
            char b[160];
            std::snprintf(b, sizeof b, "estimator: pose graph loop %d-%d dropped: yaw innovation %.2f deg\n", m, L, inno);
            ev_.push_back(b);
            return;
        }
    }
    pg_.add_loop(m, L, dp, dth, o_.map.pg_loop_sp, o_.map.pg_loop_sth_deg * M_PI / 180.0);
    {  // loop edge record (tools: GT check of the measured relative pose)
        char b[200];
        std::snprintf(b, sizeof b, "pgloop %.6f %.6f %.4f %.4f %.4f %.5f %d %d %d\n", map_.keyframes()[m].t, map_.keyframes()[L].t, dp[0], dp[1], dp[2], dth, src, best,
                      st.inliers);
        ev_.push_back(b);
    }
    n_pg_loop_++;
    PgStats ps;
    if (!pg_.optimize(10, o_.map.pg_huber, &ps)) return;
    n_pg_opt_++, sum_pg_ms_ += ps.ms, max_pg_ms_ = std::max(max_pg_ms_, ps.ms);
    // output correction = the newest node's (raw body -> corrected body)
    Corr cr;
    cr.yaw = std::remainder(pg_.th(L) - pg_.th_raw(L), 2 * M_PI);
    const double cy = std::cos(cr.yaw), sy = std::sin(cr.yaw), *pr = pg_.p_raw(L), *pc = pg_.p(L);
    cr.t[0] = pc[0] - (cy * pr[0] - sy * pr[1]);
    cr.t[1] = pc[1] - (sy * pr[0] + cy * pr[1]);
    cr.t[2] = pc[2] - pr[2];
    corr_target_ = cr;
    if (!have_corr_) corr_ = Corr();
    have_corr_ = true;
    n_corr_set_++;
    char b[260];
    std::snprintf(b, sizeof b, "estimator: pose graph at %.6f: loop %d-%d (%d links), nodes %d loops %d down %d, cost %.4g -> %.4g, gn %d cg %d, %.2f ms, corr yaw %.3f deg t %.3f %.3f %.3f\n",
                  km_.window().back().t, m, L, best, ps.nodes, ps.loops, ps.down, ps.cost0, ps.cost1, ps.gn_iters, ps.cg_iters, ps.ms, cr.yaw * 180.0 / M_PI,
                  cr.t[0], cr.t[1], cr.t[2]);
    ev_.push_back(b);
}

Pose Estimator::corr_pose() const
{
    Pose C;
    g3::rot_z(corr_target_.yaw, C.R);
    for (int a = 0; a < 3; a++) C.p[a] = corr_target_.t[a];
    return C;
}

void Estimator::covis_step(double t)
{
    CovisStats cs;
    const bool ran = map_.covis_ba(o_.map, o_.kf.focal, &cs);
    n_cbc_++, sum_cbc_ms_ += cs.ms, max_cbc_ms_ = std::max(max_cbc_ms_, cs.ms), n_cbc_wb_ += cs.wb;
    if (cs.reject == 1 && (cs.links < o_.map.cba_min_links || cs.fixed < o_.map.cba_min_fixed)) return;  // nothing to tie to
    n_cba_++;
    char b[420];
    if (!ran) {
        std::snprintf(b, sizeof b, "estimator: covis ba rejected (%d) at %.6f: free %d fixed %d points %d obs %d links %d (%d points) inliers %d cost %.4g -> %.4g sigma %.3f deg %.3f m\n",
                      cs.reject, t, cs.free, cs.fixed, cs.points, cs.obs, cs.links, cs.link_pts, cs.link_inliers, cs.cost0, cs.cost1, cs.sig_yaw_deg, cs.sig_pos);
        ev_.push_back(b);
        return;
    }
    MapKf k = map_.keyframes().back();
    k.T_wc = cs.T_new;
    double Rd[9];
    g3::mmt(k.T_wc.R, k.T_raw.R, Rd);
    Corr c;
    c.yaw = std::atan2(Rd[3], Rd[0]);
    const double cy = std::cos(c.yaw), sy = std::sin(c.yaw);
    c.t[0] = k.T_wc.p[0] - (cy * k.T_raw.p[0] - sy * k.T_raw.p[1]);
    c.t[1] = k.T_wc.p[1] - (sy * k.T_raw.p[0] + cy * k.T_raw.p[1]);
    c.t[2] = k.T_wc.p[2] - k.T_raw.p[2];
    const double dyaw = std::remainder(c.yaw - corr_target_.yaw, 2 * M_PI) * 180.0 / M_PI;
    const double dt[3] = {c.t[0] - corr_target_.t[0], c.t[1] - corr_target_.t[1], c.t[2] - corr_target_.t[2]};
    const bool in_bound = std::abs(dyaw) < o_.map.cba_max_dc_deg && g3::norm(dt) < o_.map.cba_max_dc_m;
    std::snprintf(b, sizeof b, "estimator: covis ba at %.6f: free %d fixed %d points %d obs %d links %d (%d points) inliers %d cost %.4g -> %.4g iters %d sigma %.3f deg %.3f m, target yaw %.3f deg t %.3f %.3f %.3f%s\n",
                  t, cs.free, cs.fixed, cs.points, cs.obs, cs.links, cs.link_pts, cs.link_inliers, cs.cost0, cs.cost1, cs.iters, cs.sig_yaw_deg, cs.sig_pos,
                  c.yaw * 180.0 / M_PI, c.t[0], c.t[1], c.t[2], in_bound ? "" : " (change out of bound, kept)");
    ev_.push_back(b);
    if (!in_bound) {
        n_cba_bound_++;
        return;
    }
    n_cba_ok_++;
    cba_ok_t_ = t;
    corr_target_ = c;
    if (!have_corr_) corr_ = Corr();
    have_corr_ = true;
    n_corr_set_++;
}

bool Estimator::corr_update(double t, const AssocStats &st, bool set_target)
{
    // world transform taking the raw (VIO) camera pose of the newest keyframe onto the PnP pose
    const Pose &T = km_.window().back().T_wc;
    double Rd[9];
    g3::mmt(st.R_wc, T.R, Rd);  // R_pnp R_raw^T
    Corr c;
    c.yaw = std::atan2(Rd[3], Rd[0]);
    const double cy = std::cos(c.yaw), sy = std::sin(c.yaw);
    c.t[0] = st.p_wc[0] - (cy * T.p[0] - sy * T.p[1]);
    c.t[1] = st.p_wc[1] - (sy * T.p[0] + cy * T.p[1]);
    c.t[2] = st.p_wc[2] - T.p[2];
    const double dyaw = std::remainder(c.yaw - corr_last_.yaw, 2 * M_PI) * 180.0 / M_PI;
    const double dt[3] = {c.t[0] - corr_last_.t[0], c.t[1] - corr_last_.t[1], c.t[2] - corr_last_.t[2]};
    const bool agree = t - corr_last_t_ < o_.map.agree_s && std::abs(dyaw) < o_.map.agree_drot_deg && g3::norm(dt) < o_.map.agree_dp;
    char b[220];
    if (agree && !set_target) {
        std::snprintf(b, sizeof b, "estimator: map links at %.6f (two accepts agree: yaw %.3f deg t %.3f %.3f %.3f)\n", t, c.yaw * 180.0 / M_PI, c.t[0], c.t[1], c.t[2]);
    } else if (agree) {  // two independent accepted PnP poses say the same: the target is their mean
        corr_target_.yaw = corr_last_.yaw + 0.5 * std::remainder(c.yaw - corr_last_.yaw, 2 * M_PI);
        for (int a = 0; a < 3; a++) corr_target_.t[a] = 0.5 * (c.t[a] + corr_last_.t[a]);
        if (!have_corr_) corr_ = Corr();  // start from the identity (the raw output) and walk to the target
        have_corr_ = true;
        n_corr_set_++;
        std::snprintf(b, sizeof b, "estimator: map correction at %.6f: yaw %.3f deg t %.3f %.3f %.3f\n", t, corr_target_.yaw * 180.0 / M_PI,
                      corr_target_.t[0], corr_target_.t[1], corr_target_.t[2]);
    } else {
        if (t - corr_last_t_ < o_.map.agree_s) n_corr_disagree_++;
        std::snprintf(b, sizeof b, "estimator: map correction pending at %.6f: yaw %.3f deg t %.3f %.3f %.3f (dyaw %.2f dt %.3f)\n", t,
                      c.yaw * 180.0 / M_PI, c.t[0], c.t[1], c.t[2], dyaw, g3::norm(dt));
    }
    ev_.push_back(b);
    corr_last_ = c;
    corr_last_t_ = t;
    return agree;
}

void Estimator::absorb_jump(const Pose &Tpre, const Pose &Tpost)
{
    // 4-DoF world transform taking the solved pose back onto the pre-solve one, composed into the output correction
    double Rd[9];
    g3::mmt(Tpre.R, Tpost.R, Rd);
    Corr d;
    d.yaw = std::atan2(Rd[3], Rd[0]);
    const double cy = std::cos(d.yaw), sy = std::sin(d.yaw);
    d.t[0] = Tpre.p[0] - (cy * Tpost.p[0] - sy * Tpost.p[1]);
    d.t[1] = Tpre.p[1] - (sy * Tpost.p[0] + cy * Tpost.p[1]);
    d.t[2] = Tpre.p[2] - Tpost.p[2];
    if (!have_corr_) corr_ = Corr(), corr_target_ = Corr();
    have_corr_ = true;
    const double cc = std::cos(corr_.yaw), sc = std::sin(corr_.yaw);
    Corr c;
    c.yaw = std::remainder(corr_.yaw + d.yaw, 2 * M_PI);
    c.t[0] = cc * d.t[0] - sc * d.t[1] + corr_.t[0];
    c.t[1] = sc * d.t[0] + cc * d.t[1] + corr_.t[1];
    c.t[2] = d.t[2] + corr_.t[2];
    corr_ = c;
    n_absorb_++;
}

void Estimator::corr_apply(EstFrameOut *out)
{
    if (!out->have_pose) return;
    double ds = 0;  // distance travelled since the previous output (raw)
    if (have_raw_p_) {
        const double dp[3] = {out->p[0] - raw_p_[0], out->p[1] - raw_p_[1], out->p[2] - raw_p_[2]};
        ds = std::min(g3::norm(dp), 1.0);
    }
    std::memcpy(raw_p_, out->p, sizeof raw_p_);
    have_raw_p_ = true;
    if (!have_corr_) return;
    // walk toward the target at most step_m / step_deg per m travelled
    const double dyaw = std::remainder(corr_target_.yaw - corr_.yaw, 2 * M_PI);
    const bool sm = o_.map.mode == 3 && o_.map.tl_step_m > 0;
    const double my = (sm ? o_.map.tl_step_deg : o_.map.step_deg) * M_PI / 180.0 * ds;
    corr_.yaw += std::max(-my, std::min(my, dyaw));
    double d[3] = {corr_target_.t[0] - corr_.t[0], corr_target_.t[1] - corr_.t[1], corr_target_.t[2] - corr_.t[2]};
    const double n = g3::norm(d), mstep = (sm ? o_.map.tl_step_m : o_.map.step_m) * ds, k = n > mstep ? mstep / n : 1.0;
    for (int a = 0; a < 3; a++) corr_.t[a] += k * d[a];
    const double cy = std::cos(corr_.yaw), sy = std::sin(corr_.yaw);
    {  // q = qz(yaw) * q
        const double cw = std::cos(0.5 * corr_.yaw), sz = std::sin(0.5 * corr_.yaw);
        const double w = out->q_wb[0], x = out->q_wb[1], y = out->q_wb[2], z = out->q_wb[3];
        out->q_wb[0] = cw * w - sz * z;
        out->q_wb[1] = cw * x - sz * y;
        out->q_wb[2] = cw * y + sz * x;
        out->q_wb[3] = cw * z + sz * w;
    }
    const double p[3] = {out->p[0], out->p[1], out->p[2]}, v[3] = {out->v[0], out->v[1], out->v[2]};
    out->p[0] = cy * p[0] - sy * p[1] + corr_.t[0];
    out->p[1] = sy * p[0] + cy * p[1] + corr_.t[1];
    out->p[2] = p[2] + corr_.t[2];
    out->v[0] = cy * v[0] - sy * v[1];
    out->v[1] = sy * v[0] + cy * v[1];
}

std::string Estimator::map_summary() const
{
    if (const char *dir = std::getenv("E8_MAP_DUMP")) {  // map keyframe body poses (refined map frame, raw VIO) in TUM format
        auto quat = [](const double *R, double *q) {  // q = x y z w
            const double tr = R[0] + R[4] + R[8];
            if (tr > 0) {
                const double s = std::sqrt(tr + 1.0) * 2;
                q[3] = 0.25 * s, q[0] = (R[7] - R[5]) / s, q[1] = (R[2] - R[6]) / s, q[2] = (R[3] - R[1]) / s;
            } else if (R[0] > R[4] && R[0] > R[8]) {
                const double s = std::sqrt(1.0 + R[0] - R[4] - R[8]) * 2;
                q[3] = (R[7] - R[5]) / s, q[0] = 0.25 * s, q[1] = (R[1] + R[3]) / s, q[2] = (R[2] + R[6]) / s;
            } else if (R[4] > R[8]) {
                const double s = std::sqrt(1.0 + R[4] - R[0] - R[8]) * 2;
                q[3] = (R[2] - R[6]) / s, q[0] = (R[1] + R[3]) / s, q[1] = 0.25 * s, q[2] = (R[5] + R[7]) / s;
            } else {
                const double s = std::sqrt(1.0 + R[8] - R[0] - R[4]) * 2;
                q[3] = (R[3] - R[1]) / s, q[0] = (R[2] + R[6]) / s, q[1] = (R[5] + R[7]) / s, q[2] = 0.25 * s;
            }
        };
        if (o_.map.pg && pg_.size() == (int)map_.keyframes().size()) {  // pose graph nodes (final, non-causal)
            FILE *f = std::fopen((std::string(dir) + "/pg_traj.txt").c_str(), "w");
            for (int k = 0; f && k < pg_.size(); k++) {
                const MapKf &mk = map_.keyframes()[k];
                const Pose B = compose(mk.T_raw, Tcb_);
                double Rz[9], R[9], q[4];
                g3::rot_z(pg_.th(k) - pg_.th_raw(k), Rz);
                g3::mm(Rz, B.R, R);
                quat(R, q);
                std::fprintf(f, "%.9f %.6f %.6f %.6f %.9f %.9f %.9f %.9f\n", mk.t, pg_.p(k)[0], pg_.p(k)[1], pg_.p(k)[2], q[0], q[1], q[2], q[3]);
            }
            if (f) std::fclose(f);
        }
        for (int w = 0; w < 2; w++) {
            FILE *f = std::fopen((std::string(dir) + (w ? "/raw_traj.txt" : "/map_traj.txt")).c_str(), "w");
            if (!f) continue;
            for (const auto &k : map_.keyframes()) {
                const Pose B = compose(w ? k.T_raw : k.T_wc, Tcb_);
                double q[4];
                quat(B.R, q);
                std::fprintf(f, "%.9f %.6f %.6f %.6f %.9f %.9f %.9f %.9f\n", k.t, B.p[0], B.p[1], B.p[2], q[0], q[1], q[2], q[3]);
            }
            std::fclose(f);
        }
    }
    char b[1600];
    int n_mat = 0, n_sig = 0;
    for (const auto &p : map_.points()) {
        n_sig += p.sigma >= 0;
        n_mat += p.n_obs >= o_.map.mat_nobs && p.sigma >= 0 && p.sigma <= o_.map.mat_sig;
    }
    std::snprintf(b, sizeof b,
                  "map %s: %zu keyframes %zu points, association attempts %ld accepted %ld (rejected: few matches %ld, pnp %ld, drift bound %ld), "
                  "links %ld dropped %ld, solves with map %ld (mean %.1f map points), mode %d corrections %ld disagreeing %ld, covis ba %ld accepted %ld out of bound %ld, proximity links %ld follow %ld",
                  o_.map.enable ? "on" : "off", map_.keyframes().size(), map_.points().size(), n_assoc_try_, n_assoc_ok_, rej_[1], rej_[2], rej_[3],
                  n_assoc_links_, n_assoc_drop_, n_map_solves_, n_map_solves_ ? double(sum_map_pts_) / n_map_solves_ : 0.0, o_.map.mode, n_corr_set_, n_corr_disagree_, n_cba_, n_cba_ok_, n_cba_bound_, n_prox_, n_follow_);
    if (o_.map.lf) {
        size_t l = std::strlen(b);
        std::snprintf(b + l, sizeof b - l, ", pose-free search: %ld tries, %ld accepted (rejected: votes/matches %ld, pnp %ld, drift %ld), mean %.2f ms max %.2f ms",
                      n_lf_try_, n_lf_ok_, lf_rej_[1], lf_rej_[2], lf_rej_[3], n_lf_try_ ? sum_lf_ms_ / n_lf_try_ : 0.0, max_lf_ms_);
    }
    if (o_.map.pg) {
        size_t l = std::strlen(b);
        std::snprintf(b + l, sizeof b - l, ", pose graph: %d nodes, %ld loop edges, %ld solves (mean %.2f ms, max %.2f ms), %ld node skips, %ld yaw-gated", pg_.size(),
                      n_pg_loop_, n_pg_opt_, n_pg_opt_ ? sum_pg_ms_ / n_pg_opt_ : 0.0, max_pg_ms_, n_pg_skip_, n_pg_gate_);
    }
    if (o_.map.mode == 3) {
        size_t l = std::strlen(b);
        l += std::snprintf(b + l, sizeof b - l, ", local map tracking: %ld observations (of %ld matches) in %ld keyframes, %ld point write-backs", n_tl_, n_tl_cand_, n_tl_kf_, n_tl_wb_);
        if (o_.map.lba_n_local > 0)
            l += std::snprintf(b + l, sizeof b - l, ", map local BA: %ld runs, mean %.2f ms, local %.1f fixed %.1f, %ld observations dropped, %ld stale landmarks refreshed", n_lba_,
                               n_lba_ ? sum_lba_ms_ / n_lba_ : 0.0, n_lba_ ? double(sum_lba_loc_) / n_lba_ : 0.0, n_lba_ ? double(sum_lba_fix_) / n_lba_ : 0.0, sum_lba_drop_, n_lba_stale_);
        if (o_.map.rt_min_obs > 0) {
            long nm = 0;
            for (const auto &p : map_.points()) nm += p.mature;
            l += std::snprintf(b + l, sizeof b - l, ", re-triangulation: %ld solves, %ld mature points of %zu", n_rt_, nm, map_.points().size());
        }
        if (o_.map.tl_align) l += std::snprintf(b + l, sizeof b - l, ", alignment: %ld updates, last yaw %.2f deg t %.3f %.3f %.3f", n_md_, md_yaw_ * 180.0 / M_PI, md_t_[0], md_t_[1], md_t_[2]);
        if (o_.map.tl_mv_min > 0) l += std::snprintf(b + l, sizeof b - l, ", multi-view: %ld point solves with %ld fixed map observations", n_mv_pts_, n_mv_obs_);
        if (o_.map.tl_step_m > 0) l += std::snprintf(b + l, sizeof b - l, ", %ld output jumps absorbed", n_absorb_);
    }
    if (o_.map.xpts) {
        const size_t l = std::strlen(b);
        std::snprintf(b + l, sizeof b - l, ", extra points: created %ld projection obs %ld relinked %ld (mean %.2f ms per keyframe)", n_xp_new_, n_xp_proj_, n_xp_link_,
                      n_xp_ ? sum_xp_ms_ / n_xp_ : 0.0);
    }
    if (o_.map.cba_cont) {
        const size_t l = std::strlen(b);
        std::snprintf(b + l, sizeof b - l, ", continuous covis ba %ld (write-back %ld, mean %.2f ms, max %.2f ms), points refined %d mature %d", n_cbc_, n_cbc_wb_,
                      n_cbc_ ? sum_cbc_ms_ / n_cbc_ : 0.0, max_cbc_ms_, n_sig, n_mat);
    }
    return b;
}

bool Estimator::solve(EstFrameOut *out, bool init_ba)
{
    const auto t0 = std::chrono::steady_clock::now();
    build_problem(!init_ba && (o_.map.mode == 0 || o_.map.mode == 3));  // modes 1, 2: the window never sees the map
    const int N = (int)km_.window().size();
    BaProblem P;
    fill_problem(&P, N, host_, px_, py_, begin_, okf_, ou_, ov_, imu_, o_.g_norm, R_bc_f_, p_bc_f_, o_.kf.focal,
                 have_prior_ ? &prior_ : nullptr);
    if (nmap_ > 0) {
        P.num_kf = N + nmap_;
        P.kf_fixed = kf_fixed_.data();
        n_map_solves_++;
        for (int q : pid_) sum_map_pts_ += q < 0;
    }
    BaOptions opt;
    ba_default_options(&opt);
    opt.max_iterations = init_ba ? 30 : o_.iters;
    opt.huber_delta = (float)(o_.huber_px / o_.kf.focal);
    opt.fixed_kf = 0;
    opt.free_gauge = have_prior_ ? o_.free_gauge : 0;
    opt.map_gauge4 = o_.map.tl_gauge;
    if (debug_at(km_.window().back().t)) {  // residuals before the solve, per keyframe
        const auto &W0 = km_.window();
        const auto &L0 = km_.landmarks();
        std::string line = "estimator dbg pre:";
        for (int k = 0; k < N; k++) {
            int n = 0, bad = 0, badnew = 0;
            double sum = 0;
            for (const auto &o : W0[k].obs) {
                auto it = L0.find(o.id);
                if (it == L0.end()) continue;
                float x, y;
                double e = 1e3;
                if (project_norm(W0[k].T_wc, it->second.X, &x, &y)) e = o_.kf.focal * std::hypot(x - o.x, y - o.y);
                n++, sum += std::min(e, 1e3);
                if (e > 10) bad++, badnew += it->second.last_kf == W0.back().index;
            }
            char b[64];
            std::snprintf(b, sizeof b, " k%d %d/%d/%d %.0f", k, n, bad, badnew, sum);
            line += b;
        }
        {  // cost split at the initial state (zero iterations on a copy)
            BaState tmp = bs_;
            BaOptions o0 = opt;
            o0.max_iterations = 0;
            VioArena a0;
            vio_arena_init(&a0, mem_.data(), mem_.size());
            BaReport r0;
            const int s0 = ba_solve(&P, &tmp, &a0, &o0, &r0);
            char b[160];
            std::snprintf(b, sizeof b, " | initial st %d sse %.1f imu %.1f prior %.1f", s0, r0.final_sse, r0.final_imu_sse, r0.final_prior_sse);
            line += b;
        }
        ev_.push_back(line + "\n");
    }
    VioArena arena;
    vio_arena_init(&arena, mem_.data(), mem_.size());
    BaReport rep;
    const int st = ba_solve(&P, &bs_, &arena, &opt, &rep);
    if (st == -1 && std::getenv("E8_TL_DBG")) {
        std::fprintf(stderr, "badsolve num_kf %d nmap %d points %d obs %d imu %d prior %d\n", P.num_kf, nmap_, P.num_points, P.num_obs, P.num_imu, P.prior ? P.prior->num_kf : -1);
        for (int p = 0; p < P.num_points; p++)
            for (int k = P.point_obs_begin[p]; k < P.point_obs_begin[p + 1]; k++)
                if (P.obs_kf[k] >= P.num_kf || P.obs_kf[k] == P.point_host[p]) std::fprintf(stderr, "  bad obs p %d host %d kf %d pid %d\n", p, P.point_host[p], P.obs_kf[k], pid_[p]);
        for (int p = 0; p < P.num_points; p++)
            if (P.point_obs_begin[p + 1] - P.point_obs_begin[p] > VIO_MAX_OBS_PER_POINT) std::fprintf(stderr, "  too many obs p %d\n", p);
    }
    out->ba_status = st;
    out->ba_iters = rep.iterations;
    out->ba_points = P.num_points;
    out->ba_obs = P.num_obs;
    out->ba_initial = rep.initial_sse;
    out->ba_final = rep.final_sse;
    out->prior_dim = have_prior_ ? prior_.dim : 0;
    if (st < 0) return false;
    // write back
    for (int k = 0; k < N; k++) {
        Pose T;
        for (int i = 0; i < 9; i++) T.R[i] = bs_.R[k][3 * (i % 3) + i / 3];
        double t[3] = {bs_.t[k][0], bs_.t[k][1], bs_.t[k][2]};
        g3::mv(T.R, t, T.p);
        for (double &x : T.p) x = -x;
        km_.set_pose(k, T);
        for (int i = 0; i < 3; i++) ks_[k].v[i] = bs_.v[k][i], ks_[k].ba[i] = bs_.ba[k][i], ks_[k].bg[i] = bs_.bg[k][i];
    }
    const auto &W = km_.window();
    int n_out = 0;
    std::vector<int> drop_mp;
    for (size_t q = 0; q < host_.size(); q++) {
        const Pose Th = host_pose((int)q);
        const double r = rho_[q];
        const double c[3] = {px_[q] / r, py_[q] / r, 1.0 / r};
        double Xw[3];
        g3::mv(Th.R, c, Xw);
        float X[3];
        for (int a = 0; a < 3; a++) X[a] = (float)(Xw[a] + Th.p[a]);
        // outlier rejection: mean reprojection error over the target observations
        double e = 0;
        int ne = 0;
        for (int m = begin_[q]; m < begin_[q + 1]; m++) {
            float x, y;
            if (!project_norm(kf_pose(okf_[m]), X, &x, &y)) {
                e += 1e3, ne++;
                continue;
            }
            e += o_.kf.focal * std::sqrt((x - ou_[m]) * (x - ou_[m]) + (y - ov_[m]) * (y - ov_[m]));
            ne++;
        }
        if (pid_[q] < 0 && o_.map.mode == 3) {  // replacement structure: drop the bad observations, write the point back
            const int mp = -pid_[q] - 1;
            int good = 0;
            for (int m = begin_[q]; m < begin_[q + 1]; m++) {
                float x, y;
                if (okf_[m] >= (int)W.size()) continue;  // fixed map keyframe observation: the map is not edited here
                const bool in = project_norm(W[okf_[m]].T_wc, X, &x, &y);
                const double em = in ? o_.kf.focal * std::sqrt((x - ou_[m]) * (x - ou_[m]) + (y - ov_[m]) * (y - ov_[m])) : 1e3;
                if (em <= o_.map.tl_out_px) {
                    good++;
                    continue;
                }
                auto &v = mobs_[W[okf_[m]].index];
                for (size_t i = 0; i < v.size(); i++)
                    if (v[i].mp == mp && v[i].x == ou_[m] && v[i].y == ov_[m]) {
                        v.erase(v.begin() + i);
                        n_assoc_drop_++;
                        break;
                    }
                auto &xl = xlinks_[W[okf_[m]].index];
                for (size_t i = 0; i < xl.size(); i++)
                    if (xl[i].second == mp) {
                        xl.erase(xl.begin() + i);
                        break;
                    }
            }
            if (o_.map.tl_wb && good >= 1 && ne > 0 && e / ne <= 2.0 * o_.map.tl_out_px) {
                MapPoint &P = map_.points()[mp];
                if (o_.map.tl_align && have_md_) {  // back to the map frame
                    const double c = std::cos(md_yaw_), sn = std::sin(md_yaw_), d0 = X[0] - md_t_[0], d1 = X[1] - md_t_[1];
                    P.X[0] = (float)(c * d0 + sn * d1), P.X[1] = (float)(-sn * d0 + c * d1), P.X[2] = (float)(X[2] - md_t_[2]);
                } else {
                    for (int a = 0; a < 3; a++) P.X[a] = X[a];
                }
                n_tl_wb_++;
            }
            continue;
        }
        if (pid_[q] < 0) {  // map point: the map is not changed; a bad association is dropped
            if (ne > 0 && e / ne > 3.0) drop_mp.push_back(-pid_[q] - 1);
            continue;
        }
        if (ne > 0 && e / ne > 3.0) {
            km_.erase_landmark(pid_[q]);
            n_out++;
            continue;
        }
        km_.set_landmark(pid_[q], X, begin_[q + 1] - begin_[q] + 1);
    }
    (void)n_out;
    if (!drop_mp.empty()) {
        std::sort(drop_mp.begin(), drop_mp.end());
        for (auto it = assoc_.begin(); it != assoc_.end();)
            if (std::binary_search(drop_mp.begin(), drop_mp.end(), it->second)) it = assoc_.erase(it), n_assoc_drop_++;
            else ++it;
        for (auto &e : mobs_) {
            auto &v = e.second;
            const size_t n0 = v.size();
            v.erase(std::remove_if(v.begin(), v.end(), [&](const MapObs &m) { return std::binary_search(drop_mp.begin(), drop_mp.end(), m.mp); }), v.end());
            n_assoc_drop_ += (long)(n0 - v.size());
        }
    }
    // re-preintegrate when the biases moved from the linearization point (VINS thresholds)
    bool repre = false;
    for (const auto &f : imu_) {
        const KfState &k = ks_[f.kf_i];
        for (int a = 0; a < 3; a++) {
            repre |= std::fabs(k.ba[a] - f.pre.ba[a]) > 0.1f;
            repre |= std::fabs(k.bg[a] - f.pre.bg[a]) > 0.01f;
        }
    }
    if (repre && !preint_window()) return false;
    out->t_ba_ms = ms_since(t0);
    if (debug_at(W.back().t)) {
        char buf[300];
        const KfState &k = ks_.back();
        std::snprintf(buf, sizeof buf,
                      "estimator dbg: t %.3f N %d pts %d obs %d prior %d st %d it %d sse %.1f -> %.1f (imu %.1f prior %.1f) |v| %.2f ba %.3f %.3f %.3f out %d\n",
                      W.back().t - t_init_, N, P.num_points, P.num_obs, have_prior_ ? prior_.dim : 0, st, rep.iterations, rep.initial_sse,
                      rep.final_sse, rep.final_imu_sse, rep.final_prior_sse, g3::norm(k.v), k.ba[0], k.ba[1], k.ba[2], n_out);
        ev_.push_back(buf);
    }
    return true;
}

bool Estimator::marginalize_oldest(EstFrameOut *out)
{
    const auto t0 = std::chrono::steady_clock::now();
    build_problem();
    const int N = (int)km_.window().size();
    BaProblem P;
    fill_problem(&P, N, host_, px_, py_, begin_, okf_, ou_, ov_, imu_, o_.g_norm, R_bc_f_, p_bc_f_, o_.kf.focal,
                 have_prior_ ? &prior_ : nullptr);
    BaOptions opt;
    ba_default_options(&opt);
    opt.huber_delta = (float)(o_.huber_px / o_.kf.focal);
    opt.fixed_kf = 0;
    opt.free_gauge = have_prior_ ? o_.free_gauge : 0;
    BaMargOptions mo;
    ba_marg_default_options(&mo);
    mo.sqrt = o_.marg_sqrt;
    mo.gauge_project = o_.gauge_project;
    mo.vision_pivot = (float)o_.marg_vision_pivot;
    static BaPrior outp;  // large; single-threaded runner
    BaMargReport mr;
    VioArena arena;
    vio_arena_init(&arena, mem_.data(), mem_.size());
    ba_marginalize(&P, &bs_, &opt, 0, &mo, &outp, &arena, &mr);
    if (mr.status == -4) {  // non-finite: retry without projection, then information form
        BaMargOptions m2 = mo;
        m2.gauge_project = 0;
        ba_marginalize(&P, &bs_, &opt, 0, &m2, &outp, &arena, &mr);
        if (mr.status != 0) {
            m2 = mo;
            m2.sqrt = 0;
            m2.clean = 2;
            ba_marginalize(&P, &bs_, &opt, 0, &m2, &outp, &arena, &mr);
        }
    }
    // the remainder c0 is a sum of squares: clearly negative means the factorization broke down
    // (float32 vision pivots near the drop threshold blow up r, whose gradient then drags the
    // window, reports/E8.md M5). Retry with a stricter pivot, then the information form.
    auto broken = [&]() {
        if (mr.status != 0 || !outp.has_sqrt) return false;
        double rr = 0;
        for (int i = 0; i < outp.dim; i++) rr += (double)outp.r[i] * outp.r[i];
        return outp.c0 < -std::max(10.0, 0.01 * rr);
    };
    if (broken()) {
        char buf[160];
        std::snprintf(buf, sizeof buf, "estimator: marginalization remainder %.1f < 0 at %.6f, retry\n", outp.c0, km_.window().back().t);
        ev_.push_back(buf);
        n_marg_retry_++;
        BaMargOptions m2 = mo;
        m2.vision_pivot = mo.vision_pivot * 100.0f;
        ba_marginalize(&P, &bs_, &opt, 0, &m2, &outp, &arena, &mr);
        if (broken() || mr.status != 0) {
            m2 = mo;
            m2.sqrt = 0;
            m2.clean = 2;
            ba_marginalize(&P, &bs_, &opt, 0, &m2, &outp, &arena, &mr);
        }
    }
    bool ok = mr.status == 0;
    if (debug_at(km_.window().back().t)) {
        double rr = 0;
        for (int i = 0; i < outp.dim; i++) rr += (double)outp.r[i] * outp.r[i];
        char b[200];
        std::snprintf(b, sizeof b, "estimator dbg marg: st %d dim %d rank %d reg %d vrows %d |r|^2 %.1f c %.1f c0 %.1f\n", mr.status, mr.dim,
                      mr.rank, mr.regularized, mr.vision_rows, rr, outp.c, outp.c0);
        ev_.push_back(b);
    }
    if (ok) {
        for (int i = 0; i < outp.num_kf; i++) outp.kf[i]--;
        const auto &W = km_.window();
        if (outp.shared_bias &&
            (ba_prior_bias_walk(&outp, (float)(W[1].t - W[0].t), noise_.acc_w, noise_.gyr_w, &arena) != 0 || !ba_prior_finite(&outp)))
            ok = false;
    }
    if (ok) {
        // drop the constant (sum of all marginalized residuals): it does not change the solution,
        // and in float32 a large one coarsens cost differences and the relative stop test
        if (outp.has_sqrt) {
            outp.c -= outp.c0;
            outp.c0 = 0.0f;
        } else {
            outp.c = 0.0f;
        }
        std::memcpy(&prior_, &outp, sizeof(BaPrior));
        have_prior_ = true;
    } else {
        have_prior_ = false;
        char buf[160];
        std::snprintf(buf, sizeof buf, "estimator: marginalization failed (%d), prior dropped\n", mr.status);
        ev_.push_back(buf);
    }
    if (o_.map.enable && st_ == EstState::VIO && n_vio_marg_++ < o_.map.lba_skip) {  // estimate still settling after initialization
        const long ix = km_.window().front().index;
        feat_.erase(ix), orbfeat_.erase(ix), xlinks_.erase(ix);
    } else if (o_.map.enable && st_ == EstState::VIO) {
        const auto &W0 = km_.window().front();
        auto it = feat_.find(W0.index);
        static const std::vector<KfFeat> none;
        Pose C = corr_pose();
        if (o_.map.cba_cont && !map_.keyframes().empty()) {  // continue the refined map: relative motion stored when the last map keyframe left
            const MapKf &l = map_.keyframes().back();
            C = l.has_rel ? compose(compose(l.T_wc, l.rel), inverse(W0.T_wc)) : compose(l.T_wc, inverse(l.T_raw));
        }
        const bool lba = o_.map.lba_n_local > 0;
        if (lba) C = map_.keyframes().empty() ? Pose{{1, 0, 0, 0, 1, 0, 0, 0, 1}, {0, 0, 0}} : compose(map_.keyframes().back().T_wc, inverse(map_.keyframes().back().T_raw));
        long fresh = -1;
        static thread_local std::unordered_map<int, Landmark> Lr;
        const std::unordered_map<int, Landmark> *Lp = &km_.landmarks();
        if (lba && (o_.map.lba_refresh & 2)) {  // the map takes only estimates consistent with the current window poses
            fresh = km_.window().back().index;
            Lr = km_.landmarks();
            n_lba_stale_ += km_.refresh_stale(fresh, &Lr);
            Lp = &Lr;
        }
        if (std::getenv("E8_LBA_DBG")) {  // the window's own residuals: oldest (leaving) and newest keyframe, fresh landmarks only
            const long nw = km_.window().back().index;
            auto res = [&](const Keyframe &K, bool fresh_only) {
                std::vector<double> v;
                for (const auto &ob : K.obs) {
                    auto lt = Lp->find(ob.id);
                    if (lt == Lp->end() || lt->second.n_kf < 2 || (fresh_only && lt->second.last_kf < nw)) continue;
                    double e[3] = {lt->second.X[0] - K.T_wc.p[0], lt->second.X[1] - K.T_wc.p[1], lt->second.X[2] - K.T_wc.p[2]}, c[3];
                    g3::mtv(K.T_wc.R, e, c);
                    if (c[2] < 0.05) continue;
                    v.push_back(o_.kf.focal * std::hypot(c[0] / c[2] - ob.x, c[1] / c[2] - ob.y));
                }
                std::sort(v.begin(), v.end());
                return std::make_pair(v.size(), v.empty() ? 0.0 : v[v.size() / 2]);
            };
            const auto a = res(W0, true), b = res(km_.window().back(), true), c = res(W0, false);
            std::fprintf(stderr, "winres W0 fresh n %zu p50 %.2f | all n %zu p50 %.2f | newest fresh n %zu p50 %.2f\n", a.first, a.second, c.first, c.second, b.first, b.second);
        }
        map_.add_keyframe(W0, it != feat_.end() ? it->second : none, *Lp, assoc_, (o_.map.mode == 2 || lba) ? &C : nullptr,
                          lba && (o_.map.lba_refresh & 1), fresh);
        if (std::getenv("E8_LBA_DBG")) {  // right after insertion: map pose vs window pose, map points vs window landmarks
            const MapKf &mk = map_.keyframes().back();
            double dp[3] = {mk.T_wc.p[0] - W0.T_wc.p[0], mk.T_wc.p[1] - W0.T_wc.p[1], mk.T_wc.p[2] - W0.T_wc.p[2]};
            std::vector<double> dx;
            int nbig = 0;
            for (size_t i = 0; i < mk.obs.size() && i < W0.obs.size(); i++) {
                const MapPoint &P = map_.points()[mk.obs[i].pt];
                auto lt = Lp->find(P.track);
                if (lt == Lp->end()) continue;
                double d[3] = {P.X[0] - lt->second.X[0], P.X[1] - lt->second.X[1], P.X[2] - lt->second.X[2]};
                dx.push_back(g3::norm(d));
                nbig += dx.back() > 0.05;
            }
            std::sort(dx.begin(), dx.end());
            double RRt[9], oe = 0, cw[3];
            g3::mmt(W0.T_wc.R, W0.T_wc.R, RRt);
            for (int a = 0; a < 9; a++) oe = std::max(oe, std::fabs(RRt[a] - (a % 4 == 0 ? 1.0 : 0.0)));
            g3::log_so3(C.R, cw);
            std::fprintf(stderr, "mapins orth %.2e C |p| %.4f |w| %.5f ", oe, g3::norm(C.p), g3::norm(cw));
            std::fprintf(stderr, "mapins dpose %.4f | point-landmark n %zu p50 %.4f p90 %.4f big %d\n", g3::norm(dp), dx.size(), dx.empty() ? 0.0 : dx[dx.size() / 2],
                         dx.empty() ? 0.0 : dx[dx.size() * 9 / 10], nbig);
        }
        if (o_.map.pg) pg_add_node();
        if ((o_.map.cba_cont || (lba && o_.map.lba_rel_t > 0)) && km_.window().size() >= 2) map_.set_rel(compose(inverse(W0.T_wc), km_.window()[1].T_wc));
        if (it != feat_.end()) feat_.erase(it);
        if (o_.map.xpts) {
            auto ot = orbfeat_.find(W0.index);
            auto lt = xlinks_.find(W0.index);
            static const std::vector<std::pair<int, int>> nolinks;
            XStats xs;
            map_.extra_step(ot != orbfeat_.end() ? std::move(ot->second) : std::vector<KfFeat>(), lt != xlinks_.end() ? lt->second : nolinks, o_.map,
                            o_.kf.focal, &xs);
            if (ot != orbfeat_.end()) orbfeat_.erase(ot);
            if (lt != xlinks_.end()) xlinks_.erase(lt);
            n_xp_proj_ += xs.proj + xs.fused, n_xp_new_ += xs.created, n_xp_link_ += xs.linked, sum_xp_ms_ += xs.ms, n_xp_++;
        }
        if (o_.map.mode == 2) covis_step(W0.t);
        if (o_.map.rt_min_obs > 0) map_.retriangulate(o_.map, o_.kf.focal, &n_rt_, &n_rt_mat_);
        if (lba) {
            Map::LbaStats ls;
            if (map_.local_ba(o_.map, o_.kf.focal, &ls)) n_lba_++, sum_lba_ms_ += ls.ms, sum_lba_drop_ += ls.dropped, sum_lba_loc_ += ls.local, sum_lba_fix_ += ls.fixed;
        }
    }
    km_.pop_oldest();
    ks_.erase(ks_.begin());
    if (!imu_.empty()) imu_.erase(imu_.begin());
    for (auto &f : imu_) f.kf_i--, f.kf_j--;
    out->marginalized = ok;
    out->t_marg_ms = ms_since(t0);
    return ok;
}

// Prior on keyframe 0 of the current problem (bs_ must hold the state): shared biases and,
// with sig_v > 0, the velocity; square-root and information form.
void Estimator::set_bias_prior(double sig_ba, double sig_bg, double sig_v)
{
    std::memset(&prior_, 0, sizeof prior_);
    prior_.num_kf = 1;
    prior_.kf[0] = 0;
    prior_.vi = 1;
    prior_.shared_bias = 1;
    prior_.dim = 15;
    std::memcpy(prior_.R_lin[0], bs_.R[0], sizeof(float) * 9);
    std::memcpy(prior_.t_lin[0], bs_.t[0], sizeof(float) * 3);
    std::memcpy(prior_.v_lin[0], bs_.v[0], sizeof(float) * 3);
    std::memcpy(prior_.ba_lin[0], bs_.ba[0], sizeof(float) * 3);
    std::memcpy(prior_.bg_lin[0], bs_.bg[0], sizeof(float) * 3);
    prior_.has_sqrt = 1;
    // information order: [pose 6, v 3] then the shared bias 6; square-root order: bias first
    for (int a = 0; a < 6; a++) {
        const double sig = a < 3 ? sig_ba : sig_bg;
        prior_.R[a * 15 + a] = (float)(1.0 / sig);
        prior_.H[(9 + a) * 15 + 9 + a] = (float)(1.0 / (sig * sig));
    }
    if (sig_v > 0)
        for (int a = 0; a < 3; a++) {
            prior_.R[(12 + a) * 15 + 12 + a] = (float)(1.0 / sig_v);
            prior_.H[(6 + a) * 15 + 6 + a] = (float)(1.0 / (sig_v * sig_v));
        }
    have_prior_ = true;
}

// IMU stillness over [t - window, t]: standard deviations (norm over the axes) under the
// static thresholds; the means are returned for the static initialization.
bool Estimator::imu_still(double t, double window, double *acc_std, double *gyr_std, double ma[3], double mg[3]) const
{
    const auto &S = ih_.samples();
    double sa[3] = {0, 0, 0}, sg[3] = {0, 0, 0};
    for (int a = 0; a < 3; a++) ma[a] = mg[a] = 0;
    int n = 0;
    for (const auto &x : S) {
        if (x.t < t - window || x.t > t) continue;
        for (int a = 0; a < 3; a++)
            ma[a] += x.acc[a], mg[a] += x.gyr[a], sa[a] += (double)x.acc[a] * x.acc[a], sg[a] += (double)x.gyr[a] * x.gyr[a];
        n++;
    }
    if (n < 10 || S.empty() || S.front().t > t - window + 0.02) return false;
    double va = 0, vg = 0;
    for (int a = 0; a < 3; a++) {
        ma[a] /= n, mg[a] /= n;
        va += std::max(0.0, sa[a] / n - ma[a] * ma[a]);
        vg += std::max(0.0, sg[a] / n - mg[a] * mg[a]);
    }
    *acc_std = std::sqrt(va), *gyr_std = std::sqrt(vg);
    return *acc_std <= o_.static_acc_std && *gyr_std <= o_.static_gyr_std;
}

// Static initialization: gravity direction and gyro bias from the IMU mean over the still
// window, zero velocity; the window starts with this one keyframe and grows as the device moves.
bool Estimator::try_static_init(double t, const FrameObs &fo)
{
    double ma[3], mg[3], sda = 0, sdg = 0;
    if (!imu_still(t, o_.static_window, &sda, &sdg, ma, mg)) return false;
    // body pose: R_wb a_mean along +z (the accelerometer at rest reads up), yaw 0
    const double ez[3] = {0, 0, 1};
    double Rwb[9], Rz[9], tmp[9];
    g3::rot_between(ma, ez, Rwb);
    g3::rot_z(-g3::yaw_of(Rwb), Rz);
    g3::mm(Rz, Rwb, tmp);
    Pose Tb;
    std::memcpy(Tb.R, tmp, sizeof tmp);
    Tb.p[0] = Tb.p[1] = Tb.p[2] = 0;
    km_.clear();
    km_.add_keyframe(frame_, fo, compose(Tb, Tbc_), false, false);
    make_feat(fo);
    ks_.assign(1, KfState{});
    for (int a = 0; a < 3; a++) ks_[0].v[a] = 0, ks_[0].ba[a] = 0, ks_[0].bg[a] = (float)mg[a];
    imu_.clear();
    build_problem();
    set_bias_prior(o_.init_sigma_ba, o_.static_sigma_bg, o_.static_sigma_v);
    char buf[200];
    std::snprintf(buf, sizeof buf, "estimator: static init at %.6f: acc std %.3f gyr std %.4f bg %.4f %.4f %.4f |a| %.3f\n", t, sda,
                  sdg, mg[0], mg[1], mg[2], g3::norm(ma));
    ev_.push_back(buf);
    st_ = EstState::VIO;
    t_init_ = t;
    init_win_.clear();
    init_win_.push_back({t, Tb});
    return true;
}

bool Estimator::try_init(double t)
{
    const auto &W = km_.window();
    std::vector<InitKf> ik(W.size());
    for (size_t i = 0; i < W.size(); i++) {
        ik[i].t = W[i].t;
        ik[i].obs = W[i].obs;
        const float z[3] = {0, 0, 0};
        if (i > 0 && !ih_.preintegrate(W[0].t, W[i].t, z, bg_init_, noise_, &ik[i].pre0, false)) return false;
    }
    InitOptions io = o_.init;
    io.focal = o_.kf.focal;
    io.g_norm = o_.g_norm;
    InitResult r;
    const double bgl[3] = {bg_init_[0], bg_init_[1], bg_init_[2]};
    vi_init_linear(ik, Tbc_.R, Tbc_.p, bgl, io, &r);
    char buf[256];
    if (r.status != 0 || r.rms_px > o_.init_max_rms_px || r.cond > o_.init_max_cond || r.n_points < o_.init_min_points ||
        r.path_m < o_.init_min_path_m)
        return false;
    // candidate state
    std::vector<Pose> saved;
    for (const auto &k : W) saved.push_back(k.T_wc);
    ks_.assign(W.size(), KfState{});
    for (size_t i = 0; i < W.size(); i++) {
        km_.set_pose((int)i, compose(r.T_wb[i], Tbc_));
        for (int a = 0; a < 3; a++) ks_[i].v[a] = r.v[i][a], ks_[i].ba[a] = 0.0f, ks_[i].bg[a] = (float)r.bg[a];
    }
    // landmarks from the linear solution
    std::vector<int> ids;
    for (const auto &e : km_.landmarks()) ids.push_back(e.first);
    for (int id : ids) km_.erase_landmark(id);
    for (const auto &e : r.X) {
        const float X[3] = {(float)e.second[0], (float)e.second[1], (float)e.second[2]};
        km_.set_landmark(e.first, X, 0);
    }
    bool ok = preint_window();
    // weak prior on the shared biases (turn-on bias: the window alone hardly separates the
    // accelerometer bias from a gravity tilt)
    build_problem();
    set_bias_prior(o_.init_sigma_ba, o_.init_sigma_bg, 0.0);
    EstFrameOut tmp;
    if (ok) ok = solve(&tmp, true);
    double rms = 1e9;
    if (ok && tmp.ba_obs > 0) {
        // vision part of the final cost: weighted by focal / 1.5 on the normalized plane
        const double vis = std::max(0.0, tmp.ba_final);  // includes the IMU part: an upper bound
        rms = std::sqrt(vis / tmp.ba_obs) * 1.5;
    }
    double ba_n = 0;
    for (int a = 0; a < 3; a++) ba_n += (double)ks_[0].ba[a] * ks_[0].ba[a];
    ba_n = std::sqrt(ba_n);
    ok = ok && sane() && rms <= o_.init_ba_max_rms_px && ba_n <= o_.init_max_ba;
    std::snprintf(buf, sizeof buf,
                  "estimator: init attempt at %.6f: linear rms %.2f px cond %.1f points %d parallax %.0f px path %.2f m bg %.4f %.4f %.4f g_ratio %.3f -> BA rms %.2f px |ba| %.3f: %s\n",
                  t, r.rms_px, r.cond, r.n_points, r.parallax_px, r.path_m, r.bg[0], r.bg[1], r.bg[2], r.g_ratio, rms, ba_n, ok ? "accepted" : "rejected");
    ev_.push_back(buf);
    if (!ok) {
        have_prior_ = false;
        for (size_t i = 0; i < saved.size(); i++) km_.set_pose((int)i, saved[i]);
        ks_.clear();
        imu_.clear();
        return false;
    }
    st_ = EstState::VIO;
    t_init_ = t;
    init_win_.clear();
    for (int i = 0; i < (int)km_.window().size(); i++) init_win_.push_back({km_.window()[i].t, body_of(i)});
    return true;
}

// Health rules on the output of this frame (out->p) and, at keyframes, the solved state.
// Returns false when the frame is a failure (the caller resets).
bool Estimator::health_check(double t, EstFrameOut *out)
{
    const bool probation = t - t_init_ < o_.probation_s;
    // landmark starvation: a full window solving on few points is IMU-only in effect, and once
    // the window is off the remaining landmarks fail the 3 px test, so it does not recover
    if (out->is_kf && o_.starve_points > 0 && (int)km_.window().size() >= o_.kf.window) {
        // counted only once the window has had landmarks (a static start has none until the
        // device moves) and while the image moves (still: nothing to triangulate, hold)
        had_points_ |= out->ba_points >= o_.starve_points;
        if (out->ba_points >= o_.starve_points || still_since_ >= 0 || !had_points_)
            starve_since_ = -1.0;
        else if (starve_since_ < 0)
            starve_since_ = t;
        else if (t - starve_since_ > o_.starve_s) {
            std::snprintf(fail_why_, sizeof fail_why_, "landmark starvation (%d points for %.1f s)", out->ba_points, t - starve_since_);
            return false;
        }
    }
    if (out->is_kf && !ks_.empty()) {
        const double sp = g3::norm(ks_.back().v);
        if (sp > o_.fail_speed) {
            std::snprintf(fail_why_, sizeof fail_why_, "speed %.1f m/s", sp);
            return false;
        }
        prob_strikes_ = probation && sp > o_.probation_speed ? prob_strikes_ + 1 : 0;
        if (prob_strikes_ >= o_.probation_strikes) {
            std::snprintf(fail_why_, sizeof fail_why_, "probation speed %.1f m/s", sp);
            return false;
        }
    }
    if (last_out_t_ > 0 && t > last_out_t_) {
        const double d[3] = {out->p[0] - last_out_p_[0], out->p[1] - last_out_p_[1], out->p[2] - last_out_p_[2]};
        const double step = g3::norm(d) / (t - last_out_t_);
        jump_strikes_ = step > o_.jump_speed ? jump_strikes_ + 1 : 0;
        if (jump_strikes_ >= o_.jump_strikes) {
            std::snprintf(fail_why_, sizeof fail_why_, "position jump %.1f m/s", step);
            return false;
        }
    }
    last_out_t_ = t;
    std::memcpy(last_out_p_, out->p, sizeof last_out_p_);
    int recent = 0;
    for (double ft : fail_times_) recent += (t - ft < o_.degraded_window) ? 1 : 0;
    out->health = recent >= o_.degraded_n ? 3 : (probation ? 1 : 0);
    return true;
}

void Estimator::process(const cv::Mat &img, double t, const std::vector<ImuSample> &imu, EstFrameOut *out)
{
    process_(img, t, imu, out);
    if (o_.map.mode >= 1) corr_apply(out);
}

void Estimator::process_(const cv::Mat &img, double t, const std::vector<ImuSample> &imu, EstFrameOut *out)
{
    img_ = &img;
    *out = EstFrameOut();
    out->t = t;
    frame_++;
    if (st_ == EstState::VIO && t_last_ > 0 && t - t_last_ > o_.max_frame_gap) {
        char why[96];
        std::snprintf(why, sizeof why, "sensor gap %.2f s", t - t_last_);
        reset(why, t);
        out->reset = true;
        fe_ = Frontend(cam_, T_bc_, o_.fe);  // tracks across a gap are not trusted
        prev_uv_.clear();
        still_since_ = hold_since_ = -1.0;
    }
    for (const auto &s : imu) ih_.add(s);
    float bg_fe[3];
    std::memcpy(bg_fe, st_ == EstState::VIO && !ks_.empty() ? ks_.back().bg : bg_init_, sizeof bg_fe);
    if (feat_warm_s_ >= 0) {
        const bool dense = st_ == EstState::VIO && t - t_init_ >= feat_warm_s_;
        if (dense != feat_dense_ || out->reset) {
            if (dense) fe_.set_density(feat_max_, feat_mindist_);
            else fe_.set_density(o_.fe.klt.max_features, o_.fe.klt.min_distance);
            feat_dense_ = dense;
        }
    }
    FrameObs fo;
    const auto tf = std::chrono::steady_clock::now();
    fe_.process(img, t, imu, bg_fe, &fo);
    out->t_fe_ms = ms_since(tf);
    out->n_track = (int)fo.obs.size();
    // image stillness (static initialization)
    {
        double sum = 0;
        int nm = 0;
        std::unordered_map<int, std::pair<float, float>> cur;
        for (const auto &o : fo.obs) {
            cur[o.id] = {o.u, o.v};
            auto it = prev_uv_.find(o.id);
            if (it == prev_uv_.end()) continue;
            sum += std::hypot(o.u - it->second.first, o.v - it->second.second);
            nm++;
        }
        prev_uv_.swap(cur);
        const bool still = nm >= 20 && sum / nm < o_.static_px;
        if (std::getenv("E8_DEBUG_STILL") && frame_ % 10 == 0) {
            double sa, sg, ma[3], mg[3];
            const bool is = imu_still(t, o_.hold_window, &sa, &sg, ma, mg);
            char buf[160];
            std::snprintf(buf, sizeof buf, "estimator still: t %.3f tracks %d motion %.2f px imu acc %.3f gyr %.4f (%d)\n", t - t_init_, nm,
                          nm ? sum / nm : -1.0, sa, sg, is ? 1 : 0);
            ev_.push_back(buf);
        }
        if (!still) still_since_ = -1.0;
        else if (still_since_ < 0) still_since_ = t;
        const bool still_hold = nm >= 20 && sum / nm < o_.hold_px;
        if (!still_hold) hold_since_ = -1.0;
        else if (hold_since_ < 0) hold_since_ = t;
    }
    if (st_ == EstState::INIT && o_.static_init && still_since_ >= 0 && t - still_since_ >= o_.static_window &&
        try_static_init(t, fo)) {
        out->initialized_now = true;
        out->init_kind = 2;
        out->health = 1;
        const Pose Tw = body_of(0);
        quat_of(Tw.R, out->q_wb);
        std::memcpy(out->p, Tw.p, sizeof out->p);
        out->have_pose = true;
        out->n_landmarks = 0;
        t_last_ = t;
        return;
    }
    if (st_ == EstState::INIT) {
        if (t_last_ > 0 && ih_.covers(t_last_, t)) {
            ImuPreint P;
            const float z[3] = {0, 0, 0};
            if (ih_.preintegrate(t_last_, t, z, bg_init_, noise_, &P, false)) {
                double dR[9], tmp[9];
                for (int i = 0; i < 9; i++) dR[i] = P.dR[i];
                g3::mm(Rg_, dR, tmp);
                std::memcpy(Rg_, tmp, sizeof Rg_);
            }
        }
        Pose Tb;
        std::memcpy(Tb.R, Rg_, sizeof Rg_);
        Tb.p[0] = Tb.p[1] = Tb.p[2] = 0;
        const KfDecision d = km_.decide(fo, compose(Tb, Tbc_));
        if (d.is_kf) {
            km_.add_keyframe(frame_, fo, compose(Tb, Tbc_), true, true);
            make_feat(fo);
            out->is_kf = true;
            if ((int)km_.window().size() == o_.kf.window && ih_.covers(km_.window().front().t, t) && try_init(t)) {
                out->initialized_now = true;
                out->init_kind = 1;
                out->health = 1;
                const Pose Tw = body_of((int)km_.window().size() - 1);
                quat_of(Tw.R, out->q_wb);
                std::memcpy(out->p, Tw.p, sizeof out->p);
                std::memcpy(out->v, ks_.back().v, sizeof out->v);
                out->have_pose = true;
            }
        }
        if (!km_.window().empty()) ih_.prune_before(km_.window().front().t - 0.05);
    } else {
        double R[9], p[3], v[3];
        // image stillness only: vibration (rotors, brushes) keeps the IMU variance up while the
        // device stands, and any rotation or translation shows in the image
        if (o_.zero_velocity_hold && hold_since_ >= 0 && t - hold_since_ >= o_.hold_window) {
            // zero-velocity hold: the newest keyframe follows the frame with its pose, v = 0; its
            // IMU factor is re-preintegrated over the longer interval (no motion in it)
            const int n = (int)km_.window().size() - 1;
            km_.refresh_newest(frame_, fo);
            make_feat(fo);
            ks_[n].v[0] = ks_[n].v[1] = ks_[n].v[2] = 0;
            bool ok = true;
            if (n >= 1) ok = ih_.preintegrate(km_.window()[n - 1].t, t, ks_[n - 1].ba, ks_[n - 1].bg, noise_, &imu_[n - 1].pre);
            if (!ok) {
                reset("preintegration (hold)", t);
                out->reset = true;
            } else {
                const Pose Tw = body_of(n);
                quat_of(Tw.R, out->q_wb);
                std::memcpy(out->p, Tw.p, sizeof out->p);
                out->have_pose = true;
                out->hold = true;
                out->health = t - t_init_ < o_.probation_s ? 1 : 0;
                ih_.prune_before(km_.window().front().t - 0.05);
            }
            out->n_landmarks = (int)km_.landmarks().size();
            t_last_ = t;
            return;
        }
        if (!propagate(t, R, p, v)) {
            reset("propagation", t);
            out->reset = true;
        } else {
            // the pose-only result is for the output only: keyframes start from the IMU
            // propagation as in M3, so the tracker cannot inject its errors into the window
            double Ro[9], po_p[3];
            std::memcpy(Ro, R, sizeof Ro);
            std::memcpy(po_p, p, sizeof po_p);
            const bool po_ok = o_.tracker && track_pose(fo, t, Ro, po_p, out);
            Pose Tb;
            std::memcpy(Tb.R, R, sizeof R);
            std::memcpy(Tb.p, p, sizeof p);
            const Pose Twc = compose(Tb, Tbc_);
            const KfDecision d = km_.decide(fo, Twc);
            if (d.is_kf) {
                out->is_kf = true;
                if ((int)km_.window().size() >= o_.kf.window) marginalize_oldest(out);
                KfState ns;
                std::memcpy(ns.v, v, sizeof v);
                std::memcpy(ns.ba, ks_.back().ba, sizeof ns.ba);
                std::memcpy(ns.bg, ks_.back().bg, sizeof ns.bg);
                const double t_prev = km_.window().back().t;
                km_.add_keyframe(frame_, fo, Twc, false, false);
                make_feat(fo);
                ks_.push_back(ns);
                ImuFactor f;
                f.kf_i = (int)km_.window().size() - 2, f.kf_j = f.kf_i + 1;
                const bool pre_ok = ih_.preintegrate(t_prev, t, ks_[f.kf_i].ba, ks_[f.kf_i].bg, noise_, &f.pre);
                if (pre_ok) imu_.push_back(f);
                const Pose Tpre = km_.window().back().T_wc;
                const bool solved = pre_ok && solve(out, false);
                if (solved && o_.map.mode == 3 && nmap_ > 0 && o_.map.tl_step_m > 0) absorb_jump(Tpre, km_.window().back().T_wc);
                if (!solved || !sane()) {
                    char why[160];
                    double vmax = 0, amax = 0, gmax = 0;
                    for (const auto &k : ks_) {
                        vmax = std::max(vmax, g3::norm(k.v));
                        const double ba[3] = {k.ba[0], k.ba[1], k.ba[2]}, bg[3] = {k.bg[0], k.bg[1], k.bg[2]};
                        amax = std::max(amax, g3::norm(ba)), gmax = std::max(gmax, g3::norm(bg));
                    }
                    std::snprintf(why, sizeof why, "%s (status %d): |v| %.2f |ba| %.3f |bg| %.4f, %.2f s after init",
                                  !pre_ok ? "preintegration" : (out->ba_status < 0 ? "solver" : "state out of range"), out->ba_status, vmax,
                                  amax, gmax, t - t_init_);
                    reset(why, t);
                    out->reset = true;
                } else {
                    map_step(out);
                    const Pose Tw = body_of((int)km_.window().size() - 1);
                    std::memcpy(R, Tw.R, sizeof R);
                    std::memcpy(p, Tw.p, sizeof p);
                    std::memcpy(v, ks_.back().v, sizeof v);
                }
            }
            if (!out->reset) {
                if (po_ok && !out->is_kf) {
                    std::memcpy(R, Ro, sizeof Ro);
                    std::memcpy(p, po_p, sizeof po_p);
                }
                quat_of(R, out->q_wb);
                std::memcpy(out->p, p, sizeof out->p);
                std::memcpy(out->v, v, sizeof out->v);
                if (!health_check(t, out)) {
                    reset(fail_why_, t);
                    out->reset = true;
                } else {
                    out->have_pose = true;
                    ih_.prune_before(km_.window().front().t - 0.05);
                }
            }
        }
    }
    out->n_landmarks = (int)km_.landmarks().size();
    t_last_ = t;
}

}  // namespace pipe
}  // namespace vio
