// E8 deterministic offline runner (reports/E8.md).
//
//   run_pipeline --seq <dir with mav0/> --out <run dir> [--mode gt|oracle] [--max-frames N]
//                [--start-offset S] [--drop-seed K --drop-prob P] [--gap T,D] [--td S]
//
// Modes:
//   gt      (M1) writes the GT body pose at every frame: checks input, timing and the output
//           formats against the evaluation tools (eval_rpe on it must give zero error)
//   oracle  (M2) frontend + keyframe manager driven by GT poses (gyro bias from GT): keyframe
//           rate, triangulated share, reprojection residuals of the landmarks under GT poses in
//           every frame. Checks the frontend, the time alignment and the extrinsics before any
//           estimator exists. Writes the GT pose like gt and <run dir>/oracle.txt. --td shifts the
//           GT lookup (camera-IMU time offset scan).
//   init    (M3) linear visual-inertial initialization attempted on sliding windows of 11
//           keyframes (every --init-every keyframes) with the gyro bias unknown (0); each
//           attempt is compared with GT (gravity direction, velocity, scale, gyro bias) and
//           written to <run dir>/init.csv. For the acceptance gates (reports/E8.md).
//   vio     (M3) the estimator (pipeline/estimator.h): writes its own pose (IMU propagation
//           between keyframes) whenever it is initialized.
// Output: <run dir>/traj.txt, vins_stats.csv, vins.log (pipeline/output.h).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <opencv2/imgcodecs.hpp>

#include "dataset.h"
#include "estimator.h"
#include "frontend.h"
#include "geom.h"
#include "imu_hist.h"
#include "vi_init.h"
#include "keyframes.h"
#include "output.h"

using namespace vio::pipe;

namespace {
double pct(std::vector<float> v, double q)
{
    if (v.empty()) return NAN;
    const size_t k = std::min(v.size() - 1, (size_t)(q * (v.size() - 1) + 0.5));
    std::nth_element(v.begin(), v.begin() + k, v.end());
    return v[k];
}
}  // namespace

int main(int argc, char **argv)
{
    std::map<std::string, std::string> a = {{"--mode", "gt"}, {"--max-frames", "0"}};
    for (int i = 1; i + 1 < argc; i += 2) a[argv[i]] = argv[i + 1];
    if (!a.count("--seq") || !a.count("--out")) {
        std::fprintf(stderr, "usage: run_pipeline --seq DIR --out DIR [--mode gt|oracle] [--max-frames N] [--start-offset S] "
                             "[--drop-seed K --drop-prob P] [--gap T,D]\n");
        return 2;
    }
    const std::string mode = a["--mode"];
    if (mode != "gt" && mode != "oracle" && mode != "init" && mode != "vio") {
        std::fprintf(stderr, "unknown mode %s\n", mode.c_str());
        return 2;
    }
    Perturb pt;
    if (a.count("--start-offset")) pt.start_offset = std::atof(a["--start-offset"].c_str());
    if (a.count("--drop-seed")) pt.drop_seed = (unsigned)std::atoi(a["--drop-seed"].c_str());
    if (a.count("--drop-prob")) pt.drop_prob = std::atof(a["--drop-prob"].c_str());
    if (a.count("--gap")) std::sscanf(a["--gap"].c_str(), "%lf,%lf", &pt.gap_t, &pt.gap_d);
    AslSequence seq;
    std::string err;
    if (!seq.open(a["--seq"], pt, &err)) {
        std::fprintf(stderr, "%s\n", err.c_str());
        return 1;
    }
    Output out;
    if (!out.open(a["--out"])) {
        std::fprintf(stderr, "cannot write %s\n", a["--out"].c_str());
        return 1;
    }
    const VioCamera &c = seq.camera();
    out.log("run_pipeline: %s mode %s, camera %dx%d f %.1f %.1f model %d, imu %.0f Hz, perturb offset %.2f drop %u/%.3f gap %.2f,%.2f\n",
            seq.name().c_str(), mode.c_str(), c.width, c.height, c.fx, c.fy, c.model, seq.imu_rate(), pt.start_offset,
            pt.drop_seed, pt.drop_prob, pt.gap_t, pt.gap_d);
    const int max_frames = std::atoi(a["--max-frames"].c_str());
    const double td = a.count("--td") ? std::atof(a["--td"].c_str()) : 0.0;  // oracle: GT looked up at t + td

    // oracle mode state
    FrontendOptions fopt;
    Frontend fe(c, seq.T_bc(), fopt);
    KfOptions kopt;
    kopt.focal = 0.5f * (c.fx + c.fy);
    if (mode == "init") kopt.min_interval = EstimatorOptions().kf_min_interval;  // as the estimator
    KeyframeManager km(kopt);
    const Pose T_bc = pose_from_T(seq.T_bc());
    std::vector<float> res_px, res_px_kf;  // landmark reprojection residuals under GT (all frames / KFs)
    long n_kf = 0, n_obs = 0, n_obs_lm = 0, n_frames_lm = 0, kf_reason[4] = {0, 0, 0, 0}, n_noimg = 0;
    double sum_track = 0, sum_lm = 0, sum_fe_ms = 0;
    FrameObs fo;
    // init mode state
    ImuHistory ih;
    const ImuNoise noise = noise_from_vins(0.1, 0.01, 0.001, 0.0001, seq.imu_rate());
    const int init_every = a.count("--init-every") ? std::atoi(a["--init-every"].c_str()) : 3;
    double Rg[9];  // gyro-integrated R_wb (bg = 0), arbitrary world
    g3::eye(Rg);
    double t_rot = -1.0;
    long n_try = 0;
    std::FILE *icsv = nullptr;
    if (mode == "init") {
        icsv = std::fopen((a["--out"] + "/init.csv").c_str(), "w");
        if (icsv)
            std::fprintf(icsv, "t0,t1,status,n_points,n_obs,rms_px,g_ratio,cond,g_err_deg,v_err,v_gt,scale,disp_gt,bg_err,bg_gt,"
                               "bg_x,bg_y,bg_z,ms,path\n");
    }
    const double *Tbc = seq.T_bc();
    const double R_bc_d[9] = {Tbc[0], Tbc[1], Tbc[2], Tbc[4], Tbc[5], Tbc[6], Tbc[8], Tbc[9], Tbc[10]};
    const double p_bc_d[3] = {Tbc[3], Tbc[7], Tbc[11]};

    EstimatorOptions eo;
    eo.kf.focal = kopt.focal;
    if (const char *e = std::getenv("E8_FEAT"))  // experiments: KLT max features, min distance px (window BA keeps its 300-point cap)
        std::sscanf(e, "%d,%f", &eo.fe.klt.max_features, &eo.fe.klt.min_distance);
    std::unique_ptr<Estimator> est;
    if (mode == "vio") est.reset(new Estimator(c, seq.T_bc(), seq.imu_rate(), eo));
    long n_kf_vio = 0;
    double sum_ba_ms = 0, sum_marg_ms = 0, sum_fe = 0;

    Frame f;
    long n = 0, n_imu = 0, n_out = 0, n_gap = 0;
    double t_prev = -1.0, dt_max = 0.0;
    while (seq.next(&f) && (max_frames <= 0 || n < max_frames)) {
        n++;
        n_imu += (long)f.imu.size();
        if (t_prev > 0 && f.t - t_prev > dt_max) dt_max = f.t - t_prev;
        t_prev = f.t;
        if (f.after_gap) {
            n_gap++;
            out.log("run_pipeline: sensor gap before %.6f\n", f.t);
        }
        if (mode == "vio") {
            const cv::Mat img = cv::imread(f.path, cv::IMREAD_GRAYSCALE);
            if (img.empty()) {
                n_noimg++;
                continue;
            }
            EstFrameOut eo_out;
            est->process(img, f.t, f.imu, &eo_out);
            for (const auto &e : est->events()) out.log("%s", e.c_str());
            est->events().clear();
            sum_fe += eo_out.t_fe_ms;
            if (eo_out.is_kf && est->state() == EstState::VIO) n_kf_vio++, sum_ba_ms += eo_out.t_ba_ms, sum_marg_ms += eo_out.t_marg_ms;
            if (eo_out.initialized_now) {
                // GT check of the accepted initialization (window after its BA): path length ratio
                // and roll / pitch (gravity direction) error at each keyframe, the worst reported
                const auto &iw = est->init_window();
                double pe = 0, pg = 0, gmax = 0;
                bool okg = true;
                for (size_t i = 0; i < iw.size() && okg; i++) {
                    GtPose ga;
                    if (!seq.gt_at(iw[i].first, &ga)) {
                        okg = false;
                        break;
                    }
                    const Pose Tg = pose_from(ga.q, ga.p);
                    double ue[3], ug[3];
                    const double ez[3] = {0, 0, 1};
                    g3::mtv(iw[i].second.R, ez, ue);
                    g3::mtv(Tg.R, ez, ug);
                    gmax = std::max(gmax, std::acos(std::min(1.0, g3::dot(ue, ug))) * 180.0 / M_PI);
                    if (i > 0) {
                        GtPose gb;
                        seq.gt_at(iw[i - 1].first, &gb);
                        const double de[3] = {iw[i].second.p[0] - iw[i - 1].second.p[0], iw[i].second.p[1] - iw[i - 1].second.p[1],
                                              iw[i].second.p[2] - iw[i - 1].second.p[2]};
                        const double dg[3] = {ga.p[0] - gb.p[0], ga.p[1] - gb.p[1], ga.p[2] - gb.p[2]};
                        pe += g3::norm(de), pg += g3::norm(dg);
                    }
                }
                if (okg) out.log("run_pipeline: init check at %.6f: scale %.3f (GT path %.2f m) gravity err max %.2f deg\n", f.t,
                                 pg > 0 ? pe / pg : 0.0, pg, gmax);
            }
            if (!eo_out.have_pose) continue;
            out.pose(f.t, eo_out.q_wb, eo_out.p);
            StatsRow r;
            r.stamp = f.t;
            r.solver_flag = 1;
            r.marg_flag = eo_out.is_kf ? 0 : 1;
            r.n_features = eo_out.ba_points;
            r.n_obs = eo_out.ba_obs;
            r.n_imu = (int)f.imu.size();
            r.prior_dim = eo_out.prior_dim;
            r.iterations = eo_out.ba_iters;
            r.termination = eo_out.ba_status;
            r.initial_cost = eo_out.ba_initial;
            r.final_cost = eo_out.ba_final;
            r.t_solver_ms = eo_out.t_ba_ms;
            r.t_marg_ms = eo_out.t_marg_ms;
            r.t_whole_ms = eo_out.t_fe_ms + eo_out.t_ba_ms + eo_out.t_marg_ms;
            r.marginalized = eo_out.marginalized ? 1 : 0;
            r.n_track = eo_out.n_track;
            for (int i = 0; i < 3; i++) r.p[i] = eo_out.p[i], r.v[i] = eo_out.v[i];
            r.health = eo_out.health;
            out.stats(r);
            n_out++;
            continue;
        }
        GtPose g;
        const bool have_gt = seq.gt_at(f.t + td, &g);
        if (mode == "oracle") {
            const cv::Mat img = cv::imread(f.path, cv::IMREAD_GRAYSCALE);
            if (img.empty()) {
                n_noimg++;
                continue;
            }
            float bg[3] = {0, 0, 0};
            if (have_gt)
                for (int i = 0; i < 3; i++) bg[i] = (float)g.bg[i];
            const int64 t0 = cv::getTickCount();
            fe.process(img, f.t, f.imu, bg, &fo);
            sum_fe_ms += 1e3 * double(cv::getTickCount() - t0) / cv::getTickFrequency();
            sum_track += (double)fo.obs.size();
            if (!have_gt) continue;
            const Pose T_wc = compose(pose_from(g.q, g.p), T_bc);
            // residuals of the current landmarks in this frame (before the KF update)
            const auto &L = km.landmarks();
            const bool lm_ready = !L.empty();
            int n_here = 0;
            for (const auto &o : fo.obs) {
                n_obs++;
                auto it = L.find(o.id);
                if (it == L.end()) continue;
                float x, y;
                if (!project_norm(T_wc, it->second.X, &x, &y)) continue;
                const float e = kopt.focal * std::sqrt((x - o.x) * (x - o.x) + (y - o.y) * (y - o.y));
                res_px.push_back(e);
                n_obs_lm++;
                n_here++;
            }
            if (lm_ready) n_frames_lm++, sum_lm += n_here;
            const KfDecision d = km.decide(fo, T_wc);
            if (d.is_kf) {
                km.add_keyframe(n, fo, T_wc);
                n_kf++;
                for (int b = 0; b < 4; b++)
                    if (d.reason & (1 << b)) kf_reason[b]++;
                // residuals at the KF right after triangulation (fit quality)
                for (const auto &o : fo.obs) {
                    auto it = km.landmarks().find(o.id);
                    if (it == km.landmarks().end()) continue;
                    float x, y;
                    if (!project_norm(T_wc, it->second.X, &x, &y)) continue;
                    res_px_kf.push_back(kopt.focal * std::sqrt((x - o.x) * (x - o.x) + (y - o.y) * (y - o.y)));
                }
            }
        }
        if (mode == "init") {
            for (const auto &smp : f.imu) ih.add(smp);
            const cv::Mat img = cv::imread(f.path, cv::IMREAD_GRAYSCALE);
            if (img.empty()) {
                n_noimg++;
                continue;
            }
            const float bg0[3] = {0, 0, 0};
            fe.process(img, f.t, f.imu, bg0, &fo);
            // rotation-only pose from the gyro (bias unknown)
            if (t_rot > 0 && ih.covers(t_rot, f.t)) {
                ImuPreint P;
                const float z[3] = {0, 0, 0};
                if (ih.preintegrate(t_rot, f.t, z, z, noise, &P, false)) {
                    double dR[9], tmp[9];
                    for (int i = 0; i < 9; i++) dR[i] = P.dR[i];
                    g3::mm(Rg, dR, tmp);
                    std::memcpy(Rg, tmp, sizeof Rg);
                }
            }
            t_rot = f.t;
            Pose Tb;
            std::memcpy(Tb.R, Rg, sizeof Rg);
            Tb.p[0] = Tb.p[1] = Tb.p[2] = 0;
            const Pose T_wc = compose(Tb, T_bc);
            const KfDecision d = km.decide(fo, T_wc);
            if (d.is_kf) {
                km.add_keyframe(n, fo, T_wc);
                n_kf++;
                const auto &W = km.window();
                if ((int)W.size() == kopt.window && (n_kf % init_every) == 0 && ih.covers(W.front().t, W.back().t)) {
                    std::vector<InitKf> ik(W.size());
                    bool ok = true;
                    GtPose gb;
                    float z[3] = {0, 0, 0};
                    const bool bg_gt = a.count("--init-bg") && a["--init-bg"] == "gt" && seq.gt_at(W.front().t, &gb);
                    if (bg_gt)
                        for (int i = 0; i < 3; i++) z[i] = (float)gb.bg[i];
                    for (size_t i = 0; i < W.size(); i++) {
                        ik[i].t = W[i].t;
                        ik[i].obs = W[i].obs;
                        if (i > 0) ok &= ih.preintegrate(W[0].t, W[i].t, z, z, noise, &ik[i].pre0, false);
                    }
                    GtPose g0, g1;
                    if (ok && seq.gt_at(W.front().t, &g0) && seq.gt_at(W.back().t, &g1)) {
                        InitOptions io;
                        io.focal = kopt.focal;
                        InitResult r;
                        const double bgl[3] = {z[0], z[1], z[2]};
                        if (bg_gt) io.estimate_bg = false;
                        const int64 c0 = cv::getTickCount();
                        vi_init_linear(ik, R_bc_d, p_bc_d, bgl, io, &r);
                        const double ms = 1e3 * double(cv::getTickCount() - c0) / cv::getTickFrequency();
                        n_try++;
                        const Pose G0p = pose_from(g0.q, g0.p);
                        double Gt[3], up[3] = {0, 0, io.g_norm}, vt[3];
                        g3::mtv(G0p.R, up, Gt);
                        g3::mtv(G0p.R, g0.v, vt);
                        double gerr = NAN, verr = NAN, scale = NAN, bgerr = NAN;
                        const double dgt[3] = {g1.p[0] - g0.p[0], g1.p[1] - g0.p[1], g1.p[2] - g0.p[2]};
                        if (r.status == 0) {
                            gerr = std::acos(std::min(1.0, g3::dot(Gt, r.G0) / (g3::norm(Gt) * g3::norm(r.G0)))) * 180.0 / M_PI;
                            const double dv[3] = {r.v0[0] - vt[0], r.v0[1] - vt[1], r.v0[2] - vt[2]};
                            verr = g3::norm(dv);
                            scale = g3::norm(r.T_wb.back().p) / std::max(1e-9, g3::norm(dgt));
                            const double db[3] = {r.bg[0] - g0.bg[0], r.bg[1] - g0.bg[1], r.bg[2] - g0.bg[2]};
                            bgerr = g3::norm(db);
                        }
                        if (icsv)
                            std::fprintf(icsv, "%.6f,%.6f,%d,%d,%d,%.3f,%.4f,%.3g,%.3f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.5f,%.5f,%.2f,%.3f\n",
                                         W.front().t, W.back().t, r.status, r.n_points, r.n_obs, r.rms_px, r.g_ratio, r.cond, gerr,
                                         verr, g3::norm(vt), scale, g3::norm(dgt), bgerr, g3::norm(g0.bg), r.bg[0], r.bg[1], r.bg[2], ms, r.path_m);
                    }
                }
            }
        }
        if (!have_gt) continue;
        out.pose(f.t, g.q, g.p);
        StatsRow r;
        r.stamp = f.t;
        r.n_imu = (int)f.imu.size();
        r.n_track = (int)fo.obs.size();
        r.n_features = (int)km.landmarks().size();
        for (int i = 0; i < 3; i++) r.p[i] = g.p[i];
        r.health = 0;
        out.stats(r);
        n_out++;
    }
    out.log("run_pipeline: %ld frames, %ld IMU samples (%.1f per frame), %ld output poses, max frame interval %.3f s, %ld gaps\n", n,
            n_imu, n ? double(n_imu) / n : 0.0, n_out, dt_max, n_gap);
    if (est)
        out.log("run_pipeline vio: %d resets, %ld keyframes in VIO, mean BA %.2f ms, marginalization %.2f ms, frontend %.2f ms per frame, "
                "%d marginalization retries\n",
                est->n_resets(), n_kf_vio, n_kf_vio ? sum_ba_ms / n_kf_vio : 0.0, n_kf_vio ? sum_marg_ms / n_kf_vio : 0.0,
                n ? sum_fe / n : 0.0, est->n_marg_retries());
    if (est) out.log("run_pipeline %s\n", est->map_summary().c_str());
    if (icsv) {
        std::fclose(icsv);
        out.log("run_pipeline init: %ld keyframes, %ld attempts\n", n_kf, n_try);
    }
    if (mode == "oracle") {
        auto frac_over = [](const std::vector<float> &v, float th) {
            if (v.empty()) return NAN;
            return (float)std::count_if(v.begin(), v.end(), [th](float x) { return x > th; }) / (float)v.size();
        };
        char buf[1024];
        std::snprintf(buf, sizeof buf,
                      "frames %ld\nno_image %ld\nkeyframes %ld\nkf_per_frame %.4f\nkf_reason_parallax %ld\nkf_reason_tracked %ld\n"
                      "kf_reason_interval %ld\ntracks_per_frame %.1f\nlandmarks_per_frame %.1f\nlm_obs_share %.3f\n"
                      "tri_accept %.3f\nres_p50_px %.3f\nres_p90_px %.3f\nres_p99_px %.3f\nres_over3_share %.4f\n"
                      "res_kf_p50_px %.3f\nres_kf_p90_px %.3f\nfrontend_ms %.2f\n",
                      n, n_noimg, n_kf, n ? double(n_kf) / n : 0.0, kf_reason[0], kf_reason[1], kf_reason[2],
                      n ? sum_track / n : 0.0, n_frames_lm ? sum_lm / n_frames_lm : 0.0, n_obs ? double(n_obs_lm) / n_obs : 0.0,
                      km.tri_attempts() ? double(km.tri_accepted()) / km.tri_attempts() : 0.0, pct(res_px, 0.5),
                      pct(res_px, 0.9), pct(res_px, 0.99), (double)frac_over(res_px, 3.0f), pct(res_px_kf, 0.5),
                      pct(res_px_kf, 0.9), n ? sum_fe_ms / n : 0.0);
        std::FILE *fp = std::fopen((a["--out"] + "/oracle.txt").c_str(), "w");
        if (fp) {
            std::fputs(buf, fp);
            std::fclose(fp);
        }
        out.log("run_pipeline oracle:\n%s", buf);
    }
    return 0;
}
