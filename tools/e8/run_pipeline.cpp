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
// Output: <run dir>/traj.txt, vins_stats.csv, vins.log (pipeline/output.h).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#include <opencv2/imgcodecs.hpp>

#include "dataset.h"
#include "frontend.h"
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
    if (mode != "gt" && mode != "oracle") {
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
    KeyframeManager km(kopt);
    const Pose T_bc = pose_from_T(seq.T_bc());
    std::vector<float> res_px, res_px_kf;  // landmark reprojection residuals under GT (all frames / KFs)
    long n_kf = 0, n_obs = 0, n_obs_lm = 0, n_frames_lm = 0, kf_reason[4] = {0, 0, 0, 0}, n_noimg = 0;
    double sum_track = 0, sum_lm = 0, sum_fe_ms = 0;
    FrameObs fo;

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
