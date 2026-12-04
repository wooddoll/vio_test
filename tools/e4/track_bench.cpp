// E4 frontend tracking bench: runs the KLT tracker over an ASL sequence (EuRoC, or UZH-FPV
// converted by tools/uzh_to_asl.py) and reports track statistics per KLT starting-point mode.
//
//   track_bench --seq <dir with mav0/> --dataset euroc|uzh [--pred none|cv|gyro] [--fb 0|1]
//               [--lut 0|1] [--detector gftt|fast] [--bias gt|zero] [--max-frames N]
//               [--uzh-config configs/uzhfpv/vins] [--frames-csv out.csv]
//
// Prediction modes: none (start at the previous position), cv (constant 2D velocity of the
// track), gyro (rotation-only: unproject -> R_c1c0 from the gyro -> project, core
// vio_predict_rotation). Gyro bias: GT estimate (EuRoC gt_openvins.csv) or zero.
//
// Accuracy without ground-truth tracks: for each track continued between consecutive frames,
// the distance of its bearing to the epipolar plane of the GT relative pose, in pixels
// (angle * fx). Frame pairs with GT baseline < 5 mm are skipped (rotation only).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <opencv2/core.hpp>
#include <opencv2/imgcodecs.hpp>

#include "../../frontend/klt_tracker.h"
#include "vio/camera.h"
#include "vio/frontend.h"
#include "vio/ransac2pt.h"

namespace {

struct Pose {
    double t;
    Eigen::Quaterniond q;  // R_wb
    Eigen::Vector3d p;
    Eigen::Vector3d bg;
};

std::vector<std::string> split(const std::string &s, char d)
{
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string x;
    while (std::getline(ss, x, d)) out.push_back(x);
    return out;
}

// EuRoC sensor.yaml: plain YAML, read the few fields we need by key
bool read_euroc_cam(const std::string &path, VioCamera *cam, Eigen::Matrix4d *T_bc)
{
    std::ifstream f(path);
    if (!f) return false;
    std::string all((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    auto nums_after = [&](const std::string &key, int n) {
        std::vector<double> v;
        size_t p = all.find(key);
        if (p == std::string::npos) return v;
        p = all.find('[', p);
        const size_t e = all.find(']', p);
        for (auto &s : split(all.substr(p + 1, e - p - 1), ',')) v.push_back(std::atof(s.c_str()));
        if (static_cast<int>(v.size()) != n) v.clear();
        return v;
    };
    const auto T = nums_after("T_BS", 16), K = nums_after("intrinsics:", 4), D = nums_after("distortion_coefficients:", 4),
               S = nums_after("resolution:", 2);
    if (T.empty() || K.empty() || D.empty() || S.empty()) return false;
    *cam = VioCamera{VIO_CAM_RADTAN, (int)S[0], (int)S[1], (float)K[0], (float)K[1], (float)K[2], (float)K[3],
                     {(float)D[0], (float)D[1], (float)D[2], (float)D[3]}};
    for (int i = 0; i < 16; i++) (*T_bc)(i / 4, i % 4) = T[i];
    return true;
}

bool read_uzh_cam(const std::string &dir, VioCamera *cam, Eigen::Matrix4d *T_bc)
{
    cv::FileStorage c(dir + "/cam0_kb.yaml", cv::FileStorage::READ), m(dir + "/uzhfpv_mono_imu_config.yaml", cv::FileStorage::READ);
    if (!c.isOpened() || !m.isOpened()) return false;
    const cv::FileNode p = c["projection_parameters"];
    *cam = VioCamera{VIO_CAM_KB4, (int)c["image_width"], (int)c["image_height"], (float)p["mu"], (float)p["mv"],
                     (float)p["u0"], (float)p["v0"], {(float)p["k2"], (float)p["k3"], (float)p["k4"], (float)p["k5"]}};
    cv::Mat T;
    m["body_T_cam0"] >> T;
    if (T.rows != 4) return false;
    for (int i = 0; i < 16; i++) (*T_bc)(i / 4, i % 4) = T.at<double>(i / 4, i % 4);
    return true;
}

std::vector<Pose> read_gt(const std::string &seq, bool euroc)
{
    std::vector<Pose> g;
    std::ifstream f(euroc ? seq + "/gt_openvins.csv" : seq + "/gt.txt");
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        auto v = euroc ? split(line, ',') : split(line, ' ');
        if (v.size() < 8) continue;
        Pose p;
        if (euroc) {
            p.t = std::atof(v[0].c_str()) * 1e-9;
            p.p = {std::atof(v[1].c_str()), std::atof(v[2].c_str()), std::atof(v[3].c_str())};
            p.q = Eigen::Quaterniond(std::atof(v[4].c_str()), std::atof(v[5].c_str()), std::atof(v[6].c_str()),
                                     std::atof(v[7].c_str()));
            p.bg = v.size() >= 14 ? Eigen::Vector3d(std::atof(v[11].c_str()), std::atof(v[12].c_str()), std::atof(v[13].c_str()))
                                  : Eigen::Vector3d::Zero();
        } else {  // TUM: t x y z qx qy qz qw
            p.t = std::atof(v[0].c_str());
            p.p = {std::atof(v[1].c_str()), std::atof(v[2].c_str()), std::atof(v[3].c_str())};
            p.q = Eigen::Quaterniond(std::atof(v[7].c_str()), std::atof(v[4].c_str()), std::atof(v[5].c_str()),
                                     std::atof(v[6].c_str()));
            p.bg.setZero();
        }
        p.q.normalize();
        g.push_back(p);
    }
    return g;
}

bool gt_at(const std::vector<Pose> &g, double t, Pose *out)
{
    if (g.size() < 2 || t < g.front().t || t > g.back().t) return false;
    auto it = std::lower_bound(g.begin(), g.end(), t, [](const Pose &p, double x) { return p.t < x; });
    if (it == g.begin()) it++;
    const Pose &b = *it, &a = *(it - 1);
    if (b.t - a.t > 0.06) return false;  // gap in the GT (gt_openvins is 20 Hz: 0.0500001 s steps; was 0.05, which left only about 10% of the frames in the epi metrics)
    const double s = (t - a.t) / (b.t - a.t);
    out->t = t;
    out->p = a.p + s * (b.p - a.p);
    out->q = a.q.slerp(s, b.q);
    out->bg = a.bg + s * (b.bg - a.bg);
    return true;
}

struct Imu {
    double t;
    float w[3];
};

double pct(std::vector<int> v, double q)
{
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, static_cast<size_t>(q * v.size()))];
}
}  // namespace

int main(int argc, char **argv)
{
    std::map<std::string, std::string> a = {{"--pred", "gyro"}, {"--fb", "1"}, {"--lut", "1"}, {"--detector", "gftt"},
                                            {"--bias", "gt"}, {"--max-frames", "0"}, {"--dataset", "euroc"},
                                            {"--uzh-config", "configs/uzhfpv/vins"}, {"--r2", "0"}};
    for (int i = 1; i + 1 < argc; i += 2) a[argv[i]] = argv[i + 1];
    if (!a.count("--seq")) {
        std::fprintf(stderr, "usage: track_bench --seq DIR --dataset euroc|uzh [--pred none|cv|gyro] ...\n");
        return 2;
    }
    const std::string seq = a["--seq"];
    const bool euroc = a["--dataset"] == "euroc";
    VioCamera cam;
    Eigen::Matrix4d T_bc = Eigen::Matrix4d::Identity();
    if (!(euroc ? read_euroc_cam(seq + "/mav0/cam0/sensor.yaml", &cam, &T_bc) : read_uzh_cam(a["--uzh-config"], &cam, &T_bc))) {
        std::fprintf(stderr, "cannot read camera calibration\n");
        return 1;
    }
    const Eigen::Matrix3d R_bc = T_bc.topLeftCorner<3, 3>();
    float Rbc[9];
    for (int i = 0; i < 9; i++) Rbc[i] = static_cast<float>(R_bc(i / 3, i % 3));

    // images and IMU
    std::vector<std::pair<double, std::string>> frames;
    {
        std::ifstream f(seq + "/mav0/cam0/data.csv");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto v = split(line, ',');
            if (v.size() < 2) continue;
            std::string name = v[1];
            name.erase(std::remove_if(name.begin(), name.end(), ::isspace), name.end());
            frames.push_back({std::atof(v[0].c_str()) * 1e-9, seq + "/mav0/cam0/data/" + name});
        }
    }
    std::vector<Imu> imu;
    {
        std::ifstream f(seq + "/mav0/imu0/data.csv");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto v = split(line, ',');
            if (v.size() < 4) continue;
            imu.push_back({std::atof(v[0].c_str()) * 1e-9,
                           {(float)std::atof(v[1].c_str()), (float)std::atof(v[2].c_str()), (float)std::atof(v[3].c_str())}});
        }
    }
    const std::vector<Pose> gt = read_gt(seq, euroc);
    const int max_frames = std::atoi(a["--max-frames"].c_str());
    const std::string pred = a["--pred"];

    vio::KltOptions ko;
    ko.fb_check = a["--fb"] == "1";
    if (a.count("--levels")) ko.levels = std::atoi(a["--levels"].c_str());  // pyramid levels above the base
    if (a.count("--win")) ko.win = std::atoi(a["--win"].c_str());
    if (a.count("--fb-thr")) ko.fb_thresh = (float)std::atof(a["--fb-thr"].c_str());
    if (a.count("--fb-levels")) ko.fb_levels = std::atoi(a["--fb-levels"].c_str());  // VINS: 1
    ko.detector = a["--detector"] == "fast" ? 1 : 0;
    vio::KltTracker trk(ko);
    VioHistLut lut;
    vio_histlut_init(&lut);

    std::FILE *fcsv = a.count("--frames-csv") ? std::fopen(a["--frames-csv"].c_str(), "w") : nullptr;
    if (fcsv) std::fprintf(fcsv, "t,tracked_in,lk_fail,fb_reject,border,survived,detected,epi_n,epi_out2,pred_ok\n");

    std::vector<int> died;
    long n_frames = 0, sum_tracks = 0, sum_in = 0, sum_fail = 0, sum_fb = 0, sum_border = 0, sum_det = 0, sum_lk = 0;
    long sum_r2 = 0, r2_frames = 0, r2_rot = 0;
    long epi_n = 0, epi_out1 = 0, epi_out2 = 0, epi_out5 = 0, pred_n = 0, pred_ok = 0, low_frames = 0;
    std::vector<double> epi_err;
    // FB distance histogram (all continued tracks) and, on EuRoC, the GT epipolar error per bin.
    // Measured on the FB candidates (every LK success before the FB decision), so the tracking
    // itself runs with the normal threshold.
    static const double fb_edges[] = {0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 1e30};
    const int NB = 11;  // + 1 bin for backward LK failure
    long fb_cnt[NB + 1] = {0}, fb_en[NB + 1] = {0}, fb_e1[NB + 1] = {0}, fb_e2[NB + 1] = {0}, fb_e5[NB + 1] = {0};
    std::vector<float> fb_all;
    auto fb_bin = [&](float d) {
        if (!std::isfinite(d)) return NB;
        int b = 0;
        while (b < NB - 1 && d > fb_edges[b]) b++;
        return b;
    };
    double prev_t = -1.0;
    for (size_t k = 0; k < frames.size() && (max_frames <= 0 || static_cast<int>(k) < max_frames); k++) {
        cv::Mat raw = cv::imread(frames[k].second, cv::IMREAD_GRAYSCALE);
        if (raw.empty()) continue;
        cv::Mat img = raw;
        if (a["--lut"] == "1") {
            img = cv::Mat(raw.size(), CV_8U);
            vio_histlut_apply(&lut, raw.data, raw.cols, raw.rows, (int)raw.step, img.data, (int)img.step, 0.5f);
        }
        const double t = frames[k].first;
        // starting points
        std::vector<cv::Point2f> start = trk.points();
        const auto &cur = trk.points();
        const auto &prv = trk.prev_points();
        const auto &age = trk.ages();
        int frame_pred_ok = 0;
        float Rc[9];
        bool have_rc = false;
        if (pred == "cv") {
            for (size_t i = 0; i < cur.size(); i++)
                if (age[i] > 1) start[i] = cur[i] + (cur[i] - prv[i]);
        } else if (pred == "gyro" && prev_t > 0 && !cur.empty()) {
            // gyro samples covering [prev_t, t], times relative to prev_t
            std::vector<float> ts;
            std::vector<float> ws;
            auto it = std::upper_bound(imu.begin(), imu.end(), prev_t, [](double x, const Imu &m) { return x < m.t; });
            if (it != imu.begin()) it--;
            for (; it != imu.end(); ++it) {
                ts.push_back(static_cast<float>(it->t - prev_t));
                ws.insert(ws.end(), it->w, it->w + 3);
                if (it->t >= t) break;
            }
            float bg[3] = {0, 0, 0};
            Pose gp;
            if (a["--bias"] == "gt" && gt_at(gt, prev_t, &gp))
                for (int i = 0; i < 3; i++) bg[i] = static_cast<float>(gp.bg[i]);
            float Rb[9];
            if (vio_gyro_rotation((int)ts.size(), ts.data(), (const float(*)[3])ws.data(), bg, (float)(t - prev_t), Rb)) {
                vio_cam_rotation(Rb, Rbc, Rc);
                have_rc = true;
                const int n = static_cast<int>(cur.size());
                std::vector<float> u0(n), v0(n), u1(n), v1(n);
                std::vector<unsigned char> ok(n);
                for (int i = 0; i < n; i++) u0[i] = cur[i].x, v0[i] = cur[i].y;
                vio_predict_rotation(&cam, Rc, n, u0.data(), v0.data(), 2.0f * ko.win, u1.data(), v1.data(), ok.data());
                for (int i = 0; i < n; i++) {
                    start[i] = cv::Point2f(u1[i], v1[i]);
                    frame_pred_ok += ok[i];
                }
                pred_n += n;
                pred_ok += frame_pred_ok;
            }
        }
        vio::KltFrameStats st;
        trk.process(img, pred == "none" ? nullptr : &start, &st, &died);
        // gyro-compensated 2-point RANSAC on the continued tracks (needs the gyro rotation)
        int frame_r2 = 0;
        if (a["--r2"] == "1" && have_rc) {
            const auto &P = trk.points(), &Q = trk.prev_points();
            const auto &A = trk.ages();
            std::vector<int> idx;
            std::vector<float> b0, b1;
            for (size_t i = 0; i < P.size(); i++) {
                if (A[i] < 2) continue;
                float f0[3], f1[3];
                const float q0[2] = {Q[i].x, Q[i].y}, q1[2] = {P[i].x, P[i].y};
                if (!vio_cam_unproject(&cam, q0, f0) || !vio_cam_unproject(&cam, q1, f1)) continue;
                idx.push_back((int)i);
                b0.insert(b0.end(), f0, f0 + 3);
                b1.insert(b1.end(), f1, f1 + 3);
            }
            R2Options ro;
            vio_r2_default_options(&ro, cam.fx);
            ro.seed = 12345u + (unsigned)k;
            std::vector<unsigned char> inl(idx.size());
            float tdir[3];
            R2Report rr;
            if (idx.size() >= 8 && vio_ransac_2pt((int)idx.size(), (const float(*)[3])b0.data(), (const float(*)[3])b1.data(),
                                                  Rc, inl.data(), tdir, &ro, &rr) == 0) {
                std::vector<unsigned char> keep(P.size(), 1);
                for (size_t j = 0; j < idx.size(); j++) keep[idx[j]] = inl[j];
                frame_r2 = trk.reject(keep, &died);
                sum_r2 += frame_r2;
                r2_frames++;
                r2_rot += rr.rotation_only;
            }
        }
        // FB distance of every LK success before the FB decision (FB rejects included), and on EuRoC
        // its GT epipolar error, so the threshold can be judged against an independent error.
        if (ko.fb_check) {
            const auto &CP = trk.cand_prev(), &CN = trk.cand_next();
            const auto &CF = trk.cand_fb();
            const auto &CA = trk.cand_age();
            Pose h0, h1;
            const bool have = euroc && prev_t > 0 && gt_at(gt, prev_t, &h0) && gt_at(gt, t, &h1);
            Eigen::Matrix3d R01c;
            Eigen::Vector3d t01c;
            if (have) {
                const Eigen::Matrix3d Rw0 = h0.q.toRotationMatrix() * R_bc, Rw1 = h1.q.toRotationMatrix() * R_bc;
                const Eigen::Vector3d p0 = h0.p + h0.q * T_bc.topRightCorner<3, 1>(), p1 = h1.p + h1.q * T_bc.topRightCorner<3, 1>();
                R01c = Rw0.transpose() * Rw1;
                t01c = Rw0.transpose() * (p1 - p0);
            }
            for (size_t i = 0; i < CF.size(); i++) {
                const int b = fb_bin(CF[i]);
                fb_cnt[b]++;
                if (std::isfinite(CF[i])) fb_all.push_back(CF[i]);
                if (!have || t01c.norm() <= 0.005 || CA[i] < 2) continue;
                float f0[3], f1[3];
                const float q0[2] = {CP[i].x, CP[i].y}, q1[2] = {CN[i].x, CN[i].y};
                if (!vio_cam_unproject(&cam, q0, f0) || !vio_cam_unproject(&cam, q1, f1)) continue;
                const Eigen::Vector3d b0(f0[0], f0[1], f0[2]), b1(f1[0], f1[1], f1[2]);
                const Eigen::Vector3d nrm = t01c.cross(R01c * b1);
                if (nrm.norm() < 1e-9) continue;
                const double e = std::asin(std::min(1.0, std::fabs(b0.dot(nrm)) / nrm.norm())) * cam.fx;
                fb_en[b]++, fb_e1[b] += e > 1.0, fb_e2[b] += e > 2.0, fb_e5[b] += e > 5.0;
            }
        }
        // epipolar check of continued tracks against the GT relative pose. EuRoC only: the UZH-FPV
        // GT orientation is an estimate, not reliable (UZH is judged by ATE only), so epi_* stay empty
        Pose g0, g1;
        int fe = 0, fo2 = 0;
        if (euroc && prev_t > 0 && gt_at(gt, prev_t, &g0) && gt_at(gt, t, &g1)) {
            const Eigen::Matrix3d Rw0 = g0.q.toRotationMatrix() * R_bc, Rw1 = g1.q.toRotationMatrix() * R_bc;
            const Eigen::Vector3d p0 = g0.p + g0.q * T_bc.topRightCorner<3, 1>(), p1 = g1.p + g1.q * T_bc.topRightCorner<3, 1>();
            const Eigen::Matrix3d R01 = Rw0.transpose() * Rw1;
            const Eigen::Vector3d t01 = Rw0.transpose() * (p1 - p0);
            if (t01.norm() > 0.005) {
                const auto &P = trk.points(), &Q = trk.prev_points();
                const auto &A = trk.ages();
                for (size_t i = 0; i < P.size(); i++) {
                    if (A[i] < 2) continue;
                    float f0[3], f1[3];
                    const float q0[2] = {Q[i].x, Q[i].y}, q1[2] = {P[i].x, P[i].y};
                    if (!vio_cam_unproject(&cam, q0, f0) || !vio_cam_unproject(&cam, q1, f1)) continue;
                    const Eigen::Vector3d b0(f0[0], f0[1], f0[2]), b1(f1[0], f1[1], f1[2]);
                    const Eigen::Vector3d nrm = t01.cross(R01 * b1);
                    if (nrm.norm() < 1e-9) continue;
                    const double e = std::asin(std::min(1.0, std::fabs(b0.dot(nrm)) / nrm.norm())) * cam.fx;
                    epi_err.push_back(e);
                    epi_n++;
                    fe++;
                    epi_out1 += e > 1.0;
                    epi_out2 += e > 2.0;
                    epi_out5 += e > 5.0;
                    fo2 += e > 2.0;
                }
            }
        }
        n_frames++;
        sum_tracks += static_cast<long>(trk.points().size());
        sum_in += st.tracked_in;
        sum_fail += st.lk_fail;
        sum_fb += st.fb_reject;
        sum_border += st.border;
        sum_det += st.detected;
        sum_lk += st.lk_points;
        low_frames += st.survived < 50;
        if (fcsv)
            std::fprintf(fcsv, "%.6f,%d,%d,%d,%d,%d,%d,%d,%d,%d\n", t, st.tracked_in, st.lk_fail, st.fb_reject, st.border,
                         st.survived, st.detected, fe, fo2, frame_pred_ok);
        prev_t = t;
    }
    for (int x : trk.ages()) died.push_back(x);  // survivors at the end
    if (fcsv) std::fclose(fcsv);
    std::sort(epi_err.begin(), epi_err.end());
    const double med = epi_err.empty() ? 0 : epi_err[epi_err.size() / 2];
    long ge10 = 0;
    double mean_len = 0;
    for (int x : died) {
        ge10 += x >= 10;
        mean_len += x;
    }
    mean_len = died.empty() ? 0 : mean_len / died.size();
    const double fin = sum_in > 0 ? double(sum_in) : 1.0;
    std::printf("frames=%ld tracks_per_frame=%.1f track_len_mean=%.2f track_len_p50=%.0f track_len_p90=%.0f "
                "len_ge10=%.3f lost_per_frame=%.2f lk_fail=%.4f fb_reject=%.4f border=%.4f new_per_frame=%.2f "
                "low_frames=%ld epi_n=%ld epi_med_px=%.3f epi_gt1=%.4f epi_gt2=%.4f epi_gt5=%.4f pred_ok=%.3f "
                "lk_points_per_frame=%.1f r2_reject=%.4f r2_rot_frames=%.3f\n",
                n_frames, double(sum_tracks) / n_frames, mean_len, pct(died, 0.5), pct(died, 0.9),
                died.empty() ? 0.0 : double(ge10) / died.size(), double(sum_fail + sum_fb + sum_border) / n_frames,
                sum_fail / fin, sum_fb / fin, sum_border / fin, double(sum_det) / n_frames, low_frames, epi_n, med,
                epi_n ? double(epi_out1) / epi_n : 0.0, epi_n ? double(epi_out2) / epi_n : 0.0,
                epi_n ? double(epi_out5) / epi_n : 0.0, pred_n ? double(pred_ok) / pred_n : 0.0,
                double(sum_lk) / n_frames, sum_r2 / fin, r2_frames ? double(r2_rot) / r2_frames : 0.0);
    if (!fb_all.empty()) {
        std::sort(fb_all.begin(), fb_all.end());
        auto q = [&](double p) { return fb_all[std::min(fb_all.size() - 1, size_t(p * fb_all.size()))]; };
        long tot = 0;
        for (int b = 0; b <= NB; b++) tot += fb_cnt[b];
        std::printf("fb_dist p50=%.3f p90=%.3f p95=%.3f p99=%.3f mean=%.3f back_fail=%.4f\n", q(0.5), q(0.9), q(0.95),
                    q(0.99), std::accumulate(fb_all.begin(), fb_all.end(), 0.0) / fb_all.size(),
                    tot ? double(fb_cnt[NB]) / tot : 0.0);
        std::printf("fb_bin upper  share  epi_n  epi_gt1  epi_gt2  epi_gt5\n");
        for (int b = 0; b <= NB; b++)
            std::printf("fb_bin %s %.4f %ld %.4f %.4f %.4f\n",
                        b == NB ? "fail" : (b == NB - 1 ? "inf" : cv::format("%.2f", fb_edges[b]).c_str()),
                        tot ? double(fb_cnt[b]) / tot : 0.0, fb_en[b], fb_en[b] ? double(fb_e1[b]) / fb_en[b] : 0.0,
                        fb_en[b] ? double(fb_e2[b]) / fb_en[b] : 0.0, fb_en[b] ? double(fb_e5[b]) / fb_en[b] : 0.0);
    }
    return 0;
}
