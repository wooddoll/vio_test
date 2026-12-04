// E7 relocalization bench on EuRoC (1b: keyframe map + descriptors -> gravity-aligned PnP).
//
//   reloc_bench --map SEQ_DIR [--map-range 0,1] --query SEQ_DIR [--query-range 0,1] [--q-step 20]
//               [--kf-dist 0.3] [--kf-ang 15] [--topk 3] [--nfeat 1000] [--up imu|gt|gyro:T]
//               [--min-par 1] [--nbr 2] [--views 2] [--csv out.csv]
//
// Map: keyframes of the map sequence placed on its ground-truth trajectory (gt_openvins.csv; the
// raw mav0 GT is not used), every --kf-dist m or --kf-ang deg. Each keyframe keeps its ORB
// keypoints (OpenCV, --nfeat per image, 32-byte descriptors) and, where possible, a 3D point:
// matched to the keyframes within +-nbr (Hamming ratio test, epipolar check with the GT relative
// pose, parallax > --min-par deg), triangulated, kept if it reprojects within 2 px in both views
// and, with --views 3, also in a third keyframe. The map stands in for what the VIO would store;
// GT poses keep the bench about relocalization only.
//
// Query: frames of the query sequence every --q-step frames. ORB on the image, the --topk
// keyframes with the most ratio-test matches (on the 300 strongest query keypoints) are
// candidates. Each candidate with its neighbours (k-2..k+2) is one local map, solved on its own;
// accepted poses of different candidates must agree (else rejected as ambiguous). Solvers:
// vio_pnp_ransac_up with the gravity direction from the raw accelerometer (mean over the last
// 0.2 s, --up imu), from GT (--up gt), or from the GT attitude T s earlier propagated with the raw
// gyro and the GT bias snapshot (--up gyro:T, what a VIO has after losing tracking), and
// vio_pnp_ransac (6-DoF P3P) for comparison. Judged against the query's GT pose: accepted with
// error > 0.3 m or > 5 deg is a wrong accept. The CSV has the world-frame rotation error vector
// (up_rx..rz, deg) and position error (up_dx..dz) of the 2-point pose.
//
// Same room (MH_*, V1_*, V2_*): the sequences of one room share the GT frame only up to a small
// rotation (V1 cross-session yaw about 2 deg), and the MH GT orientation is not measured (Leica
// position only; it drifts by a few deg within MH_01), so rotation errors of a few deg there
// are GT, not relocalization (reports/E7.md).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <opencv2/core.hpp>
#include <opencv2/features2d.hpp>
#include <opencv2/imgcodecs.hpp>

#include "vio/arena.h"
#include "vio/camera.h"
#include "vio/hamming.h"
#include "vio/pnp.h"

namespace {

struct Pose {
    double t;
    Eigen::Quaterniond q;  // R_wb
    Eigen::Vector3d p;
    Eigen::Vector3d bg = Eigen::Vector3d::Zero();  // gyro bias (gt_openvins columns bw)
};

std::vector<std::string> split(const std::string &s, char d)
{
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string x;
    while (std::getline(ss, x, d)) out.push_back(x);
    return out;
}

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

std::vector<Pose> read_gt(const std::string &seq)
{
    std::vector<Pose> g;
    std::ifstream f(seq + "/gt_openvins.csv");
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        auto v = split(line, ',');
        if (v.size() < 8) continue;
        Pose p;
        p.t = std::atof(v[0].c_str()) * 1e-9;
        p.p = {std::atof(v[1].c_str()), std::atof(v[2].c_str()), std::atof(v[3].c_str())};
        p.q = Eigen::Quaterniond(std::atof(v[4].c_str()), std::atof(v[5].c_str()), std::atof(v[6].c_str()),
                                 std::atof(v[7].c_str()));
        p.q.normalize();
        if (v.size() >= 14) p.bg = Eigen::Vector3d(std::atof(v[11].c_str()), std::atof(v[12].c_str()), std::atof(v[13].c_str()));
        g.push_back(p);
    }
    return g;
}

// TUM trajectory "t x y z qx qy qz qw" (VIO output: body pose in the VIO world, z up)
std::vector<Pose> read_tum(const std::string &path)
{
    std::vector<Pose> g;
    std::ifstream f(path);
    double t, x, y, z, qx, qy, qz, qw;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (std::sscanf(line.c_str(), "%lf %lf %lf %lf %lf %lf %lf %lf", &t, &x, &y, &z, &qx, &qy, &qz, &qw) != 8) continue;
        Pose p;
        p.t = t;
        p.p = {x, y, z};
        p.q = Eigen::Quaterniond(qw, qx, qy, qz).normalized();
        g.push_back(p);
    }
    return g;
}

bool gt_at(const std::vector<Pose> &g, double t, Pose *out, double max_gap = 0.06)
{
    if (g.size() < 2 || t < g.front().t || t > g.back().t) return false;
    auto it = std::lower_bound(g.begin(), g.end(), t, [](const Pose &p, double x) { return p.t < x; });
    if (it == g.begin()) it++;
    const Pose &b = *it, &a = *(it - 1);
    if (b.t - a.t > max_gap) return false;  // gap in the GT (gt_openvins is 20 Hz: 0.0500001 s steps)
    const double s = (t - a.t) / (b.t - a.t);
    out->t = t;
    out->p = a.p + s * (b.p - a.p);
    out->q = a.q.slerp(s, b.q);
    out->bg = a.bg + s * (b.bg - a.bg);
    return true;
}

struct Frames {
    std::vector<std::pair<double, std::string>> img;
    std::vector<std::pair<double, Eigen::Vector3d>> acc, gyr;
};

Frames read_frames(const std::string &seq)
{
    Frames F;
    std::ifstream f(seq + "/mav0/cam0/data.csv");
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        auto v = split(line, ',');
        if (v.size() < 2) continue;
        std::string name = v[1];
        name.erase(std::remove_if(name.begin(), name.end(), ::isspace), name.end());
        F.img.push_back({std::atof(v[0].c_str()) * 1e-9, seq + "/mav0/cam0/data/" + name});
    }
    std::ifstream fi(seq + "/mav0/imu0/data.csv");
    while (std::getline(fi, line)) {
        if (line.empty() || line[0] == '#') continue;
        auto v = split(line, ',');
        if (v.size() < 7) continue;
        F.acc.push_back({std::atof(v[0].c_str()) * 1e-9,
                         Eigen::Vector3d(std::atof(v[4].c_str()), std::atof(v[5].c_str()), std::atof(v[6].c_str()))});
        F.gyr.push_back({std::atof(v[0].c_str()) * 1e-9,
                         Eigen::Vector3d(std::atof(v[1].c_str()), std::atof(v[2].c_str()), std::atof(v[3].c_str()))});
    }
    return F;
}

struct Kf {
    double t;
    Eigen::Matrix3d R_wc;
    Eigen::Vector3d p_wc;
    std::vector<cv::KeyPoint> kp;
    cv::Mat desc;                       // n x 32, CV_8U
    std::vector<Eigen::Vector3d> b;     // unit bearings (camera)
    std::vector<Eigen::Vector3d> X;     // world point (valid if par > 0)
    std::vector<double> par;            // parallax of the triangulation, deg (0 = none)
};

void cam_pose(const Pose &g, const Eigen::Matrix4d &T_bc, Eigen::Matrix3d *R_wc, Eigen::Vector3d *p_wc)
{
    *R_wc = g.q.toRotationMatrix() * T_bc.topLeftCorner<3, 3>();
    *p_wc = g.p + g.q * T_bc.topRightCorner<3, 1>();
}

bool bearing(const VioCamera &cam, const cv::Point2f &pt, Eigen::Vector3d *b)
{
    const float uv[2] = {pt.x, pt.y};
    float f[3];
    if (!vio_cam_unproject(&cam, uv, f)) return false;
    *b = Eigen::Vector3d(f[0], f[1], f[2]).normalized();
    return true;
}

double rot_deg(const Eigen::Matrix3d &A, const Eigen::Matrix3d &B)
{
    const double c = std::max(-1.0, std::min(1.0, ((A.transpose() * B).trace() - 1.0) / 2.0));
    return std::acos(c) * 180.0 / M_PI;
}

// pair (k, j): match k's descriptors to j's, triangulate in k with the GT relative pose
void triangulate_pair(Kf &K, const Kf &J, double fx, double min_par)
{
    const int nq = K.desc.rows, nt = J.desc.rows;
    if (nq == 0 || nt == 0) return;
    std::vector<int> best(nq), d1(nq), d2(nq);
    vio_match_nn2(nq, K.desc.ptr<uint8_t>(), nt, J.desc.ptr<uint8_t>(), best.data(), d1.data(), d2.data());
    const Eigen::Matrix3d R = K.R_wc.transpose() * J.R_wc;        // j -> k
    const Eigen::Vector3d t = K.R_wc.transpose() * (J.p_wc - K.p_wc);  // centre of j in k
    if (t.norm() < 0.05) return;
    for (int i = 0; i < nq; i++) {
        const int j = best[i];
        if (j < 0 || d1[i] > 64 || d1[i] >= 0.8 * d2[i]) continue;
        const Eigen::Vector3d b1 = K.b[i], b2 = R * J.b[j];
        const Eigen::Vector3d n = t.cross(b2);
        if (n.norm() < 1e-9) continue;
        if (std::fabs(b1.dot(n)) / n.norm() * fx > 2.0) continue;  // epipolar (sine of the angle to the plane)
        const double par = std::acos(std::max(-1.0, std::min(1.0, b1.dot(b2)))) * 180.0 / M_PI;
        if (par < min_par || par <= K.par[i]) continue;
        // midpoint: l1 b1 - l2 b2 = t (least squares)
        Eigen::Matrix<double, 3, 2> A;
        A.col(0) = b1;
        A.col(1) = -b2;
        const Eigen::Vector2d l = (A.transpose() * A).ldlt().solve(A.transpose() * t);
        if (l(0) < 0.2 || l(0) > 30.0 || l(1) < 0.2) continue;
        const Eigen::Vector3d Pk = 0.5 * (l(0) * b1 + (t + l(1) * b2));
        const Eigen::Vector3d Pj = R.transpose() * (Pk - t);
        const double e1 = std::acos(std::min(1.0, Pk.normalized().dot(b1))) * fx;
        const double e2 = std::acos(std::min(1.0, Pj.normalized().dot(J.b[j]))) * fx;
        if (e1 > 2.0 || e2 > 2.0) continue;
        K.X[i] = K.p_wc + K.R_wc * Pk;
        K.par[i] = par;
    }
}

}  // namespace

int main(int argc, char **argv)
{
    std::map<std::string, std::string> a = {{"--map-range", "0,1"}, {"--query-range", "0,1"}, {"--q-step", "20"},
                                            {"--kf-dist", "0.3"}, {"--kf-ang", "15"}, {"--topk", "3"},
                                            {"--up", "imu"}, {"--nfeat", "1000"}};
    for (int i = 1; i + 1 < argc; i += 2) a[argv[i]] = argv[i + 1];
    if (!a.count("--map") || !a.count("--query")) {
        std::fprintf(stderr, "usage: reloc_bench --map SEQ --query SEQ [options]\n");
        return 2;
    }
    VioCamera cam;
    Eigen::Matrix4d T_bc = Eigen::Matrix4d::Identity();
    if (!read_euroc_cam(a["--map"] + "/mav0/cam0/sensor.yaml", &cam, &T_bc)) {
        std::fprintf(stderr, "cannot read camera\n");
        return 1;
    }
    const Eigen::Matrix3d R_bc = T_bc.topLeftCorner<3, 3>();
    auto range = [](const std::string &s) {
        double lo = 0, hi = 1;
        std::sscanf(s.c_str(), "%lf,%lf", &lo, &hi);
        return std::make_pair(lo, hi);
    };
    const auto mr = range(a["--map-range"]), qr = range(a["--query-range"]);
    const double kf_dist = std::atof(a["--kf-dist"].c_str()), kf_ang = std::atof(a["--kf-ang"].c_str());
    const int q_step = std::atoi(a["--q-step"].c_str()), topk = std::atoi(a["--topk"].c_str());
    const bool up_gt = a["--up"] == "gt";
    // --up gyro:T  attitude T s before the query from GT, gyro-propagated to the query
    const double up_gyro = a["--up"].rfind("gyro:", 0) == 0 ? std::atof(a["--up"].c_str() + 5) : 0.0;
    const double min_par = a.count("--min-par") ? std::atof(a["--min-par"].c_str()) : 1.0;
    const int nbr = a.count("--nbr") ? std::atoi(a["--nbr"].c_str()) : 2;
    const int views = a.count("--views") ? std::atoi(a["--views"].c_str()) : 2;
    // kidnapped evaluation: map keyframe poses from a VIO trajectory (instead of GT) within
    // --map-time T0,T1 (absolute s); query up_c from a VIO trajectory within --query-time. Errors
    // against GT are then not in the map frame: only accept / reject is tallied, the CSV carries
    // the solved pose and the query's VIO pose (tools/e7/kidnap_eval.py)
    const bool map_traj = a.count("--map-traj") > 0, query_traj = a.count("--query-traj") > 0;
    const double traj_gap = 0.25;  // VIO output is ~10 Hz
    auto trange = [&](const char *k) {
        double lo = -1e18, hi = 1e18;
        if (a.count(k)) std::sscanf(a[k].c_str(), "%lf,%lf", &lo, &hi);
        return std::make_pair(lo, hi);
    };
    const auto mt = trange("--map-time"), qt = trange("--query-time");
    cv::Ptr<cv::ORB> orb = cv::ORB::create(std::atoi(a["--nfeat"].c_str()));

    // ---- map ----
    const std::vector<Pose> gm = map_traj ? read_tum(a["--map-traj"]) : read_gt(a["--map"]);
    const Frames fm = read_frames(a["--map"]);
    std::vector<Kf> kfs;
    {
        const size_t i0 = size_t(mr.first * fm.img.size()), i1 = size_t(mr.second * fm.img.size());
        for (size_t i = i0; i < i1 && i < fm.img.size(); i++) {
            Pose g;
            if (fm.img[i].first < mt.first || fm.img[i].first > mt.second) continue;
            if (!gt_at(gm, fm.img[i].first, &g, map_traj ? traj_gap : 0.06)) continue;
            Kf k;
            k.t = fm.img[i].first;
            cam_pose(g, T_bc, &k.R_wc, &k.p_wc);
            if (!kfs.empty()) {
                const Kf &l = kfs.back();
                if ((k.p_wc - l.p_wc).norm() < kf_dist && rot_deg(k.R_wc, l.R_wc) < kf_ang) continue;
            }
            cv::Mat img = cv::imread(fm.img[i].second, cv::IMREAD_GRAYSCALE);
            if (img.empty()) continue;
            orb->detectAndCompute(img, cv::noArray(), k.kp, k.desc);
            const int n = (int)k.kp.size();
            k.b.assign(n, Eigen::Vector3d::Zero());  // zero bearing (unprojection failed) never triangulates
            k.X.assign(n, Eigen::Vector3d::Zero());
            k.par.assign(n, 0.0);
            for (int j = 0; j < n; j++)
                if (!bearing(cam, k.kp[j].pt, &k.b[j])) k.b[j].setZero();
            kfs.push_back(std::move(k));
        }
        for (size_t k = 0; k < kfs.size(); k++)
            for (int d = -nbr; d <= nbr; d++) {
                const long j = (long)k + d;
                if (d != 0 && j >= 0 && j < (long)kfs.size()) triangulate_pair(kfs[k], kfs[j], cam.fx, min_par);
            }
        // multi-view check: a point must also reproject within 2 px onto a matching keypoint of a
        // third keyframe (two views fix it, the third tests it); else it is dropped
        if (views >= 3)
            for (size_t k = 0; k < kfs.size(); k++) {
                Kf &K = kfs[k];
                std::vector<int> conf(K.par.size(), 0);
                for (int d = -nbr; d <= nbr; d++) {
                    const long j = (long)k + d;
                    if (d == 0 || j < 0 || j >= (long)kfs.size()) continue;
                    const Kf &J = kfs[j];
                    const int nq = K.desc.rows, nt = J.desc.rows;
                    if (!nq || !nt) continue;
                    std::vector<int> best(nq), d1(nq), d2(nq);
                    vio_match_nn2(nq, K.desc.ptr<uint8_t>(), nt, J.desc.ptr<uint8_t>(), best.data(), d1.data(), d2.data());
                    for (int i = 0; i < nq; i++) {
                        if (K.par[i] <= 0 || best[i] < 0 || d1[i] > 64 || d1[i] >= 0.8 * d2[i]) continue;
                        const Eigen::Vector3d Pj = J.R_wc.transpose() * (K.X[i] - J.p_wc);
                        if (Pj.z() <= 0.1) continue;
                        const double e = std::acos(std::min(1.0, Pj.normalized().dot(J.b[best[i]]))) * cam.fx;
                        conf[i] += e < 2.0;
                    }
                }
                for (size_t i = 0; i < K.par.size(); i++)
                    if (K.par[i] > 0 && conf[i] < views - 1) K.par[i] = 0.0;  // the pair partner counts as one
            }
    }
    long n3d = 0, nkp = 0;
    for (auto &k : kfs) {
        nkp += k.kp.size();
        for (double p : k.par) n3d += p > 0;
    }
    std::printf("map: %zu keyframes, %.0f keypoints/KF, %.0f 3D points/KF\n", kfs.size(),
                kfs.empty() ? 0.0 : double(nkp) / kfs.size(), kfs.empty() ? 0.0 : double(n3d) / kfs.size());

    // ---- queries ----
    const std::vector<Pose> gq = read_gt(a["--query"]);
    const std::vector<Pose> vq = query_traj ? read_tum(a["--query-traj"]) : std::vector<Pose>();
    const Frames fq = read_frames(a["--query"]);
    std::FILE *fcsv = a.count("--csv") ? std::fopen(a["--csv"].c_str(), "w") : nullptr;
    if (fcsv)
        std::fprintf(fcsv, "t,matches,tilt_err_deg,up_acc,up_inl,up_err_m,up_err_deg,up_reason,up_iter,p3p_acc,p3p_inl,"
                           "p3p_err_m,p3p_err_deg,p3p_reason,p3p_iter,cand_dist_m,up_rival_inl,up_rival_excl,up_rival_rot,up_rival_dist,"
                           "up_ransac_inl,up_rms,up_sigma_pos,up_rx,up_ry,up_rz,up_dx,up_dy,up_dz,"
                           "up_qw,up_qx,up_qy,up_qz,up_px,up_py,up_pz,vio_qw,vio_qx,vio_qy,vio_qz,vio_px,vio_py,vio_pz\n");
    std::vector<unsigned char> mem(16 << 20);
    struct Tally {
        int acc = 0, ok = 0, wrong = 0, rej = 0;
        long iters = 0;
        std::vector<double> em, ed;
        int reason[9] = {0};
    } TU, TP;
    int nquery = 0, nfew = 0;
    std::vector<double> tilt, nmatch, tms;
    const size_t j0 = size_t(qr.first * fq.img.size()), j1 = size_t(qr.second * fq.img.size());
    for (size_t i = j0; i < j1 && i < fq.img.size(); i += q_step) {
        const double t = fq.img[i].first;
        if (t < qt.first || t > qt.second) continue;
        Pose g, gv;
        if (!gt_at(gq, t, &g)) continue;
        if (query_traj && !gt_at(vq, t, &gv, traj_gap)) continue;
        Eigen::Matrix3d Rg;
        Eigen::Vector3d pg;
        cam_pose(g, T_bc, &Rg, &pg);
        cv::Mat img = cv::imread(fq.img[i].second, cv::IMREAD_GRAYSCALE);
        if (img.empty()) continue;
        const auto tic = std::chrono::steady_clock::now();
        std::vector<cv::KeyPoint> kp;
        cv::Mat desc;
        orb->detectAndCompute(img, cv::noArray(), kp, desc);
        const int nq = desc.rows;
        if (nq < 20) continue;
        nquery++;
        // candidate keyframes: ratio-test matches of the 300 strongest query keypoints
        std::vector<int> order(nq);
        for (int j = 0; j < nq; j++) order[j] = j;
        std::sort(order.begin(), order.end(), [&](int x, int y) { return kp[x].response > kp[y].response; });
        const int ns = std::min(nq, 300);
        cv::Mat dsub(ns, 32, CV_8U);
        for (int j = 0; j < ns; j++) desc.row(order[j]).copyTo(dsub.row(j));
        std::vector<std::pair<int, int>> score;
        std::vector<int> best(nq), d1(nq), d2(nq);
        for (size_t k = 0; k < kfs.size(); k++) {
            if (kfs[k].desc.rows == 0) continue;
            vio_match_nn2(ns, dsub.ptr<uint8_t>(), kfs[k].desc.rows, kfs[k].desc.ptr<uint8_t>(), best.data(), d1.data(), d2.data());
            int c = 0;
            for (int j = 0; j < ns; j++) c += best[j] >= 0 && d1[j] <= 64 && d1[j] < 0.8 * d2[j];
            score.push_back({c, (int)k});
        }
        std::sort(score.rbegin(), score.rend());
        // gravity direction in the camera: raw accelerometer mean over the last 0.2 s
        Eigen::Vector3d upw_c = Rg.transpose() * Eigen::Vector3d::UnitZ();  // GT up in the camera
        Eigen::Vector3d up_c = upw_c;
        Eigen::Matrix3d Rv = Eigen::Matrix3d::Identity();  // query camera in the VIO world (query_traj)
        Eigen::Vector3d pv = Eigen::Vector3d::Zero();
        if (query_traj) {
            // the VIO attitude after its reinitialization: gravity-aligned, yaw arbitrary
            cam_pose(gv, T_bc, &Rv, &pv);
            up_c = Rv.transpose() * Eigen::Vector3d::UnitZ();
        } else if (up_gyro > 0.0) {
            // last good attitude T s ago (GT), propagated with the raw gyro and the bias snapshot
            // of that moment (what the VIO would do after losing tracking)
            Pose g0;
            if (gt_at(gq, t - up_gyro, &g0)) {
                Eigen::Quaterniond q = g0.q;
                double tp = t - up_gyro;
                for (size_t m = 0; m + 1 < fq.gyr.size(); m++) {
                    const double ta = fq.gyr[m].first, tb = fq.gyr[m + 1].first;
                    if (tb <= tp || ta >= t) continue;
                    const double a0 = std::max(ta, tp), a1 = std::min(tb, t);
                    if (a1 <= a0) continue;
                    const Eigen::Vector3d w = 0.5 * (fq.gyr[m].second + fq.gyr[m + 1].second) - g0.bg;
                    const Eigen::Vector3d th = w * (a1 - a0);
                    const double an = th.norm();
                    if (an > 1e-12) q = q * Eigen::Quaterniond(Eigen::AngleAxisd(an, th / an));
                }
                q.normalize();
                const Eigen::Matrix3d Rwc = q.toRotationMatrix() * R_bc;
                up_c = Rwc.transpose() * Eigen::Vector3d::UnitZ();
            }
        } else if (!up_gt) {
            Eigen::Vector3d s = Eigen::Vector3d::Zero();
            int m = 0;
            for (auto &x : fq.acc)
                if (x.first > t - 0.2 && x.first <= t) s += x.second, m++;
            if (m > 0) up_c = R_bc.transpose() * s.normalized();
        }
        const double terr = std::acos(std::max(-1.0, std::min(1.0, up_c.dot(upw_c)))) * 180.0 / M_PI;
        tilt.push_back(terr);
        float upf[3] = {(float)up_c.x(), (float)up_c.y(), (float)up_c.z()};
        PnpOptions opt;
        vio_pnp_default_options(&opt, cam.fx);
        opt.seed = 1234u + (unsigned)i;
        // Each candidate keyframe with its temporal neighbours (k-2..k+2: one place) is a local map,
        // solved on its own: matches to several places mixed in one PnP give two structures that
        // both look rigid (a rival, or a wrong pose accepted). Accepted poses of different
        // candidates must agree, else the query is rejected (ambiguous place).
        struct Res {
            int acc = 0, inl = 0, reason = 0, iter = 0, n = 0, rinl = 0, rex = 0, ransac = 0;
            float rrot = 0, rdist = 0, rms = 0, spos = 0;
            Eigen::Matrix3d R;
            Eigen::Vector3d p;
        };
        std::vector<Res> cres[2];
        double cand_dist = 1e9;
        int n_best = 0;
        for (int c = 0; c < topk && c < (int)score.size(); c++) {
            const int k0 = score[c].second;
            cand_dist = std::min(cand_dist, (kfs[k0].p_wc - pg).norm());
            std::vector<int> mdist(nq, 999);
            std::vector<Eigen::Vector3d> mX(nq);
            for (int k = std::max(0, k0 - 2); k <= std::min((int)kfs.size() - 1, k0 + 2); k++) {
                const Kf &K = kfs[k];
                std::vector<int> idx;
                for (int j = 0; j < (int)K.par.size(); j++)
                    if (K.par[j] > 0) idx.push_back(j);
                if (idx.empty()) continue;
                cv::Mat d3((int)idx.size(), 32, CV_8U);
                for (size_t j = 0; j < idx.size(); j++) K.desc.row(idx[j]).copyTo(d3.row((int)j));
                vio_match_nn2(nq, desc.ptr<uint8_t>(), (int)idx.size(), d3.ptr<uint8_t>(), best.data(), d1.data(), d2.data());
                for (int j = 0; j < nq; j++)
                    if (best[j] >= 0 && d1[j] <= 64 && d1[j] < 0.8 * d2[j] && d1[j] < mdist[j]) {
                        mdist[j] = d1[j];
                        mX[j] = K.X[idx[best[j]]];
                    }
            }
            std::vector<float> bx, by, bz, X, Y, Z, u, v;
            for (int j = 0; j < nq; j++) {
                if (mdist[j] > 64) continue;
                Eigen::Vector3d b;
                if (!bearing(cam, kp[j].pt, &b)) continue;
                bx.push_back(b.x()), by.push_back(b.y()), bz.push_back(b.z());
                X.push_back(mX[j].x()), Y.push_back(mX[j].y()), Z.push_back(mX[j].z());
                u.push_back(kp[j].pt.x), v.push_back(kp[j].pt.y);
            }
            const int n = (int)bx.size();
            n_best = std::max(n_best, n);
            for (int mode = 0; mode < 2; mode++) {
                Res r;
                r.n = n;
                if (n < 6) {
                    r.reason = 0;
                    cres[mode].push_back(r);
                    continue;
                }
                VioArena ar;
                vio_arena_init(&ar, mem.data(), mem.size());
                float R[9], p[3];
                PnpReport rep;
                std::vector<unsigned char> in(n);
                if (mode == 0)
                    vio_pnp_ransac_up(n, bx.data(), by.data(), bz.data(), X.data(), Y.data(), Z.data(), upf, &cam, u.data(),
                                      v.data(), R, p, in.data(), &ar, &opt, &rep);
                else
                    vio_pnp_ransac(n, bx.data(), by.data(), bz.data(), X.data(), Y.data(), Z.data(), &cam, u.data(), v.data(),
                                   R, p, in.data(), &ar, &opt, &rep);
                r.iter = rep.iterations;
                r.reason = rep.status < 0 ? 7 : rep.reject_reason;
                r.inl = rep.inliers;
                r.rms = rep.rms_px, r.spos = rep.sigma_pos, r.ransac = rep.ransac_inliers, r.rinl = rep.rival_inliers, r.rex = rep.rival_exclusive, r.rrot = rep.rival_rot_deg, r.rdist = rep.rival_dist;
                r.acc = rep.status == 0 && rep.accepted;
                for (int q = 0; q < 9; q++) r.R(q / 3, q % 3) = R[q];
                r.p = Eigen::Vector3d(p[0], p[1], p[2]);
                cres[mode].push_back(r);
            }
        }
        const int n = n_best;
        nmatch.push_back(n);
        double res[2][4] = {{0}};
        Eigen::Vector3d rerr[2] = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};
        Eigen::Matrix3d Rsol = Eigen::Matrix3d::Identity();  // accepted 2-point pose (map frame)
        Eigen::Vector3d psol = Eigen::Vector3d::Zero();
        Eigen::Vector3d perr[2] = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};
        int reason[2] = {0, 0}, iters[2] = {0, 0}, acc[2] = {0, 0}, inl[2] = {0, 0};
        for (int mode = 0; mode < 2; mode++) {
            Tally &T = mode == 0 ? TU : TP;
            int b = -1, bi = -1;
            for (size_t c = 0; c < cres[mode].size(); c++) {
                iters[mode] += cres[mode][c].iter;
                if (cres[mode][c].acc && cres[mode][c].inl > bi) bi = cres[mode][c].inl, b = (int)c;
            }
            T.iters += iters[mode];
            bool conflict = false;
            if (b >= 0)
                for (auto &r : cres[mode])
                    if (r.acc && ((r.p - cres[mode][b].p).norm() > 0.5 || rot_deg(r.R, cres[mode][b].R) > 10.0)) conflict = true;
            if (b >= 0 && !conflict) {
                const Res &r = cres[mode][b];
                if (mode == 0) Rsol = r.R, psol = r.p;
                const double em = map_traj ? std::nan("") : (r.p - pg).norm(), ed = map_traj ? std::nan("") : rot_deg(r.R, Rg);
                res[mode][0] = em, res[mode][1] = ed;
                {
                    // world-frame rotation error (R_est * R_gt^T as a rotation vector, deg): a constant
                    // map/query GT frame offset shows up as the same vector on every query
                    const Eigen::AngleAxisd aa(r.R * Rg.transpose());
                    rerr[mode] = aa.axis() * aa.angle() * 180.0 / M_PI;
                    perr[mode] = r.p - pg;
                }
                acc[mode] = 1;
                inl[mode] = r.inl;
                T.acc++;
                if (map_traj) {
                    // not in the GT frame: judged by tools/e7/kidnap_eval.py
                } else if (em > 0.3 || ed > 5.0) {
                    T.wrong++;
                } else {
                    T.ok++;
                    T.em.push_back(em), T.ed.push_back(ed);
                }
            } else {
                // reason: 8 conflicting candidates, else the reason of the first candidate
                reason[mode] = conflict ? 8 : (cres[mode].empty() ? 0 : cres[mode][0].reason);
                inl[mode] = cres[mode].empty() ? 0 : cres[mode][0].inl;
                T.rej++;
                T.reason[std::min(8, reason[mode])]++;
            }
        }
        if (n < 6) nfew++;
        tms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count());
        if (fcsv)
        {
            const Res r0 = cres[0].empty() ? Res() : cres[0][0];
            const Eigen::Quaterniond qs(Rsol), qv(Rv);
            std::fprintf(fcsv, "%.6f,%d,%.3f,%d,%d,%.4f,%.3f,%d,%d,%d,%d,%.4f,%.3f,%d,%d,%.3f,%d,%d,%.2f,%.3f,%d,%.3f,%.4f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f\n", t, n, terr,
                         acc[0], inl[0], res[0][0], res[0][1], reason[0], iters[0], acc[1], inl[1], res[1][0], res[1][1],
                         reason[1], iters[1], cand_dist, r0.rinl, r0.rex, r0.rrot, r0.rdist, r0.ransac, r0.rms, r0.spos, rerr[0].x(), rerr[0].y(),
                         rerr[0].z(), perr[0].x(), perr[0].y(), perr[0].z(), qs.w(), qs.x(), qs.y(), qs.z(), psol.x(), psol.y(),
                         psol.z(), qv.w(), qv.x(), qv.y(), qv.z(), pv.x(), pv.y(), pv.z());
        }
    }
    if (fcsv) std::fclose(fcsv);
    auto med = [](std::vector<double> v, double q) {
        if (v.empty()) return std::nan("");
        std::sort(v.begin(), v.end());
        return v[std::min(v.size() - 1, size_t(q * v.size()))];
    };
    std::printf("queries=%d few_matches=%d matches_p50=%.0f tilt_err_p50=%.2f tilt_err_p90=%.2f ms_p50=%.0f\n", nquery, nfew,
                med(nmatch, 0.5), med(tilt, 0.5), med(tilt, 0.9), med(tms, 0.5));
    for (int mode = 0; mode < 2; mode++) {
        const Tally &T = mode == 0 ? TU : TP;
        std::printf("%s accepted=%d ok=%d wrong=%d rejected=%d (inliers %d ratio %d rival %d refine %d cov %d tilt %d input %d conflict %d) "
                    "err_m_p50=%.3f err_m_p90=%.3f err_deg_p50=%.2f err_deg_p90=%.2f iter_mean=%.0f\n",
                    mode == 0 ? "up " : "p3p", T.acc, T.ok, T.wrong, T.rej, T.reason[1], T.reason[2], T.reason[3],
                    T.reason[4], T.reason[5], T.reason[6], T.reason[0] + T.reason[7], T.reason[8], med(T.em, 0.5), med(T.em, 0.9),
                    med(T.ed, 0.5), med(T.ed, 0.9), nquery ? double(T.iters) / nquery : 0.0);
    }
    return 0;
}
