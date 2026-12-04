#include "dataset.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>

namespace vio {
namespace pipe {
namespace {

std::vector<std::string> split(const std::string &s, char d)
{
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string x;
    while (std::getline(ss, x, d)) out.push_back(x);
    return out;
}

std::string trim(std::string s)
{
    s.erase(std::remove_if(s.begin(), s.end(), ::isspace), s.end());
    return s;
}

// EuRoC sensor.yaml: plain YAML, the few fields we need read by key
bool read_cam_yaml(const std::string &path, VioCamera *cam, double *T)
{
    std::ifstream f(path);
    if (!f) return false;
    const std::string all((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    auto nums_after = [&](const std::string &key, size_t n) {
        std::vector<double> v;
        size_t p = all.find(key);
        if (p == std::string::npos) return v;
        p = all.find('[', p);
        const size_t e = all.find(']', p);
        if (p == std::string::npos || e == std::string::npos) return v;
        for (auto &s : split(all.substr(p + 1, e - p - 1), ',')) v.push_back(std::atof(s.c_str()));
        if (v.size() != n) v.clear();
        return v;
    };
    const auto Tv = nums_after("T_BS", 16), K = nums_after("intrinsics:", 4), D = nums_after("distortion_coefficients:", 4),
               S = nums_after("resolution:", 2);
    if (Tv.empty() || K.empty() || D.empty() || S.empty()) return false;
    const bool kb = all.find("equidistant") != std::string::npos;
    *cam = VioCamera{kb ? VIO_CAM_KB4 : VIO_CAM_RADTAN, (int)S[0], (int)S[1], (float)K[0], (float)K[1], (float)K[2],
                     (float)K[3], {(float)D[0], (float)D[1], (float)D[2], (float)D[3]}};
    for (int i = 0; i < 16; i++) T[i] = Tv[i];
    return true;
}

void slerp(const double *a, const double *b, double s, double *q)
{
    double d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    double bb[4] = {b[0], b[1], b[2], b[3]};
    if (d < 0) {
        d = -d;
        for (double &x : bb) x = -x;
    }
    double wa, wb;
    if (d > 0.9995) {
        wa = 1 - s, wb = s;
    } else {
        const double th = std::acos(d);
        wa = std::sin((1 - s) * th) / std::sin(th), wb = std::sin(s * th) / std::sin(th);
    }
    double n = 0;
    for (int i = 0; i < 4; i++) q[i] = wa * a[i] + wb * bb[i], n += q[i] * q[i];
    n = std::sqrt(n);
    for (int i = 0; i < 4; i++) q[i] /= n;
}
}  // namespace

bool AslSequence::open(const std::string &dir, const Perturb &pt, std::string *err)
{
    std::string d = dir;
    while (!d.empty() && d.back() == '/') d.pop_back();
    name_ = d.substr(d.find_last_of('/') + 1);
    if (!read_cam_yaml(d + "/mav0/cam0/sensor.yaml", &cam_, T_bc_)) {
        *err = "cannot read " + d + "/mav0/cam0/sensor.yaml";
        return false;
    }
    {
        std::ifstream f(d + "/mav0/cam0/data.csv");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto v = split(line, ',');
            if (v.size() < 2) continue;
            img_.push_back({std::atof(v[0].c_str()) * 1e-9, d + "/mav0/cam0/data/" + trim(v[1])});
        }
    }
    {
        std::ifstream f(d + "/mav0/imu0/data.csv");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto v = split(line, ',');
            if (v.size() < 7) continue;
            ImuSample s;
            s.t = std::atof(v[0].c_str()) * 1e-9;
            for (int a = 0; a < 3; a++) {
                s.gyr[a] = (float)std::atof(v[1 + a].c_str());
                s.acc[a] = (float)std::atof(v[4 + a].c_str());
            }
            imu_.push_back(s);
        }
    }
    if (img_.empty() || imu_.size() < 2) {
        *err = "no images or IMU in " + d;
        return false;
    }
    imu_rate_ = (imu_.size() - 1) / (imu_.back().t - imu_.front().t);
    {
        std::ifstream f(d + "/gt_openvins.csv");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            auto v = split(line, ',');
            if (v.size() < 8) continue;
            GtPose g{};
            g.t = std::atof(v[0].c_str()) * 1e-9;
            for (int a = 0; a < 3; a++) g.p[a] = std::atof(v[1 + a].c_str());
            for (int a = 0; a < 4; a++) g.q[a] = std::atof(v[4 + a].c_str());
            if (v.size() >= 17)
                for (int a = 0; a < 3; a++)
                    g.v[a] = std::atof(v[8 + a].c_str()), g.bg[a] = std::atof(v[11 + a].c_str()), g.ba[a] = std::atof(v[14 + a].c_str());
            gt_.push_back(g);
        }
    }
    // perturbations: start offset, seeded image drops, gap
    const double t0 = img_.front().first + pt.start_offset;
    std::mt19937 rng(pt.drop_seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<std::pair<double, std::string>> keep;
    const double g0 = img_.front().first + pt.gap_t, g1 = g0 + pt.gap_d;
    auto in_gap = [&](double t) { return pt.gap_t >= 0.0 && t >= g0 && t < g1; };
    for (auto &x : img_) {
        if (x.first < t0 || in_gap(x.first)) continue;
        if (pt.drop_prob > 0.0 && U(rng) < pt.drop_prob) continue;
        keep.push_back(x);
    }
    img_.swap(keep);
    std::vector<ImuSample> ik;
    for (auto &s : imu_)
        if (s.t >= t0 - 1.0 && !in_gap(s.t)) ik.push_back(s);  // 1 s of IMU before the first frame (static init)
    imu_.swap(ik);
    gap_pending_ = pt.gap_t >= 0.0;
    ii_ = ki_ = 0;
    return !img_.empty();
}

bool AslSequence::next(Frame *f)
{
    if (ki_ >= img_.size()) return false;
    f->t = img_[ki_].first;
    f->path = img_[ki_].second;
    f->imu.clear();
    while (ii_ < imu_.size() && imu_[ii_].t <= f->t) f->imu.push_back(imu_[ii_++]);
    // a gap: the previous frame is more than 0.5 s back and the gap was configured
    f->after_gap = false;
    if (gap_pending_ && ki_ > 0 && f->t - img_[ki_ - 1].first > 0.5) {
        f->after_gap = true;
        gap_pending_ = false;
    }
    ki_++;
    return true;
}

bool AslSequence::gt_at(double t, GtPose *out) const
{
    if (gt_.size() < 2 || t < gt_.front().t || t > gt_.back().t) return false;
    auto it = std::lower_bound(gt_.begin(), gt_.end(), t, [](const GtPose &p, double x) { return p.t < x; });
    if (it == gt_.begin()) it++;
    const GtPose &b = *it, &a = *(it - 1);
    if (b.t - a.t > 0.06) return false;
    const double s = (t - a.t) / (b.t - a.t);
    out->t = t;
    for (int i = 0; i < 3; i++) {
        out->p[i] = a.p[i] + s * (b.p[i] - a.p[i]);
        out->v[i] = a.v[i] + s * (b.v[i] - a.v[i]);
        out->bg[i] = a.bg[i] + s * (b.bg[i] - a.bg[i]);
        out->ba[i] = a.ba[i] + s * (b.ba[i] - a.ba[i]);
    }
    slerp(a.q, b.q, s, out->q);
    return true;
}

}  // namespace pipe
}  // namespace vio
