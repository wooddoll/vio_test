#include "frontend.h"

#include <array>
#include <cmath>

namespace vio {
namespace pipe {

Frontend::Frontend(const VioCamera &cam, const double T_bc[16], const FrontendOptions &o) : cam_(cam), opt_(o), trk_(o.klt)
{
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) R_bc_[3 * r + c] = (float)T_bc[4 * r + c];
    vio_histlut_init(&lut_);
}

void Frontend::process(const cv::Mat &raw, double t, const std::vector<ImuSample> &imu, const float bg[3], FrameObs *out)
{
    if (opt_.lut) {
        img_.create(raw.rows, raw.cols, CV_8UC1);
        vio_histlut_apply(&lut_, raw.data, raw.cols, raw.rows, (int)raw.step, img_.data, (int)img_.step, 0.5f);  // as track_bench (E4)
    } else {
        img_ = raw;
    }
    // rotation-only starting points from the gyro over (t_prev, t]
    std::vector<cv::Point2f> start;
    const auto &pts = trk_.points();
    bool use_start = false;
    if (opt_.gyro_pred && t_prev_ > 0.0 && !pts.empty() && have_last_) {
        std::vector<float> ts;
        std::vector<std::array<float, 3>> ws;
        ts.push_back((float)(last_.t - t_prev_));
        ws.push_back({last_.gyr[0], last_.gyr[1], last_.gyr[2]});
        for (const auto &s : imu) {
            ts.push_back((float)(s.t - t_prev_));
            ws.push_back({s.gyr[0], s.gyr[1], s.gyr[2]});
        }
        float Rb[9], Rc[9];
        const float t_end = (float)(t - t_prev_);
        if (ts.size() >= 2 && ts.back() >= t_end - 1e-4f &&
            vio_gyro_rotation((int)ts.size(), ts.data(), reinterpret_cast<const float(*)[3]>(ws.data()), bg, t_end, Rb)) {
            vio_cam_rotation(Rb, R_bc_, Rc);
            const int n = (int)pts.size();
            std::vector<float> u0(n), v0(n), u1(n), v1(n);
            std::vector<unsigned char> ok(n);
            for (int i = 0; i < n; i++) u0[i] = pts[i].x, v0[i] = pts[i].y;
            vio_predict_rotation(&cam_, Rc, n, u0.data(), v0.data(), 2.0f * opt_.klt.win, u1.data(), v1.data(), ok.data());
            start.resize(n);
            for (int i = 0; i < n; i++) start[i] = cv::Point2f(u1[i], v1[i]);
            use_start = true;
        }
    }
    out->t = t;
    out->st = KltFrameStats();
    std::vector<int> died;
    trk_.process(img_, use_start ? &start : nullptr, &out->st, &died);
    if (!imu.empty()) {
        last_ = imu.back();
        have_last_ = true;
    }
    t_prev_ = t;
    // undistorted normalized coordinates
    const auto &P = trk_.points();
    const auto &ids = trk_.ids();
    const auto &age = trk_.ages();
    out->obs.clear();
    out->obs.reserve(P.size());
    for (size_t i = 0; i < P.size(); i++) {
        float uv[2] = {P[i].x, P[i].y}, f[3];
        if (!vio_cam_unproject(&cam_, uv, f) || !(f[2] > 1e-3f)) continue;
        out->obs.push_back({ids[i], uv[0], uv[1], f[0] / f[2], f[1] / f[2], age[i]});
    }
}

}  // namespace pipe
}  // namespace vio
