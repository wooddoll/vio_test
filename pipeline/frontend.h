// E8 pipeline, per-frame frontend (reports/E8.md 3.2): the E4 configuration.
// Lagged brightness LUT -> gyro rotation-only starting points -> KLT with forward-backward
// check -> grid refill detection -> undistorted normalized coordinates.
#ifndef VIO_PIPELINE_FRONTEND_H
#define VIO_PIPELINE_FRONTEND_H

#include <vector>

#include <opencv2/core.hpp>

#include "dataset.h"
#include "klt_tracker.h"
#include "vio/camera.h"
#include "vio/frontend.h"

namespace vio {
namespace pipe {

struct TrackObs {
    int id;
    float u, v;   // pixel
    float x, y;   // undistorted normalized (bearing / z)
    int age;      // frames tracked (1 = new)
};

struct FrameObs {
    double t = 0;
    std::vector<TrackObs> obs;
    KltFrameStats st;
};

struct FrontendOptions {
    KltOptions klt;
    bool lut = true;
    bool gyro_pred = true;
    FrontendOptions()
    {
        klt.max_features = 150;  // as the VINS configuration of the comparison runs (max_cnt 150,
        klt.min_distance = 30;   // min_dist 30)
        klt.fb_check = true;
        klt.fb_thresh = 0.5f;    // E4: FB 0.5 px kept (reports/E4.md, eval_rpe.md)
    }
};

class Frontend {
public:
    Frontend(const VioCamera &cam, const double T_bc[16], const FrontendOptions &o);
    // img: 8-bit grayscale; imu: samples since the previous frame; bg: gyro bias estimate.
    void process(const cv::Mat &img, double t, const std::vector<ImuSample> &imu, const float bg[3], FrameObs *out);
    const cv::Mat &image() const { return img_; }  // the (LUT-normalized) image of the last frame
    void set_density(int max_features, float min_distance) { trk_.set_density(max_features, min_distance); }

private:
    VioCamera cam_;
    float R_bc_[9];
    FrontendOptions opt_;
    KltTracker trk_;
    VioHistLut lut_;
    cv::Mat img_;
    double t_prev_ = -1.0;
    ImuSample last_{};  // last IMU sample of the previous frame (interval coverage)
    bool have_last_ = false;
};

}  // namespace pipe
}  // namespace vio
#endif
