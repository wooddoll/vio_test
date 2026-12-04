// E8 pipeline: ASL sequence input (EuRoC, and OpenLORIS / UZH-FPV converted to ASL) for the
// deterministic offline runner (reports/E8.md, M1).
//
// The sequence is read up front (image paths, IMU samples, camera calibration, optional GT).
// next() then hands out one frame at a time with the IMU samples since the previous frame, in
// time order; nothing depends on wall-clock time, so a run is reproducible.
//
// Perturbations (failure-rate measurement on deterministic runs, reports/E8.md section 4):
//   start_offset  skip everything before first_image + offset (s)
//   drop_seed     drop each image with probability drop_prob (IMU kept), seeded
//   gap_t, gap_d  drop images and IMU in [first + gap_t, first + gap_t + gap_d) (kidnapped)
#ifndef VIO_PIPELINE_DATASET_H
#define VIO_PIPELINE_DATASET_H

#include <cstdint>
#include <string>
#include <vector>

#include "vio/camera.h"

namespace vio {
namespace pipe {

struct ImuSample {
    double t;
    float acc[3], gyr[3];  // m/s^2, rad/s, body (IMU) frame
};

struct GtPose {
    double t;
    double q[4];  // R_wb, w x y z
    double p[3];
    double v[3];  // world velocity (gt_openvins columns 8-10)
    double bg[3], ba[3];
};

struct Perturb {
    double start_offset = 0.0;
    unsigned drop_seed = 0;
    double drop_prob = 0.0;
    double gap_t = -1.0, gap_d = 0.0;
};

struct Frame {
    double t;
    std::string path;              // grayscale image file
    std::vector<ImuSample> imu;    // samples in (t_prev, t], t_prev = previous delivered frame
    bool after_gap = false;        // first frame after a perturbation gap
};

class AslSequence {
public:
    // dir contains mav0/; dataset "euroc" (cam0 sensor.yaml, gt_openvins.csv). Returns false and
    // fills err on failure.
    bool open(const std::string &dir, const Perturb &pt, std::string *err);

    const VioCamera &camera() const { return cam_; }
    const double *T_bc() const { return T_bc_; }  // camera -> body, row-major 4x4
    const std::vector<GtPose> &gt() const { return gt_; }
    const std::string &name() const { return name_; }
    double imu_rate() const { return imu_rate_; }

    // Next frame in time order; false at the end.
    bool next(Frame *f);

    // GT body pose at t (position linear, rotation slerp); false outside the GT or across a GT gap
    // longer than 0.06 s (gt_openvins.csv is 20 Hz).
    bool gt_at(double t, GtPose *out) const;

private:
    VioCamera cam_{};
    double T_bc_[16] = {0};
    std::vector<std::pair<double, std::string>> img_;
    std::vector<ImuSample> imu_;
    std::vector<GtPose> gt_;
    std::string name_;
    double imu_rate_ = 0.0;
    size_t ii_ = 0, ki_ = 0;
    bool gap_pending_ = false;
};

}  // namespace pipe
}  // namespace vio
#endif
