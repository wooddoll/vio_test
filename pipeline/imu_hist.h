// E8 pipeline: IMU sample history and preintegration over arbitrary [t0, t1] (samples
// interpolated linearly at the interval ends), on top of core's ImuPreint (vio/imu.h).
#ifndef VIO_PIPELINE_IMU_HIST_H
#define VIO_PIPELINE_IMU_HIST_H

#include <deque>

#include "dataset.h"
#include "vio/imu.h"

namespace vio {
namespace pipe {

class ImuHistory {
public:
    void add(const ImuSample &s)
    {
        if (buf_.empty() || s.t > buf_.back().t) buf_.push_back(s);
    }
    void prune_before(double t);  // keeps one sample at or before t
    bool covers(double t0, double t1) const
    {
        return !buf_.empty() && buf_.front().t <= t0 + 1e-9 && buf_.back().t >= t1 - 1e-9;
    }
    // Preintegration from t0 to t1 with linearization biases ba, bg. Returns false if the
    // history does not cover [t0, t1]. Finalized when finalize is set (factor use).
    bool preintegrate(double t0, double t1, const float ba[3], const float bg[3], const ImuNoise &n, ImuPreint *p,
                      bool finalize = true) const;
    // Interpolated sample at t (false outside the history).
    bool at(double t, ImuSample *s) const;
    const std::deque<ImuSample> &samples() const { return buf_; }

private:
    std::deque<ImuSample> buf_;
};

// Noise densities for core's preintegration from VINS-style per-sample standard deviations
// (the yaml acc_n, gyr_n, acc_w, gyr_w of the comparison runs): density = n sqrt(dt / 2) for
// the measurement noise and w sqrt(dt) for the random walk, dt the IMU period. This is the
// conversion the VINS adapter used, so the IMU weighting matches the baseline.
ImuNoise noise_from_vins(double acc_n, double gyr_n, double acc_w, double gyr_w, double imu_rate);

}  // namespace pipe
}  // namespace vio
#endif
