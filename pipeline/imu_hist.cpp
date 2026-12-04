#include "imu_hist.h"

#include <algorithm>
#include <cmath>

namespace vio {
namespace pipe {

void ImuHistory::prune_before(double t)
{
    while (buf_.size() >= 2 && buf_[1].t <= t) buf_.pop_front();
}

bool ImuHistory::at(double t, ImuSample *s) const
{
    if (buf_.empty() || t < buf_.front().t - 1e-9 || t > buf_.back().t + 1e-9) return false;
    auto it = std::lower_bound(buf_.begin(), buf_.end(), t, [](const ImuSample &a, double x) { return a.t < x; });
    if (it == buf_.end()) it = buf_.end() - 1;
    if (it == buf_.begin() || std::fabs(it->t - t) < 1e-9) {
        *s = *it;
        s->t = t;
        return true;
    }
    const ImuSample &b = *it, &a = *(it - 1);
    const double u = (t - a.t) / (b.t - a.t);
    s->t = t;
    for (int i = 0; i < 3; i++) {
        s->acc[i] = (float)(a.acc[i] + u * (b.acc[i] - a.acc[i]));
        s->gyr[i] = (float)(a.gyr[i] + u * (b.gyr[i] - a.gyr[i]));
    }
    return true;
}

bool ImuHistory::preintegrate(double t0, double t1, const float ba[3], const float bg[3], const ImuNoise &n, ImuPreint *p,
                              bool finalize) const
{
    ImuSample s0, s1;
    if (!(t1 > t0) || !at(t0, &s0) || !at(t1, &s1)) return false;
    imu_preint_reset(p, ba, bg, &n, s0.acc, s0.gyr);
    double tp = t0;
    auto it = std::upper_bound(buf_.begin(), buf_.end(), t0, [](double x, const ImuSample &a) { return x < a.t; });
    for (; it != buf_.end() && it->t < t1 - 1e-9; ++it) {
        imu_preint_add(p, it->acc, it->gyr, (float)(it->t - tp));
        tp = it->t;
    }
    imu_preint_add(p, s1.acc, s1.gyr, (float)(t1 - tp));
    return finalize ? imu_preint_finalize(p) == 0 : true;
}

ImuNoise noise_from_vins(double acc_n, double gyr_n, double acc_w, double gyr_w, double imu_rate)
{
    const double dt = 1.0 / imu_rate, sn = std::sqrt(0.5 * dt), sw = std::sqrt(dt);
    return ImuNoise{(float)(acc_n * sn), (float)(gyr_n * sn), (float)(acc_w * sw), (float)(gyr_w * sw)};
}

}  // namespace pipe
}  // namespace vio
