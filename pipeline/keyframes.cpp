#include "keyframes.h"

#include <cmath>
#include <unordered_map>

#include "vio/triangulate.h"

namespace vio {
namespace pipe {

Pose compose(const Pose &a, const Pose &b)
{
    Pose c;
    for (int r = 0; r < 3; r++) {
        for (int k = 0; k < 3; k++) {
            double s = 0;
            for (int j = 0; j < 3; j++) s += a.R[3 * r + j] * b.R[3 * j + k];
            c.R[3 * r + k] = s;
        }
        double s = a.p[r];
        for (int j = 0; j < 3; j++) s += a.R[3 * r + j] * b.p[j];
        c.p[r] = s;
    }
    return c;
}

Pose pose_from(const double q[4], const double p[3])
{
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    Pose T;
    T.R[0] = 1 - 2 * (y * y + z * z), T.R[1] = 2 * (x * y - z * w), T.R[2] = 2 * (x * z + y * w);
    T.R[3] = 2 * (x * y + z * w), T.R[4] = 1 - 2 * (x * x + z * z), T.R[5] = 2 * (y * z - x * w);
    T.R[6] = 2 * (x * z - y * w), T.R[7] = 2 * (y * z + x * w), T.R[8] = 1 - 2 * (x * x + y * y);
    for (int i = 0; i < 3; i++) T.p[i] = p[i];
    return T;
}

Pose pose_from_T(const double M[16])
{
    Pose T;
    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) T.R[3 * r + c] = M[4 * r + c];
        T.p[r] = M[4 * r + 3];
    }
    return T;
}

bool project_norm(const Pose &T, const float X[3], float *x, float *y)
{
    double d[3] = {X[0] - T.p[0], X[1] - T.p[1], X[2] - T.p[2]}, c[3];
    for (int i = 0; i < 3; i++) c[i] = T.R[i] * d[0] + T.R[3 + i] * d[1] + T.R[6 + i] * d[2];  // R^T d
    if (!(c[2] > 1e-3)) return false;
    *x = (float)(c[0] / c[2]), *y = (float)(c[1] / c[2]);
    return true;
}

namespace {
// bearing of normalized (x, y) rotated by R (row-major): R * [x y 1]
void rotate_dir(const double *R, float x, float y, double out[3])
{
    for (int i = 0; i < 3; i++) out[i] = R[3 * i] * x + R[3 * i + 1] * y + R[3 * i + 2];
}
}  // namespace

KfDecision KeyframeManager::decide(const FrameObs &fo, const Pose &T_wc) const
{
    KfDecision d;
    if (win_.empty()) {
        d.is_kf = true, d.reason = 8;
        return d;
    }
    const Keyframe &k = win_.back();
    std::unordered_map<int, const KfObs *> m;
    m.reserve(k.obs.size());
    for (const auto &o : k.obs) m[o.id] = &o;
    // rotation from the current camera to the KF camera: R_kc = R_wk^T R_wc
    double R_kc[9];
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) {
            double s = 0;
            for (int j = 0; j < 3; j++) s += k.T_wc.R[3 * j + r] * T_wc.R[3 * j + c];
            R_kc[3 * r + c] = s;
        }
    double sum = 0;
    for (const auto &o : fo.obs) {
        auto it = m.find(o.id);
        if (it == m.end()) continue;
        double b[3];
        rotate_dir(R_kc, o.x, o.y, b);  // current bearing in the KF camera
        if (!(b[2] > 1e-3)) continue;
        const double dx = b[0] / b[2] - it->second->x, dy = b[1] / b[2] - it->second->y;
        sum += std::sqrt(dx * dx + dy * dy);
        d.common++;
    }
    d.parallax_px = d.common ? (float)(sum / d.common) * opt_.focal : 0.0f;
    if (d.common > 0 && d.parallax_px >= opt_.min_parallax_px) d.reason |= 1;
    if (d.common < opt_.min_tracked || d.common < opt_.min_tracked_ratio * (float)k.obs.size()) d.reason |= 2;
    if (fo.t - k.t >= opt_.max_interval) d.reason |= 4;
    d.is_kf = d.reason != 0;
    // rate limit; a collapse of the tracks (under a quarter of the minimum) still makes one
    if (d.is_kf && fo.t - k.t < opt_.min_interval && d.common >= opt_.min_tracked / 4) d.is_kf = false;
    return d;
}

void KeyframeManager::refresh_newest(long index, const FrameObs &fo)
{
    if (win_.empty()) return;
    Keyframe &k = win_.back();
    k.index = index, k.t = fo.t;
    k.obs.clear();
    for (const auto &o : fo.obs) k.obs.push_back({o.id, o.x, o.y});
}

void KeyframeManager::set_landmark(int id, const float X[3], int n_kf)
{
    Landmark &L = lm_[id];
    for (int a = 0; a < 3; a++) L.X[a] = X[a];
    L.n_kf = n_kf;
    L.last_kf = win_.empty() ? -1 : win_.back().index;
}

void KeyframeManager::add_keyframe(long index, const FrameObs &fo, const Pose &T_wc, bool auto_pop, bool retriangulate_all)
{
    Keyframe k;
    k.index = index, k.t = fo.t, k.T_wc = T_wc;
    k.obs.reserve(fo.obs.size());
    for (const auto &o : fo.obs) k.obs.push_back({o.id, o.x, o.y});
    win_.push_back(std::move(k));
    while (auto_pop && (int)win_.size() > opt_.window) win_.pop_front();
    triangulate(retriangulate_all);
}

int KeyframeManager::refresh_stale(long before, std::unordered_map<int, Landmark> *Lo) const
{
    struct Views {
        int n = 0;
        int kf[VIO_TRI_MAX_VIEWS];
        float f[VIO_TRI_MAX_VIEWS][3];
    };
    std::unordered_map<int, Views> tv;
    for (const auto &e : lm_)
        if (e.second.last_kf < before) tv[e.first];
    if (tv.empty()) return 0;
    for (int i = 0; i < (int)win_.size(); i++)
        for (const auto &o : win_[i].obs) {
            auto it = tv.find(o.id);
            if (it == tv.end() || it->second.n >= VIO_TRI_MAX_VIEWS) continue;
            Views &v = it->second;
            const float nn = std::sqrt(o.x * o.x + o.y * o.y + 1.0f);
            v.kf[v.n] = i;
            v.f[v.n][0] = o.x / nn, v.f[v.n][1] = o.y / nn, v.f[v.n][2] = 1.0f / nn;
            v.n++;
        }
    int n = 0;
    for (auto &e : tv) {
        Views &v = e.second;
        if (v.n < 2) continue;
        float R[VIO_TRI_MAX_VIEWS][9], p[VIO_TRI_MAX_VIEWS][3];
        for (int j = 0; j < v.n; j++) {
            const Pose &T = win_[v.kf[j]].T_wc;
            for (int a = 0; a < 9; a++) R[j][a] = (float)T.R[a];
            for (int a = 0; a < 3; a++) p[j][a] = (float)T.p[a];
        }
        float X[3];
        TriReport rep;
        const int st = vio_triangulate(v.n, R, p, v.f, 2, X, &rep);
        const float rms_px = rep.rms_angle * opt_.focal;
        if (st != 0 || rep.status != 0 || rep.parallax_deg < opt_.tri_min_parallax_deg || rms_px > opt_.tri_max_rms_px) continue;
        Landmark &L = (*Lo)[e.first];
        for (int a = 0; a < 3; a++) L.X[a] = X[a];
        L.n_kf = v.n, L.rms_px = rms_px, L.last_kf = win_.back().index;
        n++;
    }
    return n;
}

void KeyframeManager::triangulate(bool all)
{
    // views of each track in the window
    struct Views {
        int n = 0;
        int kf[VIO_TRI_MAX_VIEWS];
        float f[VIO_TRI_MAX_VIEWS][3];
    };
    std::unordered_map<int, Views> tv;
    const Keyframe &newest = win_.back();
    for (const auto &o : newest.obs) tv[o.id];  // only tracks still alive at the newest KF
    for (int i = 0; i < (int)win_.size(); i++)
        for (const auto &o : win_[i].obs) {
            auto it = tv.find(o.id);
            if (it == tv.end() || it->second.n >= VIO_TRI_MAX_VIEWS) continue;
            Views &v = it->second;
            const float nn = std::sqrt(o.x * o.x + o.y * o.y + 1.0f);
            v.kf[v.n] = i;
            v.f[v.n][0] = o.x / nn, v.f[v.n][1] = o.y / nn, v.f[v.n][2] = 1.0f / nn;
            v.n++;
        }
    // drop landmarks no window keyframe observes any more
    std::unordered_map<int, char> seen;
    for (const auto &k : win_)
        for (const auto &o : k.obs) seen[o.id] = 1;
    for (auto it = lm_.begin(); it != lm_.end();)
        it = seen.count(it->first) ? std::next(it) : lm_.erase(it);
    for (auto &e : tv) {
        Views &v = e.second;
        if (v.n < 2) continue;
        if (!all && lm_.count(e.first)) continue;
        float R[VIO_TRI_MAX_VIEWS][9], p[VIO_TRI_MAX_VIEWS][3];
        for (int j = 0; j < v.n; j++) {
            const Pose &T = win_[v.kf[j]].T_wc;
            for (int a = 0; a < 9; a++) R[j][a] = (float)T.R[a];
            for (int a = 0; a < 3; a++) p[j][a] = (float)T.p[a];
        }
        float X[3];
        TriReport rep;
        tri_try_++;
        const int st = vio_triangulate(v.n, R, p, v.f, 2, X, &rep);
        const float rms_px = rep.rms_angle * opt_.focal;
        const bool ok = st == 0 && rep.status == 0 && rep.parallax_deg >= opt_.tri_min_parallax_deg &&
                        rms_px <= opt_.tri_max_rms_px && rep.depth0 >= opt_.min_depth && rep.depth0 <= opt_.max_depth;
        if (!ok) {
            lm_.erase(e.first);
            continue;
        }
        tri_ok_++;
        Landmark &L = lm_[e.first];
        for (int a = 0; a < 3; a++) L.X[a] = X[a];
        L.n_kf = v.n, L.rms_px = rms_px, L.last_kf = newest.index;
    }
}

}  // namespace pipe
}  // namespace vio
