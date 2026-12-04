#include "map.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "geom.h"
#include "vio/arena.h"
#include "vio/hamming.h"
#include "vio/pnp.h"

namespace vio {
namespace pipe {

void Map::add_keyframe(const Keyframe &kf, const std::vector<KfFeat> &feat, const std::unordered_map<int, Landmark> &L,
                       const std::unordered_map<int, int> &assoc)
{
    std::unordered_map<int, const KfFeat *> fid;
    for (const auto &f : feat)
        if (f.has_desc) fid[f.id] = &f;
    const int host = (int)kf_.size();
    int added = 0;
    for (const auto &o : kf.obs) {
        if (by_track_.count(o.id) || assoc.count(o.id)) continue;  // already a map point / tied to one
        auto it = L.find(o.id);
        auto jt = fid.find(o.id);
        if (it == L.end() || jt == fid.end() || it->second.n_kf < 2) continue;
        MapPoint p;
        p.track = o.id;
        p.host = host;
        p.hx = o.x, p.hy = o.y;
        for (int a = 0; a < 3; a++) p.X[a] = it->second.X[a];
        p.desc = jt->second->desc;
        by_track_[o.id] = (int)pt_.size();
        pt_.push_back(p);
        added++;
    }
    (void)added;
    kf_.push_back(MapKf{kf.t, kf.T_wc});  // one map keyframe per window keyframe (indices stay simple)
}

void Map::associate(const Keyframe &cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                    const std::unordered_map<int, Landmark> &L, const std::unordered_map<int, int> &assoc,
                    std::vector<unsigned char> &mem, std::vector<std::pair<int, int>> *out, AssocStats *st,
                    std::vector<std::string> *cand_log) const
{
    *st = AssocStats();
    if (pt_.empty() || feat.empty()) return;
    const Pose &T = cur.T_wc;
    const double cz[3] = {T.R[2], T.R[5], T.R[8]};  // optical axis in the world
    std::vector<char> host_ok(kf_.size(), 0);
    for (size_t k = 0; k < kf_.size(); k++) {
        const Pose &H = kf_[k].T_wc;
        const double d[3] = {H.p[0] - T.p[0], H.p[1] - T.p[1], H.p[2] - T.p[2]};
        const double hz[3] = {H.R[2], H.R[5], H.R[8]};
        host_ok[k] = g3::norm(d) < o.radius_m && cz[0] * hz[0] + cz[1] * hz[1] + cz[2] * hz[2] > 0.5 &&
                     cur.t - kf_[k].t > o.min_age_s;
    }
    std::unordered_map<int, char> cur_ids;
    for (const auto &f : feat) cur_ids[f.id] = 1;
    // candidates: projection into the current keyframe
    struct M {
        int p, f, d;
    };
    std::vector<M> best_of_feat(feat.size(), M{-1, -1, 1 << 20});
    const float r2 = (o.search_px / cam.fx) * (o.search_px / cam.fx);
    for (size_t i = 0; i < pt_.size(); i++) {
        const MapPoint &p = pt_[i];
        if (!host_ok[p.host] || L.count(p.track) || cur_ids.count(p.track)) continue;  // its own track is still alive
        float x, y;
        if (!project_norm(T, p.X, &x, &y)) continue;
        st->candidates++;
        int lev = 0;  // v2: expected pyramid level from the distance ratio host / current
        if (o.v2) {
            const Pose &H = kf_[p.host].T_wc;
            const double dh = std::sqrt((p.X[0] - H.p[0]) * (p.X[0] - H.p[0]) + (p.X[1] - H.p[1]) * (p.X[1] - H.p[1]) + (p.X[2] - H.p[2]) * (p.X[2] - H.p[2]));
            const double dc = std::sqrt((p.X[0] - T.p[0]) * (p.X[0] - T.p[0]) + (p.X[1] - T.p[1]) * (p.X[1] - T.p[1]) + (p.X[2] - T.p[2]) * (p.X[2] - T.p[2]));
            lev = (int)std::lround(std::log(std::max(dh / std::max(dc, 1e-3), 1e-3)) / std::log((double)o.v2_scale));
            if (lev < -1 || lev > o.v2_levels) continue;  // far outside the pyramid
        }
        int b1 = 1 << 20, b2 = 1 << 20, bf = -1;
        for (size_t j = 0; j < feat.size(); j++) {
            const KfFeat &f = feat[j];
            if (!f.has_desc || assoc.count(f.id)) continue;
            if (o.v2 && std::abs(f.octave - lev) > 1) continue;
            const float dx = f.x - x, dy = f.y - y;
            const float sc = o.v2 ? std::pow(o.v2_scale, (float)f.octave) : 1.0f;
            if (dx * dx + dy * dy > r2 * sc * sc) continue;
            const int d = vio_hamming256(p.desc.data(), f.desc.data());
            if (d < b1) b2 = b1, b1 = d, bf = (int)j;
            else if (d < b2) b2 = d;
        }
        if (cand_log && bf >= 0) {  // every best candidate, before the tests (GT study of the matching)
            char b[200];
            std::snprintf(b, sizeof b, "covis cand %.6f %.6f %.6f %.6f %.6f %.6f %d %d %.2f\n", kf_[p.host].t, p.hx, p.hy, cur.t, feat[bf].x,
                          feat[bf].y, b1, b2 < (1 << 20) ? b2 : 999, cam.fx * std::hypot(feat[bf].x - x, feat[bf].y - y));
            cand_log->push_back(b);
        }
        if (bf < 0 || b1 > o.max_hamming || (b2 < (1 << 20) && b1 > o.ratio * b2)) continue;
        if (b1 < best_of_feat[bf].d) best_of_feat[bf] = M{(int)i, bf, b1};
    }
    std::vector<M> m;
    for (const auto &b : best_of_feat)
        if (b.p >= 0) m.push_back(b);
    st->matches = (int)m.size();
    if ((int)m.size() < o.min_matches) {
        st->reject = 1;
        return;
    }
    const int n = (int)m.size();
    std::vector<float> fx(n), fy(n), fz(n), X(n), Y(n), Z(n), u(n), v(n);
    for (int i = 0; i < n; i++) {
        const KfFeat &f = feat[m[i].f];
        const float nn = std::sqrt(f.x * f.x + f.y * f.y + 1.0f);
        fx[i] = f.x / nn, fy[i] = f.y / nn, fz[i] = 1.0f / nn;
        const MapPoint &p = pt_[m[i].p];
        X[i] = p.X[0], Y[i] = p.X[1], Z[i] = p.X[2];
        u[i] = f.u, v[i] = f.v;
    }
    const float up_c[3] = {(float)T.R[6], (float)T.R[7], (float)T.R[8]};  // world z in the camera
    PnpOptions po;
    vio_pnp_default_options(&po, cam.fx);
    po.min_inliers = o.pnp_min_inliers;
    po.thr = o.pnp_thr_px / cam.fx;
    po.seed = (unsigned)(cur.index * 2654435761u);
    PnpReport rep;
    float Rw[9], pw[3];
    std::vector<unsigned char> inl(n, 0);
    VioArena arena;
    vio_arena_init(&arena, mem.data(), mem.size());
    vio_pnp_ransac_up(n, fx.data(), fy.data(), fz.data(), X.data(), Y.data(), Z.data(), up_c, &cam, u.data(), v.data(), Rw, pw,
                      inl.data(), &arena, &po, &rep);
    st->pnp_status = rep.status, st->pnp_accepted = rep.accepted, st->inliers = rep.inliers;
    st->pnp_reason = rep.reject_reason, st->ransac_inliers = rep.ransac_inliers, st->pnp_rms = rep.rms_px;
    st->sigma_pos = rep.sigma_pos, st->sigma_rot = rep.sigma_rot_deg;
    if (rep.status != 0 || !rep.accepted || rep.inliers < o.min_inlier_ratio * n) {
        st->reject = 2;
        return;
    }
    double Rd[9], Rr[9], w[3];
    for (int i = 0; i < 9; i++) Rd[i] = Rw[i];
    g3::mtm(T.R, Rd, Rr);
    g3::log_so3(Rr, w);
    const double dp[3] = {pw[0] - T.p[0], pw[1] - T.p[1], pw[2] - T.p[2]};
    st->dp = g3::norm(dp), st->drot_deg = g3::norm(w) * 180.0 / M_PI;
    for (int i = 0; i < 9; i++) st->R_wc[i] = Rd[i];
    for (int i = 0; i < 3; i++) st->p_wc[i] = pw[i];
    if (st->dp > o.max_dp || st->drot_deg > o.max_drot_deg) {
        st->reject = 3;
        return;
    }
    for (int i = 0; i < n; i++)
        if (inl[i]) out->push_back({feat[m[i].f].id, m[i].p});
}

}  // namespace pipe
}  // namespace vio
