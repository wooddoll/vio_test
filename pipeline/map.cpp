#include "map.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>

#include "geom.h"
#include "vio/arena.h"
#include "vio/hamming.h"
#include "vio/pnp.h"
#include "vio/pose_only.h"

namespace vio {
namespace pipe {

void Map::add_keyframe(const Keyframe &kf, const std::vector<KfFeat> &feat, const std::unordered_map<int, Landmark> &L,
                       const std::unordered_map<int, int> &assoc, const Pose *C, bool refresh, long fresh_kf)
{
    std::unordered_map<int, const KfFeat *> fid;
    for (const auto &f : feat)
        if (f.has_desc) fid[f.id] = &f;
    const int host = (int)kf_.size();
    MapKf mk;
    mk.t = kf.t;
    mk.T_raw = kf.T_wc;
    {  // the window rotation drifts off orthonormal (~1e-5); chaining through inverse(T_raw) would accumulate it
        double *R = mk.T_raw.R, *r0 = R, *r1 = R + 3, *r2 = R + 6;
        double n0 = std::sqrt(r0[0] * r0[0] + r0[1] * r0[1] + r0[2] * r0[2]);
        for (int a = 0; a < 3; a++) r0[a] /= n0;
        const double d = r0[0] * r1[0] + r0[1] * r1[1] + r0[2] * r1[2];
        for (int a = 0; a < 3; a++) r1[a] -= d * r0[a];
        double n1 = std::sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
        for (int a = 0; a < 3; a++) r1[a] /= n1;
        r2[0] = r0[1] * r1[2] - r0[2] * r1[1], r2[1] = r0[2] * r1[0] - r0[0] * r1[2], r2[2] = r0[0] * r1[1] - r0[1] * r1[0];
    }
    mk.T_wc = C ? compose(*C, mk.T_raw) : mk.T_raw;
    for (const auto &o : kf.obs) {
        int ip = -1;
        auto at = assoc.find(o.id);
        auto bt = by_track_.find(o.id);
        if (at != assoc.end()) {  // linked to an old map point (revisit): its observations continue there
            ip = at->second;
            by_track_[o.id] = ip;
            pt_[ip].relinked = true;
        } else if (bt != by_track_.end()) {
            ip = bt->second;
            auto jt = fid.find(o.id);
            if (!pt_[ip].has_desc && jt != fid.end()) {  // first keyframe with a descriptor of this track: it becomes the host
                MapPoint &p = pt_[ip];
                p.desc = jt->second->desc, p.has_desc = true;
                p.host = host, p.hx = o.x, p.hy = o.y;
                p.host_prior = true;
            }
        } else {
            auto it = L.find(o.id);
            if (it == L.end() || it->second.n_kf < 2 || it->second.last_kf < fresh_kf) continue;  // stale estimates stay out
            auto jt = fid.find(o.id);
            MapPoint p;
            p.track = o.id;
            p.host = host;
            p.hx = o.x, p.hy = o.y;
            p.host_prior = true;
            double Xr[3] = {it->second.X[0], it->second.X[1], it->second.X[2]}, Xm[3];
            if (C) {
                g3::mv(C->R, Xr, Xm);
                for (int a = 0; a < 3; a++) Xm[a] += C->p[a];
            } else {
                for (int a = 0; a < 3; a++) Xm[a] = Xr[a];
            }
            for (int a = 0; a < 3; a++) p.X[a] = (float)Xm[a];
            p.has_desc = jt != fid.end();
            if (p.has_desc) p.desc = jt->second->desc;
            else p.desc.fill(0);
            ip = (int)pt_.size();
            by_track_[o.id] = ip;
            pt_.push_back(p);
        }
        mk.obs.push_back({ip, o.x, o.y, true});
        pt_[ip].n_obs++;
    }
    kf_.push_back(mk);  // one map keyframe per window keyframe (indices stay simple)
    if (refresh) {  // tracks still in the window: the window estimate (with the IMU) replaces the map snapshot
        for (const auto &e : L) {
            auto bt = by_track_.find(e.first);
            if (bt == by_track_.end() || e.second.n_kf < 2 || e.second.last_kf < fresh_kf || pt_[bt->second].relinked) continue;
            double Xr[3] = {e.second.X[0], e.second.X[1], e.second.X[2]}, Xm[3];
            if (C) {
                g3::mv(C->R, Xr, Xm);
                for (int a = 0; a < 3; a++) Xm[a] += C->p[a];
            } else {
                for (int a = 0; a < 3; a++) Xm[a] = Xr[a];
            }
            for (int a = 0; a < 3; a++) pt_[bt->second].X[a] = (float)Xm[a];
        }
    }
}

namespace {

// 4-DoF retraction (roll and pitch are observable for VIO and kept): R <- Rz(d0) R, p <- p + d[1..3]
void retract(Pose *T, const double *d)
{
    double Rz[9], R[9];
    g3::rot_z(d[0], Rz);
    g3::mm(Rz, T->R, R);
    std::memcpy(T->R, R, sizeof R);
    for (int a = 0; a < 3; a++) T->p[a] += d[1 + a];
}

// relative pose prior residual (6): log(Rm^T Ri^T Rj), Ri^T (pj - pi) - pm
// Ti^-1 Tj
Pose rel_raw(const Pose &Ti, const Pose &Tj)
{
    Pose M;
    double d[3] = {Tj.p[0] - Ti.p[0], Tj.p[1] - Ti.p[1], Tj.p[2] - Ti.p[2]};
    g3::mtm(Ti.R, Tj.R, M.R);
    g3::mtv(Ti.R, d, M.p);
    return M;
}

void prior_res(const Pose &Ti, const Pose &Tj, const Pose &M, double *r)
{
    double Rrel[9], E[9], d[3], prel[3];
    g3::mtm(Ti.R, Tj.R, Rrel);
    g3::mtm(M.R, Rrel, E);
    g3::log_so3(E, r);
    for (int a = 0; a < 3; a++) d[a] = Tj.p[a] - Ti.p[a];
    g3::mtv(Ti.R, d, prel);
    for (int a = 0; a < 3; a++) r[3 + a] = prel[a] - M.p[a];
}

bool chol_solve(std::vector<double> &A, std::vector<double> &b, int n)  // in place, A row-major SPD
{
    for (int j = 0; j < n; j++) {
        double s = A[j * n + j];
        for (int k = 0; k < j; k++) s -= A[j * n + k] * A[j * n + k];
        if (s <= 1e-12) return false;
        const double l = std::sqrt(s);
        A[j * n + j] = l;
        for (int i = j + 1; i < n; i++) {
            double t = A[i * n + j];
            for (int k = 0; k < j; k++) t -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = t / l;
        }
    }
    for (int i = 0; i < n; i++) {
        double t = b[i];
        for (int k = 0; k < i; k++) t -= A[i * n + k] * b[k];
        b[i] = t / A[i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double t = b[i];
        for (int k = i + 1; k < n; k++) t -= A[k * n + i] * b[k];
        b[i] = t / A[i * n + i];
    }
    return true;
}

bool inv3(const double *A, double *B)
{
    const double c0 = A[4] * A[8] - A[5] * A[7], c1 = A[5] * A[6] - A[3] * A[8], c2 = A[3] * A[7] - A[4] * A[6];
    const double det = A[0] * c0 + A[1] * c1 + A[2] * c2;
    if (std::abs(det) < 1e-18) return false;
    const double id = 1.0 / det;
    B[0] = c0 * id, B[1] = (A[2] * A[7] - A[1] * A[8]) * id, B[2] = (A[1] * A[5] - A[2] * A[4]) * id;
    B[3] = c1 * id, B[4] = (A[0] * A[8] - A[2] * A[6]) * id, B[5] = (A[2] * A[3] - A[0] * A[5]) * id;
    B[6] = c2 * id, B[7] = (A[1] * A[6] - A[0] * A[7]) * id, B[8] = (A[0] * A[4] - A[1] * A[3]) * id;
    return true;
}

}  // namespace

bool Map::covis_ba(const MapOptions &o, float focal, CovisStats *st)
{
    if (!o.cba_cont) return covis_core(o, focal, st);
    const auto tic = std::chrono::steady_clock::now();
    MapOptions ol = o;  // link solve: free block against the old linked keyframes only (no neighbours, no write-back)
    ol.cba_cont = false, ol.cba_writeback = false;
    CovisStats sl;
    const bool ok = covis_core(ol, focal, &sl);
    if (ok) distribute(sl.T_new, sl.k_link);
    MapOptions orf = o;  // local refinement with the neighbours, written back
    orf.cba_min_links = 1 << 30;
    orf.cba_sig_rot = o.cba_ref_sig_rot, orf.cba_sig_pos = o.cba_ref_sig_pos;
    CovisStats sr;
    covis_core(orf, focal, &sr);
    *st = sl;
    st->nb = sr.nb, st->wb = sr.wb, st->dist = ok, st->dropped = sr.dropped;
    st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
    return ok;
}

void Map::distribute(const Pose &T_new, int k_link)
{
    const int K = (int)kf_.size();
    if (k_link < 0 || k_link >= K - 1) return;
    const Pose &C = kf_[K - 1].T_wc;
    double D[9];
    g3::mmt(T_new.R, C.R, D);
    const double yaw = std::atan2(D[3], D[0]);
    const double c0[3] = {C.p[0], C.p[1], C.p[2]}, dp[3] = {T_new.p[0] - C.p[0], T_new.p[1] - C.p[1], T_new.p[2] - C.p[2]};
    std::vector<double> s(K, 0.0);
    for (int k = k_link + 1; k < K; k++) s[k] = s[k - 1] + std::sqrt((kf_[k].T_wc.p[0] - kf_[k - 1].T_wc.p[0]) * (kf_[k].T_wc.p[0] - kf_[k - 1].T_wc.p[0]) +
                                                                      (kf_[k].T_wc.p[1] - kf_[k - 1].T_wc.p[1]) * (kf_[k].T_wc.p[1] - kf_[k - 1].T_wc.p[1]) +
                                                                      (kf_[k].T_wc.p[2] - kf_[k - 1].T_wc.p[2]) * (kf_[k].T_wc.p[2] - kf_[k - 1].T_wc.p[2]));
    const double S = std::max(s[K - 1], 1e-9);
    auto move = [&](double w, double *x) {  // x <- Rz(w yaw)(x - c0) + c0 + w dp
        const double a = w * yaw, ca = std::cos(a), sa = std::sin(a);
        const double rx = x[0] - c0[0], ry = x[1] - c0[1];
        x[0] = ca * rx - sa * ry + c0[0] + w * dp[0];
        x[1] = sa * rx + ca * ry + c0[1] + w * dp[1];
        x[2] += w * dp[2];
    };
    std::vector<double> wk(K, 0.0);
    for (int k = k_link + 1; k < K; k++) {
        const double w = s[k] / S;
        wk[k] = w;
        Pose &T = kf_[k].T_wc;
        move(w, T.p);
        const double a = w * yaw, ca = std::cos(a), sa = std::sin(a);
        const double Rz[9] = {ca, -sa, 0, sa, ca, 0, 0, 0, 1};
        double R2[9];
        g3::mm(Rz, T.R, R2);
        std::memcpy(T.R, R2, sizeof R2);
    }
    for (auto &p : pt_) {
        if (p.host <= k_link) continue;
        double x[3] = {p.X[0], p.X[1], p.X[2]};
        move(wk[p.host], x);
        for (int a = 0; a < 3; a++) p.X[a] = (float)x[a];
    }
}

void Map::extra_step(std::vector<KfFeat> &&det, const std::vector<std::pair<int, int>> &links, const MapOptions &o, float focal, XStats *st)
{
    const auto tic = std::chrono::steady_clock::now();
    *st = XStats();
    const int K = (int)kf_.size();
    if (K == 0) return;
    const int n = K - 1;
    MapKf &N = kf_[n];
    N.det = std::move(det);
    N.det_pt.assign(N.det.size(), -1);
    std::unordered_map<int, char> in_n;
    for (const auto &ob : N.obs) in_n[ob.pt] = 1;
    for (const auto &l : links) {  // relinks of detections accepted in the window
        if (l.first < 0 || l.first >= (int)N.det.size() || l.second < 0 || l.second >= (int)pt_.size() || in_n.count(l.second)) continue;
        const KfFeat &f = N.det[l.first];
        N.obs.push_back({l.second, f.x, f.y});
        N.det_pt[l.first] = l.second;
        pt_[l.second].n_obs++, pt_[l.second].relinked = true;
        in_n[l.second] = 1;
        st->linked++;
    }
    const float tr = o.xp_track_px / focal;
    for (size_t i = 0; i < N.det.size(); i++) {  // detections next to a KLT track are that track's point
        if (N.det_pt[i] != -1) continue;
        for (const auto &ob : N.obs)
            if (std::abs(ob.x - N.det[i].x) < tr && std::abs(ob.y - N.det[i].y) < tr) {
                N.det_pt[i] = -2;
                break;
            }
    }
    // grid of the free detections (normalized coordinates)
    const float cell = 32.0f / focal;
    std::unordered_map<long, std::vector<int>> grid;
    auto key = [&](float x, float y) { return (long)std::floor(x / cell) * 100003L + (long)std::floor(y / cell); };
    for (size_t i = 0; i < N.det.size(); i++)
        if (N.det_pt[i] == -1) grid[key(N.det[i].x, N.det[i].y)].push_back((int)i);
    const Pose &T = N.T_wc;
    // (a) projection search: points seen by the newest map keyframes
    std::unordered_map<int, char> cand;
    for (int k = std::max(0, n - o.xp_proj_kf); k < n; k++)
        for (const auto &ob : kf_[k].obs)
            if (!in_n.count(ob.pt) && pt_[ob.pt].has_desc) cand[ob.pt] = 1;
    std::vector<int> best_pt(N.det.size(), -1), best_d(N.det.size(), 1 << 20);
    for (const auto &c : cand) {
        const MapPoint &p = pt_[c.first];
        double d[3] = {p.X[0] - T.p[0], p.X[1] - T.p[1], p.X[2] - T.p[2]}, Xc[3];
        g3::mtv(T.R, d, Xc);
        if (Xc[2] < 0.1) continue;
        const float x = (float)(Xc[0] / Xc[2]), y = (float)(Xc[1] / Xc[2]);
        int b1 = 1 << 20, b2 = 1 << 20, bi = -1;
        const long cx = (long)std::floor(x / cell), cy = (long)std::floor(y / cell);
        for (long gx = cx - 1; gx <= cx + 1; gx++)
            for (long gy = cy - 1; gy <= cy + 1; gy++) {
                auto it = grid.find(gx * 100003L + gy);
                if (it == grid.end()) continue;
                for (int i : it->second) {
                    const KfFeat &f = N.det[i];
                    const float r = o.xp_proj_px / focal * std::pow(o.xp_scale, (float)f.octave);
                    if (std::abs(f.x - x) > r || std::abs(f.y - y) > r) continue;
                    const int h = vio_hamming256(p.desc.data(), f.desc.data());
                    if (h < b1) b2 = b1, b1 = h, bi = i;
                    else if (h < b2) b2 = h;
                }
            }
        if (bi < 0 || b1 > o.xp_hamming || (b2 < (1 << 20) && b1 > o.xp_ratio * b2)) continue;
        if (b1 < best_d[bi]) best_d[bi] = b1, best_pt[bi] = c.first;
    }
    for (size_t i = 0; i < N.det.size(); i++) {
        if (best_pt[i] < 0) continue;
        N.obs.push_back({best_pt[i], N.det[i].x, N.det[i].y});
        N.det_pt[i] = best_pt[i];
        pt_[best_pt[i]].n_obs++;
        static const bool xdbg = std::getenv("E8_XP_DBG") != nullptr;
        if (xdbg) {
            const MapPoint &p = pt_[best_pt[i]];
            std::fprintf(stderr, "covis assoc %.6f %.6f %.6f %.6f %.6f %.6f 6\n", kf_[p.host].t, p.hx, p.hy, N.t, N.det[i].x, N.det[i].y);
        }
        in_n[best_pt[i]] = 1;
        st->proj++;
    }
    // (b) new points against the free detections of the previous keyframes. Triangulated with the raw VIO
    // poses (VIO scale; map poses would hand a refinement bias on to the new points, which then pull the next
    // refinement the same way), then moved into the map frame of the newest keyframe.
    const Pose &Tn = o.xp_raw ? N.T_raw : N.T_wc;
    Pose Ir;  // inverse of the raw pose
    for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) Ir.R[3 * r + c] = N.T_raw.R[3 * c + r];
    g3::mv(Ir.R, N.T_raw.p, Ir.p);
    for (double &x : Ir.p) x = -x;
    const Pose Cn = compose(N.T_wc, Ir);
    const double cn[3] = {Tn.p[0], Tn.p[1], Tn.p[2]};
    const double epi = o.xp_epi_px / focal, rep = o.xp_reproj_px / focal;
    for (int m = n - 1; m >= std::max(0, n - o.xp_prev); m--) {
        MapKf &Mk = kf_[m];
        static const int only_gap = std::getenv("E8_XP_ONLYGAP") ? std::atoi(std::getenv("E8_XP_ONLYGAP")) : 0;
        if (Mk.det.empty() || (only_gap > 0 && n - m != only_gap)) continue;
        const Pose &Tm = o.xp_raw ? Mk.T_raw : Mk.T_wc;
        const double cm[3] = {Tm.p[0], Tm.p[1], Tm.p[2]};
        const double bl[3] = {cn[0] - cm[0], cn[1] - cm[1], cn[2] - cm[2]};
        if (g3::norm(bl) < 0.02) continue;
        // world bearings of m's free detections
        std::vector<int> fm;
        std::vector<std::array<double, 3>> wm;
        for (size_t j = 0; j < Mk.det.size(); j++) {  // xp_fuse: all detections compete (a used partner must not leave a wrong one to win)
            if (!o.xp_fuse && Mk.det_pt[j] != -1) continue;
            const double b[3] = {Mk.det[j].x, Mk.det[j].y, 1.0};
            std::array<double, 3> w;
            g3::mv(Tm.R, b, w.data());
            fm.push_back((int)j), wm.push_back(w);
        }
        if (fm.empty()) continue;
        std::vector<int> taken_m(Mk.det.size(), 0);
        for (size_t i = 0; i < N.det.size(); i++) {
            if (N.det_pt[i] != -1) continue;
            const double b[3] = {N.det[i].x, N.det[i].y, 1.0};
            double wn[3];
            g3::mv(Tn.R, b, wn);
            // epipolar plane through both centers and this ray
            double nrm[3] = {bl[1] * wn[2] - bl[2] * wn[1], bl[2] * wn[0] - bl[0] * wn[2], bl[0] * wn[1] - bl[1] * wn[0]};
            const double nn = g3::norm(nrm);
            if (nn < 1e-9) continue;
            for (auto &v : nrm) v /= nn;
            int b1 = 1 << 20, b2 = 1 << 20, bj = -1;
            for (size_t q = 0; q < fm.size(); q++) {
                const auto &w = wm[q];
                const double s = std::abs(nrm[0] * w[0] + nrm[1] * w[1] + nrm[2] * w[2]) / std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
                if (s > epi) continue;
                const int h = vio_hamming256(N.det[i].desc.data(), Mk.det[fm[q]].desc.data());
                if (h < b1) b2 = b1, b1 = h, bj = (int)q;
                else if (h < b2) b2 = h;
            }
            if (bj < 0 || b1 > o.xp_hamming || (b2 < (1 << 20) && b1 > o.xp_ratio * b2) || taken_m[fm[bj]]) continue;
            const int used = Mk.det_pt[fm[bj]];
            if (used == -2) continue;  // next to a KLT track in Mk: that track's point
            if (used >= 0) {           // already a map point: fuse (one more observation), no new point
                if (!in_n.count(used)) {
                    N.obs.push_back({used, N.det[i].x, N.det[i].y});
                    N.det_pt[i] = used, taken_m[fm[bj]] = 1;
                    pt_[used].n_obs++;
                    in_n[used] = 1;
                    st->fused++;
                }
                continue;
            }
            // midpoint triangulation of cm + s wm, cn + t wn
            const auto &w1 = wm[bj];
            const double a = w1[0] * w1[0] + w1[1] * w1[1] + w1[2] * w1[2], bb = w1[0] * wn[0] + w1[1] * wn[1] + w1[2] * wn[2];
            const double c = wn[0] * wn[0] + wn[1] * wn[1] + wn[2] * wn[2];
            const double dd = w1[0] * bl[0] + w1[1] * bl[1] + w1[2] * bl[2], e = wn[0] * bl[0] + wn[1] * bl[1] + wn[2] * bl[2];
            const double den = a * c - bb * bb;
            if (den < 1e-12) continue;
            const double s1 = (dd * c - bb * e) / den, t1 = (bb * dd - a * e) / den;  // cm + s1 w1 ~ cn + t1 wn
            if (s1 <= 0 || t1 <= 0) continue;
            double X[3];
            for (int k = 0; k < 3; k++) X[k] = 0.5 * (cm[k] + s1 * w1[k] + cn[k] + t1 * wn[k]);
            const double cosp = bb / std::sqrt(a * c);
            if (std::acos(std::max(-1.0, std::min(1.0, cosp))) * 180.0 / M_PI < o.xp_min_par_deg) continue;
            auto reproj = [&](const Pose &P, const KfFeat &f) {
                double d[3] = {X[0] - P.p[0], X[1] - P.p[1], X[2] - P.p[2]}, Xc[3];
                g3::mtv(P.R, d, Xc);
                if (Xc[2] < 0.1 || Xc[2] > 40.0) return 1e9;
                return std::hypot(Xc[0] / Xc[2] - f.x, Xc[1] / Xc[2] - f.y);
            };
            const KfFeat &fmj = Mk.det[fm[bj]];
            if (reproj(Tm, fmj) > rep || reproj(Tn, N.det[i]) > rep) continue;
            if (o.xp_raw) {
                double Xm[3];
                g3::mv(Cn.R, X, Xm);
                for (int k = 0; k < 3; k++) X[k] = Xm[k] + Cn.p[k];
            }
            MapPoint p;
            const int ip = (int)pt_.size();
            p.track = -1000000 - ip;  // no KLT track
            p.host = m, p.hx = fmj.x, p.hy = fmj.y;
            for (int k = 0; k < 3; k++) p.X[k] = (float)X[k];
            p.desc = fmj.desc, p.has_desc = true;
            p.n_obs = 2;
            pt_.push_back(p);
            Mk.obs.push_back({ip, fmj.x, fmj.y});
            N.obs.push_back({ip, N.det[i].x, N.det[i].y});
            Mk.det_pt[fm[bj]] = ip, N.det_pt[i] = ip, taken_m[fm[bj]] = 1;
            static const bool xdbg2 = std::getenv("E8_XP_DBG") != nullptr;
            if (xdbg2) {
                double dN[3] = {X[0] - N.T_wc.p[0], X[1] - N.T_wc.p[1], X[2] - N.T_wc.p[2]}, Xc[3];
                g3::mtv(N.T_wc.R, dN, Xc);
                std::fprintf(stderr, "xpnew %.6f %.6f %.6f %.6f %.6f %.6f %d %.4f %d\n", Mk.t, fmj.x, fmj.y, N.t, N.det[i].x, N.det[i].y, n - m, Xc[2], fmj.octave);
            }
            st->created++;
        }
    }
    const int drop = n - o.xp_prev - 1;  // detections are only needed by the newest keyframes
    if (drop >= 0) {
        std::vector<KfFeat>().swap(kf_[drop].det);
        std::vector<int>().swap(kf_[drop].det_pt);
    }
    st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
}

int Map::track_local(const Pose &T, double t_cur, const std::vector<KfFeat> &det, const std::vector<char> &det_ok,
                     const std::unordered_map<int, Landmark> &L, const MapOptions &o, float focal, std::vector<std::pair<int, int>> *out) const
{
    out->clear();
    if (det.empty() || pt_.empty()) return 0;
    const double cz[3] = {T.R[2], T.R[5], T.R[8]};
    std::vector<char> seen(pt_.size(), 0);
    const float cell = 32.0f / focal;
    std::unordered_map<long, std::vector<int>> grid;
    for (size_t i = 0; i < det.size(); i++)
        if (det_ok[i]) grid[(long)std::floor(det[i].x / cell) * 100003L + (long)std::floor(det[i].y / cell)].push_back((int)i);
    std::vector<int> best_pt(det.size(), -1), best_d(det.size(), 1 << 20);
    for (const auto &k : kf_) {
        if (t_cur - k.t < o.min_age_s) continue;
        const double d[3] = {k.T_wc.p[0] - T.p[0], k.T_wc.p[1] - T.p[1], k.T_wc.p[2] - T.p[2]};
        const double hz[3] = {k.T_wc.R[2], k.T_wc.R[5], k.T_wc.R[8]};
        if (g3::norm(d) > o.radius_m || cz[0] * hz[0] + cz[1] * hz[1] + cz[2] * hz[2] < 0.5) continue;
        for (const auto &ob : k.obs) {
            if (seen[ob.pt]) continue;
            seen[ob.pt] = 1;
            const MapPoint &p = pt_[ob.pt];
            if (!p.has_desc || L.count(p.track) || p.n_obs < o.tl_min_nobs || (o.tl_mature && !p.mature)) continue;  // its KLT track is still a window landmark
            double e[3] = {p.X[0] - T.p[0], p.X[1] - T.p[1], p.X[2] - T.p[2]}, Xc[3];
            g3::mtv(T.R, e, Xc);
            if (Xc[2] < 0.1) continue;
            const float x = (float)(Xc[0] / Xc[2]), y = (float)(Xc[1] / Xc[2]);
            int b1 = 1 << 20, b2 = 1 << 20, bi = -1;
            const long cx = (long)std::floor(x / cell), cy = (long)std::floor(y / cell);
            for (long gx = cx - 1; gx <= cx + 1; gx++)
                for (long gy = cy - 1; gy <= cy + 1; gy++) {
                    auto it = grid.find(gx * 100003L + gy);
                    if (it == grid.end()) continue;
                    for (int i : it->second) {
                        const KfFeat &f = det[i];
                        const float r = o.tl_px / focal * std::pow(o.xp_scale, (float)f.octave);
                        if (std::abs(f.x - x) > r || std::abs(f.y - y) > r) continue;
                        const int h = vio_hamming256(p.desc.data(), f.desc.data());
                        if (h < b1) b2 = b1, b1 = h, bi = i;
                        else if (h < b2) b2 = h;
                    }
                }
            if (bi < 0 || b1 > o.xp_hamming || (b2 < (1 << 20) && b1 > o.xp_ratio * b2)) continue;
            if (b1 < best_d[bi]) best_d[bi] = b1, best_pt[bi] = ob.pt;
        }
    }
    for (size_t i = 0; i < det.size(); i++)
        if (best_pt[i] >= 0) out->push_back({(int)i, best_pt[i]});
    if ((int)out->size() < o.tl_min) out->clear();
    return (int)out->size();
}

void Map::update_index()
{
    // index new observations (keyframes may get observations after they were added: extra points with older keyframes)
    if (pidx_.size() < pt_.size()) pidx_.resize(pt_.size());
    pidx_done_.resize(kf_.size(), 0);
    for (size_t k = 0; k < kf_.size(); k++)
        for (; pidx_done_[k] < kf_[k].obs.size(); pidx_done_[k]++) {
            const int pt = kf_[k].obs[pidx_done_[k]].pt;
            if (pt >= (int)pidx_.size()) pidx_.resize(pt + 1);
            pidx_[pt].push_back({(int)k, (int)pidx_done_[k]});
        }
}

namespace {
void so3_exp(const double *w, double *R)
{
    const double th = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    const double K[9] = {0, -w[2], w[1], w[2], 0, -w[0], -w[1], w[0], 0};
    double K2[9];
    g3::mm(K, K, K2);
    const double a = th < 1e-8 ? 1.0 : std::sin(th) / th, b = th < 1e-8 ? 0.5 : (1 - std::cos(th)) / (th * th);
    for (int i = 0; i < 9; i++) R[i] = (i % 4 == 0 ? 1.0 : 0.0) + a * K[i] + b * K2[i];
}
}  // namespace

bool Map::local_ba(const MapOptions &o, float focal, LbaStats *st)
{
    const auto tic = std::chrono::steady_clock::now();
    *st = LbaStats();
    if (kf_.size() < 3) return false;
    update_index();
    const int kn = (int)kf_.size() - 1;
    // covisibility of the newest keyframe
    std::unordered_map<int, int> shared;
    for (const auto &ob : kf_[kn].obs) {
        if (ob.bad || ob.pt >= (int)pidx_.size()) continue;
        for (const auto &e : pidx_[ob.pt])
            if (e.first != kn && !kf_[e.first].obs[e.second].bad) shared[e.first]++;
    }
    if (std::getenv("E8_LBA_DBG")) {
        int n2 = 0, nklt = 0;
        for (const auto &ob : kf_[kn].obs) n2 += pidx_[ob.pt].size() >= 2, nklt += ob.prior;
        int best = 0;
        for (const auto &c : shared) best = std::max(best, c.second);
        std::fprintf(stderr, "lbacov kf %d obs %zu (klt %d) pts>=2 %d covis kfs %zu best shared %d\n", kn, kf_[kn].obs.size(), nklt, n2, shared.size(), best);
        // initial reprojection error of the newest keyframe, split by point age (keyframes since the first observation)
        std::vector<double> ea[3];
        for (const auto &ob : kf_[kn].obs) {
            const MapPoint &P = pt_[ob.pt];
            const Pose &T = kf_[kn].T_wc;
            double e[3] = {P.X[0] - T.p[0], P.X[1] - T.p[1], P.X[2] - T.p[2]}, Xc[3];
            g3::mtv(T.R, e, Xc);
            if (Xc[2] < 0.05) continue;
            int first = kn;
            for (const auto &q : pidx_[ob.pt]) first = std::min(first, q.first);
            const int age = kn - first, b = age == 0 ? 0 : (age <= 3 ? 1 : 2);
            ea[b].push_back(focal * std::hypot(Xc[0] / Xc[2] - ob.x, Xc[1] / Xc[2] - ob.y));
        }
        std::fprintf(stderr, "lbares kf %d", kn);
        for (int b = 0; b < 3; b++) {
            auto &v = ea[b];
            std::sort(v.begin(), v.end());
            std::fprintf(stderr, " | age%s n %zu p50 %.2f p90 %.2f", b == 0 ? "0" : (b == 1 ? "1-3" : "4+"), v.size(), v.empty() ? 0.0 : v[v.size() / 2],
                         v.empty() ? 0.0 : v[v.size() * 9 / 10]);
        }
        std::fprintf(stderr, "\n");
        if (std::getenv("E8_LBA_NOOPT")) return false;
    }
    std::vector<std::pair<int, int>> cv(shared.begin(), shared.end());
    std::sort(cv.begin(), cv.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first > b.first; });
    std::vector<int> local = {kn};
    for (const auto &c : cv)
        if ((int)local.size() < o.lba_n_local && c.second >= o.lba_min_shared) local.push_back(c.first);
    std::unordered_map<int, int> slot;  // map keyframe -> 0..: local first, then fixed
    for (size_t i = 0; i < local.size(); i++) slot[local[i]] = (int)i;
    // local points: seen by a local keyframe in >= 2 keyframes
    std::vector<int> pts;
    {
        std::unordered_map<int, char> seen;
        for (int k : local)
            for (const auto &ob : kf_[k].obs)
                if (!ob.bad && !seen[ob.pt]) {
                    seen[ob.pt] = 1;
                    int n = 0;
                    for (const auto &e : pidx_[ob.pt]) n += !kf_[e.first].obs[e.second].bad;
                    if (n >= 2) pts.push_back(ob.pt);
                }
    }
    // fixed: other keyframes seeing local points, the most shared first
    std::unordered_map<int, int> fcount;
    for (int p : pts)
        for (const auto &e : pidx_[p])
            if (!slot.count(e.first) && !kf_[e.first].obs[e.second].bad) fcount[e.first]++;
    std::vector<std::pair<int, int>> fc(fcount.begin(), fcount.end());
    std::sort(fc.begin(), fc.end(), [](const auto &a, const auto &b) { return a.second != b.second ? a.second > b.second : a.first > b.first; });
    const int nl = (int)local.size();
    for (const auto &f : fc) {
        if ((int)slot.size() - nl >= o.lba_n_fixed) break;
        slot[f.first] = (int)slot.size();
    }
    const int nf = (int)slot.size() - nl;
    if (nf < 1) return false;  // the gauge (and the scale) come from fixed keyframes
    std::vector<int> kfs(slot.size());
    for (const auto &e : slot) kfs[e.second] = e.first;
    // observations per point (slots in the problem)
    struct Ob {
        int s;      // slot
        int kf, oi; // map keyframe, index in its obs
        double x, y;
        bool out;
    };
    std::vector<std::vector<Ob>> po(pts.size());
    std::vector<std::array<double, 3>> X(pts.size());
    for (size_t i = 0; i < pts.size(); i++) {
        for (const auto &e : pidx_[pts[i]]) {
            auto it = slot.find(e.first);
            const auto &ob = kf_[e.first].obs[e.second];
            if (it == slot.end() || ob.bad) continue;
            po[i].push_back({it->second, e.first, e.second, ob.x, ob.y, false});
        }
        for (int a = 0; a < 3; a++) X[i][a] = pt_[pts[i]].X[a];
    }
    std::vector<Pose> T(kfs.size());
    for (size_t k = 0; k < kfs.size(); k++) T[k] = kf_[kfs[k]].T_wc;
    // VIO relative-motion priors between consecutive map keyframes in the problem (one of them local)
    struct Edge {
        int si, sj;
        Pose M;
    };
    std::vector<Edge> edges;
    if (o.lba_rel_t > 0)
        for (size_t k = 0; k < kfs.size(); k++) {
            const int i = kfs[k];
            auto jt = slot.find(i + 1);
            if (jt == slot.end() || ((int)k >= nl && jt->second >= nl)) continue;
            const MapKf &A = kf_[i];
            edges.push_back({(int)k, jt->second, A.has_rel ? A.rel : rel_raw(A.T_raw, kf_[i + 1].T_raw)});
        }
    const double wt = o.lba_rel_t > 0 ? 1.0 / (o.lba_rel_t * o.lba_rel_t * focal * focal) : 0.0;
    const double wr = o.lba_rel_r > 0 ? 1.0 / std::pow(o.lba_rel_r * M_PI / 180.0 * focal, 2) : 0.0;
    auto eres = [&](const std::vector<Pose> &Tq, const Edge &E, double *r) {
        prior_res(Tq[E.si], Tq[E.sj], E.M, r);
        for (int a = 0; a < 3; a++) r[a] *= std::sqrt(wr), r[3 + a] *= std::sqrt(wt);
    };
    auto perturb = [&](const Pose &P, int a, double eps) {
        Pose Q = P;
        if (a < 3) {
            double w[3] = {0, 0, 0}, dR[9];
            w[a] = eps;
            so3_exp(w, dR);
            g3::mm(P.R, dR, Q.R);
        } else {
            Q.p[a - 3] += eps;
        }
        return Q;
    };
    st->local = nl, st->fixed = nf, st->points = (int)pts.size();
    for (const auto &v : po) st->obs += (int)v.size();
    const double hd = o.lba_huber_px / focal;
    // residual and Jacobians of one observation; false when behind the camera
    auto lin = [&](const Pose &P, const double *Xw, const Ob &b, double *r, double *Jx, double *Jt) {
        const double e[3] = {Xw[0] - P.p[0], Xw[1] - P.p[1], Xw[2] - P.p[2]};
        double Xc[3];
        g3::mtv(P.R, e, Xc);
        if (Xc[2] < 0.05) return false;
        const double iz = 1.0 / Xc[2];
        r[0] = Xc[0] * iz - b.x, r[1] = Xc[1] * iz - b.y;
        const double Jp[6] = {iz, 0, -Xc[0] * iz * iz, 0, iz, -Xc[1] * iz * iz};
        // d Xc / d X = R^T; d Xc / d dtheta = [Xc]x; d Xc / d dp = -R^T
        for (int a = 0; a < 2; a++) {
            for (int j = 0; j < 3; j++) {
                double v = 0;
                for (int c = 0; c < 3; c++) v += Jp[3 * a + c] * P.R[j * 3 + c];  // (R^T)[c][j] = R[j][c]
                Jx[3 * a + j] = v;
                Jt[6 * a + 3 + j] = -v;
            }
            const double S[9] = {0, -Xc[2], Xc[1], Xc[2], 0, -Xc[0], -Xc[1], Xc[0], 0};
            for (int j = 0; j < 3; j++) Jt[6 * a + j] = Jp[3 * a] * S[j] + Jp[3 * a + 1] * S[3 + j] + Jp[3 * a + 2] * S[6 + j];
        }
        return true;
    };
    auto cost = [&](const std::vector<Pose> &Tq, const std::vector<std::array<double, 3>> &Xq) {
        double c = 0;
        for (size_t i = 0; i < po.size(); i++)
            for (const auto &b : po[i]) {
                if (b.out) continue;
                double r[2], Jx[6], Jt[12];
                if (!lin(Tq[b.s], Xq[i].data(), b, r, Jx, Jt)) {
                    c += hd * hd * 100;
                    continue;
                }
                const double n = std::hypot(r[0], r[1]);
                c += n <= hd ? n * n : 2 * hd * n - hd * hd;
            }
        for (const auto &E : edges) {
            double r[6];
            eres(Tq, E, r);
            for (int a = 0; a < 6; a++) c += r[a] * r[a];
        }
        return c;
    };
    const int nv = 6 * nl;
    double mu = 1e-4;
    auto round = [&](int iters) {
        double c0 = cost(T, X);
        for (int it = 0; it < iters; it++) {
            std::vector<double> S(nv * nv, 0.0), g(nv, 0.0);
            std::vector<std::array<double, 9>> Hpi(pts.size());
            std::vector<std::array<double, 3>> gp(pts.size());
            std::vector<std::vector<std::array<double, 18>>> Wb(pts.size());  // Hcp blocks (6x3) per observation
            for (size_t i = 0; i < pts.size(); i++) {
                double Hp[9] = {0}, gq[3] = {0};
                Wb[i].assign(po[i].size(), {});
                for (size_t m = 0; m < po[i].size(); m++) {
                    const Ob &b = po[i][m];
                    std::fill(Wb[i][m].begin(), Wb[i][m].end(), 0.0);
                    if (b.out) continue;
                    double r[2], Jx[6], Jt[12];
                    if (!lin(T[b.s], X[i].data(), b, r, Jx, Jt)) continue;
                    const double n = std::hypot(r[0], r[1]), w = n <= hd ? 1.0 : hd / n;
                    for (int a = 0; a < 3; a++) {
                        for (int c = 0; c < 3; c++) Hp[3 * a + c] += w * (Jx[a] * Jx[c] + Jx[3 + a] * Jx[3 + c]);
                        gq[a] += w * (Jx[a] * r[0] + Jx[3 + a] * r[1]);
                    }
                    if (b.s >= nl) continue;
                    const int o6 = 6 * b.s;
                    for (int a = 0; a < 6; a++) {
                        for (int c = 0; c < 6; c++) S[(o6 + a) * nv + o6 + c] += w * (Jt[a] * Jt[c] + Jt[6 + a] * Jt[6 + c]);
                        g[o6 + a] += w * (Jt[a] * r[0] + Jt[6 + a] * r[1]);
                        for (int c = 0; c < 3; c++) Wb[i][m][3 * a + c] = w * (Jt[a] * Jx[c] + Jt[6 + a] * Jx[3 + c]);
                    }
                }
                for (int a = 0; a < 3; a++) Hp[4 * a] *= 1.0 + mu, Hp[4 * a] += 1e-9;
                double Hi[9];
                if (!g3::inv3(Hp, Hi)) std::fill(Hi, Hi + 9, 0.0);
                std::copy(Hi, Hi + 9, Hpi[i].begin());
                std::copy(gq, gq + 3, gp[i].begin());
                // S -= W Hpi W^T, g -= W Hpi gp
                for (size_t m = 0; m < po[i].size(); m++) {
                    if (po[i][m].out || po[i][m].s >= nl) continue;
                    const int om = 6 * po[i][m].s;
                    double WH[18];  // W_m Hpi (6x3)
                    for (int a = 0; a < 6; a++)
                        for (int c = 0; c < 3; c++) WH[3 * a + c] = Wb[i][m][3 * a] * Hi[c] + Wb[i][m][3 * a + 1] * Hi[3 + c] + Wb[i][m][3 * a + 2] * Hi[6 + c];
                    for (int a = 0; a < 6; a++) g[om + a] -= WH[3 * a] * gq[0] + WH[3 * a + 1] * gq[1] + WH[3 * a + 2] * gq[2];
                    for (size_t n2 = 0; n2 < po[i].size(); n2++) {
                        if (po[i][n2].out || po[i][n2].s >= nl) continue;
                        const int on = 6 * po[i][n2].s;
                        for (int a = 0; a < 6; a++)
                            for (int c = 0; c < 6; c++)
                                S[(om + a) * nv + on + c] -= WH[3 * a] * Wb[i][n2][3 * c] + WH[3 * a + 1] * Wb[i][n2][3 * c + 1] + WH[3 * a + 2] * Wb[i][n2][3 * c + 2];
                    }
                }
            }
            for (const auto &E : edges) {  // numeric Jacobians (6x6 per side), consistent with the update below
                double r0[6], J[2][36];
                eres(T, E, r0);
                const int sl[2] = {E.si, E.sj};
                for (int q = 0; q < 2; q++) {
                    if (sl[q] >= nl) continue;
                    std::vector<Pose> Tp = T;
                    for (int a = 0; a < 6; a++) {
                        Tp[sl[q]] = perturb(T[sl[q]], a, 1e-6);
                        double r1[6];
                        eres(Tp, E, r1);
                        for (int b = 0; b < 6; b++) J[q][6 * b + a] = (r1[b] - r0[b]) / 1e-6;
                    }
                    Tp[sl[q]] = T[sl[q]];
                }
                for (int q = 0; q < 2; q++) {
                    if (sl[q] >= nl) continue;
                    const int oq = 6 * sl[q];
                    for (int a = 0; a < 6; a++) {
                        double ga = 0;
                        for (int b = 0; b < 6; b++) ga += J[q][6 * b + a] * r0[b];
                        g[oq + a] += ga;
                    }
                    for (int q2 = 0; q2 < 2; q2++) {
                        if (sl[q2] >= nl) continue;
                        const int o2 = 6 * sl[q2];
                        for (int a = 0; a < 6; a++)
                            for (int c = 0; c < 6; c++) {
                                double h = 0;
                                for (int b = 0; b < 6; b++) h += J[q][6 * b + a] * J[q2][6 * b + c];
                                S[(oq + a) * nv + o2 + c] += h;
                            }
                    }
                }
            }
            for (int a = 0; a < nv; a++) S[a * nv + a] *= 1.0 + mu, S[a * nv + a] += 1e-9;
            std::vector<double> dx = g;
            if (!chol_solve(S, dx, nv)) {
                mu *= 10;
                continue;
            }
            // candidate update (minus: dx solves H dx = g)
            std::vector<Pose> T2 = T;
            for (int k = 0; k < nl; k++) {
                const double w[3] = {-dx[6 * k], -dx[6 * k + 1], -dx[6 * k + 2]};
                double dR[9], R[9];
                so3_exp(w, dR);
                g3::mm(T[k].R, dR, R);
                std::memcpy(T2[k].R, R, sizeof R);
                for (int a = 0; a < 3; a++) T2[k].p[a] = T[k].p[a] - dx[6 * k + 3 + a];
            }
            std::vector<std::array<double, 3>> X2 = X;
            for (size_t i = 0; i < pts.size(); i++) {
                double rhs[3] = {gp[i][0], gp[i][1], gp[i][2]};
                for (size_t m = 0; m < po[i].size(); m++) {
                    if (po[i][m].out || po[i][m].s >= nl) continue;
                    const double *d = &dx[6 * po[i][m].s];
                    for (int c = 0; c < 3; c++)
                        for (int a = 0; a < 6; a++) rhs[c] -= Wb[i][m][3 * a + c] * d[a];
                }
                for (int a = 0; a < 3; a++) X2[i][a] = X[i][a] - (Hpi[i][3 * a] * rhs[0] + Hpi[i][3 * a + 1] * rhs[1] + Hpi[i][3 * a + 2] * rhs[2]);
            }
            const double c1 = cost(T2, X2);
            st->iters++;
            if (c1 < c0) {
                T.swap(T2), X.swap(X2);
                const bool conv = c0 - c1 < 1e-6 * c0;
                c0 = c1, mu = std::max(1e-7, mu * 0.3);
                if (conv) break;
            } else {
                mu *= 10;
            }
        }
        return c0;
    };
    st->cost0 = cost(T, X);
    round(std::max(1, o.lba_iters / 2));
    // drop outliers, solve again
    const double oth = o.lba_out_px / focal;
    for (size_t i = 0; i < po.size(); i++)
        for (auto &b : po[i]) {
            double r[2], Jx[6], Jt[12];
            if (!lin(T[b.s], X[i].data(), b, r, Jx, Jt) || std::hypot(r[0], r[1]) > oth) b.out = true, st->dropped++;
        }
    st->cost1 = round(o.lba_iters);
    if (std::getenv("E8_LBA_DBG")) {
        double mdp = 0;
        for (int k = 0; k < nl; k++) {
            const double d[3] = {T[k].p[0] - kf_[kfs[k]].T_wc.p[0], T[k].p[1] - kf_[kfs[k]].T_wc.p[1], T[k].p[2] - kf_[kfs[k]].T_wc.p[2]};
            mdp = std::max(mdp, g3::norm(d));
        }
        std::fprintf(stderr, "lba t %.3f local %d fixed %d pts %d obs %d drop %d iters %d cost %.4g -> %.4g (%.4g) max dp %.4f\n", kf_[kn].t, nl, nf,
                     (int)pts.size(), st->obs, st->dropped, st->iters, st->cost0 * focal * focal, st->cost1 * focal * focal, cost(T, X) * focal * focal, mdp);
    }
    // write back: local poses, points (with >= 2 inlier observations), outlier observations marked
    for (int k = 0; k < nl; k++) kf_[kfs[k]].T_wc = T[k];
    for (size_t i = 0; i < pts.size(); i++) {
        int n = 0;
        for (const auto &b : po[i]) {
            if (b.out) kf_[b.kf].obs[b.oi].bad = true;
            else n++;
        }
        if (n >= 2)
            for (int a = 0; a < 3; a++) pt_[pts[i]].X[a] = (float)X[i][a];
    }
    st->ok = true;
    st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
    return true;
}

void Map::retriangulate(const MapOptions &o, float focal, long *n_tri, long *n_mature)
{
    if (kf_.empty()) return;
    update_index();
    const MapKf &N = kf_.back();
    const double thr = o.rt_max_px / focal;
    for (const auto &ob0 : N.obs) {
        const int ip = ob0.pt;
        MapPoint &P = pt_[ip];
        // views: (camera centre, world ray, pose, normalized obs), newest 20
        struct V {
            const Pose *T;
            double c[3], d[3];
            float x, y;
            bool in;
        };
        std::vector<V> vs;
        for (const auto &e : pidx_[ip]) {
            const auto &ob = kf_[e.first].obs;
            if (e.second >= (int)ob.size() || ob[e.second].pt != ip) continue;
            V v;
            v.T = &kf_[e.first].T_wc;
            const double b[3] = {ob[e.second].x, ob[e.second].y, 1.0};
            g3::mv(v.T->R, b, v.d);
            const double n = g3::norm(v.d);
            for (int a = 0; a < 3; a++) v.d[a] /= n, v.c[a] = v.T->p[a];
            v.x = ob[e.second].x, v.y = ob[e.second].y, v.in = true;
            vs.push_back(v);
        }
        if ((int)vs.size() > 20) vs.erase(vs.begin(), vs.end() - 20);
        if ((int)vs.size() < std::max(o.rt_min_obs, 2)) continue;
        double X[3] = {P.X[0], P.X[1], P.X[2]};
        auto midpoint = [&]() {
            double A[9] = {0}, b[3] = {0};
            int n = 0;
            for (const auto &v : vs) {
                if (!v.in) continue;
                n++;
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) {
                        const double m = (i == j ? 1.0 : 0.0) - v.d[i] * v.d[j];
                        A[3 * i + j] += m;
                        b[i] += m * v.c[j];
                    }
            }
            double Ai[9];
            if (n < 2 || !g3::inv3(A, Ai)) return false;
            g3::mv(Ai, b, X);
            return true;
        };
        auto gn = [&](double *H) {  // point-only GN, 4 iterations; H: final J^T J (normalized units)
            for (int it = 0; it < 4; it++) {
                double h[9] = {0}, g[3] = {0};
                for (const auto &v : vs) {
                    if (!v.in) continue;
                    const double e[3] = {X[0] - v.c[0], X[1] - v.c[1], X[2] - v.c[2]};
                    double Xc[3];
                    g3::mtv(v.T->R, e, Xc);
                    if (Xc[2] < 1e-3) continue;
                    const double iz = 1.0 / Xc[2], r[2] = {Xc[0] * iz - v.x, Xc[1] * iz - v.y};
                    // d proj / d Xc, times R^T (d Xc / d X)
                    const double Jp[6] = {iz, 0, -Xc[0] * iz * iz, 0, iz, -Xc[1] * iz * iz};
                    double J[6];
                    for (int a = 0; a < 2; a++)
                        for (int j = 0; j < 3; j++) J[3 * a + j] = Jp[3 * a] * v.T->R[j * 3] + Jp[3 * a + 1] * v.T->R[j * 3 + 1] + Jp[3 * a + 2] * v.T->R[j * 3 + 2];
                    for (int i = 0; i < 3; i++) {
                        for (int j = 0; j < 3; j++) h[3 * i + j] += J[i] * J[j] + J[3 + i] * J[3 + j];
                        g[i] += J[i] * r[0] + J[3 + i] * r[1];
                    }
                }
                double hi[9], dx[3];
                if (!g3::inv3(h, hi)) return false;
                g3::mv(hi, g, dx);
                for (int a = 0; a < 3; a++) X[a] -= dx[a];
                std::memcpy(H, h, sizeof h);
                if (g3::norm(dx) < 1e-6) break;
            }
            return true;
        };
        double H[9];
        if (!midpoint() || !gn(H)) continue;
        // drop views above rt_max_px and solve again
        int ng = 0;
        for (auto &v : vs) {
            const double e[3] = {X[0] - v.c[0], X[1] - v.c[1], X[2] - v.c[2]};
            double Xc[3];
            g3::mtv(v.T->R, e, Xc);
            v.in = Xc[2] > 0.05 && std::hypot(Xc[0] / Xc[2] - v.x, Xc[1] / Xc[2] - v.y) <= thr;
            ng += v.in;
        }
        if (ng < 2 || (ng < (int)vs.size() && !gn(H))) continue;
        double par = 0;
        for (size_t i = 0; i < vs.size(); i++)
            for (size_t j = i + 1; j < vs.size(); j++)
                if (vs[i].in && vs[j].in) {  // ray angle at the point
                    double a[3], b[3];
                    for (int k = 0; k < 3; k++) a[k] = X[k] - vs[i].c[k], b[k] = X[k] - vs[j].c[k];
                    const double cs = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (g3::norm(a) * g3::norm(b));
                    par = std::max(par, std::acos(std::max(-1.0, std::min(1.0, cs))));
                }
        double Hi[9];
        if (!g3::inv3(H, Hi)) continue;
        const double sig = std::sqrt(std::max(0.0, Hi[0] + Hi[4] + Hi[8])) / focal;  // 1 px observations
        for (int a = 0; a < 3; a++) P.X[a] = (float)X[a];
        P.n_good = ng, P.par_deg = (float)(par * 180.0 / M_PI), P.sigma = (float)sig;
        const bool was = P.mature;
        P.mature = ng >= o.rt_min_obs && P.par_deg >= o.rt_min_par_deg && sig <= o.rt_max_sig;
        (*n_tri)++;
        if (P.mature && !was) (*n_mature)++;
    }
}

int Map::pnp_filter(const Pose &T, unsigned seed, const std::vector<KfFeat> &det, const VioCamera &cam, const MapOptions &o, float thr_px,
                    double max_dp, double max_drot_deg, std::vector<unsigned char> &mem, std::vector<std::pair<int, int>> *m,
                    Pose *T_out) const
{
    const int n = (int)m->size();
    if (n < std::max(o.tl_min, 6)) {
        m->clear();
        return 0;
    }
    std::vector<float> fx(n), fy(n), fz(n), X(n), Y(n), Z(n), u(n), v(n);
    for (int i = 0; i < n; i++) {
        const KfFeat &f = det[(*m)[i].first];
        const float nn = std::sqrt(f.x * f.x + f.y * f.y + 1.0f);
        fx[i] = f.x / nn, fy[i] = f.y / nn, fz[i] = 1.0f / nn;
        const MapPoint &p = pt_[(*m)[i].second];
        X[i] = p.X[0], Y[i] = p.X[1], Z[i] = p.X[2];
        u[i] = f.u, v[i] = f.v;
    }
    if (o.tl_gate == 1) {  // pose-only GN from the VIO pose, outliers above thr_px, pose within the drift bound
        const float I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, z3[3] = {0, 0, 0};
        float R[9], pw[3];
        for (int i = 0; i < 9; i++) R[i] = (float)T.R[i];
        for (int i = 0; i < 3; i++) pw[i] = (float)T.p[i];
        PoOptions po;
        vio_po_default_options(&po);
        po.outlier_px = thr_px;
        po.huber_px = thr_px;
        PoReport rep;
        std::vector<unsigned char> inl(n, 0);
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        int st = vio_pose_only(&cam, I3, z3, n, X.data(), Y.data(), Z.data(), u.data(), v.data(), nullptr, R, pw, inl.data(), &arena, &po, &rep);
        int ni = 0;
        for (int i = 0; i < n; i++) ni += inl[i];
        bool ok = st == 0 && rep.status == 0 && ni >= std::max(o.tl_min, 6);
        double dpn = 0, dr = 0;
        if (ok) {
            double Rd[9], Rr[9], w[3];
            for (int i = 0; i < 9; i++) Rd[i] = R[i];
            g3::mtm(T.R, Rd, Rr);
            g3::log_so3(Rr, w);
            const double dp[3] = {pw[0] - T.p[0], pw[1] - T.p[1], pw[2] - T.p[2]};
            dpn = g3::norm(dp), dr = g3::norm(w) * 180.0 / M_PI;
            ok = dpn <= max_dp && dr <= max_drot_deg;
        }
        if (std::getenv("E8_TL_DBG")) std::fprintf(stderr, "tldbg po n %d inl %d dp %.3f drot %.2f rms %.2f ok %d\n", n, ni, dpn, dr, rep.final_rms, ok);
        if (ok && T_out)
            for (int i = 0; i < 9; i++) T_out->R[i] = R[i], T_out->p[i % 3] = pw[i % 3];
        std::vector<std::pair<int, int>> keep;
        if (ok)
            for (int i = 0; i < n; i++)
                if (inl[i]) keep.push_back((*m)[i]);
        m->swap(keep);
        return (int)m->size();
    }
    const float up_c[3] = {(float)T.R[6], (float)T.R[7], (float)T.R[8]};
    PnpOptions po;
    vio_pnp_default_options(&po, cam.fx);
    po.min_inliers = std::max(o.tl_min, 6);
    po.thr = thr_px / cam.fx;
    po.seed = seed;
    PnpReport rep;
    float Rw[9], pw[3];
    std::vector<unsigned char> inl(n, 0);
    VioArena arena;
    vio_arena_init(&arena, mem.data(), mem.size());
    vio_pnp_ransac_up(n, fx.data(), fy.data(), fz.data(), X.data(), Y.data(), Z.data(), up_c, &cam, u.data(), v.data(), Rw, pw, inl.data(), &arena,
                      &po, &rep);
    bool ok = rep.status == 0 && rep.accepted;
    if (ok) {
        double Rd[9], Rr[9], w[3];
        for (int i = 0; i < 9; i++) Rd[i] = Rw[i];
        g3::mtm(T.R, Rd, Rr);
        g3::log_so3(Rr, w);
        const double dp[3] = {pw[0] - T.p[0], pw[1] - T.p[1], pw[2] - T.p[2]};
        ok = g3::norm(dp) <= max_dp && g3::norm(w) * 180.0 / M_PI <= max_drot_deg;
        if (ok && T_out)
            for (int i = 0; i < 9; i++) T_out->R[i] = Rw[i], T_out->p[i % 3] = pw[i % 3];
        if (std::getenv("E8_TL_DBG")) std::fprintf(stderr, "tldbg n %d inl %d dp %.3f drot %.2f ok %d\n", n, rep.inliers, g3::norm(dp), g3::norm(w) * 180.0 / M_PI, ok);
    } else if (std::getenv("E8_TL_DBG"))
        std::fprintf(stderr, "tldbg n %d status %d accepted %d reason %d ransac %d\n", n, rep.status, rep.accepted, rep.reject_reason, rep.ransac_inliers);
    std::vector<std::pair<int, int>> keep;
    if (ok)
        for (int i = 0; i < n; i++)
            if (inl[i]) keep.push_back((*m)[i]);
    m->swap(keep);
    return (int)m->size();
}

bool Map::covis_core(const MapOptions &o, float focal, CovisStats *st)
{
    const auto tic = std::chrono::steady_clock::now();
    struct Timer {
        std::chrono::steady_clock::time_point t0;
        CovisStats *s;
        ~Timer() { s->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); }
    } timer{tic, st};
    *st = CovisStats();
    const int K = (int)kf_.size();
    const int F = std::min(o.cba_free, K);
    if (F < 2) return false;
    const int f0 = K - F;
    const double t_new = kf_[K - 1].t;
    // points seen by the free keyframes; old keyframes seeing them (links)
    std::unordered_map<int, int> pl;  // map point -> local index
    std::vector<int> pts;
    for (int k = f0; k < K; k++)
        for (const auto &ob : kf_[k].obs)
            if (!pl.count(ob.pt)) pl[ob.pt] = (int)pts.size(), pts.push_back(ob.pt);
    std::vector<std::pair<int, int>> old_cnt;  // (count, map keyframe)
    for (int k = 0; k < f0; k++) {
        if (t_new - kf_[k].t < o.cba_min_age) {
            continue;
        }
        int c = 0;
        for (const auto &ob : kf_[k].obs) c += pt_[ob.pt].relinked && pl.count(ob.pt) > 0;
        if (c > 0) old_cnt.push_back({c, k});
    }
    std::sort(old_cnt.rbegin(), old_cnt.rend());
    if ((int)old_cnt.size() > o.cba_max_fixed) old_cnt.resize(o.cba_max_fixed);
    for (const auto &c : old_cnt) st->k_link = std::max(st->k_link, c.second);
    std::vector<char> is_fixed(K, 0);
    for (const auto &c : old_cnt) is_fixed[c.second] = 1;
    if (o.cba_cont) {  // neighbouring map keyframes sharing points with the free ones (all observations, fixed)
        std::vector<std::pair<int, int>> nb;
        for (int k = 0; k < f0; k++) {
            if (is_fixed[k]) continue;
            int c = 0;
            for (const auto &ob : kf_[k].obs) c += pl.count(ob.pt) > 0;
            if (c >= o.cba_nb_min) nb.push_back({c, k});
        }
        std::sort(nb.rbegin(), nb.rend());
        if ((int)nb.size() > o.cba_nb_max) nb.resize(o.cba_nb_max);
        for (const auto &c : nb) is_fixed[c.second] = 2;
        st->nb = (int)nb.size();
    }
    // points tied to the fixed keyframes (linked points)
    std::vector<char> linked(pts.size(), 0);
    for (const auto &c : old_cnt)
        for (const auto &ob : kf_[c.second].obs)
            if (pt_[ob.pt].relinked && pl.count(ob.pt)) linked[pl[ob.pt]] = 1;
    struct Ob {
        int kf, lp;  // map keyframe, local point
        double x, y;
        bool free;
        bool out = false;  // continuous refinement: residual above cba_out_px at the midpoint, dropped
    };
    std::vector<Ob> obs;
    std::vector<int> nobs(pts.size(), 0);
    for (int k = 0; k < K; k++) {
        const bool fr = k >= f0;
        if (!fr && !is_fixed[k]) continue;
        for (const auto &ob : kf_[k].obs) {
            auto it = pl.find(ob.pt);
            if (it == pl.end() || (!fr && is_fixed[k] == 1 && !pt_[ob.pt].relinked)) continue;  // old fixed keyframes join only through the relinks
            obs.push_back({k, it->second, ob.x, ob.y, fr});
            nobs[it->second]++;
        }
    }
    auto min_obs = [&]() {  // points with fewer observations stay out of the solve (weak, nearly singular)
        if (o.cba_min_obs > 2)
            for (auto &c : nobs)
                if (c < o.cba_min_obs) c = 0;
    };
    min_obs();
    for (const auto &ob : obs) st->links += ob.free && linked[ob.lp];
    for (size_t j = 0; j < pts.size(); j++) st->link_pts += linked[j] && nobs[j] >= 2;
    st->free = F, st->fixed = (int)old_cnt.size(), st->points = (int)pts.size(), st->obs = (int)obs.size();
    const bool have_links = st->links >= o.cba_min_links && (int)old_cnt.size() >= o.cba_min_fixed && st->link_pts >= o.cba_min_link_pts;
    if (!have_links && !(o.cba_cont && st->nb > 0)) {
        st->reject = 1;
        return false;
    }
    const double wo = (double)focal * focal;  // observations: 1 px standard deviation
    // working copies
    std::vector<Pose> T(F);
    for (int f = 0; f < F; f++) T[f] = kf_[f0 + f].T_wc;
    std::vector<std::array<double, 3>> X(pts.size());
    for (size_t j = 0; j < pts.size(); j++)
        for (int a = 0; a < 3; a++) X[j][a] = pt_[pts[j]].X[a];
    std::vector<Pose> M(F > 0 ? F - 1 : 0);  // raw relative poses
    for (int f = 0; f + 1 < F; f++) {
        if (kf_[f0 + f].has_rel) {  // relative motion from one window solution (raw poses of consecutive map keyframes come from two)
            M[f] = kf_[f0 + f].rel;
            continue;
        }
        const Pose &A = kf_[f0 + f].T_raw, &B = kf_[f0 + f + 1].T_raw;
        g3::mtm(A.R, B.R, M[f].R);
        double d[3] = {B.p[0] - A.p[0], B.p[1] - A.p[1], B.p[2] - A.p[2]};
        g3::mtv(A.R, d, M[f].p);
    }
    const double hub = o.cba_huber_px / focal;
    const double wr = 1.0 / (o.cba_sig_rot * o.cba_sig_rot), wp = 1.0 / (o.cba_sig_pos * o.cba_sig_pos);
    auto pose_of = [&](const std::vector<Pose> &TT, int k) -> const Pose & { return k >= f0 ? TT[k - f0] : kf_[k].T_wc; };
    auto cost = [&](const std::vector<Pose> &TT, const std::vector<std::array<double, 3>> &XX) {
        double c = 0;
        for (const auto &ob : obs) {
            if (nobs[ob.lp] < 2 || ob.out) continue;
            const Pose &P = pose_of(TT, ob.kf);
            double d[3] = {XX[ob.lp][0] - P.p[0], XX[ob.lp][1] - P.p[1], XX[ob.lp][2] - P.p[2]}, Xc[3];
            g3::mtv(P.R, d, Xc);
            if (Xc[2] < 1e-3) {
                c += wo * 2 * hub * 0.1;
                continue;
            }
            const double ex = Xc[0] / Xc[2] - ob.x, ey = Xc[1] / Xc[2] - ob.y, s = ex * ex + ey * ey;
            c += wo * (s < hub * hub ? s : 2 * hub * std::sqrt(s) - hub * hub);
        }
        for (int f = 0; f + 1 < F; f++) {
            double r[6];
            prior_res(TT[f], TT[f + 1], M[f], r);
            c += wr * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) + wp * (r[3] * r[3] + r[4] * r[4] + r[5] * r[5]);
        }
        return c;
    };
    const int n = 4 * F;
    double lambda = 1e-4;
    double c_cur = cost(T, X);
    st->cost0 = c_cur;
    static const bool cdbg0 = std::getenv("E8_WB_DBG") != nullptr;
    if (cdbg0 && o.cba_cont) {  // where the starting cost sits: observations of the newest keyframe, other free, fixed; priors
        double cn = 0, cf = 0, cx = 0, cpr = 0;
        int nn = 0, nf = 0, nx = 0;
        for (const auto &ob : obs) {
            if (nobs[ob.lp] < 2) continue;
            const Pose &Pk = pose_of(T, ob.kf);
            double d[3] = {X[ob.lp][0] - Pk.p[0], X[ob.lp][1] - Pk.p[1], X[ob.lp][2] - Pk.p[2]}, Xc[3];
            g3::mtv(Pk.R, d, Xc);
            const double e2 = Xc[2] > 1e-3 ? wo * (std::pow(Xc[0] / Xc[2] - ob.x, 2) + std::pow(Xc[1] / Xc[2] - ob.y, 2)) : 1e4;
            const double c = std::min(e2, 100.0);
            if (ob.kf == K - 1) cn += c, nn++;
            else if (ob.free) cf += c, nf++;
            else cx += c, nx++;
        }
        for (int f = 0; f + 1 < F; f++) {
            double r[6];
            prior_res(T[f], T[f + 1], M[f], r);
            cpr += wr * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) + wp * (r[3] * r[3] + r[4] * r[4] + r[5] * r[5]);
        }
        std::fprintf(stderr, "c0dbg t %.3f newest %d %.1f px2/obs, free %d %.2f, fixed %d %.2f, prior %.1f\n", kf_[K - 1].t, nn, cn / std::max(nn, 1), nf,
                     cf / std::max(nf, 1), nx, cx / std::max(nx, 1), cpr);
    }
    const size_t P = pts.size();
    bool have_cov = false;
    std::vector<std::array<double, 9>> Hinv_fin;
    std::vector<char> pok_fin;
    int n_out = 0;
    for (int it = 0; it <= o.cba_iters; it++) {
        const bool final_pass = it == o.cba_iters;  // linearization at the solution for the marginal covariance
        if (o.cba_cont && o.cba_out_px > 0 && it == o.cba_iters / 2) {  // drop the outliers once (as ORB-SLAM's local BA), then continue
            const double thr = o.cba_out_px / focal;
            for (auto &ob : obs) {
                if (ob.out || nobs[ob.lp] < 2) continue;
                const Pose &Pk = pose_of(T, ob.kf);
                double d[3] = {X[ob.lp][0] - Pk.p[0], X[ob.lp][1] - Pk.p[1], X[ob.lp][2] - Pk.p[2]}, Xc[3];
                g3::mtv(Pk.R, d, Xc);
                if (Xc[2] < 1e-3 || std::hypot(Xc[0] / Xc[2] - ob.x, Xc[1] / Xc[2] - ob.y) > thr) ob.out = true, n_out++;
            }
            std::fill(nobs.begin(), nobs.end(), 0);
            for (const auto &ob : obs)
                if (!ob.out) nobs[ob.lp]++;
            min_obs();
            c_cur = cost(T, X);
        }
        const double lam = final_pass ? 0.0 : lambda;
        std::vector<double> Hcc(n * n, 0.0), bc(n, 0.0);
        std::vector<std::array<double, 9>> Hpp(P);
        std::vector<std::array<double, 3>> bp(P);
        for (size_t j = 0; j < P; j++) Hpp[j].fill(0), bp[j].fill(0);
        struct Blk {
            int f, lp;
            double H[12];  // Hcp 4x3
        };
        std::vector<Blk> cp;
        for (const auto &ob : obs) {
            if (nobs[ob.lp] < 2 || ob.out) continue;
            const Pose &Pk = pose_of(T, ob.kf);
            double d[3] = {X[ob.lp][0] - Pk.p[0], X[ob.lp][1] - Pk.p[1], X[ob.lp][2] - Pk.p[2]}, Xc[3];
            g3::mtv(Pk.R, d, Xc);
            if (Xc[2] < 1e-3) continue;
            const double iz = 1.0 / Xc[2], u = Xc[0] * iz, v = Xc[1] * iz;
            const double r[2] = {u - ob.x, v - ob.y};
            const double nr = std::sqrt(r[0] * r[0] + r[1] * r[1]);
            const double w = wo * (nr < hub ? 1.0 : hub / nr);
            const double Jp[6] = {iz, 0, -u * iz, 0, iz, -v * iz};  // d(u,v)/dXc
            // dXc/dX = R^T, dXc/dw = [Xc]x, dXc/dp = -R^T
            double JX[6], Jc[8];
            // dXc/dyaw = -R^T (e_z x d), d = X - p
            const double ez[3] = {-d[1], d[0], 0.0};
            double dy[3];
            g3::mtv(Pk.R, ez, dy);
            for (int rr = 0; rr < 2; rr++) {
                for (int a = 0; a < 3; a++) {  // (Jp R^T)_{rr,a} = sum_b Jp[rr,b] R[a,b]
                    double s2 = 0;
                    for (int b2 = 0; b2 < 3; b2++) s2 += Jp[rr * 3 + b2] * Pk.R[a * 3 + b2];
                    JX[rr * 3 + a] = s2;
                    Jc[rr * 4 + 1 + a] = -s2;
                }
                Jc[rr * 4 + 0] = -(Jp[rr * 3] * dy[0] + Jp[rr * 3 + 1] * dy[1] + Jp[rr * 3 + 2] * dy[2]);
            }
            static const bool jcheck = std::getenv("E8_CBA_CHECK") != nullptr;
            if (jcheck && it == 0 && ob.free && (&ob - &obs[0]) % 97 == 0) {  // analytic vs numeric
                for (int q = 0; q < 7; q++) {
                    Pose P2 = Pk;
                    double X2[3] = {X[ob.lp][0], X[ob.lp][1], X[ob.lp][2]};
                    const double h = 1e-6;
                    if (q < 4) {
                        double dd[4] = {0, 0, 0, 0};
                        dd[q] = h;
                        retract(&P2, dd);
                    } else {
                        X2[q - 4] += h;
                    }
                    double e[3] = {X2[0] - P2.p[0], X2[1] - P2.p[1], X2[2] - P2.p[2]}, Y[3];
                    g3::mtv(P2.R, e, Y);
                    const double nu = (Y[0] / Y[2] - u) / h, nv = (Y[1] / Y[2] - v) / h;
                    const double au = q < 4 ? Jc[q] : JX[q - 4], av = q < 4 ? Jc[4 + q] : JX[3 + q - 4];
                    std::fprintf(stderr, "cba jcheck q%d num %.5f %.5f ana %.5f %.5f\n", q, nu, nv, au, av);
                }
            }
            auto &H = Hpp[ob.lp];
            auto &g = bp[ob.lp];
            for (int a = 0; a < 3; a++) {
                for (int b2 = 0; b2 < 3; b2++) H[a * 3 + b2] += w * (JX[a] * JX[b2] + JX[3 + a] * JX[3 + b2]);
                g[a] += w * (JX[a] * r[0] + JX[3 + a] * r[1]);
            }
            if (!ob.free) continue;
            const int f = ob.kf - f0;
            for (int a = 0; a < 4; a++) {
                for (int b2 = 0; b2 < 4; b2++) Hcc[(4 * f + a) * n + 4 * f + b2] += w * (Jc[a] * Jc[b2] + Jc[4 + a] * Jc[4 + b2]);
                bc[4 * f + a] += w * (Jc[a] * r[0] + Jc[4 + a] * r[1]);
            }
            Blk bk;
            bk.f = f, bk.lp = ob.lp;
            for (int a = 0; a < 4; a++)
                for (int b2 = 0; b2 < 3; b2++) bk.H[a * 3 + b2] = w * (Jc[a] * JX[b2] + Jc[4 + a] * JX[3 + b2]);
            cp.push_back(bk);
        }
        // priors (numeric Jacobians)
        for (int f = 0; f + 1 < F; f++) {
            double r0[6], J[6][8];
            prior_res(T[f], T[f + 1], M[f], r0);
            for (int q = 0; q < 8; q++) {
                Pose A = T[f], B = T[f + 1];
                double d[4] = {0, 0, 0, 0};
                d[q % 4] = 1e-7;
                retract(q < 4 ? &A : &B, d);
                double r1[6];
                prior_res(A, B, M[f], r1);
                for (int a = 0; a < 6; a++) J[a][q] = (r1[a] - r0[a]) / 1e-7;
            }
            const double W[6] = {wr, wr, wr, wp, wp, wp};
            for (int q1 = 0; q1 < 8; q1++) {
                const int i1 = 4 * f + q1;
                for (int q2 = 0; q2 < 8; q2++) {
                    double s = 0;
                    for (int a = 0; a < 6; a++) s += J[a][q1] * W[a] * J[a][q2];
                    Hcc[i1 * n + 4 * f + q2] += s;
                }
                double g = 0;
                for (int a = 0; a < 6; a++) g += J[a][q1] * W[a] * r0[a];
                bc[i1] += g;
            }
        }
        // Schur complement over the points
        std::vector<std::array<double, 9>> Hinv(P);
        std::vector<char> pok(P, 0);
        for (size_t j = 0; j < P; j++) {
            if (nobs[j] < 2) continue;
            std::array<double, 9> A = Hpp[j];
            for (int a = 0; a < 3; a++) A[a * 4] *= 1.0 + lam, A[a * 4] += 1e-9;
            pok[j] = inv3(A.data(), Hinv[j].data());
        }
        std::vector<std::vector<int>> by_pt(P);
        for (size_t i = 0; i < cp.size(); i++) by_pt[cp[i].lp].push_back((int)i);
        std::vector<double> S = Hcc, rhs = bc;
        for (size_t j = 0; j < P; j++) {
            if (!pok[j] || by_pt[j].empty()) continue;
            const double *Hi = Hinv[j].data();
            for (int ia : by_pt[j]) {
                const Blk &A = cp[ia];
                double AH[12];  // Hcp_a Hpp^-1 (4x3)
                for (int a = 0; a < 4; a++)
                    for (int b2 = 0; b2 < 3; b2++) AH[a * 3 + b2] = A.H[a * 3] * Hi[b2] + A.H[a * 3 + 1] * Hi[3 + b2] + A.H[a * 3 + 2] * Hi[6 + b2];
                for (int a = 0; a < 4; a++) rhs[4 * A.f + a] -= AH[a * 3] * bp[j][0] + AH[a * 3 + 1] * bp[j][1] + AH[a * 3 + 2] * bp[j][2];
                for (int ib : by_pt[j]) {
                    const Blk &B = cp[ib];
                    for (int a = 0; a < 4; a++)
                        for (int b2 = 0; b2 < 4; b2++)
                            S[(4 * A.f + a) * n + 4 * B.f + b2] -= AH[a * 3] * B.H[b2 * 3] + AH[a * 3 + 1] * B.H[b2 * 3 + 1] + AH[a * 3 + 2] * B.H[b2 * 3 + 2];
                }
            }
        }
        if (final_pass) Hinv_fin = Hinv, pok_fin = pok;  // point covariances with the poses held (free from the Schur step)
        if (final_pass) {  // marginal covariance of the newest keyframe: columns of S^-1
            for (int q = 0; q < 4; q++) {
                std::vector<double> A = S, e(n, 0.0);
                e[n - 4 + q] = 1.0;
                if (!chol_solve(A, e, n)) break;
                const double v = std::sqrt(std::max(e[n - 4 + q], 0.0));
                if (q == 0) st->sig_yaw_deg = v * 180.0 / M_PI;
                else st->sig_pos = std::max(st->sig_pos, v);
                have_cov = q == 3;
            }
            break;
        }
        for (int i = 0; i < n; i++) S[i * n + i] *= 1.0 + lambda;
        std::vector<double> dc = rhs;
        if (!chol_solve(S, dc, n)) {
            lambda *= 10;
            continue;
        }
        for (auto &x : dc) x = -x;
        std::vector<Pose> T2 = T;
        for (int f = 0; f < F; f++) retract(&T2[f], &dc[4 * f]);
        std::vector<std::array<double, 3>> X2 = X;
        for (size_t j = 0; j < P; j++) {
            if (!pok[j]) continue;
            double g[3] = {bp[j][0], bp[j][1], bp[j][2]};
            for (int ia : by_pt[j]) {
                const Blk &A = cp[ia];
                for (int b2 = 0; b2 < 3; b2++)
                    for (int a = 0; a < 4; a++) g[b2] += A.H[a * 3 + b2] * dc[4 * A.f + a];
            }
            const double *Hi = Hinv[j].data();
            for (int a = 0; a < 3; a++) X2[j][a] -= Hi[a * 3] * g[0] + Hi[a * 3 + 1] * g[1] + Hi[a * 3 + 2] * g[2];
        }
        const double c2 = cost(T2, X2);
        st->iters++;
        if (c2 < c_cur) {
            const bool small = c_cur - c2 < 1e-6 * c_cur;
            T.swap(T2), X.swap(X2), c_cur = c2;
            lambda = std::max(lambda * 0.1, 1e-7);
            if (small) break;
        } else {
            lambda *= 10;
        }
    }
    st->cost1 = c_cur;
    auto do_wb = [&]() {  // continuous refinement: write back when the change is sane
        if (!o.cba_cont || st->cost1 > st->cost0) return;
        double mdp = 0, mdr = 0;
        for (int f = 0; f < F; f++) {
            const Pose &A = kf_[f0 + f].T_wc, &B = T[f];
            double D[9];
            g3::mmt(B.R, A.R, D);
            mdr = std::max(mdr, std::abs(std::atan2(D[3], D[0])) * 180.0 / M_PI);
            mdp = std::max(mdp, std::sqrt((B.p[0] - A.p[0]) * (B.p[0] - A.p[0]) + (B.p[1] - A.p[1]) * (B.p[1] - A.p[1]) + (B.p[2] - A.p[2]) * (B.p[2] - A.p[2])));
        }
        static const bool wdbg = std::getenv("E8_WB_DBG") != nullptr;
        if (wdbg) std::fprintf(stderr, "wbdbg t %.3f dp %.4f dr %.3f cost %.4g -> %.4g P %zu obs %zu out %d nb %d iters %d\n", kf_[K - 1].t, mdp, mdr, st->cost0, st->cost1, P, obs.size(), n_out, st->nb, st->iters);
        if (mdp < o.cba_wb_max_m && mdr < o.cba_wb_max_deg) {
            st->wb = true;
            for (const auto &ob : obs) {  // outlier observations leave the map
                if (!ob.out) continue;
                auto &v = kf_[ob.kf].obs;
                for (size_t q = 0; q < v.size(); q++)
                    if (v[q].pt == pts[ob.lp]) {
                        v.erase(v.begin() + q);
                        pt_[pts[ob.lp]].n_obs--;
                        st->dropped++;
                        break;
                    }
            }
            for (int f = 0; f < F; f++) kf_[f0 + f].T_wc = T[f];
            std::vector<int> first(P, -1);
            std::vector<float> par(P, 0.0f);
            for (const auto &ob : obs) {  // largest ray angle against the first observation in the problem
                if (nobs[ob.lp] < 2 || ob.out) continue;
                const Pose &Pk = pose_of(T, ob.kf);
                if (first[ob.lp] < 0) {
                    first[ob.lp] = ob.kf;
                    continue;
                }
                const Pose &P0 = pose_of(T, first[ob.lp]);
                const double a[3] = {X[ob.lp][0] - P0.p[0], X[ob.lp][1] - P0.p[1], X[ob.lp][2] - P0.p[2]};
                const double b[3] = {X[ob.lp][0] - Pk.p[0], X[ob.lp][1] - Pk.p[1], X[ob.lp][2] - Pk.p[2]};
                const double c = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / std::max(g3::norm(a) * g3::norm(b), 1e-12);
                par[ob.lp] = std::max(par[ob.lp], (float)(std::acos(std::max(-1.0, std::min(1.0, c))) * 180.0 / M_PI));
            }
            for (size_t j = 0; j < P; j++) {
                if (nobs[j] < 2) continue;
                MapPoint &mp = pt_[pts[j]];
                for (int a = 0; a < 3; a++) mp.X[a] = (float)X[j][a];
                mp.par_deg = std::max(mp.par_deg, par[j]);
                if (j < pok_fin.size() && pok_fin[j]) {
                    const double *Hi = Hinv_fin[j].data();
                    mp.sigma = (float)std::sqrt(std::max(Hi[0] + Hi[4] + Hi[8], 0.0));
                }
            }
        }
    };
    if (!have_links) {  // no revisit links: plain local refinement
        do_wb();
        st->reject = 1;
        return false;
    }
    // link observations within the inlier threshold
    for (const auto &ob : obs) {
        if (!ob.free || !linked[ob.lp] || nobs[ob.lp] < 2 || ob.out) continue;
        const Pose &Pk = pose_of(T, ob.kf);
        double d[3] = {X[ob.lp][0] - Pk.p[0], X[ob.lp][1] - Pk.p[1], X[ob.lp][2] - Pk.p[2]}, Xc[3];
        g3::mtv(Pk.R, d, Xc);
        if (Xc[2] < 1e-3) continue;
        const double e = focal * std::hypot(Xc[0] / Xc[2] - ob.x, Xc[1] / Xc[2] - ob.y);
        st->link_inliers += e < o.cba_inlier_px;
    }
    static const bool cdbg = std::getenv("E8_CBA_CHECK") != nullptr;
    if (cdbg) {
        static int ncall = 0;
        if (ncall++ < 3) {
            std::fprintf(stderr, "cba dbg t %.3f free %d fixed %zu points %zu links %d cost %.4g -> %.4g\n", t_new, F, old_cnt.size(), P, st->links, st->cost0, st->cost1);
            for (int f = 0; f < F; f++) {
                const Pose &A = kf_[f0 + f].T_wc, &B = T[f];
                double D[9];
                g3::mmt(B.R, A.R, D);
                int nl = 0;
                for (const auto &ob : kf_[f0 + f].obs) nl += pl.count(ob.pt) && linked[pl[ob.pt]];
                std::fprintf(stderr, "  free %d t %.3f dyaw %.3f deg dp %.3f %.3f %.3f links %d\n", f, kf_[f0 + f].t, std::atan2(D[3], D[0]) * 57.2958,
                             B.p[0] - A.p[0], B.p[1] - A.p[1], B.p[2] - A.p[2], nl);
            }
            for (const auto &c : old_cnt) std::fprintf(stderr, "  fixed kf %d t %.3f shared %d\n", c.second, kf_[c.second].t, c.first);
            // link reprojection before (stored) and after
            int nb = 0;
            double sb = 0, sa = 0;
            for (const auto &ob : obs) {
                if (!linked[ob.lp] || nobs[ob.lp] < 2 || ob.out) continue;
                auto rep = [&](const Pose &Pk, const double *Xw) {
                    double d[3] = {Xw[0] - Pk.p[0], Xw[1] - Pk.p[1], Xw[2] - Pk.p[2]}, Xc[3];
                    g3::mtv(Pk.R, d, Xc);
                    return Xc[2] > 1e-3 ? focal * std::hypot(Xc[0] / Xc[2] - ob.x, Xc[1] / Xc[2] - ob.y) : 999.0;
                };
                const double X0[3] = {pt_[pts[ob.lp]].X[0], pt_[pts[ob.lp]].X[1], pt_[pts[ob.lp]].X[2]};
                const double eb = rep(kf_[ob.kf].T_wc, X0), ea = rep(pose_of(T, ob.kf), X[ob.lp].data());
                nb++, sb += std::min(eb, 50.0), sa += std::min(ea, 50.0);
                if (nb < 12) std::fprintf(stderr, "  link obs kf %d %s before %.2f after %.2f px\n", ob.kf, ob.free ? "free" : "fixed", eb, ea);
            }
            std::fprintf(stderr, "  link obs %d mean before %.2f after %.2f px\n", nb, sb / std::max(nb, 1), sa / std::max(nb, 1));
        }
    }
    st->T_new = T[F - 1];
    if (st->link_inliers < o.cba_min_inlier * st->links) {
        st->reject = 3;
        return false;
    }
    if (!have_cov || st->sig_yaw_deg > o.cba_max_sig_yaw_deg || st->sig_pos > o.cba_max_sig_pos) {
        st->reject = 4;
        return false;
    }
    st->ok = true;
    do_wb();  // with links only after the gates passed (a wrong link must not bend the map)
    if (o.cba_writeback && !st->wb) {
        for (int f = 0; f < F; f++) kf_[f0 + f].T_wc = T[f];
        for (size_t j = 0; j < P; j++)
            if (nobs[j] >= 2)
                for (int a = 0; a < 3; a++) pt_[pts[j]].X[a] = (float)X[j][a];
    }
    return true;
}

int Map::proximity(const Pose &T, double t_cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                   const std::unordered_map<int, Landmark> &L, const std::unordered_map<int, int> &assoc,
                   std::vector<std::pair<int, int>> *out) const
{
    const double cz[3] = {T.R[2], T.R[5], T.R[8]};
    std::vector<char> host_ok(kf_.size(), 0);
    for (size_t k = 0; k < kf_.size(); k++) {
        const Pose &H = kf_[k].T_wc;
        const double d[3] = {H.p[0] - T.p[0], H.p[1] - T.p[1], H.p[2] - T.p[2]};
        const double hz[3] = {H.R[2], H.R[5], H.R[8]};
        host_ok[k] = g3::norm(d) < o.radius_m && cz[0] * hz[0] + cz[1] * hz[1] + cz[2] * hz[2] > 0.5 && t_cur - kf_[k].t > o.min_age_s;
    }
    std::unordered_map<int, char> used_pt, used_tr, cur_ids;
    for (const auto &l : *out) used_tr[l.first] = 1, used_pt[l.second] = 1;
    for (const auto &f : feat) cur_ids[f.id] = 1;
    const float r = o.prox_px / cam.fx, sep = o.prox_sep_px / cam.fx;
    struct C {
        int f, p;
        float d;
    };
    std::vector<C> cand;
    for (size_t i = 0; i < pt_.size(); i++) {
        const MapPoint &p = pt_[i];
        if (!host_ok[p.host] || used_pt.count((int)i) || L.count(p.track) || cur_ids.count(p.track)) continue;
        float x, y;
        if (!project_norm(T, p.X, &x, &y)) continue;
        float d1 = 1e9f, d2 = 1e9f;
        int b = -1;
        for (size_t j = 0; j < feat.size(); j++) {
            const float dx = feat[j].x - x, dy = feat[j].y - y;
            if (std::abs(dx) > sep || std::abs(dy) > sep) continue;
            const float d = std::sqrt(dx * dx + dy * dy);
            if (d < d1) d2 = d1, d1 = d, b = (int)j;
            else if (d < d2) d2 = d;
        }
        if (b < 0 || d1 > r || d2 < sep) continue;
        const KfFeat &f = feat[b];
        if (assoc.count(f.id) || used_tr.count(f.id)) continue;
        if (p.has_desc && f.has_desc && vio_hamming256(p.desc.data(), f.desc.data()) > o.prox_max_hamming) continue;
        cand.push_back({b, (int)i, d1});
    }
    // one map point per feature: the nearest
    std::sort(cand.begin(), cand.end(), [](const C &a, const C &b) { return a.d < b.d; });
    std::unordered_map<int, char> taken;
    int n = 0;
    for (const auto &c : cand) {
        if (taken.count(c.f)) continue;
        taken[c.f] = 1;
        out->push_back({feat[c.f].id, c.p});
        n++;
    }
    return n;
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
        if (!p.has_desc || !host_ok[p.host] || L.count(p.track) || cur_ids.count(p.track)) continue;  // no descriptor / its own track is still alive
        if (o.mat_only && (p.n_obs < o.mat_nobs || p.sigma < 0 || p.sigma > o.mat_sig)) continue;  // immature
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
    static const bool mdbg = std::getenv("E8_MAT_DBG") != nullptr;
    if (mdbg)
        for (int i = 0; i < n; i++)
            if (inl[i]) {
                const MapPoint &p = pt_[m[i].p];
                std::fprintf(stderr, "matdbg %.3f nobs %d sigma %.4f par %.2f age %.1f\n", cur.t, p.n_obs, p.sigma, p.par_deg, cur.t - kf_[p.host].t);
            }
}

namespace {
// inline Hamming distance of 256-bit descriptors for the pose-free search (popcnt instruction where available;
// the core vio_hamming256 is an out-of-line call and, without -mpopcnt, a library popcount)
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("popcnt")))
#endif
inline int ham256(const uint8_t *a, const uint8_t *b)
{
    uint64_t x[4], y[4];
    std::memcpy(x, a, 32);
    std::memcpy(y, b, 32);
    return __builtin_popcountll(x[0] ^ y[0]) + __builtin_popcountll(x[1] ^ y[1]) + __builtin_popcountll(x[2] ^ y[2]) + __builtin_popcountll(x[3] ^ y[3]);
}
}  // namespace

void Map::mih_update(int last_old)
{
    for (; mih_seen_ < pt_.size(); mih_seen_++) mih_pending_.push_back((int)mih_seen_);
    size_t w = 0;
    for (size_t r = 0; r < mih_pending_.size(); r++) {
        const int i = mih_pending_[r];
        const MapPoint &p = pt_[i];
        if (!p.has_desc || p.host > last_old) {  // later (a track gets its descriptor and host when it is first described)
            mih_pending_[w++] = i;
            continue;
        }
        for (uint32_t c = 0; c < 16; c++) mih_[c << 16 | (uint32_t)p.desc[2 * c] << 8 | p.desc[2 * c + 1]].push_back(i);
    }
    mih_pending_.resize(w);
}

void Map::associate_free(const Keyframe &cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                         const std::unordered_map<int, Landmark> &L, std::vector<unsigned char> &mem,
                         std::vector<std::pair<int, int>> *out, AssocStats *st)
{
    const auto tic = std::chrono::steady_clock::now();
    *st = AssocStats();
    const int K = (int)kf_.size(), last_old = K - 1 - o.lf_gap;
    if (last_old < 0 || feat.empty()) return;
    std::unordered_map<int, char> cur_ids;
    for (const auto &f : feat) cur_ids[f.id] = 1;
    auto usable = [&](int i) {
        const MapPoint &p = pt_[i];
        return p.has_desc && p.host <= last_old && !L.count(p.track) && !cur_ids.count(p.track);
    };
    std::vector<int> cand;  // old map points with a descriptor (brute force, and the neighbourhood matching below)
    std::vector<int> votes(K, 0);
    if (o.lf_mih) {
        mih_update(last_old);
        st->candidates = (int)mih_.size();
        // 1. votes: nearest old map point among those sharing a 16-bit chunk with the descriptor
        std::vector<int> seen_stamp(pt_.size(), -1);
        for (size_t j = 0; j < feat.size(); j++) {
            const KfFeat &f = feat[j];
            if (!f.has_desc) continue;
            int b1 = 1 << 20, bp = -1;
            for (uint32_t c = 0; c < 16; c++) {
                const uint32_t key = c << 16 | (uint32_t)f.desc[2 * c] << 8 | f.desc[2 * c + 1];
                auto it = mih_.find(key);
                if (it == mih_.end()) continue;
                for (int i : it->second) {
                    if (seen_stamp[i] == (int)j) continue;
                    seen_stamp[i] = (int)j;
                    const int d = ham256(pt_[i].desc.data(), f.desc.data());
                    if (d < b1 && usable(i)) b1 = d, bp = i;
                }
            }
            if (bp >= 0 && b1 <= o.lf_vote_ham) votes[pt_[bp].host]++;
        }
    } else {
        for (size_t i = 0; i < pt_.size(); i++)
            if (usable((int)i)) cand.push_back((int)i);
        st->candidates = (int)cand.size();
        if (cand.empty()) return;
        // 1. votes: nearest old map point of every descriptor
        for (const auto &f : feat) {
            if (!f.has_desc) continue;
            int b1 = 1 << 20, bp = -1;
            for (int i : cand) {
                const int d = ham256(pt_[i].desc.data(), f.desc.data());
                if (d < b1) b1 = d, bp = i;
            }
            if (bp >= 0 && b1 <= o.lf_vote_ham) votes[pt_[bp].host]++;
        }
    }
    st->ms_vote = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
    int kb = -1, vb = 0;  // best keyframe by votes summed over its neighbourhood
    for (int k = 0; k <= last_old; k++) {
        int v = 0;
        for (int j = std::max(0, k - o.lf_nbr); j <= std::min(last_old, k + o.lf_nbr); j++) v += votes[j];
        if (v > vb) vb = v, kb = k;
    }
    st->votes = vb, st->vote_kf = kb;
    if (kb < 0 || vb < o.lf_min_votes) {
        st->reject = 1;
        st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
        return;
    }
    // 2. matching against the points of the neighbourhood, ratio test
    struct M {
        int p, f, d;
    };
    std::vector<M> best_of_feat(feat.size(), M{-1, -1, 1 << 20});
    std::vector<int> nb;  // usable points hosted in the neighbourhood (from the keyframe observations)
    {
        std::unordered_map<int, char> got;
        for (int k = std::max(0, kb - o.lf_nbr); k <= std::min(last_old, kb + o.lf_nbr); k++)
            for (const auto &ob : kf_[k].obs) {
                const MapPoint &p = pt_[ob.pt];
                if (p.host >= kb - o.lf_nbr && p.host <= kb + o.lf_nbr && usable(ob.pt) && !got[ob.pt]) got[ob.pt] = 1, nb.push_back(ob.pt);
            }
    }
    for (int i : nb) {
        const MapPoint &p = pt_[i];
        int b1 = 1 << 20, b2 = 1 << 20, bf = -1;
        for (size_t j = 0; j < feat.size(); j++) {
            if (!feat[j].has_desc) continue;
            const int d = ham256(p.desc.data(), feat[j].desc.data());
            if (d < b1) b2 = b1, b1 = d, bf = (int)j;
            else if (d < b2) b2 = d;
        }
        if (bf < 0 || b1 > o.max_hamming || (b2 < (1 << 20) && b1 > o.ratio * b2)) continue;
        if (b1 < best_of_feat[bf].d) best_of_feat[bf] = M{i, bf, b1};
    }
    std::vector<M> m;
    for (const auto &b : best_of_feat)
        if (b.p >= 0) m.push_back(b);
    st->ms_match = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count() - st->ms_vote;
    st->matches = (int)m.size();
    auto done = [&]() { st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count(); };
    if ((int)m.size() < std::max(o.min_matches, o.lf_min_inl)) {
        st->reject = 1;
        done();
        return;
    }
    // 3. gravity-fixed PnP RANSAC
    const int n = (int)m.size();
    const Pose &T = cur.T_wc;
    std::vector<float> fx(n), fy(n), fz(n), X(n), Y(n), Z(n), u(n), v(n);
    for (int i = 0; i < n; i++) {
        const KfFeat &f = feat[m[i].f];
        const float nn = std::sqrt(f.x * f.x + f.y * f.y + 1.0f);
        fx[i] = f.x / nn, fy[i] = f.y / nn, fz[i] = 1.0f / nn;
        const MapPoint &p = pt_[m[i].p];
        X[i] = p.X[0], Y[i] = p.X[1], Z[i] = p.X[2];
        u[i] = f.u, v[i] = f.v;
    }
    const float up_c[3] = {(float)T.R[6], (float)T.R[7], (float)T.R[8]};
    PnpOptions po;
    vio_pnp_default_options(&po, cam.fx);
    po.min_inliers = std::max(o.pnp_min_inliers, o.lf_min_inl);
    po.thr = o.lf_thr_px / cam.fx;
    po.seed = (unsigned)(cur.index * 2654435761u + 7u);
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
    if (rep.status != 0 || !rep.accepted || rep.inliers < o.lf_min_inl || rep.inliers < o.min_inlier_ratio * n) {
        st->reject = 2;
        done();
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
    if (st->dp > o.lf_max_dp || st->drot_deg > o.lf_max_drot_deg) {
        st->reject = 3;
        done();
        return;
    }
    for (int i = 0; i < n; i++)
        if (inl[i]) out->push_back({feat[m[i].f].id, m[i].p});
    done();
}

}  // namespace pipe
}  // namespace vio
