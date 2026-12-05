#include "map.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>

#include "geom.h"
#include "vio/arena.h"
#include "vio/hamming.h"
#include "vio/pnp.h"

namespace vio {
namespace pipe {

void Map::add_keyframe(const Keyframe &kf, const std::vector<KfFeat> &feat, const std::unordered_map<int, Landmark> &L,
                       const std::unordered_map<int, int> &assoc, const Pose *C)
{
    std::unordered_map<int, const KfFeat *> fid;
    for (const auto &f : feat)
        if (f.has_desc) fid[f.id] = &f;
    const int host = (int)kf_.size();
    MapKf mk;
    mk.t = kf.t;
    mk.T_raw = kf.T_wc;
    mk.T_wc = C ? compose(*C, kf.T_wc) : kf.T_wc;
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
            }
        } else {
            auto it = L.find(o.id);
            if (it == L.end() || it->second.n_kf < 2) continue;
            auto jt = fid.find(o.id);
            MapPoint p;
            p.track = o.id;
            p.host = host;
            p.hx = o.x, p.hy = o.y;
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
        mk.obs.push_back({ip, o.x, o.y});
    }
    kf_.push_back(mk);  // one map keyframe per window keyframe (indices stay simple)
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
    std::vector<char> is_fixed(K, 0);
    for (const auto &c : old_cnt) is_fixed[c.second] = 1;
    // points tied to the fixed keyframes (linked points)
    std::vector<char> linked(pts.size(), 0);
    for (const auto &c : old_cnt)
        for (const auto &ob : kf_[c.second].obs)
            if (pt_[ob.pt].relinked && pl.count(ob.pt)) linked[pl[ob.pt]] = 1;
    struct Ob {
        int kf, lp;  // map keyframe, local point
        double x, y;
        bool free;
    };
    std::vector<Ob> obs;
    std::vector<int> nobs(pts.size(), 0);
    for (int k = 0; k < K; k++) {
        const bool fr = k >= f0;
        if (!fr && !is_fixed[k]) continue;
        for (const auto &ob : kf_[k].obs) {
            auto it = pl.find(ob.pt);
            if (it == pl.end() || (!fr && !pt_[ob.pt].relinked)) continue;  // fixed keyframes join only through the relinks
            obs.push_back({k, it->second, ob.x, ob.y, fr});
            nobs[it->second]++;
        }
    }
    for (const auto &ob : obs) st->links += ob.free && linked[ob.lp];
    for (size_t j = 0; j < pts.size(); j++) st->link_pts += linked[j] && nobs[j] >= 2;
    st->free = F, st->fixed = (int)old_cnt.size(), st->points = (int)pts.size(), st->obs = (int)obs.size();
    if (st->links < o.cba_min_links || (int)old_cnt.size() < o.cba_min_fixed || st->link_pts < o.cba_min_link_pts) {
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
            if (nobs[ob.lp] < 2) continue;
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
    const size_t P = pts.size();
    bool have_cov = false;
    for (int it = 0; it <= o.cba_iters; it++) {
        const bool final_pass = it == o.cba_iters;  // linearization at the solution for the marginal covariance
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
            if (nobs[ob.lp] < 2) continue;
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
    // link observations within the inlier threshold
    for (const auto &ob : obs) {
        if (!ob.free || !linked[ob.lp] || nobs[ob.lp] < 2) continue;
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
                if (!linked[ob.lp] || nobs[ob.lp] < 2) continue;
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
    if (o.cba_writeback) {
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
