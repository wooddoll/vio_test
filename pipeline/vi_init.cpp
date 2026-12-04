#include "vi_init.h"

#include <array>
#include <cmath>
#include <algorithm>
#include <cstring>

#include "geom.h"

namespace vio {
namespace pipe {
namespace {

using namespace g3;

// Solve the n x n symmetric system S x = s (n <= 6) by Cholesky; returns the pivot ratio
// (largest / smallest), or 0 if not positive definite.
double chol_solve(int n, double *S, const double *s, double *x)
{
    double L[36] = {0};
    double pmax = 0, pmin = 1e300;
    for (int j = 0; j < n; j++) {
        double d = S[j * n + j];
        for (int k = 0; k < j; k++) d -= L[j * 6 + k] * L[j * 6 + k];
        if (!(d > 0)) return 0;
        pmax = std::max(pmax, d), pmin = std::min(pmin, d);
        L[j * 6 + j] = std::sqrt(d);
        for (int i = j + 1; i < n; i++) {
            double v = S[i * n + j];
            for (int k = 0; k < j; k++) v -= L[i * 6 + k] * L[j * 6 + k];
            L[i * 6 + j] = v / L[j * 6 + j];
        }
    }
    double y[6];
    for (int i = 0; i < n; i++) {
        double v = s[i];
        for (int k = 0; k < i; k++) v -= L[i * 6 + k] * y[k];
        y[i] = v / L[i * 6 + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double v = y[i];
        for (int k = i + 1; k < n; k++) v -= L[k * 6 + i] * x[k];
        x[i] = v / L[i * 6 + i];
    }
    return pmax / pmin;
}

bool inv3(const double *M, double *I)
{
    const double a = M[0], b = M[1], c = M[2], d = M[3], e = M[4], f = M[5], g = M[6], h = M[7], k = M[8];
    const double A = e * k - f * h, B = -(d * k - f * g), C = d * h - e * g;
    const double det = a * A + b * B + c * C;
    const double tr = a + e + k;
    if (!(std::fabs(det) > 1e-12 * tr * tr * tr)) return false;
    I[0] = A / det, I[1] = -(b * k - c * h) / det, I[2] = (b * f - c * e) / det;
    I[3] = B / det, I[4] = (a * k - c * g) / det, I[5] = -(a * f - c * d) / det;
    I[6] = C / det, I[7] = -(a * h - b * g) / det, I[8] = (a * e - b * d) / det;
    return true;
}

// smallest eigenvalue of a symmetric 3x3 matrix (trigonometric closed form)
double eig_min3(const double *A)
{
    const double p1 = A[1] * A[1] + A[2] * A[2] + A[5] * A[5];
    const double q = (A[0] + A[4] + A[8]) / 3.0;
    const double p2 = (A[0] - q) * (A[0] - q) + (A[4] - q) * (A[4] - q) + (A[8] - q) * (A[8] - q) + 2.0 * p1;
    const double p = std::sqrt(p2 / 6.0);
    if (p < 1e-300) return q;
    double B[9];
    for (int i = 0; i < 9; i++) B[i] = (A[i] - (i % 4 == 0 ? q : 0.0)) / p;
    const double detB = B[0] * (B[4] * B[8] - B[5] * B[7]) - B[1] * (B[3] * B[8] - B[5] * B[6]) + B[2] * (B[3] * B[7] - B[4] * B[6]);
    double r = detB / 2.0;
    r = r < -1 ? -1 : (r > 1 ? 1 : r);
    const double phi = std::acos(r) / 3.0;
    return q + 2.0 * p * std::cos(phi + 2.0 * M_PI / 3.0);
}

struct Ob {
    int kf;
    double f[3];
};
struct Pt {
    int id;
    std::vector<Ob> ob;
    double X[3];
    std::vector<double> w;  // per observation weight
};

struct Kin {  // per keyframe kinematics at a bias guess
    double R[9], dp[3], dv[3], t;
};

class Solver {
public:
    Solver(const std::vector<InitKf> &kfs, const double R_bc[9], const double p_bc[3], const double bg_lin[3],
           const InitOptions &o)
        : kfs_(kfs), o_(o)
    {
        std::memcpy(Rbc_, R_bc, sizeof Rbc_);
        std::memcpy(pbc_, p_bc, sizeof pbc_);
        std::memcpy(bgl_, bg_lin, sizeof bgl_);
        std::unordered_map<int, int> idx;
        for (int i = 0; i < (int)kfs.size(); i++)
            for (const auto &q : kfs[i].obs) {
                auto it = idx.find(q.id);
                int k;
                if (it == idx.end()) {
                    k = (int)pts_.size();
                    idx[q.id] = k;
                    pts_.push_back(Pt{q.id, {}, {0, 0, 0}, {}});
                } else {
                    k = it->second;
                }
                const double n = std::sqrt(q.x * q.x + q.y * q.y + 1.0);
                pts_[k].ob.push_back(Ob{i, {q.x / n, q.y / n, 1.0 / n}});
            }
        std::vector<Pt> keep;
        for (auto &p : pts_)
            if ((int)p.ob.size() >= o.min_obs) keep.push_back(std::move(p));
        pts_.swap(keep);
        for (auto &p : pts_) p.w.assign(p.ob.size(), 1.0);
        s2_ = (o.robust_px / o.focal) * (o.robust_px / o.focal);
        // consecutive keyframe pairs for the rotation-only cost
        pairs_.resize(kfs.size() > 0 ? kfs.size() - 1 : 0);
        for (size_t i = 0; i + 1 < kfs.size(); i++) {
            std::unordered_map<int, const KfObs *> m;
            for (const auto &q : kfs[i].obs) m[q.id] = &q;
            for (const auto &q : kfs[i + 1].obs) {
                auto it = m.find(q.id);
                if (it == m.end()) continue;
                const KfObs &a = *it->second;
                const double na = std::sqrt(a.x * a.x + a.y * a.y + 1.0), nb = std::sqrt(q.x * q.x + q.y * q.y + 1.0);
                pairs_[i].push_back({a.x / na, a.y / na, 1.0 / na, q.x / nb, q.y / nb, 1.0 / nb});
            }
        }
    }

    int n_points() const { return (int)pts_.size(); }
    int n_obs() const
    {
        int n = 0;
        for (const auto &p : pts_) n += (int)p.ob.size();
        return n;
    }

    void kinematics(const double bg[3], std::vector<Kin> *K) const
    {
        K->resize(kfs_.size());
        const double db[3] = {bg[0] - bgl_[0], bg[1] - bgl_[1], bg[2] - bgl_[2]};
        for (size_t i = 0; i < kfs_.size(); i++) {
            Kin &k = (*K)[i];
            k.t = kfs_[i].t - kfs_[0].t;
            if (i == 0) {
                eye(k.R);
                k.dp[0] = k.dp[1] = k.dp[2] = 0;
                k.dv[0] = k.dv[1] = k.dv[2] = 0;
                continue;
            }
            const ImuPreint &P = kfs_[i].pre0;
            double dR[9], JR[9], Jp[9], Jv[9], w[3], E[9];
            for (int a = 0; a < 9; a++) dR[a] = P.dR[a], JR[a] = P.J_R_bg[a], Jp[a] = P.J_p_bg[a], Jv[a] = P.J_v_bg[a];
            mv(JR, db, w);
            exp_so3(w, E);
            mm(dR, E, k.R);
            double c[3];
            mv(Jp, db, c);
            for (int a = 0; a < 3; a++) k.dp[a] = P.dp[a] + c[a];
            mv(Jv, db, c);
            for (int a = 0; a < 3; a++) k.dv[a] = P.dv[a] + c[a];
        }
    }

    // One weighted linear solve. tangent: G_0 = Gc + T d (d 2-DoF), else G_0 free.
    // Returns false if singular. Fills v0, G0, X of the points.
    bool solve(const std::vector<Kin> &K, bool tangent, const double Gc[3], double v0[3], double G0[3], double *cond)
    {
        const int n = tangent ? 5 : 6;
        double T[6] = {0};  // 3x2 tangent basis
        if (tangent) {
            double g[3] = {Gc[0], Gc[1], Gc[2]}, a[3] = {1, 0, 0}, b1[3], b2[3];
            const double gn = norm(g);
            for (double &x : g) x /= gn;
            if (std::fabs(g[0]) > 0.8) a[0] = 0, a[1] = 1;
            cross(g, a, b1);
            const double n1 = norm(b1);
            for (double &x : b1) x /= n1;
            cross(g, b1, b2);
            for (int r = 0; r < 3; r++) T[2 * r] = b1[r], T[2 * r + 1] = b2[r];
        }
        double S[36] = {0}, s[6] = {0};
        // per point blocks for the back-substitution
        struct Blk {
            double Hinv[9], Hxt[18], bx[3];
            bool ok;
        };
        std::vector<Blk> blk(pts_.size());
        for (size_t j = 0; j < pts_.size(); j++) {
            Pt &p = pts_[j];
            double Hxx[9] = {0}, Hxt[18] = {0}, bx[3] = {0};
            for (size_t m = 0; m < p.ob.size(); m++) {
                const Ob &ob = p.ob[m];
                const Kin &k = K[ob.kf];
                double Rc[9], A[9], F[9];
                mm(k.R, Rbc_, Rc);
                skew(ob.f, F);
                // A = [f]x Rc^T
                for (int r = 0; r < 3; r++)
                    for (int c = 0; c < 3; c++) A[3 * r + c] = F[3 * r] * Rc[3 * c] + F[3 * r + 1] * Rc[3 * c + 1] + F[3 * r + 2] * Rc[3 * c + 2];
                const double w2 = p.w[m] * p.w[m];
                // B (3 x n): [-t A | (t^2/2) A (T)]
                double B[18];
                const double t = k.t, h = 0.5 * t * t;
                for (int r = 0; r < 3; r++) {
                    for (int c = 0; c < 3; c++) B[r * n + c] = -t * A[3 * r + c];
                    if (tangent) {
                        for (int c = 0; c < 2; c++)
                            B[r * n + 3 + c] = h * (A[3 * r] * T[c] + A[3 * r + 1] * T[2 + c] + A[3 * r + 2] * T[4 + c]);
                    } else {
                        for (int c = 0; c < 3; c++) B[r * n + 3 + c] = h * A[3 * r + c];
                    }
                }
                // rhs = A k_i (- h A Gc), k_i = dp_i + R_i p_bc
                double kv[3], rp[3], rhs[3];
                mv(k.R, pbc_, rp);
                for (int a = 0; a < 3; a++) kv[a] = k.dp[a] + rp[a];
                if (tangent)
                    for (int a = 0; a < 3; a++) kv[a] -= h * Gc[a];
                mv(A, kv, rhs);
                for (int r = 0; r < 3; r++)
                    for (int c = 0; c < 3; c++) {
                        double v = 0;
                        for (int q = 0; q < 3; q++) v += A[3 * q + r] * A[3 * q + c];
                        Hxx[3 * r + c] += w2 * v;
                    }
                for (int r = 0; r < 3; r++) {
                    for (int c = 0; c < n; c++) {
                        double v = 0;
                        for (int q = 0; q < 3; q++) v += A[3 * q + r] * B[q * n + c];
                        Hxt[r * n + c] += w2 * v;
                    }
                    double v = 0;
                    for (int q = 0; q < 3; q++) v += A[3 * q + r] * rhs[q];
                    bx[r] += w2 * v;
                }
                for (int r = 0; r < n; r++) {
                    for (int c = 0; c < n; c++) {
                        double v = 0;
                        for (int q = 0; q < 3; q++) v += B[q * n + r] * B[q * n + c];
                        S[r * n + c] += w2 * v;
                    }
                    double v = 0;
                    for (int q = 0; q < 3; q++) v += B[q * n + r] * rhs[q];
                    s[r] += w2 * v;
                }
            }
            Blk &b = blk[j];
            // the rhs convention: A X + B th = rhs  ->  normal eqs  [Hxx Hxt; Htx Htt] [X; th] = [bx; s]
            const double tr = Hxx[0] + Hxx[4] + Hxx[8];
            for (int a = 0; a < 3; a++) Hxx[4 * a] += 1e-9 * tr;
            b.ok = inv3(Hxx, b.Hinv);
            std::memcpy(b.Hxt, Hxt, sizeof Hxt);
            std::memcpy(b.bx, bx, sizeof bx);
            if (!b.ok) continue;
            // S -= Htx Hinv Hxt, s -= Htx Hinv bx
            double HiH[18], Hib[3];
            for (int r = 0; r < 3; r++) {
                for (int c = 0; c < n; c++) HiH[r * n + c] = b.Hinv[3 * r] * Hxt[c] + b.Hinv[3 * r + 1] * Hxt[n + c] + b.Hinv[3 * r + 2] * Hxt[2 * n + c];
                Hib[r] = b.Hinv[3 * r] * bx[0] + b.Hinv[3 * r + 1] * bx[1] + b.Hinv[3 * r + 2] * bx[2];
            }
            for (int r = 0; r < n; r++) {
                for (int c = 0; c < n; c++) S[r * n + c] -= Hxt[r] * HiH[c] + Hxt[n + r] * HiH[n + c] + Hxt[2 * n + r] * HiH[2 * n + c];
                s[r] -= Hxt[r] * Hib[0] + Hxt[n + r] * Hib[1] + Hxt[2 * n + r] * Hib[2];
            }
        }
        double th[6];
        const double c = chol_solve(n, S, s, th);
        if (cond) *cond = c;
        if (!(c > 0)) return false;
        for (int a = 0; a < 3; a++) v0[a] = th[a];
        if (tangent) {
            for (int a = 0; a < 3; a++) G0[a] = Gc[a] + T[2 * a] * th[3] + T[2 * a + 1] * th[4];
        } else {
            for (int a = 0; a < 3; a++) G0[a] = th[3 + a];
        }
        for (size_t j = 0; j < pts_.size(); j++) {
            const Blk &b = blk[j];
            if (!b.ok) {
                pts_[j].X[0] = pts_[j].X[1] = pts_[j].X[2] = NAN;
                continue;
            }
            double r[3];
            for (int a = 0; a < 3; a++) {
                r[a] = b.bx[a];
                for (int q = 0; q < n; q++) r[a] -= b.Hxt[a * n + q] * th[q];
            }
            mv(b.Hinv, r, pts_[j].X);
        }
        return true;
    }

    // camera centre of keyframe i (first body frame)
    void centre(const Kin &k, const double v0[3], const double G0[3], double c[3]) const
    {
        double rp[3];
        mv(k.R, pbc_, rp);
        for (int a = 0; a < 3; a++) c[a] = v0[a] * k.t - 0.5 * G0[a] * k.t * k.t + k.dp[a] + rp[a];
    }

    // weights 1 / distance (residuals become angles); returns the angular SSE and counts
    // points in front of their cameras
    double reweight(const std::vector<Kin> &K, const double v0[3], const double G0[3], bool update, int *n_front)
    {
        double sse = 0;
        int front = 0;
        for (auto &p : pts_) {
            if (!std::isfinite(p.X[0])) continue;
            bool all_front = true;
            for (size_t m = 0; m < p.ob.size(); m++) {
                const Kin &k = K[p.ob[m].kf];
                double c[3], d[3], Rc[9], dc[3], e[3];
                centre(k, v0, G0, c);
                for (int a = 0; a < 3; a++) d[a] = p.X[a] - c[a];
                mm(k.R, Rbc_, Rc);
                mtv(Rc, d, dc);
                const double dist = norm(dc);
                if (dc[2] <= 0) all_front = false;
                cross(p.ob[m].f, dc, e);
                const double ang2 = dot(e, e) / std::max(dist * dist, 1e-12);
                // Cauchy: cost s2 log(1 + a^2 / s2), IRLS weight 1 / (1 + a^2 / s2) on the square
                const double u = ang2 / s2_;
                sse += s2_ * std::log1p(u);
                if (update) p.w[m] = std::sqrt(1.0 / (1.0 + u)) / std::max(dist, 0.05);
            }
            front += all_front ? 1 : 0;
        }
        if (n_front) *n_front = front;
        return sse;
    }

    // Full pipeline at one bias: unconstrained solve, norm check, tangent refinement.
    // Returns the angular SSE, or +inf on failure (reason in *status).
    double evaluate(const double bg[3], double v0[3], double G0[3], double *g_ratio, double *cond, int *status)
    {
        std::vector<Kin> K;
        kinematics(bg, &K);
        for (auto &p : pts_) std::fill(p.w.begin(), p.w.end(), 1.0);
        double Gc[3] = {0, 0, 0};
        if (!solve(K, false, Gc, v0, G0, cond)) {
            *status = -2;
            return INFINITY;
        }
        // reweighted unconstrained passes so the norm check sees angular, robust weights
        for (int it = 0; it < 3; it++) {
            reweight(K, v0, G0, true, nullptr);
            if (!solve(K, false, Gc, v0, G0, cond)) {
                *status = -2;
                return INFINITY;
            }
        }
        *g_ratio = norm(G0) / o_.g_norm;
        if (!(std::fabs(*g_ratio - 1.0) <= o_.max_g_ratio_err)) {
            *status = -3;
            return INFINITY;
        }
        for (int it = 0; it < 4; it++) {
            const double gn = norm(G0);
            for (int a = 0; a < 3; a++) Gc[a] = G0[a] * o_.g_norm / gn;
            reweight(K, v0, G0, true, nullptr);
            if (!solve(K, true, Gc, v0, G0, cond)) {
                *status = -2;
                return INFINITY;
            }
        }
        const double gn = norm(G0);
        for (int a = 0; a < 3; a++) G0[a] *= o_.g_norm / gn;
        *status = 0;
        return reweight(K, v0, G0, false, nullptr);
    }

    // eigenvalue cost of one pair at camera rotation Rc (camera j into camera i)
    double pair_cost(size_t i, const double Rc[9]) const
    {
        double M[9] = {0};
        for (const auto &c : pairs_[i]) {
            double fj[3], n[3];
            mv(Rc, &c[3], fj);
            cross(&c[0], fj, n);
            for (int r = 0; r < 3; r++)
                for (int q = 0; q < 3; q++) M[3 * r + q] += n[r] * n[q];
        }
        return eig_min3(M) / (double)pairs_[i].size();
    }

    // Visual rotation of each consecutive pair: Newton steps on the pair's eigenvalue cost over
    // a left increment of the camera rotation, from the gyro rotation at bg_lin. Body frame
    // result R_vis[i] (body i+1 into body i); ok[i] = 0 for pairs with too few correspondences
    // or a cost that stays high (no single translation explains them).
    void visual_rotations(std::vector<std::array<double, 9>> *Rv, std::vector<char> *ok) const
    {
        std::vector<Kin> K;
        kinematics(bgl_, &K);
        Rv->assign(pairs_.size(), {});
        ok->assign(pairs_.size(), 0);
        for (size_t i = 0; i < pairs_.size(); i++) {
            if (pairs_[i].size() < 15) continue;
            double Rij[9], tmp[9], Rc[9];
            mtm(K[i].R, K[i + 1].R, Rij);
            mtm(Rbc_, Rij, tmp);
            mm(tmp, Rbc_, Rc);
            double c0 = pair_cost(i, Rc);
            const double h = 1e-4;
            for (int it = 0; it < 12; it++) {
                auto at = [&](const double w[3]) {
                    double E[9], R2[9];
                    exp_so3(w, E);
                    mm(E, Rc, R2);
                    return pair_cost(i, R2);
                };
                double g[3], H[9], fp[3], fm[3];
                for (int a = 0; a < 3; a++) {
                    double w[3] = {0, 0, 0};
                    w[a] = h;
                    fp[a] = at(w);
                    w[a] = -h;
                    fm[a] = at(w);
                    g[a] = (fp[a] - fm[a]) / (2 * h);
                    H[4 * a] = (fp[a] - 2 * c0 + fm[a]) / (h * h);
                }
                for (int a = 0; a < 3; a++)
                    for (int b = a + 1; b < 3; b++) {
                        double w[3] = {0, 0, 0};
                        w[a] = h, w[b] = h;
                        H[3 * a + b] = H[3 * b + a] = (at(w) - fp[a] - fp[b] + c0) / (h * h);
                    }
                double lam = 1e-4 * std::fabs(H[0] + H[4] + H[8]) / 3.0 + 1e-300;
                bool improved = false;
                double step[3] = {0, 0, 0};
                for (int tries = 0; tries < 8 && !improved; tries++, lam *= 10) {
                    double Hl[9], Hi[9];
                    std::memcpy(Hl, H, sizeof Hl);
                    for (int a = 0; a < 3; a++) Hl[4 * a] += lam;
                    if (!inv3(Hl, Hi)) continue;
                    mv(Hi, g, step);
                    for (double &x : step) x = -x;
                    if (norm(step) > 0.1) continue;  // stay local (the gyro is within a few degrees)
                    const double c1 = at(step);
                    if (c1 < c0) {
                        double E[9], R2[9];
                        exp_so3(step, E);
                        mm(E, Rc, R2);
                        std::memcpy(Rc, R2, sizeof Rc);
                        c0 = c1;
                        improved = true;
                    }
                }
                if (!improved || norm(step) < 1e-7) break;
            }
            // quality: mean squared epipolar residual (angle^2) below (3 px)^2
            const double px = 3.0 / o_.focal;
            if (!(c0 < px * px)) continue;
            double t1[9];
            mm(Rbc_, Rc, t1);
            mmt(t1, Rbc_, (*Rv)[i].data());  // body j into body i: R_bc Rc R_bc^T
            (*ok)[i] = 1;
        }
    }

    // Gyro bias from the visual rotations: robust (Cauchy, 0.5 deg) least squares on
    // Log(R_vis^T R_i^T R_j) over b_g, Gauss-Newton with numerical Jacobians.
    bool fit_bias(const std::vector<std::array<double, 9>> &Rv, const std::vector<char> &ok, double bg[3], int *n_used) const
    {
        int n = 0;
        for (char c : ok) n += c;
        *n_used = n;
        if (n < 4) return false;
        const double s2 = std::pow(0.5 * M_PI / 180.0, 2);
        auto resid = [&](const double b[3], std::vector<double> *r) {
            std::vector<Kin> K;
            kinematics(b, &K);
            r->clear();
            for (size_t i = 0; i < Rv.size(); i++) {
                if (!ok[i]) continue;
                double Rij[9], E[9], w[3];
                mtm(K[i].R, K[i + 1].R, Rij);
                mtm(Rv[i].data(), Rij, E);
                log_so3(E, w);
                r->push_back(w[0]), r->push_back(w[1]), r->push_back(w[2]);
            }
        };
        std::vector<double> r0, rp;
        for (int it = 0; it < 8; it++) {
            resid(bg, &r0);
            const size_t m = r0.size();
            std::vector<double> J(m * 3);
            const double h = 1e-5;
            for (int a = 0; a < 3; a++) {
                double b[3] = {bg[0], bg[1], bg[2]};
                b[a] += h;
                resid(b, &rp);
                for (size_t k = 0; k < m; k++) J[k * 3 + a] = (rp[k] - r0[k]) / h;
            }
            double H[9] = {0}, g[3] = {0};
            for (size_t k = 0; k < m; k += 3) {
                const double e2 = r0[k] * r0[k] + r0[k + 1] * r0[k + 1] + r0[k + 2] * r0[k + 2];
                const double w = 1.0 / (1.0 + e2 / s2);
                for (size_t q = k; q < k + 3; q++) {
                    for (int a = 0; a < 3; a++) {
                        g[a] += w * J[q * 3 + a] * r0[q];
                        for (int b = 0; b < 3; b++) H[3 * a + b] += w * J[q * 3 + a] * J[q * 3 + b];
                    }
                }
            }
            double Hi[9], step[3];
            if (!inv3(H, Hi)) return false;
            mv(Hi, g, step);
            for (int a = 0; a < 3; a++) bg[a] -= step[a];
            if (norm(step) < 1e-6) break;
        }
        return true;
    }

    // rotation-compensated parallax (px) of each point between its first and last observation,
    // rotations from the preintegration at bias bg; median over the points
    double parallax_px(const double bg[3]) const
    {
        std::vector<Kin> K;
        kinematics(bg, &K);
        std::vector<double> v;
        for (const auto &p : pts_) {
            const Ob &a = p.ob.front(), &b = p.ob.back();
            double Ra[9], Rb[9], fa[3], fb[3];
            mm(K[a.kf].R, Rbc_, Ra);
            mm(K[b.kf].R, Rbc_, Rb);
            mv(Ra, a.f, fa);
            mv(Rb, b.f, fb);
            const double c = std::min(1.0, dot(fa, fb));
            v.push_back(std::acos(c) * o_.focal);
        }
        if (v.empty()) return 0;
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    }

    const std::vector<Pt> &points() const { return pts_; }

private:
    const std::vector<InitKf> &kfs_;
    InitOptions o_;
    double Rbc_[9], pbc_[3], bgl_[3], s2_ = 1.0;
    std::vector<Pt> pts_;
    std::vector<std::vector<std::array<double, 6>>> pairs_;
};

}  // namespace

int vi_init_linear(const std::vector<InitKf> &kfs, const double R_bc[9], const double p_bc[3], const double bg_lin[3],
                   const InitOptions &o, InitResult *res)
{
    *res = InitResult();
    if (kfs.size() < 3) return res->status = -1;
    Solver S(kfs, R_bc, p_bc, bg_lin, o);
    res->n_points = S.n_points();
    res->n_obs = S.n_obs();
    if (res->n_points < o.min_points) return res->status = -1;
    double bg[3] = {bg_lin[0], bg_lin[1], bg_lin[2]}, v0[3], G0[3], gr = 0, cond = 0;
    int st = 0;
    double f0 = S.evaluate(bg, v0, G0, &gr, &cond, &st);
    if (o.estimate_bg) {
        std::vector<std::array<double, 9>> Rv;
        std::vector<char> okp;
        S.visual_rotations(&Rv, &okp);
        int used = 0;
        if (!S.fit_bias(Rv, okp, bg, &used)) {
            res->n_rot_pairs = used;
            return res->status = -4;
        }
        res->n_rot_pairs = used;
        f0 = S.evaluate(bg, v0, G0, &gr, &cond, &st);
    }
    res->g_ratio = gr;
    res->cond = cond;
    res->parallax_px = S.parallax_px(bg);
    if (res->parallax_px < o.min_parallax_px) return res->status = -5;
    if (st != 0) return res->status = st;
    for (int a = 0; a < 3; a++) res->bg[a] = bg[a];
    if (std::sqrt(g3::dot(bg, bg)) > o.max_bg) return res->status = -4;
    res->rms_px = o.focal * std::sqrt(f0 / std::max(1, res->n_obs));
    std::memcpy(res->G0, G0, sizeof res->G0);
    std::memcpy(res->v0, v0, sizeof res->v0);
    // gravity-aligned world: R_w0 G_0 = (0, 0, |g|), yaw of the first body 0
    double ez[3] = {0, 0, 1}, Rw0[9], Rz[9], tmp[9];
    g3::rot_between(G0, ez, Rw0);
    g3::rot_z(-g3::yaw_of(Rw0), Rz);
    g3::mm(Rz, Rw0, tmp);
    std::memcpy(Rw0, tmp, sizeof Rw0);
    std::vector<Kin> K;
    S.kinematics(bg, &K);
    res->T_wb.resize(kfs.size());
    res->v.resize(kfs.size());
    for (size_t i = 0; i < kfs.size(); i++) {
        const Kin &k = K[i];
        double p[3], v[3];
        for (int a = 0; a < 3; a++) {
            p[a] = v0[a] * k.t - 0.5 * G0[a] * k.t * k.t + k.dp[a];
            v[a] = v0[a] - G0[a] * k.t + k.dv[a];  // R_0 = I: v_i = v_0 - G_0 t + dv_0i
        }
        g3::mm(Rw0, k.R, res->T_wb[i].R);
        g3::mv(Rw0, p, res->T_wb[i].p);
        double vw[3];
        g3::mv(Rw0, v, vw);
        res->v[i] = {vw[0], vw[1], vw[2]};
    }
    for (size_t i = 1; i < res->T_wb.size(); i++) {
        const double d[3] = {res->T_wb[i].p[0] - res->T_wb[i - 1].p[0], res->T_wb[i].p[1] - res->T_wb[i - 1].p[1],
                             res->T_wb[i].p[2] - res->T_wb[i - 1].p[2]};
        res->path_m += g3::norm(d);
    }
    for (const auto &p : S.points()) {
        if (!std::isfinite(p.X[0])) continue;
        double Xw[3];
        g3::mv(Rw0, p.X, Xw);
        res->X[p.id] = {Xw[0], Xw[1], Xw[2]};
    }
    return res->status = 0;
}

}  // namespace pipe
}  // namespace vio
