#include "posegraph.h"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace vio {
namespace pipe {

namespace {

double wrap(double a) { return std::remainder(a, 2 * M_PI); }

// residual (4) and Jacobians (4x4 each, columns th, px, py, pz) of one edge
void edge_lin(const PgEdge &e, const double *th, const double *p, double *r, double *Ji, double *Jj)
{
    const double c = std::cos(th[e.i]), s = std::sin(th[e.i]);
    const double *pi = p + 3 * e.i, *pj = p + 3 * e.j;
    const double d[3] = {pj[0] - pi[0], pj[1] - pi[1], pj[2] - pi[2]};
    const double Rt[9] = {c, s, 0, -s, c, 0, 0, 0, 1};
    for (int a = 0; a < 3; a++) r[a] = Rt[3 * a] * d[0] + Rt[3 * a + 1] * d[1] + Rt[3 * a + 2] * d[2] - e.dp[a];
    r[3] = wrap(th[e.j] - th[e.i] - e.dth);
    if (!Ji) return;
    const double dth[3] = {-s * d[0] + c * d[1], -c * d[0] - s * d[1], 0};
    for (int a = 0; a < 3; a++) {
        Ji[4 * a] = dth[a], Jj[4 * a] = 0;
        for (int b = 0; b < 3; b++) Ji[4 * a + 1 + b] = -Rt[3 * a + b], Jj[4 * a + 1 + b] = Rt[3 * a + b];
    }
    Ji[12] = -1, Ji[13] = Ji[14] = Ji[15] = 0;
    Jj[12] = 1, Jj[13] = Jj[14] = Jj[15] = 0;
}

void edge_w(const PgEdge &e, double *W)
{
    const double wp = e.w / (e.sp * e.sp), wt = e.w / (e.sth * e.sth);
    W[0] = W[1] = W[2] = wp, W[3] = wt;
}

}  // namespace

void PoseGraph::add_node(double th_raw, const double p_raw[3], int nseq, double sp_per_m, double sp_min, double sth_per_m, double sth_min)
{
    const int k = size();
    th0_.push_back(th_raw);
    for (int a = 0; a < 3; a++) p0_.push_back(p_raw[a]);
    if (k == 0) {
        th_.push_back(th_raw);
        for (int a = 0; a < 3; a++) p_.push_back(p_raw[a]);
        return;
    }
    // carry the correction of the previous node: same yaw offset, raw relative motion rotated by it
    const int q = k - 1;
    const double dy = wrap(th_[q] - th0_[q]), c = std::cos(dy), s = std::sin(dy);
    const double d[3] = {p_raw[0] - p0_[3 * q], p_raw[1] - p0_[3 * q + 1], p_raw[2] - p0_[3 * q + 2]};
    th_.push_back(wrap(th_raw + dy));
    p_.push_back(p_[3 * q] + c * d[0] - s * d[1]);
    p_.push_back(p_[3 * q + 1] + s * d[0] + c * d[1]);
    p_.push_back(p_[3 * q + 2] + d[2]);
    for (int i = std::max(0, k - nseq); i < k; i++) {
        PgEdge e;
        e.i = i, e.j = k;
        const double ci = std::cos(th0_[i]), si = std::sin(th0_[i]);
        const double dd[3] = {p_raw[0] - p0_[3 * i], p_raw[1] - p0_[3 * i + 1], p_raw[2] - p0_[3 * i + 2]};
        e.dp[0] = ci * dd[0] + si * dd[1], e.dp[1] = -si * dd[0] + ci * dd[1], e.dp[2] = dd[2];
        e.dth = wrap(th_raw - th0_[i]);
        const double dist = std::sqrt(dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2]);
        e.sp = std::max(sp_min, sp_per_m * dist), e.sth = std::max(sth_min, sth_per_m * dist);
        e_.push_back(e);
    }
}

void PoseGraph::add_loop(int i, int j, const double dp[3], double dth, double sp, double sth)
{
    PgEdge e;
    e.i = i, e.j = j;
    for (int a = 0; a < 3; a++) e.dp[a] = dp[a];
    e.dth = dth, e.sp = sp, e.sth = sth, e.loop = true;
    e_.push_back(e);
}

int PoseGraph::loops() const
{
    int n = 0;
    for (const auto &e : e_) n += e.loop;
    return n;
}

bool PoseGraph::optimize(int gn_iters, double huber_sig, PgStats *st)
{
    const auto tic = std::chrono::steady_clock::now();
    *st = PgStats();
    const int N = size(), n = 4 * N, b = 4 * (kBand + 1) - 1;
    st->nodes = N, st->edges = (int)e_.size(), st->loops = loops();
    if (N < 2 || st->loops == 0) return false;
    auto cost = [&](bool reweight) {
        double c = 0;
        int down = 0;
        for (auto &e : e_) {
            double r[4];
            edge_lin(e, th_.data(), p_.data(), r, nullptr, nullptr);
            const double m2 = r[0] * r[0] / (e.sp * e.sp) + r[1] * r[1] / (e.sp * e.sp) + r[2] * r[2] / (e.sp * e.sp) + r[3] * r[3] / (e.sth * e.sth);
            if (reweight && e.loop) {
                const double m = std::sqrt(m2);
                e.w = m > huber_sig ? huber_sig / m : 1.0;
                down += m > huber_sig;
            }
            c += e.loop ? (std::sqrt(m2) > huber_sig ? 2 * huber_sig * std::sqrt(m2) - huber_sig * huber_sig : m2) : m2;
        }
        if (reweight) st->down = down;
        return c;
    };
    const double kGauge = 1e12;  // node 0 holds the map frame
    std::vector<double> g(n), L((size_t)n * (b + 1)), x(n), rr(n), z(n), pp(n), Hp(n);
    auto Hmul = [&](const std::vector<double> &v, std::vector<double> &y, const std::vector<double> &Js, const std::vector<double> &Ws) {
        std::fill(y.begin(), y.end(), 0.0);
        for (size_t k = 0; k < e_.size(); k++) {
            const PgEdge &e = e_[k];
            const double *Ji = &Js[32 * k], *Jj = Ji + 16, *W = &Ws[4 * k];
            double u[4];
            for (int a = 0; a < 4; a++) {
                u[a] = 0;
                for (int c = 0; c < 4; c++) u[a] += Ji[4 * a + c] * v[4 * e.i + c] + Jj[4 * a + c] * v[4 * e.j + c];
                u[a] *= W[a];
            }
            for (int c = 0; c < 4; c++)
                for (int a = 0; a < 4; a++) y[4 * e.i + c] += Ji[4 * a + c] * u[a], y[4 * e.j + c] += Jj[4 * a + c] * u[a];
        }
        for (int c = 0; c < 4; c++) y[c] += kGauge * v[c];
    };
    st->cost0 = cost(true);
    std::vector<double> Js(32 * e_.size()), Ws(4 * e_.size());
    for (int it = 0; it < gn_iters; it++) {
        std::fill(g.begin(), g.end(), 0.0);
        std::fill(L.begin(), L.end(), 0.0);
        auto addM = [&](int r, int c, double v) {  // lower band, r >= c
            if (r - c <= b) L[(size_t)r * (b + 1) + (r - c)] += v;
        };
        for (size_t k = 0; k < e_.size(); k++) {
            const PgEdge &e = e_[k];
            double r[4], *Ji = &Js[32 * k], *Jj = Ji + 16, *W = &Ws[4 * k];
            edge_lin(e, th_.data(), p_.data(), r, Ji, Jj);
            edge_w(e, W);
            const bool near = std::abs(e.j - e.i) <= kBand;
            for (int c = 0; c < 4; c++) {
                double gi = 0, gj = 0;
                for (int a = 0; a < 4; a++) gi += Ji[4 * a + c] * W[a] * r[a], gj += Jj[4 * a + c] * W[a] * r[a];
                g[4 * e.i + c] += gi, g[4 * e.j + c] += gj;
            }
            // blocks: (i,i), (j,j) always, (j,i) when near (band preconditioner; far off-diagonal only in Hmul)
            for (int c = 0; c < 4; c++)
                for (int d = 0; d < 4; d++) {
                    double hii = 0, hjj = 0, hji = 0;
                    for (int a = 0; a < 4; a++) {
                        hii += Ji[4 * a + c] * W[a] * Ji[4 * a + d];
                        hjj += Jj[4 * a + c] * W[a] * Jj[4 * a + d];
                        hji += Jj[4 * a + c] * W[a] * Ji[4 * a + d];
                    }
                    if (c >= d) addM(4 * e.i + c, 4 * e.i + d, hii), addM(4 * e.j + c, 4 * e.j + d, hjj);
                    if (near) {
                        if (e.j > e.i) addM(4 * e.j + c, 4 * e.i + d, hji);
                        else addM(4 * e.i + d, 4 * e.j + c, hji);
                    }
                }
        }
        for (int c = 0; c < 4; c++) addM(c, c, kGauge);
        // banded Cholesky in place: L(i, i-k)
        bool ok = true;
        for (int i = 0; i < n && ok; i++)
            for (int j = std::max(0, i - b); j <= i; j++) {
                double s = L[(size_t)i * (b + 1) + (i - j)];
                for (int k = std::max(0, i - b); k < j; k++) s -= L[(size_t)i * (b + 1) + (i - k)] * L[(size_t)j * (b + 1) + (j - k)];
                if (i == j) {
                    if (s <= 0) {
                        ok = false;
                        break;
                    }
                    L[(size_t)i * (b + 1)] = std::sqrt(s);
                } else {
                    L[(size_t)i * (b + 1) + (i - j)] = s / L[(size_t)j * (b + 1)];
                }
            }
        if (!ok) return false;
        auto precond = [&](const std::vector<double> &v, std::vector<double> &y) {
            for (int i = 0; i < n; i++) {
                double s = v[i];
                for (int k = std::max(0, i - b); k < i; k++) s -= L[(size_t)i * (b + 1) + (i - k)] * y[k];
                y[i] = s / L[(size_t)i * (b + 1)];
            }
            for (int i = n - 1; i >= 0; i--) {
                double s = y[i];
                for (int k = i + 1; k <= std::min(n - 1, i + b); k++) s -= L[(size_t)k * (b + 1) + (k - i)] * y[k];
                y[i] = s / L[(size_t)i * (b + 1)];
            }
        };
        // PCG: H x = -g
        std::fill(x.begin(), x.end(), 0.0);
        for (int i = 0; i < n; i++) rr[i] = -g[i];
        precond(rr, z);
        pp = z;
        double rz = 0, r0 = 0;
        for (int i = 0; i < n; i++) rz += rr[i] * z[i], r0 += rr[i] * rr[i];
        for (int k = 0; k < 200; k++) {
            Hmul(pp, Hp, Js, Ws);
            double pHp = 0;
            for (int i = 0; i < n; i++) pHp += pp[i] * Hp[i];
            if (pHp <= 0) break;
            const double al = rz / pHp;
            double rn = 0;
            for (int i = 0; i < n; i++) x[i] += al * pp[i], rr[i] -= al * Hp[i], rn += rr[i] * rr[i];
            st->cg_iters++;
            if (rn < 1e-20 * r0 || rn < 1e-24) break;
            precond(rr, z);
            double rz2 = 0;
            for (int i = 0; i < n; i++) rz2 += rr[i] * z[i];
            const double be = rz2 / rz;
            rz = rz2;
            for (int i = 0; i < n; i++) pp[i] = z[i] + be * pp[i];
        }
        double mx = 0;
        for (int k = 0; k < N; k++) {
            th_[k] = wrap(th_[k] + x[4 * k]);
            for (int a = 0; a < 3; a++) p_[3 * k + a] += x[4 * k + 1 + a], mx = std::max(mx, std::abs(x[4 * k + 1 + a]));
        }
        st->gn_iters++;
        cost(true);  // robust weights for the next linearization
        if (mx < 1e-5) break;
    }
    st->cost1 = cost(false);
    st->ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tic).count();
    return true;
}

}  // namespace pipe
}  // namespace vio
