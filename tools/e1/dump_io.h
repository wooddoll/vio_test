// Loader for E1 window dumps (format: dev_plan.md E1, written by the VINS vio-stats patch).
// Tool side: std containers and filesystem are fine here.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "vio/ba.h"

struct WindowCase {
    std::string dir, seq, name;
    int num_kf = 0;
    double stamp = 0;
    std::vector<float> poses;  // [num_kf][12] R_cw row-major, t_cw (initial state)
    // points
    std::vector<uint8_t> host;
    std::vector<float> rho, px, py;
    // obs, grouped by point (CSR)
    std::vector<int32_t> begin;
    std::vector<uint8_t> okf;
    std::vector<float> ou, ov;

    BaProblem problem() const
    {
        BaProblem P;
        std::memset(&P, 0, sizeof(P));
        P.num_kf = num_kf;
        P.num_points = static_cast<int>(host.size());
        P.num_obs = static_cast<int>(okf.size());
        P.point_host = host.data();
        P.point_x = px.data();
        P.point_y = py.data();
        P.point_obs_begin = begin.data();
        P.obs_kf = okf.data();
        P.obs_u = ou.data();
        P.obs_v = ov.data();
        return P;
    }
    // Initial state; inv_depth points into rho_out.
    BaState state(std::vector<float> &rho_out) const
    {
        BaState s;
        std::memset(&s, 0, sizeof(s));
        for (int k = 0; k < num_kf; k++) {
            for (int i = 0; i < 9; i++) s.R[k][i] = poses[12 * k + i];
            for (int i = 0; i < 3; i++) s.t[k][i] = poses[12 * k + 9 + i];
        }
        rho_out = rho;
        s.inv_depth = rho_out.data();
        return s;
    }
};

template <class T>
static bool read_all(const std::string &path, std::vector<T> &out)
{
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f) return false;
    const auto n = static_cast<size_t>(f.tellg());
    if (n % sizeof(T)) return false;
    out.resize(n / sizeof(T));
    f.seekg(0);
    return static_cast<bool>(f.read(reinterpret_cast<char *>(out.data()), static_cast<std::streamsize>(n)));
}

#pragma pack(push, 1)
struct DumpObsRec {
    uint16_t point_idx;
    uint8_t kf_idx, pad;
    float x, y;
};
#pragma pack(pop)

inline bool load_case(const std::string &dir, WindowCase &c, std::string &err)
{
    namespace fs = std::filesystem;
    c.dir = dir;
    fs::path p(dir);
    c.name = p.filename().string();
    c.seq = p.parent_path().parent_path().filename().string();
    size_t np = 0, no = 0;
    {
        std::ifstream m(dir + "/meta.txt");
        if (!(m >> c.num_kf >> np >> no >> c.stamp)) { err = "meta"; return false; }
    }
    std::vector<float> pts;
    std::vector<DumpObsRec> obs;
    if (!read_all(dir + "/kf_poses.bin", c.poses) || c.poses.size() != size_t(c.num_kf) * 12) { err = "poses"; return false; }
    if (!read_all(dir + "/points.bin", pts) || pts.size() != np * 4) { err = "points"; return false; }
    if (!read_all(dir + "/obs.bin", obs) || obs.size() != no) { err = "obs"; return false; }
    c.host.resize(np);
    c.rho.resize(np);
    c.px.resize(np);
    c.py.resize(np);
    for (size_t i = 0; i < np; i++) {
        c.host[i] = static_cast<uint8_t>(pts[4 * i]);
        c.rho[i] = pts[4 * i + 1];
        c.px[i] = pts[4 * i + 2];
        c.py[i] = pts[4 * i + 3];
    }
    std::stable_sort(obs.begin(), obs.end(), [](const DumpObsRec &a, const DumpObsRec &b) { return a.point_idx < b.point_idx; });
    c.begin.assign(np + 1, 0);
    for (const auto &o : obs) {
        if (o.point_idx >= np) { err = "obs point index"; return false; }
        c.begin[o.point_idx + 1]++;
        c.okf.push_back(o.kf_idx);
        c.ou.push_back(o.x);
        c.ov.push_back(o.y);
    }
    for (size_t i = 0; i < np; i++) c.begin[i + 1] += c.begin[i];
    return true;
}

// Keep only the first nkeep keyframes (op-model experiments): drops observations in
// removed keyframes, points hosted there and points left without observations.
inline void truncate_kf(WindowCase &c, int nkeep)
{
    if (nkeep >= c.num_kf) return;
    WindowCase o = c;
    o.host.clear(); o.rho.clear(); o.px.clear(); o.py.clear();
    o.begin.assign(1, 0); o.okf.clear(); o.ou.clear(); o.ov.clear();
    for (size_t p = 0; p < c.host.size(); p++) {
        if (c.host[p] >= nkeep) continue;
        const size_t n0 = o.okf.size();
        for (int k = c.begin[p]; k < c.begin[p + 1]; k++)
            if (c.okf[k] < nkeep) { o.okf.push_back(c.okf[k]); o.ou.push_back(c.ou[k]); o.ov.push_back(c.ov[k]); }
        if (o.okf.size() == n0) continue;
        o.host.push_back(c.host[p]); o.rho.push_back(c.rho[p]); o.px.push_back(c.px[p]); o.py.push_back(c.py[p]);
        o.begin.push_back(static_cast<int32_t>(o.okf.size()));
    }
    o.num_kf = nkeep;
    o.poses.resize(size_t(nkeep) * 12);
    c = o;
}

inline std::vector<std::string> find_cases(const std::string &root)
{
    namespace fs = std::filesystem;
    std::vector<std::string> out;
    for (auto &seq : fs::directory_iterator(root)) {
        fs::path w = seq.path() / "windows";
        if (!fs::is_directory(w)) continue;
        for (auto &c : fs::directory_iterator(w))
            if (fs::exists(c.path() / "meta.txt")) out.push_back(c.path().string());
    }
    std::sort(out.begin(), out.end());
    return out;
}

// Double-precision residuals of a float state (evaluation only).
struct EvalD {
    double sse = 0;   // plain sum of squared residuals
    double cost = 0;  // sum of rho(|r|^2): Huber if delta > 0, else = sse
    int behind = 0, nonpos_rho = 0;
};
inline EvalD eval_double(const WindowCase &c, const BaState &s, double delta = 0)
{
    EvalD e;
    const int np = static_cast<int>(c.host.size());
    for (int p = 0; p < np; p++) {
        const int h = c.host[p];
        const double rho = s.inv_depth[p];
        if (!(rho > 0)) e.nonpos_rho++;
        const double cc[3] = {c.px[p] - rho * s.t[h][0], c.py[p] - rho * s.t[h][1], 1 - rho * s.t[h][2]};
        double Y[3];
        for (int i = 0; i < 3; i++) Y[i] = s.R[h][i] * cc[0] + s.R[h][3 + i] * cc[1] + s.R[h][6 + i] * cc[2];
        for (int k = c.begin[p]; k < c.begin[p + 1]; k++) {
            const int t = c.okf[k];
            double X[3];
            for (int i = 0; i < 3; i++)
                X[i] = s.R[t][3 * i] * Y[0] + s.R[t][3 * i + 1] * Y[1] + s.R[t][3 * i + 2] * Y[2] + rho * s.t[t][i];
            if (!(X[2] > 0)) e.behind++;
            const double r0 = X[0] / X[2] - c.ou[k], r1 = X[1] / X[2] - c.ov[k];
            const double sq = r0 * r0 + r1 * r1;
            e.sse += sq;
            e.cost += (delta > 0 && sq > delta * delta) ? 2 * delta * std::sqrt(sq) - delta * delta : sq;
        }
    }
    return e;
}
