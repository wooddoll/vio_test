// Relocalization core (P3P Lambda Twist, PnP RANSAC, acceptance gate) on synthetic data.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#include "vio/arena.h"
#include "vio/camera.h"
#include "vio/opcount.h"
#include "vio/pnp.h"

static int g_fail = 0;
#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                       \
            std::printf("\n");                              \
            g_fail++;                                       \
        }                                                   \
    } while (0)

static const VioCamera kEuroc = {VIO_CAM_RADTAN, 752, 480, 458.654f, 457.296f, 367.215f, 248.375f,
                                 {-0.28340811f, 0.07395907f, 0.00019359f, 1.76187114e-05f}};
// OpenLORIS T265 fisheye1 (KB4, from the converted calib.yaml), 848 x 800
static const VioCamera kT265 = {VIO_CAM_KB4, 848, 800, 284.980896f, 286.102386f, 425.244385f, 398.46759f,
                                {-0.0073047108f, 0.0434999317f, -0.0412830412f, 0.00765246013f}};

static void rand_rot(std::mt19937 &rng, double *R)
{
    std::normal_distribution<double> N(0, 1);
    double q[4];
    double n = 0;
    for (double &x : q) x = N(rng), n += x * x;
    n = std::sqrt(n);
    for (double &x : q) x /= n;
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    const double M[9] = {1 - 2 * (y * y + z * z), 2 * (x * y - w * z),     2 * (x * z + w * y),
                         2 * (x * y + w * z),     1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
                         2 * (x * z - w * y),     2 * (y * z + w * x),     1 - 2 * (x * x + y * y)};
    std::memcpy(R, M, sizeof(M));
}

static double rot_err_deg(const float *R, const double *Rt)
{
    double tr = 0;
    for (int i = 0; i < 9; i++) tr += (double)R[i] * Rt[i];
    return std::acos(std::fmin(1.0, std::fmax(-1.0, (tr - 1) / 2))) * 180 / M_PI;
}

static double pctl(std::vector<double> v, double p)
{
    if (v.empty()) return NAN;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, (size_t)(p * v.size()))];
}

// ---- P3P accuracy -------------------------------------------------------------------------
// camera at a random pose; 3 points in a cone of half-angle `half_deg` around the optical axis at
// depths [dmin, dmax]. R_cw, t_cw true; the best of the returned solutions is compared.
static void test_p3p(const char *name, double half_deg, double dmin, double dmax, int trials, double max_fail_pct,
                     double max_med_deg)
{
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> U(0, 1);
    std::vector<double> er, et;
    int fail = 0, nsol_tot = 0;
    for (int tr = 0; tr < trials; tr++) {
        double Rcw[9], tcw[3];
        rand_rot(rng, Rcw);
        for (double &x : tcw) x = (U(rng) - 0.5) * 4;
        float y[9], x[9];
        for (int k = 0; k < 3; k++) {
            const double th = half_deg * M_PI / 180 * std::sqrt(U(rng)), ph = 2 * M_PI * U(rng);
            const double b[3] = {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)};
            const double dpt = dmin + (dmax - dmin) * U(rng);
            const double pc[3] = {b[0] * dpt, b[1] * dpt, b[2] * dpt};
            for (int i = 0; i < 3; i++) {
                y[3 * k + i] = (float)b[i];
                // P_w = R_cw^T (P_c - t_cw)
                x[3 * k + i] = (float)(Rcw[i] * (pc[0] - tcw[0]) + Rcw[3 + i] * (pc[1] - tcw[1]) +
                                       Rcw[6 + i] * (pc[2] - tcw[2]));
            }
        }
        float R[4][9], t[4][3];
        const int ns = vio_p3p(y, x, R, t);
        nsol_tot += ns;
        double best_r = 1e9, best_t = 1e9;
        const double tn = std::sqrt(tcw[0] * tcw[0] + tcw[1] * tcw[1] + tcw[2] * tcw[2]) + dmax;
        for (int s = 0; s < ns; s++) {
            const double e = rot_err_deg(R[s], Rcw);
            const double dt = std::sqrt(std::pow(t[s][0] - tcw[0], 2) + std::pow(t[s][1] - tcw[1], 2) +
                                        std::pow(t[s][2] - tcw[2], 2)) / tn;
            if (e + dt * 57.3 < best_r + best_t * 57.3) best_r = e, best_t = dt;
        }
        if (best_r > 0.1 || best_t > 1e-3) {
            fail++;
            if (getenv("P3P_DEBUG"))
                std::printf("  fail %d: ns %d best rot %.3g deg trans %.3g | y.y %.5f %.5f %.5f\n", tr, ns, best_r, best_t,
                            y[0] * y[3] + y[1] * y[4] + y[2] * y[5], y[0] * y[6] + y[1] * y[7] + y[2] * y[8],
                            y[3] * y[6] + y[4] * y[7] + y[5] * y[8]);
        } else {
            er.push_back(best_r);
            et.push_back(best_t);
        }
    }
    const double fp = 100.0 * fail / trials;
    std::printf("p3p %-26s: %d trials, solutions/trial %.2f, fail (>0.1 deg or >1e-3 rel) %.2f%%, rot med %.2e p99 "
                "%.2e deg, trans rel med %.2e p99 %.2e\n",
                name, trials, (double)nsol_tot / trials, fp, pctl(er, 0.5), pctl(er, 0.99), pctl(et, 0.5),
                pctl(et, 0.99));
    CHECK(fp <= max_fail_pct, "p3p %s: fail rate %.2f%% > %.2f%%", name, fp, max_fail_pct);
    CHECK(pctl(er, 0.5) < max_med_deg, "p3p %s: median rotation error %.2e", name, pctl(er, 0.5));
}

// ---- PnP scenes -----------------------------------------------------------------------------
struct Scene {
    double Rcw[9], tcw[3];  // true world -> camera
    std::vector<float> fx, fy, fz, X, Y, Z, u, v;
    std::vector<int> good;
};

static void world_of(const Scene &s, const double *pc, double *pw)
{
    for (int i = 0; i < 3; i++)
        pw[i] = s.Rcw[i] * (pc[0] - s.tcw[0]) + s.Rcw[3 + i] * (pc[1] - s.tcw[1]) + s.Rcw[6 + i] * (pc[2] - s.tcw[2]);
}

// n matches: inliers are pixels with noise sigma_px of map points at depth [dmin, dmax]; outliers
// (wrong matches) pair the pixel with an unrelated map point of the same scene
static Scene make_scene(const VioCamera &cam, int n, double out_frac, double sigma_px, double dmin, double dmax,
                        unsigned seed)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> N(0, 1);
    Scene s;
    rand_rot(rng, s.Rcw);
    for (double &x : s.tcw) x = (U(rng) - 0.5) * 6;
    while ((int)s.X.size() < n) {
        const float uv[2] = {(float)(10 + U(rng) * (cam.width - 20)), (float)(10 + U(rng) * (cam.height - 20))};
        float b[3];
        if (!vio_cam_unproject(&cam, uv, b)) continue;
        if (cam.model == VIO_CAM_KB4 && b[2] < std::cos(85.0 * M_PI / 180)) continue;
        const double dpt = dmin + (dmax - dmin) * U(rng);
        double pc[3] = {b[0] * dpt, b[1] * dpt, b[2] * dpt}, pw[3];
        const bool out = U(rng) < out_frac;
        if (out) {  // an unrelated scene point: another pixel and depth
            float uv2[2] = {(float)(10 + U(rng) * (cam.width - 20)), (float)(10 + U(rng) * (cam.height - 20))}, b2[3];
            if (!vio_cam_unproject(&cam, uv2, b2)) continue;
            const double d2 = dmin + (dmax - dmin) * U(rng);
            pc[0] = b2[0] * d2, pc[1] = b2[1] * d2, pc[2] = b2[2] * d2;
        }
        world_of(s, pc, pw);
        float uvn[2] = {(float)(uv[0] + sigma_px * N(rng)), (float)(uv[1] + sigma_px * N(rng))}, bn[3];
        if (!vio_cam_unproject(&cam, uvn, bn)) continue;
        s.fx.push_back(bn[0]), s.fy.push_back(bn[1]), s.fz.push_back(bn[2]);
        s.u.push_back(uvn[0]), s.v.push_back(uvn[1]);
        s.X.push_back((float)pw[0]), s.Y.push_back((float)pw[1]), s.Z.push_back((float)pw[2]);
        s.good.push_back(!out);
    }
    return s;
}

// gravity mode for run(): 0 = P3P, 1 = gravity-aligned 2-point with up_c from the truth tilted by
// g_tilt_deg about a random horizontal axis (IMU attitude error)
static int g_up = 0;
static double g_tilt_deg = 0.0;

// true up (world z) in the camera, rotated by `deg` about an axis orthogonal to it
static void noisy_up(const double *Rcw, double deg, unsigned seed, float *up)
{
    double u[3] = {Rcw[2], Rcw[5], Rcw[8]};
    std::mt19937 rng(seed);
    std::normal_distribution<double> N(0, 1);
    double a[3] = {N(rng), N(rng), N(rng)}, d = a[0] * u[0] + a[1] * u[1] + a[2] * u[2];
    for (int i = 0; i < 3; i++) a[i] -= d * u[i];
    const double na = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    const double th = deg * M_PI / 180;
    for (int i = 0; i < 3; i++) up[i] = (float)(u[i] * std::cos(th) + a[i] / na * std::sin(th));
}

struct Outcome {
    bool accepted, correct;
    double rerr, perr;
    PnpReport rep;
};

static Outcome run(const VioCamera &cam, const Scene &s, const PnpOptions *opt = nullptr)
{
    static unsigned char mem[1 << 20];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    PnpOptions o;
    if (opt)
        o = *opt;
    else
        vio_pnp_default_options(&o, cam.fx);
    float R[9], p[3];
    Outcome out;
    const int n = (int)s.X.size();
    std::vector<unsigned char> inl(n);
    if (g_up) {
        float up[3];
        noisy_up(s.Rcw, g_tilt_deg, (unsigned)(s.X[0] * 1e4f) + 3u, up);
        vio_pnp_ransac_up(n, s.fx.data(), s.fy.data(), s.fz.data(), s.X.data(), s.Y.data(), s.Z.data(), up, &cam,
                          s.u.data(), s.v.data(), R, p, inl.data(), &arena, &o, &out.rep);
    } else {
        vio_pnp_ransac(n, s.fx.data(), s.fy.data(), s.fz.data(), s.X.data(), s.Y.data(), s.Z.data(), &cam,
                       s.u.data(), s.v.data(), R, p, inl.data(), &arena, &o, &out.rep);
    }
    // true camera-to-world
    double Rwc[9], pwc[3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rwc[3 * i + j] = s.Rcw[3 * j + i];
    const double zero[3] = {0, 0, 0};
    world_of(s, zero, pwc);
    out.rerr = rot_err_deg(R, Rwc);
    out.perr = std::sqrt(std::pow(p[0] - pwc[0], 2) + std::pow(p[1] - pwc[1], 2) + std::pow(p[2] - pwc[2], 2));
    out.accepted = out.rep.status == 0 && out.rep.accepted;
    out.correct = out.rerr < 1.0 && out.perr < 0.10;
    return out;
}

static void test_ransac(const VioCamera &cam, const char *name, int n, double out_frac, double dmax, int trials,
                        double min_success)
{
    int acc = 0, good = 0, wrong = 0;
    std::vector<double> iters, hyps, re, pe, sig;
    int reasons[7] = {0};
    for (int tr = 0; tr < trials; tr++) {
        const Scene s = make_scene(cam, n, out_frac, 1.0, 0.8, dmax, 1000 + 17 * tr);
        const Outcome o = run(cam, s);
        acc += o.accepted;
        good += o.accepted && o.correct;
        wrong += o.accepted && !o.correct;
        if (!o.accepted && o.rep.status == 0) reasons[o.rep.reject_reason]++;
        iters.push_back(o.rep.iterations), hyps.push_back(o.rep.hypotheses);
        if (o.accepted) re.push_back(o.rerr), pe.push_back(o.perr * 1e3), sig.push_back(o.rep.sigma_pos * 1e3);
    }
    const double sr = (double)good / trials;
    std::printf("ransac %-6s %s n %3d out %2.0f%% depth<=%2.0fm: accepted %3d/%d correct %3d wrong %d | reject "
                "inl %d ratio %d rival %d refine %d cov %d tilt %d | iters med %.0f max %.0f, hyp med %.0f | rot med "
                "%.3f deg, pos med %.1f p90 %.1f mm, sigma_pos med %.1f mm\n",
                name, g_up ? "up2" : "p3p", n, out_frac * 100, dmax, acc, trials, good, wrong, reasons[1], reasons[2],
                reasons[3], reasons[4], reasons[5], reasons[6], pctl(iters, 0.5), pctl(iters, 1.0), pctl(hyps, 0.5), pctl(re, 0.5),
                pctl(pe, 0.5), pctl(pe, 0.9), pctl(sig, 0.5));
    CHECK(wrong == 0, "%s: %d wrong poses accepted", name, wrong);
    if (!vio_opcount_enabled())  // the opcount build runs 10 trials: success rates too noisy to gate
        CHECK(sr >= min_success, "%s out %.0f%%: success %.2f < %.2f", name, out_frac * 100, sr, min_success);
}

// a wrong map: no match is right (all pixels paired with unrelated points); nothing may be accepted
static void test_wrong_map(const VioCamera &cam, const char *name, int n, int trials)
{
    int acc = 0, maxinl = 0;
    int reasons[7] = {0};
    for (int tr = 0; tr < trials; tr++) {
        const Scene s = make_scene(cam, n, 1.0, 1.0, 0.8, 8.0, 5000 + tr);
        const Outcome o = run(cam, s);
        acc += o.accepted;
        if (!o.accepted && o.rep.status == 0) reasons[o.rep.reject_reason]++;
        maxinl = std::max(maxinl, o.rep.ransac_inliers);
    }
    std::printf("wrong map %-6s %s n %d: accepted %d/%d, max RANSAC support %d | reject inl %d ratio %d rival %d "
                "refine %d cov %d tilt %d\n",
                name, g_up ? "up2" : "p3p", n, acc, trials, maxinl, reasons[1], reasons[2], reasons[3], reasons[4],
                reasons[5], reasons[6]);
    CHECK(acc == 0, "%s: wrong map accepted %d times", name, acc);
}

// repetitive structure: the map holds the scene twice (copy B = copy A shifted by `shift` m along
// world x); each match goes to copy B with probability pb. pb = 0.5 must be rejected (rival),
// small pb must give the true pose (copy A), and nothing wrong may be accepted.
static void test_repetitive(const VioCamera &cam, const char *name, double pb, int trials, int expect_accept)
{
    int acc = 0, good = 0, wrong = 0, rival = 0;
    for (int tr = 0; tr < trials; tr++) {
        Scene s = make_scene(cam, 150, 0.2, 1.0, 0.8, 6.0, 9000 + tr);
        std::mt19937 rng(77 + tr);
        std::uniform_real_distribution<double> U(0, 1);
        for (size_t i = 0; i < s.X.size(); i++)
            if (U(rng) < pb) s.X[i] += 2.0f;
        const Outcome o = run(cam, s);
        acc += o.accepted;
        good += o.accepted && o.correct;
        wrong += o.accepted && !o.correct;
        rival += !o.accepted && o.rep.reject_reason == 3;
    }
    std::printf("repetitive %-6s %s copy B share %.0f%%: accepted %d/%d (correct %d, wrong %d), rejected as ambiguous "
                "%d\n",
                name, g_up ? "up2" : "p3p", pb * 100, acc, trials, good, wrong, rival);
    CHECK(wrong == 0, "%s repetitive %.0f%%: %d wrong poses accepted", name, pb * 100, wrong);
    if (expect_accept) CHECK(good >= trials * 9 / 10, "%s repetitive %.0f%%: only %d correct", name, pb * 100, good);
}

// gravity-aligned 2-point solver alone: exact up, then up tilted by tilt_deg
static void test_p2p(const char *name, double half_deg, double dmin, double dmax, double tilt_deg, int trials,
                     double max_fail_pct, double max_med_deg)
{
    std::mt19937 rng(43);
    std::uniform_real_distribution<double> U(0, 1);
    std::vector<double> er, et;
    int fail = 0, nsol = 0;
    for (int tr = 0; tr < trials; tr++) {
        double Rcw[9], tcw[3];
        rand_rot(rng, Rcw);
        for (double &x : tcw) x = (U(rng) - 0.5) * 4;
        float y[6], x[6], up[3];
        for (int k = 0; k < 2; k++) {
            const double th = half_deg * M_PI / 180 * std::sqrt(U(rng)), ph = 2 * M_PI * U(rng);
            const double b[3] = {std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)};
            const double dpt = dmin + (dmax - dmin) * U(rng);
            const double pc[3] = {b[0] * dpt, b[1] * dpt, b[2] * dpt};
            for (int i = 0; i < 3; i++) {
                y[3 * k + i] = (float)b[i];
                x[3 * k + i] = (float)(Rcw[i] * (pc[0] - tcw[0]) + Rcw[3 + i] * (pc[1] - tcw[1]) +
                                       Rcw[6 + i] * (pc[2] - tcw[2]));
            }
        }
        noisy_up(Rcw, tilt_deg, 100 + tr, up);
        float R[2][9], t[2][3];
        const int ns = vio_p2p_up(up, y, x, R, t);
        nsol += ns;
        double br = 1e9, bt = 1e9;
        const double tn = std::sqrt(tcw[0] * tcw[0] + tcw[1] * tcw[1] + tcw[2] * tcw[2]) + dmax;
        for (int s2 = 0; s2 < ns; s2++) {
            const double e = rot_err_deg(R[s2], Rcw);
            const double dt = std::sqrt(std::pow(t[s2][0] - tcw[0], 2) + std::pow(t[s2][1] - tcw[1], 2) +
                                        std::pow(t[s2][2] - tcw[2], 2)) / tn;
            if (e + dt * 57.3 < br + bt * 57.3) br = e, bt = dt;
        }
        const double lim = tilt_deg > 0 ? 3 * tilt_deg + 0.1 : 0.1;
        if (br > lim) {
            fail++;
        } else {
            er.push_back(br);
            et.push_back(bt);
        }
    }
    const double fp = 100.0 * fail / trials;
    std::printf("p2p-up %-24s tilt %.1f deg: %d trials, solutions/trial %.2f, fail %.2f%%, rot med %.2e p99 %.2e deg, "
                "trans rel med %.2e p99 %.2e\n",
                name, tilt_deg, trials, (double)nsol / trials, fp, pctl(er, 0.5), pctl(er, 0.99), pctl(et, 0.5),
                pctl(et, 0.99));
    if (tilt_deg == 0)  // with a tilt error a minimal sample amplifies it (close points): reported only
        CHECK(fp <= max_fail_pct, "p2p %s: fail rate %.2f%%", name, fp);
    CHECK(pctl(er, 0.5) < max_med_deg, "p2p %s: median rotation error %.2e", name, pctl(er, 0.5));
}

// IMU attitude badly wrong: nothing wrong may be accepted (the tilt gate or the refine catches it)
static void test_bad_tilt(const VioCamera &cam, double tilt, int trials)
{
    g_up = 1;
    g_tilt_deg = tilt;
    int acc = 0, good = 0, wrong = 0, tiltrej = 0;
    for (int tr = 0; tr < trials; tr++) {
        const Scene s = make_scene(cam, 150, 0.3, 1.0, 0.8, 8.0, 7000 + tr);
        const Outcome o = run(cam, s);
        acc += o.accepted;
        good += o.accepted && o.correct;
        wrong += o.accepted && !o.correct;
        if (o.accepted && !o.correct)
            std::printf("  wrong: rot %.2f deg pos %.1f mm, inliers %d (ransac %d), tilt err %.2f\n", o.rerr,
                        o.perr * 1e3, o.rep.inliers, o.rep.ransac_inliers, o.rep.tilt_err_deg);
        tiltrej += !o.accepted && o.rep.reject_reason == 6;
    }
    std::printf("up2 with tilt error %.1f deg, out 30%%: accepted %d/%d (correct %d, wrong %d), rejected by tilt %d\n",
                tilt, acc, trials, good, wrong, tiltrej);
    CHECK(wrong == 0, "tilt %.1f: %d wrong poses accepted", tilt, wrong);
    g_up = 0;
    g_tilt_deg = 0;
}

static void test_ops(const VioCamera &cam, const char *name)
{
    if (!vio_opcount_enabled()) return;
    const Scene s = make_scene(cam, 150, 0.5, 1.0, 0.8, 8.0, 31337);
    vio_opcount_reset();
    const Outcome o = run(cam, s);
    const VioOpCount a = vio_opcount_table()[VIO_PHASE_RELOC_PNP], b = vio_opcount_table()[VIO_PHASE_POSE_ONLY];
    std::printf("ops %-6s n 150 out 50%%: iterations %d, hypotheses %d | ransac mul %llu add %llu div %llu sqrt %llu "
                "other %llu | refine mul %llu div %llu sqrt %llu\n",
                name, o.rep.iterations, o.rep.hypotheses, (unsigned long long)a.mul, (unsigned long long)a.add,
                (unsigned long long)a.div, (unsigned long long)a.sqrt, (unsigned long long)a.other,
                (unsigned long long)b.mul, (unsigned long long)b.div, (unsigned long long)b.sqrt);
    if (g_up) return;
    // one P3P call
    vio_opcount_reset();
    const float y[9] = {0.1f, 0.05f, 0.9937f, -0.2f, 0.1f, 0.9747f, 0.05f, -0.3f, 0.9526f};
    const float x[9] = {0.3f, 0.2f, 3.0f, -0.7f, 0.4f, 4.0f, 0.1f, -1.0f, 2.5f};
    float R[4][9], t[4][3];
    vio_p3p(y, x, R, t);
    const VioOpCount c = vio_opcount_table()[VIO_PHASE_RELOC_PNP];
    std::printf("ops p3p single call: mul %llu add %llu div %llu sqrt %llu other %llu\n", (unsigned long long)c.mul,
                (unsigned long long)c.add, (unsigned long long)c.div, (unsigned long long)c.sqrt,
                (unsigned long long)c.other);
}

int main()
{
    const bool oc = vio_opcount_enabled();
    const int T = oc ? 2000 : 20000;
    test_p3p("normal (60 deg, 1-10 m)", 30, 1, 10, T, 0.5, 1e-3);
    test_p3p("fisheye (170 deg, 0.5-6 m)", 85, 0.5, 6, T, 0.5, 1e-3);
    test_p3p("narrow (10 deg, 5-20 m)", 5, 5, 20, T, 3.0, 1e-2);
    const int R = oc ? 10 : 50;
    for (double of : {0.0, 0.3, 0.5, 0.7}) test_ransac(kEuroc, "euroc", 150, of, 8.0, R, 0.95);
    test_ransac(kEuroc, "euroc", 150, 0.8, 8.0, R, 0.5);
    for (double of : {0.0, 0.5, 0.7}) test_ransac(kT265, "t265", 150, of, 8.0, R, 0.95);
    test_ransac(kEuroc, "euroc", 60, 0.5, 8.0, R, 0.90);
    test_ransac(kEuroc, "euroc", 40, 0.5, 8.0, R, 0.0);  // 20 inliers = min_inliers: reported, no wrong pose allowed
    test_ransac(kEuroc, "euroc", 150, 0.5, 20.0, R, 0.50);
    test_wrong_map(kEuroc, "euroc", 150, oc ? 20 : 200);
    test_wrong_map(kT265, "t265", 150, oc ? 20 : 200);
    test_wrong_map(kEuroc, "euroc", 40, oc ? 20 : 200);
    test_repetitive(kEuroc, "euroc", 0.5, R, 0);
    test_repetitive(kEuroc, "euroc", 0.35, R, 0);
    test_repetitive(kEuroc, "euroc", 0.1, R, 1);
    test_ops(kEuroc, "euroc");

    // gravity-aligned 2-point (IMU roll/pitch known)
    test_p2p("normal (60 deg, 1-10 m)", 30, 1, 10, 0.0, T, 0.5, 1e-3);
    test_p2p("fisheye (170 deg, 0.5-6 m)", 85, 0.5, 6, 0.0, T, 0.5, 1e-3);
    test_p2p("narrow (10 deg, 5-20 m)", 5, 5, 20, 0.0, T, 1.0, 1e-2);
    test_p2p("normal (60 deg, 1-10 m)", 30, 1, 10, 0.5, T, 1.0, 1.0);
    g_up = 1;
    g_tilt_deg = 0.3;  // typical IMU attitude error
    for (double of : {0.0, 0.5, 0.7, 0.8}) test_ransac(kEuroc, "euroc", 150, of, 8.0, R, of < 0.75 ? 0.95 : 0.9);
    test_ransac(kEuroc, "euroc", 150, 0.9, 8.0, R, 0.0);
    for (double of : {0.5, 0.8}) test_ransac(kT265, "t265", 150, of, 8.0, R, 0.9);
    test_ransac(kEuroc, "euroc", 60, 0.5, 8.0, R, 0.90);
    test_wrong_map(kEuroc, "euroc", 150, oc ? 20 : 200);
    test_wrong_map(kT265, "t265", 150, oc ? 20 : 200);
    test_repetitive(kEuroc, "euroc", 0.5, R, 0);
    test_repetitive(kEuroc, "euroc", 0.1, R, 1);
    if (oc) {
        const Scene s = make_scene(kEuroc, 150, 0.5, 1.0, 0.8, 8.0, 31337);
        vio_opcount_reset();
        const Outcome o = run(kEuroc, s);
        const VioOpCount a = vio_opcount_table()[VIO_PHASE_RELOC_PNP];
        std::printf("ops euroc up2 n 150 out 50%%: iterations %d, hypotheses %d | ransac mul %llu add %llu div %llu "
                    "sqrt %llu\n",
                    o.rep.iterations, o.rep.hypotheses, (unsigned long long)a.mul, (unsigned long long)a.add,
                    (unsigned long long)a.div, (unsigned long long)a.sqrt);
        vio_opcount_reset();
        const float up[3] = {0, -1, 0}, y[6] = {0.1f, 0.05f, 0.9937f, -0.2f, 0.1f, 0.9747f};
        const float x[6] = {0.3f, 0.2f, 3.0f, -0.7f, 0.4f, 4.0f};
        float Rr[2][9], tt[2][3];
        vio_p2p_up(up, y, x, Rr, tt);
        const VioOpCount c = vio_opcount_table()[VIO_PHASE_RELOC_PNP];
        std::printf("ops p2p-up single call: mul %llu add %llu div %llu sqrt %llu\n", (unsigned long long)c.mul,
                    (unsigned long long)c.add, (unsigned long long)c.div, (unsigned long long)c.sqrt);
    }
    g_up = 0;
    test_bad_tilt(kEuroc, 1.0, R);
    test_bad_tilt(kEuroc, 5.0, R);
    test_bad_tilt(kEuroc, 15.0, R);
    std::printf(g_fail ? "%d FAILURES\n" : "all passed\n", g_fail);
    return g_fail ? 1 : 0;
}
