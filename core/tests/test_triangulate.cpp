// Multi-view triangulation and inverse-depth seeds (dev_plan E4) on synthetic rays.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>

#include "vio/opcount.h"
#include "vio/triangulate.h"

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

static const float kFocal = 458.0f;  // EuRoC-like, for pixel <-> angle

static void rot_y(double a, float *R)
{
    const float c = (float)std::cos(a), s = (float)std::sin(a);
    const float M[9] = {c, 0, s, 0, 1, 0, -s, 0, c};
    std::memcpy(R, M, sizeof(M));
}

// bearing of world point X seen from camera (R_wc, p_wc), with angular noise sigma (rad)
static void bearing(const float *R, const float *p, const double *X, double sigma, std::mt19937 &rng, float *f)
{
    std::normal_distribution<double> N(0, 1);
    double d[3] = {X[0] - p[0], X[1] - p[1], X[2] - p[2]}, q[3];
    for (int k = 0; k < 3; k++) q[k] = R[k] * d[0] + R[3 + k] * d[1] + R[6 + k] * d[2];  // R^T d
    const double n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    for (int k = 0; k < 3; k++) q[k] = q[k] / n + sigma * N(rng);
    const double m = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
    for (int k = 0; k < 3; k++) f[k] = (float)(q[k] / m);
}

static void test_multiview()
{
    std::mt19937 rng(3);
    const double px = 1.0 / kFocal;
    // far from the origin, to exercise the relative-to-first-centre arithmetic
    const double off[3] = {120.0, -80.0, 15.0};
    struct Case {
        int n;
        double baseline, depth;
    } cases[] = {{2, 0.10, 2.0}, {5, 0.10, 2.0}, {10, 0.10, 2.0}, {5, 0.05, 5.0}, {5, 0.30, 5.0}};
    for (const Case &cs : cases) {
        double sum2 = 0, rms_px = 0, par = 0;
        int ok = 0;
        const int trials = 200;
        for (int t = 0; t < trials; t++) {
            float R[VIO_TRI_MAX_VIEWS][9], p[VIO_TRI_MAX_VIEWS][3], f[VIO_TRI_MAX_VIEWS][3];
            const double X[3] = {off[0] + 0.3, off[1] - 0.2, off[2] + cs.depth};
            for (int i = 0; i < cs.n; i++) {
                rot_y(0.02 * i, R[i]);
                const double s = cs.n > 1 ? (double)i / (cs.n - 1) : 0;
                p[i][0] = (float)(off[0] + cs.baseline * s), p[i][1] = (float)(off[1] + 0.02 * std::sin(3.0 * s)),
                p[i][2] = (float)off[2];
                bearing(R[i], p[i], X, px, rng, f[i]);
            }
            float Xe[3];
            TriReport rep;
            const int st = vio_triangulate(cs.n, R, p, f, 2, Xe, &rep);
            if (st != 0) continue;
            ok++;
            const double e = std::sqrt(std::pow(Xe[0] - X[0], 2) + std::pow(Xe[1] - X[1], 2) + std::pow(Xe[2] - X[2], 2));
            sum2 += e * e;
            rms_px += rep.rms_angle * kFocal;
            par += rep.parallax_deg;
        }
        const double rmse = std::sqrt(sum2 / ok);
        // first-order depth error for 1 px over the baseline: z^2 / (b f)
        const double expect = cs.depth * cs.depth / (cs.baseline * kFocal);
        std::printf("triangulate: %2d views, baseline %.2f m, depth %.0f m: ok %d/%d, parallax %.2f deg, rmse %.1f mm "
                    "(z^2/(b f) %.1f mm), rms residual %.2f px\n",
                    cs.n, cs.baseline, cs.depth, ok, trials, par / ok, rmse * 1e3, expect * 1e3, rms_px / ok);
        CHECK(ok == trials, "triangulation failures");
        CHECK(rmse < 2.0 * expect, "rmse too large");
    }
}

static void test_degenerate()
{
    float R[2][9], p[2][3] = {{0, 0, 0}, {0, 0, 0}}, f[2][3] = {{0, 0, 1}, {0, 0, 1}}, X[3];
    rot_y(0, R[0]), rot_y(0, R[1]);
    TriReport rep;
    int st = vio_triangulate(2, R, p, f, 2, X, &rep);
    CHECK(st == -2, "zero baseline must be degenerate (got %d)", st);
    // point behind the second camera: rays diverge
    p[1][0] = 1.0f;
    f[0][0] = 0.1f, f[0][2] = 0.995f;
    f[1][0] = 0.2f, f[1][2] = 0.98f;
    st = vio_triangulate(2, R, p, f, 2, X, &rep);
    CHECK(st == -3, "diverging rays must fail cheirality (got %d)", st);
    std::printf("degenerate: zero baseline -> %d, diverging rays -> %d\n", -2, st);
}

static void test_two_view_depth()
{
    // reference at origin looking +z; current translated by t, rotated by 3 deg
    const float t[3] = {0.2f, 0.01f, -0.02f};
    float R[9];
    rot_y(3.0 * M_PI / 180, R);
    const double X[3] = {0.4, -0.3, 3.0};
    std::mt19937 rng(1);
    const float Rid[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, pz[3] = {0, 0, 0};
    float fr[3], fc[3], z;
    bearing(Rid, pz, X, 0, rng, fr);
    bearing(R, t, X, 0, rng, fc);
    const int ok = vio_depth_from_two(fr, R, t, fc, &z);
    const double zt = std::sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    const float ti = vio_depth_tau_inv(fr, t, z, 2.0f * std::atan(0.5f / kFocal));
    std::printf("two-view depth: %.5f (true %.5f), tau_inv %.4f (1/m)\n", z, zt, ti);
    CHECK(ok && std::fabs(z - zt) < 1e-4, "two-view depth");
    CHECK(ti > 0 && ti < 0.05, "tau_inv out of range");
}

static void test_seed()
{
    // depth 4 m, camera moving sideways; 1 px noise; 25% of the measurements uniform outliers
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> U(0, 1);
    const double X[3] = {0.5, 0.2, 4.0};
    const double zt = std::sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    const float Rid[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, pz[3] = {0, 0, 0};
    const float pxa = 2.0f * std::atan(0.5f / kFocal);
    const float ratios[3] = {200.0f, 500.0f, 1000.0f};
    for (int trial = 0; trial < 6; trial++) {
        const double out_frac = (trial & 1) ? 0.25 : 0.0;
        const float ratio = ratios[trial / 2];
        int conv = 0, drop = 0, it_sum = 0, good = 0, z3 = 0;
        double e2 = 0;
        for (int s = 0; s < 100; s++) {
            VioDepthSeed seed;
            vio_depth_seed_init(&seed, 2.0f, 0.3f);
            float fr[3];
            bearing(Rid, pz, X, 1.0 / kFocal, rng, fr);
            int st = 0, k = 1;
            for (; k <= 80 && st == 0; k++) {
                const float t[3] = {0.02f * k, 0.003f * k, 0.0f};
                float fc[3], z;
                bearing(Rid, t, X, 1.0 / kFocal, rng, fc);
                if (!vio_depth_from_two(fr, Rid, t, fc, &z)) continue;
                float x = 1.0f / z;
                if (U(rng) < out_frac) x = (float)(U(rng) * seed.range);
                const float tau = vio_depth_tau_inv(fr, t, z, pxa);
                vio_depth_seed_update(&seed, x, tau);
                st = vio_depth_seed_status(&seed, ratio, 0.5f, 0.1f);
            }
            if (st == 1) {
                conv++;
                it_sum += k - 1;
                const double rel = std::fabs(1.0 / seed.mu - zt) / zt;
                e2 += rel * rel;
                good += rel < 0.05;
                z3 += std::fabs(seed.mu - 1.0 / zt) < 3.0 * std::sqrt(seed.sigma2);
            }
            drop += st == -1;
        }
        std::printf("depth seed: conv_ratio %4.0f, %2.0f%% outliers: converged %3d/100 after %4.1f updates, depth rms %.1f%%, "
                    "within 5%% %d, within 3 sigma %d, dropped %d\n",
                    ratio, out_frac * 100, conv, conv ? (double)it_sum / conv : 0.0, conv ? 100 * std::sqrt(e2 / conv) : 0.0,
                    good, z3, drop);
        // the reference ray's noise is common to every update, so the filter is overconfident (3-sigma
        // coverage falls as the ratio rises) and the depth error floors near z^2 / (b f) of the last baseline
        if (ratio >= 1000.0f) CHECK(conv >= 90 && std::sqrt(e2 / conv) < 0.06, "seed convergence at ratio 1000");
    }
    // pure outliers: must not converge to a confident point
    VioDepthSeed seed;
    vio_depth_seed_init(&seed, 2.0f, 0.3f);
    int st = 0;
    for (int k = 0; k < 60 && st != -1; k++) {
        vio_depth_seed_update(&seed, (float)(U(rng) * seed.range), 0.02f);
        st = vio_depth_seed_status(&seed, 200.0f, 0.5f, 0.1f);
        CHECK(st != 1, "seed converged on pure outliers");
    }
    std::printf("depth seed: pure outliers -> status %d, inlier prob %.2f\n", st, seed.a / (seed.a + seed.b));
}

int main()
{
    test_multiview();
    test_degenerate();
    test_two_view_depth();
    test_seed();
    if (vio_opcount_enabled()) {
        const VioOpCount o = vio_opcount_table()[VIO_PHASE_DEPTH_FILTER];
        std::printf("opcount (whole test, depth-filter phase): mul %llu add %llu div %llu sqrt %llu other %llu\n",
                    (unsigned long long)o.mul, (unsigned long long)o.add, (unsigned long long)o.div,
                    (unsigned long long)o.sqrt, (unsigned long long)o.other);
    }
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all triangulation tests passed\n");
    return 0;
}
