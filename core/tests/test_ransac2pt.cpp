// Gyro-compensated 2-point RANSAC (dev_plan E4) on synthetic tracks.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "vio/opcount.h"
#include "vio/ransac2pt.h"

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

static const double kF = 458.0;

static void rot_of(const double *ax, double ang, double *R)
{
    const double n = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
    const double x = ax[0] / n, y = ax[1] / n, z = ax[2] / n, c = std::cos(ang), s = std::sin(ang), C = 1 - c;
    const double M[9] = {c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C,
                         y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C};
    std::memcpy(R, M, sizeof(M));
}

static void unit(double *v)
{
    const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    v[0] /= n, v[1] /= n, v[2] /= n;
}

struct Result {
    int recall, kept_out, nin, nout, rot, oracle_kept;
    double t_err_deg;
};

// previous camera at the origin; current = R_21 X + t21. gyro_err_deg perturbs the R given to RANSAC.
static Result run(const double *t21, double rot_deg, double gyro_err_deg, double out_frac, int n, unsigned seed,
                  int *iters = nullptr)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> N(0, 1);
    const double ax[3] = {0.2, 1.0, -0.3}, eax[3] = {1.0, -0.4, 0.6};
    double R[9], E[9], Rg[9];
    rot_of(ax, rot_deg * M_PI / 180, R);
    rot_of(eax, gyro_err_deg * M_PI / 180, E);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rg[3 * i + j] = E[3 * i] * R[j] + E[3 * i + 1] * R[3 + j] + E[3 * i + 2] * R[6 + j];
    std::vector<float> f1(3 * n), f2(3 * n);
    std::vector<int> out(n);
    int oracle_n = 0;
    for (int i = 0; i < n; i++) {
        // pixel in a 752x480 image, depth 1..8 m
        const double x = (U(rng) * 752 - 376) / kF, y = (U(rng) * 480 - 240) / kF, d = 1 + 7 * U(rng);
        double X[3] = {x * d, y * d, d}, a[3] = {x, y, 1}, b[3];
        for (int k = 0; k < 3; k++) b[k] = R[3 * k] * X[0] + R[3 * k + 1] * X[1] + R[3 * k + 2] * X[2] + t21[k];
        out[i] = U(rng) < out_frac;
        double bt[3] = {b[0], b[1], b[2]};
        if (out[i]) {  // a wrong match 5..40 px away
            const double ang = 2 * M_PI * U(rng), r = (5 + 35 * U(rng)) / kF;
            b[0] = b[0] / b[2] + r * std::cos(ang), b[1] = b[1] / b[2] + r * std::sin(ang), b[2] = 1;
        }
        for (int k = 0; k < 2; k++) a[k] += N(rng) * 0.7 / kF;  // ~1 px combined over two views
        b[0] += N(rng) * 0.7 / kF * b[2], b[1] += N(rng) * 0.7 / kF * b[2];
        unit(a), unit(b);
        if (out[i]) {
            // oracle: would the true (R, t) accept this wrong match? (unavoidable leak)
            double g[3], c[3], tt[3] = {t21[0], t21[1], t21[2]};
            for (int k = 0; k < 3; k++) g[k] = R[3 * k] * a[0] + R[3 * k + 1] * a[1] + R[3 * k + 2] * a[2];
            const double tn = std::sqrt(tt[0] * tt[0] + tt[1] * tt[1] + tt[2] * tt[2]);
            bool acc;
            if (tn > 1e-3) {
                c[0] = tt[1] * g[2] - tt[2] * g[1], c[1] = tt[2] * g[0] - tt[0] * g[2], c[2] = tt[0] * g[1] - tt[1] * g[0];
                const double cn = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
                acc = std::fabs(b[0] * c[0] + b[1] * c[1] + b[2] * c[2]) / cn <= 2.0 / kF;
            } else {
                c[0] = g[1] * b[2] - g[2] * b[1], c[1] = g[2] * b[0] - g[0] * b[2], c[2] = g[0] * b[1] - g[1] * b[0];
                acc = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) <= 3.0 / kF;
            }
            oracle_n += acc;
        }
        (void)bt;
        for (int k = 0; k < 3; k++) f1[3 * i + k] = (float)a[k], f2[3 * i + k] = (float)b[k];
    }
    float Rf[9];
    for (int i = 0; i < 9; i++) Rf[i] = (float)Rg[i];
    R2Options o;
    vio_r2_default_options(&o, (float)kF);
    std::vector<unsigned char> inl(n);
    float t[3];
    R2Report rep;
    vio_ransac_2pt(n, (const float(*)[3])f1.data(), (const float(*)[3])f2.data(), Rf, inl.data(), t, &o, &rep);
    Result r = {};
    for (int i = 0; i < n; i++) {
        r.nin += !out[i], r.nout += out[i];
        r.recall += !out[i] && inl[i];
        r.kept_out += out[i] && inl[i];
    }
    r.rot = rep.rotation_only;
    r.oracle_kept = oracle_n;
    double tt[3] = {t21[0], t21[1], t21[2]};
    const double tn = std::sqrt(tt[0] * tt[0] + tt[1] * tt[1] + tt[2] * tt[2]);
    if (!rep.rotation_only && tn > 0) {
        const double c = std::fabs(tt[0] * t[0] + tt[1] * t[1] + tt[2] * t[2]) / tn;
        r.t_err_deg = std::acos(std::fmin(1.0, c)) * 180 / M_PI;
    }
    if (iters) *iters = rep.iterations;
    return r;
}

static void scenario(const char *name, const double *t21, double rot_deg, double gyro_err, double out_frac, bool expect_rot)
{
    int rec = 0, nin = 0, kept = 0, nout = 0, rot = 0, its = 0, orc = 0;
    double terr = 0, tmax = 0;
    const int trials = 50;
    for (int s = 0; s < trials; s++) {
        int it;
        const Result r = run(t21, rot_deg, gyro_err, out_frac, 150, 1000 + s, &it);
        rec += r.recall, nin += r.nin, kept += r.kept_out, nout += r.nout, rot += r.rot, its += it, orc += r.oracle_kept;
        terr += r.t_err_deg, tmax = std::fmax(tmax, r.t_err_deg);
    }
    const double recall = (double)rec / nin, leak = nout ? (double)kept / nout : 0, oleak = nout ? (double)orc / nout : 0;
    std::printf("%-34s inlier recall %5.1f%%, outliers kept %4.1f%% (true R,t: %4.1f%%), rotation-only %2d/%d, t dir err mean %.1f max %.1f "
                "deg, samples %.1f\n",
                name, 100 * recall, 100 * leak, 100 * oleak, rot, trials, expect_rot ? 0.0 : terr / trials, expect_rot ? 0.0 : tmax,
                (double)its / trials);
    CHECK(recall > 0.95, "%s: recall", name);
    CHECK(leak < oleak + 0.03, "%s: outlier leak above the epipolar limit", name);
    // missing it falls back to the general epipolar case (more leak, same recall), not a failure
    if (expect_rot) CHECK(rot >= trials * 9 / 10, "%s: should mostly choose rotation-only", name);
}

int main()
{
    const double side[3] = {0.05, 0.0, 0.005}, fwd[3] = {0.0, 0.01, 0.05}, tiny[3] = {0.0005, 0.0, 0.0},
                 zero[3] = {0, 0, 0};
    scenario("sideways 5 cm, 3 deg, 20% out", side, 3, 0.0, 0.2, false);
    scenario("forward 5 cm, 3 deg, 20% out", fwd, 3, 0.0, 0.2, false);
    scenario("sideways 5 cm, gyro err 0.1 deg", side, 3, 0.1, 0.2, false);
    scenario("sideways 5 cm, 40% out", side, 3, 0.0, 0.4, false);
    scenario("pure rotation 5 deg, 20% out", zero, 5, 0.0, 0.2, true);
    scenario("0.5 mm baseline, 5 deg, 20% out", tiny, 5, 0.0, 0.2, true);
    if (vio_opcount_enabled()) {
        vio_opcount_reset();
        run(side, 3, 0.0, 0.2, 150, 7);
        const VioOpCount o = vio_opcount_table()[VIO_PHASE_FRONTEND_TRACK];
        std::printf("opcount, one call with 150 tracks: mul %llu add %llu div %llu sqrt %llu other %llu\n",
                    (unsigned long long)o.mul, (unsigned long long)o.add, (unsigned long long)o.div,
                    (unsigned long long)o.sqrt, (unsigned long long)o.other);
    }
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all 2-point RANSAC tests passed\n");
    return 0;
}
