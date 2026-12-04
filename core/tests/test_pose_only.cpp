// Pose-only Gauss-Newton (dev_plan E4) on synthetic frames.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "vio/arena.h"
#include "vio/camera.h"
#include "vio/opcount.h"
#include "vio/pose_only.h"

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
static const VioCamera kUzh = {VIO_CAM_KB4, 640, 480, 278.667230661f, 278.489914097f, 319.752212006f, 241.968589104f,
                               {-0.0137218082475f, 0.0207274256694f, -0.0127864767027f, 0.00252422673207f}};
// EuRoC cam0 extrinsics (T_BS)
static const float kRbc[9] = {0.0148655429818f, -0.999880929698f, 0.00414029679422f, 0.999557249008f, 0.0149672133247f,
                              0.025715529948f, -0.0257744366974f, 0.00375618835797f, 0.999660727178f};
static const float kPbc[3] = {-0.0216401454975f, -0.064676986768f, 0.00981073058949f};

static void rot_of(const double *axis, double ang, double *R)
{
    const double n = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    const double x = axis[0] / n, y = axis[1] / n, z = axis[2] / n, c = std::cos(ang), s = std::sin(ang), C = 1 - c;
    const double M[9] = {c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C,
                         y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C};
    std::memcpy(R, M, sizeof(M));
}

static void mul(const double *A, const double *B, double *C)
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
}

static double rot_err_deg(const float *R, const double *Rt)
{
    double tr = 0;
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++) tr += (double)R[3 * k + i] * Rt[3 * k + i];
    return std::acos(std::fmin(1.0, std::fmax(-1.0, (tr - 1) / 2))) * 180 / M_PI;
}

struct Frame {
    double R[9], p[3];  // true R_wb, p_wb
    std::vector<float> X, Y, Z, u, v;
    std::vector<int> outlier;
};

static Frame make_frame(const VioCamera &cam, int n, double out_frac, unsigned seed)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(0, 1);
    std::normal_distribution<double> N(0, 1);
    Frame f;
    const double ax[3] = {0.3, -0.5, 0.8};
    rot_of(ax, 0.7, f.R);
    f.p[0] = 1.0, f.p[1] = -2.0, f.p[2] = 0.5;
    double Rbc[9], Rwc[9];
    for (int i = 0; i < 9; i++) Rbc[i] = kRbc[i];
    mul(f.R, Rbc, Rwc);
    double pwc[3];
    for (int i = 0; i < 3; i++) pwc[i] = f.p[i] + f.R[3 * i] * kPbc[0] + f.R[3 * i + 1] * kPbc[1] + f.R[3 * i + 2] * kPbc[2];
    while ((int)f.X.size() < n) {
        // pixel, depth -> camera point -> world
        const float uv[2] = {(float)(20 + U(rng) * (cam.width - 40)), (float)(20 + U(rng) * (cam.height - 40))};
        float b[3];
        if (!vio_cam_unproject(&cam, uv, b)) continue;
        const double dist = 1.0 + 5.0 * U(rng);
        double pc[3] = {b[0] * dist, b[1] * dist, b[2] * dist}, pw[3];
        for (int i = 0; i < 3; i++) pw[i] = pwc[i] + Rwc[3 * i] * pc[0] + Rwc[3 * i + 1] * pc[1] + Rwc[3 * i + 2] * pc[2];
        const bool out = U(rng) < out_frac;
        double du = N(rng), dv = N(rng);
        if (out) {
            const double a = U(rng) * 2 * M_PI, r = 10 + 40 * U(rng);
            du = r * std::cos(a), dv = r * std::sin(a);
        }
        f.X.push_back((float)pw[0]), f.Y.push_back((float)pw[1]), f.Z.push_back((float)pw[2]);
        f.u.push_back((float)(uv[0] + du)), f.v.push_back((float)(uv[1] + dv));
        f.outlier.push_back(out);
    }
    return f;
}

static void perturbed(const Frame &f, double ang_deg, double dpos, float *R, float *p)
{
    const double ax[3] = {-0.2, 0.9, 0.4};
    double D[9], Rn[9];
    rot_of(ax, ang_deg * M_PI / 180, D);
    mul(f.R, D, Rn);
    for (int i = 0; i < 9; i++) R[i] = (float)Rn[i];
    p[0] = (float)(f.p[0] + dpos), p[1] = (float)(f.p[1] - 0.5 * dpos), p[2] = (float)(f.p[2] + 0.7 * dpos);
}

static void test_basic(const VioCamera &cam, const char *name)
{
    static unsigned char mem[1 << 20];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    const Frame f = make_frame(cam, 150, 0.1, 7);
    float R[9], p[3];
    perturbed(f, 2.0, 0.10, R, p);
    PoOptions o;
    vio_po_default_options(&o);
    PoReport rep;
    std::vector<unsigned char> inl(f.X.size());
    vio_opcount_reset();
    const int st = vio_pose_only(&cam, kRbc, kPbc, (int)f.X.size(), f.X.data(), f.Y.data(), f.Z.data(), f.u.data(),
                                 f.v.data(), nullptr, R, p, inl.data(), &arena, &o, &rep);
    const VioOpCount oc = vio_opcount_table()[VIO_PHASE_POSE_ONLY];
    int caught = 0, nout = 0, false_out = 0;
    for (size_t i = 0; i < f.X.size(); i++) {
        nout += f.outlier[i];
        caught += f.outlier[i] && !inl[i];
        false_out += !f.outlier[i] && !inl[i];
    }
    const double perr = std::sqrt(std::pow(p[0] - f.p[0], 2) + std::pow(p[1] - f.p[1], 2) + std::pow(p[2] - f.p[2], 2));
    const double rerr = rot_err_deg(R, f.R);
    std::printf("%s: 150 points, 10%% outliers, start 2 deg / 10 cm: status %d, iterations %d, rms %.2f -> %.2f px, "
                "rot %.3f deg, pos %.1f mm, outliers caught %d/%d, false %d, sigma_pos %.1f mm",
                name, st, rep.iterations, rep.initial_rms, rep.final_rms, rerr, perr * 1e3, caught, nout, false_out,
                1e3 * std::sqrt(rep.cov[21]));
    if (vio_opcount_enabled())
        std::printf(", ops mul %llu add %llu div %llu sqrt %llu other %llu", (unsigned long long)oc.mul,
                    (unsigned long long)oc.add, (unsigned long long)oc.div, (unsigned long long)oc.sqrt,
                    (unsigned long long)oc.other);
    std::printf("\n");
    CHECK(st == 0 && rerr < 0.1 && perr < 0.01, "%s: pose not recovered", name);
    CHECK(caught >= nout * 9 / 10 && false_out <= 5, "%s: outlier marking", name);
    CHECK(arena.used == 0, "arena not released");
}

static void test_prior()
{
    static unsigned char mem[1 << 16];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    const Frame f = make_frame(kEuroc, 3, 0.0, 11);
    PoOptions o;
    vio_po_default_options(&o);
    PoPrior pr;
    pr.use = 1;
    float R0[9], p0[3];
    perturbed(f, 0.5, 0.02, R0, p0);  // prediction 0.5 deg / 2 cm off
    std::memcpy(pr.R, R0, sizeof(R0));
    std::memcpy(pr.p, p0, sizeof(p0));
    std::memset(pr.H, 0, sizeof(pr.H));
    for (int i = 0; i < 3; i++) pr.H[7 * i] = 1.0f / (0.01f * 0.01f);         // 0.57 deg
    for (int i = 3; i < 6; i++) pr.H[7 * i] = 1.0f / (0.03f * 0.03f);         // 3 cm
    PoReport rep;
    // no points: the prior itself
    float R[9], p[3];
    std::memcpy(R, R0, sizeof(R)), std::memcpy(p, p0, sizeof(p));
    int st = vio_pose_only(&kEuroc, kRbc, kPbc, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &pr, R, p, nullptr, &arena, &o,
                           &rep);
    double d = 0;
    for (int i = 0; i < 3; i++) d += std::fabs(p[i] - p0[i]);
    CHECK(st == 0 && d < 1e-6, "no points + prior: status %d, moved %.2e", st, d);
    st = vio_pose_only(&kEuroc, kRbc, kPbc, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, R, p, nullptr, &arena,
                       &o, &rep);
    CHECK(st == -3, "no points, no prior must be singular (got %d)", st);
    // 3 points + prior: well defined, closer to the truth than the prediction
    std::memcpy(R, R0, sizeof(R)), std::memcpy(p, p0, sizeof(p));
    st = vio_pose_only(&kEuroc, kRbc, kPbc, 3, f.X.data(), f.Y.data(), f.Z.data(), f.u.data(), f.v.data(), &pr, R, p,
                       nullptr, &arena, &o, &rep);
    const double e0 = rot_err_deg(R0, f.R), e1 = rot_err_deg(R, f.R);
    std::printf("prior: 0 points -> prior kept; 3 points + prior: status %d, rot err %.3f -> %.3f deg, rms %.2f px\n", st,
                e0, e1, rep.final_rms);
    CHECK(st == 0 && e1 < e0, "3 points + prior did not improve the prediction");
}

static void test_convergence_sweep()
{
    // larger initial errors, no prior, no outliers: basin of the 5 + 5 iterations
    static unsigned char mem[1 << 20];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    PoOptions o;
    vio_po_default_options(&o);
    o.max_iter = 10;
    const double angs[4] = {2, 5, 10, 20};
    for (double a : angs) {
        int ok = 0;
        for (unsigned s = 0; s < 20; s++) {
            const Frame f = make_frame(kEuroc, 100, 0.0, 100 + s);
            float R[9], p[3];
            perturbed(f, a, 0.02 * a, R, p);
            PoReport rep;
            const int st = vio_pose_only(&kEuroc, kRbc, kPbc, 100, f.X.data(), f.Y.data(), f.Z.data(), f.u.data(),
                                         f.v.data(), nullptr, R, p, nullptr, &arena, &o, &rep);
            ok += st == 0 && rot_err_deg(R, f.R) < 0.1;
        }
        std::printf("convergence: start %.0f deg / %.0f cm, 10 iterations: %d/20\n", a, 2 * a, ok);
        if (a <= 5) CHECK(ok == 20, "should always converge from %.0f deg", a);
    }
}

int main()
{
    test_basic(kEuroc, "radtan (EuRoC)");
    test_basic(kUzh, "kb4 (UZH-FPV)");
    test_prior();
    test_convergence_sweep();
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all pose-only tests passed\n");
    return 0;
}
