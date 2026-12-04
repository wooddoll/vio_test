// Sparse image alignment (dev_plan E5) on synthetic images: a textured tilted plane rendered
// from two poses through the real camera models, the second with a brightness change.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "vio/arena.h"
#include "vio/camera.h"
#include "vio/sparse_align.h"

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

// plane z = 2 + 0.3 x (reference camera frame = world), texture on (x, y)
static double texture(double x, double y)
{
    return 128 + 35 * std::sin(3.1 * x + 1.0) * std::cos(2.3 * y) + 25 * std::sin(7.3 * x - 4.1 * y) +
           18 * std::sin(17.0 * x + 11.0 * y) + 12 * std::cos(29.0 * x - 23.0 * y + 0.5);
}

static void rot_of(const double *axis, double ang, double *R)
{
    const double c = std::cos(ang), s = std::sin(ang), C = 1 - c, x = axis[0], y = axis[1], z = axis[2];
    const double M[9] = {c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C,
                         y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C};
    std::memcpy(R, M, sizeof(M));
}

// render the plane for camera pose (R_wc, t_wc), 2x2 supersampled, I = gain T + bias
static std::vector<uint8_t> render(const VioCamera &cam, const double *Rwc, const double *twc, double gain, double bias)
{
    std::vector<uint8_t> img(cam.width * cam.height, 0);
    for (int y = 0; y < cam.height; y++)
        for (int x = 0; x < cam.width; x++) {
            double acc = 0;
            int cnt = 0;
            for (int sy = 0; sy < 2; sy++)
                for (int sx = 0; sx < 2; sx++) {
                    const float uv[2] = {(float)(x - 0.25 + 0.5 * sx), (float)(y - 0.25 + 0.5 * sy)};
                    float f[3];
                    if (!vio_cam_unproject(&cam, uv, f)) continue;
                    double d[3];
                    for (int k = 0; k < 3; k++) d[k] = Rwc[3 * k] * f[0] + Rwc[3 * k + 1] * f[1] + Rwc[3 * k + 2] * f[2];
                    // (o + l d)_z = 2 + 0.3 (o + l d)_x
                    const double den = d[2] - 0.3 * d[0];
                    if (std::fabs(den) < 1e-9) continue;
                    const double l = (2 + 0.3 * twc[0] - twc[2]) / den;
                    if (l <= 0) continue;
                    acc += texture(twc[0] + l * d[0], twc[1] + l * d[1]);
                    cnt++;
                }
            const double v = cnt ? gain * acc / cnt + bias : 0;
            img[y * cam.width + x] = (uint8_t)std::lround(std::fmin(255.0, std::fmax(0.0, v)));
        }
    return img;
}

static void run(const VioCamera &cam, const char *name, bool affine_change)
{
    static unsigned char mem[8 << 20];
    VioArena arena;
    vio_arena_init(&arena, mem, sizeof(mem));
    const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, z3[3] = {0, 0, 0};
    const double axis[3] = {0.36, -0.48, 0.8};
    double Rwc[9];
    rot_of(axis, 3.0 * M_PI / 180.0, Rwc);
    const double twc[3] = {0.05, -0.03, 0.04};
    const double gain = affine_change ? 1.15 : 1.0, bias = affine_change ? -10.0 : 0.0;
    std::vector<uint8_t> a = render(cam, I3, z3, 1.0, 0.0), b = render(cam, Rwc, twc, gain, bias);
    VioImage A = {a.data(), cam.width, cam.height, cam.width}, B = {b.data(), cam.width, cam.height, cam.width};
    VioImage pa[VIO_SA_MAX_LEVELS], pb[VIO_SA_MAX_LEVELS];
    const int la = vio_pyramid_build(&A, 5, &arena, pa), lb = vio_pyramid_build(&B, 5, &arena, pb);
    CHECK(la == 5 && lb == 5, "pyramid levels %d %d", la, lb);
    // points on a grid of the reference image with their plane depth
    std::vector<float> u, v, z;
    for (int gy = 0; gy < 10; gy++)
        for (int gx = 0; gx < 14; gx++) {
            const float uv[2] = {cam.width * (gx + 1.0f) / 15.0f, cam.height * (gy + 1.0f) / 11.0f};
            float f[3];
            if (!vio_cam_unproject(&cam, uv, f)) continue;
            const double l = 2.0 / (f[2] - 0.3 * f[0]);
            u.push_back(uv[0]);
            v.push_back(uv[1]);
            z.push_back((float)(l * f[2]));
        }
    // truth: p_cur = R_wc^T (p - t_wc)
    float R[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, t[3] = {0, 0, 0};  // initial guess: identity
    SaOptions o;
    vio_sa_default_options(&o);
    SaReport rep;
    const size_t used0 = arena.used;
    const int st = vio_sparse_align(&cam, pa, pb, (int)u.size(), u.data(), v.data(), z.data(), R, t, &arena, &o, &rep);
    CHECK(arena.used == used0, "arena not released");
    double Rt[9], tt[3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rt[3 * i + j] = Rwc[3 * j + i];
    for (int i = 0; i < 3; i++) tt[i] = -(Rt[3 * i] * twc[0] + Rt[3 * i + 1] * twc[1] + Rt[3 * i + 2] * twc[2]);
    // rotation error angle of R^T Rt
    double tr = 0;
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 3; k++) tr += R[3 * k + i] * Rt[3 * k + i];
    const double rerr = std::acos(std::fmin(1.0, std::fmax(-1.0, (tr - 1) / 2))) * 180 / M_PI;
    const double terr = std::sqrt((t[0] - tt[0]) * (t[0] - tt[0]) + (t[1] - tt[1]) * (t[1] - tt[1]) + (t[2] - tt[2]) * (t[2] - tt[2]));
    std::printf("%s%s: %zu points, status %d, iterations L4..L1 %d %d %d %d, patches L1 %d, rms %.2f, "
                "rot err %.4f deg, trans err %.2f mm (motion 3 deg, 70 mm), alpha %.3f beta %.2f\n",
                name, affine_change ? " + brightness 1.15x-10" : "", u.size(), st, rep.iterations[4], rep.iterations[3],
                rep.iterations[2], rep.iterations[1], rep.patches[1], rep.final_rms, rerr, terr * 1e3, rep.alpha, rep.beta);
    CHECK(st == 0, "status %d", st);
    CHECK(rerr < 0.05 && terr < 3e-3, "%s: pose not recovered", name);
    if (affine_change) CHECK(std::fabs(rep.alpha - 0.15) < 0.03 && std::fabs(rep.beta + 10) < 4, "affine not recovered");
}

int main()
{
    run(kEuroc, "radtan (EuRoC)", false);
    run(kEuroc, "radtan (EuRoC)", true);
    run(kUzh, "kb4 (UZH-FPV)", false);
    run(kUzh, "kb4 (UZH-FPV)", true);
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all sparse alignment tests passed\n");
    return 0;
}
