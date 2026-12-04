// Tests for the camera models and the per-frame frontend helpers (dev_plan E4).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#include "vio/camera.h"
#include "vio/frontend.h"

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

// EuRoC cam0 and UZH-FPV indoor forward cam0 (calibrations shipped with the datasets)
static const VioCamera kEuroc = {VIO_CAM_RADTAN, 752, 480, 458.654f, 457.296f, 367.215f, 248.375f,
                                 {-0.28340811f, 0.07395907f, 0.00019359f, 1.76187114e-05f}};
static const VioCamera kUzh = {VIO_CAM_KB4, 640, 480, 278.667230661f, 278.489914097f, 319.752212006f, 241.968589104f,
                               {-0.0137218082475f, 0.0207274256694f, -0.0127864767027f, 0.00252422673207f}};

static void test_roundtrip(const VioCamera &cam, const char *name)
{
    double emax = 0.0, nmax = 0.0;
    int fails = 0, n = 0;
    for (int y = 0; y < cam.height; y += 8)
        for (int x = 0; x < cam.width; x += 8) {
            const float uv[2] = {(float)x, (float)y};
            float f[3], uv2[2];
            n++;
            if (!vio_cam_unproject(&cam, uv, f) || !vio_cam_project(&cam, f, uv2)) {
                fails++;
                continue;
            }
            emax = std::fmax(emax, std::hypot(uv2[0] - uv[0], uv2[1] - uv[1]));
            nmax = std::fmax(nmax, std::fabs(std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]) - 1.0));
        }
    std::printf("%s: unproject -> project over the image (%d px): max error %.2e px, |f| - 1 %.1e, failed %d\n", name, n,
                emax, nmax, fails);
    CHECK(fails == 0, "%s: %d pixels did not unproject", name, fails);
    CHECK(emax < 1e-2, "%s roundtrip %.3g px", name, emax);
    CHECK(nmax < 1e-5, "%s bearing not unit", name);
}

static void test_kb4_wide()
{
    // bearings up to 90 deg off axis project and come back (fisheye)
    double emax = 0.0;
    for (int i = 0; i <= 90; i += 5) {
        const float th = (float)(i * M_PI / 180.0);
        const float p[3] = {std::sin(th) * 0.6f, std::sin(th) * 0.8f, std::cos(th)};
        float uv[2], f[3];
        if (!vio_cam_project(&kUzh, p, uv) || !vio_cam_unproject(&kUzh, uv, f)) {
            CHECK(false, "kb4 failed at %d deg", i);
            continue;
        }
        emax = std::fmax(emax, std::fabs(f[0] - p[0]) + std::fabs(f[1] - p[1]) + std::fabs(f[2] - p[2]));
    }
    std::printf("kb4: bearings 0..90 deg project -> unproject, max |df| %.1e\n", emax);
    CHECK(emax < 1e-5, "kb4 wide-angle roundtrip %.3g", emax);
    const float behind[3] = {0.0f, 0.0f, -1.0f};
    float uv[2];
    CHECK(!vio_cam_project(&kEuroc, behind, uv), "radtan projects a point behind the camera");
    CHECK(!vio_cam_project(&kUzh, behind, uv), "kb4 projects a point beyond its angle");
}

static void test_jacobian(const VioCamera &cam, const char *name)
{
    // analytic d uv / d p against central differences in double-ish steps
    double emax = 0, jmax = 0;
    for (int i = 0; i < 50; i++) {
        const float th = 0.02f * i, ph = 0.7f * i;
        float p[3] = {2.0f * std::sin(th) * std::cos(ph), 2.0f * std::sin(th) * std::sin(ph), 2.0f * std::cos(th)};
        if (i == 0) p[0] = p[1] = 0.0f;
        float uv[2], J[6];
        if (!vio_cam_project_jac(&cam, p, uv, J)) continue;
        for (int a = 0; a < 3; a++) {
            const float h = 1e-3f;
            float pp[3] = {p[0], p[1], p[2]}, pm[3] = {p[0], p[1], p[2]}, up[2], um[2];
            pp[a] += h;
            pm[a] -= h;
            if (!vio_cam_project(&cam, pp, up) || !vio_cam_project(&cam, pm, um)) continue;
            for (int r = 0; r < 2; r++) {
                const double num = (up[r] - um[r]) / (2.0 * h);
                emax = std::fmax(emax, std::fabs(num - J[3 * r + a]));
                jmax = std::fmax(jmax, std::fabs(num));
            }
        }
    }
    std::printf("%s: projection Jacobian vs central differences, max |dJ| %.2e (max |J| %.1f)\n", name, emax, jmax);
    CHECK(emax < 2e-3 * jmax, "%s Jacobian", name);
}

static void rot_of(const double *axis, double ang, float *R)
{
    const double c = std::cos(ang), s = std::sin(ang), C = 1 - c, x = axis[0], y = axis[1], z = axis[2];
    const double M[9] = {c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C,
                         y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C};
    for (int i = 0; i < 9; i++) R[i] = (float)M[i];
}

static void test_gyro()
{
    // constant rate over 50 ms sampled at 200 Hz (start before 0, end after t_end)
    const double w0[3] = {0.3, -1.2, 2.5};
    const double rate = std::sqrt(w0[0] * w0[0] + w0[1] * w0[1] + w0[2] * w0[2]);
    std::vector<float> t;
    std::vector<float> w;
    for (int i = -1; i <= 11; i++) {
        t.push_back(0.005f * i - 0.002f);
        for (int k = 0; k < 3; k++) w.push_back((float)w0[k]);
    }
    const float bg[3] = {0, 0, 0};
    float R[9], Rt[9];
    const int ok = vio_gyro_rotation((int)t.size(), t.data(), (const float(*)[3])w.data(), bg, 0.05f, R);
    const double axis[3] = {w0[0] / rate, w0[1] / rate, w0[2] / rate};
    rot_of(axis, rate * 0.05, Rt);
    double e = 0;
    for (int i = 0; i < 9; i++) e = std::fmax(e, std::fabs(R[i] - Rt[i]));
    std::printf("gyro rotation: constant %.2f rad/s over 50 ms, max |R - exp| %.1e\n", rate, e);
    CHECK(ok && e < 1e-5, "gyro rotation %d %.3g", ok, e);
    CHECK(!vio_gyro_rotation((int)t.size(), t.data(), (const float(*)[3])w.data(), bg, 0.2f, R),
          "gyro rotation accepted an uncovered interval");
}

static void test_predict(const VioCamera &cam, const char *name)
{
    // pure rotation: a point seen in frame 0 is predicted exactly in frame 1
    std::mt19937 rng(3);
    std::uniform_real_distribution<float> U(0.0f, 1.0f);
    const double axis[3] = {0.267, 0.534, 0.802};
    float Rb[9], Rbc[9], Rc[9];
    rot_of(axis, 0.12, Rb);  // R_b0b1
    const double ax2[3] = {0.0, 0.0, 1.0};
    rot_of(ax2, M_PI / 2, Rbc);  // camera mounted rotated about z
    vio_cam_rotation(Rb, Rbc, Rc);
    const int n = 200;
    std::vector<float> u0(n), v0(n), u1(n), v1(n), ut(n), vt(n);
    std::vector<unsigned char> ok(n), valid(n);
    for (int i = 0; i < n; i++) {
        u0[i] = 40 + U(rng) * (cam.width - 80);
        v0[i] = 40 + U(rng) * (cam.height - 80);
        const float uv[2] = {u0[i], v0[i]};
        float f[3], g[3], q[2] = {0, 0};
        valid[i] = 0;
        if (!vio_cam_unproject(&cam, uv, f)) continue;
        // direct: bearing in camera 1 = R_bc^T R_b0b1^T R_bc f (double-check of vio_cam_rotation)
        float a[3], b[3];
        for (int k = 0; k < 3; k++) a[k] = Rbc[3 * k] * f[0] + Rbc[3 * k + 1] * f[1] + Rbc[3 * k + 2] * f[2];
        for (int k = 0; k < 3; k++) b[k] = Rb[k] * a[0] + Rb[3 + k] * a[1] + Rb[6 + k] * a[2];
        for (int k = 0; k < 3; k++) g[k] = Rbc[k] * b[0] + Rbc[3 + k] * b[1] + Rbc[6 + k] * b[2];
        if (!vio_cam_project(&cam, g, q)) continue;
        ut[i] = q[0];
        vt[i] = q[1];
        valid[i] = q[0] >= 0 && q[1] >= 0 && q[0] <= cam.width - 1 && q[1] <= cam.height - 1;
    }
    vio_predict_rotation(&cam, Rc, n, u0.data(), v0.data(), 0.0f, u1.data(), v1.data(), ok.data());
    double emax = 0;
    int nv = 0, mismatch = 0;
    for (int i = 0; i < n; i++) {
        if (valid[i] != ok[i]) mismatch++;
        if (!valid[i] || !ok[i]) continue;
        nv++;
        emax = std::fmax(emax, std::hypot(u1[i] - ut[i], v1[i] - vt[i]));
    }
    std::printf("%s: rotation prediction (6.9 deg), %d/%d in view, max error %.2e px, in/out mismatch %d\n", name, nv,
                n, emax, mismatch);
    CHECK(emax < 1e-2 && nv > n / 2 && mismatch == 0, "%s prediction", name);
}

static void test_histlut()
{
    const int W = 64, H = 48;
    std::vector<uint8_t> img(W * H), out(W * H);
    for (int y = 0; y < H; y++)
        for (int x = 0; x < W; x++) img[y * W + x] = (uint8_t)(60 + (x * 40) / W);  // dark, low contrast
    VioHistLut s;
    vio_histlut_init(&s);
    vio_histlut_apply(&s, img.data(), W, H, W, out.data(), W, 0.5f);
    int lo = 255, hi = 0;
    for (uint8_t v : out) {
        lo = v < lo ? v : lo;
        hi = v > hi ? v : hi;
    }
    bool mono = true;
    for (int i = 1; i < 256; i++) mono &= s.lut[i] >= s.lut[i - 1];
    std::printf("histlut: input 60..99 -> output %d..%d (first frame, bootstrap), LUT monotone %d\n", lo, hi, mono);
    CHECK(hi - lo > 150 && mono, "histlut stretch");
    // brighter frame: the lagged LUT maps it with the old mapping, EMA moves it halfway
    for (auto &v : img) v = (uint8_t)(v + 80);
    vio_histlut_apply(&s, img.data(), W, H, W, out.data(), W, 0.5f);
    CHECK(out[0] == 255, "lagged LUT not applied (got %d)", out[0]);
    CHECK(s.frames == 2, "frame count");
}

int main()
{
    test_roundtrip(kEuroc, "radtan (EuRoC)");
    test_roundtrip(kUzh, "kb4 (UZH-FPV)");
    test_kb4_wide();
    test_jacobian(kEuroc, "radtan (EuRoC)");
    test_jacobian(kUzh, "kb4 (UZH-FPV)");
    test_gyro();
    test_predict(kEuroc, "radtan (EuRoC)");
    test_predict(kUzh, "kb4 (UZH-FPV)");
    test_histlut();
    if (g_fail) {
        std::printf("%d FAILED\n", g_fail);
        return 1;
    }
    std::printf("all frontend tests passed\n");
    return 0;
}
