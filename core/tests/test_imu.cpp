// E3 unit tests: IMU preintegration (float vs double vs ground truth), bias Jacobians,
// IMU factor Jacobians, visual-inertial window BA on a synthetic trajectory.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#include "vio/ba.h"
#include "vio/imu.h"
#include "vio/imu_impl.h"
#include "vio/opcount.h"

using namespace vio;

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

using PreD = imu::PreintT<double>;
static const double kG[3] = {0.0, 0.0, 9.81};
// Simulated sensor: EuRoC datasheet noise. Estimator: VINS EuRoC config (inflated; the
// datasheet bias random walk is too stiff for float32, see test_vi_ba).
static const ImuNoise kSim = {0.08f, 0.004f, 4e-5f, 2e-6f};
static ImuNoise kNoise = {0.1f, 0.01f, 1e-3f, 1e-4f};

// ---- synthetic motion (double) -------------------------------------------------------
static void rot_zyx(double yaw, double pitch, double roll, double *R)
{
    const double cy = std::cos(yaw), sy = std::sin(yaw), cp = std::cos(pitch), sp = std::sin(pitch),
                 cr = std::cos(roll), sr = std::sin(roll);
    const double Rz[9] = {cy, -sy, 0, sy, cy, 0, 0, 0, 1};
    const double Ry[9] = {cp, 0, sp, 0, 1, 0, -sp, 0, cp};
    const double Rx[9] = {1, 0, 0, 0, cr, -sr, 0, sr, cr};
    double T[9];
    imu::mm(Rz, Ry, T);
    imu::mm(T, Rx, R);
}
struct Motion {
    // body pose in world, velocity, acceleration
    static void pose(double t, double *R, double *p)
    {
        rot_zyx(0.3 * t + 0.5 * std::sin(0.4 * t), 0.15 * std::sin(1.1 * t), 0.1 * std::sin(1.7 * t), R);
        p[0] = 0.8 * std::sin(0.9 * t) + 0.3 * t;
        p[1] = 0.6 * std::cos(0.7 * t) - 0.6;
        p[2] = 0.2 * std::sin(1.3 * t);
    }
    static void vel(double t, double *v)
    {
        v[0] = 0.72 * std::cos(0.9 * t) + 0.3;
        v[1] = -0.42 * std::sin(0.7 * t);
        v[2] = 0.26 * std::cos(1.3 * t);
    }
    static void acc(double t, double *a)
    {
        a[0] = -0.648 * std::sin(0.9 * t);
        a[1] = -0.294 * std::cos(0.7 * t);
        a[2] = -0.338 * std::sin(1.3 * t);
    }
    // ideal IMU reading (no bias, no noise)
    static void imu(double t, double *acc_b, double *gyr_b)
    {
        const double h = 1e-5;
        double R[9], Rp[9], Rm[9], p[3], dR[9], W[9];
        pose(t, R, p);
        pose(t + h, Rp, p);
        pose(t - h, Rm, p);
        for (int i = 0; i < 9; i++) dR[i] = (Rp[i] - Rm[i]) / (2 * h);
        imu::mtm(R, dR, W);  // R^T dR/dt = [w]x
        gyr_b[0] = 0.5 * (W[7] - W[5]);
        gyr_b[1] = 0.5 * (W[2] - W[6]);
        gyr_b[2] = 0.5 * (W[3] - W[1]);
        double a[3], f[3];
        acc(t, a);
        for (int i = 0; i < 3; i++) f[i] = a[i] + kG[i];
        imu::mtv(R, f, acc_b);
    }
};

static const double kBa[3] = {0.05, -0.03, 0.08}, kBg[3] = {0.01, -0.008, 0.005};
static const double kRate = 200.0;

// Preintegrate [t0, t0 + T] at kRate, both precisions, from biased noise-free readings.
static void integrate(double t0, double T, const double *lin_ba, const double *lin_bg, PreD &pd, ImuPreint *pf,
                      double noise_scale = 0.0, unsigned seed = 1)
{
    std::mt19937 rng(seed);
    std::normal_distribution<double> N(0, 1);
    const int n = (int)std::lround(T * kRate);
    const double dt = 1.0 / kRate;
    auto reading = [&](double t, double *a, double *g) {
        Motion::imu(t, a, g);
        for (int i = 0; i < 3; i++) {
            a[i] += kBa[i] + noise_scale * kSim.acc_n * std::sqrt(kRate) * N(rng);
            g[i] += kBg[i] + noise_scale * kSim.gyr_n * std::sqrt(kRate) * N(rng);
        }
    };
    double a[3], g[3];
    float af[3], gf[3], baf[3], bgf[3];
    reading(t0, a, g);
    for (int i = 0; i < 3; i++) {
        af[i] = (float)a[i];
        gf[i] = (float)g[i];
        baf[i] = (float)lin_ba[i];
        bgf[i] = (float)lin_bg[i];
    }
    imu::preint_reset<double>(pd, lin_ba, lin_bg, kNoise, a, g);
    if (pf) imu_preint_reset(pf, baf, bgf, &kNoise, af, gf);
    for (int k = 1; k <= n; k++) {
        reading(t0 + k * dt, a, g);
        imu::preint_add<double>(pd, a, g, dt);
        if (pf) {
            for (int i = 0; i < 3; i++) {
                af[i] = (float)a[i];
                gf[i] = (float)g[i];
            }
            imu_preint_add(pf, af, gf, (float)dt);
        }
    }
}

static double rot_angle(const double *A, const double *B)  // angle of A^T B
{
    double E[9], w[3];
    imu::mtm(A, B, E);
    imu::so3_log(E, w);
    return std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
}
static double maxabs_diff(const double *a, const float *b, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m = std::fmax(m, std::fabs(a[i] - b[i]));
    return m;
}
static double maxabs(const double *a, int n)
{
    double m = 0;
    for (int i = 0; i < n; i++) m = std::fmax(m, std::fabs(a[i]));
    return m;
}

// ---- 1. preintegration vs truth, float vs double ----------------------------------------
static void test_preint_precision()
{
    std::printf("preintegration (200 Hz, true biases): |double - truth| and |float - double|\n");
    std::printf("  %6s | %9s %9s %9s | %9s %9s %9s | %9s %9s\n", "T [s]", "dR rad", "dv m/s", "dp m", "dR rad",
                "dv m/s", "dp m", "J rel", "cov rel");
    for (double T : {0.05, 0.1, 0.5, 1.0, 10.0}) {
        const double t0 = 2.0;
        PreD pd;
        ImuPreint pf;
        integrate(t0, T, kBa, kBg, pd, &pf);
        double Ri[9], Rj[9], pi[3], pj[3], vi[3], vj[3], dRt[9], dvt[3], dpt[3];
        Motion::pose(t0, Ri, pi);
        Motion::pose(t0 + T, Rj, pj);
        Motion::vel(t0, vi);
        Motion::vel(t0 + T, vj);
        imu::mtm(Ri, Rj, dRt);
        double av[3], ap[3];
        for (int i = 0; i < 3; i++) {
            av[i] = vj[i] - vi[i] + kG[i] * T;
            ap[i] = pj[i] - pi[i] - vi[i] * T + 0.5 * kG[i] * T * T;
        }
        imu::mtv(Ri, av, dvt);
        imu::mtv(Ri, ap, dpt);
        double dRf[9];
        for (int i = 0; i < 9; i++) dRf[i] = pf.dR[i];
        double e_dv = 0, e_dp = 0;
        for (int i = 0; i < 3; i++) {
            e_dv = std::fmax(e_dv, std::fabs(pd.dv[i] - dvt[i]));
            e_dp = std::fmax(e_dp, std::fabs(pd.dp[i] - dpt[i]));
        }
        double jrel = 0;
        const double *Jd[5] = {pd.J_R_bg, pd.J_v_ba, pd.J_v_bg, pd.J_p_ba, pd.J_p_bg};
        const float *Jf[5] = {pf.J_R_bg, pf.J_v_ba, pf.J_v_bg, pf.J_p_ba, pf.J_p_bg};
        for (int k = 0; k < 5; k++) jrel = std::fmax(jrel, maxabs_diff(Jd[k], Jf[k], 9) / std::fmax(maxabs(Jd[k], 9), 1e-12));
        const double crel = maxabs_diff(pd.cov, pf.cov, 81) / maxabs(pd.cov, 81);
        const double f_dR = rot_angle(pd.dR, dRf), f_dv = maxabs_diff(pd.dv, pf.dv, 3), f_dp = maxabs_diff(pd.dp, pf.dp, 3);
        std::printf("  %6.2f | %9.2e %9.2e %9.2e | %9.2e %9.2e %9.2e | %9.2e %9.2e\n", T, rot_angle(pd.dR, dRt), e_dv,
                    e_dp, f_dR, f_dv, f_dp, jrel, crel);
        if (T <= 1.0) {
            CHECK(rot_angle(pd.dR, dRt) < 1e-5 * T / 0.1 + 1e-6, "dR discretization T=%g", T);
            CHECK(e_dp < 1e-4 * T * T / 0.01 + 1e-6, "dp discretization T=%g: %g", T, e_dp);
            CHECK(f_dR < 1e-5 && f_dv < 1e-4 * (1 + T) && f_dp < 1e-4 * (1 + T * T), "float drift T=%g", T);
            CHECK(jrel < 1e-4 && crel < 1e-3, "float Jacobian/cov T=%g (%g, %g)", T, jrel, crel);
        }
    }
}

// ---- 2. bias Jacobians: first-order correction vs re-integration ------------------------
static void test_bias_jacobians()
{
    const double t0 = 1.0, T = 0.1;
    const double b0a[3] = {0, 0, 0}, b0g[3] = {0, 0, 0};
    PreD p0;
    integrate(t0, T, b0a, b0g, p0, nullptr);
    double worst_ratio = 0;
    for (double eps : {0.02, 0.01}) {
        const double da[3] = {eps * 2, -eps * 3, eps}, dg[3] = {eps * 0.2, eps * 0.1, -eps * 0.3};
        double ba[3], bg[3];
        for (int i = 0; i < 3; i++) {
            ba[i] = b0a[i] + da[i];
            bg[i] = b0g[i] + dg[i];
        }
        PreD p1;
        integrate(t0, T, ba, bg, p1, nullptr);
        // first-order prediction from p0
        double phi[3], E[9], dRc[9], t1[3], t2[3], t3[3], t4[3];
        imu::mv(p0.J_R_bg, dg, phi);
        imu::so3_exp(phi, E);
        imu::mm(p0.dR, E, dRc);
        imu::mv(p0.J_v_ba, da, t1);
        imu::mv(p0.J_v_bg, dg, t2);
        imu::mv(p0.J_p_ba, da, t3);
        imu::mv(p0.J_p_bg, dg, t4);
        double ev = 0, ep = 0, shift_v = 0, shift_p = 0;
        for (int i = 0; i < 3; i++) {
            ev = std::fmax(ev, std::fabs(p0.dv[i] + t1[i] + t2[i] - p1.dv[i]));
            ep = std::fmax(ep, std::fabs(p0.dp[i] + t3[i] + t4[i] - p1.dp[i]));
            shift_v = std::fmax(shift_v, std::fabs(p1.dv[i] - p0.dv[i]));
            shift_p = std::fmax(shift_p, std::fabs(p1.dp[i] - p0.dp[i]));
        }
        const double eR = rot_angle(dRc, p1.dR), shift_R = rot_angle(p0.dR, p1.dR);
        std::printf("bias Jacobians, |db| ~ %.2f: residual/shift  R %.1e/%.1e  v %.1e/%.1e  p %.1e/%.1e\n", eps, eR,
                    shift_R, ev, shift_v, ep, shift_p);
        worst_ratio = std::fmax(worst_ratio, std::fmax(eR / shift_R, std::fmax(ev / shift_v, ep / shift_p)));
    }
    CHECK(worst_ratio < 0.02, "first-order bias correction too inaccurate (%g)", worst_ratio);
}

// ---- 3. factor Jacobians vs central differences (double), float vs double -------------
struct KfD {
    double R[9], t[3], v[3], ba[3], bg[3];
};
static void eval_factor(const PreD &pre, const KfD &a, const KfD &b, const double *Rbc, const double *pbc, double *r,
                        double *J)
{
    imu::KfState<double> si = {a.R, a.t, a.v, a.ba, a.bg}, sj = {b.R, b.t, b.v, b.ba, b.bg};
    imu::factor_eval<double>(pre, si, sj, Rbc, pbc, kG, r, J);
}
static void cam_from_body(const double *Rwb, const double *pwb, const double *Rbc, const double *pbc, double *Rcw,
                          double *tcw)
{
    // T_wc = T_wb T_bc;  R_cw = (R_wb R_bc)^T,  t_cw = -R_cw (R_wb p_bc + p_wb)
    double Rwc[9], pwc[3], tmp[3];
    imu::mm(Rwb, Rbc, Rwc);
    imu::mv(Rwb, pbc, tmp);
    for (int i = 0; i < 3; i++) pwc[i] = tmp[i] + pwb[i];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rcw[3 * i + j] = Rwc[3 * j + i];
    imu::mv(Rcw, pwc, tcw);
    for (int i = 0; i < 3; i++) tcw[i] = -tcw[i];
}
static void make_extrinsic(double *Rbc, double *pbc)
{
    // camera looks along body x (z_c = x_b), image x right (= -y_b), image y down (= -z_b), slightly tilted
    const double base[9] = {0, 0, 1, -1, 0, 0, 0, -1, 0};
    const double w[3] = {0.02, -0.03, 0.01};
    double E[9];
    imu::so3_exp(w, E);
    imu::mm(base, E, Rbc);
    pbc[0] = 0.05;
    pbc[1] = -0.01;
    pbc[2] = 0.02;
}
static KfD kf_at(double t, const double *Rbc, const double *pbc, const double *ba, const double *bg)
{
    KfD k;
    double Rwb[9], p[3];
    Motion::pose(t, Rwb, p);
    cam_from_body(Rwb, p, Rbc, pbc, k.R, k.t);
    Motion::vel(t, k.v);
    for (int i = 0; i < 3; i++) {
        k.ba[i] = ba[i];
        k.bg[i] = bg[i];
    }
    return k;
}

static void test_factor_jacobians()
{
    double Rbc[9], pbc[3];
    make_extrinsic(Rbc, pbc);
    const double t0 = 3.0, T = 0.1;
    const double lin0[3] = {0, 0, 0};
    PreD pre;
    integrate(t0, T, lin0, lin0, pre, nullptr, 1.0, 7);
    CHECK(imu::preint_finalize<double>(pre) == 0, "finalize");
    // states away from the measurement so the residual is not ~0
    KfD a = kf_at(t0, Rbc, pbc, kBa, kBg), b = kf_at(t0 + T, Rbc, pbc, kBa, kBg);
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> U(-1, 1);
    for (int i = 0; i < 3; i++) {
        a.v[i] += 0.05 * U(rng);
        b.t[i] += 0.01 * U(rng);
        b.bg[i] += 0.002 * U(rng);
        a.ba[i] += 0.02 * U(rng);
    }
    double r[15], J[450];
    eval_factor(pre, a, b, Rbc, pbc, r, J);
    double worst = 0;
    const double h = 1e-6;
    for (int col = 0; col < 30; col++) {
        double rp[15], rm[15];
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            KfD x = a, y = b;
            KfD &s = col < 15 ? x : y;
            const int l = col % 15, k = l % 3;
            double d[3] = {0, 0, 0};
            d[k] = sgn * h;
            if (l < 3) {
                double E[9], Rn[9];
                imu::so3_exp(d, E);
                imu::mm(E, s.R, Rn);
                std::memcpy(s.R, Rn, sizeof(Rn));
            } else {
                double *tgt = l < 6 ? s.t : l < 9 ? s.v : l < 12 ? s.ba : s.bg;
                tgt[k] += d[k];
            }
            eval_factor(pre, x, y, Rbc, pbc, sgn < 0 ? rm : rp, nullptr);
        }
        double cmax = 0, emax = 0;
        for (int i = 0; i < 15; i++) {
            const double num = (rp[i] - rm[i]) / (2 * h);
            cmax = std::fmax(cmax, std::fabs(num));
            emax = std::fmax(emax, std::fabs(num - J[30 * i + col]));
        }
        worst = std::fmax(worst, emax / std::fmax(cmax, 1.0));
    }
    std::printf("IMU factor Jacobian (double) vs central differences: worst rel. error %.2e\n", worst);
    CHECK(worst < 1e-4, "IMU factor Jacobian mismatch (%g)", worst);

    // float factor (core types) vs double
    ImuPreint pf;
    {
        PreD tmp;
        integrate(t0, T, lin0, lin0, tmp, &pf, 1.0, 7);
        CHECK(imu_preint_finalize(&pf) == 0, "finalize float");
    }
    float Rf[2][9], tf[2][3], vf[2][3], baf[2][3], bgf[2][3], Rbcf[9], pbcf[3], Gf[3];
    const KfD *ab[2] = {&a, &b};
    for (int k = 0; k < 2; k++) {
        for (int i = 0; i < 9; i++) Rf[k][i] = (float)ab[k]->R[i];
        for (int i = 0; i < 3; i++) {
            tf[k][i] = (float)ab[k]->t[i];
            vf[k][i] = (float)ab[k]->v[i];
            baf[k][i] = (float)ab[k]->ba[i];
            bgf[k][i] = (float)ab[k]->bg[i];
        }
    }
    for (int i = 0; i < 9; i++) Rbcf[i] = (float)Rbc[i];
    for (int i = 0; i < 3; i++) {
        pbcf[i] = (float)pbc[i];
        Gf[i] = (float)kG[i];
    }
    imu::KfState<float> si = {Rf[0], tf[0], vf[0], baf[0], bgf[0]}, sj = {Rf[1], tf[1], vf[1], baf[1], bgf[1]};
    float rf[15], Jf[450];
    imu::factor_eval<float>(pf, si, sj, Rbcf, pbcf, Gf, rf, Jf);
    double er = 0, rmax = 0, ej = 0, jmax = 0;
    for (int i = 0; i < 15; i++) {
        er = std::fmax(er, std::fabs(rf[i] - r[i]));
        rmax = std::fmax(rmax, std::fabs(r[i]));
    }
    for (int i = 0; i < 450; i++) {
        ej = std::fmax(ej, std::fabs(Jf[i] - J[i]));
        jmax = std::fmax(jmax, std::fabs(J[i]));
    }
    std::printf("IMU factor float vs double: residual %.2e (max |r| %.2e), Jacobian %.2e (max |J| %.2e)\n", er, rmax, ej, jmax);
    CHECK(er < 1e-3 * std::fmax(rmax, 1.0) && ej < 1e-3 * jmax, "float factor deviates from double");
}

// ---- 4. visual-inertial window BA on the synthetic trajectory --------------------------
struct ViWindow {
    int nkf = 11;
    double t0 = 4.0, dt_kf = 0.25;  // VINS-like window (~2.5 s)
    double Rbc[9], pbc[3];
    std::vector<KfD> truth;
    std::vector<uint8_t> host, okf;
    std::vector<float> px, py, ou, ov, rho_true;
    std::vector<int32_t> begin;
    std::vector<ImuFactor> imu;
};
static ViWindow make_vi_window(double pix_noise, double imu_noise_scale, unsigned seed)
{
    ViWindow w;
    make_extrinsic(w.Rbc, w.pbc);
    for (int k = 0; k < w.nkf; k++) w.truth.push_back(kf_at(w.t0 + k * w.dt_kf, w.Rbc, w.pbc, kBa, kBg));
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-1, 1);
    std::normal_distribution<double> N(0, 1);
    w.begin.push_back(0);
    const int np = 150;
    for (int p = 0; p < np; p++) {
        const int h = (int)((U(rng) + 1) * 0.5 * (w.nkf - 3));
        const double depth = 2 + 3 * (U(rng) + 1) * 0.5, bx = 0.5 * U(rng), by = 0.4 * U(rng);
        const KfD &H = w.truth[h];
        double Xc[3] = {bx * depth, by * depth, depth}, Xw[3];
        for (int i = 0; i < 3; i++)  // R_cw^T (Xc - t)
            Xw[i] = H.R[i] * (Xc[0] - H.t[0]) + H.R[3 + i] * (Xc[1] - H.t[1]) + H.R[6 + i] * (Xc[2] - H.t[2]);
        const size_t n0 = w.okf.size();
        for (int t = h + 1; t < w.nkf && t <= h + 7; t++) {
            const KfD &C = w.truth[t];
            double X[3];
            imu::mv(C.R, Xw, X);
            for (int i = 0; i < 3; i++) X[i] += C.t[i];
            if (X[2] < 0.5 || std::fabs(X[0] / X[2]) > 0.8 || std::fabs(X[1] / X[2]) > 0.6) continue;
            w.okf.push_back((uint8_t)t);
            w.ou.push_back((float)(X[0] / X[2] + pix_noise * N(rng)));
            w.ov.push_back((float)(X[1] / X[2] + pix_noise * N(rng)));
        }
        if (w.okf.size() == n0) continue;
        w.host.push_back((uint8_t)h);
        w.px.push_back((float)bx);
        w.py.push_back((float)by);
        w.rho_true.push_back((float)(1 / depth));
        w.begin.push_back((int32_t)w.okf.size());
    }
    const double zero[3] = {0, 0, 0};
    for (int k = 0; k + 1 < w.nkf; k++) {
        ImuFactor f;
        f.kf_i = k;
        f.kf_j = k + 1;
        PreD tmp;
        integrate(w.t0 + k * w.dt_kf, w.dt_kf, zero, zero, tmp, &f.pre, imu_noise_scale, seed * 100 + k);
        imu_preint_finalize(&f.pre);
        w.imu.push_back(f);
    }
    return w;
}
static BaProblem problem_of(const ViWindow &w, bool with_imu)
{
    BaProblem P;
    std::memset(&P, 0, sizeof(P));
    P.num_kf = w.nkf;
    P.num_points = (int)w.host.size();
    P.num_obs = (int)w.okf.size();
    P.point_host = w.host.data();
    P.point_x = w.px.data();
    P.point_y = w.py.data();
    P.point_obs_begin = w.begin.data();
    P.obs_kf = w.okf.data();
    P.obs_u = w.ou.data();
    P.obs_v = w.ov.data();
    if (with_imu) {
        P.num_imu = (int)w.imu.size();
        P.imu = w.imu.data();
    }
    for (int i = 0; i < 3; i++) P.gravity[i] = (float)kG[i];
    for (int i = 0; i < 9; i++) P.R_bc[i] = (float)w.Rbc[i];
    for (int i = 0; i < 3; i++) P.p_bc[i] = (float)w.pbc[i];
    P.vision_weight = 460.0f / 1.5f;
    return P;
}
struct ErrStat {
    double pos = 0, rot = 0, vel = 0, ba = 0, bg = 0;
};
static ErrStat state_error(const ViWindow &w, const BaState &s)
{
    ErrStat e;
    for (int k = 0; k < w.nkf; k++) {
        const KfD &T = w.truth[k];
        double R[9], c_est[3], c_true[3];
        for (int i = 0; i < 9; i++) R[i] = s.R[k][i];
        for (int i = 0; i < 3; i++) {  // camera centers -R^T t
            c_est[i] = -(R[i] * s.t[k][0] + R[3 + i] * s.t[k][1] + R[6 + i] * s.t[k][2]);
            c_true[i] = -(T.R[i] * T.t[0] + T.R[3 + i] * T.t[1] + T.R[6 + i] * T.t[2]);
            e.pos = std::fmax(e.pos, std::fabs(c_est[i] - c_true[i]));
            e.vel = std::fmax(e.vel, std::fabs(s.v[k][i] - T.v[i]));
            e.ba = std::fmax(e.ba, std::fabs(s.ba[k][i] - T.ba[i]));
            e.bg = std::fmax(e.bg, std::fabs(s.bg[k][i] - T.bg[i]));
        }
        e.rot = std::fmax(e.rot, rot_angle(R, T.R));
    }
    return e;
}

struct ViCase {
    const char *name;
    int shared, dense;  // BaProblem.imu_shared_bias, BaOptions.vi_dense
    ImuNoise est;       // estimator noise (preintegration covariance, bias random walk)
    bool must_converge;
};
struct ViResult {
    BaReport rep;
    float truth_cost;
    ErrStat e0, e1;
    double ops;  // mul+add per solve (op-count build)
    double solve_ops;
};

static bool g_quiet = false;
static ViResult run_vi_case(const ViCase &vc, bool noisy, unsigned seed = 5, float vision_px = 1.5f)
{
    const ImuNoise saved = kNoise;
    kNoise = vc.est;
    const ViWindow w = make_vi_window(noisy ? 1.0 / 460 : 0.0, noisy ? 1.0 : 0.0, seed);
    kNoise = saved;
    ViResult res;
    BaState st;
    std::memset(&st, 0, sizeof(st));
    std::vector<float> rho(w.rho_true);
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> U(-1, 1);
    for (int k = 0; k < w.nkf; k++) {
        const KfD &T = w.truth[k];
        double R[9], t[3];
        std::memcpy(R, T.R, sizeof(R));
        std::memcpy(t, T.t, sizeof(t));
        if (k > 0) {  // perturb all but the fixed keyframe
            const double dw[3] = {0.01 * U(rng), 0.01 * U(rng), 0.01 * U(rng)};
            double E[9];
            imu::so3_exp(dw, E);
            imu::mm(E, T.R, R);
            for (int i = 0; i < 3; i++) t[i] += 0.05 * U(rng);
        }
        for (int i = 0; i < 9; i++) st.R[k][i] = (float)R[i];
        for (int i = 0; i < 3; i++) {
            st.t[k][i] = (float)t[i];
            st.v[k][i] = (float)(T.v[i] + 0.1 * U(rng));
            st.ba[k][i] = 0.0f;  // biases start at zero
            st.bg[k][i] = 0.0f;
        }
    }
    for (auto &r : rho) r *= (float)(1 + 0.1 * U(rng));
    st.inv_depth = rho.data();
    res.e0 = state_error(w, st);
    BaProblem P = problem_of(w, true);
    P.imu_shared_bias = vc.shared;
    P.vision_weight = 460.0f / vision_px;
    std::vector<unsigned char> mem(1 << 20);
    {  // cost at the true state, for reference
        BaState tr;
        std::memset(&tr, 0, sizeof(tr));
        std::vector<float> rt(w.rho_true);
        for (int k = 0; k < w.nkf; k++) {
            for (int i = 0; i < 9; i++) tr.R[k][i] = (float)w.truth[k].R[i];
            for (int i = 0; i < 3; i++) {
                tr.t[k][i] = (float)w.truth[k].t[i];
                tr.v[k][i] = (float)w.truth[k].v[i];
                tr.ba[k][i] = (float)w.truth[k].ba[i];
                tr.bg[k][i] = (float)w.truth[k].bg[i];
            }
        }
        tr.inv_depth = rt.data();
        VioArena a2;
        vio_arena_init(&a2, mem.data(), mem.size());
        BaOptions o2;
        ba_default_options(&o2);
        o2.max_iterations = 0;
        BaReport r2;
        ba_solve(&P, &tr, &a2, &o2, &r2);
        res.truth_cost = r2.initial_sse;
    }
    VioArena arena;
    vio_arena_init(&arena, mem.data(), mem.size());
    BaOptions opt;
    ba_default_options(&opt);
    opt.max_iterations = 100;
    opt.vi_dense = vc.dense;
    vio_opcount_reset();
    ba_solve(&P, &st, &arena, &opt, &res.rep);
    res.ops = 0;
    for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_PRIOR; ph++) {
        const VioOpCount &o = vio_opcount_table()[ph];
        res.ops += (double)(o.mul + o.add);
    }
    const VioOpCount &os = vio_opcount_table()[VIO_PHASE_BA_SOLVE];
    res.solve_ops = (double)(os.mul + os.add);
    res.e1 = state_error(w, st);
    const BaReport &rep = res.rep;
    if (g_quiet) return res;
    std::printf("VI BA %-22s %-16s: status %d, iters %2d (ok %2d), cost %.3e -> %.3e (imu %.3e; at truth %.3e), arena %zu B\n",
                vc.name, noisy ? "1 px + IMU noise" : "noise-free", rep.status, rep.iterations, rep.successful,
                rep.initial_sse, rep.final_sse, rep.final_imu_sse, res.truth_cost, rep.arena_used_peak);
    std::printf("   max error   pos %.4f -> %.4f m, rot %.4f -> %.4f rad, vel %.3f -> %.3f m/s, "
                "ba %.3f -> %.3f, bg %.4f -> %.4f\n",
                res.e0.pos, res.e1.pos, res.e0.rot, res.e1.rot, res.e0.vel, res.e1.vel, res.e0.ba, res.e1.ba,
                res.e0.bg, res.e1.bg);
    if (vio_opcount_enabled() && rep.iterations > 0) {
        std::printf("   ops (mul+add) per iteration:");
        for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_PRIOR; ph++) {
            const VioOpCount &o = vio_opcount_table()[ph];
            if (o.mul + o.add) std::printf(" %s %.0fk", vio_phase_name(ph), (o.mul + o.add) / 1e3 / rep.iterations);
        }
        std::printf("  (total %.0fk)\n", res.ops / 1e3 / rep.iterations);
    }
    if (!vc.must_converge) return res;
    CHECK(rep.status == BA_CONVERGED_FUNCTION || rep.status == BA_CONVERGED_GRADIENT, "VI BA %s did not converge (%d)",
          vc.name, rep.status);
    // The optimum must not be worse than the true state; the state error is then the
    // estimation error of this window (accel bias is weakly observable over 2.5 s).
    CHECK(rep.final_sse <= res.truth_cost * 1.001f + 1e-6f, "VI BA %s: final cost above the cost at the true state",
          vc.name);
    const ErrStat &e1 = res.e1;
    // Position, velocity and accel bias of a single 2.5 s monocular window are weakly
    // determined (30 seeds: mean max position error ~0.13 m with every setting, final cost
    // always below the cost at the truth); rotation and gyro bias are well determined.
    if (noisy)
        CHECK(e1.rot < 0.005 && e1.bg < 0.004, "VI BA %s: state error too large", vc.name);
    else
        CHECK(e1.pos < 1e-3 && e1.rot < 1e-4 && e1.vel < 1e-3 && e1.ba < 1e-3 && e1.bg < 1e-4,
              "VI BA %s did not recover the noise-free state", vc.name);
    return res;
}

static void test_vi_ba()
{
    // kNoise: VINS EuRoC config (inflated). kSim: datasheet, the simulated sensor itself.
    const ViCase cases[] = {
        {"per-KF bias, dense", 0, 1, kNoise, true},
        {"per-KF bias, envelope", 0, 0, kNoise, true},
        {"shared bias, envelope", 1, 0, kNoise, true},
        {"shared bias, dense", 1, 1, kNoise, true},
        {"shared, datasheet", 1, 0, kSim, true},
        // per-keyframe biases with the datasheet random walk do not converge in float32
        // (bias information ~1e12 swamps the preintegration); reported, not checked
        {"per-KF, datasheet", 0, 0, kSim, false},
    };
    for (int noisy = 0; noisy <= 1; noisy++) {
        ViResult r[6];
        for (int i = 0; i < 6; i++) r[i] = run_vi_case(cases[i], noisy != 0);
        // the envelope LDL^T is the dense one with the zero work skipped: same steps up to
        // rounding (float32 summation order differs), so the same solution
        for (int i = 0; i < 4; i += 2) {
            const float c0 = r[i].rep.final_sse, c1 = r[i + 1].rep.final_sse;
            CHECK(std::fabs(c0 - c1) <= 1e-3f * std::fmax(c0, c1) + 1e-5f, "dense vs envelope cost %g vs %g", c0, c1);
            CHECK(std::fabs(r[i].e1.pos - r[i + 1].e1.pos) < 1e-3, "dense vs envelope position differs");
        }
    }
}

// ---- 5. marginalization prior -----------------------------------------------------------
// Window without keyframe `drop` (= 0 here): keyframes renumbered, points hosted in it and
// IMU factors touching it removed (no re-hosting, so nothing is counted twice).
static bool inv_d(int n, std::vector<double> A, std::vector<double> &Ai);

struct SubWindow {
    std::vector<uint8_t> host, okf;
    std::vector<float> px, py, ou, ov, rho;
    std::vector<int32_t> begin;
    std::vector<ImuFactor> imu;
    std::vector<int> point_of;  // original point index
};
static SubWindow drop_first_kf(const ViWindow &w, const std::vector<float> &rho)
{
    SubWindow sw;
    sw.begin.push_back(0);
    for (size_t p = 0; p < w.host.size(); p++) {
        if (w.host[p] == 0) continue;
        sw.host.push_back((uint8_t)(w.host[p] - 1));
        sw.px.push_back(w.px[p]);
        sw.py.push_back(w.py[p]);
        sw.rho.push_back(rho[p]);
        for (int k = w.begin[p]; k < w.begin[p + 1]; k++) {
            sw.okf.push_back((uint8_t)(w.okf[k] - 1));
            sw.ou.push_back(w.ou[k]);
            sw.ov.push_back(w.ov[k]);
        }
        sw.begin.push_back((int32_t)sw.okf.size());
        sw.point_of.push_back((int)p);
    }
    for (const ImuFactor &f : w.imu) {
        if (f.kf_i == 0 || f.kf_j == 0) continue;
        ImuFactor g = f;
        g.kf_i--, g.kf_j--;
        sw.imu.push_back(g);
    }
    return sw;
}

// Prior-only marginalization (VINS MARGIN_SECOND_NEW in the adapter: the frame's IMU data
// moves into the next preintegration, so only the prior is marginalized). At the prior's
// linearization point the result must be the Schur complement of the prior itself.
template <class F>
static void test_prior_only_marg(const BaPrior &prior, const std::vector<float> &, F restricted, const BaProblem &Q,
                                 VioArena *arena)
{
    BaState s;
    std::vector<float> rho;
    restricted(s, rho);
    static const int32_t zero = 0;
    BaProblem R;
    std::memset(&R, 0, sizeof(R));
    R.num_kf = Q.num_kf;
    R.point_obs_begin = &zero;
    std::memcpy(R.gravity, Q.gravity, sizeof(R.gravity));
    std::memcpy(R.R_bc, Q.R_bc, sizeof(R.R_bc));
    std::memcpy(R.p_bc, Q.p_bc, sizeof(R.p_bc));
    R.vision_weight = Q.vision_weight;
    R.imu_shared_bias = Q.imu_shared_bias;
    R.prior = &prior;
    BaOptions opt;
    ba_default_options(&opt);
    BaMargOptions mo;
    ba_marg_default_options(&mo);
    mo.sqrt = prior.has_sqrt;
    static BaPrior out;
    BaMargReport mr;
    // newest prior block whose pose the prior constrains (other than the first, which also
    // carries a velocity)
    const int bs0 = prior.shared_bias ? 9 : 15;
    int mi = 1;
    for (int i = prior.num_kf - 1; i > 1; i--)
        if (prior.H[(i * bs0) * prior.dim + i * bs0] > 0.0f) {
            mi = i;
            break;
        }
    const int kf_m = prior.kf[mi];
    ba_marginalize(&R, &s, &opt, kf_m, &mo, &out, arena, &mr);
    CHECK(mr.status == 0, "prior-only marginalization failed (%d)", mr.status);
    if (mr.status != 0) return;
    const int bs = prior.shared_bias ? 9 : 15, n = prior.dim, m0 = mi * bs;
    std::vector<int> keep;
    for (int i = 0; i < n; i++)
        if (i < m0 || i >= m0 + bs) keep.push_back(i);
    std::vector<double> Hmm(bs * bs), Hi;
    for (int a = 0; a < bs; a++)
        for (int b = 0; b < bs; b++) Hmm[a * bs + b] = prior.H[(m0 + a) * n + m0 + b];
    std::vector<int> unused;  // all-zero rows (velocity of a keyframe no IMU factor touched)
    for (int a = 0; a < bs; a++)
        if (Hmm[a * bs + a] == 0.0) {
            Hmm[a * bs + a] = 1.0;
            unused.push_back(a);
        }
    inv_d(bs, Hmm, Hi);
    for (int a : unused)
        for (int b = 0; b < bs; b++) Hi[a * bs + b] = Hi[b * bs + a] = 0.0;
    const int nr = (int)keep.size();
    double eh = 0, hmax = 0, eb = 0, bmax = 0;
    CHECK(out.dim == nr && out.num_kf == prior.num_kf - 1, "prior-only marginalization: dim %d (expected %d)",
          out.dim, nr);
    if (out.dim != nr) return;
    std::vector<double> HiB(bs);  // H_mm^-1 b_m
    for (int a = 0; a < bs; a++) {
        HiB[a] = 0;
        for (int b = 0; b < bs; b++) HiB[a] += Hi[a * bs + b] * prior.b[m0 + b];
    }
    for (int i = 0; i < nr; i++) {
        double bref = prior.b[keep[i]];
        for (int a = 0; a < bs; a++) bref -= prior.H[keep[i] * n + m0 + a] * HiB[a];
        eb = std::fmax(eb, std::fabs(out.b[i] - bref));
        bmax = std::fmax(bmax, std::fabs(bref));
        for (int j = 0; j < nr; j++) {
            double href = prior.H[keep[i] * n + keep[j]];
            for (int a = 0; a < bs; a++)
                for (int b = 0; b < bs; b++)
                    href -= prior.H[keep[i] * n + m0 + a] * Hi[a * bs + b] * prior.H[(m0 + b) * n + keep[j]];
            eh = std::fmax(eh, std::fabs(out.H[i * nr + j] - href));
            hmax = std::fmax(hmax, std::fabs(href));
        }
    }
    std::printf("prior-only marginalization (%s bias, block %d, %d unused): |H' - Schur| %.2e (max %.2e), |b' - ref| %.2e "
                "(max %.2e)\n",
                prior.shared_bias ? "shared" : "per-KF", mi, (int)unused.size(), eh, hmax, eb, bmax);
    CHECK(eh < 1e-4 * hmax && eb < 1e-3 * bmax + 1e-3, "prior-only marginalization differs from the Schur complement");
}

static void test_marginalization()
{
    for (int shared = 0; shared <= 1; shared++)
        for (int clean = 0; clean <= 3; clean++) {  // 3: square-root marginalization
            const ViWindow w = make_vi_window(1.0 / 460, 1.0, 5);
            BaProblem P = problem_of(w, true);
            P.imu_shared_bias = shared;
            BaState st;
            std::memset(&st, 0, sizeof(st));
            std::vector<float> rho(w.rho_true);
            for (int k = 0; k < w.nkf; k++) {
                for (int i = 0; i < 9; i++) st.R[k][i] = (float)w.truth[k].R[i];
                for (int i = 0; i < 3; i++) {
                    st.t[k][i] = (float)w.truth[k].t[i];
                    st.v[k][i] = (float)w.truth[k].v[i];
                }
            }
            st.inv_depth = rho.data();
            std::vector<unsigned char> mem(4 << 20);
            VioArena arena;
            vio_arena_init(&arena, mem.data(), mem.size());
            BaOptions opt;
            ba_default_options(&opt);
            opt.max_iterations = 100;
            BaReport rep;
            ba_solve(&P, &st, &arena, &opt, &rep);
            static BaPrior prior;
            BaMargOptions mo;
            ba_marg_default_options(&mo);
            mo.clean = clean == 3 ? 0 : clean;
            mo.sqrt = clean == 3;
            BaMargReport mr;
            vio_opcount_reset();
            ba_marginalize(&P, &st, &opt, 0, &mo, &prior, &arena, &mr);
            const VioOpCount om = vio_opcount_table()[VIO_PHASE_MARGINALIZE];
            CHECK(mr.status == 0, "marginalization failed (%d)", mr.status);
            {  // gauge information, and its removal (BaMargOptions.gauge_project)
                float q[4], qp[4];
                ba_prior_gauge_info(&prior, P.gravity, q);
                static BaPrior pp;
                BaMargOptions mp = mo;
                mp.gauge_project = 1;
                BaMargReport rp;
                vio_opcount_reset();
                ba_marginalize(&P, &st, &opt, 0, &mp, &pp, &arena, &rp);
                const VioOpCount op = vio_opcount_table()[VIO_PHASE_MARGINALIZE];
                ba_prior_gauge_info(&pp, P.gravity, qp);
                double qmax = 0;
                for (int j = 0; j < 4; j++) qmax = std::fmax(qmax, std::fabs(qp[j]));
                std::printf("gauge info (%s bias, clean %d): t %.1e %.1e %.1e yaw %.1e -> projected max %.1e, c %.3f vs %.3f, "
                            "marg %.0f -> %.0f kops\n",
                            shared ? "shared" : "per-KF", clean, q[0], q[1], q[2], q[3], qmax, pp.c, prior.c,
                            (om.mul + om.add) / 1000.0, (op.mul + op.add) / 1000.0);
                CHECK(rp.status == 0 && qmax < 1e-6 && std::fabs(pp.c - prior.c) <= 1e-4 * std::fabs(prior.c) + 1e-3,
                      "gauge projection left information along the gauge");
            }
            if (clean == 3) {  // same quadratic as the information form
                static BaPrior pinfo;
                BaMargOptions m0;
                ba_marg_default_options(&m0);
                BaMargReport r0;
                ba_marginalize(&P, &st, &opt, 0, &m0, &pinfo, &arena, &r0);
                double eh = 0, hmax = 0, eb = 0, bmax = 0;
                const int n = prior.dim;
                for (int i = 0; i < n; i++) {
                    eb = std::fmax(eb, std::fabs(prior.b[i] - pinfo.b[i]));
                    bmax = std::fmax(bmax, std::fabs(pinfo.b[i]));
                    for (int j = 0; j < n; j++) {
                        eh = std::fmax(eh, std::fabs(prior.H[i * n + j] - pinfo.H[i * n + j]));
                        hmax = std::fmax(hmax, std::fabs(pinfo.H[i * n + j]));
                    }
                }
                std::printf("sqrt marginalization (%s bias): rank %d, vision rows %d, |H - H_info| %.2e (max %.2e), "
                            "|b - b_info| %.2e (max %.2e), c %.3f vs %.3f\n",
                            shared ? "shared" : "per-KF", mr.rank, mr.vision_rows, eh, hmax, eb, bmax, prior.c,
                            pinfo.c);
                CHECK(pinfo.dim == n && eh < 1e-4 * hmax && eb < 1e-3 * bmax && std::fabs(prior.c - pinfo.c) < 1e-3 * pinfo.c,
                      "sqrt marginalization differs from the information form");
            }
            for (int i = 0; i < prior.num_kf; i++) prior.kf[i]--;  // renumber for the sub-window
            const SubWindow sw = drop_first_kf(w, rho);
            BaProblem Q = P;
            Q.num_kf = w.nkf - 1;
            Q.num_points = (int)sw.host.size();
            Q.num_obs = (int)sw.okf.size();
            Q.point_host = sw.host.data();
            Q.point_x = sw.px.data();
            Q.point_y = sw.py.data();
            Q.point_obs_begin = sw.begin.data();
            Q.obs_kf = sw.okf.data();
            Q.obs_u = sw.ou.data();
            Q.obs_v = sw.ov.data();
            Q.num_imu = (int)sw.imu.size();
            Q.imu = sw.imu.data();
            Q.prior = &prior;
            // cost of the reduced problem at the full-window optimum, for two gauge keyframes
            // (the prior is defined on world-frame increments: must not depend on the gauge)
            auto restricted = [&](BaState &s2, std::vector<float> &rho2, int fixed, float pert) {
                std::memset(&s2, 0, sizeof(s2));
                rho2 = sw.rho;
                for (int k = 0; k + 1 < w.nkf; k++) {
                    std::memcpy(s2.R[k], st.R[k + 1], sizeof(float) * 9);
                    for (int i = 0; i < 3; i++) {
                        s2.t[k][i] = st.t[k + 1][i] + (k != fixed ? pert * (float)(i + 1) : 0.0f);
                        s2.v[k][i] = st.v[k + 1][i] + 2 * pert;
                        s2.ba[k][i] = st.ba[k + 1][i];
                        s2.bg[k][i] = st.bg[k + 1][i];
                    }
                }
                for (auto &r : rho2) r *= 1.0f + 5 * pert;
                s2.inv_depth = rho2.data();
            };
            float cost_at[2] = {0, 0};
            for (int g = 0; g < 2; g++) {
                BaState s2;
                std::vector<float> rho2;
                restricted(s2, rho2, 5 * g, 0.0f);
                BaOptions o2 = opt;
                o2.fixed_kf = 5 * g;
                o2.max_iterations = 0;
                BaReport r2;
                ba_solve(&Q, &s2, &arena, &o2, &r2);
                cost_at[g] = r2.initial_sse;
            }
            CHECK(std::fabs(cost_at[0] - cost_at[1]) <= 1e-5f * cost_at[0], "prior cost depends on the gauge: %g vs %g",
                  cost_at[0], cost_at[1]);
            // the same perturbation on the full window, as a yardstick for the flat directions
            double full_dp = 0;
            {
                BaState s3 = st;
                std::vector<float> rho3(rho);
                for (int k = 1; k < w.nkf; k++)
                    for (int i = 0; i < 3; i++) {
                        s3.t[k][i] += 0.01f * (float)(i + 1);
                        s3.v[k][i] += 0.02f;
                    }
                for (auto &r : rho3) r *= 1.05f;
                s3.inv_depth = rho3.data();
                BaReport r3;
                ba_solve(&P, &s3, &arena, &opt, &r3);
                for (int k = 1; k < w.nkf; k++)
                    for (int i = 0; i < 3; i++) full_dp = std::fmax(full_dp, std::fabs(s3.t[k][i] - st.t[k][i]));
            }
            for (int fixed = 0; fixed <= 5; fixed += 5) {
                BaState s2;
                std::vector<float> rho2;
                restricted(s2, rho2, fixed, 0.01f);
                BaOptions o2 = opt;
                o2.fixed_kf = fixed;
                if (const char *e = std::getenv("VIO_TEST_FTOL")) o2.function_tolerance = (float)std::atof(e);
                BaReport r2;
                ba_solve(&Q, &s2, &arena, &o2, &r2);
                double dp = 0, dr = 0;
                for (int k = 0; k + 1 < w.nkf; k++) {
                    for (int i = 0; i < 3; i++) dp = std::fmax(dp, std::fabs(s2.t[k][i] - st.t[k + 1][i]));
                    double A[9], B[9];
                    for (int i = 0; i < 9; i++) A[i] = s2.R[k][i], B[i] = st.R[k + 1][i];
                    dr = std::fmax(dr, rot_angle(A, B));
                }
                std::printf("marginalization (%s bias, clean %d, gauge KF %d): dim %d rank %d (neg %d, scaled lambda "
                            "%.1e..%.1e), %.0f kops; cost at optimum %.3f (gauge 5: %.3f), re-solve %d iters -> %.3f; "
                            "|dt| %.1e (full window: %.1e) |dR| %.1e\n",
                            shared ? "shared" : "per-KF", clean, fixed, mr.dim, mr.rank, mr.negative, mr.lambda_min,
                            mr.lambda_max, (om.mul + om.add) / 1000.0, cost_at[0], cost_at[1], r2.iterations,
                            r2.final_sse, dp, full_dp, dr);
                CHECK(r2.status == BA_CONVERGED_FUNCTION || r2.status == BA_CONVERGED_GRADIENT,
                      "re-solve with prior did not converge");
                CHECK(r2.final_sse <= cost_at[0] * (1 + 2e-5f), "full-window optimum not optimal with the prior");
                // float32 information-form prior: the weakest direction (scale / velocity / accel
                // bias, information ~20 against entries ~1e6) is at the rounding floor of the
                // Schur complement, so the re-solve may settle a few mm away along it at the
                // same cost (reports/E3.md); bounded here, quantified by the sequence test
                CHECK(dp < 0.03 && dr < 2e-4, "re-solve far from the full-window optimum");
            }
            if (clean == 0 || clean == 3) test_prior_only_marg(prior, sw.rho, [&](BaState &s2, std::vector<float> &r2) {
                restricted(s2, r2, 0, 0.0f);
            }, Q, &arena);
        }
}

// ba_prior_bias_walk against the covariance form in double: H' = (H^-1 + E Q E^T)^-1,
// b' = H' H^-1 b, for the VINS and the datasheet random walk.
static bool inv_d(int n, std::vector<double> A, std::vector<double> &Ai)  // Gauss-Jordan
{
    Ai.assign(n * n, 0.0);
    for (int i = 0; i < n; i++) Ai[i * n + i] = 1;
    for (int c = 0; c < n; c++) {
        int p = c;
        for (int r = c + 1; r < n; r++)
            if (std::fabs(A[r * n + c]) > std::fabs(A[p * n + c])) p = r;
        if (std::fabs(A[p * n + c]) < 1e-300) return false;
        for (int k = 0; k < n; k++) std::swap(A[c * n + k], A[p * n + k]), std::swap(Ai[c * n + k], Ai[p * n + k]);
        const double d = A[c * n + c];
        for (int k = 0; k < n; k++) A[c * n + k] /= d, Ai[c * n + k] /= d;
        for (int r = 0; r < n; r++) {
            if (r == c) continue;
            const double f = A[r * n + c];
            for (int k = 0; k < n; k++) A[r * n + k] -= f * A[c * n + k], Ai[r * n + k] -= f * Ai[c * n + k];
        }
    }
    return true;
}
static void test_bias_walk()
{
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> U(-1, 1);
    for (int ds = 0; ds <= 1; ds++) {
        const ImuNoise &nz = ds ? kSim : kNoise;
        static BaPrior pr;
        std::memset(&pr, 0, sizeof(pr));
        pr.num_kf = 2;
        pr.vi = 1;
        pr.shared_bias = 1;
        pr.dim = 2 * 9 + 6;
        const int n = pr.dim;
        // SPD H = J^T J with a bias block of preintegration-like size (~1e4) and poses ~1e6
        std::vector<double> J(n * n), H(n * n, 0.0), b(n);
        for (int i = 0; i < n; i++) {
            const double sc = i < 18 ? 1e3 : 1e2;
            for (int k = 0; k < n; k++) J[k * n + i] = sc * (U(rng) + (k == i ? 3.0 : 0.0));
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int k = 0; k < n; k++) H[i * n + j] += J[k * n + i] * J[k * n + j];
        for (int i = 0; i < n; i++) b[i] = 1e3 * U(rng);
        for (int i = 0; i < n * n; i++) pr.H[i] = (float)H[i];
        for (int i = 0; i < n; i++) pr.b[i] = (float)b[i];
        pr.c = 100.0f;
        const double dt = 0.25;
        {
            static unsigned char wmem[64 << 10];
            VioArena wa;
            vio_arena_init(&wa, wmem, sizeof(wmem));
            CHECK(ba_prior_bias_walk(&pr, (float)dt, nz.acc_w, nz.gyr_w, &wa) == 0, "bias walk failed");
            CHECK(wa.used == 0, "bias walk did not release its scratch");
        }
        std::vector<double> Hi, C, Hn;
        inv_d(n, H, Hi);
        C = Hi;
        for (int a = 0; a < 6; a++)
            C[(18 + a) * n + 18 + a] += (a < 3 ? nz.acc_w * nz.acc_w : nz.gyr_w * nz.gyr_w) * dt;
        inv_d(n, C, Hn);
        double eh = 0, hmax = 0, eb = 0, bmax = 0;
        for (int i = 0; i < n; i++) {
            double bn = 0;
            for (int j = 0; j < n; j++) {
                double hb = 0;
                for (int k = 0; k < n; k++) hb += Hi[j * n + k] * b[k];
                bn += Hn[i * n + j] * hb;
                eh = std::fmax(eh, std::fabs(pr.H[i * n + j] - Hn[i * n + j]));
                hmax = std::fmax(hmax, std::fabs(Hn[i * n + j]));
            }
            eb = std::fmax(eb, std::fabs(pr.b[i] - bn));
            bmax = std::fmax(bmax, std::fabs(bn));
        }
        double hdiff = 0;  // size of the change itself
        for (int i = 0; i < n * n; i++) hdiff = std::fmax(hdiff, std::fabs(Hn[i] - H[i]));
        std::printf("bias walk (%s): |H' - ref| %.2e (max %.2e, change %.2e), |b' - ref| %.2e (max %.2e)\n",
                    ds ? "datasheet" : "VINS noise", eh, hmax, hdiff, eb, bmax);
        CHECK(eh < 1e-5 * hmax && eb < 1e-4 * bmax, "bias walk deviates from the covariance form");
    }
    // square-root form: R (bias first), compared with the same covariance-form reference
    for (int ds = 0; ds <= 1; ds++) {
        const ImuNoise &nz = ds ? kSim : kNoise;
        static BaPrior pr;
        std::memset(&pr, 0, sizeof(pr));
        pr.num_kf = 2;
        pr.vi = 1;
        pr.shared_bias = 1;
        pr.dim = 2 * 9 + 6;
        pr.has_sqrt = 1;
        const int n = pr.dim;
        auto info = [&](int sq) { return sq < 6 ? 18 + sq : sq - 6; };
        for (int a = 0; a < n; a++) {
            for (int k = a; k < n; k++) pr.R[a * n + k] = (float)((a < 6 ? 1e2 : 1e3) * (U(rng) + (k == a ? 3.0 : 0.0)));
            pr.r[a] = (float)(10.0 * U(rng));
        }
        std::vector<double> H(n * n, 0.0), b(n, 0.0);
        for (int i2 = 0; i2 < n; i2++) {
            for (int k = 0; k < n; k++) b[info(i2)] += (double)pr.R[k * n + i2] * pr.r[k];
            for (int j2 = 0; j2 < n; j2++)
                for (int k = 0; k < n; k++) H[info(i2) * n + info(j2)] += (double)pr.R[k * n + i2] * pr.R[k * n + j2];
        }
        const double dt = 0.25;
        {
            static unsigned char wmem[64 << 10];
            VioArena wa;
            vio_arena_init(&wa, wmem, sizeof(wmem));
            CHECK(ba_prior_bias_walk(&pr, (float)dt, nz.acc_w, nz.gyr_w, &wa) == 0, "bias walk failed");
            CHECK(wa.used == 0, "bias walk did not release its scratch");
        }
        std::vector<double> Hi, Cv, Hn;
        inv_d(n, H, Hi);
        Cv = Hi;
        for (int a = 0; a < 6; a++)
            Cv[(18 + a) * n + 18 + a] += (a < 3 ? nz.acc_w * nz.acc_w : nz.gyr_w * nz.gyr_w) * dt;
        inv_d(n, Cv, Hn);
        double eh = 0, hmax = 0, eb = 0, bmax = 0;
        for (int i2 = 0; i2 < n; i2++) {
            double bn = 0;
            for (int j2 = 0; j2 < n; j2++) {
                double hb = 0;
                for (int k = 0; k < n; k++) hb += Hi[j2 * n + k] * b[k];
                bn += Hn[i2 * n + j2] * hb;
                eh = std::fmax(eh, std::fabs(pr.H[i2 * n + j2] - Hn[i2 * n + j2]));
                hmax = std::fmax(hmax, std::fabs(Hn[i2 * n + j2]));
            }
            eb = std::fmax(eb, std::fabs(pr.b[i2] - bn));
            bmax = std::fmax(bmax, std::fabs(bn));
        }
        std::printf("bias walk sqrt (%s): |H' - ref| %.2e (max %.2e), |b' - ref| %.2e (max %.2e)\n",
                    ds ? "datasheet" : "VINS noise", eh, hmax, eb, bmax);
        CHECK(eh < 1e-5 * hmax && eb < 1e-4 * bmax, "sqrt bias walk deviates from the covariance form");
        // ba_prior_finite: the prior above is usable; one inf / NaN anywhere it is read is not
        CHECK(ba_prior_finite(&pr), "finite prior reported non-finite");
        const float bad[2] = {INFINITY, NAN};
        for (float x : bad) {
            static BaPrior q;
            q = pr;
            q.R[n * n - 1] = x;
            CHECK(!ba_prior_finite(&q), "non-finite R not detected");
            q = pr;
            q.c = x;
            CHECK(!ba_prior_finite(&q), "non-finite c not detected");
            q = pr;
            q.b[n / 2] = x;
            CHECK(!ba_prior_finite(&q), "non-finite b not detected");
        }
    }
}

// ---- 6. sliding window over a synthetic sequence -----------------------------------------
struct SeqCfg {
    const char *name;
    int prior;   // 0: no marginalization (information of the oldest keyframe dropped)
    int clean;   // BaMargOptions.clean; 3 = square-root marginalization (BaMargOptions.sqrt)
    int shared;  // BaProblem.imu_shared_bias
    ImuNoise est;
    int rehost = 0;  // points hosted in the marginalized keyframe: 0 VINS (marginalized, then
                     // re-hosted with their remaining observations: those count twice),
                     // 1 marginalized and dropped, 2 surviving points are not marginalized
                     // but re-hosted (only their observation in the dropped keyframe is lost)
    int free_gauge = 0;  // BaOptions.free_gauge once a prior exists
};
struct SeqStats {
    double pos_rmse = 0, pos_max = 0, pos_end = 0, rot_rmse = 0, vel_rmse = 0, ba_end = 0, bg_end = 0;
    double newest_pos_rmse = 0, iters = 0, ba_kops = 0, marg_kops = 0;
    int windows = 0, nonconv = 0, ldlt_fail = 0, marg_fail = 0;
};
struct SeqPoint {
    std::vector<int> kf;  // observing keyframes, increasing (first = original host)
    std::vector<float> u, v;
    double Xw[3];         // truth
    bool has_est = false;
    bool dead = false;  // marginalized with its host (no_rehost)
    double Xe[3];         // estimate (world)
    float depth_init;     // initial depth along the first host's ray (truth x noise)
};
static void body_from_cam(const float *Rcw, const float *tcw, const double *Rbc, const double *pbc, double *Rwb,
                          double *pwb)
{
    double Rwc[9], pwc[3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) Rwc[3 * i + j] = Rcw[3 * j + i];
    for (int i = 0; i < 3; i++) pwc[i] = -(Rwc[3 * i] * tcw[0] + Rwc[3 * i + 1] * tcw[1] + Rwc[3 * i + 2] * tcw[2]);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            Rwb[3 * i + j] = Rwc[3 * i] * Rbc[3 * j] + Rwc[3 * i + 1] * Rbc[3 * j + 1] + Rwc[3 * i + 2] * Rbc[3 * j + 2];
    double rp[3];
    imu::mv(Rwb, pbc, rp);
    for (int i = 0; i < 3; i++) pwb[i] = pwc[i] - rp[i];
}

static SeqStats run_sequence(const SeqCfg &cfg, double duration, unsigned seed)
{
    SeqStats st;
    double Rbc[9], pbc[3];
    make_extrinsic(Rbc, pbc);
    const double t0 = 4.0, dkf = 0.25;
    const int W = 11, nk = (int)std::lround(duration / dkf) + 1, ppk = 15;
    std::vector<KfD> truth;
    for (int k = 0; k < nk; k++) truth.push_back(kf_at(t0 + k * dkf, Rbc, pbc, kBa, kBg));
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-1, 1);
    std::normal_distribution<double> N(0, 1);
    const double pix = 1.0 / 460;
    // landmarks: ppk new points per keyframe, seen by up to 7 following keyframes
    std::vector<SeqPoint> pts;
    for (int h = 0; h < nk; h++)
        for (int q = 0; q < ppk; q++) {
            SeqPoint sp;
            const double depth = 2 + 3 * (U(rng) + 1) * 0.5, bx = 0.5 * U(rng), by = 0.4 * U(rng);
            const KfD &H = truth[h];
            const double Xc[3] = {bx * depth, by * depth, depth};
            for (int i = 0; i < 3; i++)
                sp.Xw[i] = H.R[i] * (Xc[0] - H.t[0]) + H.R[3 + i] * (Xc[1] - H.t[1]) + H.R[6 + i] * (Xc[2] - H.t[2]);
            sp.kf.push_back(h);
            sp.u.push_back((float)(bx + pix * N(rng)));
            sp.v.push_back((float)(by + pix * N(rng)));
            for (int t = h + 1; t < nk && t <= h + 7; t++) {
                const KfD &C = truth[t];
                double X[3];
                imu::mv(C.R, sp.Xw, X);
                for (int i = 0; i < 3; i++) X[i] += C.t[i];
                if (X[2] < 0.5 || std::fabs(X[0] / X[2]) > 0.8 || std::fabs(X[1] / X[2]) > 0.6) continue;
                sp.kf.push_back(t);
                sp.u.push_back((float)(X[0] / X[2] + pix * N(rng)));
                sp.v.push_back((float)(X[1] / X[2] + pix * N(rng)));
            }
            sp.depth_init = (float)(depth * (1 + 0.1 * U(rng)));
            if (sp.kf.size() > 1) pts.push_back(sp);
        }
    // estimates
    std::vector<float> eR(9 * nk), et(3 * nk), ev(3 * nk), eba(3 * nk, 0.0f), ebg(3 * nk, 0.0f);
    for (int k = 0; k < W; k++) {  // initialization: perturbed truth, keyframe 0 exact (gauge)
        double R[9];
        std::memcpy(R, truth[k].R, sizeof(R));
        double t[3] = {truth[k].t[0], truth[k].t[1], truth[k].t[2]};
        if (k > 0) {
            const double dw[3] = {0.005 * U(rng), 0.005 * U(rng), 0.005 * U(rng)};
            double E[9];
            imu::so3_exp(dw, E);
            imu::mm(E, truth[k].R, R);
            for (int i = 0; i < 3; i++) t[i] += 0.02 * U(rng);
        }
        for (int i = 0; i < 9; i++) eR[9 * k + i] = (float)R[i];
        for (int i = 0; i < 3; i++) {
            et[3 * k + i] = (float)t[i];
            ev[3 * k + i] = (float)(truth[k].v[i] + 0.05 * U(rng));
        }
    }
    // IMU factors between consecutive keyframes, preintegrated with the bias estimate at the
    // time the later keyframe is created (zero for the initial window)
    std::vector<ImuFactor> imu(nk);
    const ImuNoise saved = kNoise;
    kNoise = cfg.est;
    auto make_imu = [&](int k) {  // factor (k, k+1)
        PreD tmp;
        float ba[3], bg[3];
        double dba[3], dbg[3];
        for (int i = 0; i < 3; i++) ba[i] = eba[3 * k + i], bg[i] = ebg[3 * k + i], dba[i] = ba[i], dbg[i] = bg[i];
        imu[k].kf_i = k;
        imu[k].kf_j = k + 1;
        integrate(t0 + k * dkf, dkf, dba, dbg, tmp, &imu[k].pre, 1.0, seed * 1000 + k);
        imu_preint_finalize(&imu[k].pre);
    };
    for (int k = 0; k + 1 < W; k++) make_imu(k);
    static BaPrior prior, next_prior;  // kf[] hold global keyframe ids between windows
    prior.num_kf = 0;
    std::vector<unsigned char> mem(4 << 20);
    double se_pos = 0, se_rot = 0, se_vel = 0, se_new = 0;
    int nfinal = 0;
    auto kf_err = [&](int k, double &dp, double &dr, double &dv) {
        double c_est[3], c_true[3], R[9];
        for (int i = 0; i < 9; i++) R[i] = eR[9 * k + i];
        for (int i = 0; i < 3; i++) {
            c_est[i] = -(R[i] * et[3 * k] + R[3 + i] * et[3 * k + 1] + R[6 + i] * et[3 * k + 2]);
            c_true[i] = -(truth[k].R[i] * truth[k].t[0] + truth[k].R[3 + i] * truth[k].t[1] +
                          truth[k].R[6 + i] * truth[k].t[2]);
        }
        dp = std::sqrt((c_est[0] - c_true[0]) * (c_est[0] - c_true[0]) + (c_est[1] - c_true[1]) * (c_est[1] - c_true[1]) +
                       (c_est[2] - c_true[2]) * (c_est[2] - c_true[2]));
        dr = rot_angle(R, truth[k].R);
        dv = std::sqrt((ev[3 * k] - truth[k].v[0]) * (ev[3 * k] - truth[k].v[0]) +
                       (ev[3 * k + 1] - truth[k].v[1]) * (ev[3 * k + 1] - truth[k].v[1]) +
                       (ev[3 * k + 2] - truth[k].v[2]) * (ev[3 * k + 2] - truth[k].v[2]));
    };
    auto finalize_kf = [&](int k) {
        double dp, dr, dv;
        kf_err(k, dp, dr, dv);
        se_pos += dp * dp, se_rot += dr * dr, se_vel += dv * dv;
        st.pos_max = std::fmax(st.pos_max, dp);
        st.pos_end = dp;
        nfinal++;
    };
    for (int a = 0; a + W <= nk; a++) {
        // ---- problem of window [a, a + W)
        std::vector<uint8_t> host, okf;
        std::vector<float> px, py, ou, ov, rho;
        std::vector<int32_t> begin(1, 0);
        std::vector<int> pidx;
        for (size_t p = 0; p < pts.size(); p++) {
            const SeqPoint &sp = pts[p];
            if (sp.dead) continue;
            int first = -1, cnt = 0;
            for (size_t o = 0; o < sp.kf.size(); o++)
                if (sp.kf[o] >= a && sp.kf[o] < a + W) {
                    if (first < 0) first = (int)o;
                    cnt++;
                }
            if (cnt < 2) continue;
            const int h = sp.kf[first];
            float r;
            if (sp.has_est) {  // re-hosted: inverse depth from the estimated point
                double X[3];
                for (int i = 0; i < 3; i++)
                    X[i] = eR[9 * h + 3 * i] * sp.Xe[0] + eR[9 * h + 3 * i + 1] * sp.Xe[1] + eR[9 * h + 3 * i + 2] * sp.Xe[2] +
                           et[3 * h + i];
                r = X[2] > 0.1 ? (float)(1.0 / X[2]) : 0.5f;
            } else {
                r = 1.0f / sp.depth_init;
            }
            host.push_back((uint8_t)(h - a));
            px.push_back(sp.u[first]);
            py.push_back(sp.v[first]);
            rho.push_back(r);
            for (size_t o = first + 1; o < sp.kf.size(); o++) {
                if (sp.kf[o] >= a + W) break;
                okf.push_back((uint8_t)(sp.kf[o] - a));
                ou.push_back(sp.u[o]);
                ov.push_back(sp.v[o]);
            }
            begin.push_back((int32_t)okf.size());
            pidx.push_back((int)p);
        }
        std::vector<ImuFactor> wimu;
        for (int k = a; k + 1 < a + W; k++) {
            ImuFactor f = imu[k];
            f.kf_i -= a, f.kf_j -= a;
            wimu.push_back(f);
        }
        BaProblem P;
        std::memset(&P, 0, sizeof(P));
        P.num_kf = W;
        P.num_points = (int)host.size();
        P.num_obs = (int)okf.size();
        P.point_host = host.data();
        P.point_x = px.data();
        P.point_y = py.data();
        P.point_obs_begin = begin.data();
        P.obs_kf = okf.data();
        P.obs_u = ou.data();
        P.obs_v = ov.data();
        P.num_imu = (int)wimu.size();
        P.imu = wimu.data();
        for (int i = 0; i < 3; i++) P.gravity[i] = (float)kG[i];
        for (int i = 0; i < 9; i++) P.R_bc[i] = (float)Rbc[i];
        for (int i = 0; i < 3; i++) P.p_bc[i] = (float)pbc[i];
        P.vision_weight = 460.0f / 1.5f;
        P.imu_shared_bias = cfg.shared;
        if (cfg.prior && prior.num_kf > 0) {
            for (int i = 0; i < prior.num_kf; i++) prior.kf[i] -= a;  // global -> window
            P.prior = &prior;
        }
        BaState S;
        std::memset(&S, 0, sizeof(S));
        for (int k = 0; k < W; k++) {
            std::memcpy(S.R[k], &eR[9 * (a + k)], sizeof(float) * 9);
            std::memcpy(S.t[k], &et[3 * (a + k)], sizeof(float) * 3);
            std::memcpy(S.v[k], &ev[3 * (a + k)], sizeof(float) * 3);
            std::memcpy(S.ba[k], &eba[3 * (a + k)], sizeof(float) * 3);
            std::memcpy(S.bg[k], &ebg[3 * (a + k)], sizeof(float) * 3);
        }
        S.inv_depth = rho.data();
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        opt.max_iterations = 30;
        opt.free_gauge = P.prior ? cfg.free_gauge : 0;
        BaReport rep;
        vio_opcount_reset();
        double dbg_p0 = 0, dbg_r0 = 0, dbg_v0 = 0;
        if (std::getenv("VIO_TEST_GAUGE_DEBUG")) kf_err(a, dbg_p0, dbg_r0, dbg_v0);
        float dbg_t0[3];
        std::memcpy(dbg_t0, S.t[0], sizeof(dbg_t0));
        float dbg_R0[9];
        std::memcpy(dbg_R0, S.R[0], sizeof(dbg_R0));
        ba_solve(&P, &S, &arena, &opt, &rep);
        if (std::getenv("VIO_TEST_GAUGE_DEBUG")) {
            double c0[3], c1[3];
            for (int i = 0; i < 3; i++) {
                c0[i] = -(dbg_R0[i] * dbg_t0[0] + dbg_R0[3 + i] * dbg_t0[1] + dbg_R0[6 + i] * dbg_t0[2]);
                c1[i] = -(S.R[0][i] * S.t[0][0] + S.R[0][3 + i] * S.t[0][1] + S.R[0][6 + i] * S.t[0][2]);
            }
            double Rd[9];
            for (int i = 0; i < 9; i++) Rd[i] = S.R[0][i];
            double R0d[9];
            for (int i = 0; i < 9; i++) R0d[i] = dbg_R0[i];
            std::printf("  win %3d %-12s kf0 err before p %.4f r %.5f | kf0 move |dc| %.2e dR %.2e | status %d it %d ldlt %d sse %.1f\n", a,
                        cfg.name, dbg_p0, dbg_r0,
                        std::sqrt((c1[0] - c0[0]) * (c1[0] - c0[0]) + (c1[1] - c0[1]) * (c1[1] - c0[1]) +
                                  (c1[2] - c0[2]) * (c1[2] - c0[2])),
                        rot_angle(Rd, R0d), rep.status, rep.iterations, rep.ldlt_failures, rep.final_sse);
        }
        double ops = 0;
        for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_PRIOR; ph++)
            ops += (double)(vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add);
        st.ba_kops += ops / 1000;
        st.windows++;
        st.iters += rep.iterations;
        st.ldlt_fail += rep.ldlt_failures;
        st.nonconv += (rep.status == BA_CONVERGED_FUNCTION || rep.status == BA_CONVERGED_GRADIENT) ? 0 : 1;
        for (int k = 0; k < W; k++) {
            std::memcpy(&eR[9 * (a + k)], S.R[k], sizeof(float) * 9);
            std::memcpy(&et[3 * (a + k)], S.t[k], sizeof(float) * 3);
            std::memcpy(&ev[3 * (a + k)], S.v[k], sizeof(float) * 3);
            std::memcpy(&eba[3 * (a + k)], S.ba[k], sizeof(float) * 3);
            std::memcpy(&ebg[3 * (a + k)], S.bg[k], sizeof(float) * 3);
        }
        for (size_t q = 0; q < pidx.size(); q++) {  // estimated world points
            SeqPoint &sp = pts[pidx[q]];
            const int h = a + host[q];
            const double d = 1.0 / std::fmax(rho[q], 1e-3f);
            const double Xc[3] = {px[q] * d, py[q] * d, d};
            for (int i = 0; i < 3; i++)
                sp.Xe[i] = eR[9 * h + i] * (Xc[0] - et[3 * h]) + eR[9 * h + 3 + i] * (Xc[1] - et[3 * h + 1]) +
                           eR[9 * h + 6 + i] * (Xc[2] - et[3 * h + 2]);
            sp.has_est = true;
        }
        {
            double dp, dr, dv;
            kf_err(a + W - 1, dp, dr, dv);
            se_new += dp * dp;
        }
        if (a + W == nk) {  // last window: everything is final
            for (int k = a; k < nk; k++) finalize_kf(k);
            break;
        }
        // ---- marginalize the oldest keyframe, slide
        if (cfg.prior) {
            // the prior must be in window numbering for ba_marginalize, as in P
            BaMargOptions mo;
            ba_marg_default_options(&mo);
            mo.clean = cfg.clean == 3 ? 0 : cfg.clean;
            mo.sqrt = cfg.clean == 3;
            BaMargReport mr;
            vio_opcount_reset();
            // rehost 2: points that will be re-hosted in the next window stay out of the prior
            std::vector<uint8_t> mh, mk;
            std::vector<float> mx, my, mu, mv, mr_;
            std::vector<int32_t> mb(1, 0);
            BaProblem PM = P;
            if (cfg.rehost == 2) {
                for (size_t q = 0; q < pidx.size(); q++) {
                    const SeqPoint &sp = pts[pidx[q]];
                    int next = 0;
                    for (int kk : sp.kf) next += (kk > a && kk <= a + W) ? 1 : 0;
                    if (host[q] == 0 && next >= 2) continue;  // survives
                    mh.push_back(host[q]);
                    mx.push_back(px[q]);
                    my.push_back(py[q]);
                    mr_.push_back(S.inv_depth[q]);
                    for (int o = begin[q]; o < begin[q + 1]; o++) {
                        mk.push_back(okf[o]);
                        mu.push_back(ou[o]);
                        mv.push_back(ov[o]);
                    }
                    mb.push_back((int32_t)mk.size());
                }
                PM.num_points = (int)mh.size();
                PM.num_obs = (int)mk.size();
                PM.point_host = mh.data();
                PM.point_x = mx.data();
                PM.point_y = my.data();
                PM.point_obs_begin = mb.data();
                PM.obs_kf = mk.data();
                PM.obs_u = mu.data();
                PM.obs_v = mv.data();
            }
            BaState SM = S;
            if (cfg.rehost == 2) SM.inv_depth = mr_.data();
            ba_marginalize(&PM, &SM, &opt, 0, &mo, &next_prior, &arena, &mr);
            st.marg_kops += (double)(vio_opcount_table()[VIO_PHASE_MARGINALIZE].mul +
                                     vio_opcount_table()[VIO_PHASE_MARGINALIZE].add) / 1000;
            if (mr.status != 0) {
                st.marg_fail++;
                next_prior.num_kf = 0;
            }
            for (int i = 0; i < next_prior.num_kf; i++) next_prior.kf[i] += a;  // window -> global
            if (cfg.shared) ba_prior_bias_walk(&next_prior, (float)dkf, cfg.est.acc_w, cfg.est.gyr_w, &arena);
            std::memcpy(&prior, &next_prior, sizeof(BaPrior));
        }
        if (cfg.rehost == 1 && cfg.prior)
            for (size_t q = 0; q < pidx.size(); q++)
                if (host[q] == 0) pts[pidx[q]].dead = true;
        finalize_kf(a);
        // ---- new keyframe a + W: IMU factor with the current bias, state by IMU propagation
        const int j = a + W, i0 = j - 1;
        make_imu(i0);
        const ImuPreint &pre = imu[i0].pre;
        double Rwb[9], pwb[3], Rj[9], pj[3], vj[3];
        body_from_cam(&eR[9 * i0], &et[3 * i0], Rbc, pbc, Rwb, pwb);
        double dR[9], dv[3], dp[3], Rdv[3], Rdp[3];
        for (int q = 0; q < 9; q++) dR[q] = pre.dR[q];
        for (int q = 0; q < 3; q++) dv[q] = pre.dv[q], dp[q] = pre.dp[q];
        imu::mm(Rwb, dR, Rj);
        imu::mv(Rwb, dv, Rdv);
        imu::mv(Rwb, dp, Rdp);
        const double T = pre.dt;
        for (int q = 0; q < 3; q++) {
            vj[q] = ev[3 * i0 + q] - kG[q] * T + Rdv[q];
            pj[q] = pwb[q] + ev[3 * i0 + q] * T - 0.5 * kG[q] * T * T + Rdp[q];
        }
        double Rcw[9], tcw[3];
        cam_from_body(Rj, pj, Rbc, pbc, Rcw, tcw);
        for (int q = 0; q < 9; q++) eR[9 * j + q] = (float)Rcw[q];
        for (int q = 0; q < 3; q++) {
            et[3 * j + q] = (float)tcw[q];
            ev[3 * j + q] = (float)vj[q];
            eba[3 * j + q] = eba[3 * i0 + q];
            ebg[3 * j + q] = ebg[3 * i0 + q];
        }
    }
    kNoise = saved;
    st.pos_rmse = std::sqrt(se_pos / nfinal);
    st.rot_rmse = std::sqrt(se_rot / nfinal);
    st.vel_rmse = std::sqrt(se_vel / nfinal);
    st.newest_pos_rmse = std::sqrt(se_new / st.windows);
    for (int i = 0; i < 3; i++) {
        st.ba_end = std::fmax(st.ba_end, std::fabs(eba[3 * (nk - 1) + i] - kBa[i]));
        st.bg_end = std::fmax(st.bg_end, std::fabs(ebg[3 * (nk - 1) + i] - kBg[i]));
    }
    st.iters /= st.windows;
    st.ba_kops /= st.windows;
    if (st.windows > 1) st.marg_kops /= (st.windows - 1);
    return st;
}

static void test_sliding_window()
{
    double duration = 15.0;
    int seeds = 1;
    if (const char *e = std::getenv("VIO_TEST_SEQ_SECONDS")) duration = std::atof(e);
    if (const char *e = std::getenv("VIO_TEST_SEQ_SEEDS")) seeds = std::atoi(e);
    const SeqCfg cfgs[] = {
        {"no prior", 0, 0, 1, kNoise},
        {"prior raw", 1, 0, 1, kNoise},
        {"prior eigen-clean", 1, 1, 1, kNoise},
        {"prior LDL-clean", 1, 2, 1, kNoise},
        {"prior sqrt", 1, 3, 1, kNoise},
        {"prior sqrt, datasheet", 1, 3, 1, kSim},
        {"prior sqrt, per-KF bias", 1, 3, 0, kNoise},
        {"prior sqrt, free gauge", 1, 3, 1, kNoise, 0, 1},
        {"prior eigen-clean, free gauge", 1, 1, 1, kNoise, 0, 1},
        {"prior sqrt, 4-DoF gauge", 1, 3, 1, kNoise, 0, 2},
        {"prior eigen-clean, 4-DoF gauge", 1, 1, 1, kNoise, 0, 2},
        {"prior raw, 4-DoF gauge", 1, 0, 1, kNoise, 0, 2},
        {"prior LDL-clean, drop hosted", 1, 2, 1, kNoise, 1},
        {"prior raw, datasheet", 1, 0, 1, kSim},
        {"prior raw, per-KF bias", 1, 0, 0, kNoise},
        {"prior raw, drop hosted", 1, 0, 1, kNoise, 1},
        {"prior raw, re-host unmarg.", 1, 0, 1, kNoise, 2},
        {"prior raw, datasheet, drop", 1, 0, 1, kSim, 1},
        {"prior raw, datasheet, unmarg.", 1, 0, 1, kSim, 2},
    };
    const int nc = (int)(sizeof(cfgs) / sizeof(cfgs[0]));
    std::vector<SeqStats> mean(nc);
    const char *only = std::getenv("VIO_TEST_SEQ_ONLY");  // run only configs whose name contains it
    for (int c = 0; c < nc; c++) {
        if (only && !std::strstr(cfgs[c].name, only)) continue;
        SeqStats m;
        for (int sd = 0; sd < seeds; sd++) {
            const SeqStats r = run_sequence(cfgs[c], duration, 300 + sd);
            m.pos_rmse += r.pos_rmse / seeds;
            m.pos_max = std::fmax(m.pos_max, r.pos_max);
            m.pos_end += r.pos_end / seeds;
            m.rot_rmse += r.rot_rmse / seeds;
            m.vel_rmse += r.vel_rmse / seeds;
            m.newest_pos_rmse += r.newest_pos_rmse / seeds;
            m.ba_end += r.ba_end / seeds;
            m.bg_end += r.bg_end / seeds;
            m.iters += r.iters / seeds;
            m.ba_kops += r.ba_kops / seeds;
            m.marg_kops += r.marg_kops / seeds;
            m.windows += r.windows;
            m.nonconv += r.nonconv;
            m.ldlt_fail += r.ldlt_fail;
            m.marg_fail += r.marg_fail;
        }
        mean[c] = m;
        std::printf("sequence %4.0f s x %d seeds, %-24s: pos RMSE %.3f m (max %.3f, end %.3f, newest %.3f), rot %.4f rad, "
                    "vel %.3f m/s, end |ba| %.3f |bg| %.4f; iters %.1f, nonconv %d/%d, LDLT fail %d, marg fail %d",
                    duration, seeds, cfgs[c].name, m.pos_rmse, m.pos_max, m.pos_end, m.newest_pos_rmse, m.rot_rmse,
                    m.vel_rmse, m.ba_end, m.bg_end, m.iters, m.nonconv, m.windows, m.ldlt_fail, m.marg_fail);
        if (vio_opcount_enabled()) std::printf(", BA %.0f kops/window, marg %.0f kops", m.ba_kops, m.marg_kops);
        std::printf("\n");
    }
    if (only) return;
    CHECK(mean[1].pos_rmse < mean[0].pos_rmse, "marginalization prior does not improve the trajectory");
    CHECK(mean[1].marg_fail == 0 && mean[2].marg_fail == 0, "marginalization failed in the sequence");
}

// ba_estimate_ops in visual-inertial mode must match the op-count build exactly (no point
// at its bound, no LDL^T failure, no gradient stop: three full passes from a perturbed
// start). Layouts, gauge keyframe, Huber, vision weight and reuse are varied.
static void test_vi_opmodel()
{
    if (!vio_opcount_enabled()) return;
    const ViWindow w = make_vi_window(1.0 / 460, 1.0, 7);
    int checked = 0, bad = 0, exact = 0;
    for (int shared = 0; shared <= 1; shared++)
        for (int dense = 0; dense <= 1; dense++)
            for (int fixed = 0; fixed <= 10; fixed += 5)
              for (int fg = 0; fg <= 2; fg++)
                for (int hub = 0; hub <= 1; hub++)
                    for (int reuse = 0; reuse <= 1; reuse++)
                        for (int weighted = 0; weighted <= 1; weighted++) {
                            BaProblem P = problem_of(w, true);
                            P.imu_shared_bias = shared;
                            P.vision_weight = weighted ? 460.0f / 1.5f : 0.0f;
                            BaState st;
                            std::memset(&st, 0, sizeof(st));
                            std::vector<float> rho(w.rho_true);
                            for (int k = 0; k < w.nkf; k++) {
                                for (int i = 0; i < 9; i++) st.R[k][i] = (float)w.truth[k].R[i];
                                for (int i = 0; i < 3; i++) {
                                    st.t[k][i] = (float)w.truth[k].t[i] + (k != fixed ? 0.02f * (i + 1) : 0.0f);
                                    st.v[k][i] = (float)w.truth[k].v[i] + 0.05f;
                                }
                            }
                            st.inv_depth = rho.data();
                            std::vector<unsigned char> mem(1 << 20);
                            VioArena arena;
                            vio_arena_init(&arena, mem.data(), mem.size());
                            BaOptions opt;
                            ba_default_options(&opt);
                            opt.max_iterations = 3;
                            opt.fixed_kf = fixed;
                            opt.free_gauge = fg;
                            opt.vi_dense = dense;
                            opt.huber_delta = hub ? 1.5f / 460.0f : 0.0f;
                            opt.reuse_linearization = reuse;
                            opt.model_stop = 0;
                            opt.function_tolerance = 0.0f;
                            BaReport rep;
                            vio_opcount_reset();
                            ba_solve(&P, &st, &arena, &opt, &rep);
                            unsigned long long meas = 0;
                            for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_PRIOR; ph++)
                                meas += vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add;
                            checked++;
                            // exact; an upper bound when points were clamped (active bound skips work) or
                            // an LDL^T stopped at a non-positive pivot (4-DoF gauge penalty + reuse, once)
                            const bool ok = rep.clamped || rep.ldlt_failures ? meas <= rep.est_ops : meas == rep.est_ops;
                            exact += (meas == rep.est_ops) ? 1 : 0;
                            if (!ok || rep.status < 0) {
                                bad++;
                                std::printf("   op model: shared %d dense %d fixed %d gauge %d huber %d reuse %d weighted %d: "
                                            "est %lu measured %llu (status %d, iters %d, accepted %d, linearizations %d, ldlt fail %d, clamped %d)\n",
                                            shared, dense, fixed, fg, hub, reuse, weighted, rep.est_ops, meas, rep.status,
                                            rep.iterations, rep.successful, rep.linearizations, rep.ldlt_failures, rep.clamped);
                            }
                        }
    // with a marginalization prior: window without its first keyframe (test 5 setup)
    {
        BaProblem P = problem_of(w, true);
        for (int shared = 0; shared <= 1; shared++) {
            P.imu_shared_bias = shared;
            BaState st;
            std::memset(&st, 0, sizeof(st));
            std::vector<float> rho(w.rho_true);
            for (int k = 0; k < w.nkf; k++) {
                for (int i = 0; i < 9; i++) st.R[k][i] = (float)w.truth[k].R[i];
                for (int i = 0; i < 3; i++) st.t[k][i] = (float)w.truth[k].t[i], st.v[k][i] = (float)w.truth[k].v[i];
            }
            st.inv_depth = rho.data();
            std::vector<unsigned char> mem(4 << 20);
            VioArena arena;
            vio_arena_init(&arena, mem.data(), mem.size());
            BaOptions opt;
            ba_default_options(&opt);
            BaReport rep;
            ba_solve(&P, &st, &arena, &opt, &rep);
            static BaPrior prior;
            BaMargOptions mo;
            ba_marg_default_options(&mo);
            BaMargReport mr;
            ba_marginalize(&P, &st, &opt, 0, &mo, &prior, &arena, &mr);
            for (int i = 0; i < prior.num_kf; i++) prior.kf[i]--;
            const SubWindow sw = drop_first_kf(w, rho);
            BaProblem Q = P;
            Q.num_kf = w.nkf - 1;
            Q.num_points = (int)sw.host.size();
            Q.num_obs = (int)sw.okf.size();
            Q.point_host = sw.host.data();
            Q.point_x = sw.px.data();
            Q.point_y = sw.py.data();
            Q.point_obs_begin = sw.begin.data();
            Q.obs_kf = sw.okf.data();
            Q.obs_u = sw.ou.data();
            Q.obs_v = sw.ov.data();
            Q.num_imu = (int)sw.imu.size();
            Q.imu = sw.imu.data();
            Q.prior = &prior;
            for (int dense = 0; dense <= 1; dense++)
                for (int fixed = 0; fixed <= 9; fixed += 9)
                  for (int fg = 0; fg <= 2; fg++)
                    for (int reuse = 0; reuse <= 1; reuse++) {
                        BaState s2;
                        std::memset(&s2, 0, sizeof(s2));
                        std::vector<float> rho2(sw.rho);
                        for (int k = 0; k + 1 < w.nkf; k++) {
                            std::memcpy(s2.R[k], st.R[k + 1], sizeof(float) * 9);
                            for (int i = 0; i < 3; i++) {
                                s2.t[k][i] = st.t[k + 1][i] + (k != fixed ? 0.01f * (i + 1) : 0.0f);
                                s2.v[k][i] = st.v[k + 1][i] + 0.02f;
                                s2.ba[k][i] = st.ba[k + 1][i];
                                s2.bg[k][i] = st.bg[k + 1][i];
                            }
                        }
                        s2.inv_depth = rho2.data();
                        BaOptions o2;
                        ba_default_options(&o2);
                        o2.max_iterations = 3;
                        o2.fixed_kf = fixed;
                        o2.free_gauge = fg;
                        o2.vi_dense = dense;
                        o2.reuse_linearization = reuse;
                        o2.model_stop = 0;
                        o2.function_tolerance = 0.0f;
                        BaReport r2;
                        vio_opcount_reset();
                        ba_solve(&Q, &s2, &arena, &o2, &r2);
                        unsigned long long meas = 0;
                        for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_PRIOR; ph++)
                            meas += vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add;
                        checked++;
                        const bool ok = r2.clamped || r2.ldlt_failures ? meas <= r2.est_ops : meas == r2.est_ops;
                        exact += (meas == r2.est_ops) ? 1 : 0;
                        if (!ok || r2.status < 0) {
                            bad++;
                            std::printf("   op model with prior: shared %d dense %d fixed %d gauge %d reuse %d: est %lu measured %llu "
                                        "(status %d, iters %d, clamped %d)\n",
                                        shared, dense, fixed, fg, reuse, r2.est_ops, meas, r2.status, r2.iterations,
                                        r2.clamped);
                        }
                    }
        }
    }
    std::printf("VI op model: %d / %d configurations exact, %d upper bound (clamped points, LDL^T failure), %d wrong\n", exact, checked,
                checked - exact - bad, bad);
    CHECK(bad == 0, "VI op model not exact");
}

static void report_preint_ops()
{
    if (!vio_opcount_enabled()) return;
    ImuPreint pf;
    const float z[3] = {0, 0, 0}, a[3] = {0.1f, 0.2f, 9.8f}, g[3] = {0.01f, -0.02f, 0.03f};
    imu_preint_reset(&pf, z, z, &kNoise, a, g);
    vio_opcount_reset();
    for (int k = 0; k < 100; k++) imu_preint_add(&pf, a, g, 0.005f);
    const VioOpCount o1 = vio_opcount_table()[VIO_PHASE_IMU_PREINT];
    vio_opcount_reset();
    imu_preint_finalize(&pf);
    const VioOpCount o2 = vio_opcount_table()[VIO_PHASE_IMU_PREINT];
    std::printf("preintegration ops per sample: mul %.0f add %.0f div %.0f sqrt %.0f other %.0f; finalize mul+add %llu\n",
                o1.mul / 100.0, o1.add / 100.0, o1.div / 100.0, o1.sqrt / 100.0, o1.other / 100.0, o2.mul + o2.add);
    // IMU factor evaluation (constants of ba_estimate_ops)
    const ViWindow w = make_vi_window(0.0, 0.0, 5);
    float Rf[2][9], tf[2][3], vf[2][3], baf[2][3], bgf[2][3];
    for (int k = 0; k < 2; k++) {
        for (int i = 0; i < 9; i++) Rf[k][i] = (float)w.truth[k].R[i];
        for (int i = 0; i < 3; i++) {
            tf[k][i] = (float)w.truth[k].t[i];
            vf[k][i] = (float)w.truth[k].v[i];
            baf[k][i] = 0.01f;
            bgf[k][i] = 0.001f;
        }
    }
    const imu::KfState<float> si = {Rf[0], tf[0], vf[0], baf[0], bgf[0]}, sj = {Rf[1], tf[1], vf[1], baf[1], bgf[1]};
    float Rbc[9], pbc[3], G[3];
    for (int i = 0; i < 9; i++) Rbc[i] = (float)w.Rbc[i];
    for (int i = 0; i < 3; i++) pbc[i] = (float)w.pbc[i], G[i] = (float)kG[i];
    real r[15], J[450];
    vio_opcount_reset();
    {
        PhaseScope ps(VIO_PHASE_BA_IMU);
        imu::factor_eval<real>(w.imu[0].pre, si, sj, Rbc, pbc, G, r, J);
    }
    const VioOpCount fj = vio_opcount_table()[VIO_PHASE_BA_IMU];
    vio_opcount_reset();
    {
        PhaseScope ps(VIO_PHASE_BA_IMU);
        imu::factor_eval<real>(w.imu[0].pre, si, sj, Rbc, pbc, G, r, static_cast<real *>(nullptr));
    }
    const VioOpCount f0 = vio_opcount_table()[VIO_PHASE_BA_IMU];
    std::printf("IMU factor evaluation mul+add: with Jacobian %llu, residual only %llu\n", fj.mul + fj.add, f0.mul + f0.add);
}

// VIO_TEST_SEEDS=n: mean / max state error over n noisy windows per estimator setting.
static void vi_seed_stats(int n)
{
    struct Cfg {
        ViCase c;
        float px;
    } cfgs[] = {
        {{"shared, VINS noise", 1, 0, kNoise, false}, 1.5f},
        {{"shared, datasheet", 1, 0, kSim, false}, 1.5f},
        {{"shared, datasheet 1px", 1, 0, kSim, false}, 1.0f},
        {{"per-KF, VINS noise", 0, 0, kNoise, false}, 1.5f},
    };
    g_quiet = true;
    for (const Cfg &cf : cfgs) {
        double sp = 0, sr = 0, sv = 0, sa = 0, sg = 0, mp = 0, it = 0;
        int conv = 0;
        for (int i = 0; i < n; i++) {
            const ViResult r = run_vi_case(cf.c, true, 100 + i, cf.px);
            if (std::getenv("VIO_TEST_VERBOSE"))
                std::printf("  seed %d: cost %.1f truth %.1f pos %.4f vel %.3f ba %.3f iters %d\n", 100 + i,
                            r.rep.final_sse, r.truth_cost, r.e1.pos, r.e1.vel, r.e1.ba, r.rep.iterations);
            sp += r.e1.pos, sr += r.e1.rot, sv += r.e1.vel, sa += r.e1.ba, sg += r.e1.bg;
            mp = std::fmax(mp, r.e1.pos);
            it += r.rep.iterations;
            conv += (r.rep.status <= 1) ? 1 : 0;
        }
        std::printf("seeds %d %-22s (vision %.1f px): mean max-err pos %.4f (worst %.4f) rot %.4f vel %.3f ba %.3f bg %.4f, "
                    "iters %.1f, converged %d\n",
                    n, cf.c.name, cf.px, sp / n, mp, sr / n, sv / n, sa / n, sg / n, it / n, conv);
    }
    g_quiet = false;
}

int main(int argc, char **argv)
{
    if (const char *e = std::getenv("VIO_TEST_SEEDS")) {
        vi_seed_stats(std::atoi(e));
        return 0;
    }
    if (argc > 1) kNoise.acc_w = (float)std::atof(argv[1]);
    if (argc > 2) kNoise.gyr_w = (float)std::atof(argv[2]);
    test_preint_precision();
    test_bias_jacobians();
    test_factor_jacobians();
    test_vi_ba();
    test_vi_opmodel();
    test_marginalization();
    test_bias_walk();
    test_sliding_window();
    report_preint_ops();
    std::printf(g_fail ? "%d FAILED\n" : "all passed\n", g_fail);
    return g_fail ? 1 : 0;
}
