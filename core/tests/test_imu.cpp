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
    for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_IMU; ph++) {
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
        for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_IMU; ph++) {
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
                            opt.vi_dense = dense;
                            opt.huber_delta = hub ? 1.5f / 460.0f : 0.0f;
                            opt.reuse_linearization = reuse;
                            opt.model_stop = 0;
                            opt.function_tolerance = 0.0f;
                            BaReport rep;
                            vio_opcount_reset();
                            ba_solve(&P, &st, &arena, &opt, &rep);
                            unsigned long long meas = 0;
                            for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_IMU; ph++)
                                meas += vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add;
                            checked++;
                            // exact; an upper bound when points were clamped (active bound skips work)
                            const bool ok = rep.clamped ? meas <= rep.est_ops : meas == rep.est_ops;
                            exact += (meas == rep.est_ops) ? 1 : 0;
                            if (!ok || rep.status < 0 || rep.ldlt_failures) {
                                bad++;
                                std::printf("   op model: shared %d dense %d fixed %d huber %d reuse %d weighted %d: "
                                            "est %lu measured %llu (status %d, iters %d, clamped %d)\n",
                                            shared, dense, fixed, hub, reuse, weighted, rep.est_ops, meas, rep.status,
                                            rep.iterations, rep.clamped);
                            }
                        }
    std::printf("VI op model: %d / %d configurations exact, %d upper bound (clamped points), %d wrong\n", exact, checked,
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
    report_preint_ops();
    std::printf(g_fail ? "%d FAILED\n" : "all passed\n", g_fail);
    return g_fail ? 1 : 0;
}
