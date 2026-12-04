#include <algorithm>
// Unit tests for the core kernels and ba_solve (dev_plan 4: each kernel against a reference).
// No test framework: each check prints and counts failures.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "vio/ba.h"
#include "vio/kernels.h"

static int g_fail = 0;
#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            g_fail++;                                       \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                       \
            std::printf("\n");                              \
        }                                                   \
    } while (0)

// ---- double helpers -------------------------------------------------------
static void expd(const double *w, double *E)
{
    double th2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2], th = std::sqrt(th2);
    double A = th < 1e-12 ? 1.0 : std::sin(th) / th, B = th < 1e-12 ? 0.5 : (1 - std::cos(th)) / th2;
    double K[9] = {0, -w[2], w[1], w[2], 0, -w[0], -w[1], w[0], 0}, K2[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            K2[3 * i + j] = 0;
            for (int k = 0; k < 3; k++) K2[3 * i + j] += K[3 * i + k] * K[3 * k + j];
        }
    for (int i = 0; i < 9; i++) E[i] = (i % 4 == 0 ? 1.0 : 0.0) + A * K[i] + B * K2[i];
}
static void matmul(const double *A, const double *B, double *C)
{
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            C[3 * i + j] = 0;
            for (int k = 0; k < 3; k++) C[3 * i + j] += A[3 * i + k] * B[3 * k + j];
        }
}
static void residual_d(const double *Rh, const double *th, const double *Rt, const double *tt,
                       double rho, double bx, double by, double u, double v, double *r)
{
    // X' = R_t R_h^T (b - rho t_h) + rho t_t
    double c[3] = {bx - rho * th[0], by - rho * th[1], 1 - rho * th[2]}, Y[3], X[3];
    for (int i = 0; i < 3; i++) Y[i] = Rh[i] * c[0] + Rh[3 + i] * c[1] + Rh[6 + i] * c[2];
    for (int i = 0; i < 3; i++) X[i] = Rt[3 * i] * Y[0] + Rt[3 * i + 1] * Y[1] + Rt[3 * i + 2] * Y[2] + rho * tt[i];
    r[0] = X[0] / X[2] - u;
    r[1] = X[1] / X[2] - v;
}

// ---- 1. obs_linearize Jacobians vs central differences -----------------------
static void test_jacobians()
{
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> U(-1, 1);
    double worst = 0;
    for (int trial = 0; trial < 200; trial++) {
        double wh[3] = {0.3 * U(rng), 0.3 * U(rng), 0.3 * U(rng)}, wt[3] = {0.3 * U(rng), 0.3 * U(rng), 0.3 * U(rng)};
        double Rh[9], Rt[9];
        expd(wh, Rh);
        expd(wt, Rt);
        double th[3] = {U(rng), U(rng), U(rng)}, tt[3] = {U(rng), U(rng), U(rng)};
        double bx = 0.4 * U(rng), by = 0.4 * U(rng), rho = 0.2 + 0.5 * (U(rng) + 1);
        double u = 0.01 * U(rng), v = 0.01 * U(rng);
        // check the point is in front of both cameras with some margin, else skip
        double r0[2];
        {
            double c[3] = {bx - rho * th[0], by - rho * th[1], 1 - rho * th[2]}, Y[3], z = 0;
            for (int i = 0; i < 3; i++) Y[i] = Rh[i] * c[0] + Rh[3 + i] * c[1] + Rh[6 + i] * c[2];
            for (int k = 0; k < 3; k++) z += Rt[6 + k] * Y[k];
            z += rho * tt[2];
            if (z < 0.3 || 1 - rho * th[2] < 0.1) continue;
        }
        residual_d(Rh, th, Rt, tt, rho, bx, by, u, v, r0);
        // kernel inputs (L = 1)
        double Rth_d[9], RhT[9];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) RhT[3 * i + j] = Rh[3 * j + i];
        matmul(Rt, RhT, Rth_d);
        float Rth[9], tth[3], ttf[3], thf[3], uf = (float)u, vf = (float)v;
        for (int i = 0; i < 9; i++) Rth[i] = (float)Rth_d[i];
        for (int i = 0; i < 3; i++) {
            tth[i] = (float)(tt[i] - (Rth_d[3 * i] * th[0] + Rth_d[3 * i + 1] * th[1] + Rth_d[3 * i + 2] * th[2]));
            ttf[i] = (float)tt[i];
            thf[i] = (float)th[i];
        }
        float r[2], Jr[2], Jh[12], Jt[12], z[1];
        vio::kern::obs_linearize(1, 1, Rth, tth, ttf, &uf, &vf, (float)bx, (float)by, (float)rho, thf, r, Jr, Jh, Jt, z);
        CHECK(std::fabs(r[0] - r0[0]) < 1e-5 && std::fabs(r[1] - r0[1]) < 1e-5, "residual mismatch");
        // numeric: 13 parameters (host w, v; target w, v; rho)
        const double eps = 1e-6;
        for (int k = 0; k < 13; k++) {
            double rp[2], rm[2];
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                double Rh2[9], th2[3], Rt2[9], tt2[3], rho2 = rho, d[3] = {0, 0, 0}, E[9];
                std::memcpy(Rh2, Rh, sizeof Rh2); std::memcpy(Rt2, Rt, sizeof Rt2);
                std::memcpy(th2, th, sizeof th2); std::memcpy(tt2, tt, sizeof tt2);
                if (k < 3) { d[k] = sgn * eps; expd(d, E); matmul(E, Rh, Rh2); }
                else if (k < 6) th2[k - 3] += sgn * eps;
                else if (k < 9) { d[k - 6] = sgn * eps; expd(d, E); matmul(E, Rt, Rt2); }
                else if (k < 12) tt2[k - 9] += sgn * eps;
                else rho2 += sgn * eps;
                residual_d(Rh2, th2, Rt2, tt2, rho2, bx, by, u, v, sgn > 0 ? rp : rm);
            }
            for (int row = 0; row < 2; row++) {
                double num = (rp[row] - rm[row]) / (2 * eps);
                double ana = k < 6 ? Jh[6 * row + k] : (k < 12 ? Jt[6 * row + k - 6] : Jr[row]);
                double err = std::fabs(num - ana) / (1.0 + std::fabs(num));
                if (err > worst) worst = err;
                CHECK(err < 1e-4, "jacobian k=%d row=%d num=%g ana=%g", k, row, num, ana);
            }
        }
    }
    std::printf("jacobians: worst relative error %.2e\n", worst);
}

// ---- 2. LDL^T --------------------------------------------------------------
static void test_ldlt()
{
    std::mt19937 rng(2);
    std::normal_distribution<double> N(0, 1);
    const int n = 60;
    std::vector<double> B(n * n), A(n * n, 0.0), x(n), b(n, 0.0);
    for (auto &e : B) e = N(rng);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) A[i * n + j] += B[i * n + k] * B[j * n + k];
            if (i == j) A[i * n + j] += n;
        }
    for (auto &e : x) e = N(rng);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) b[i] += A[i * n + j] * x[j];
    std::vector<float> Af(n * n, 0.0f), d(n), id(n), tmp(n), bf(n);
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) Af[i * n + j] = (float)A[i * n + j];  // upper only
    for (int i = 0; i < n; i++) bf[i] = (float)b[i];
    CHECK(vio::kern::ldlt_factor(n, Af.data(), d.data(), id.data(), tmp.data()) == 0, "ldlt failed");
    vio::kern::ldlt_solve(n, Af.data(), id.data(), bf.data());
    double err = 0;
    for (int i = 0; i < n; i++) err = std::fmax(err, std::fabs(bf[i] - x[i]));
    CHECK(err < 1e-3, "ldlt solve error %g", err);
    std::printf("ldlt: max |x - x_true| = %.2e\n", err);
    // not positive definite -> -1
    std::vector<float> M(4 * 4, 0.0f), d4(4), i4(4), t4(4);
    M[0] = 1; M[5] = -1; M[10] = 1; M[15] = 1;
    CHECK(vio::kern::ldlt_factor(4, M.data(), d4.data(), i4.data(), t4.data()) == -1, "indefinite not detected");
}

// ---- 3. synthetic window BA --------------------------------------------------
struct Synth {
    int nkf, np;
    std::vector<uint8_t> host, okf;
    std::vector<float> px, py, ou, ov, rho_true;
    std::vector<int32_t> begin;
    BaState truth;
};

static Synth make_synth(int nkf, int np, unsigned seed, double noise)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-1, 1);
    std::normal_distribution<double> N(0, 1);
    Synth s;
    s.nkf = nkf;
    s.np = np;
    std::memset(&s.truth, 0, sizeof(s.truth));
    // cameras moving along x, looking along +z, small rotations; world->camera
    for (int k = 0; k < nkf; k++) {
        double w[3] = {0.05 * U(rng), 0.05 * U(rng), 0.05 * U(rng)}, R[9];
        expd(w, R);
        double C[3] = {0.15 * k, 0.05 * U(rng), 0.05 * U(rng)};  // camera center
        for (int i = 0; i < 9; i++) s.truth.R[k][i] = (float)R[i];
        for (int i = 0; i < 3; i++) s.truth.t[k][i] = (float)-(R[3 * i] * C[0] + R[3 * i + 1] * C[1] + R[3 * i + 2] * C[2]);
    }
    s.begin.push_back(0);
    for (int p = 0; p < np; p++) {
        int h = (int)((U(rng) + 1) * 0.5 * (nkf - 4));
        double depth = 2 + 4 * (U(rng) + 1) * 0.5, bx = 0.5 * U(rng), by = 0.4 * U(rng);
        s.host.push_back((uint8_t)h);
        s.px.push_back((float)bx);
        s.py.push_back((float)by);
        s.rho_true.push_back((float)(1 / depth));
        // world point
        double Xc[3] = {bx * depth, by * depth, depth}, Xw[3];
        const float *Rh = s.truth.R[h], *th = s.truth.t[h];
        for (int i = 0; i < 3; i++) Xw[i] = Rh[i] * (Xc[0] - th[0]) + Rh[3 + i] * (Xc[1] - th[1]) + Rh[6 + i] * (Xc[2] - th[2]);
        for (int t = h + 1; t < nkf && t <= h + 6; t++) {
            const float *Rt = s.truth.R[t], *tt = s.truth.t[t];
            double X[3];
            for (int i = 0; i < 3; i++) X[i] = Rt[3 * i] * Xw[0] + Rt[3 * i + 1] * Xw[1] + Rt[3 * i + 2] * Xw[2] + tt[i];
            s.okf.push_back((uint8_t)t);
            s.ou.push_back((float)(X[0] / X[2] + noise * N(rng)));
            s.ov.push_back((float)(X[1] / X[2] + noise * N(rng)));
        }
        s.begin.push_back((int32_t)s.okf.size());
    }
    return s;
}

static BaProblem problem_of(const Synth &s)
{
    BaProblem P;
    std::memset(&P, 0, sizeof(P));
    P.num_kf = s.nkf;
    P.num_points = s.np;
    P.num_obs = (int)s.okf.size();
    P.point_host = s.host.data();
    P.point_x = s.px.data();
    P.point_y = s.py.data();
    P.point_obs_begin = s.begin.data();
    P.obs_kf = s.okf.data();
    P.obs_u = s.ou.data();
    P.obs_v = s.ov.data();
    return P;
}

static void test_ba()
{
    Synth s = make_synth(11, 150, 3, 0.0);
    BaProblem P = problem_of(s);
    std::mt19937 rng(4);
    std::normal_distribution<double> N(0, 1);
    std::vector<unsigned char> mem(1 << 20);
    for (int store_w = 0; store_w <= 1; store_w++) {
        BaState st = s.truth;
        std::vector<float> rho(s.rho_true);
        st.inv_depth = rho.data();
        // perturb all but keyframe 0
        std::mt19937 r2(5);
        for (int k = 1; k < s.nkf; k++) {
            float w[3] = {(float)(0.01 * N(r2)), (float)(0.01 * N(r2)), (float)(0.01 * N(r2))};
            vio::kern::rotate_left(w, st.R[k]);
            for (int i = 0; i < 3; i++) st.t[k][i] += (float)(0.02 * N(r2));
        }
        for (auto &x : rho) x *= (float)(1 + 0.1 * N(r2));
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        opt.store_w = store_w;
        opt.function_tolerance = 1e-9f;
        BaReport rep;
        int status = ba_solve(&P, &st, &arena, &opt, &rep);
        std::printf("ba (store_w=%d): status %d, iters %d (ok %d), sse %.3e -> %.3e, arena %zu B\n",
                    store_w, status, rep.iterations, rep.successful, rep.initial_sse, rep.final_sse,
                    rep.arena_used_peak);
        CHECK(status >= 0, "ba status %d", status);
        CHECK(rep.final_sse < 1e-9f, "noise-free sse not ~0: %g", rep.final_sse);
        CHECK(std::fabs(ba_sse(&P, &st) - rep.final_sse) <= 1e-6f * (1 + rep.final_sse), "ba_sse mismatch");
        CHECK(arena.used == 0, "arena not released");
    }
    // window far from the origin (world shifted by ~10 km): same result as near the origin
    {
        Synth f = s;
        const double C[3] = {8000.0, -6000.0, 300.0};
        for (int k = 0; k < f.nkf; k++)
            for (int i = 0; i < 3; i++)
                f.truth.t[k][i] -= (float)(f.truth.R[k][3 * i] * C[0] + f.truth.R[k][3 * i + 1] * C[1] + f.truth.R[k][3 * i + 2] * C[2]);
        BaProblem Pf = problem_of(f);
        BaState st = f.truth;
        std::vector<float> rho(f.rho_true);
        st.inv_depth = rho.data();
        std::mt19937 r3(6);
        for (auto &x : rho) x *= (float)(1 + 0.05 * N(r3));
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        BaReport rep;
        ba_solve(&Pf, &st, &arena, &opt, &rep);
        std::printf("ba far from origin: status %d, iters %d (ok %d), sse %.3e -> %.3e\n", rep.status, rep.iterations,
                    rep.successful, rep.initial_sse, rep.final_sse);
        CHECK(rep.successful > 0 && rep.final_sse < 1e-3f * rep.initial_sse, "far-from-origin solve did not converge");
        CHECK(std::memcmp(st.R[0], f.truth.R[0], sizeof(st.R[0])) == 0 && std::memcmp(st.t[0], f.truth.t[0], sizeof(st.t[0])) == 0,
              "fixed keyframe changed");
    }
    // arena too small
    {
        BaState st = s.truth;
        std::vector<float> rho(s.rho_true);
        st.inv_depth = rho.data();
        std::vector<unsigned char> small(1024);
        VioArena arena;
        vio_arena_init(&arena, small.data(), small.size());
        BaOptions opt;
        ba_default_options(&opt);
        BaReport rep;
        CHECK(ba_solve(&P, &st, &arena, &opt, &rep) == BA_ERR_ARENA, "small arena not detected");
    }
    // bad input: observation in its own host
    {
        Synth b = s;
        b.okf[0] = b.host[0];
        BaProblem Pb = problem_of(b);
        BaState st = s.truth;
        std::vector<float> rho(s.rho_true);
        st.inv_depth = rho.data();
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        BaReport rep;
        CHECK(ba_solve(&Pb, &st, &arena, &opt, &rep) == BA_ERR_INPUT, "bad input not detected");
    }
}

// ---- 4. Huber: kernel math and robustness to outliers ------------------------
static void test_huber()
{
    // weight kernel vs definition
    const int L = 4;
    float r[2 * L] = {0.001f, 0.01f, -0.02f, 0.0f, 0.002f, 0.0f, 0.03f, 0.0f};
    float Jr[2 * L], Jh[12 * L], Jt[12 * L];
    for (int i = 0; i < 2 * L; i++) Jr[i] = 1.0f;
    for (int i = 0; i < 12 * L; i++) Jh[i] = Jt[i] = 1.0f;
    float r_in[2 * L];
    std::memcpy(r_in, r, sizeof r);
    const float delta = 0.005f;
    vio::kern::obs_huber_weight(3, L, delta, r, Jr, Jh, Jt);
    for (int i = 0; i < 3; i++) {
        double s = (double)r_in[i] * r_in[i] + (double)r_in[L + i] * r_in[L + i];
        double w = s <= delta * delta ? 1.0 : delta / std::sqrt(s);
        CHECK(std::fabs(Jr[i] - std::sqrt(w)) < 1e-6 && std::fabs(r[i] - r_in[i] * std::sqrt(w)) < 1e-7, "huber weight %d", i);
    }
    // outliers: 5% of observations shifted by 0.05 (23 px); Huber should recover the poses
    Synth s = make_synth(11, 150, 7, 1e-3);
    std::mt19937 rng(8);
    std::uniform_real_distribution<double> U(0, 1);
    for (size_t k = 0; k < s.ou.size(); k++)
        if (U(rng) < 0.05) s.ou[k] += 0.05f;
    BaProblem P = problem_of(s);
    std::vector<unsigned char> mem(1 << 20);
    double err[2];
    for (int robust = 0; robust <= 1; robust++) {
        BaState st = s.truth;
        std::vector<float> rho(s.rho_true);
        st.inv_depth = rho.data();
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        opt.huber_delta = robust ? 1.5f / 460.0f : 0.0f;
        BaReport rep;
        ba_solve(&P, &st, &arena, &opt, &rep);
        double e = 0;
        for (int k = 1; k < s.nkf; k++)
            for (int i = 0; i < 3; i++) e = std::fmax(e, std::fabs(st.t[k][i] - s.truth.t[k][i]));
        err[robust] = e;
        std::printf("outliers, huber=%d: status %d, iters %d, max |t - t_true| = %.4f\n", robust, rep.status, rep.iterations, e);
    }
    CHECK(err[1] < 0.5 * err[0], "huber did not reduce pose error (%g vs %g)", err[1], err[0]);
}

// ---- 5. Op-cost model and budget stop ---------------------------------------
static void test_budget()
{
    Synth s = make_synth(11, 150, 9, 1e-3);
    BaProblem P = problem_of(s);
    std::vector<unsigned char> mem(1 << 20);
    for (int robust = 0; robust <= 1; robust++) {
        auto run = [&](int max_iter, unsigned long max_ops, BaReport &rep, unsigned long long &counted) {
            BaState st = s.truth;
            std::vector<float> rho(s.rho_true);
            st.inv_depth = rho.data();
            VioArena arena;
            vio_arena_init(&arena, mem.data(), mem.size());
            BaOptions opt;
            ba_default_options(&opt);
            opt.huber_delta = robust ? 1.5f / 460.0f : 0.0f;
            opt.max_iterations = max_iter;
            opt.max_ops = max_ops;
            vio_opcount_reset();
            ba_solve(&P, &st, &arena, &opt, &rep);
            counted = 0;
            for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_EVAL; ph++)
                counted += vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add;
        };
        BaOptions o;
        ba_default_options(&o);
        o.huber_delta = robust ? 1.5f / 460.0f : 0.0f;
        BaOpEstimate est;
        ba_estimate_ops(&P, &o, &est);
        BaReport rep;
        unsigned long long counted;
        run(1, 0, rep, counted);
        CHECK(rep.est_ops == est.initial + est.iteration, "est_ops after one iteration");
        if (vio_opcount_enabled()) {  // exact for an iteration without clamping
            std::printf("op model (huber=%d): counted %llu, estimated %lu (status %d ok %d clamped %d ldlt %d cheir %d)\n", robust, counted, rep.est_ops, rep.status, rep.successful, rep.clamped, rep.ldlt_failures, rep.cheirality_rejects);
            CHECK(counted == rep.est_ops, "op model not exact (%llu vs %lu)", counted, rep.est_ops);
        }
        run(50, 0, rep, counted);
        CHECK(rep.iterations >= 2, "synthetic problem converged too fast for the budget test");
        if (vio_opcount_enabled()) CHECK(counted <= rep.est_ops, "op model not an upper bound");
        const unsigned long budget = est.initial + 2 * est.iteration - 1;  // room for one pass only
        run(50, budget, rep, counted);
        CHECK(rep.status == BA_BUDGET && rep.iterations == 1 && rep.est_ops <= budget,
              "budget stop (status %d, iters %d)", rep.status, rep.iterations);
    }
}

// ---- 6. Linearization reuse after rejected steps --------------------------------
static void test_reuse()
{
    Synth s = make_synth(11, 150, 11, 1e-3);
    // perturb poses so the solve takes several steps, some rejected
    for (int k = 1; k < s.nkf; k++) s.truth.t[k][0] += 0.05f * (k % 3 - 1);
    BaProblem P = problem_of(s);
    std::vector<unsigned char> mem(1 << 20);
    float cost[2];
    for (int reuse = 0; reuse <= 1; reuse++) {
        BaState st = s.truth;
        std::vector<float> rho(s.rho_true);
        st.inv_depth = rho.data();
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaOptions opt;
        ba_default_options(&opt);
        opt.reuse_linearization = reuse;
        opt.initial_radius = 1e8f;  // force early rejections
        BaReport rep;
        vio_opcount_reset();
        ba_solve(&P, &st, &arena, &opt, &rep);
        unsigned long long counted = 0;
        for (int ph = VIO_PHASE_BA_LINEARIZE; ph <= VIO_PHASE_BA_EVAL; ph++)
            counted += vio_opcount_table()[ph].mul + vio_opcount_table()[ph].add;
        cost[reuse] = rep.final_sse;
        std::printf("reuse=%d: status %d, iters %d (ok %d, ldlt fail %d, clamped %d), lin %d, sse %.3e, ops %llu est %lu, arena %zu\n", reuse,
                    rep.status, rep.iterations, rep.successful, rep.ldlt_failures, rep.clamped, rep.linearizations, rep.final_sse, counted, rep.est_ops,
                    rep.arena_used_peak);
        CHECK(rep.status == BA_CONVERGED_FUNCTION, "reuse=%d did not converge", reuse);
        if (reuse) CHECK(rep.linearizations == rep.successful + 1 || rep.linearizations == rep.successful,
                         "reuse: linearizations %d vs accepted %d", rep.linearizations, rep.successful);
        if (vio_opcount_enabled()) {
            CHECK(counted <= rep.est_ops, "reuse=%d: op model not an upper bound", reuse);
            if (rep.clamped == 0 && rep.ldlt_failures == 0) CHECK(counted == rep.est_ops, "reuse=%d: op model not exact (%llu vs %lu)", reuse, counted, rep.est_ops);
        }
    }
    CHECK(std::fabs(cost[1] - cost[0]) <= 1e-3f * cost[0] + 1e-12f, "reuse changed the solution cost (%g vs %g)", cost[1], cost[0]);
}


// Covisibility BA: map keyframes (kf_fixed) hold the gauge and the scale; the window's poses,
// all free, come back to the truth; map poses stay; window-only limits still apply.
static void test_map_kf()
{
    const int nkf = 15, nmap = 4;  // keyframes 0..3 left the window (map), 4..14 are the window
    Synth s = make_synth(nkf, 200, 11, 0.0);
    BaProblem P = problem_of(s);
    std::vector<uint8_t> fixed(nkf, 0);
    for (int k = 0; k < nmap; k++) fixed[k] = 1;
    std::vector<unsigned char> mem(1 << 21);
    std::mt19937 r2(12);
    std::normal_distribution<double> N(0, 1);
    BaState st = s.truth;
    std::vector<float> rho(s.rho_true);
    st.inv_depth = rho.data();
    for (int k = nmap; k < nkf; k++) {
        float w[3] = {(float)(0.01 * N(r2)), (float)(0.01 * N(r2)), (float)(0.01 * N(r2))};
        vio::kern::rotate_left(w, st.R[k]);
        for (int i = 0; i < 3; i++) st.t[k][i] += (float)(0.03 * N(r2));
    }
    for (auto &x : rho) x *= (float)(1 + 0.1 * N(r2));
    VioArena arena;
    vio_arena_init(&arena, mem.data(), mem.size());
    BaOptions opt;
    ba_default_options(&opt);
    opt.function_tolerance = 1e-9f;
    opt.fixed_kf = nmap;  // local origin; a map keyframe may not be it
    BaReport rep;
    CHECK(ba_solve(&P, &st, &arena, &opt, &rep) == BA_ERR_INPUT, "15 keyframes without map keyframes not rejected");
    P.kf_fixed = fixed.data();
    opt.fixed_kf = 0;
    CHECK(ba_solve(&P, &st, &arena, &opt, &rep) == BA_ERR_INPUT, "map keyframe as fixed_kf not rejected");
    opt.fixed_kf = nmap;
    for (int fg = 0; fg <= 1; fg++) {  // the gauge comes from the map either way
        BaState x = st;
        std::vector<float> rx(rho);
        x.inv_depth = rx.data();
        opt.free_gauge = fg;
        const int status = ba_solve(&P, &x, &arena, &opt, &rep);
        double et = 0, er = 0, em = 0;
        for (int k = 0; k < nkf; k++)
            for (int i = 0; i < 9; i++) {
                const double d = std::fabs(x.R[k][i] - s.truth.R[k][i]);
                if (k < nmap) em = std::max(em, d); else er = std::max(er, d);
                if (i < 3) {
                    const double dt = std::fabs(x.t[k][i] - s.truth.t[k][i]);
                    if (k < nmap) em = std::max(em, dt); else et = std::max(et, dt);
                }
            }
        std::printf("ba map keyframes (free_gauge %d): status %d, iters %d (ok %d), sse %.3e -> %.3e, window err R %.1e t %.1e, map %.1e, arena %zu B\n",
                    fg, status, rep.iterations, rep.successful, rep.initial_sse, rep.final_sse, er, et, em, rep.arena_used_peak);
        CHECK(status >= 0 && rep.final_sse < 1e-9f, "map-keyframe solve did not converge (status %d, sse %g)", status, rep.final_sse);
        CHECK(er < 1e-4 && et < 1e-4, "window not back at the truth (R %g, t %g)", er, et);
        CHECK(em < 1e-5, "map keyframe moved (%g)", em);
        CHECK(arena.used == 0, "arena not released");
    }
}

int main()
{
    test_jacobians();
    test_ldlt();
    test_ba();
    test_huber();
    test_budget();
    test_reuse();
    test_map_kf();
    std::printf(g_fail ? "%d FAILED\n" : "all passed\n", g_fail);
    return g_fail ? 1 : 0;
}
