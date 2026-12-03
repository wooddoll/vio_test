// Window BA: Levenberg-Marquardt with point Schur elimination (dev_plan E1), optionally
// with IMU factors and velocity / bias states per keyframe (E3, visual-inertial mode).
//
// Per LM try, one pass over the points builds the reduced pose system directly:
// for each point, its observations' Jacobians are computed into a small SoA scratch,
// accumulated into S (poses) and the point's own scalar block, and the point is
// eliminated with a rank-1 update. W (pose-point blocks) is not kept; the
// back-substitution recomputes it (or reads it back with options.store_w = 1).
//
// Trust-region update follows the Levenberg-Marquardt strategy described in the
// Ceres Solver documentation (damping mu = 1/radius on clamped diag(J^T J)); no code
// was taken from Ceres.
#include <string.h>

#include "vio/ba.h"
#include "vio/imu_impl.h"
#include "vio/kernels.h"
#include "vio/opcount.h"
#include "vio/real.h"

using namespace vio;

namespace {

constexpr float kMinDiag = 1e-6f;
constexpr float kMaxDiag = 1e32f;
constexpr float kMaxRadius = 1e16f;
constexpr float kMinRadius = 1e-32f;

struct Ctx {
    const BaProblem *P;
    const BaOptions *opt;
    int nkf, np, nv, L;
    // Reduced-system layout: per keyframe its pose (6, absent for the fixed keyframe),
    // then in visual-inertial mode velocity + biases (9).
    int pose_off[VIO_MAX_KF];  // -1 for the fixed keyframe
    int vb_off[VIO_MAX_KF];    // -1 in vision-only mode
    bool vi;                   // visual-inertial mode
    float vw;                  // vision weight, 1 = unweighted (no scaling ops)
    float *candV, *candBa, *candBg;  // [nkf * 3] candidate velocity / biases
    // relative poses [h * MAX_KF + t]: R_th (9), t_th (3)
    float *pairR, *pairT;
    // reduced system
    float *S, *gs, *gc, *dc, *delta, *ldl_d, *ldl_inv, *ldl_tmp;
    // per-point scratch (SoA, stride L)
    float *Rth, *tth, *tt, *u, *v, *r, *Jr, *Jh, *Jt, *z, *wt;
    int *vt;
    float wh[6];
    // store_w buffers (also used by reuse_linearization)
    float *sHpp, *sBp, *sWh, *sWt;
    bool keep_w;  // store_w || reuse_linearization
    float *Hcc;   // reuse_linearization: undamped pose block (upper triangle) of the last pass
    // candidate state
    float *candR, *candT, *candRho;
    float max_abs_bp;  // projected gradient over free points
    int n_clamped;  // in the current candidate
    uint8_t *active;   // [np] point at its inverse-depth bound and pushed outward: held fixed
};

inline real clampd(real x) { return vmin(vmax(x, real(kMinDiag)), real(kMaxDiag)); }

bool validate(const BaProblem *P, const BaState *s, const BaOptions *o)
{
    if (!P || !s || !o || !s->inv_depth) return false;
    if (P->num_kf < 2 || P->num_kf > VIO_MAX_KF) return false;
    if (P->num_points < 0 || P->num_points > VIO_MAX_LANDMARKS || P->num_obs < 0) return false;
    if (o->fixed_kf < 0 || o->fixed_kf >= P->num_kf) return false;
    if (P->point_obs_begin[0] != 0 || P->point_obs_begin[P->num_points] != P->num_obs) return false;
    for (int p = 0; p < P->num_points; p++) {
        const int b = P->point_obs_begin[p], e = P->point_obs_begin[p + 1];
        if (e < b || e - b > VIO_MAX_OBS_PER_POINT || P->point_host[p] >= P->num_kf) return false;
        for (int k = b; k < e; k++)
            if (P->obs_kf[k] >= P->num_kf || P->obs_kf[k] == P->point_host[p]) return false;
    }
    if (P->num_imu < 0 || (P->num_imu > 0 && !P->imu)) return false;
    if (P->num_imu > 0 && o->max_ops > 0) return false;  // cost model is vision-only for now
    for (int f = 0; f < P->num_imu; f++) {
        const ImuFactor &F = P->imu[f];
        if (F.kf_i < 0 || F.kf_i >= P->num_kf || F.kf_j < 0 || F.kf_j >= P->num_kf || F.kf_i == F.kf_j) return false;
        if (!F.pre.finalized || !(F.pre.dt > 0.0f)) return false;
    }
    return true;
}

bool alloc(Ctx &c, VioArena *a)
{
    const int nv = c.nv, np = c.np, L = c.L;
    const int npair = VIO_MAX_KF * VIO_MAX_KF;
    c.pairR = arena_array<float>(a, npair * 9);
    c.pairT = arena_array<float>(a, npair * 3);
    c.S = arena_array<float>(a, nv * nv);
    c.gs = arena_array<float>(a, nv);
    c.gc = arena_array<float>(a, nv);
    c.dc = arena_array<float>(a, nv);
    c.delta = arena_array<float>(a, nv);
    c.ldl_d = arena_array<float>(a, nv);
    c.ldl_inv = arena_array<float>(a, nv);
    c.ldl_tmp = arena_array<float>(a, nv);
    c.Rth = arena_array<float>(a, 9 * L);
    c.tth = arena_array<float>(a, 3 * L);
    c.tt = arena_array<float>(a, 3 * L);
    c.u = arena_array<float>(a, L);
    c.v = arena_array<float>(a, L);
    c.r = arena_array<float>(a, 2 * L);
    c.Jr = arena_array<float>(a, 2 * L);
    c.Jh = arena_array<float>(a, 12 * L);
    c.Jt = arena_array<float>(a, 12 * L);
    c.z = arena_array<float>(a, L);
    c.wt = arena_array<float>(a, 6 * VIO_MAX_OBS_PER_POINT);
    c.vt = arena_array<int>(a, L);
    c.candR = arena_array<float>(a, c.nkf * 9);
    c.candT = arena_array<float>(a, c.nkf * 3);
    c.candRho = arena_array<float>(a, np);
    c.active = arena_array<uint8_t>(a, np);
    c.candV = arena_array<float>(a, c.nkf * 3);
    c.candBa = arena_array<float>(a, c.nkf * 3);
    c.candBg = arena_array<float>(a, c.nkf * 3);
    bool ok = c.pairR && c.pairT && c.S && c.gs && c.gc && c.dc && c.delta && c.ldl_d &&
              c.ldl_inv && c.ldl_tmp && c.Rth && c.tth && c.tt && c.u && c.v && c.r && c.Jr &&
              c.Jh && c.Jt && c.z && c.wt && c.vt && c.candR && c.candT && c.candRho && c.active &&
              c.candV && c.candBa && c.candBg;
    c.sHpp = c.sBp = c.sWh = c.sWt = c.Hcc = nullptr;
    if (ok && c.opt->reuse_linearization) {
        c.Hcc = arena_array<float>(a, nv * nv);
        ok = c.Hcc != nullptr;
    }
    if (ok && c.keep_w) {
        c.sHpp = arena_array<float>(a, np);
        c.sBp = arena_array<float>(a, np);
        c.sWh = arena_array<float>(a, np * 6);
        c.sWt = arena_array<float>(a, c.P->num_obs * 6);
        ok = c.sHpp && c.sBp && c.sWh && c.sWt;
    }
    if (ok) {
        // Padding lanes of the gather scratch stay benign (identity pose, unit depth).
        memset(c.Rth, 0, sizeof(float) * 9 * L);
        memset(c.tth, 0, sizeof(float) * 3 * L);
        memset(c.tt, 0, sizeof(float) * 3 * L);
    }
    return ok;
}

// R_th = R_t R_h^T, t_th = t_t - R_th t_h for all keyframe pairs.
void build_pairs(Ctx &c, const float *R, const float *T)
{
    for (int h = 0; h < c.nkf; h++) {
        const float *Rh = R + 9 * h;
        const float *th = T + 3 * h;
        for (int t = 0; t < c.nkf; t++) {
            if (t == h) continue;
            const float *Rt = R + 9 * t;
            float *Ro = c.pairR + 9 * (h * VIO_MAX_KF + t);
            float *To = c.pairT + 3 * (h * VIO_MAX_KF + t);
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    // (R_t R_h^T)_ij = sum_k Rt_ik Rh_jk
                    real s = real(Rt[3 * i]) * Rh[3 * j] + real(Rt[3 * i + 1]) * Rh[3 * j + 1] +
                             real(Rt[3 * i + 2]) * Rh[3 * j + 2];
                    Ro[3 * i + j] = to_f(s);
                }
            }
            for (int i = 0; i < 3; i++) {
                real s = real(T[3 * t + i]) - (real(Ro[3 * i]) * th[0] + real(Ro[3 * i + 1]) * th[1] +
                                               real(Ro[3 * i + 2]) * th[2]);
                To[i] = to_f(s);
            }
        }
    }
}

// Copy the observations of point p into the SoA scratch. Returns the count.
int gather(Ctx &c, int p, const float *T)
{
    const BaProblem *P = c.P;
    const int b = P->point_obs_begin[p], n = P->point_obs_begin[p + 1] - b, L = c.L;
    const int h = P->point_host[p];
    for (int i = 0; i < n; i++) {
        const int t = P->obs_kf[b + i];
        const float *Ro = c.pairR + 9 * (h * VIO_MAX_KF + t);
        const float *To = c.pairT + 3 * (h * VIO_MAX_KF + t);
        for (int k = 0; k < 9; k++) c.Rth[k * L + i] = Ro[k];
        for (int k = 0; k < 3; k++) {
            c.tth[k * L + i] = To[k];
            c.tt[k * L + i] = T[3 * t + k];
        }
        c.u[i] = P->obs_u[b + i];
        c.v[i] = P->obs_v[b + i];
        c.vt[i] = c.pose_off[t];
    }
    return n;
}

// reuse_linearization: S = Hcc - sum_p W_p W_p^T / (hpp + mu D_p) + mu D_c, gs = gc - ...
// from the stored undamped blocks of the last pass. A rejected step only changes mu, so
// it repeats this instead of linearizing again.
void reduce_damped(Ctx &c, float mu_f)
{
    PhaseScope ps(VIO_PHASE_BA_SCHUR);
    const BaProblem *P = c.P;
    const int nv = c.nv;
    const real mu = mu_f;
    memcpy(c.S, c.Hcc, sizeof(float) * nv * nv);
    memcpy(c.gs, c.gc, sizeof(float) * nv);
    for (int p = 0; p < c.np; p++) {
        if (c.active[p]) continue;
        const int b = P->point_obs_begin[p], n = P->point_obs_begin[p + 1] - b;
        for (int i = 0; i < n; i++) c.vt[i] = c.pose_off[P->obs_kf[b + i]];
        const real hd = real(c.sHpp[p]) + mu * clampd(c.sHpp[p]);
        const real inv = real(1.0f) / hd;
        kern::schur_rank1(n, c.pose_off[P->point_host[p]], c.vt, c.sWh + 6 * p, c.sWt + 6 * b, to_f(inv),
                          c.sBp[p], nv, c.S, c.gs);
    }
    for (int i = 0; i < nv; i++) {
        const int k = i * nv + i;
        c.S[k] = to_f(real(c.S[k]) + mu * clampd(c.dc[i]));
    }
}

// IMU factors: whitened residual r (15) and Jacobian J (15 x 30) per factor; J^T J goes
// into the upper triangle of H (S, or Hcc with reuse), J^T r into gs and gc, diag(J^T J)
// into dc. Columns map to [pose_i, vb_i, pose_j, vb_j]; the fixed pose has none.
void imu_accumulate(Ctx &c, float *H, const float *R, const float *T, const float *V, const float *BA,
                    const float *BG)
{
    PhaseScope ps(VIO_PHASE_BA_IMU);
    const BaProblem *P = c.P;
    const int nv = c.nv;
    for (int f = 0; f < P->num_imu; f++) {
        const ImuFactor &F = P->imu[f];
        const int ki = F.kf_i, kj = F.kf_j;
        const imu::KfState<float> si = {R + 9 * ki, T + 3 * ki, V + 3 * ki, BA + 3 * ki, BG + 3 * ki};
        const imu::KfState<float> sj = {R + 9 * kj, T + 3 * kj, V + 3 * kj, BA + 3 * kj, BG + 3 * kj};
        real r[15], J[15 * 30];
        imu::factor_eval<real>(F.pre, si, sj, P->R_bc, P->p_bc, P->gravity, r, J);
        int g[30];
        for (int a = 0; a < 30; a++) {
            const int k = a < 15 ? ki : kj, l = a % 15;
            const int base = l < 6 ? c.pose_off[k] : c.vb_off[k];
            g[a] = base < 0 ? -1 : base + (l < 6 ? l : l - 6);
        }
        for (int a = 0; a < 30; a++) {
            const int ga = g[a];
            if (ga < 0) continue;
            real gr = 0.0f;
            for (int i = 0; i < 15; i++) gr += J[30 * i + a] * r[i];
            c.gs[ga] = to_f(real(c.gs[ga]) + gr);
            c.gc[ga] = to_f(real(c.gc[ga]) + gr);
            for (int b = a; b < 30; b++) {
                const int gb = g[b];
                if (gb < 0) continue;
                real hab = 0.0f;
                for (int i = 0; i < 15; i++) hab += J[30 * i + a] * J[30 * i + b];
                const int idx = ga < gb ? ga * nv + gb : gb * nv + ga;
                H[idx] = to_f(real(H[idx]) + hab);
                if (a == b) c.dc[ga] = to_f(real(c.dc[ga]) + hab);
            }
        }
    }
}

// Whitened IMU cost sum |r|^2 at the given state.
real imu_cost(Ctx &c, const float *R, const float *T, const float *V, const float *BA, const float *BG)
{
    PhaseScope ps(VIO_PHASE_BA_IMU);
    const BaProblem *P = c.P;
    real sum = 0.0f;
    for (int f = 0; f < P->num_imu; f++) {
        const ImuFactor &F = P->imu[f];
        const int ki = F.kf_i, kj = F.kf_j;
        const imu::KfState<float> si = {R + 9 * ki, T + 3 * ki, V + 3 * ki, BA + 3 * ki, BG + 3 * ki};
        const imu::KfState<float> sj = {R + 9 * kj, T + 3 * kj, V + 3 * kj, BA + 3 * kj, BG + 3 * kj};
        real r[15];
        imu::factor_eval<real>(F.pre, si, sj, P->R_bc, P->p_bc, P->gravity, r, static_cast<real *>(nullptr));
        for (int i = 0; i < 15; i++) sum += r[i] * r[i];
    }
    return sum;
}

// One pass: reduced system S, gs (Schur rhs), gc, dc with damping mu.
void build_reduced(Ctx &c, const BaState *s, float mu_f)
{
    const float *R = &s->R[0][0], *T = &s->t[0][0], *rho = s->inv_depth;
    const BaProblem *P = c.P;
    const int nv = c.nv, L = c.L;
    const real mu = mu_f;
    memset(c.Hcc ? c.Hcc : c.S, 0, sizeof(float) * nv * nv);
    memset(c.gs, 0, sizeof(float) * nv);
    memset(c.gc, 0, sizeof(float) * nv);
    memset(c.dc, 0, sizeof(float) * nv);
    c.max_abs_bp = 0.0f;
    {
        PhaseScope ps(VIO_PHASE_BA_LINEARIZE);
        build_pairs(c, R, T);
    }
    for (int p = 0; p < c.np; p++) {
        const int h = P->point_host[p];
        int n;
        {
            PhaseScope ps(VIO_PHASE_BA_LINEARIZE);
            n = gather(c, p, T);
            kern::obs_linearize(n, L, c.Rth, c.tth, c.tt, c.u, c.v, P->point_x[p], P->point_y[p],
                                rho[p], T + 3 * h, c.r, c.Jr, c.Jh, c.Jt, c.z);
            if (c.opt->huber_delta > 0.0f) kern::obs_huber_weight(n, L, c.opt->huber_delta, c.r, c.Jr, c.Jh, c.Jt);
            if (c.vw != 1.0f) kern::obs_scale(n, L, c.vw, c.r, c.Jr, c.Jh, c.Jt);
        }
        PhaseScope ps(VIO_PHASE_BA_SCHUR);
        float hpp, bp;
        float *wt = c.keep_w ? c.sWt + 6 * P->point_obs_begin[p] : c.wt;
        float *wh = c.keep_w ? c.sWh + 6 * p : c.wh;
        const int vh = c.pose_off[h];
        kern::point_accumulate(n, L, c.r, c.Jr, c.Jh, c.Jt, vh, c.vt, nv, c.Hcc ? c.Hcc : c.S, c.gs, c.gc,
                               c.dc, &hpp, &bp, wh, wt);
        // Active bound: rho at its lower clamp and the gradient pushes it further down
        // (bp > 0). The point is held fixed for this step: no elimination, d_rho = 0.
        const float lo = c.opt->min_inv_depth;
        const bool act = lo > 0.0f && real(rho[p]) <= real(lo * 1.0001f) && real(bp) > real(0.0f);
        c.active[p] = act ? 1 : 0;
        if (!act && !c.Hcc) {  // with reuse the elimination runs in reduce_damped
            const real hd = real(hpp) + mu * clampd(hpp);
            const real inv = real(1.0f) / hd;
            kern::schur_rank1(n, vh, c.vt, wh, wt, to_f(inv), bp, nv, c.S, c.gs);
            if (to_f(vabs(bp)) > c.max_abs_bp) c.max_abs_bp = to_f(vabs(bp));
        }
        if (c.keep_w) {
            c.sHpp[p] = hpp;
            c.sBp[p] = bp;
        }
    }
    if (c.vi) imu_accumulate(c, c.Hcc ? c.Hcc : c.S, R, T, &s->v[0][0], &s->ba[0][0], &s->bg[0][0]);
    if (c.Hcc) {
        reduce_damped(c, mu_f);
        return;
    }
    PhaseScope ps(VIO_PHASE_BA_SCHUR);
    for (int i = 0; i < nv; i++) {
        const int k = i * nv + i;
        c.S[k] = to_f(real(c.S[k]) + mu * clampd(c.dc[i]));
    }
}

// Solve S delta = -gs. Returns false if S is not positive definite.
bool solve_reduced(Ctx &c)
{
    PhaseScope ps(VIO_PHASE_BA_SOLVE);
    if (kern::ldlt_factor(c.nv, c.S, c.ldl_d, c.ldl_inv, c.ldl_tmp) != 0) return false;
    for (int i = 0; i < c.nv; i++) c.delta[i] = -c.gs[i];
    kern::ldlt_solve(c.nv, c.S, c.ldl_inv, c.delta);
    return true;
}

// Candidate state and model cost decrease 0.5 (mu dx^T D dx - g^T dx).
float backsub(Ctx &c, const BaState *s, float mu_f)
{
    PhaseScope ps(VIO_PHASE_BA_BACKSUB);
    const BaProblem *P = c.P;
    const int L = c.L;
    const real mu = mu_f;
    c.n_clamped = 0;
    real model = 0.0f;  // sum (mu D dx^2 - g dx)
    for (int i = 0; i < c.nv; i++) {
        const real dx = c.delta[i];
        model += mu * clampd(c.dc[i]) * dx * dx - real(c.gc[i]) * dx;
    }
    // The pair table still holds the relative poses of s (built by build_reduced).
    for (int p = 0; p < c.np; p++) {
        const int h = P->point_host[p];
        const int b = P->point_obs_begin[p];
        if (c.active[p]) {  // held at its bound this step
            c.candRho[p] = s->inv_depth[p];
            continue;
        }
        float hpp, bp;
        const float *wh, *wt;
        int n;
        if (c.keep_w) {
            n = P->point_obs_begin[p + 1] - b;
            for (int i = 0; i < n; i++) c.vt[i] = c.pose_off[P->obs_kf[b + i]];
            hpp = c.sHpp[p];
            bp = c.sBp[p];
            wh = c.sWh + 6 * p;
            wt = c.sWt + 6 * b;
        } else {  // recompute W from the Jacobians
            n = gather(c, p, &s->t[0][0]);
            kern::obs_linearize(n, L, c.Rth, c.tth, c.tt, c.u, c.v, P->point_x[p], P->point_y[p],
                                s->inv_depth[p], &s->t[h][0], c.r, c.Jr, c.Jh, c.Jt, c.z);
            if (c.opt->huber_delta > 0.0f) kern::obs_huber_weight(n, L, c.opt->huber_delta, c.r, c.Jr, c.Jh, c.Jt);
            if (c.vw != 1.0f) kern::obs_scale(n, L, c.vw, c.r, c.Jr, c.Jh, c.Jt);
            kern::point_coupling(n, L, c.r, c.Jr, c.Jh, c.Jt, &hpp, &bp, c.wh, c.wt);
            wh = c.wh;
            wt = c.wt;
        }
        const real dp = clampd(hpp);
        const real inv = real(1.0f) / (real(hpp) + mu * dp);
        const real drho = kern::point_backsub(n, c.pose_off[h], c.vt, wh, wt, to_f(inv), bp, c.delta);
        model += mu * dp * drho * drho - real(bp) * drho;
        real rn = real(s->inv_depth[p]) + drho;
        if (c.opt->min_inv_depth > 0.0f) {
            const bool low = rn < real(c.opt->min_inv_depth);
            c.n_clamped += low ? 1 : 0;
            rn = vselect(low, real(c.opt->min_inv_depth), rn);
        }
        c.candRho[p] = to_f(rn);
    }
    for (int k = 0; k < c.nkf; k++) {
        memcpy(c.candR + 9 * k, s->R[k], sizeof(float) * 9);
        const int vo = c.pose_off[k];
        if (vo < 0) {
            memcpy(c.candT + 3 * k, s->t[k], sizeof(float) * 3);
            continue;
        }
        kern::rotate_left(c.delta + vo, c.candR + 9 * k);
        for (int i = 0; i < 3; i++) c.candT[3 * k + i] = to_f(real(s->t[k][i]) + c.delta[vo + 3 + i]);
    }
    if (c.vi)
        for (int k = 0; k < c.nkf; k++) {
            const int o = c.vb_off[k];
            for (int i = 0; i < 3; i++) {
                c.candV[3 * k + i] = to_f(real(s->v[k][i]) + c.delta[o + i]);
                c.candBa[3 * k + i] = to_f(real(s->ba[k][i]) + c.delta[o + 3 + i]);
                c.candBg[3 * k + i] = to_f(real(s->bg[k][i]) + c.delta[o + 6 + i]);
            }
        }
    return to_f(real(0.5f) * model);
}

// SSE at (R, T, rho). *behind = observations with X'_z <= 0 plus points with rho <= 0.
float evaluate(Ctx &c, const float *R, const float *T, const float *rho, const float *V, const float *BA,
               const float *BG, int *behind, float *imu_part = nullptr)
{
    PhaseScope ps(VIO_PHASE_BA_EVAL);
    const BaProblem *P = c.P;
    build_pairs(c, R, T);
    real sse = 0.0f;
    int bad = 0;
    for (int p = 0; p < c.np; p++) {
        const int h = P->point_host[p];
        const int n = gather(c, p, T);
        sse += kern::obs_residual(n, c.L, c.Rth, c.tt, c.u, c.v, P->point_x[p], P->point_y[p], rho[p],
                                  T + 3 * h, c.z, c.opt->huber_delta);
        bad += (rho[p] > 0.0f) ? 0 : 1;
        for (int i = 0; i < n; i++) bad += (c.z[i] > 0.0f) ? 0 : 1;
    }
    *behind = bad;
    if (c.vw != 1.0f) sse = sse * real(c.vw * c.vw);
    if (c.vi) {
        const real ic = imu_cost(c, R, T, V, BA, BG);
        if (imu_part) *imu_part = to_f(ic);
        sse += ic;
    }
    return to_f(sse);
}

// Move the world origin to the fixed keyframe's camera center c_f = -R_f^T t_f
// (translation only: rotations, velocities and gravity are unchanged):
// t_k <- t_k + R_k c_f. Keeps float32 coordinates small when the window is far from
// the origin. Inverse depths are host-relative and unchanged.
void gauge_center(const float *Rf, const float *tf, float *cf)
{
    for (int i = 0; i < 3; i++) cf[i] = to_f(-(real(Rf[i]) * tf[0] + real(Rf[3 + i]) * tf[1] + real(Rf[6 + i]) * tf[2]));
}
void to_local(BaState *s, int nkf, int f, const float *cf)
{
    PhaseScope ps(VIO_PHASE_BA_LINEARIZE);
    for (int k = 0; k < nkf; k++)
        for (int i = 0; i < 3; i++)
            s->t[k][i] = to_f(real(s->t[k][i]) + (real(s->R[k][3 * i]) * cf[0] + real(s->R[k][3 * i + 1]) * cf[1] +
                                                   real(s->R[k][3 * i + 2]) * cf[2]));
    for (int i = 0; i < 3; i++) s->t[f][i] = 0.0f;
}

// Inverse of to_local: t_k <- t_k' - R_k c_f.
void to_world(BaState *s, int nkf, int f, const float *cf, const float *tf)
{
    PhaseScope ps(VIO_PHASE_BA_BACKSUB);
    for (int k = 0; k < nkf; k++)
        for (int i = 0; i < 3; i++)
            s->t[k][i] = to_f(real(s->t[k][i]) - (real(s->R[k][3 * i]) * cf[0] + real(s->R[k][3 * i + 1]) * cf[1] +
                                                   real(s->R[k][3 * i + 2]) * cf[2]));
    memcpy(s->t[f], tf, sizeof(float) * 3);  // the fixed keyframe comes back bit-exact
}

}  // namespace

extern "C" void ba_default_options(BaOptions *o)
{
    o->max_iterations = 50;
    o->function_tolerance = 1e-6f;
    o->gradient_tolerance = 1e-10f;
    o->initial_radius = 1e4f;
    o->min_relative_decrease = 1e-3f;
    o->min_inv_depth = 1e-3f;
    o->huber_delta = 0.0f;
    o->fixed_kf = 0;
    o->store_w = 0;
    o->max_ops = 0;
    o->model_stop = 1;
    o->reuse_linearization = 0;
}

extern "C" int ba_solve(const BaProblem *P, BaState *s, VioArena *arena, const BaOptions *opt,
                        BaReport *rep)
{
    memset(rep, 0, sizeof(*rep));
    if (!arena || !validate(P, s, opt)) return rep->status = BA_ERR_INPUT;
    const size_t mark = vio_arena_mark(arena);
    const size_t peak_before = arena->peak;
    arena->peak = arena->used;

    Ctx c;
    memset(&c, 0, sizeof(c));
    c.P = P;
    c.opt = opt;
    c.nkf = P->num_kf;
    c.np = P->num_points;
    c.vi = P->num_imu > 0;
    c.vw = (P->vision_weight > 0.0f) ? P->vision_weight : 1.0f;
    c.L = pad_lanes(VIO_MAX_OBS_PER_POINT);
    c.keep_w = opt->store_w || opt->reuse_linearization;
    c.nv = 0;
    for (int k = 0; k < c.nkf; k++) {
        c.pose_off[k] = (k == opt->fixed_kf) ? -1 : c.nv;
        if (k != opt->fixed_kf) c.nv += 6;
        c.vb_off[k] = c.vi ? c.nv : -1;
        if (c.vi) c.nv += 9;
    }

    int status = BA_MAX_ITERATIONS;
    float tf[3], cf[3];
    memcpy(tf, s->t[opt->fixed_kf], sizeof(tf));
    if (!alloc(c, arena)) {
        status = BA_ERR_ARENA;
    } else {
        gauge_center(s->R[opt->fixed_kf], tf, cf);
        to_local(s, c.nkf, opt->fixed_kf, cf);
        if (opt->min_inv_depth > 0.0f)  // start feasible
            for (int p = 0; p < c.np; p++)
                if (s->inv_depth[p] < opt->min_inv_depth) {
                    s->inv_depth[p] = opt->min_inv_depth;
                    rep->clamped++;
                }
        int behind = 0, behind_new = 0;
        float imu_sse = 0.0f;
        float sse = evaluate(c, &s->R[0][0], &s->t[0][0], s->inv_depth, &s->v[0][0], &s->ba[0][0], &s->bg[0][0],
                             &behind, &imu_sse);
        rep->initial_sse = sse;
        if (!(sse == sse) || sse > 3.0e38f) status = BA_ERR_NONFINITE;
        float radius = opt->initial_radius, decrease = 2.0f;
        bool need_build = true;
        BaOpEstimate est = {0, 0, 0};
        ba_estimate_ops(P, opt, &est);
        rep->est_ops = est.initial;
        while (status == BA_MAX_ITERATIONS && rep->iterations < opt->max_iterations) {
            const float mu = 1.0f / radius;
            // do not start a pass that could overrun the budget
            const unsigned long pass = need_build ? est.iteration : est.reuse;
            if (opt->max_ops > 0 && rep->est_ops + pass > opt->max_ops) {
                status = BA_BUDGET;
                break;
            }
            rep->est_ops += pass;
            if (need_build) {
                build_reduced(c, s, mu);
                rep->linearizations++;
            } else {
                reduce_damped(c, mu);  // rejected step: same linearization, new damping
            }
            need_build = !opt->reuse_linearization;  // updated below after the step
            float gmax = c.max_abs_bp;
            for (int i = 0; i < c.nv; i++) {
                const float ag = c.gc[i] < 0.0f ? -c.gc[i] : c.gc[i];
                if (ag > gmax) gmax = ag;
            }
            if (gmax <= opt->gradient_tolerance) {
                status = BA_CONVERGED_GRADIENT;
                break;
            }
            rep->iterations++;
            bool accept = false;
            float sse_new = sse;
            float model = -1.0f;
            float cand_imu = imu_sse;
            if (!solve_reduced(c)) {
                rep->ldlt_failures++;
            } else {
                model = backsub(c, s, mu);
                float imu_new = 0.0f;
                sse_new = evaluate(c, c.candR, c.candT, c.candRho, c.candV, c.candBa, c.candBg, &behind_new, &imu_new);
                if (sse_new == sse_new) cand_imu = imu_new;
                if (behind_new > behind) {  // a step may not put more points behind cameras
                    rep->cheirality_rejects++;
                } else if (model > 0.0f && sse_new == sse_new) {
                    const float actual = 0.5f * (sse - sse_new);
                    const float ratio = actual / model;
                    accept = ratio > opt->min_relative_decrease;
                    if (accept) {
                        const float t = 2.0f * ratio - 1.0f;
                        const float f = 1.0f - t * t * t;
                        radius = radius / (f > 1.0f / 3.0f ? f : 1.0f / 3.0f);
                        if (radius > kMaxRadius) radius = kMaxRadius;
                        decrease = 2.0f;
                    }
                }
            }
            if (accept) {
                for (int k = 0; k < c.nkf; k++) {
                    memcpy(s->R[k], c.candR + 9 * k, sizeof(float) * 9);
                    memcpy(s->t[k], c.candT + 3 * k, sizeof(float) * 3);
                }
                memcpy(s->inv_depth, c.candRho, sizeof(float) * c.np);
                if (c.vi) {
                    memcpy(&s->v[0][0], c.candV, sizeof(float) * 3 * c.nkf);
                    memcpy(&s->ba[0][0], c.candBa, sizeof(float) * 3 * c.nkf);
                    memcpy(&s->bg[0][0], c.candBg, sizeof(float) * 3 * c.nkf);
                }
                imu_sse = cand_imu;
                rep->successful++;
                rep->clamped += c.n_clamped;
                behind = behind_new;
                const float dcost = 0.5f * (sse - sse_new);
                const float cost = 0.5f * sse;
                sse = sse_new;
                if (dcost <= opt->function_tolerance * cost) status = BA_CONVERGED_FUNCTION;
                rep->final_rejects = 0;
                need_build = true;
            } else {
                rep->final_rejects++;
                radius /= decrease;
                decrease *= 2.0f;
                if (radius < kMinRadius) status = BA_RADIUS_UNDERFLOW;
            }
            // The step's predicted decrease is below the function tolerance: no step at
            // this or a smaller radius can change the cost by more, and float32 cannot
            // resolve the actual change reliably (E2: half the passes were such rejects).
            if (opt->model_stop && status == BA_MAX_ITERATIONS && model >= 0.0f &&
                model <= opt->function_tolerance * 0.5f * sse)
                status = BA_CONVERGED_FUNCTION;
        }
        rep->final_sse = sse;
        rep->final_imu_sse = imu_sse;
        to_world(s, c.nkf, opt->fixed_kf, cf, tf);
    }
    rep->arena_used_peak = arena->peak - mark;
    if (peak_before > arena->peak) arena->peak = peak_before;
    vio_arena_release(arena, mark);
    rep->status = status;
    return status;
}

extern "C" void ba_estimate_ops(const BaProblem *P, const BaOptions *o, BaOpEstimate *out)
{
    // Exact fit on the op-count build (E2: 6.6k windows, 3..11 KF, gauge KF 0/5/10;
    // per-iteration cost from the difference of 2- and 1-iteration runs).
    // Per iteration, (no loss | Huber):
    //   linearize  (89|120) obs + (6|7) np + 63 k (k - 1)
    //   schur      -94 obs + 300 obs_hf + 288 obs_tf + 72 blocks + 2 np - 12 np_hf + 12 k - 12
    //   solve      LDL^T factor + solve, nv = 6 (k - 1)
    //   backsub    (139|170) obs + 12 obs_tf + (16|17) np + 12 np_hf + 127 k - 126
    //   eval       (29|32) obs + 8 np + 63 k (k - 1)
    //   (store_w / reuse: backsub 12 obs_tf + 10 np + 12 np_hf + 127 k - 126)
    // Once: one evaluation + gauge shift to/from the fixed keyframe (18 k each).
    // k = keyframes; obs_hf / obs_tf: observations whose host / target keyframe is free;
    // np_hf: points with a free host; blocks: sum over points of m(m+1)/2, m = free
    // keyframes touched by the point (host + targets).
    const bool hub = o->huber_delta > 0.0f;
    const unsigned long k = static_cast<unsigned long>(P->num_kf);
    const unsigned long nv = 6 * (k - 1);
    unsigned long obs = 0, obs_hf = 0, obs_tf = 0, blocks = 0;
    for (int p = 0; p < P->num_points; p++) {
        const bool hf = P->point_host[p] != o->fixed_kf;
        unsigned long m = hf ? 1 : 0, tf = 0;
        const int b = P->point_obs_begin[p], e = P->point_obs_begin[p + 1];
        for (int i = b; i < e; i++) tf += P->obs_kf[i] != o->fixed_kf ? 1 : 0;
        m += tf;
        obs += static_cast<unsigned long>(e - b);
        obs_tf += tf;
        if (hf) obs_hf += static_cast<unsigned long>(e - b);
        blocks += m * (m + 1) / 2;
    }
    const unsigned long np = static_cast<unsigned long>(P->num_points);
    // ldlt_factor: sum_j 3j + (nv-1-j)(2j+1); ldlt_solve: 2 nv (nv-1) + nv
    unsigned long ldlt = 2 * nv * (nv - 1) + nv;
    for (unsigned long j = 0; j < nv; j++) ldlt += 3 * j + (nv - 1 - j) * (2 * j + 1);
    out->initial = (hub ? 32 : 29) * obs + 8 * np + 63 * k * (k - 1) + 2 * 18 * k;
    // phase sums; np_hf cancels (schur -12, backsub +12)
    out->iteration = (hub ? 228 : 163) * obs + 300 * (obs_hf + obs_tf) + 72 * blocks +
                     (hub ? 34 : 32) * np + 126 * k * k + 13 * k - 138 + ldlt;
    // W kept (store_w or reuse_linearization): back-substitution reads W instead of
    // recomputing it, i.e. 12 obs_tf + 10 np + 12 np_hf + 127 k - 126.
    const bool keep_w = o->store_w || o->reuse_linearization;
    if (keep_w) out->iteration -= (hub ? 170 : 139) * obs + (hub ? 7 : 6) * np;
    // Pass after a rejected step (reuse): Schur rank-1 + damping + solve + back-substitution
    // + evaluation; no linearization, no accumulation.
    out->reuse = (hub ? 32 : 29) * obs + 72 * blocks + 20 * np + 63 * k * k + 76 * k - 138 + ldlt;
    if (!o->reuse_linearization) out->reuse = out->iteration;
}

extern "C" float ba_sse(const BaProblem *P, const BaState *s)
{
    // Not on the hot path: stack buffers, one observation at a time.
    float Rth[9], tt[3], z[1];
    real sse = 0.0f;
    for (int p = 0; p < P->num_points; p++) {
        const int h = P->point_host[p];
        const float *Rh = s->R[h];
        for (int k = P->point_obs_begin[p]; k < P->point_obs_begin[p + 1]; k++) {
            const int t = P->obs_kf[k];
            const float *Rt = s->R[t];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    Rth[3 * i + j] = Rt[3 * i] * Rh[3 * j] + Rt[3 * i + 1] * Rh[3 * j + 1] + Rt[3 * i + 2] * Rh[3 * j + 2];
            for (int i = 0; i < 3; i++) tt[i] = s->t[t][i];
            sse += kern::obs_residual(1, 1, Rth, tt, P->obs_u + k, P->obs_v + k, P->point_x[p],
                                      P->point_y[p], s->inv_depth[p], s->t[h], z);
        }
    }
    return to_f(sse);
}
