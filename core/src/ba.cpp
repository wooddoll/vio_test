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
    // Reduced-system layout (see layout()): pose (6, absent for the fixed keyframe),
    // velocity (3) and biases (6, per keyframe or shared) of each keyframe.
    int pose_off[VIO_MAX_BA_KF];  // -1 for the fixed keyframe and map keyframes
    int v_off[VIO_MAX_BA_KF];     // visual-inertial mode only (-1 for map keyframes)
    int b_off[VIO_MAX_BA_KF];     // [ba, bg]; the same offset for all keyframes when shared
    int pstride;                  // keyframe stride of the pair tables (VIO_MAX_KF, or VIO_MAX_BA_KF with map keyframes)
    int nmap;                     // map keyframes (P->kf_fixed)
    bool vi;                   // visual-inertial mode
    bool shared;               // one bias pair for the window
    int *env_first;            // envelope LDL^T (VI, !vi_dense): first column of each row
    // prior (P->prior): global index of each prior variable (-1: fixed pose), scratch
    const BaPrior *prior;
    int *pmap;
    float *pH, *pdx, *pg;
    float cf[3];               // current gauge shift: t_local = t_world + R c_f
    int gauge4;                // free_gauge == 2: anchor keyframe (penalised yaw + position), else -1
    float gu[3];               // anchor camera-frame gravity direction (yaw axis), set per build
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

// Visual-inertial when there are IMU factors, or when a visual-inertial prior carries the
// velocity/bias states (prior-only marginalization of a frame without its IMU factors).
inline bool problem_vi(const BaProblem *P)
{
    return P->num_imu > 0 || (P->prior && P->prior->num_kf > 0 && P->prior->vi);
}

bool validate(const BaProblem *P, const BaState *s, const BaOptions *o)
{
    if (!P || !s || !o || !s->inv_depth) return false;
    if (P->num_kf < 2 || P->num_kf > (P->kf_fixed ? VIO_MAX_BA_KF : VIO_MAX_KF)) return false;
    if (o->fixed_kf < 0 || o->fixed_kf >= P->num_kf) return false;
    if (P->kf_fixed) {
        int nfree = 0;
        for (int k = 0; k < P->num_kf; k++) nfree += P->kf_fixed[k] ? 0 : 1;
        if (nfree < 1 || nfree > VIO_MAX_KF || P->kf_fixed[o->fixed_kf]) return false;
        for (int f = 0; f < P->num_imu; f++)
            if (P->kf_fixed[P->imu[f].kf_i] || P->kf_fixed[P->imu[f].kf_j]) return false;
        if (P->prior)
            for (int i = 0; i < P->prior->num_kf; i++)
                if (P->kf_fixed[P->prior->kf[i]]) return false;
    }
    if (P->num_points < 0 || P->num_points > VIO_MAX_LANDMARKS || P->num_obs < 0) return false;
    if (P->point_obs_begin[0] != 0 || P->point_obs_begin[P->num_points] != P->num_obs) return false;
    for (int p = 0; p < P->num_points; p++) {
        const int b = P->point_obs_begin[p], e = P->point_obs_begin[p + 1];
        if (e < b || e - b > VIO_MAX_OBS_PER_POINT || P->point_host[p] >= P->num_kf) return false;
        for (int k = b; k < e; k++)
            if (P->obs_kf[k] >= P->num_kf || P->obs_kf[k] == P->point_host[p]) return false;
    }
    if (P->num_imu < 0 || (P->num_imu > 0 && !P->imu)) return false;
    if (P->prior && P->prior->num_kf > 0) {
        const BaPrior *pr = P->prior;
        const bool vi = problem_vi(P);
        if (pr->num_kf > P->num_kf || pr->num_kf > VIO_PRIOR_MAX_KF) return false;
        if ((pr->vi != 0) != vi || (vi && (pr->shared_bias != 0) != (P->imu_shared_bias != 0))) return false;
        const int bs = pr->vi ? (pr->shared_bias ? 9 : 15) : 6;
        if (pr->dim != pr->num_kf * bs + (pr->vi && pr->shared_bias ? 6 : 0)) return false;
        for (int i = 0; i < pr->num_kf; i++)
            if (pr->kf[i] < 0 || pr->kf[i] >= P->num_kf || (i > 0 && pr->kf[i] <= pr->kf[i - 1])) return false;
    }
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
    const int npair = c.pstride * c.pstride;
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
    c.env_first = nullptr;
    c.pmap = nullptr;
    c.pH = c.pdx = c.pg = nullptr;
    if (ok && c.prior) {
        const int n = c.prior->dim;
        c.pmap = arena_array<int>(a, n);
        c.pH = arena_array<float>(a, n * n);
        c.pdx = arena_array<float>(a, n);
        c.pg = arena_array<float>(a, n);
        ok = c.pmap && c.pH && c.pdx && c.pg;
    }
    if (ok && c.vi && !c.opt->vi_dense) {
        c.env_first = arena_array<int>(a, nv);
        ok = c.env_first != nullptr;
    }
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
            float *Ro = c.pairR + 9 * (h * c.pstride + t);
            float *To = c.pairT + 3 * (h * c.pstride + t);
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
        const float *Ro = c.pairR + 9 * (h * c.pstride + t);
        const float *To = c.pairT + 3 * (h * c.pstride + t);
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
// 4-DoF gauge (free_gauge == 2): stiff penalty w (I_3 on the anchor's translation increment,
// u u^T on its rotation increment, u = R_a g / |g|). In the local frame the anchor sits at
// the origin, so a world yaw leaves its t unchanged and maps to the rotation increment
// -alpha u, and its camera centre moves by -R_a^T dt: these four directions are the
// visual-inertial null space at the anchor.
void add_gauge(Ctx &c)
{
    if (c.gauge4 < 0) return;
    const int o = c.pose_off[c.gauge4], nv = c.nv;
    float dmax = 1.0f;
    for (int i = 0; i < 6; i++) {
        const float d = c.S[(o + i) * nv + o + i];
        if (d > dmax) dmax = d;
    }
    const real w = real(dmax) * real(1e4f);
    for (int i = 0; i < 3; i++) {
        c.S[(o + 3 + i) * nv + o + 3 + i] = to_f(real(c.S[(o + 3 + i) * nv + o + 3 + i]) + w);
        for (int j = 0; j < 3; j++)
            c.S[(o + i) * nv + o + j] = to_f(real(c.S[(o + i) * nv + o + j]) + w * c.gu[i] * c.gu[j]);
    }
}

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
    add_gauge(c);
}

// Global column of IMU-factor Jacobian column a (0..29: [pose_i, v_i, ba_i, bg_i, pose_j, ...]),
// -1 for the fixed pose.
inline int imu_col(const Ctx &c, int ki, int kj, int a)
{
    const int k = a < 15 ? ki : kj, l = a % 15;
    if (l < 6) return c.pose_off[k] < 0 ? -1 : c.pose_off[k] + l;
    if (l < 9) return c.v_off[k] + l - 6;
    return c.b_off[k] + l - 9;
}

// Global index of prior variable l of block i (-1: fixed pose); see BaPrior for the layout.
inline int prior_col(const Ctx &c, int idx)
{
    const BaPrior *pr = c.prior;
    const int bs = pr->vi ? (pr->shared_bias ? 9 : 15) : 6;
    if (pr->vi && pr->shared_bias && idx >= pr->num_kf * 9) return c.b_off[0] + idx - pr->num_kf * 9;
    const int k = pr->kf[idx / bs], l = idx % bs;
    if (l < 6) return c.pose_off[k] < 0 ? -1 : c.pose_off[k] + l;
    if (l < 9) return c.v_off[k] + l - 6;
    return c.b_off[k] + l - 9;
}

// Rows of the IMU residual that enter the cost: the bias random-walk rows are identically
// zero with a shared bias.
inline int imu_rows(const Ctx &c) { return c.shared ? 9 : 15; }

// IMU factors: whitened residual r and Jacobian J (rows x 30) per factor; columns with the
// same global variable (shared bias) are merged, then J^T J goes into the upper triangle of
// H (S, or Hcc with reuse), J^T r into gs and gc, diag(J^T J) into dc.
void imu_accumulate(Ctx &c, float *H, const float *R, const float *T, const float *V, const float *BA,
                    const float *BG, int only_kf = -1, real *cost = nullptr)
{
    PhaseScope ps(VIO_PHASE_BA_IMU);
    const BaProblem *P = c.P;
    const int nv = c.nv, nr = imu_rows(c);
    for (int f = 0; f < P->num_imu; f++) {
        const ImuFactor &F = P->imu[f];
        const int ki = F.kf_i, kj = F.kf_j;
        if (only_kf >= 0 && ki != only_kf && kj != only_kf) continue;
        const imu::KfState<float> si = {R + 9 * ki, T + 3 * ki, V + 3 * ki, BA + 3 * ki, BG + 3 * ki};
        const imu::KfState<float> sj = {R + 9 * kj, T + 3 * kj, V + 3 * kj, BA + 3 * kj, BG + 3 * kj};
        real r[15], J[15 * 30];
        imu::factor_eval<real>(F.pre, si, sj, P->R_bc, P->p_bc, P->gravity, r, J);
        if (cost)
            for (int i = 0; i < nr; i++) *cost += r[i] * r[i];
        // merged columns: Jm[i * 30 + m] for global variable g[m]
        int g[30], nm = 0;
        real Jm[15 * 30];
        for (int a = 0; a < 30; a++) {
            const int ga = imu_col(c, ki, kj, a);
            if (ga < 0) continue;
            int m = 0;
            while (m < nm && g[m] != ga) m++;
            if (m == nm) {
                g[nm++] = ga;
                for (int i = 0; i < nr; i++) Jm[30 * i + m] = J[30 * i + a];
            } else {
                for (int i = 0; i < nr; i++) Jm[30 * i + m] += J[30 * i + a];
            }
        }
        for (int a = 0; a < nm; a++) {
            const int ga = g[a];
            real gr = 0.0f;
            for (int i = 0; i < nr; i++) gr += Jm[30 * i + a] * r[i];
            c.gs[ga] = to_f(real(c.gs[ga]) + gr);
            c.gc[ga] = to_f(real(c.gc[ga]) + gr);
            for (int b = a; b < nm; b++) {
                const int gb = g[b];
                real hab = 0.0f;
                for (int i = 0; i < nr; i++) hab += Jm[30 * i + a] * Jm[30 * i + b];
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
        for (int i = 0; i < imu_rows(c); i++) sum += r[i] * r[i];
    }
    return sum;
}

// ---- marginalization prior ------------------------------------------------------------
inline int prior_block(const BaPrior *pr) { return pr->vi ? (pr->shared_bias ? 9 : 15) : 6; }

// Global index of every prior variable in the current layout (-1: fixed pose).
void prior_map(Ctx &c)
{
    for (int i = 0; i < c.prior->dim; i++) c.pmap[i] = prior_col(c, i);
}

// dx = x [-] x_lin at the solver-local state (t_w = t - R c_f).
void prior_dx(const Ctx &c, const float *R, const float *T, const float *V, const float *BA, const float *BG,
              float *dx)
{
    const BaPrior *pr = c.prior;
    const int bs = prior_block(pr);
    for (int i = 0; i < pr->num_kf; i++) {
        const int k = pr->kf[i];
        const float *Rk = R + 9 * k, *Rl = pr->R_lin[i];
        real M[9], w[3];
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                M[3 * a + b] = real(Rk[3 * a]) * Rl[3 * b] + real(Rk[3 * a + 1]) * Rl[3 * b + 1] +
                               real(Rk[3 * a + 2]) * Rl[3 * b + 2];  // R R_lin^T
        imu::so3_log(M, w);
        float *d = dx + i * bs;
        for (int a = 0; a < 3; a++) {
            d[a] = to_f(w[a]);
            const real rc = real(Rk[3 * a]) * c.cf[0] + real(Rk[3 * a + 1]) * c.cf[1] + real(Rk[3 * a + 2]) * c.cf[2];
            d[3 + a] = to_f(real(T[3 * k + a]) - rc - pr->t_lin[i][a]);
        }
        if (!pr->vi) continue;
        for (int a = 0; a < 3; a++) d[6 + a] = to_f(real(V[3 * k + a]) - pr->v_lin[i][a]);
        if (pr->shared_bias) continue;
        for (int a = 0; a < 3; a++) {
            d[9 + a] = to_f(real(BA[3 * k + a]) - pr->ba_lin[i][a]);
            d[12 + a] = to_f(real(BG[3 * k + a]) - pr->bg_lin[i][a]);
        }
    }
    if (pr->vi && pr->shared_bias) {
        const int o = pr->num_kf * 9, k = pr->kf[0];
        for (int a = 0; a < 3; a++) {
            dx[o + a] = to_f(real(BA[3 * k + a]) - pr->ba_lin[0][a]);
            dx[o + 3 + a] = to_f(real(BG[3 * k + a]) - pr->bg_lin[0][a]);
        }
    }
}

// Translation-only gauge shift as a change of variables on a quadratic over prior-layout
// variables: per pose block, dx_w = G dx_local with G = [I 0; K I], K = [R c]x.
// sign = +1: (H, g) <- (G^T H G, G^T g);  sign = -1: with G^-1 = [I 0; -K I].
void gauge_quadratic(int n, int bs, int nblk, const float *Rs, int rstride, const int *rsel, const float *cvec,
                     int sign, float *H, float *g)
{
    for (int i = 0; i < nblk; i++) {
        const float *R = Rs + rstride * (rsel ? rsel[i] : i);
        real Rc[3];
        for (int a = 0; a < 3; a++)
            Rc[a] = real(R[3 * a]) * cvec[0] + real(R[3 * a + 1]) * cvec[1] + real(R[3 * a + 2]) * cvec[2];
        if (sign < 0)
            for (int a = 0; a < 3; a++) Rc[a] = -Rc[a];
        // K = [Rc]x: K[a][b]
        const real K[9] = {real(0.0f), -Rc[2], Rc[1], Rc[2], real(0.0f), -Rc[0], -Rc[1], Rc[0], real(0.0f)};
        const int ro = i * bs, to = ro + 3;
        // columns: H[:, rot] += H[:, t] K
        for (int r = 0; r < n; r++) {
            float *h = H + r * n;
            const real t0 = h[to], t1 = h[to + 1], t2 = h[to + 2];
            for (int b = 0; b < 3; b++) h[ro + b] = to_f(real(h[ro + b]) + t0 * K[b] + t1 * K[3 + b] + t2 * K[6 + b]);
        }
        // rows: H[rot, :] += K^T H[t, :]
        for (int col = 0; col < n; col++) {
            const real t0 = H[to * n + col], t1 = H[(to + 1) * n + col], t2 = H[(to + 2) * n + col];
            for (int b = 0; b < 3; b++)
                H[(ro + b) * n + col] = to_f(real(H[(ro + b) * n + col]) + K[b] * t0 + K[3 + b] * t1 + K[6 + b] * t2);
        }
        // g_rot += K^T g_t
        const real g0 = g[to], g1 = g[to + 1], g2 = g[to + 2];
        for (int b = 0; b < 3; b++) g[ro + b] = to_f(real(g[ro + b]) + K[b] * g0 + K[3 + b] * g1 + K[6 + b] * g2);
    }
}

// Prior into the normal equations at the given state: g = b + H dx, mapped through the gauge
// Jacobian, upper triangle of G^T H G into Hs, g into gs / gc, diagonal into dc.
void prior_accumulate(Ctx &c, float *Hs, const float *R, const float *T, const float *V, const float *BA,
                      const float *BG)
{
    PhaseScope ps(VIO_PHASE_BA_PRIOR);
    const BaPrior *pr = c.prior;
    const int n = pr->dim, bs = prior_block(pr), nv = c.nv;
    prior_dx(c, R, T, V, BA, BG, c.pdx);
    for (int i = 0; i < n; i++) {
        real s = pr->b[i];
        for (int j = 0; j < n; j++) s += real(pr->H[i * n + j]) * c.pdx[j];
        c.pg[i] = to_f(s);
    }
    memcpy(c.pH, pr->H, sizeof(float) * n * n);
    gauge_quadratic(n, bs, pr->num_kf, R, 9, pr->kf, c.cf, +1, c.pH, c.pg);
    for (int i = 0; i < n; i++) {
        const int gi = c.pmap[i];
        if (gi < 0) continue;
        c.gs[gi] = to_f(real(c.gs[gi]) + c.pg[i]);
        c.gc[gi] = to_f(real(c.gc[gi]) + c.pg[i]);
        for (int j = 0; j < n; j++) {
            const int gj = c.pmap[j];
            if (gj < gi) continue;  // upper triangle (gj == gi only for j == i)
            Hs[gi * nv + gj] = to_f(real(Hs[gi * nv + gj]) + c.pH[i * n + j]);
        }
        c.dc[gi] = to_f(real(c.dc[gi]) + c.pH[i * n + i]);
    }
}

real prior_cost(Ctx &c, const float *R, const float *T, const float *V, const float *BA, const float *BG)
{
    PhaseScope ps(VIO_PHASE_BA_PRIOR);
    const BaPrior *pr = c.prior;
    const int n = pr->dim;
    prior_dx(c, R, T, V, BA, BG, c.pdx);
    real s = pr->c;
    for (int i = 0; i < n; i++) {
        real hx = real(2.0f) * pr->b[i];
        for (int j = 0; j < n; j++) hx += real(pr->H[i * n + j]) * c.pdx[j];
        s += hx * c.pdx[i];
    }
    return s;
}

// One pass: reduced system S, gs (Schur rhs), gc, dc with damping mu.
void build_reduced(Ctx &c, const BaState *s, float mu_f)
{
    if (c.gauge4 >= 0) {
        const float *Ra = s->R[c.gauge4], *g = c.P->gravity;
        real u[3], n2 = real(0.0f);
        for (int i = 0; i < 3; i++) {
            u[i] = real(Ra[3 * i]) * g[0] + real(Ra[3 * i + 1]) * g[1] + real(Ra[3 * i + 2]) * g[2];
            n2 += u[i] * u[i];
        }
        const real inv = real(1.0f) / vsqrt(n2);
        for (int i = 0; i < 3; i++) c.gu[i] = to_f(u[i] * inv);
    }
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
    if (c.prior) prior_accumulate(c, c.Hcc ? c.Hcc : c.S, R, T, &s->v[0][0], &s->ba[0][0], &s->bg[0][0]);
    if (c.Hcc) {
        reduce_damped(c, mu_f);
        return;
    }
    PhaseScope ps(VIO_PHASE_BA_SCHUR);
    for (int i = 0; i < nv; i++) {
        const int k = i * nv + i;
        c.S[k] = to_f(real(c.S[k]) + mu * clampd(c.dc[i]));
    }
    add_gauge(c);
}

// Solve S delta = -gs. Returns false if S is not positive definite.
bool solve_reduced(Ctx &c)
{
    PhaseScope ps(VIO_PHASE_BA_SOLVE);
    for (int i = 0; i < c.nv; i++) c.delta[i] = -c.gs[i];
    if (c.env_first) {
        if (kern::ldlt_factor_env(c.nv, c.S, c.env_first, c.ldl_d, c.ldl_inv, c.ldl_tmp) != 0) return false;
        kern::ldlt_solve_env(c.nv, c.S, c.env_first, c.ldl_inv, c.delta);
        return true;
    }
    if (kern::ldlt_factor(c.nv, c.S, c.ldl_d, c.ldl_inv, c.ldl_tmp) != 0) return false;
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
            const int vo = c.v_off[k], bo = c.b_off[k];
            for (int i = 0; i < 3; i++) {  // map keyframes (offset -1) keep their values
                c.candV[3 * k + i] = vo < 0 ? s->v[k][i] : to_f(real(s->v[k][i]) + c.delta[vo + i]);
                c.candBa[3 * k + i] = bo < 0 ? s->ba[k][i] : to_f(real(s->ba[k][i]) + c.delta[bo + i]);
                c.candBg[3 * k + i] = bo < 0 ? s->bg[k][i] : to_f(real(s->bg[k][i]) + c.delta[bo + 3 + i]);
            }
        }
    return to_f(real(0.5f) * model);
}

// SSE at (R, T, rho). *behind = observations with X'_z <= 0 plus points with rho <= 0.
float evaluate(Ctx &c, const float *R, const float *T, const float *rho, const float *V, const float *BA,
               const float *BG, int *behind, float *imu_part = nullptr, float *prior_part = nullptr)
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
    if (c.prior) {
        const real pc = prior_cost(c, R, T, V, BA, BG);
        if (prior_part) *prior_part = to_f(pc);
        sse += pc;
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
void to_world(BaState *s, int nkf, int f, const float *cf, const float *tf, bool restore = true)
{
    PhaseScope ps(VIO_PHASE_BA_BACKSUB);
    for (int k = 0; k < nkf; k++)
        for (int i = 0; i < 3; i++)
            s->t[k][i] = to_f(real(s->t[k][i]) - (real(s->R[k][3 * i]) * cf[0] + real(s->R[k][3 * i + 1]) * cf[1] +
                                                   real(s->R[k][3 * i + 2]) * cf[2]));
    if (restore) memcpy(s->t[f], tf, sizeof(float) * 3);  // the fixed keyframe comes back bit-exact
}

// Variable layout. Vision-only: the free poses. Visual-inertial, vi_dense = 0: velocities and
// per-keyframe biases in keyframe order, then the poses, then the shared bias. The
// velocity / bias rows couple only to neighbouring keyframes, so their LDL^T rows are short
// and the poses' rows start at their first IMU neighbour (envelope, env_first). vi_dense = 1:
// per keyframe [pose, v, b], dense LDL^T.
void layout(Ctx &c, int fixed_kf)
{
    c.nv = 0;
    const bool dense = !c.vi || c.opt->vi_dense;
    const uint8_t *mk = c.P->kf_fixed;
    for (int k = 0; k < c.nkf; k++) {
        c.v_off[k] = c.b_off[k] = -1;
        if (mk && mk[k]) {  // map keyframe: no variables
            c.pose_off[k] = -1;
            continue;
        }
        if (!dense) {
            c.v_off[k] = c.nv;
            c.nv += 3;
            if (!c.shared) {
                c.b_off[k] = c.nv;
                c.nv += 6;
            }
            continue;
        }
        c.pose_off[k] = (k == fixed_kf) ? -1 : c.nv;
        if (k != fixed_kf) c.nv += 6;
        if (c.vi) {
            c.v_off[k] = c.nv;
            c.nv += 3;
            if (!c.shared) {
                c.b_off[k] = c.nv;
                c.nv += 6;
            }
        }
    }
    if (!dense)
        for (int k = 0; k < c.nkf; k++) {
            if (mk && mk[k]) continue;
            c.pose_off[k] = (k == fixed_kf) ? -1 : c.nv;
            if (k != fixed_kf) c.nv += 6;
        }
    if (c.vi && c.shared) {
        for (int k = 0; k < c.nkf; k++)
            if (!(mk && mk[k])) c.b_off[k] = c.nv;
        c.nv += 6;
    }
}

// Envelope of the reduced system: the pose block is dense (shared points), each IMU factor
// couples all variables of its two keyframes (and the shared bias).
void build_envelope(Ctx &c)
{
    int *f = c.env_first;
    for (int i = 0; i < c.nv; i++) f[i] = i;
    int pmin = c.nv;
    for (int k = 0; k < c.nkf; k++)
        if (c.pose_off[k] >= 0 && c.pose_off[k] < pmin) pmin = c.pose_off[k];
    for (int k = 0; k < c.nkf; k++)
        for (int l = 0; l < 6 && c.pose_off[k] >= 0; l++)
            if (pmin < f[c.pose_off[k] + l]) f[c.pose_off[k] + l] = pmin;
    for (int fi = 0; fi < c.P->num_imu; fi++) {
        const int ki = c.P->imu[fi].kf_i, kj = c.P->imu[fi].kf_j;
        int lo = c.nv;
        for (int a = 0; a < 30; a++) {
            const int g = imu_col(c, ki, kj, a);
            if (g >= 0 && g < lo) lo = g;
        }
        for (int a = 0; a < 30; a++) {
            const int g = imu_col(c, ki, kj, a);
            if (g >= 0 && lo < f[g]) f[g] = lo;
        }
    }
    if (c.prior) {  // the prior couples all its variables
        int lo = c.nv;
        for (int i = 0; i < c.prior->dim; i++) {
            const int g = prior_col(c, i);
            if (g >= 0 && g < lo) lo = g;
        }
        for (int i = 0; i < c.prior->dim; i++) {
            const int g = prior_col(c, i);
            if (g >= 0 && lo < f[g]) f[g] = lo;
        }
    }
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
    o->free_gauge = 0;
    o->store_w = 0;
    o->max_ops = 0;
    o->model_stop = 1;
    o->reuse_linearization = 0;
    o->vi_dense = 0;
    o->map_gauge4 = 0;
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
    c.gauge4 = -1;
    c.P = P;
    c.opt = opt;
    c.nkf = P->num_kf;
    c.np = P->num_points;
    c.vi = problem_vi(P);
    c.vw = (P->vision_weight > 0.0f) ? P->vision_weight : 1.0f;
    c.L = pad_lanes(VIO_MAX_OBS_PER_POINT);
    c.keep_w = opt->store_w || opt->reuse_linearization;
    c.shared = c.vi && P->imu_shared_bias;
    c.prior = (P->prior && P->prior->num_kf > 0) ? P->prior : nullptr;
    c.nmap = 0;
    if (P->kf_fixed)
        for (int k = 0; k < c.nkf; k++) c.nmap += P->kf_fixed[k] ? 1 : 0;
    c.pstride = c.nmap ? VIO_MAX_BA_KF : VIO_MAX_KF;
    // map keyframes hold the gauge: no fixed window keyframe, no 4-DoF penalty
    // map keyframes hold the gauge unless map_gauge4 keeps the window's 4-DoF penalty
    const int fg = c.nmap ? ((opt->map_gauge4 && c.vi && opt->free_gauge == 2) ? 2 : 1)
                          : ((opt->free_gauge == 2 && !c.vi) ? 0 : opt->free_gauge);
    c.gauge4 = fg == 2 ? opt->fixed_kf : -1;
    layout(c, fg ? -1 : opt->fixed_kf);

    int status = BA_MAX_ITERATIONS;
    float tf[3], cf[3];
    memcpy(tf, s->t[opt->fixed_kf], sizeof(tf));
    if (!alloc(c, arena)) {
        status = BA_ERR_ARENA;
    } else {
        if (c.env_first) build_envelope(c);
        if (c.shared)  // the shared bias starts from keyframe 0's
            for (int k = 1; k < c.nkf; k++) {
                memcpy(s->ba[k], s->ba[0], sizeof(float) * 3);
                memcpy(s->bg[k], s->bg[0], sizeof(float) * 3);
            }
        gauge_center(s->R[opt->fixed_kf], tf, cf);
        to_local(s, c.nkf, opt->fixed_kf, cf);
        memcpy(c.cf, cf, sizeof(cf));
        if (c.prior) prior_map(c);
        if (opt->min_inv_depth > 0.0f)  // start feasible
            for (int p = 0; p < c.np; p++)
                if (s->inv_depth[p] < opt->min_inv_depth) {
                    s->inv_depth[p] = opt->min_inv_depth;
                    rep->clamped++;
                }
        int behind = 0, behind_new = 0;
        float imu_sse = 0.0f, prior_sse = 0.0f;
        float sse = evaluate(c, &s->R[0][0], &s->t[0][0], s->inv_depth, &s->v[0][0], &s->ba[0][0], &s->bg[0][0],
                             &behind, &imu_sse, &prior_sse);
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
            float cand_imu = imu_sse, cand_prior = prior_sse;
            if (!solve_reduced(c)) {
                rep->ldlt_failures++;
            } else {
                model = backsub(c, s, mu);
                float imu_new = 0.0f, prior_new = 0.0f;
                sse_new = evaluate(c, c.candR, c.candT, c.candRho, c.candV, c.candBa, c.candBg, &behind_new, &imu_new,
                                   &prior_new);
                if (sse_new == sse_new) cand_imu = imu_new, cand_prior = prior_new;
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
                prior_sse = cand_prior;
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
        rep->final_radius = radius;
        rep->final_imu_sse = imu_sse;
        rep->final_prior_sse = prior_sse;
        to_world(s, c.nkf, opt->fixed_kf, cf, tf, !fg);
    }
    rep->arena_used_peak = arena->peak - mark;
    if (peak_before > arena->peak) arena->peak = peak_before;
    vio_arena_release(arena, mark);
    rep->status = status;
    return status;
}

namespace {
// ops of ldlt_factor_env + ldlt_solve_env (mul+add, as counted by the op-count build)
unsigned long ldlt_env_ops(int n, const int *first)
{
    unsigned long ops = static_cast<unsigned long>(n);  // scaling by inv_d
    for (int j = 0; j < n; j++) {
        const int fj = first[j];
        ops += 3ul * static_cast<unsigned long>(j - fj) + 2ul * static_cast<unsigned long>(j - fj);  // d_j, forward
        for (int i = j + 1; i < n; i++) {
            const int fi = first[i];
            if (fi > j) continue;
            ops += 2ul * static_cast<unsigned long>(j - (fi > fj ? fi : fj)) + 1;  // L_ij
            ops += 2;  // backward substitution term of column j
        }
    }
    return ops;
}

// IMU factor evaluation (imu::factor_eval<real>), measured on the op-count build
// (test_imu report): with the 15 x 30 Jacobian / residual only.
constexpr unsigned long kImuEvalJ = 5885, kImuEval = 653;
}  // namespace

extern "C" void ba_estimate_ops(const BaProblem *P, const BaOptions *o, BaOpEstimate *out)
{
    // Exact fit on the op-count build (E2: 6.6k windows, 3..11 KF, gauge KF 0/5/10;
    // per-iteration cost from the difference of 2- and 1-iteration runs).
    // Per iteration, (no loss | Huber):
    //   linearize  (89|120) obs + (6|7) np + 63 k (k - 1)
    //   schur      -94 obs + 300 obs_hf + 288 obs_tf + 72 blocks + 2 np - 12 np_hf + 2 nv
    //   solve      LDL^T factor + solve (dense, or envelope in visual-inertial mode)
    //   backsub    (139|170) obs + 12 obs_tf + (16|17) np + 12 np_hf + 6 nv + 91 (k - 1) + 1
    //   eval       (29|32) obs + 8 np + 63 k (k - 1)
    //   (store_w / reuse: backsub 12 obs_tf + 10 np + 12 np_hf + 6 nv + 91 (k - 1) + 1)
    // Once: one evaluation + gauge shift to/from the fixed keyframe (18 k each).
    // k = keyframes, nv = reduced-system size (6 (k - 1) vision-only); obs_hf / obs_tf:
    // observations whose host / target keyframe is free; np_hf: points with a free host;
    // blocks: sum over points of m(m+1)/2, m = free keyframes touched by the point.
    // Weighted vision (vision_weight != 1): 28 obs per Jacobian scaling (linearize, and
    // backsub without W kept) + 1 per evaluation. Visual-inertial mode (E3 step 3, derived
    // from the kernels and checked exactly in test_imu_opcount): per IMU factor
    //   accumulate  kImuEvalJ + dup nr + nm (2 nr + 2) + nm (nm + 1) / 2 (2 nr + 1) + nm
    //   cost        kImuEval + 2 nr                          (every evaluation)
    // with nr residual rows (15, 9 with a shared bias), nm merged columns (30 minus 6 per
    // fixed pose minus dup = 6 shared-bias duplicates); + 1 per evaluation, + 9 k
    // candidate velocity / bias updates per back-substitution.
    const bool hub = o->huber_delta > 0.0f;
    const unsigned long k = static_cast<unsigned long>(P->num_kf);
    Ctx c;
    memset(&c, 0, sizeof(c));
    c.gauge4 = -1;
    c.P = P;
    c.opt = o;
    c.nkf = P->num_kf;
    c.vi = problem_vi(P);
    c.shared = c.vi && P->imu_shared_bias;
    c.prior = (P->prior && P->prior->num_kf > 0) ? P->prior : nullptr;
    c.pstride = VIO_MAX_KF;  // window-only cost model (map keyframes are not counted)
    // free gauge (as in ba_solve): no fixed keyframe; 4-DoF adds a penalty on o->fixed_kf
    const int fg = (o->free_gauge == 2 && !c.vi) ? 0 : o->free_gauge;
    const int fk = fg ? -1 : o->fixed_kf;
    layout(c, fk);
    const unsigned long nv = static_cast<unsigned long>(c.nv);
    unsigned long obs = 0, obs_hf = 0, obs_tf = 0, blocks = 0;
    for (int p = 0; p < P->num_points; p++) {
        const bool hf = P->point_host[p] != fk;
        unsigned long m = hf ? 1 : 0, tf = 0;
        const int b = P->point_obs_begin[p], e = P->point_obs_begin[p + 1];
        for (int i = b; i < e; i++) tf += P->obs_kf[i] != fk ? 1 : 0;
        m += tf;
        obs += static_cast<unsigned long>(e - b);
        obs_tf += tf;
        if (hf) obs_hf += static_cast<unsigned long>(e - b);
        blocks += m * (m + 1) / 2;
    }
    const unsigned long np = static_cast<unsigned long>(P->num_points);
    unsigned long ldlt;
    if (c.vi && !o->vi_dense) {
        int first[VIO_MAX_KF * 15 + 6];
        c.env_first = first;
        build_envelope(c);
        ldlt = ldlt_env_ops(c.nv, first);
    } else {  // ldlt_factor: sum_j 3j + (nv-1-j)(2j+1); ldlt_solve: 2 nv (nv-1) + nv
        ldlt = 2 * nv * (nv - 1) + nv;
        for (unsigned long j = 0; j < nv; j++) ldlt += 3 * j + (nv - 1 - j) * (2 * j + 1);
    }
    const unsigned long kfree = fk >= 0 ? k - 1 : k;
    // damping, model, pose updates; 4-DoF gauge: + 31 for its penalty (add_gauge) per pass
    const unsigned long kterms = 8 * nv + 91 * kfree + 1 + (fg == 2 ? 31 : 0);
    out->initial = (hub ? 32 : 29) * obs + 8 * np + 63 * k * (k - 1) + 2 * 18 * k;
    // phase sums; np_hf cancels (schur -12, backsub +12)
    out->iteration = (hub ? 228 : 163) * obs + 300 * (obs_hf + obs_tf) + 72 * blocks + (hub ? 34 : 32) * np +
                     126 * k * (k - 1) + kterms + ldlt;
    // W kept (store_w or reuse_linearization): back-substitution reads W instead of
    // recomputing it, i.e. 12 obs_tf + 10 np + 12 np_hf + 6 nv + 91 (k - 1) + 1.
    const bool keep_w = o->store_w || o->reuse_linearization;
    if (keep_w) out->iteration -= (hub ? 170 : 139) * obs + (hub ? 7 : 6) * np;
    // Pass after a rejected step (reuse): Schur rank-1 + damping + solve + back-substitution
    // + evaluation; no linearization, no accumulation.
    out->reuse = (hub ? 32 : 29) * obs + 72 * blocks + 20 * np + 63 * k * (k - 1) + kterms + ldlt;
    const float vw = P->vision_weight;
    if (vw > 0.0f && vw != 1.0f) {
        out->initial += 1;
        out->iteration += 28 * obs * (keep_w ? 1 : 2) + 1;
        out->reuse += 1;
    }
    if (c.vi) {
        const unsigned long nr = c.shared ? 9 : 15, dup = c.shared ? 6 : 0;
        unsigned long acc = 0, cost = 0;
        for (int f = 0; f < P->num_imu; f++) {
            const ImuFactor &F = P->imu[f];
            const unsigned long fixed = (F.kf_i == fk ? 6 : 0) + (F.kf_j == fk ? 6 : 0);
            const unsigned long nm = 30 - fixed - dup;
            acc += kImuEvalJ + dup * nr + nm * (2 * nr + 2) + nm * (nm + 1) / 2 * (2 * nr + 1) + nm;
            cost += kImuEval + 2 * nr;
        }
        out->initial += cost + 1;
        out->iteration += acc + cost + 1 + 9 * k;
        out->reuse += cost + 1 + 9 * k;
    }
    if (P->prior && P->prior->num_kf > 0) {
        // prior (E3 step 4): dx per block = R R_lin^T 45 + Log 20 + translation 21
        // (+ 3 velocity, + 6 per-keyframe biases), + 6 shared bias; gradient 2 n^2; gauge
        // Jacobian 33 + 36 n per block; accumulation 3 m + m (m + 1) / 2 over the m prior
        // variables that are not the fixed pose; cost n (2 n + 3) + dx; + 1 per evaluation
        const BaPrior *pr = P->prior;
        const unsigned long n = static_cast<unsigned long>(pr->dim), nb = static_cast<unsigned long>(pr->num_kf);
        unsigned long fixed_in = 0;
        for (int i = 0; i < pr->num_kf; i++) fixed_in += pr->kf[i] == fk ? 6 : 0;
        const unsigned long m = n - fixed_in;
        const unsigned long dx = nb * (86 + (pr->vi ? 3 : 0) + (pr->vi && !pr->shared_bias ? 6 : 0)) +
                                 (pr->vi && pr->shared_bias ? 6 : 0);
        const unsigned long acc = dx + 2 * n * n + nb * (33 + 36 * n) + 3 * m + m * (m + 1) / 2;
        const unsigned long cost = dx + n * (2 * n + 3) + 1;
        out->initial += cost;
        out->iteration += acc + cost;
        out->reuse += cost;
    }
    if (!o->reuse_linearization) out->reuse = out->iteration;
}

namespace {
// Cyclic Jacobi eigen-decomposition of symmetric A (n x n, destroyed: diagonal = eigenvalues),
// V = eigenvectors (columns). float32-friendly (rotations only).
void jacobi_eigen(int n, float *A, float *V, int max_sweeps)
{
    for (int i = 0; i < n * n; i++) V[i] = 0.0f;
    for (int i = 0; i < n; i++) V[i * n + i] = 1.0f;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        real off = 0.0f, diag = 0.0f;
        for (int i = 0; i < n; i++) {
            diag += real(A[i * n + i]) * A[i * n + i];
            for (int j = i + 1; j < n; j++) off += real(A[i * n + j]) * A[i * n + j];
        }
        if (!(to_f(off) > 1e-12f * to_f(diag))) break;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) {
                const real apq = A[p * n + q];
                if (to_f(vabs(apq)) <= 1e-30f) continue;
                const real app = A[p * n + p], aqq = A[q * n + q];
                const real theta = (aqq - app) / (real(2.0f) * apq);
                const real at = vabs(theta);
                const real t0 = real(1.0f) / (at + vsqrt(at * at + real(1.0f)));
                const real t = vselect(theta < real(0.0f), -t0, t0);
                const real cs = real(1.0f) / vsqrt(t * t + real(1.0f)), sn = t * cs;
                for (int k = 0; k < n; k++) {  // A <- J^T A J (columns p, q, then rows p, q)
                    const real akp = A[k * n + p], akq = A[k * n + q];
                    A[k * n + p] = to_f(cs * akp - sn * akq);
                    A[k * n + q] = to_f(sn * akp + cs * akq);
                }
                for (int k = 0; k < n; k++) {
                    const real apk = A[p * n + k], aqk = A[q * n + k];
                    A[p * n + k] = to_f(cs * apk - sn * aqk);
                    A[q * n + k] = to_f(sn * apk + cs * aqk);
                }
                for (int k = 0; k < n; k++) {
                    const real vkp = V[k * n + p], vkq = V[k * n + q];
                    V[k * n + p] = to_f(cs * vkp - sn * vkq);
                    V[k * n + q] = to_f(sn * vkp + cs * vkq);
                }
            }
    }
}

// Solve the small SPD system M X = B in place (k x k, B k x m); false if not PD.
bool small_spd_solve(int k, float *M, float *B, int m, float *d, float *id, float *tmp)
{
    if (kern::ldlt_factor(k, M, d, id, tmp) != 0) return false;
    for (int col = 0; col < m; col++) {
        for (int i = 0; i < k; i++) tmp[i] = B[i * m + col];
        kern::ldlt_solve(k, M, id, tmp);
        for (int i = 0; i < k; i++) B[i * m + col] = tmp[i];
    }
    return true;
}
}  // namespace

// clean = 2: H = D^1/2 A D^1/2 with unit-diagonal A = L P L^T (LDL^T, no pivoting). Pivots
// p_j <= thr (rounding noise or negative: directions that only look informative) are set to 0
// with their column of L; b is projected on the range: b = D^1/2 L beta, beta_j = 0 there.
// Then H <- D^1/2 L P L^T D^1/2. ~n^3/3 mul+add. L (strictly lower) is stored in W (n x n).
namespace {
void ldl_clean(int n, float thr, float *H, float *b, float *W, BaMargReport *rep)
{
    float sc[VIO_MAX_KF * 15 + 6], piv[VIO_MAX_KF * 15 + 6], beta[VIO_MAX_KF * 15 + 6];
    for (int i = 0; i < n; i++) {
        const float h = H[i * n + i];
        sc[i] = h > 0.0f ? to_f(vsqrt(real(h))) : 0.0f;  // D^1/2
    }
    float pmax = 0.0f, pmin = 3e38f;
    rep->negative = 0;
    rep->rank = 0;
    for (int j = 0; j < n; j++) {
        const real ij = sc[j] > 0.0f ? real(1.0f) / real(sc[j]) : real(0.0f);
        real p = real(H[j * n + j]) * ij * ij;
        for (int k = 0; k < j; k++) p -= real(W[j * n + k]) * W[j * n + k] * piv[k];
        const float pf = to_f(p);
        pmax = pf > pmax ? pf : pmax;
        pmin = pf < pmin ? pf : pmin;
        rep->negative += pf < 0.0f ? 1 : 0;
        if (!(pf > thr) || sc[j] == 0.0f) {
            piv[j] = 0.0f;
            for (int i = j + 1; i < n; i++) W[i * n + j] = 0.0f;
            continue;
        }
        piv[j] = pf;
        rep->rank++;
        const real ip = real(1.0f) / p;
        for (int i = j + 1; i < n; i++) {
            const real ii = sc[i] > 0.0f ? real(1.0f) / real(sc[i]) : real(0.0f);
            real a = real(H[i * n + j]) * ii * ij;
            for (int k = 0; k < j; k++) a -= real(W[i * n + k]) * W[j * n + k] * piv[k];
            W[i * n + j] = to_f(a * ip);
        }
    }
    rep->lambda_max = pmax;
    rep->lambda_min = pmin;
    // beta = L^-1 D^-1/2 b, dropped components zeroed, b = D^1/2 L beta
    for (int i = 0; i < n; i++) {
        real v = sc[i] > 0.0f ? real(b[i]) / real(sc[i]) : real(0.0f);
        for (int k = 0; k < i; k++) v -= real(W[i * n + k]) * beta[k];
        beta[i] = to_f(v);
    }
    for (int i = 0; i < n; i++)
        if (piv[i] == 0.0f) beta[i] = 0.0f;
    for (int i = 0; i < n; i++) {
        real v = beta[i];
        for (int k = 0; k < i; k++) v += real(W[i * n + k]) * beta[k];
        b[i] = to_f(v * sc[i]);
    }
    // H = D^1/2 L P L^T D^1/2 (lower triangle, mirrored); L_ii = 1
    for (int i = 0; i < n; i++)
        for (int j = 0; j <= i; j++) {
            real v = real(j == i ? 1.0f : W[i * n + j]) * piv[j];
            for (int k = 0; k < j; k++) v += real(W[i * n + k]) * W[j * n + k] * piv[k];
            const float h = to_f(v * sc[i] * sc[j]);
            H[i * n + j] = H[j * n + i] = h;
        }
}
}  // namespace


// ---- square-root prior (BaMargOptions.sqrt) ---------------------------------------------
namespace {
// R variable order: shared bias first, then the blocks of the information layout
inline int sq_of_info(const BaPrior *pr, int i)
{
    if (!(pr->vi && pr->shared_bias)) return i;
    const int nb = pr->num_kf * 9;
    return i >= nb ? i - nb : i + 6;
}
inline int info_of_sq(const BaPrior *pr, int s)
{
    if (!(pr->vi && pr->shared_bias)) return s;
    const int nb = pr->num_kf * 9;
    return s < 6 ? nb + s : s - 6;
}

// Gauge map on the columns of A (rows x stride): per pose block i at column off + i * bsz
// (rotation, then translation), A <- A G with G = [I 0; K I], K = sign [R_k c]x.
void gauge_cols(float *A, int rows, int stride, int nblk, int bsz, int off, const float *Rs, const int *kf,
                const float *cvec, int sign)
{
    for (int i = 0; i < nblk; i++) {
        const float *R = Rs + 9 * kf[i];
        real Rc[3];
        for (int a = 0; a < 3; a++)
            Rc[a] = real(R[3 * a]) * cvec[0] + real(R[3 * a + 1]) * cvec[1] + real(R[3 * a + 2]) * cvec[2];
        if (sign < 0)
            for (int a = 0; a < 3; a++) Rc[a] = -Rc[a];
        const real K[9] = {real(0.0f), -Rc[2], Rc[1], Rc[2], real(0.0f), -Rc[0], -Rc[1], Rc[0], real(0.0f)};
        const int ro = off + i * bsz, to = ro + 3;
        for (int r = 0; r < rows; r++) {
            float *h = A + r * stride;
            const float t0 = h[to], t1 = h[to + 1], t2 = h[to + 2];
            if (t0 == 0.0f && t1 == 0.0f && t2 == 0.0f) continue;
            for (int b = 0; b < 3; b++)
                h[ro + b] = to_f(real(h[ro + b]) + real(t0) * K[b] + real(t1) * K[3 + b] + real(t2) * K[6 + b]);
        }
    }
}

// Householder QR of the rows ri[prow..M) of A (row stride C) over columns [j0, j1), carrying
// all columns up to C. Each column reflects only the rows with a nonzero entry in it (so the
// triangular part of a stacked prior costs nothing) and takes the first of them as its pivot
// row; a column with no nonzero entry consumes no row. pivcol[p] = column of pivot p.
// Returns the next free pivot position.
int qr_columns(float *A, int C, int M, int *ri, int prow, int j0, int j1, int *pivcol, int *L, float *v)
{
    for (int j = j0; j < j1 && prow < M; j++) {
        int k = 0;
        for (int p = prow; p < M; p++)
            if (A[ri[p] * C + j] != 0.0f) L[k++] = p;
        if (k == 0) continue;
        if (k == 1) {  // a lone rounding remnant (see below) is no pivot either
            const float a = A[ri[L[0]] * C + j];
            if (!(a * a > 1e-30f)) {
                A[ri[L[0]] * C + j] = 0.0f;
                continue;
            }
        }
        if (L[0] != prow) {
            const int t = ri[prow];
            ri[prow] = ri[L[0]];
            ri[L[0]] = t;
            L[0] = prow;
        }
        if (k > 1) {
            real n2 = 0.0f;
            for (int q = 0; q < k; q++) {
                const real a = A[ri[L[q]] * C + j];
                n2 += a * a;
            }
            const float a0 = A[ri[prow] * C + j];
            // rounding remnants (gauge_project leaves ~1e-20 where the exact value is 0): their
            // squares underflow, v^T v becomes 0 and beta inf, which turned whole priors into
            // NaN on EuRoC (E3 step 6). Below 1e-30 (|a| < 1e-15) the column carries nothing.
            if (!(to_f(n2) > 1e-30f)) {
                for (int q = 0; q < k; q++) A[ri[L[q]] * C + j] = 0.0f;
                continue;
            }
            const real nrm = vsqrt(n2);
            const real alpha = a0 > 0.0f ? -nrm : nrm;
            const real v0 = real(a0) - alpha;
            v[0] = to_f(v0);
            for (int q = 1; q < k; q++) v[q] = A[ri[L[q]] * C + j];
            const real vtv = n2 - real(a0) * a0 + v0 * v0;
            const real beta = real(2.0f) / vtv;
            for (int col = j + 1; col < C; col++) {
                real sum = 0.0f;
                for (int q = 0; q < k; q++) sum += real(v[q]) * A[ri[L[q]] * C + col];
                if (to_f(sum) == 0.0f) continue;
                sum = sum * beta;
                for (int q = 0; q < k; q++) {
                    float *a = A + ri[L[q]] * C + col;
                    *a = to_f(real(*a) - sum * v[q]);
                }
            }
            A[ri[prow] * C + j] = to_f(alpha);
            for (int q = 1; q < k; q++) A[ri[L[q]] * C + j] = 0.0f;
        }
        pivcol[prow] = j;
        prow++;
    }
    return prow;
}
}  // namespace

// Information form of a square-root prior: H = R^T R, b = R^T r, c = r^T r + c0 (info order).
namespace {
void prior_gauge_project(BaPrior *pr, const float *gravity);
}
static void prior_info_from_sqrt(BaPrior *pr)
{
    const int n = pr->dim;
    int fs[VIO_PRIOR_MAX_DIM];  // first nonzero column of each row of R
    for (int k = 0; k < n; k++) {
        fs[k] = n;
        for (int j = 0; j < n; j++)
            if (pr->R[k * n + j] != 0.0f) {
                fs[k] = j;
                break;
            }
    }
    real cc = pr->c0;
    for (int k = 0; k < n; k++) cc += real(pr->r[k]) * pr->r[k];
    pr->c = to_f(cc);
    for (int i = 0; i < n; i++) {
        const int ii = info_of_sq(pr, i);
        real bi = 0.0f;
        for (int k = 0; k < n; k++)
            if (fs[k] <= i) bi += real(pr->R[k * n + i]) * pr->r[k];
        pr->b[ii] = to_f(bi);
        for (int j = i; j < n; j++) {
            real h = 0.0f;
            for (int k = 0; k < n; k++)
                if (fs[k] <= i) h += real(pr->R[k * n + i]) * pr->R[k * n + j];
            const int jj = info_of_sq(pr, j);
            pr->H[ii * n + jj] = pr->H[jj * n + ii] = to_f(h);
        }
    }
}

namespace {
// Square-root marginalization of kf_m (see BaMargOptions.sqrt). c.S / c.gs hold the vision
// part (points hosted in kf_m eliminated) at the local state ls, cost_v its constant.
int marg_sqrt(Ctx &c, BaState &ls, int kf_m, real cost_v, const BaState *s_in, BaPrior *out, VioArena *arena,
              BaMargReport *rep, float vision_pivot, int gauge_project)
{
    const BaProblem *P = c.P;
    const int nv = c.nv, bs = c.vi ? (c.shared ? 9 : 15) : 6;
    const float *R = &ls.R[0][0], *T = &ls.t[0][0];
    const float *V = &ls.v[0][0], *BA = &ls.ba[0][0], *BG = &ls.bg[0][0];
    const int m0 = c.pose_off[kf_m], b0 = c.shared ? c.b_off[0] : -1, nb = c.shared ? 6 : 0;
    // QR column order: kf_m's block, the shared bias, the other variables in layout order
    int perm[VIO_MAX_KF * 15 + 6];
    for (int g = 0, q = bs + nb; g < nv; g++) {
        if (g >= m0 && g < m0 + bs) perm[g] = g - m0;
        else if (c.shared && g >= b0 && g < b0 + 6) perm[g] = bs + g - b0;
        else perm[g] = q++;
    }
    const BaPrior *pr = c.prior;
    const int np = pr ? pr->dim : 0;
    const int M = np + nv + 2 * 15, C = nv + 1;
    float *A = arena_array<float>(arena, M * C), *v = arena_array<float>(arena, M);
    int *ri = arena_array<int>(arena, M), *pivcol = arena_array<int>(arena, M), *L = arena_array<int>(arena, M);
    if (!A || !v || !ri || !pivcol || !L) return -2;
    memset(A, 0, sizeof(float) * M * C);
    int row = 0;
    real c0 = 0.0f;
    // 1. prior rows: r + R dx0 (world increments), columns mapped to the local variables (R G)
    if (pr) {
        prior_map(c);
        prior_dx(c, R, T, V, BA, BG, c.pdx);
        float *Rp = c.pH;
        memcpy(Rp, pr->R, sizeof(float) * np * np);
        gauge_cols(Rp, np, np, pr->num_kf, prior_block(pr), nb, R, pr->kf, c.cf, +1);
        for (int s = 0; s < np; s++, row++) {
            float *a = A + row * C;
            real res = pr->r[s];
            for (int t = 0; t < np; t++) {
                const float rst = pr->R[s * np + t];
                if (rst == 0.0f && Rp[s * np + t] == 0.0f) continue;
                const int it = info_of_sq(pr, t);
                res += real(rst) * c.pdx[it];
                a[perm[c.pmap[it]]] = Rp[s * np + t];
            }
            a[nv] = to_f(res);
        }
        c0 += pr->c0;
    }
    // 2. vision rows: semi-definite Cholesky S = U^T U in place (upper triangle), pivots at or
    //    below 1e-6 of the diagonal dropped (gauge and unobserved directions), r = U^-T g
    {
        float *S = c.S, *gs = c.gs;
        int kept[VIO_MAX_KF * 15 + 6], nk = 0;
        float rv[VIO_MAX_KF * 15 + 6];
        real rr = 0.0f;
        for (int j = 0; j < nv; j++) {
            const float hjj = S[j * nv + j];
            if (!(hjj > 0.0f)) continue;
            real d = hjj;
            for (int q = 0; q < nk; q++) {
                const real u = S[kept[q] * nv + j];
                d -= u * u;
            }
            if (!(to_f(d) > vision_pivot * hjj)) continue;
            const real ujj = vsqrt(d), iu = real(1.0f) / ujj;
            S[j * nv + j] = to_f(ujj);
            for (int h = j + 1; h < nv; h++) {
                real x = S[j * nv + h];
                for (int q = 0; q < nk; q++) x -= real(S[kept[q] * nv + j]) * S[kept[q] * nv + h];
                S[j * nv + h] = to_f(x * iu);
            }
            real x = gs[j];
            for (int q = 0; q < nk; q++) x -= real(S[kept[q] * nv + j]) * rv[kept[q]];
            rv[j] = to_f(x * iu);
            rr += real(rv[j]) * rv[j];
            kept[nk++] = j;
        }
        for (int q = 0; q < nk; q++, row++) {
            const int j = kept[q];
            float *a = A + row * C;
            for (int h = j; h < nv; h++) a[perm[h]] = S[j * nv + h];
            a[nv] = rv[j];
        }
        rep->vision_rows = nk;
        c0 += cost_v - rr;
    }
    // 3. whitened rows of the IMU factors touching kf_m
    if (c.vi) {
        PhaseScope ps(VIO_PHASE_BA_IMU);
        const int nr = imu_rows(c);
        for (int f = 0; f < P->num_imu; f++) {
            const ImuFactor &F = P->imu[f];
            const int ki = F.kf_i, kj = F.kf_j;
            if (ki != kf_m && kj != kf_m) continue;
            const imu::KfState<float> si = {R + 9 * ki, T + 3 * ki, V + 3 * ki, BA + 3 * ki, BG + 3 * ki};
            const imu::KfState<float> sj = {R + 9 * kj, T + 3 * kj, V + 3 * kj, BA + 3 * kj, BG + 3 * kj};
            real r[15], J[15 * 30];
            imu::factor_eval<real>(F.pre, si, sj, P->R_bc, P->p_bc, P->gravity, r, J);
            for (int i = 0; i < nr; i++, row++) {
                float *a = A + row * C;
                for (int k = 0; k < 30; k++) {
                    const int g = imu_col(c, ki, kj, k);
                    if (g < 0) continue;
                    a[perm[g]] = to_f(real(a[perm[g]]) + J[30 * i + k]);
                }
                a[nv] = to_f(r[i]);
            }
        }
    }
    // 3b. gauge_project: remove the four gauge directions of the whole window (local frame:
    //     translation dt_k = -R_k d, yaw about g through the origin dtheta_k = -alpha R_k g^,
    //     dv_k = alpha g^ x v_k) from the stacked rows, A <- A (I - Q Q^T). If A n = 0 for the
    //     full-window direction n, the marginal has no information along its kept part: the
    //     prior comes out gauge-free with no extra factorization.
    //     Modes: 1 all four directions at the current state; 2 the three translations only (yaw
    //     information kept); 3 as 1, but the prior rows are projected with the directions at the
    //     prior's linearization point (FEJ: its velocities v_lin), the other rows at the current
    //     state. (2 and 3: E3 rotation-RPE study, reports/eval_rpe.md)
    if (gauge_project && c.vi) {
        real Qbuf[2][4 * (VIO_MAX_KF * 15 + 6)];  // ~5 KB stack (was one basis)
        real gn = real(0.0f);
        for (int i = 0; i < 3; i++) gn += real(P->gravity[i]) * P->gravity[i];
        gn = vsqrt(gn);
        real g[3];
        for (int i = 0; i < 3; i++) g[i] = real(P->gravity[i]) / gn;
        const int ndir = gauge_project == 2 ? 3 : 4;
        // builds the orthonormal gauge basis into Q (returns its size); lin: prior velocities
        auto build = [&](real *Q, bool lin) -> int {
            for (int i = 0; i < 4 * nv; i++) Q[i] = real(0.0f);
            for (int k = 0; k < c.nkf; k++) {
                const float *Rk = R + 9 * k, *vk = V + 3 * k;
                if (lin && pr)
                    for (int b = 0; b < pr->num_kf; b++)
                        if (pr->kf[b] == k) vk = pr->v_lin[b];
                const int po = c.pose_off[k], vo = c.v_off[k];
                for (int a = 0; a < 3; a++)
                    for (int i = 0; i < 3; i++) Q[a * nv + perm[po + 3 + i]] = -real(Rk[3 * i + a]);
                if (ndir < 4) continue;
                for (int i = 0; i < 3; i++)
                    Q[3 * nv + perm[po + i]] = -(real(Rk[3 * i]) * g[0] + real(Rk[3 * i + 1]) * g[1] + real(Rk[3 * i + 2]) * g[2]);
                Q[3 * nv + perm[vo + 0]] = g[1] * vk[2] - g[2] * vk[1];
                Q[3 * nv + perm[vo + 1]] = g[2] * vk[0] - g[0] * vk[2];
                Q[3 * nv + perm[vo + 2]] = g[0] * vk[1] - g[1] * vk[0];
            }
            int m = 0;  // modified Gram-Schmidt
            for (int j = 0; j < ndir; j++) {
                real *q = Q + j * nv;
                for (int l = 0; l < m; l++) {
                    const real *ql = Q + l * nv;
                    real d = real(0.0f);
                    for (int i = 0; i < nv; i++) d += ql[i] * q[i];
                    for (int i = 0; i < nv; i++) q[i] -= d * ql[i];
                }
                real nn = real(0.0f);
                for (int i = 0; i < nv; i++) nn += q[i] * q[i];
                if (!(nn > real(1e-12f))) continue;
                const real inv = real(1.0f) / vsqrt(nn);
                real *dst = Q + m * nv;
                for (int i = 0; i < nv; i++) dst[i] = q[i] * inv;
                m++;
            }
            return m;
        };
        const int mc = build(Qbuf[0], false);
        const bool fej = gauge_project == 3 && pr;
        const int ml = fej ? build(Qbuf[1], true) : mc;
        for (int p = 0; p < row; p++) {
            float *a = A + p * C;
            const bool prior_row = fej && p < np;
            const real *Q = prior_row ? Qbuf[1] : Qbuf[0];
            const int m = prior_row ? ml : mc;
            for (int j = 0; j < m; j++) {
                const real *q = Q + j * nv;
                real d = real(0.0f);
                for (int i = 0; i < nv; i++) d += real(a[i]) * q[i];
                if (to_f(d) == 0.0f) continue;
                for (int i = 0; i < nv; i++) a[i] = to_f(real(a[i]) - d * q[i]);
            }
        }
    }
    // 4. QR: kf_m's columns first (their rows are dropped: those residuals are absorbed by
    //    kf_m's states), then the kept columns
    for (int p = 0; p < row; p++) ri[p] = p;
    const int pm = qr_columns(A, C, row, ri, 0, 0, bs, pivcol, L, v);
    const int pe = qr_columns(A, C, row, ri, pm, bs, nv, pivcol, L, v);
    const int n = nv - bs;
    out->dim = n;
    memset(out->R, 0, sizeof(float) * n * n);
    memset(out->r, 0, sizeof(float) * n);
    for (int p = pm; p < pe; p++) {
        const int j = pivcol[p] - bs;
        const float *src = A + ri[p] * C;
        for (int col = j; col < n; col++) out->R[j * n + col] = src[bs + col];
        out->r[j] = src[nv];
    }
    for (int p = pe; p < row; p++) {
        const real e = A[ri[p] * C + nv];
        c0 += e * e;
    }
    rep->dim = n;
    rep->rank = pe - pm;
    // keyframes and linearization point (world), world-frame increments (R G^-1)
    out->num_kf = 0;
    out->vi = c.vi ? 1 : 0;
    out->shared_bias = c.shared ? 1 : 0;
    for (int k = 0; k < c.nkf; k++) {
        if (k == kf_m) continue;
        const int i = out->num_kf++;
        out->kf[i] = k;
        memcpy(out->R_lin[i], s_in->R[k], sizeof(float) * 9);
        memcpy(out->t_lin[i], s_in->t[k], sizeof(float) * 3);
        memcpy(out->v_lin[i], s_in->v[k], sizeof(float) * 3);
        memcpy(out->ba_lin[i], s_in->ba[k], sizeof(float) * 3);
        memcpy(out->bg_lin[i], s_in->bg[k], sizeof(float) * 3);
    }
    gauge_cols(out->R, n, n, out->num_kf, bs, nb, R, out->kf, c.cf, -1);
    out->c0 = to_f(c0);
    out->has_sqrt = 1;
    prior_info_from_sqrt(out);
    return 0;
}
}  // namespace

extern "C" void ba_marg_default_options(BaMargOptions *o)
{
    o->clean = 0;
    o->eig_threshold = 1e-6f;
    o->sqrt = 0;
    o->vision_pivot = 1e-6f;
    o->gauge_project = 0;
}

extern "C" int ba_marginalize(const BaProblem *P, const BaState *s_in, const BaOptions *opt_in, int kf_m,
                              const BaMargOptions *mo, BaPrior *out, VioArena *arena, BaMargReport *rep)
{
    memset(rep, 0, sizeof(*rep));
    if (!P || !s_in || !opt_in || !mo || !out || !arena || kf_m < 0 || kf_m >= P->num_kf) return rep->status = -1;
    BaOptions o = *opt_in;
    o.fixed_kf = kf_m;  // validation only; the layout below has no fixed keyframe
    o.max_ops = 0;
    o.reuse_linearization = 0;
    o.store_w = 0;
    o.vi_dense = 1;     // per keyframe [pose, v, b] = prior layout
    if (!validate(P, s_in, &o) || P->kf_fixed) return rep->status = -1;  // window-only problem
    if (mo->sqrt && P->prior && P->prior->num_kf > 0 && !P->prior->has_sqrt) return rep->status = -1;
    const size_t mark = vio_arena_mark(arena);
    const size_t peak_before = arena->peak;
    arena->peak = arena->used;
    PhaseScope ps(VIO_PHASE_MARGINALIZE);

    Ctx c;
    memset(&c, 0, sizeof(c));
    c.gauge4 = -1;
    c.P = P;
    c.opt = &o;
    c.nkf = P->num_kf;
    c.np = P->num_points;
    c.vi = problem_vi(P);
    c.shared = c.vi && P->imu_shared_bias;
    c.vw = (P->vision_weight > 0.0f) ? P->vision_weight : 1.0f;
    c.L = pad_lanes(VIO_MAX_OBS_PER_POINT);
    c.prior = (P->prior && P->prior->num_kf > 0) ? P->prior : nullptr;
    c.pstride = VIO_MAX_KF;
    layout(c, -1);
    const int nv = c.nv;
    const int bs = c.vi ? (c.shared ? 9 : 15) : 6;
    int status = 0;
    float *Hf = nullptr, *Vm = nullptr;
    // Hf / Vm (2 nv^2 floats, ~88 KB at nv 105) only for the information form
    if (!alloc(c, arena) ||
        (!mo->sqrt && (!(Hf = arena_array<float>(arena, nv * nv)) || !(Vm = arena_array<float>(arena, nv * nv))))) {
        status = -2;
    } else {
        // local copy of the state, origin at kf_m's camera center (translation only)
        BaState ls = *s_in;
        float cf[3], tm[3];
        memcpy(tm, s_in->t[kf_m], sizeof(tm));
        gauge_center(s_in->R[kf_m], tm, cf);
        to_local(&ls, c.nkf, kf_m, cf);
        memcpy(c.cf, cf, sizeof(cf));
        const float *R = &ls.R[0][0], *T = &ls.t[0][0];
        memset(c.S, 0, sizeof(float) * nv * nv);
        memset(c.gs, 0, sizeof(float) * nv);
        memset(c.gc, 0, sizeof(float) * nv);
        memset(c.dc, 0, sizeof(float) * nv);
        real cost = 0.0f;
        build_pairs(c, R, T);
        // points hosted in kf_m: accumulate, eliminate the inverse depth (no damping)
        for (int p = 0; p < c.np; p++) {
            const int h = P->point_host[p];
            if (h != kf_m) continue;
            const int n = gather(c, p, T);
            cost += real(kern::obs_residual(n, c.L, c.Rth, c.tt, c.u, c.v, P->point_x[p], P->point_y[p],
                                            ls.inv_depth[p], T + 3 * h, c.z, o.huber_delta)) *
                    real(c.vw * c.vw);
            kern::obs_linearize(n, c.L, c.Rth, c.tth, c.tt, c.u, c.v, P->point_x[p], P->point_y[p], ls.inv_depth[p],
                                T + 3 * h, c.r, c.Jr, c.Jh, c.Jt, c.z);
            if (o.huber_delta > 0.0f) kern::obs_huber_weight(n, c.L, o.huber_delta, c.r, c.Jr, c.Jh, c.Jt);
            if (c.vw != 1.0f) kern::obs_scale(n, c.L, c.vw, c.r, c.Jr, c.Jh, c.Jt);
            float hpp, bp;
            kern::point_accumulate(n, c.L, c.r, c.Jr, c.Jh, c.Jt, c.pose_off[h], c.vt, nv, c.S, c.gs, c.gc, c.dc,
                                   &hpp, &bp, c.wh, c.wt);
            if (!(hpp > 0.0f)) continue;
            const real inv = real(1.0f) / real(hpp);
            kern::schur_rank1(n, c.pose_off[h], c.vt, c.wh, c.wt, to_f(inv), bp, nv, c.S, c.gs);
            cost -= real(bp) * bp * inv;
        }
        if (mo->sqrt) {
            status = marg_sqrt(c, ls, kf_m, cost, s_in, out, arena, rep, mo->vision_pivot, mo->gauge_project);
        } else {  // information form
        if (c.vi) imu_accumulate(c, c.S, R, T, &ls.v[0][0], &ls.ba[0][0], &ls.bg[0][0], kf_m, &cost);
        if (c.prior) {
            prior_map(c);
            cost += prior_cost(c, R, T, &ls.v[0][0], &ls.ba[0][0], &ls.bg[0][0]);
            prior_accumulate(c, c.S, R, T, &ls.v[0][0], &ls.ba[0][0], &ls.bg[0][0]);
        }
        // full symmetric H
        for (int i = 0; i < nv; i++) {
            Hf[i * nv + i] = c.S[i * nv + i];
            for (int j = i + 1; j < nv; j++) Hf[i * nv + j] = Hf[j * nv + i] = c.S[i * nv + j];
        }
        // eliminate kf_m's block [m0, m0 + bs)
        const int m0 = c.pose_off[kf_m], nk = nv - bs;
        int keep[VIO_MAX_KF * 15 + 6];
        for (int i = 0, q = 0; i < nv; i++)
            if (i < m0 || i >= m0 + bs) keep[q++] = i;
        float Mm[15 * 15], d[15], id[15], tmp[VIO_MAX_KF * 15 + 6];
        for (int a = 0; a < bs; a++)
            for (int b = 0; b < bs; b++) Mm[a * bs + b] = Hf[(m0 + a) * nv + m0 + b];
        // X = H_mm^-1 [H_mk | g_m]   (bs x (nk + 1)), stored in Vm
        float *X = Vm;
        const int mc = nk + 1;
        // Variables of kf_m no factor touches (e.g. the velocity of a middle keyframe in a
        // prior-only marginalization: a VINS prior constrains velocities only of the keyframe
        // that followed the marginalized one) have an all-zero row: dropped exactly. A block
        // that is only partially constrained (a pose seen through one or two marginalized
        // points) is singular up to rounding; then H_mm gets a tiny ridge (1e-7, 1e-5 of its
        // largest diagonal), which tends to the pseudo-inverse: directions with no information
        // have no coupling to the kept states either.
        bool solved = false;
        float dmax = 0.0f;
        for (int a = 0; a < bs; a++) dmax = Hf[(m0 + a) * nv + m0 + a] > dmax ? Hf[(m0 + a) * nv + m0 + a] : dmax;
        for (int attempt = 0; attempt < 3 && !solved; attempt++) {
            const float ridge = attempt == 0 ? 0.0f : (attempt == 1 ? 1e-7f : 1e-5f) * dmax;
            for (int a = 0; a < bs; a++) {
                for (int b = 0; b < bs; b++) Mm[a * bs + b] = Hf[(m0 + a) * nv + m0 + b];
                for (int q = 0; q < nk; q++) X[a * mc + q] = Hf[(m0 + a) * nv + keep[q]];
                X[a * mc + nk] = c.gs[m0 + a];
            }
            for (int a = 0; a < bs; a++) {
                if (Mm[a * bs + a] > 1e-9f * dmax) {
                    Mm[a * bs + a] += ridge;
                    continue;
                }
                for (int b = 0; b < bs; b++) Mm[a * bs + b] = Mm[b * bs + a] = 0.0f;
                Mm[a * bs + a] = 1.0f;
                for (int q = 0; q < mc; q++) X[a * mc + q] = 0.0f;
            }
            solved = small_spd_solve(bs, Mm, X, mc, d, id, tmp);
            rep->regularized = attempt;
        }
        if (!solved) {
            status = -3;
        } else {
            const int n = nk;
            // H_kk - H_km X, g_k - H_km X_g, cost - g_m^T X_g ; write into out (prior layout)
            out->dim = n;
            for (int i = 0; i < n; i++) {
                const int gi = keep[i];
                for (int j = i; j < n; j++) {
                    const int gj = keep[j];
                    real sum = Hf[gi * nv + gj];
                    for (int a = 0; a < bs; a++) sum -= real(Hf[gi * nv + m0 + a]) * X[a * mc + j];
                    out->H[i * n + j] = out->H[j * n + i] = to_f(sum);
                }
                real g = c.gs[gi];
                for (int a = 0; a < bs; a++) g -= real(Hf[gi * nv + m0 + a]) * X[a * mc + nk];
                out->b[i] = to_f(g);
            }
            for (int a = 0; a < bs; a++) cost -= real(c.gs[m0 + a]) * X[a * mc + nk];
            out->c = to_f(cost);
            // keyframes and linearization point (world frame)
            out->num_kf = 0;
            out->has_sqrt = 0;
            out->vi = c.vi ? 1 : 0;
            out->shared_bias = c.shared ? 1 : 0;
            for (int k = 0; k < c.nkf; k++) {
                if (k == kf_m) continue;
                const int i = out->num_kf++;
                out->kf[i] = k;
                memcpy(out->R_lin[i], s_in->R[k], sizeof(float) * 9);
                memcpy(out->t_lin[i], s_in->t[k], sizeof(float) * 3);
                memcpy(out->v_lin[i], s_in->v[k], sizeof(float) * 3);
                memcpy(out->ba_lin[i], s_in->ba[k], sizeof(float) * 3);
                memcpy(out->bg_lin[i], s_in->bg[k], sizeof(float) * 3);
            }
            // local increments -> world increments: (H, b) <- (G^-T H G^-1, G^-T b)
            gauge_quadratic(n, bs, out->num_kf, R, 9, out->kf, cf, -1, out->H, out->b);
            for (int i = 0; i < n; i++)  // symmetrize (rounding of the two-sided update)
                for (int j = i + 1; j < n; j++) {
                    const float v = 0.5f * (out->H[i * n + j] + out->H[j * n + i]);
                    out->H[i * n + j] = out->H[j * n + i] = v;
                }
            rep->dim = n;
            rep->rank = n;
            if (mo->clean == 2) {
                ldl_clean(n, mo->eig_threshold, out->H, out->b, Hf, rep);
            } else if (mo->clean) {
                // Eigen-decomposition of the Jacobi-scaled matrix D^-1/2 H D^-1/2 (D = diag H):
                // H mixes scales of ~1e6 (vision) and ~1e0, so a threshold relative to
                // lambda_max of H itself would cut real information below the float32 noise
                // floor of the largest entries. Variables with H_ii <= 0 carry nothing.
                float sc[VIO_MAX_KF * 15 + 6];
                for (int i = 0; i < n; i++) {
                    const float h = out->H[i * n + i];
                    sc[i] = h > 0.0f ? to_f(real(1.0f) / vsqrt(real(h))) : 0.0f;
                }
                float *A = Hf;  // reuse as n x n scratch
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++) A[i * n + j] = to_f(real(out->H[i * n + j]) * sc[i] * sc[j]);
                jacobi_eigen(n, A, Vm, 30);
                float lmax = 0.0f, lmin = 3e38f;
                for (int i = 0; i < n; i++) {
                    const float l = A[i * n + i];
                    lmax = l > lmax ? l : lmax;
                    lmin = l < lmin ? l : lmin;
                    rep->negative += l < 0.0f ? 1 : 0;
                }
                rep->lambda_max = lmax;
                rep->lambda_min = lmin;
                const float thr = mo->eig_threshold * lmax;
                float lam[VIO_MAX_KF * 15 + 6];
                rep->rank = 0;
                for (int i = 0; i < n; i++) {
                    lam[i] = A[i * n + i] > thr ? A[i * n + i] : 0.0f;
                    rep->rank += lam[i] > 0.0f ? 1 : 0;
                }
                // scaled: b^ = D^-1/2 b projected on the kept eigenvectors, H^ = U L+ U^T;
                // back: b = D^1/2 b^, H = D^1/2 H^ D^1/2
                float ub[VIO_MAX_KF * 15 + 6], bs_[VIO_MAX_KF * 15 + 6];
                for (int i = 0; i < n; i++) bs_[i] = to_f(real(out->b[i]) * sc[i]);
                for (int e = 0; e < n; e++) {
                    real sum = 0.0f;
                    if (lam[e] > 0.0f)
                        for (int i = 0; i < n; i++) sum += real(Vm[i * n + e]) * bs_[i];
                    ub[e] = to_f(sum);
                }
                for (int i = 0; i < n; i++) {
                    const real di = sc[i] > 0.0f ? real(1.0f) / real(sc[i]) : real(0.0f);
                    real sb = 0.0f;
                    for (int e = 0; e < n; e++) sb += real(Vm[i * n + e]) * ub[e];
                    out->b[i] = to_f(sb * di);
                    for (int j = i; j < n; j++) {
                        const real dj = sc[j] > 0.0f ? real(1.0f) / real(sc[j]) : real(0.0f);
                        real sh = 0.0f;
                        for (int e = 0; e < n; e++)
                            if (lam[e] > 0.0f) sh += real(Vm[i * n + e]) * lam[e] * Vm[j * n + e];
                        out->H[i * n + j] = out->H[j * n + i] = to_f(sh * di * dj);
                    }
                }
            }
        }
        }  // information form
        if (status == 0 && mo->gauge_project && !mo->sqrt && out->vi) prior_gauge_project(out, P->gravity);
    }
    // a non-finite prior makes every later solve fail (BA_ERR_NONFINITE) until it is dropped
    if (status == 0 && !ba_prior_finite(out)) status = -4;
    rep->arena_used_peak = arena->peak - mark;
    if (peak_before > arena->peak) arena->peak = peak_before;
    vio_arena_release(arena, mark);
    if (status != 0) out->num_kf = 0;
    return rep->status = status;
}


// ---- gauge directions of a visual-inertial prior ----------------------------------------
namespace {
// The four null directions of a visual-inertial problem in the prior's world-frame increments
// at x_lin (information layout), orthonormalized: world translation d (pose: dt_k = -R_k d)
// and world yaw alpha about g through the origin (dtheta_k = -alpha R_k g^, dv_k = alpha g^ x v_k).
// Q: dim x 4, column-major (Q + j * dim). Returns the number of independent columns.
int prior_gauge_dirs(const BaPrior *pr, const float *gravity, real *Q)
{
    const int n = pr->dim, bsz = 6 + (pr->vi ? 3 : 0) + (pr->vi && !pr->shared_bias ? 6 : 0);
    real gn = real(0.0f);
    for (int i = 0; i < 3; i++) gn += real(gravity[i]) * gravity[i];
    gn = vsqrt(gn);
    real g[3];
    for (int i = 0; i < 3; i++) g[i] = real(gravity[i]) / gn;
    for (int i = 0; i < 4 * n; i++) Q[i] = real(0.0f);
    for (int k = 0; k < pr->num_kf; k++) {
        const float *R = pr->R_lin[k];
        const int o = k * bsz;
        for (int a = 0; a < 3; a++) {  // translation columns a
            for (int i = 0; i < 3; i++) Q[a * n + o + 3 + i] = -real(R[3 * i + a]);
        }
        real rg[3];
        for (int i = 0; i < 3; i++) rg[i] = real(R[3 * i]) * g[0] + real(R[3 * i + 1]) * g[1] + real(R[3 * i + 2]) * g[2];
        for (int i = 0; i < 3; i++) Q[3 * n + o + i] = -rg[i];
        if (pr->vi) {
            const float *v = pr->v_lin[k];
            Q[3 * n + o + 6 + 0] = g[1] * v[2] - g[2] * v[1];
            Q[3 * n + o + 6 + 1] = g[2] * v[0] - g[0] * v[2];
            Q[3 * n + o + 6 + 2] = g[0] * v[1] - g[1] * v[0];
        }
    }
    int m = 0;  // modified Gram-Schmidt
    for (int j = 0; j < 4; j++) {
        real *q = Q + j * n;
        for (int l = 0; l < m; l++) {
            const real *ql = Q + l * n;
            real d = real(0.0f);
            for (int i = 0; i < n; i++) d += ql[i] * q[i];
            for (int i = 0; i < n; i++) q[i] -= d * ql[i];
        }
        real nn = real(0.0f);
        for (int i = 0; i < n; i++) nn += q[i] * q[i];
        if (!(nn > real(1e-12f))) continue;
        const real inv = real(1.0f) / vsqrt(nn);
        real *dst = Q + m * n;
        for (int i = 0; i < n; i++) dst[i] = q[i] * inv;
        m++;
    }
    return m;
}

// Removes the information along the gauge directions (BaMargOptions.gauge_project):
// H <- P H P, b <- P b, P = I - Q Q^T. Square-root form: R <- R P re-triangularized by
// Householder QR (r <- Q_h^T r); the bias columns stay in the first rows.
void prior_gauge_project(BaPrior *pr, const float *gravity)
{
    const int n = pr->dim;
    real Q[4 * VIO_PRIOR_MAX_DIM];
    const int m = prior_gauge_dirs(pr, gravity, Q);
    if (pr->has_sqrt) {
        float *R = pr->R;
        for (int r = 0; r < n; r++) {  // row r of R: R_r <- R_r - (R_r q) q^T (columns in sqrt order)
            for (int j = 0; j < m; j++) {
                const real *q = Q + j * n;
                real d = real(0.0f);
                for (int c = 0; c < n; c++) d += real(R[r * n + c]) * q[info_of_sq(pr, c)];
                if (to_f(d) == 0.0f) continue;
                for (int c = 0; c < n; c++) R[r * n + c] = to_f(real(R[r * n + c]) - d * q[info_of_sq(pr, c)]);
            }
        }
        float v[VIO_PRIOR_MAX_DIM];
        for (int c = 0; c < n; c++) {  // Householder QR, column c, rows c..n-1
            real nn = real(0.0f);
            int last = c;
            for (int r = c; r < n; r++)
                if (R[r * n + c] != 0.0f) {
                    nn += real(R[r * n + c]) * R[r * n + c];
                    last = r;
                }
            if (last == c) continue;  // already triangular in this column
            if (!(to_f(nn) > 1e-30f)) {  // rounding remnants only (see qr_columns)
                for (int r = c; r <= last; r++) R[r * n + c] = 0.0f;
                continue;
            }
            const real nr = vsqrt(nn);
            const real x0 = R[c * n + c];
            const real alpha = x0 > real(0.0f) ? -nr : nr;
            for (int r = c; r <= last; r++) v[r] = R[r * n + c];
            v[c] = to_f(x0 - alpha);
            real vv = real(0.0f);
            for (int r = c; r <= last; r++) vv += real(v[r]) * v[r];
            if (!(vv > real(0.0f))) continue;
            const real beta = real(2.0f) / vv;
            for (int cc = c + 1; cc < n; cc++) {
                real d = real(0.0f);
                for (int r = c; r <= last; r++) d += real(v[r]) * R[r * n + cc];
                if (to_f(d) == 0.0f) continue;
                d = d * beta;
                for (int r = c; r <= last; r++) R[r * n + cc] = to_f(real(R[r * n + cc]) - d * v[r]);
            }
            real d = real(0.0f);
            for (int r = c; r <= last; r++) d += real(v[r]) * pr->r[r];
            d = d * beta;
            for (int r = c; r <= last; r++) pr->r[r] = to_f(real(pr->r[r]) - d * v[r]);
            R[c * n + c] = to_f(alpha);
            for (int r = c + 1; r <= last; r++) R[r * n + c] = 0.0f;
        }
        prior_info_from_sqrt(pr);
        return;
    }
    float *H = pr->H;
    real HQ[4 * VIO_PRIOR_MAX_DIM], QHQ[16];
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++) {
            real s = real(0.0f);
            for (int k = 0; k < n; k++) s += real(H[i * n + k]) * Q[j * n + k];
            HQ[j * n + i] = s;
        }
    for (int a = 0; a < m; a++)
        for (int b = 0; b < m; b++) {
            real s = real(0.0f);
            for (int i = 0; i < n; i++) s += Q[a * n + i] * HQ[b * n + i];
            QHQ[a * 4 + b] = s;
        }
    for (int i = 0; i < n; i++)
        for (int k = i; k < n; k++) {
            real s = real(H[i * n + k]);
            for (int a = 0; a < m; a++) {
                s -= HQ[a * n + i] * Q[a * n + k] + Q[a * n + i] * HQ[a * n + k];
                for (int b = 0; b < m; b++) s += Q[a * n + i] * QHQ[a * 4 + b] * Q[b * n + k];
            }
            H[i * n + k] = H[k * n + i] = to_f(s);
        }
    real qb[4];
    for (int a = 0; a < m; a++) {
        real s = real(0.0f);
        for (int i = 0; i < n; i++) s += Q[a * n + i] * pr->b[i];
        qb[a] = s;
    }
    for (int i = 0; i < n; i++) {
        real s = real(pr->b[i]);
        for (int a = 0; a < m; a++) s -= qb[a] * Q[a * n + i];
        pr->b[i] = to_f(s);
    }
}
}  // namespace

extern "C" void ba_prior_gauge_info(const BaPrior *pr, const float gravity[3], float q[4])
{
    for (int j = 0; j < 4; j++) q[j] = 0.0f;
    if (!pr || pr->num_kf == 0 || !pr->vi) return;
    const int n = pr->dim;
    real Q[4 * VIO_PRIOR_MAX_DIM];
    // raw (not orthonormalized) directions: translation x/y/z, yaw, each normalized
    const int m = prior_gauge_dirs(pr, gravity, Q);
    real tr = real(0.0f);
    for (int i = 0; i < n; i++) tr += real(pr->H[i * n + i]);
    tr = tr / real(float(n));
    for (int j = 0; j < m; j++) {
        real s = real(0.0f);
        for (int i = 0; i < n; i++) {
            real hi = real(0.0f);
            for (int k = 0; k < n; k++) hi += real(pr->H[i * n + k]) * Q[j * n + k];
            s += Q[j * n + i] * hi;
        }
        q[j] = to_f(s / tr);
    }
}

namespace {
// exponent bits all ones = inf or NaN; a bit test survives -ffast-math (which may fold
// x - x to 0 and x != x to false)
bool all_finite(const float *x, int n)
{
    for (int i = 0; i < n; i++) {
        uint32_t u;
        memcpy(&u, x + i, sizeof(u));
        if ((u & 0x7F800000u) == 0x7F800000u) return false;
    }
    return true;
}
}  // namespace

extern "C" int ba_prior_finite(const BaPrior *pr)
{
    if (!pr) return 0;
    if (pr->num_kf == 0) return 1;
    const int n = pr->dim;
    if (n < 0 || n > VIO_PRIOR_MAX_DIM) return 0;
    if (!all_finite(&pr->c, 1) || !all_finite(pr->H, n * n) || !all_finite(pr->b, n)) return 0;
    if (pr->has_sqrt && (!all_finite(&pr->c0, 1) || !all_finite(pr->R, n * n) || !all_finite(pr->r, n))) return 0;
    return 1;
}

extern "C" int ba_prior_bias_walk(BaPrior *pr, float dt, float acc_w, float gyr_w, VioArena *arena)
{
    if (!pr || pr->num_kf == 0 || !pr->vi || !pr->shared_bias || !(dt > 0.0f)) return 0;
    if (!arena) return -1;
    PhaseScope ps(VIO_PHASE_MARGINALIZE);
    const size_t mark = vio_arena_mark(arena);
    if (pr->has_sqrt) {
        // R order has the bias first: only rows 0..5 involve it. Rows [R_b. | r_b] with
        // b = b' - S u, plus u ~ N(0, I):  [-R_bb S, R_b., r_b; I, 0, 0], QR over u then b'.
        const int n = pr->dim, C = 6 + n + 1;
        const real sa = vsqrt(real(acc_w) * acc_w * dt), sg = vsqrt(real(gyr_w) * gyr_w * dt);
        float *B = arena_array<float>(arena, 12 * C), v[12];  // ~7.5 KB: arena, not stack
        if (!B) return -2;
        int ri[12], pivcol[12], L[12];
        memset(B, 0, sizeof(float) * 12 * C);
        for (int a = 0; a < 6; a++) {
            float *row = B + a * C;
            for (int k = 0; k < 6; k++) row[k] = to_f(-real(pr->R[a * n + k]) * (k < 3 ? sa : sg));
            for (int k = 0; k < n; k++) row[6 + k] = pr->R[a * n + k];
            row[6 + n] = pr->r[a];
            B[(6 + a) * C + a] = 1.0f;
        }
        for (int p = 0; p < 12; p++) ri[p] = p;
        const int pu = qr_columns(B, C, 12, ri, 0, 0, 6, pivcol, L, v);
        const int pe = qr_columns(B, C, 12, ri, pu, 6, 12, pivcol, L, v);
        for (int a = 0; a < 6; a++) {
            for (int k = 0; k < n; k++) pr->R[a * n + k] = 0.0f;
            pr->r[a] = 0.0f;
        }
        for (int p = pu; p < pe; p++) {
            const int j = pivcol[p] - 6;
            for (int k = j; k < n; k++) pr->R[j * n + k] = B[ri[p] * C + 6 + k];
            pr->r[j] = B[ri[p] * C + 6 + n];
        }
        real c0 = pr->c0;
        for (int p = pe; p < 12; p++) c0 += real(B[ri[p] * C + 6 + n]) * B[ri[p] * C + 6 + n];
        pr->c0 = to_f(c0);
        prior_info_from_sqrt(pr);
        vio_arena_release(arena, mark);
        return 0;
    }
    const int n = pr->dim, o = n - 6;
    // Exact update for b_new = b_old + w, w ~ N(0, Q), Q = diag(acc_w^2 dt, gyr_w^2 dt):
    //   M = (E^T H E + Q^-1)^-1 = S (I + S H_bb S)^-1 S,  S = Q^1/2
    //   H' = H - H E M E^T H,  b' = b - H E M E^T b,  c' = c - b^T E M E^T b
    // The S form never builds Q^-1 (1e12 with datasheet noise, which would push H_bb below
    // the float32 mantissa of the diagonal). With Y = S E^T [H | b], the update is
    // H' = H - Y^T (I + S H_bb S)^-1 Y.
    const real sa = vsqrt(real(acc_w) * acc_w * dt), sg = vsqrt(real(gyr_w) * gyr_w * dt);
    real sd[6];
    for (int a = 0; a < 6; a++) sd[a] = a < 3 ? sa : sg;
    float A[36], d[6], id[6];
    for (int a = 0; a < 6; a++)
        for (int b = 0; b < 6; b++)
            A[a * 6 + b] = to_f(sd[a] * pr->H[(o + a) * n + o + b] * sd[b] + real(a == b ? 1.0f : 0.0f));
    const int mc = n + 1;
    float *Y = arena_array<float>(arena, 6 * mc), *Z = arena_array<float>(arena, 6 * mc);
    float *tmp = arena_array<float>(arena, mc);
    if (!Y || !Z || !tmp) {
        vio_arena_release(arena, mark);
        return -2;
    }
    for (int a = 0; a < 6; a++) {
        for (int j = 0; j < n; j++) Y[a * mc + j] = to_f(sd[a] * pr->H[(o + a) * n + j]);
        Y[a * mc + n] = to_f(sd[a] * pr->b[o + a]);
    }
    memcpy(Z, Y, sizeof(float) * 6 * mc);
    if (!small_spd_solve(6, A, Z, mc, d, id, tmp)) {  // Z = (I + S H_bb S)^-1 Y
        vio_arena_release(arena, mark);
        return 0;  // left unchanged (as before)
    }
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            real sum = pr->H[i * n + j];
            for (int a = 0; a < 6; a++) sum -= real(Y[a * mc + i]) * Z[a * mc + j];
            pr->H[i * n + j] = pr->H[j * n + i] = to_f(sum);
        }
    real cc = pr->c;
    for (int a = 0; a < 6; a++) cc -= real(Y[a * mc + n]) * Z[a * mc + n];
    for (int i = 0; i < n; i++) {
        real sum = pr->b[i];
        for (int a = 0; a < 6; a++) sum -= real(Y[a * mc + i]) * Z[a * mc + n];
        tmp[i] = to_f(sum);
    }
    memcpy(pr->b, tmp, sizeof(float) * n);
    pr->c = to_f(cc);
    vio_arena_release(arena, mark);
    return 0;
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
