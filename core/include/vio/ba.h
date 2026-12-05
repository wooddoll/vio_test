/* Vision-only sliding-window bundle adjustment (dev_plan E1). C compatible API.
 *
 * Parameterization
 *   keyframe k: world->camera rotation R_k (row-major 3x3) and translation t_k
 *   point p:    inverse depth rho_p in its host keyframe h, bearing b_p = (x, y, 1)
 *               on the host's normalized image plane (fixed)
 * Residual of a target observation (u, v) of point p in keyframe t != h:
 *   X' = R_th (b_p - rho_p t_h) + rho_p t_t,   R_th = R_t R_h^T
 *   r  = (X'_x / X'_z - u,  X'_y / X'_z - v)        (normalized image plane)
 * Cost: sum over observations of w^2 rho(|r|^2), rho = identity or Huber (IRLS),
 * w = vision_weight; plus whitened IMU residuals in visual-inertial mode (vio/imu.h).
 * X' is rho_p times the point in camera t, so the projection is unchanged and the
 * residual is linear in rho_p before the division.
 * Pose update (left, decoupled): R <- Exp(w) R,  t <- t + v.  One keyframe is fixed;
 * internally the world frame is moved to it (float32 range), and moved back on return.
 */
#ifndef VIO_BA_H
#define VIO_BA_H

#include <stddef.h>
#include <stdint.h>

#include "vio/arena.h"
#include "vio/config.h"
#include "vio/imu.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Marginalization prior (E3 step 4), information form over the states of the keyframes it
 * covers, linearized at x_lin (world frame):
 *   sse_prior(x) = c + 2 b^T dx + dx^T H dx,   dx = x [-] x_lin
 *   pose: dx = [Log(R R_lin^T), t_w - t_lin]  (left rotation increment, as in BA; t_w is the
 *         world-frame translation, so the solver's translation-only gauge shift is applied
 *         through the Jacobian), velocity and biases: differences.
 * Layout: block i (prior keyframe i <-> problem keyframe kf[i]) = [pose 6, (v 3, (b 6))],
 * the shared bias (6) last. VINS-style: the prior keeps its linearization point; the other
 * factors are relinearized as usual (no full FEJ). */
#define VIO_PRIOR_MAX_KF (VIO_MAX_KF - 1)
#define VIO_PRIOR_MAX_DIM (VIO_PRIOR_MAX_KF * 15)
typedef struct BaPrior {
    int num_kf;                 /* 0 = no prior */
    int kf[VIO_PRIOR_MAX_KF];   /* problem keyframe of prior block i, increasing */
    int vi, shared_bias;        /* block layout (must match the problem) */
    int dim;
    float R_lin[VIO_PRIOR_MAX_KF][9], t_lin[VIO_PRIOR_MAX_KF][3];
    float v_lin[VIO_PRIOR_MAX_KF][3], ba_lin[VIO_PRIOR_MAX_KF][3], bg_lin[VIO_PRIOR_MAX_KF][3];
    float H[VIO_PRIOR_MAX_DIM * VIO_PRIOR_MAX_DIM]; /* dim x dim, full symmetric, row stride dim */
    float b[VIO_PRIOR_MAX_DIM];
    float c;
    /* Square-root form (BaMargOptions.sqrt, E3 step 5): sse = |r + R dx|^2 + c0, kept next to
     * the information form the solver uses (H = R^T R, b = R^T r, c = r^T r + c0, recomputed
     * from R after every update, so its rounding does not accumulate). R is upper triangular
     * up to the 6x6 pose blocks (the world-frame gauge map mixes rotation and translation
     * columns of a block). Variable order of R: the shared bias first (so the bias random walk
     * only touches the first 6 rows), then the blocks as in H. */
    int has_sqrt;
    float c0;
    float R[VIO_PRIOR_MAX_DIM * VIO_PRIOR_MAX_DIM]; /* dim x dim, row stride dim */
    float r[VIO_PRIOR_MAX_DIM];
} BaPrior;

typedef struct BaProblem {
    int num_kf;     /* <= VIO_MAX_KF, or <= VIO_MAX_BA_KF with map keyframes (kf_fixed) */
    int num_points; /* <= VIO_MAX_LANDMARKS */
    int num_obs;    /* target observations */
    const uint8_t *point_host;  /* [num_points] host keyframe */
    const float *point_x;       /* [num_points] host normalized x */
    const float *point_y;       /* [num_points] host normalized y */
    const int32_t *point_obs_begin; /* [num_points + 1] CSR: obs of point p are
                                       [begin[p], begin[p+1]), at most VIO_MAX_OBS_PER_POINT */
    const uint8_t *obs_kf;      /* [num_obs] target keyframe (!= host) */
    const float *obs_u;         /* [num_obs] normalized x */
    const float *obs_v;         /* [num_obs] normalized y */
    /* Visual-inertial mode (E3) when num_imu > 0: every keyframe also has a world
     * velocity and biases (BaState v, ba, bg), and IMU factors connect keyframe pairs.
     * Zero-initialize the struct (memset) so vision-only callers get num_imu = 0. */
    int num_imu;
    const ImuFactor *imu;       /* [num_imu], preintegrations finalized */
    float gravity[3];           /* accelerometer reading at rest, world frame (vio/imu.h) */
    float R_bc[9], p_bc[3];     /* extrinsic, camera to body */
    float vision_weight;        /* sqrt information of vision residuals on the normalized
                                   plane (e.g. 460 / 1.5); 0 or 1 = unweighted. Needed with
                                   IMU factors, whose residuals are whitened */
    int imu_shared_bias;        /* 1: one bias pair for the whole window (E3 step 3). The solver
                                   starts from ba[0], bg[0] and returns the shared value in every
                                   keyframe; the bias random-walk rows of the IMU factors drop
                                   out (b_j - b_i = 0). Bias drift over a few seconds is far
                                   below the bias estimation error, and the stiff random-walk
                                   information (~1e12 with datasheet noise) never enters float32 */
    const BaPrior *prior;       /* marginalization prior or NULL. Any keyframes; for the fixed
                                   keyframe the prior is conditioned on its pose */
    /* Covisibility BA (map reuse): kf_fixed[k] = 1 marks a map keyframe, a keyframe that left
     * the window and is kept in the map. Its pose is held fixed and it has no velocity / bias
     * variables, so it must not appear in IMU factors or the prior and must not be
     * options.fixed_kf. Map points are hosted in map keyframes and observed by window
     * keyframes (their inverse depth is a variable as usual). At most VIO_MAX_KF keyframes are
     * not fixed; num_kf <= VIO_MAX_BA_KF. With any map keyframe the gauge is held by the map:
     * no keyframe of the window is fixed and the 4-DoF penalty is off (free_gauge treated as 1).
     * NULL = none (the window-only problem, unchanged in cost and arena use).
     * ba_marginalize does not accept map keyframes (marginalize the window-only problem). */
    const uint8_t *kf_fixed;
} BaProblem;

typedef struct BaState {
    float R[VIO_MAX_BA_KF][9]; /* world->camera */
    float t[VIO_MAX_BA_KF][3];
    float *inv_depth;       /* [num_points], caller owned */
    float v[VIO_MAX_BA_KF][3];  /* visual-inertial mode: body velocity in world */
    float ba[VIO_MAX_BA_KF][3]; /* accelerometer bias */
    float bg[VIO_MAX_BA_KF][3]; /* gyroscope bias */
} BaState;

typedef struct BaOptions {
    int max_iterations;        /* LM iterations, accepted + rejected (default 50) */
    float function_tolerance;  /* stop when |dcost| <= tol * cost after a step (1e-6) */
    float gradient_tolerance;  /* stop when max |J^T r| <= tol (1e-10) */
    float initial_radius;      /* trust region radius, damping mu = 1/radius (1e4) */
    float min_relative_decrease; /* accept step if actual/predicted > this (1e-3) */
    float min_inv_depth;       /* inverse depth lower bound (1e-3, i.e. depth <= 1 km): initial
                                  values are raised to it, steps are clamped to it, and a point
                                  at the bound whose gradient points outward is held fixed for
                                  that step (active set). 0 disables; then steps with rho <= 0
                                  are rejected */
    float huber_delta;         /* Huber threshold on |r| (normalized plane); 0 = plain least
                                  squares. VINS-equivalent: 1.5 px / 460 px = 0.00326 */
    int fixed_kf;              /* gauge: this keyframe's pose is held fixed (0) */
    int store_w;               /* 1: keep W (pose-point blocks) for back-substitution
                                  instead of recomputing Jacobians (E1 comparison) */
    int model_stop;            /* 1: also converge when a step's predicted cost decrease is
                                  <= function_tolerance * cost, accepted or not (default 1;
                                  E1 ran with 0) */
    int reuse_linearization;   /* 1: keep the undamped blocks (W, H_pp, b_p, H_cc) of a pass;
                                  after a rejected step only the Schur elimination with the
                                  new damping is redone (arena + W + nv^2 floats) */
    int vi_dense;              /* visual-inertial layout: 0 (default) puts velocities and biases
                                  first and the poses after them, and the LDL^T skips the zero
                                  envelope (the velocity / bias chain is block-tridiagonal);
                                  1 = per-keyframe interleaved layout with dense LDL^T
                                  (comparison). Same solution up to rounding */
    int free_gauge;            /* 1: no keyframe pose is held fixed; fixed_kf only sets the local
                                  origin (float32 coordinates). For a visual-inertial window with a
                                  prior: the remaining null space (yaw, position) is taken by the LM
                                  damping, and the prior keeps the oldest keyframe's observable
                                  roll / pitch free instead of conditioning on them (VINS
                                  behaviour). 2: 4-DoF gauge: fixed_kf's position and yaw (about
                                  P->gravity) are held by a stiff penalty on their increments (1e4 x
                                  the block's largest diagonal), its roll / pitch stay free; the
                                  window does not drift along the null space. Needs a
                                  visual-inertial problem (else treated as 0).
                                  ba_estimate_ops ignores it (counts a fixed pose) */
    unsigned long max_ops;     /* op budget (mul+add, cost model of ba_estimate_ops); an LM
                                  iteration is not started if it could exceed it. 0 = off */
    int map_gauge4;            /* with map keyframes (P->kf_fixed): 0 = the map holds the gauge (free_gauge
                                  treated as 1); 1 = free_gauge 2 is kept, so the map points refine the
                                  window's shape but do not move it along yaw / position (default 0) */
} BaOptions;

typedef enum BaStatus {
    BA_CONVERGED_FUNCTION = 0,
    BA_CONVERGED_GRADIENT = 1,
    BA_MAX_ITERATIONS = 2,
    BA_RADIUS_UNDERFLOW = 3,
    BA_BUDGET = 4,              /* stopped by max_ops (state is the last accepted one) */
    BA_ERR_INPUT = -1,
    BA_ERR_ARENA = -2,
    BA_ERR_NONFINITE = -3
} BaStatus;

typedef struct BaReport {
    int status;            /* BaStatus */
    int iterations;        /* accepted + rejected */
    int successful;        /* accepted steps */
    int ldlt_failures;     /* reduced system not positive definite -> step rejected */
    int cheirality_rejects;/* step rejected: it increased the number of observations behind
                              a camera (or points with rho <= 0) */
    int clamped;           /* inverse depths raised to min_inv_depth (initial + accepted steps) */
    int linearizations;    /* passes over all observations building the reduced system */
    float initial_sse;     /* cost: sum of rho(|r|^2) (= SSE without loss) */
    float final_sse;       /* includes the IMU part in visual-inertial mode */
    float final_imu_sse;   /* IMU part of final_sse (whitened squared norm) */
    float final_prior_sse; /* prior part of final_sse */
    int final_rejects;     /* rejected steps after the last accepted one */
    float final_radius;    /* LM trust radius at return (warm start of the next window's
                              initial_radius) */
    unsigned long est_ops; /* model mul+add spent (initial evaluation + passes), upper bound */
    size_t arena_used_peak;/* bytes, from the arena high-water mark during the solve */
} BaReport;

void ba_default_options(BaOptions *opt);

/* Optimizes state in place. Returns the status (also in report->status).
 * All work buffers come from arena; nothing is allocated otherwise. */
int ba_solve(const BaProblem *problem, BaState *state, VioArena *arena,
             const BaOptions *options, BaReport *report);

/* Op-cost model (mul+add of the float kernels), fitted exactly in E2 (reports/E2.md),
 * extended to the visual-inertial mode and the marginalization prior in E3:
 *   iteration = linearization + Schur accumulation + LDL^T + back-substitution + evaluation
 *   initial   = one evaluation + gauge shift to/from the fixed keyframe (once per solve)
 * Exact when no point is at its active bound and no LDL^T fails; an upper
 * bound otherwise (those skip work), and for a final pass that stops on the gradient test. Integer work on the problem structure only. */
typedef struct BaOpEstimate {
    unsigned long iteration; /* pass with linearization */
    unsigned long initial;
    unsigned long reuse;     /* pass after a rejected step with reuse_linearization */
} BaOpEstimate;
void ba_estimate_ops(const BaProblem *problem, const BaOptions *options, BaOpEstimate *out);

/* Marginalization (E3 step 4). Removes keyframe kf_m from the solved window (state in the
 * world frame, as ba_solve returns it): the points hosted in kf_m, the IMU factors touching
 * kf_m and the problem's prior are linearized at state, the inverse depths and kf_m's states
 * are eliminated (Schur complement), and the result over all other keyframes is written to
 * out (out->kf[] = problem keyframe indices; the caller renumbers them for the next window).
 * Observations in kf_m of points hosted elsewhere are dropped. Robust weights (Huber) and
 * vision_weight are those of options / problem. Shared bias: kept (not marginalized). */
typedef struct BaMargOptions {
    int clean;          /* 0: keep H as computed; 1: eigen-decompose and drop eigenvalues
                           <= eig_threshold * lambda_max (and negative ones), VINS-style;
                           2: LDL^T of the Jacobi-scaled H, pivots <= eig_threshold are
                           dropped (positive semi-definite at ~1/30 of the cost of 1) */
    float eig_threshold;/* relative (1e-6); clean = 2: on the unit-diagonal pivots */
    int sqrt;           /* 1: square-root marginalization (needs a prior with has_sqrt, or none):
                           the prior rows R, the whitened IMU rows and the rows of the vision
                           part (Cholesky of its Schur complement over the poses, formed once
                           per marginalization) are stacked and triangularized by Householder
                           QR with kf_m's variables first; R^T R is never accumulated, so
                           the result stays positive semi-definite without cleaning. clean is
                           ignored */
    float vision_pivot; /* sqrt: vision Cholesky pivots <= this times their diagonal are dropped
                           (1e-6). The vision part alone has no information on the gauge and the
                           scale; rounding there leaves positive pivots that would accumulate as
                           false information */
    int gauge_project;  /* 1 (visual-inertial): remove the information along the four gauge
                           directions (world translation, yaw about gravity) from the new prior
                           (H <- P H P, or R <- qr(R P)). They carry none in exact arithmetic;
                           float32 rounding leaves some, which then pins the window to the
                           prior's old gauge. sqrt only: 2 = the three translations only (yaw
                           information kept), 3 = as 1 with the prior rows projected at the
                           prior's linearization point (FEJ velocities); E3 rotation-RPE study */
} BaMargOptions;
typedef struct BaMargReport {
    int status;          /* 0 ok, -1 input, -2 arena, -3 marginalized block not positive definite,
                            -4 non-finite prior (out is not usable; E3 step 6) */
    int dim;             /* prior dimension */
    int rank;            /* kept eigenvalues / pivots (clean = 1 / 2), else dim */
    int negative;        /* eigenvalues / pivots < 0 before cleaning (clean = 1 / 2) */
    float lambda_max, lambda_min;  /* eigenvalues / pivots before cleaning (clean = 1 / 2) */
    int regularized;     /* 0, or 1 / 2: H_mm was singular and got a ridge of 1e-7 / 1e-5 of
                            its largest diagonal (partially constrained keyframe) */
    int vision_rows;     /* sqrt: rows of the vision part (kept Cholesky pivots) */
    size_t arena_used_peak;
} BaMargReport;
void ba_marg_default_options(BaMargOptions *o);
int ba_marginalize(const BaProblem *problem, const BaState *state, const BaOptions *options, int kf_m,
                   const BaMargOptions *marg_options, BaPrior *out, VioArena *arena, BaMargReport *report);

/* Shared-bias prior: bias random walk over dt seconds (sigma^2 = acc_w^2 dt, gyr_w^2 dt) is
 * added to the bias covariance of the prior (exact in information form, rank-6 update; with
 * has_sqrt: b = b' - S u, S = Q^1/2, u ~ N(0, I) eliminated by QR of the first 6 rows of R).
 * Call when the window slides by dt. Scratch (~7.5 KB at dim 96) comes from arena and is
 * released before returning. Returns 0 (also when there is nothing to do), -1 without an
 * arena, -2 if the arena is too small (prior unchanged). */
int ba_prior_bias_walk(BaPrior *prior, float dt, float acc_w, float gyr_w, VioArena *arena);

/* Information of a visual-inertial prior along its gauge directions (orthonormalized:
 * translation x, y, z, then yaw about gravity), q_j = n_j^T H n_j / (trace H / dim).
 * Zero in exact arithmetic. Diagnostic. */
void ba_prior_gauge_info(const BaPrior *prior, const float gravity[3], float q[4]);

/* 1 if every used value of the prior (H, b, c and, with has_sqrt, R, r, c0) is finite.
 * ba_marginalize checks its output with it (status -4); call it after ba_prior_bias_walk
 * or any other in-place update before handing the prior to ba_solve. */
int ba_prior_finite(const BaPrior *prior);

/* Sum of squared residuals at state (float, same residual as ba_solve). Uses no arena. */
float ba_sse(const BaProblem *problem, const BaState *state);

#ifdef __cplusplus
}
#endif

#endif
