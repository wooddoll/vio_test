/* IMU preintegration and the IMU factor (dev_plan E3). C compatible API.
 *
 * Conventions
 *   body (IMU) frame b, world frame w, camera frame c.
 *   gravity vector G: what an accelerometer at rest reads, expressed in world, e.g.
 *   (0, 0, 9.81) for a z-up world (VINS convention). World acceleration of the body is
 *   a_w = R_wb (a_meas - b_a) - G.
 *   extrinsic: p_b = R_bc p_c + p_bc (camera to body, VINS ric / tic).
 *
 * Preintegration between keyframes i and j (Forster et al. error-state form, midpoint
 * rotation for the averaged acceleration):
 *   w = (g_k + g_{k+1}) / 2 - b_g,  a = (a_k + a_{k+1}) / 2 - b_a,  R_m = dR Exp(w dt / 2)
 *   dp += dv dt + R_m a dt^2 / 2,  dv += R_m a dt,  dR <- dR Exp(w dt)
 * with first-order bias Jacobians and the 9x9 covariance of [dtheta, dv, dp].
 *
 * Factor residual (15) at body states (R_wb, p, v, b_a, b_g) of i and j:
 *   r_theta = Log( (dR Exp(J_R_bg db_g))^T R_i^T R_j )
 *   r_v     = R_i^T (v_j - v_i + G dt)               - (dv + J_v_ba db_a + J_v_bg db_g)
 *   r_p     = R_i^T (p_j - p_i - v_i dt + G dt^2 / 2) - (dp + J_p_ba db_a + J_p_bg db_g)
 *   r_ba    = b_a,j - b_a,i,   r_bg = b_g,j - b_g,i
 *   db = b_i - (linearization bias of the preintegration)
 * whitened by the preintegration covariance (r_theta, r_v, r_p) and by the bias random
 * walk over dt (r_ba, r_bg). Valid while |db| stays small; the caller re-preintegrates
 * with new biases when it does not (VINS: |db_a| > 0.1 or |db_g| > 0.01).
 */
#ifndef VIO_IMU_H
#define VIO_IMU_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ImuNoise {
    float acc_n; /* accelerometer noise density [m/s^2/sqrt(Hz)] */
    float gyr_n; /* gyroscope noise density [rad/s/sqrt(Hz)] */
    float acc_w; /* accelerometer bias random walk [m/s^3/sqrt(Hz)] */
    float gyr_w; /* gyroscope bias random walk [rad/s^2/sqrt(Hz)] */
} ImuNoise;

/* Fields are listed once so the C struct and the C++ template (double reference in
 * tests) cannot drift apart. */
#define VIO_IMU_PREINT_FIELDS(S)                                                      \
    S dt;                        /* integrated time [s] */                          \
    S dR[9], dv[3], dp[3];       /* preintegrated rotation (row-major), vel., pos. */ \
    S J_R_bg[9];                 /* d dtheta / d b_g (right perturbation) */        \
    S J_v_ba[9], J_v_bg[9];      /* d dv / d b_a, d b_g */                          \
    S J_p_ba[9], J_p_bg[9];      /* d dp / d b_a, d b_g */                          \
    S cov[81];                   /* covariance of [dtheta, dv, dp] */                \
    S Linv[81];                  /* inverse of the lower Cholesky factor of cov
                                    (ImuPreint finalize), whitening r -> Linv r */  \
    S ba[3], bg[3];              /* linearization biases */                         \
    S acc_n, gyr_n, acc_w, gyr_w; /* noise (ImuNoise) */                            \
    S acc_prev[3], gyr_prev[3];  /* last sample (averaging) */                      \
    int num_samples;             /* integrated intervals */                         \
    int finalized;

typedef struct ImuPreint {
    VIO_IMU_PREINT_FIELDS(float)
} ImuPreint;

/* Start a preintegration at sample (acc0, gyr0) with linearization biases ba, bg. */
void imu_preint_reset(ImuPreint *p, const float ba[3], const float bg[3], const ImuNoise *noise,
                      const float acc0[3], const float gyr0[3]);
/* Integrate up to the next sample (acc, gyr), dt seconds after the previous one. */
void imu_preint_add(ImuPreint *p, const float acc[3], const float gyr[3], float dt);
/* Whitening factor of the covariance. Call once before using p in a factor.
 * Returns 0, or -1 if the covariance is not positive definite (e.g. no samples). */
int imu_preint_finalize(ImuPreint *p);

/* IMU factor between keyframes kf_i and kf_j of a BA problem (vio/ba.h). */
typedef struct ImuFactor {
    int kf_i, kf_j;
    ImuPreint pre; /* finalized */
} ImuFactor;

#ifdef __cplusplus
}
#endif

#endif
