/* Per-phase operation counters (dev_plan 1.2 "계측").
 *
 * Counting happens only in the instrumented build (VIO_OPCOUNT defined), where
 * vio::real is a float wrapper that bumps these counters on every arithmetic op.
 * In the normal build the table exists but stays zero.
 */
#ifndef VIO_OPCOUNT_H
#define VIO_OPCOUNT_H

typedef enum VioPhase {
    VIO_PHASE_NONE = 0,
    VIO_PHASE_FRONTEND_TRACK,
    VIO_PHASE_POSE_ONLY,
    VIO_PHASE_DEPTH_FILTER,
    VIO_PHASE_BA_LINEARIZE, /* residuals + Jacobians, relative-pose table */
    VIO_PHASE_BA_SCHUR,     /* accumulation into the reduced pose system */
    VIO_PHASE_BA_SOLVE,     /* dense LDL^T of the reduced system */
    VIO_PHASE_BA_BACKSUB,   /* point updates, pose updates */
    VIO_PHASE_BA_EVAL,      /* cost evaluation of a candidate step */
    VIO_PHASE_IMU_PREINT,   /* IMU preintegration (per sample) and factor finalization */
    VIO_PHASE_BA_IMU,       /* IMU factors in BA: residual, Jacobians, accumulation, cost */
    VIO_PHASE_BA_PRIOR,     /* marginalization prior in BA: dx, gradient, Hessian, cost */
    VIO_PHASE_MARGINALIZE,
    VIO_PHASE_MSCKF_UPDATE,
    VIO_PHASE_RELOC_SEARCH,
    VIO_PHASE_RELOC_PNP,
    VIO_PHASE_POSE_GRAPH,
    VIO_PHASE_TSDF,         /* local mapping: depth integration into the TSDF */
    VIO_PHASE_ESDF,         /* local mapping: z-band projection, 2D distance transform, costmap */
    VIO_PHASE_COUNT
} VioPhase;

typedef struct VioOpCount {
    unsigned long long mul, add, div, sqrt, other; /* other: compare, abs, min/max, select, sin/cos */
} VioOpCount;

#ifdef __cplusplus
extern "C" {
#endif
VioOpCount *vio_opcount_table(void); /* [VIO_PHASE_COUNT] */
void vio_opcount_reset(void);
const char *vio_phase_name(int phase);
int vio_opcount_enabled(void); /* 1 in the instrumented build */
#ifdef __cplusplus
}

namespace vio {
extern int g_phase;
extern VioOpCount g_ops[VIO_PHASE_COUNT];

#ifdef VIO_OPCOUNT
inline void opc_mul(unsigned n = 1) { g_ops[g_phase].mul += n; }
inline void opc_add(unsigned n = 1) { g_ops[g_phase].add += n; }
inline void opc_div(unsigned n = 1) { g_ops[g_phase].div += n; }
inline void opc_sqrt(unsigned n = 1) { g_ops[g_phase].sqrt += n; }
inline void opc_other(unsigned n = 1) { g_ops[g_phase].other += n; }
#endif

/* Sets the current phase for the lifetime of the object. */
struct PhaseScope {
    explicit PhaseScope(VioPhase p) : prev_(g_phase) { g_phase = p; }
    ~PhaseScope() { g_phase = prev_; }
    PhaseScope(const PhaseScope &) = delete;
    PhaseScope &operator=(const PhaseScope &) = delete;

  private:
    int prev_;
};
}  // namespace vio
#endif

#endif
