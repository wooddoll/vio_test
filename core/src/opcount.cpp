#include "vio/opcount.h"

#include <string.h>

namespace vio {
int g_phase = VIO_PHASE_NONE;
VioOpCount g_ops[VIO_PHASE_COUNT];
}  // namespace vio

extern "C" VioOpCount *vio_opcount_table(void) { return vio::g_ops; }
extern "C" void vio_opcount_reset(void) { memset(vio::g_ops, 0, sizeof(vio::g_ops)); }

extern "C" int vio_opcount_enabled(void)
{
#ifdef VIO_OPCOUNT
    return 1;
#else
    return 0;
#endif
}

extern "C" const char *vio_phase_name(int p)
{
    static const char *names[VIO_PHASE_COUNT] = {
        "none", "frontend_track", "pose_only", "depth_filter", "ba_linearize", "ba_schur",
        "ba_solve", "ba_backsub", "ba_eval", "imu_preint", "ba_imu", "ba_prior", "marginalize", "msckf_update", "reloc_search",
        "reloc_pnp", "pose_graph", "tsdf", "esdf"};
    return (p >= 0 && p < VIO_PHASE_COUNT) ? names[p] : "?";
}
