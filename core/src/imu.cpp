#include "vio/imu.h"

#include "vio/imu_impl.h"
#include "vio/opcount.h"

using namespace vio;

extern "C" void imu_preint_reset(ImuPreint *p, const float ba[3], const float bg[3], const ImuNoise *noise,
                                 const float acc0[3], const float gyr0[3])
{
    imu::preint_reset<real>(*p, ba, bg, *noise, acc0, gyr0);
}

extern "C" void imu_preint_add(ImuPreint *p, const float acc[3], const float gyr[3], float dt)
{
    PhaseScope ps(VIO_PHASE_IMU_PREINT);
    imu::preint_add<real>(*p, acc, gyr, dt);
}

extern "C" int imu_preint_finalize(ImuPreint *p)
{
    PhaseScope ps(VIO_PHASE_IMU_PREINT);
    if (p->num_samples < 1) return -1;
    return imu::preint_finalize<real>(*p);
}
