#include "output.h"

#include <cstdarg>
#include <sys/stat.h>

namespace vio {
namespace pipe {

Output::~Output()
{
    if (traj_) std::fclose(traj_);
    if (stats_) std::fclose(stats_);
    if (log_) std::fclose(log_);
}

bool Output::open(const std::string &dir)
{
    // mkdir -p
    for (size_t p = 1; p <= dir.size(); p++)
        if (p == dir.size() || dir[p] == '/') ::mkdir(dir.substr(0, p).c_str(), 0755);
    traj_ = std::fopen((dir + "/traj.txt").c_str(), "w");
    stats_ = std::fopen((dir + "/vins_stats.csv").c_str(), "w");
    log_ = std::fopen((dir + "/vins.log").c_str(), "w");
    if (!traj_ || !stats_ || !log_) return false;
    std::fprintf(stats_,
                 "stamp,solver_flag,frame_count,marg_flag,n_features,n_obs,n_vis_res,n_stereo_res,n_imu,prior_dim,prior_blocks,"
                 "iterations,successful_steps,termination,num_parameters,num_residuals,initial_cost,final_cost,t_prepare_ms,"
                 "t_solver_ms,t_marg_ms,t_whole_ms,marginalized,marg_m,marg_n,n_track,px,py,pz,vx,vy,vz,rev,health\n");
    return true;
}

void Output::pose(double t, const double q[4], const double p[3])
{
    std::fprintf(traj_, "%.9f %.6f %.6f %.6f %.9f %.9f %.9f %.9f\n", t, p[0], p[1], p[2], q[1], q[2], q[3], q[0]);
}

void Output::stats(const StatsRow &r)
{
    std::fprintf(stats_, "%.9f,%d,%d,%d,%d,%d,%d,0,%d,%d,0,%d,%d,%d,0,0,%.4f,%.4f,%.3f,%.3f,%.3f,%.3f,%d,0,0,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,-1,%d\n",
                 r.stamp, r.solver_flag, r.frame_count, r.marg_flag, r.n_features, r.n_obs, r.n_obs - r.n_features, r.n_imu,
                 r.prior_dim, r.iterations, r.successful_steps, r.termination, r.initial_cost, r.final_cost, r.t_prepare_ms,
                 r.t_solver_ms, r.t_marg_ms, r.t_whole_ms, r.marginalized, r.n_track, r.p[0], r.p[1], r.p[2], r.v[0], r.v[1],
                 r.v[2], r.health);
}

void Output::log(const char *fmt, ...)
{
    va_list a, b;
    va_start(a, fmt);
    va_copy(b, a);
    std::vfprintf(log_, fmt, a);
    std::vfprintf(stderr, fmt, b);
    va_end(b);
    va_end(a);
}

}  // namespace pipe
}  // namespace vio
