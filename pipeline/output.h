// E8 pipeline outputs in the formats of the VINS-hosted runs, so the existing evaluation tools
// (tools/eval_rpe.py, tools/e7/kidnap_eval.py, tools/covis_check.py, tools/eval_health.py)
// read them unchanged:
//   traj.txt        TUM, one line per output frame: t px py pz qx qy qz qw (body pose, world)
//   vins_stats.csv  the VINS stats header; the pipeline fills what it has (stamp, frame
//                   counts, solver figures, position, velocity, health) and writes 0 elsewhere
//   vins.log        event lines ("core backend: failure detected at <t> (...)", "covis assoc ...")
#ifndef VIO_PIPELINE_OUTPUT_H
#define VIO_PIPELINE_OUTPUT_H

#include <cstdio>
#include <string>

namespace vio {
namespace pipe {

struct StatsRow {
    double stamp = 0;
    int solver_flag = 0, frame_count = 0, marg_flag = 0, n_features = 0, n_obs = 0, n_imu = 0, prior_dim = 0;
    int iterations = 0, successful_steps = 0, termination = 0;
    double initial_cost = 0, final_cost = 0, t_prepare_ms = 0, t_solver_ms = 0, t_marg_ms = 0, t_whole_ms = 0;
    int marginalized = 0, n_track = 0;
    double p[3] = {0, 0, 0}, v[3] = {0, 0, 0};
    int health = -1;
};

class Output {
public:
    ~Output();
    bool open(const std::string &dir);
    void pose(double t, const double q_wb[4], const double p[3]);  // q: w x y z
    void stats(const StatsRow &r);
    void log(const char *fmt, ...) __attribute__((format(printf, 2, 3)));  // also to stderr

private:
    std::FILE *traj_ = nullptr, *stats_ = nullptr, *log_ = nullptr;
};

}  // namespace pipe
}  // namespace vio
#endif
