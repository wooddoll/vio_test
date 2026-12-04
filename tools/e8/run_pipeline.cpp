// E8 deterministic offline runner (reports/E8.md).
//
//   run_pipeline --seq <dir with mav0/> --out <run dir> [--mode gt] [--max-frames N]
//                [--start-offset S] [--drop-seed K --drop-prob P] [--gap T,D]
//
// Modes:
//   gt  (M1) writes the GT body pose at every frame: checks input, timing and the output formats
//       against the evaluation tools (eval_rpe on it must give zero error)
// Output: <run dir>/traj.txt, vins_stats.csv, vins.log (pipeline/output.h).
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>

#include "dataset.h"
#include "output.h"

using namespace vio::pipe;

int main(int argc, char **argv)
{
    std::map<std::string, std::string> a = {{"--mode", "gt"}, {"--max-frames", "0"}};
    for (int i = 1; i + 1 < argc; i += 2) a[argv[i]] = argv[i + 1];
    if (!a.count("--seq") || !a.count("--out")) {
        std::fprintf(stderr, "usage: run_pipeline --seq DIR --out DIR [--mode gt] [--max-frames N] [--start-offset S] "
                             "[--drop-seed K --drop-prob P] [--gap T,D]\n");
        return 2;
    }
    Perturb pt;
    if (a.count("--start-offset")) pt.start_offset = std::atof(a["--start-offset"].c_str());
    if (a.count("--drop-seed")) pt.drop_seed = (unsigned)std::atoi(a["--drop-seed"].c_str());
    if (a.count("--drop-prob")) pt.drop_prob = std::atof(a["--drop-prob"].c_str());
    if (a.count("--gap")) std::sscanf(a["--gap"].c_str(), "%lf,%lf", &pt.gap_t, &pt.gap_d);
    AslSequence seq;
    std::string err;
    if (!seq.open(a["--seq"], pt, &err)) {
        std::fprintf(stderr, "%s\n", err.c_str());
        return 1;
    }
    Output out;
    if (!out.open(a["--out"])) {
        std::fprintf(stderr, "cannot write %s\n", a["--out"].c_str());
        return 1;
    }
    const VioCamera &c = seq.camera();
    out.log("run_pipeline: %s mode %s, camera %dx%d f %.1f %.1f model %d, imu %.0f Hz, perturb offset %.2f drop %u/%.3f gap %.2f,%.2f\n",
            seq.name().c_str(), a["--mode"].c_str(), c.width, c.height, c.fx, c.fy, c.model, seq.imu_rate(), pt.start_offset,
            pt.drop_seed, pt.drop_prob, pt.gap_t, pt.gap_d);
    const int max_frames = std::atoi(a["--max-frames"].c_str());
    Frame f;
    long n = 0, n_imu = 0, n_out = 0, n_gap = 0;
    double t_prev = -1.0, dt_max = 0.0;
    while (seq.next(&f) && (max_frames <= 0 || n < max_frames)) {
        n++;
        n_imu += (long)f.imu.size();
        if (t_prev > 0 && f.t - t_prev > dt_max) dt_max = f.t - t_prev;
        t_prev = f.t;
        if (f.after_gap) {
            n_gap++;
            out.log("run_pipeline: sensor gap before %.6f\n", f.t);
        }
        if (a["--mode"] == "gt") {
            GtPose g;
            if (!seq.gt_at(f.t, &g)) continue;
            out.pose(f.t, g.q, g.p);
            StatsRow r;
            r.stamp = f.t;
            r.n_imu = (int)f.imu.size();
            for (int i = 0; i < 3; i++) r.p[i] = g.p[i];
            r.health = 0;
            out.stats(r);
            n_out++;
        }
    }
    out.log("run_pipeline: %ld frames, %ld IMU samples (%.1f per frame), %ld output poses, max frame interval %.3f s, %ld gaps\n", n,
            n_imu, n ? double(n_imu) / n : 0.0, n_out, dt_max, n_gap);
    return 0;
}
