// E1 runner: core ba_solve (float32) vs Ceres reference (double) on VINS window dumps.
//
//   e1_run <dump_root> <out.csv> [--store-w] [--max-iter N] [--arena-kb K] [--min-inv-depth X] [--no-ref]
//
// dump_root holds <SEQ>/windows/<case>/ (results/E0/vins_mono_r4). Both solvers start
// from the dumped initial state and minimize the same residual (vio/ba.h) without loss;
// keyframe 0 is fixed, inverse depths are bounded below by min_inv_depth (default 1e-3,
// core: clamp after each step, Ceres: parameter lower bound). Reference: Levenberg-Marquardt, DENSE_SCHUR, tolerances 1e-15,
// up to 500 iterations, double. Core SSE is re-evaluated in double from its final state.
//
// Linked against vio_core (e1_run) or vio_core_opcount (e1_ops): the latter adds
// per-phase operation counts to the CSV.
#include <ceres/ceres.h>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "dump_io.h"
#include "vio/ba.h"
#include "vio/opcount.h"

namespace {

struct ReprojCost {
    ReprojCost(double bx, double by, double u, double v) : bx(bx), by(by), u(u), v(v) {}
    template <class T>
    bool operator()(const T *qh, const T *th, const T *qt, const T *tt, const T *rho, T *r) const
    {
        // X' = R_t R_h^T (b - rho t_h) + rho t_t ; quaternions are world->camera (Eigen x,y,z,w)
        Eigen::Map<const Eigen::Quaternion<T>> Qh(qh), Qt(qt);
        Eigen::Matrix<T, 3, 1> c(T(bx) - rho[0] * th[0], T(by) - rho[0] * th[1], T(1) - rho[0] * th[2]);
        Eigen::Matrix<T, 3, 1> X = Qt * (Qh.conjugate() * c);
        X += rho[0] * Eigen::Matrix<T, 3, 1>(tt[0], tt[1], tt[2]);
        r[0] = X[0] / X[2] - T(u);
        r[1] = X[1] / X[2] - T(v);
        return true;
    }
    double bx, by, u, v;
};

struct RefResult {
    double sse = 0;
    int iterations = 0, termination = 0, behind = 0, nonpos_rho = 0;
    double us = 0;
};

RefResult solve_reference(const WindowCase &c, double min_inv_depth)
{
    const int nkf = c.num_kf, np = static_cast<int>(c.host.size());
    std::vector<double> q(4 * nkf), t(3 * nkf), rho(c.rho.begin(), c.rho.end());
    for (int k = 0; k < nkf; k++) {
        Eigen::Matrix3d R;
        for (int i = 0; i < 9; i++) R(i / 3, i % 3) = c.poses[12 * k + i];
        Eigen::Quaterniond Q(R);
        Q.normalize();
        q[4 * k] = Q.x(); q[4 * k + 1] = Q.y(); q[4 * k + 2] = Q.z(); q[4 * k + 3] = Q.w();
        for (int i = 0; i < 3; i++) t[3 * k + i] = c.poses[12 * k + 9 + i];
    }
    ceres::Problem::Options popt;
    popt.manifold_ownership = ceres::DO_NOT_TAKE_OWNERSHIP;
    ceres::Problem problem(popt);
    ceres::EigenQuaternionManifold qman;
    for (int k = 0; k < nkf; k++) {
        problem.AddParameterBlock(&q[4 * k], 4, &qman);
        problem.AddParameterBlock(&t[3 * k], 3);
    }
    for (int p = 0; p < np; p++) {
        const int h = c.host[p];
        problem.AddParameterBlock(&rho[p], 1);
        if (min_inv_depth > 0) {
            if (rho[p] < min_inv_depth) rho[p] = min_inv_depth;  // start feasible
            problem.SetParameterLowerBound(&rho[p], 0, min_inv_depth);
        }
        for (int k = c.begin[p]; k < c.begin[p + 1]; k++) {
            const int tk = c.okf[k];
            auto *cost = new ceres::AutoDiffCostFunction<ReprojCost, 2, 4, 3, 4, 3, 1>(
                new ReprojCost(c.px[p], c.py[p], c.ou[k], c.ov[k]));
            problem.AddResidualBlock(cost, nullptr, &q[4 * h], &t[3 * h], &q[4 * tk], &t[3 * tk], &rho[p]);
        }
    }
    problem.SetParameterBlockConstant(&q[0]);
    problem.SetParameterBlockConstant(&t[0]);
    ceres::Solver::Options opt;
    opt.trust_region_strategy_type = ceres::LEVENBERG_MARQUARDT;
    opt.linear_solver_type = ceres::DENSE_SCHUR;
    opt.max_num_iterations = 500;
    opt.function_tolerance = 1e-15;
    opt.gradient_tolerance = 1e-15;
    opt.parameter_tolerance = 1e-15;
    opt.num_threads = 1;
    ceres::Solver::Summary sum;
    const auto t0 = std::chrono::steady_clock::now();
    ceres::Solve(opt, &problem, &sum);
    RefResult res;
    res.us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
    res.iterations = static_cast<int>(sum.iterations.size()) - 1;
    res.termination = static_cast<int>(sum.termination_type);
    for (int p = 0; p < np; p++) {
        const int h = c.host[p];
        if (!(rho[p] > 0)) res.nonpos_rho++;
        for (int k = c.begin[p]; k < c.begin[p + 1]; k++) {
            const int tk = c.okf[k];
            const ReprojCost f(c.px[p], c.py[p], c.ou[k], c.ov[k]);
            double r[2];
            f(&q[4 * h], &t[3 * h], &q[4 * tk], &t[3 * tk], &rho[p], r);
            res.sse += r[0] * r[0] + r[1] * r[1];
            // cheirality in the target camera
            Eigen::Map<const Eigen::Quaterniond> Qh(&q[4 * h]), Qt(&q[4 * tk]);
            Eigen::Vector3d cc(c.px[p] - rho[p] * t[3 * h], c.py[p] - rho[p] * t[3 * h + 1], 1 - rho[p] * t[3 * h + 2]);
            Eigen::Vector3d X = Qt * (Qh.conjugate() * cc) + rho[p] * Eigen::Vector3d(t[3 * tk], t[3 * tk + 1], t[3 * tk + 2]);
            if (!(X[2] * rho[p] > 0)) res.behind++;
        }
    }
    return res;
}

const VioPhase kBaPhases[] = {VIO_PHASE_BA_LINEARIZE, VIO_PHASE_BA_SCHUR, VIO_PHASE_BA_SOLVE,
                              VIO_PHASE_BA_BACKSUB, VIO_PHASE_BA_EVAL};

}  // namespace

int main(int argc, char **argv)
{
    if (argc < 3) {
        std::fprintf(stderr, "usage: %s <dump_root> <out.csv> [--store-w] [--max-iter N] [--arena-kb K] [--min-inv-depth X] [--no-ref]\n", argv[0]);
        return 2;
    }
    const std::string root = argv[1], out = argv[2];
    BaOptions opt;
    ba_default_options(&opt);
    size_t arena_kb = 512;
    bool run_ref = true;
    for (int i = 3; i < argc; i++) {
        if (!std::strcmp(argv[i], "--store-w")) opt.store_w = 1;
        else if (!std::strcmp(argv[i], "--no-ref")) run_ref = false;
        else if (!std::strcmp(argv[i], "--max-iter") && i + 1 < argc) opt.max_iterations = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--min-inv-depth") && i + 1 < argc) opt.min_inv_depth = std::strtof(argv[++i], nullptr);
        else if (!std::strcmp(argv[i], "--arena-kb") && i + 1 < argc) arena_kb = std::strtoul(argv[++i], nullptr, 10);
        else { std::fprintf(stderr, "unknown arg %s\n", argv[i]); return 2; }
    }
    const bool ops = vio_opcount_enabled() != 0;
    std::vector<unsigned char> mem(arena_kb * 1024);
    FILE *f = std::fopen(out.c_str(), "w");
    if (!f) { std::perror(out.c_str()); return 1; }
    std::fprintf(f, "seq,case,num_kf,num_points,num_obs,init_rms_px,init_behind,sse_init,"
                    "core_status,core_iters,core_ok,core_ldlt_fail,core_cheir_rej,core_clamped,core_lin,"
                    "sse_core,sse_core_f32,core_behind,core_nonpos_rho,arena_peak,t_core_us");
    if (run_ref) std::fprintf(f, ",sse_ref,ref_iters,ref_term,ref_behind,ref_nonpos_rho,t_ref_us,ratio");
    if (ops)
        for (VioPhase ph : kBaPhases)
            std::fprintf(f, ",%s_mul,%s_add,%s_div,%s_sqrt,%s_other", vio_phase_name(ph), vio_phase_name(ph),
                         vio_phase_name(ph), vio_phase_name(ph), vio_phase_name(ph));
    std::fprintf(f, "\n");

    const auto cases = find_cases(root);
    int done = 0;
    for (const auto &dir : cases) {
        WindowCase c;
        std::string err;
        if (!load_case(dir, c, err)) {
            std::fprintf(stderr, "skip %s: %s\n", dir.c_str(), err.c_str());
            continue;
        }
        if (c.okf.empty()) continue;
        std::vector<float> rho;
        BaState st = c.state(rho);
        const EvalD e0 = eval_double(c, st);
        const double init_rms_px = std::sqrt(e0.sse / c.okf.size()) * 460.0;
        const BaProblem P = c.problem();
        VioArena arena;
        vio_arena_init(&arena, mem.data(), mem.size());
        BaReport rep;
        vio_opcount_reset();
        const auto t0 = std::chrono::steady_clock::now();
        ba_solve(&P, &st, &arena, &opt, &rep);
        const double t_core = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
        const EvalD e1 = eval_double(c, st);
        std::fprintf(f, "%s,%s,%d,%zu,%zu,%.4f,%d,%.9e,%d,%d,%d,%d,%d,%d,%d,%.9e,%.9e,%d,%d,%zu,%.1f",
                     c.seq.c_str(), c.name.c_str(), c.num_kf, c.host.size(), c.okf.size(), init_rms_px,
                     e0.behind, e0.sse, rep.status, rep.iterations, rep.successful, rep.ldlt_failures,
                     rep.cheirality_rejects, rep.clamped, rep.linearizations, e1.sse, static_cast<double>(rep.final_sse),
                     e1.behind, e1.nonpos_rho, rep.arena_used_peak, t_core);
        if (run_ref) {
            const RefResult r = solve_reference(c, opt.min_inv_depth);
            std::fprintf(f, ",%.9e,%d,%d,%d,%d,%.1f,%.9f", r.sse, r.iterations, r.termination, r.behind,
                         r.nonpos_rho, r.us, r.sse > 0 ? e1.sse / r.sse : 1.0);
        }
        if (ops) {
            const VioOpCount *tab = vio_opcount_table();
            for (VioPhase ph : kBaPhases)
                std::fprintf(f, ",%llu,%llu,%llu,%llu,%llu", tab[ph].mul, tab[ph].add, tab[ph].div, tab[ph].sqrt,
                             tab[ph].other);
        }
        std::fprintf(f, "\n");
        if (++done % 100 == 0) std::fprintf(stderr, "%d / %zu\n", done, cases.size());
    }
    std::fclose(f);
    std::fprintf(stderr, "wrote %d cases to %s\n", done, out.c_str());
    return 0;
}
