// 4-DoF pose graph (yaw + position; roll and pitch stay as the VIO estimated them, gravity is known).
// Nodes: map keyframe body poses. Edges: VIO relative motion between nearby keyframes, loop edges from
// accepted relocalization (PnP against the map). Solved outside the VIO window (reports/E8.md, M6 (b)).
//
// Edge residual (i -> j), in the yaw frame of node i:
//   r_p = Rz(th_i)^T (p_j - p_i) - dp,   r_th = wrap(th_j - th_i - dth)
// Gauss-Newton; the linear system by PCG with the band part (edges with |i - j| <= band) factored as a
// banded Cholesky preconditioner, so only the far loop edges are left to the iterations (low rank).
#pragma once

#include <vector>

namespace vio {
namespace pipe {

struct PgEdge {
    int i, j;
    double dp[3], dth;
    double sp, sth;  // sigma: metres, radians
    bool loop = false;
    double w = 1.0;  // robust weight (loop edges, Huber)
};

struct PgStats {
    int nodes = 0, edges = 0, loops = 0, gn_iters = 0, cg_iters = 0, down = 0;  // down: loop edges down-weighted (Huber)
    double cost0 = 0, cost1 = 0, ms = 0;
};

class PoseGraph {
public:
    void clear() { th_.clear(), p_.clear(), th0_.clear(), p0_.clear(), e_.clear(); }
    int size() const { return (int)th_.size(); }
    // a node from its raw (VIO) yaw and position; it is placed after the previous node with the raw relative
    // motion, so the current correction carries on. Sequential edges to the previous `nseq` nodes.
    void add_node(double th_raw, const double p_raw[3], int nseq, double sp_per_m, double sp_min, double sth_per_m, double sth_min);
    void add_loop(int i, int j, const double dp[3], double dth, double sp, double sth);
    // th_raw / p_raw of node k -> corrected
    double th(int k) const { return th_[k]; }
    const double *p(int k) const { return &p_[3 * k]; }
    double th_raw(int k) const { return th0_[k]; }
    const double *p_raw(int k) const { return &p0_[3 * k]; }
    bool optimize(int gn_iters, double huber_sig, PgStats *st);
    int loops() const;

private:
    std::vector<double> th_, p_, th0_, p0_;
    std::vector<PgEdge> e_;
    static constexpr int kBand = 4;  // node distance kept in the banded preconditioner
};

}  // namespace pipe
}  // namespace vio
