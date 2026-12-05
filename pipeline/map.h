// E8 pipeline, map (reports/E8.md 3.8, M6): keyframes that left the window and their landmarks,
// kept for re-association (variant D, anchor-staged).
//
// A keyframe leaving the window adds its triangulated landmarks as map points (world position
// at the time it left, its bearing in that keyframe, an ORB descriptor at its pixel computed when
// the keyframe was made). At every new keyframe (after its solve) map points near the current
// pose are projected into it and matched to its features by Hamming distance within a search
// radius (ratio test, one-to-one); the matches are verified by a gravity-aware PnP RANSAC
// whose pose must also agree with the estimate (drift bound). Verified matches become
// associations track id -> map point: from then on the window BA sees that track's observations
// as observations of the map point, hosted in its fixed map keyframe (core kf_fixed), so the
// window is tied to the map. Map points and keyframes are never changed by the window (no
// information flows back into the map, so a later reuse does not count the window twice).
#ifndef VIO_PIPELINE_MAP_H
#define VIO_PIPELINE_MAP_H

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "keyframes.h"
#include "vio/camera.h"

namespace vio {
namespace pipe {

struct KfFeat {
    int id;
    float u, v;  // pixel
    float x, y;  // normalized
    bool has_desc = false;
    int octave = 0;  // pyramid level (v2 detections; KLT features 0)
    std::array<uint8_t, 32> desc;
};

struct MapKfObs {
    int pt;
    float x, y;          // normalized
    bool prior = false;  // a KLT observation that was in the window BA: its information left in the marginalization prior
    bool bad = false;    // dropped as an outlier by the map local BA (keep last: positional initializers set prior)
};

struct MapKf {
    double t;
    Pose T_wc;   // map frame (mode 2: the raw pose through the map correction at insertion, then covis BA)
    Pose T_raw;  // raw VIO pose when it left the window
    Pose rel;    // raw relative pose to the next window keyframe, from the same window solution (continuous mode)
    bool has_rel = false;
    std::vector<MapKfObs> obs;
    std::vector<KfFeat> det;  // extra points: ORB detections (kept while the keyframe is among the newest)
    std::vector<int> det_pt;  // map point of each detection, -1 free, -2 next to a KLT track
};

struct MapPoint {
    int track;          // track id it came from
    int host;           // map keyframe
    float hx, hy;       // normalized bearing in the host
    float X[3];         // world
    std::array<uint8_t, 32> desc;
    bool has_desc = true;
    bool relinked = false;  // a later track was tied to it by the descriptor matching (revisit)
    int n_assoc = 0;
    int n_obs = 0;          // map keyframes observing it
    float sigma = -1.0f;    // m, sqrt(trace(Hpp^-1)) of its last covis BA (poses held; 1 px observations); < 0: never refined
    float par_deg = 0.0f;   // largest ray angle between its observations seen in a covis BA
    bool host_prior = false;
    bool mature = false;      // multi-view re-triangulated: >= rt_min_obs inlier views, parallax >= rt_min_par_deg, sigma <= rt_max_sig
    int n_good = 0;           // inlier views of its last re-triangulation  // the host bearing is a KLT observation already in the marginalization prior
};

struct MapOptions {
    bool enable = false;         // M6 pilot v1 rejected (reports/E8.md M6); E8_MAP=1 for experiments
    bool oriented = false;       // intensity-centroid orientation for the descriptors (else upright)
    bool v2 = false;             // match against per-keyframe ORB pyramid detections (level from the distance ratio)
    int v2_features = 1000;
    float v2_scale = 1.5f;       // pyramid step (1.5: cheap stand-in for octave + 1.5x intra-octave levels)
    int v2_levels = 4;
    double radius_m = 6.0;       // map keyframes within this distance of the camera are searched
    float search_px = 25.0f;     // projection search radius
    int max_hamming = 50;
    float ratio = 0.8f;          // best / second best Hamming distance within the radius
    int min_matches = 12;        // before the PnP verification
    int pnp_min_inliers = 12;
    float min_inlier_ratio = 0.0f; // PnP inliers / matches
    float pnp_thr_px = 2.0f;     // inlier threshold (map point positions carry their old BA error)
    double max_dp = 0.5;         // m, PnP pose vs the estimate
    double max_drot_deg = 5.0;
    int max_map_points = 60;     // per window problem
    double min_age_s = 1.0;      // map keyframes younger than this (s since they left) are skipped
    // pose-free loop search (Map::associate_free, after a failed projection association): every descriptor votes
    // for the host of its nearest old map point (Hamming <= lf_vote_ham); the best-voted keyframe and its +-lf_nbr
    // neighbours are matched with the ratio test and verified by gravity-fixed PnP RANSAC (at least lf_min_inl
    // inliers), with the drift bound lf_max_dp / lf_max_drot_deg. Only map keyframes at least lf_gap older than the
    // newest one. lf 0: off; lf_every: run on every n-th keyframe
    int lf = 0, lf_every = 1, lf_vote_ham = 40, lf_min_votes = 8, lf_nbr = 5, lf_gap = 30, lf_min_inl = 20;
    double lf_max_dp = 3.0, lf_max_drot_deg = 20.0;
    float lf_thr_px = 2.0f;  // PnP inlier threshold of the pose-free search
    int lf_mih = 1;          // votes through the multi-index hash (0: brute force over all old points)
    // mode 0: verified matches enter the window BA (v1/v2, not adopted). mode 1 (user decision
    // 2026-12-05, option b): the window never sees the map; a verified PnP pose only sets an
    // output correction (4-DoF world transform raw VIO -> map), applied rate-limited to the output
    int mode = 0;
    double agree_dp = 0.10, agree_drot_deg = 1.0, agree_s = 5.0;  // two accepted PnP poses within agree_s s must agree
    // walk toward the target in proportion to the distance travelled (raw output), so a correction
    // adds at most step_m / step_deg per m to the relative error over any distance (a per-frame
    // limit put a 6.5 cm step into 1 m segments of slow starts, reports/E8.md M6 (b))
    double step_m = 0.005, step_deg = 0.01;                        // per m travelled (rate sweep: knee of the RPE cost, reports/E8.md)
    // 4-DoF pose graph (mode 1, pipeline/posegraph.h): map keyframes are nodes, VIO relative motion to the previous
    // pg_nseq keyframes (sigma pg_sp_per_m * distance, at least pg_sp_min; yaw likewise) and agreeing accepted PnP
    // poses as loop edges (pg_loop_sp, pg_loop_sth_deg, Huber pg_huber sigma); the output correction follows the
    // newest node. Loop edges only to nodes at least pg_min_gap keyframes older. pg 0: off
    int pg = 0, pg_nseq = 2, pg_min_gap = 20;
    double pg_sp_per_m = 0.02, pg_sp_min = 0.005, pg_sth_per_m_deg = 0.5, pg_sth_min_deg = 0.05;
    double pg_loop_sp = 0.05, pg_loop_sth_deg = 1.0, pg_huber = 3.0;
    double pg_gate_yaw_deg = 0;  // loop edges whose relative yaw differs from the current graph estimate by more are dropped (0: off)
    // mode 2 (user decision 2026-12-05): keyframe-level covis BA in the map layer. Continuous
    // observations come from the KLT tracks, revisit links from the descriptor matching (projection,
    // PnP, two agreeing accepts). When a keyframe with links to old map points enters the map, the
    // newest cba_free map keyframes and their points are optimized against fixed map keyframes at
    // least cba_min_age s older (joined to them only through the links), with weak raw-VIO relative
    // pose priors between consecutive free keyframes. The newest keyframe's optimized pose against its
    // raw pose sets the output correction target; the map keeps the refined poses and points.
    int cba_free = 10;
    double cba_min_age = 10.0;
    int cba_min_links = 30;          // observations of relinked points in the free keyframes (long continuous tracks do not count)
    int cba_min_fixed = 3;
    int cba_max_fixed = 20;
    int cba_iters = 10;
    double cba_huber_px = 1.5;
    double cba_sig_rot = 0.01, cba_sig_pos = 0.05;  // relative pose prior per edge (inflated: the observations carry the geometry)
    double cba_inlier_px = 3.0;
    double cba_min_inlier = 0.6;     // link observations within cba_inlier_px after the solve
    double cba_max_dc_m = 0.5, cba_max_dc_deg = 5.0;  // change of the correction target per solve
    int cba_min_link_pts = 15;       // distinct relinked points
    double cba_max_sig_yaw_deg = 0.2, cba_max_sig_pos = 0.05;  // marginal std of the newest keyframe (1 px observations)
    bool cba_writeback = false;
    // continuous covis BA (user design 2026-12-05, "separate" structure): every keyframe entering the map
    // runs a local covis BA (newest cba_free map keyframes and their points free; up to cba_nb_max
    // neighbouring map keyframes sharing >= cba_nb_min points fixed; old relinked keyframes as above) and
    // writes the refined poses and points back. Each refined point keeps sigma (from Hpp^-1, free in
    // the Schur step), n_obs and parallax; with mat_only the relocalization matching uses only mature
    // points (n_obs >= mat_nobs, 0 <= sigma <= mat_sig). The output correction still needs the link gates.
    bool cba_cont = false;
    double cba_ref_sig_rot = 0.003, cba_ref_sig_pos = 0.01;
    double cba_out_px = 3.0;
    int cba_min_obs = 2;      // points with fewer observations in the problem are left out  // refinement: observations above this at the midpoint are dropped (and removed from the map on write-back)  // refinement: VIO relative pose prior per edge (realistic, not inflated)
    int cba_nb_max = 10, cba_nb_min = 10;
    double cba_wb_max_m = 0.3, cba_wb_max_deg = 3.0;  // largest change of a free keyframe to accept a write-back
    bool mat_only = false;
    int mat_nobs = 3;
    double mat_sig = 0.05;
    // extra points (user design 2026-12-05): ORB detections of each keyframe (not next to a KLT track)
    // become map points. A keyframe entering the map first takes observations of the points seen by
    // the newest xp_proj_kf map keyframes (projection search, so points gain observations and mature),
    // then its free detections are matched to the free detections of the previous xp_prev map
    // keyframes (Hamming, ratio, epipolar) and triangulated (parallax, reprojection checks).
    bool xpts = false;
    int xp_features = 500;
    int xp_prev = 5, xp_proj_kf = 10;
    int xp_hamming = 50;
    float xp_ratio = 0.8f;
    float xp_epi_px = 2.0f, xp_reproj_px = 2.0f, xp_proj_px = 4.0f, xp_track_px = 3.0f;
    float xp_min_par_deg = 1.5f, xp_scale = 1.2f;
    bool xp_raw = true;
    bool xp_fuse = false;
    // mode 3 (replacement structure, user decision 2026-12-05): the window BA holds the map. At every
    // keyframe the points of nearby map keyframes (older than min_age_s) are projected with the solved
    // pose and matched to the keyframe's ORB detections (not next to a KLT track): radius tl_px (times
    // the octave scale), Hamming, ratio. The matches are observations of the map points in that
    // keyframe; the window BA solves them with the map keyframes fixed (core kf_fixed) and the points'
    // inverse depths free, writes the refined points back, and drops observations above tl_out_px.
    float tl_px = 10.0f, tl_out_px = 3.0f;
    int tl_min = 10;          // fewer matches in a keyframe: none are kept
    int tl_max_pts = 120;
    float tl_pnp_px = 2.0f;   // PnP RANSAC gate of the matches (0: off); pose within tl_max_dp / tl_max_drot of the VIO pose
    double tl_max_dp = 0.3, tl_max_drot = 3.0;
    int tl_wb = 1;
    int tl_gate = 0;
    // output smoothing (mode 3): the move of the newest keyframe in a solve with map points is taken into
    // the output correction and walked back to the identity at tl_step_m / tl_step_deg per m travelled (0: off)
    double tl_step_m = 0.0, tl_step_deg = 0.0;
    int tl_min_nobs = 0;
    // multi-view map points (considerations 2-3): the point's observations in other map keyframes enter the
    // window BA as fixed observations; tl_mv_min = fixed views (host included) a point needs, 0: off (host only)
    int tl_mv_min = 0, tl_mv_max = 4;
    int tl_rehost = 0;        // 1: map points are hosted in their oldest observing window keyframe; every map keyframe view is a residual
    int tl_mv_prior = 0;      // 1: fixed views only from observations not in the marginalization prior (instead of min_age_s)
    int tl_gauge = 0;
    double tl_align_gain = 1.0;  // low-pass gain of the alignment update (1: the last PnP)
    // multi-view re-triangulation of the map points seen by each new map keyframe (rt_min_obs 0: off);
    // with tl_mature only mature points are tracked
    int rt_min_obs = 0;
    double rt_min_par_deg = 3.0, rt_max_px = 2.0, rt_max_sig = 0.1;
    int tl_mature = 0;
    // map-layer local BA (ORB-SLAM LocalBundleAdjustment form, vision only): the newest map keyframe and its
    // covisible keyframes (>= lba_min_shared points, at most lba_n_local) free in 6-DoF, the other keyframes
    // seeing their points fixed (at most lba_n_fixed), points free in XYZ, Huber at lba_huber_px, two rounds
    // with the outliers above lba_out_px dropped in between. lba_n_local 0: off
    int lba_n_local = 0, lba_min_shared = 15, lba_n_fixed = 20, lba_iters = 10;
    // lba_refresh bit 1: map points of tracks still in the window take the window estimate (chained) whenever a keyframe
    // is added; bit 2: the map takes only window landmarks solved or re-triangulated with the current window poses; lba_skip: window keyframes after VIO initialization that do not enter the map (estimate settling)
    int lba_refresh = 0, lba_skip = 0;
    // VIO relative motion between consecutive map keyframes as a prior in the local BA (stand-in for the IMU terms):
    // sigma in metres and degrees, 0: off
    double lba_rel_t = 0, lba_rel_r = 0;
    double lba_huber_px = 2.45, lba_out_px = 2.45;
    int tl_align = 0;         // 1: map keyframes and points enter the BA moved by the 4-DoF map -> window transform of the last accepted gate         // 1: the window keeps its 4-DoF gauge with map keyframes (core map_gauge4)      // only map points seen in at least this many keyframes are tracked          // 0: PnP RANSAC, 1: pose-only GN from the VIO pose (ORB-SLAM TrackLocalMap)            // write the solved point back to the map     // map points per window problem (core: at most 8 map keyframes host them)  // used detections take part in the matching; a match to one adds an observation (did not fix prev > 1)  // triangulate with the raw VIO poses (map poses: a refinement scale bias feeds back)
    // (D) stage 2 (user design 2026-12-04, run 2026-12-05): after two agreeing PnP accepts, the PnP pose
    // projects the nearby map points into the keyframe and each takes the single KLT feature within
    // prox_px whose second-nearest feature is at least prox_sep_px away (loose descriptor check when
    // both have one). Multiplies the relinks the covis BA needs.
    bool prox = false;
    float prox_px = 3.0f, prox_sep_px = 6.0f;
    int prox_max_hamming = 64;
    double prox_follow_s = 0.0;  // > 0: keyframes without an agreeing PnP accept also take proximity links under the
                                 // corrected pose while the last accepted covis BA is younger than this      // keep the optimized poses and points in the map (off: each solve starts from the inserted map)
};

struct CovisStats {
    int free = 0, fixed = 0, points = 0, obs = 0, links = 0, link_pts = 0, link_inliers = 0, iters = 0, reject = 0;  // reject: 1 links, 2 solve, 3 inliers, 4 uncertain
    double sig_yaw_deg = 0, sig_pos = 0;
    Pose T_new;  // optimized pose of the newest map keyframe
    double cost0 = 0, cost1 = 0;
    bool ok = false;
    int nb = 0;          // neighbouring fixed keyframes (continuous mode)
    bool wb = false;     // refined poses / points written back
    double ms = 0;       // solve time
    int k_link = -1;     // newest old (linked, fixed) map keyframe
    bool dist = false;   // links accepted and distributed over the map (continuous mode)
    int dropped = 0;     // outlier observations removed from the map
};

struct XStats {
    int proj = 0, created = 0, linked = 0, fused = 0;
    double ms = 0;
};

struct AssocStats {
    int candidates = 0, matches = 0, inliers = 0;
    int pnp_status = -9, pnp_accepted = 0, reject = 0;  // reject: 1 few matches, 2 pnp, 3 drift bound
    int pnp_reason = 0, ransac_inliers = 0;
    float pnp_rms = 0, sigma_pos = 0, sigma_rot = 0;
    double dp = 0, drot_deg = 0;
    double R_wc[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, p_wc[3] = {0, 0, 0};  // accepted PnP camera pose (map world)
    int votes = 0, vote_kf = -1;  // pose-free search: best keyframe and its votes
    double ms = 0, ms_vote = 0, ms_match = 0;
};

class Map {
public:
    void clear() { kf_.clear(), pt_.clear(), by_track_.clear(), mih_.clear(), mih_pending_.clear(), mih_seen_ = 0; }
    // A keyframe leaving the window: its landmarks (live landmark table) become map points.
    // C: map frame <- raw VIO frame for the pose and the new points (nullptr: identity).
    // Observations of tracks that already are map points, or are linked to one (assoc), are added to it.
    void add_keyframe(const Keyframe &kf, const std::vector<KfFeat> &feat, const std::unordered_map<int, Landmark> &L,
                      const std::unordered_map<int, int> &assoc, const Pose *C = nullptr, bool refresh = false, long fresh_kf = -1);
    // Mode 2 covis BA on the newest map keyframes (see MapOptions); writes back when st->ok.
    bool covis_ba(const MapOptions &o, float focal, CovisStats *st);
    // continuous mode, accepted links: move the map keyframes after k_link (the newest linked old keyframe)
    // toward the solved pose of the newest one, in proportion to the path length from k_link (4-DoF, about
    // the newest keyframe), and their hosted points with them (cheap stand-in for a pose graph)
    void distribute(const Pose &T_new, int k_link);
    // Extra points of the newest map keyframe: det = its ORB detections, links = (detection, map point)
    // accepted by the relocalization matching while it was in the window (relinks).
    void extra_step(std::vector<KfFeat> &&det, const std::vector<std::pair<int, int>> &links, const MapOptions &o, float focal, XStats *st);
    // Matches of the newest keyframe (pose solved, features with descriptors) to the map.
    // skip: track ids that must not be matched (live landmarks of the window, existing
    // associations). New associations (track id, map point) go to out.
    void associate(const Keyframe &cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                   const std::unordered_map<int, Landmark> &L, const std::unordered_map<int, int> &assoc,
                   std::vector<unsigned char> &mem, std::vector<std::pair<int, int>> *out, AssocStats *st,
                   std::vector<std::string> *cand_log = nullptr) const;
    // pose-free loop search (see MapOptions lf): same outputs as associate; st->votes / st->vote_kf added
    void associate_free(const Keyframe &cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                        const std::unordered_map<int, Landmark> &L, std::vector<unsigned char> &mem,
                        std::vector<std::pair<int, int>> *out, AssocStats *st);
    const std::vector<MapKf> &keyframes() const { return kf_; }
    // mode 3: local map tracking (see MapOptions); out: (detection index, map point)
    int track_local(const Pose &T, double t_cur, const std::vector<KfFeat> &det, const std::vector<char> &det_ok,
                    const std::unordered_map<int, Landmark> &L, const MapOptions &o, float focal, std::vector<std::pair<int, int>> *out) const;
    // keep the PnP RANSAC inliers of (detection, map point) matches whose pose agrees with T (dp m, drot deg);
    // all dropped when the PnP is rejected. Returns the inliers kept.
    int pnp_filter(const Pose &T, unsigned seed, const std::vector<KfFeat> &det, const VioCamera &cam, const MapOptions &o, float thr_px,
                   double max_dp, double max_drot_deg, std::vector<unsigned char> &mem, std::vector<std::pair<int, int>> *m,
                   Pose *T_out = nullptr) const;
    // re-triangulate (linear midpoint + point-only Gauss-Newton, poses fixed) every point observed in the
    // newest map keyframe from all its map keyframe observations; updates X, n_good, par_deg, sigma, mature
    void retriangulate(const MapOptions &o, float focal, long *n_tri, long *n_mature);
    struct LbaStats {
        int local = 0, fixed = 0, points = 0, obs = 0, dropped = 0, iters = 0;
        double cost0 = 0, cost1 = 0, ms = 0;
        bool ok = false;
    };
    bool local_ba(const MapOptions &o, float focal, LbaStats *st);
    void set_rel(const Pose &rel) { if (!kf_.empty()) kf_.back().rel = rel, kf_.back().has_rel = true; }
    // (D) stage 2: proximity association under the camera pose T (map frame); appends (track id, map point)
    // to out, skipping tracks in skip and map points already in out
    int proximity(const Pose &T, double t_cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                  const std::unordered_map<int, Landmark> &L, const std::unordered_map<int, int> &assoc,
                  std::vector<std::pair<int, int>> *out) const;
    const std::vector<MapPoint> &points() const { return pt_; }
    std::vector<MapPoint> &points() { return pt_; }

private:
    bool covis_core(const MapOptions &o, float focal, CovisStats *st);
    std::vector<MapKf> kf_;
    std::vector<MapPoint> pt_;
    std::vector<std::vector<std::pair<int, int>>> pidx_;  // point -> (map keyframe, index in its obs), incremental
    std::vector<size_t> pidx_done_;
    // pose-free search: multi-index hashing of old map point descriptors (16 chunks of 16 bits; key chunk << 16 | value)
    std::unordered_map<uint32_t, std::vector<int>> mih_;
    std::vector<int> mih_pending_;  // points not indexed yet (too young or no descriptor yet)
    size_t mih_seen_ = 0;           // points looked at so far
    void mih_update(int last_old);
    void update_index();  // per map keyframe: observations already indexed
    std::unordered_map<int, int> by_track_;
};

}  // namespace pipe
}  // namespace vio
#endif
