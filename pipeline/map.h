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

struct MapKf {
    double t;
    Pose T_wc;
};

struct MapPoint {
    int track;          // track id it came from
    int host;           // map keyframe
    float hx, hy;       // normalized bearing in the host
    float X[3];         // world
    std::array<uint8_t, 32> desc;
    int n_assoc = 0;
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
    // mode 0: verified matches enter the window BA (v1/v2, not adopted). mode 1 (user decision
    // 2026-12-05, option b): the window never sees the map; a verified PnP pose only sets an
    // output correction (4-DoF world transform raw VIO -> map), applied rate-limited to the output
    int mode = 0;
    double agree_dp = 0.10, agree_drot_deg = 1.0, agree_s = 5.0;  // two accepted PnP poses within agree_s s must agree
    // walk toward the target in proportion to the distance travelled (raw output), so a correction
    // adds at most step_m / step_deg per m to the relative error over any distance (a per-frame
    // limit put a 6.5 cm step into 1 m segments of slow starts, reports/E8.md M6 (b))
    double step_m = 0.01, step_deg = 0.02;                         // per m travelled
};

struct AssocStats {
    int candidates = 0, matches = 0, inliers = 0;
    int pnp_status = -9, pnp_accepted = 0, reject = 0;  // reject: 1 few matches, 2 pnp, 3 drift bound
    int pnp_reason = 0, ransac_inliers = 0;
    float pnp_rms = 0, sigma_pos = 0, sigma_rot = 0;
    double dp = 0, drot_deg = 0;
    double R_wc[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, p_wc[3] = {0, 0, 0};  // accepted PnP camera pose (map world)
};

class Map {
public:
    void clear() { kf_.clear(), pt_.clear(), by_track_.clear(); }
    // A keyframe leaving the window: its landmarks (live landmark table) become map points.
    void add_keyframe(const Keyframe &kf, const std::vector<KfFeat> &feat, const std::unordered_map<int, Landmark> &L,
                      const std::unordered_map<int, int> &assoc);
    // Matches of the newest keyframe (pose solved, features with descriptors) to the map.
    // skip: track ids that must not be matched (live landmarks of the window, existing
    // associations). New associations (track id, map point) go to out.
    void associate(const Keyframe &cur, const std::vector<KfFeat> &feat, const VioCamera &cam, const MapOptions &o,
                   const std::unordered_map<int, Landmark> &L, const std::unordered_map<int, int> &assoc,
                   std::vector<unsigned char> &mem, std::vector<std::pair<int, int>> *out, AssocStats *st,
                   std::vector<std::string> *cand_log = nullptr) const;
    const std::vector<MapKf> &keyframes() const { return kf_; }
    const std::vector<MapPoint> &points() const { return pt_; }
    std::vector<MapPoint> &points() { return pt_; }

private:
    std::vector<MapKf> kf_;
    std::vector<MapPoint> pt_;
    std::unordered_map<int, int> by_track_;
};

}  // namespace pipe
}  // namespace vio
#endif
