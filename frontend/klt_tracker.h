// KLT feature tracker for the E4 frontend (dev_plan E4). Uses OpenCV for the image
// processing (pyramids, Lucas-Kanade, corner detection); the DSP version is rewritten, so
// this is the reference for the algorithm configuration and its accuracy.
//
// Per frame: track the previous points into the new image from caller-supplied starting
// points (prediction), reject failures (LK status, optional forward-backward check, border),
// then refill empty grid cells with new corners (lazy detection: only cells below their quota,
// at a minimum distance from surviving tracks).
#ifndef VIO_FRONTEND_KLT_TRACKER_H
#define VIO_FRONTEND_KLT_TRACKER_H

#include <vector>

#include <opencv2/core.hpp>

namespace vio {

struct KltOptions {
    int max_features = 200;   // MAX_FEAT_PER_FRAME (dev_plan 1.2)
    int grid_cols = 8, grid_rows = 6;
    float min_distance = 20.0f;  // px between corners (new against all)
    int win = 21;             // LK window (px, odd)
    int levels = 3;           // pyramid levels above the base (OpenCV maxLevel)
    int max_iter = 30;
    double eps = 0.01;
    bool fb_check = true;     // forward-backward consistency (doubles the tracking cost)
    float fb_thresh = 1.0f;   // px
    int fb_levels = -1;       // pyramid levels of the backward pass (-1 = levels; VINS uses 1)
    float border = 3.0f;      // tracks closer to the image border are dropped
    int detector = 0;         // 0 GFTT (Shi-Tomasi), 1 FAST
    double gftt_quality = 0.01;
    int fast_threshold = 20;
};

struct KltFrameStats {
    int tracked_in = 0;     // tracks at the start of the frame
    int lk_fail = 0;        // LK status 0 or non-finite
    int fb_reject = 0;      // forward-backward error above threshold
    int border = 0;         // left the image
    int survived = 0;
    int detected = 0;       // new corners
    int detect_calls = 0;   // grid cells searched
    int lk_points = 0;      // points sent through LK (forward + backward)
};

class KltTracker {
public:
    explicit KltTracker(const KltOptions &o) : opt_(o) {}

    // Current tracks (after the last process()).
    const std::vector<cv::Point2f> &points() const { return pts_; }
    const std::vector<int> &ids() const { return ids_; }
    const std::vector<int> &ages() const { return age_; }  // frames tracked (1 = new)
    // Points of the previous frame for the current tracks (only for tracks with age > 1).
    const std::vector<cv::Point2f> &prev_points() const { return prev_; }
    // Forward-backward distance (px) of the current tracks in the last frame: -1 not checked
    // (new track or fb_check off), +inf backward LK failed.
    const std::vector<float> &fb_dist() const { return fb_; }
    // Every LK success of the last frame before the FB decision (in-image, finite), FB rejects
    // included: previous point, tracked point, FB distance (as fb_dist), age before this frame.
    // For measuring the FB distance against an independent error (track_bench).
    const std::vector<cv::Point2f> &cand_prev() const { return cprev_; }
    const std::vector<cv::Point2f> &cand_next() const { return cnext_; }
    const std::vector<float> &cand_fb() const { return cfb_; }
    const std::vector<int> &cand_age() const { return cage_; }

    // img: 8-bit grayscale. start: starting point for each current track (same order as
    // points()), or nullptr to start at the previous position. died: lengths (age) of the
    // tracks lost in this frame are appended.
    void process(const cv::Mat &img, const std::vector<cv::Point2f> *start, KltFrameStats *st,
                 std::vector<int> *died);

    // Drop the tracks with keep[i] == 0 (e.g. epipolar outliers); their lengths go to died.
    // Returns the number removed.
    int reject(const std::vector<unsigned char> &keep, std::vector<int> *died);
    // Change the corner budget and spacing for the next detections (existing tracks are kept).
    void set_density(int max_features, float min_distance) { opt_.max_features = max_features, opt_.min_distance = min_distance; }

private:
    void detect(const cv::Mat &img, KltFrameStats *st);

    KltOptions opt_;
    std::vector<cv::Mat> pyr_prev_;
    std::vector<cv::Point2f> pts_, prev_;
    std::vector<int> ids_, age_;
    std::vector<float> fb_;
    std::vector<cv::Point2f> cprev_, cnext_;
    std::vector<float> cfb_;
    std::vector<int> cage_;
    int next_id_ = 0;
};

}  // namespace vio
#endif
