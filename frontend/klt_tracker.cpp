#include "klt_tracker.h"

#include <algorithm>
#include <cmath>

#include <opencv2/features2d.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/video/tracking.hpp>

namespace vio {

void KltTracker::process(const cv::Mat &img, const std::vector<cv::Point2f> *start, KltFrameStats *st,
                         std::vector<int> *died)
{
    *st = KltFrameStats();
    std::vector<cv::Mat> pyr;
    const cv::Size win(opt_.win, opt_.win);
    cv::buildOpticalFlowPyramid(img, pyr, win, opt_.levels, true);
    st->tracked_in = static_cast<int>(pts_.size());
    if (!pts_.empty() && !pyr_prev_.empty()) {
        const cv::TermCriteria tc(cv::TermCriteria::COUNT | cv::TermCriteria::EPS, opt_.max_iter, opt_.eps);
        std::vector<cv::Point2f> nxt = start ? *start : pts_;
        std::vector<uchar> status;
        std::vector<float> err;
        cv::calcOpticalFlowPyrLK(pyr_prev_, pyr, pts_, nxt, status, err, win, opt_.levels, tc,
                                 cv::OPTFLOW_USE_INITIAL_FLOW);
        st->lk_points += static_cast<int>(pts_.size());
        std::vector<uchar> back_ok(pts_.size(), 1);
        std::vector<float> fbd(pts_.size(), -1.0f);
        if (opt_.fb_check) {
            std::vector<cv::Point2f> back = pts_;
            std::vector<uchar> bs;
            cv::calcOpticalFlowPyrLK(pyr, pyr_prev_, nxt, back, bs, err, win,
                                     opt_.fb_levels < 0 ? opt_.levels : opt_.fb_levels, tc,
                                     cv::OPTFLOW_USE_INITIAL_FLOW);
            st->lk_points += static_cast<int>(pts_.size());
            for (size_t i = 0; i < pts_.size(); i++) {
                const cv::Point2f d = back[i] - pts_[i];
                back_ok[i] = bs[i] && d.x * d.x + d.y * d.y <= opt_.fb_thresh * opt_.fb_thresh;
                fbd[i] = bs[i] ? std::sqrt(d.x * d.x + d.y * d.y) : INFINITY;
            }
        }
        std::vector<cv::Point2f> np, pp;
        std::vector<int> nid, nage;
        std::vector<float> nfb;
        cprev_.clear(), cnext_.clear(), cfb_.clear(), cage_.clear();
        const float W = static_cast<float>(img.cols), H = static_cast<float>(img.rows), b = opt_.border;
        for (size_t i = 0; i < pts_.size(); i++) {
            const cv::Point2f &q = nxt[i];
            bool keep = true;
            if (!status[i] || !std::isfinite(q.x) || !std::isfinite(q.y)) {
                st->lk_fail++;
                keep = false;
            } else if (q.x < b || q.y < b || q.x > W - 1 - b || q.y > H - 1 - b) {
                st->border++;
                keep = false;
            } else {
                cprev_.push_back(pts_[i]), cnext_.push_back(q), cfb_.push_back(fbd[i]), cage_.push_back(age_[i]);
            }
            if (keep && !back_ok[i]) {
                st->fb_reject++;
                keep = false;
            }
            if (!keep) {
                if (died) died->push_back(age_[i]);
                continue;
            }
            np.push_back(q);
            pp.push_back(pts_[i]);
            nid.push_back(ids_[i]);
            nage.push_back(age_[i] + 1);
            nfb.push_back(fbd[i]);
        }
        pts_.swap(np);
        prev_.swap(pp);
        ids_.swap(nid);
        age_.swap(nage);
        fb_.swap(nfb);
    } else {
        prev_ = pts_;
        fb_.assign(pts_.size(), -1.0f);
        cprev_.clear(), cnext_.clear(), cfb_.clear(), cage_.clear();
    }
    st->survived = static_cast<int>(pts_.size());
    detect(img, st);
    pyr_prev_.swap(pyr);
}

int KltTracker::reject(const std::vector<unsigned char> &keep, std::vector<int> *died)
{
    size_t j = 0;
    int removed = 0;
    for (size_t i = 0; i < pts_.size(); i++) {
        if (i < keep.size() && !keep[i]) {
            if (died) died->push_back(age_[i]);
            removed++;
            continue;
        }
        pts_[j] = pts_[i], prev_[j] = prev_[i], ids_[j] = ids_[i], age_[j] = age_[i], fb_[j] = fb_[i];
        j++;
    }
    pts_.resize(j), prev_.resize(j), ids_.resize(j), age_.resize(j), fb_.resize(j);
    return removed;
}

void KltTracker::detect(const cv::Mat &img, KltFrameStats *st)
{
    const int C = opt_.grid_cols, R = opt_.grid_rows;
    const int quota = std::max(1, opt_.max_features / (C * R));
    std::vector<int> count(C * R, 0);
    const float cw = static_cast<float>(img.cols) / C, ch = static_cast<float>(img.rows) / R;
    auto cell_of = [&](const cv::Point2f &p) {
        const int cx = std::min(C - 1, std::max(0, static_cast<int>(p.x / cw)));
        const int cy = std::min(R - 1, std::max(0, static_cast<int>(p.y / ch)));
        return cy * C + cx;
    };
    for (const auto &p : pts_) count[cell_of(p)]++;
    if (static_cast<int>(pts_.size()) >= opt_.max_features) return;
    // minimum-distance mask around every current point
    cv::Mat mask(img.size(), CV_8U, cv::Scalar(255));
    const int b = static_cast<int>(std::ceil(opt_.border));
    mask(cv::Rect(0, 0, img.cols, b)).setTo(0);
    mask(cv::Rect(0, img.rows - b, img.cols, b)).setTo(0);
    mask(cv::Rect(0, 0, b, img.rows)).setTo(0);
    mask(cv::Rect(img.cols - b, 0, b, img.rows)).setTo(0);
    for (const auto &p : pts_) cv::circle(mask, p, static_cast<int>(opt_.min_distance), cv::Scalar(0), -1);
    int budget = opt_.max_features - static_cast<int>(pts_.size());
    for (int c = 0; c < C * R && budget > 0; c++) {
        const int need = std::min(quota - count[c], budget);
        if (need <= 0) continue;
        const int x0 = static_cast<int>((c % C) * cw), y0 = static_cast<int>((c / C) * ch);
        const int x1 = static_cast<int>(((c % C) + 1) * cw), y1 = static_cast<int>(((c / C) + 1) * ch);
        const cv::Rect roi(x0, y0, x1 - x0, y1 - y0);
        std::vector<cv::Point2f> corners;
        st->detect_calls++;
        if (opt_.detector == 0) {
            cv::goodFeaturesToTrack(img(roi), corners, need, opt_.gftt_quality, opt_.min_distance, mask(roi));
        } else {
            std::vector<cv::KeyPoint> kp;
            cv::FAST(img(roi), kp, opt_.fast_threshold, true);
            std::sort(kp.begin(), kp.end(), [](const cv::KeyPoint &a, const cv::KeyPoint &b2) { return a.response > b2.response; });
            const cv::Mat m = mask(roi);
            for (const auto &k : kp) {
                if (static_cast<int>(corners.size()) >= need) break;
                const cv::Point ip(cvRound(k.pt.x), cvRound(k.pt.y));
                if (m.at<uchar>(ip) == 0) continue;
                bool far = true;
                for (const auto &q : corners) {
                    const cv::Point2f d = q - k.pt;
                    if (d.x * d.x + d.y * d.y < opt_.min_distance * opt_.min_distance) {
                        far = false;
                        break;
                    }
                }
                if (far) corners.push_back(k.pt);
            }
        }
        for (auto &q : corners) {
            q.x += static_cast<float>(x0);
            q.y += static_cast<float>(y0);
            pts_.push_back(q);
            prev_.push_back(q);
            ids_.push_back(next_id_++);
            age_.push_back(1);
            fb_.push_back(-1.0f);
            cv::circle(mask, q, static_cast<int>(opt_.min_distance), cv::Scalar(0), -1);
        }
        budget -= static_cast<int>(corners.size());
        st->detected += static_cast<int>(corners.size());
    }
}

}  // namespace vio
