#!/usr/bin/env python3
"""GT check of pose-graph loop edges (E8 M6).

Each loop edge is logged by the estimator as
  pgloop <t_old> <t_new> <dp_x> <dp_y> <dp_z> <dth> <src> <links> <inliers>
dp: position of the new keyframe in the yaw frame of the old one (body = IMU), dth: relative yaw (rad),
src: 0 projection association, 1 pose-free search.

The same relative pose is formed from GT (gt_openvins.csv only) and from the raw VIO keyframe trajectory
(raw_traj.txt of the run, E8_MAP_DUMP). A loop edge is false when its translation error exceeds --bad-m or its
yaw error exceeds --bad-deg. EuRoC MH: the GT attitude is not measured, so yaw errors there carry GT error.

  loop_check.py --root build/scratch/fa --run xlm
"""
import argparse
import math
import os
import re

import numpy as np

SEQS = ("MH_01_easy MH_02_easy MH_03_medium MH_04_difficult MH_05_difficult V1_01_easy V1_02_medium "
        "V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult").split()
DATA = os.environ.get("VIO_DATA", os.path.expanduser("~/Workspace/vio_data"))


def yaw_of_q(w, x, y, z):  # body yaw: atan2(R10, R00)
    return math.atan2(2 * (x * y + w * z), 1 - 2 * (y * y + z * z))


def rel(p0, th0, p1, th1):
    c, s = math.cos(th0), math.sin(th0)
    d = p1 - p0
    return np.array([c * d[0] + s * d[1], -s * d[0] + c * d[1], d[2]]), math.remainder(th1 - th0, 2 * math.pi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--bad-m", type=float, default=0.3)
    ap.add_argument("--bad-deg", type=float, default=5.0)
    a = ap.parse_args()
    allr = []
    print("seq | loops (proj / free) | meas err t p50 / p90 / max m | yaw p50 / p90 deg | raw VIO err t p50 m | false (proj / free)")
    for s in SEQS:
        d = os.path.join(a.root, a.run, s)
        try:
            log = open(os.path.join(d, "vins.log")).read()
            raw = np.loadtxt(os.path.join(d, "raw_traj.txt"))
        except OSError:
            continue
        g = np.loadtxt(os.path.join(DATA, "euroc", s, "gt_openvins.csv"), delimiter=",", comments="#")
        gt = g[:, 0] * 1e-9

        def gpose(t):
            i = min(max(np.searchsorted(gt, t), 1), len(gt) - 1)
            f = (t - gt[i - 1]) / (gt[i] - gt[i - 1])
            p = (1 - f) * g[i - 1, 1:4] + f * g[i, 1:4]
            q = g[i if f > 0.5 else i - 1, 4:8]
            return p, yaw_of_q(*q)

        def rpose(t):
            i = int(np.argmin(np.abs(raw[:, 0] - t)))
            qx, qy, qz, qw = raw[i, 4:8]
            return raw[i, 1:4], yaw_of_q(qw, qx, qy, qz)

        rows = []
        for m in re.finditer(r"pgloop (\S+) (\S+) (\S+) (\S+) (\S+) (\S+) (\d+) (\d+) (\d+)", log):
            t0, t1 = float(m.group(1)), float(m.group(2))
            dp = np.array([float(m.group(k)) for k in (3, 4, 5)])
            dth = float(m.group(6))
            src = int(m.group(7))
            gr, gth = rel(*gpose(t0), *gpose(t1))
            rr, rth = rel(*rpose(t0), *rpose(t1))
            et = np.linalg.norm(dp - gr)
            ey = abs(math.degrees(math.remainder(dth - gth, 2 * math.pi)))
            er = np.linalg.norm(rr - gr)
            bad = et > a.bad_m or ey > a.bad_deg
            rows.append((et, ey, er, src, bad, t1 - t0))
        allr += rows
        if not rows:
            print("%s | 0" % s)
            continue
        r = np.array(rows)
        npj, nfr = int((r[:, 3] == 0).sum()), int((r[:, 3] == 1).sum())
        bp, bf = int(((r[:, 3] == 0) & (r[:, 4] == 1)).sum()), int(((r[:, 3] == 1) & (r[:, 4] == 1)).sum())
        print("%s | %d (%d / %d) | %.3f / %.3f / %.3f | %.2f / %.2f | %.3f | %d (%d / %d)" % (
            s, len(r), npj, nfr, np.median(r[:, 0]), np.percentile(r[:, 0], 90), r[:, 0].max(),
            np.median(r[:, 1]), np.percentile(r[:, 1], 90), np.median(r[:, 2]), bp + bf, bp, bf))
    if allr:
        r = np.array(allr)
        for name, msk in (("all", r[:, 3] >= 0), ("projection", r[:, 3] == 0), ("pose-free", r[:, 3] == 1)):
            if msk.sum() == 0:
                continue
            q = r[msk]
            print("%s: %d loops, false %d (%.1f%%), meas err t p50 %.3f p90 %.3f m, yaw p50 %.2f p90 %.2f deg, raw VIO err t p50 %.3f m" % (
                name, len(q), int(q[:, 4].sum()), 100 * q[:, 4].mean(), np.median(q[:, 0]), np.percentile(q[:, 0], 90),
                np.median(q[:, 1]), np.percentile(q[:, 1], 90), np.median(q[:, 2])))


if __name__ == "__main__":
    main()
