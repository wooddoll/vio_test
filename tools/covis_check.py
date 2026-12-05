#!/usr/bin/env python3
"""Ground-truth check of covisibility map associations (VINS adapter, VINS_CORE_COVIS).

The adapter logs every confirmed association as
  covis assoc <t_map> <x_map> <y_map> <t_cur> <u_cur> <v_cur> <track_len>
(normalized, undistorted image coordinates of the map point in its map keyframe and of the
associated feature in the current frame). With GT camera poses at both stamps the two
observations of a correct association satisfy the epipolar constraint; the error is the
distance of the current observation to the epipolar line, in px (focal 460, as VINS). An
association whose error exceeds --bad px is counted wrong. Pairs with too little baseline
(< --min-base m) are not judged (the epipolar line is ill-defined), nor pairs without GT.

  covis_check.py RUN_DIR [RUN_DIR ...] [--bad 3] [--min-base 0.05] [--tag N]
--tag: only lines whose last field is N (E8 map: 0 PnP link, 1 proximity link at the PnP keyframe,
2 proximity link under the corrected pose).
RUN_DIR = results/E3s5/<name>/<SEQ> (vins.log); GT: gt_openvins.csv, extrinsic: cam0 T_BS.
"""
import argparse
import bisect
import math
import os
import re

import numpy as np

DATA = os.environ.get("VIO_DATA", os.path.expanduser("~/Workspace/vio_data"))
FOCAL = 460.0


def quat_R(w, x, y, z):
    n = math.sqrt(w * w + x * x + y * y + z * z)
    w, x, y, z = w / n, x / n, y / n, z / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def read_gt(seq):
    t, P, Q = [], [], []
    for line in open(os.path.join(DATA, "euroc", seq, "gt_openvins.csv")):
        if line.startswith("#") or not line.strip():
            continue
        v = line.split(",")
        t.append(float(v[0]) * 1e-9)
        P.append([float(x) for x in v[1:4]])
        Q.append([float(x) for x in v[4:8]])
    return np.array(t), np.array(P), np.array(Q)


def slerp(q0, q1, s):
    d = float(np.dot(q0, q1))
    if d < 0:
        q1, d = -q1, -d
    if d > 0.9995:
        q = q0 + s * (q1 - q0)
    else:
        a = math.acos(d)
        q = (math.sin((1 - s) * a) * q0 + math.sin(s * a) * q1) / math.sin(a)
    return q / np.linalg.norm(q)


def pose_at(gt, x):
    """world <- body (R, p) at x, or None (outside or across a GT gap > 0.06 s)"""
    tg, Pg, Qg = gt
    j = bisect.bisect_left(tg, x)
    if j <= 0 or j >= len(tg) or tg[j] - tg[j - 1] > 0.06:
        return None
    s = (x - tg[j - 1]) / (tg[j] - tg[j - 1])
    return quat_R(*slerp(Qg[j - 1], Qg[j], s)), Pg[j - 1] + s * (Pg[j] - Pg[j - 1])


def read_T_bc(seq):
    txt = open(os.path.join(DATA, "euroc", seq, "mav0", "cam0", "sensor.yaml")).read()
    p = txt.index("T_BS")
    a, b = txt.index("[", p), txt.index("]", p)
    v = [float(x) for x in txt[a + 1:b].split(",")]
    T = np.array(v).reshape(4, 4)
    return T[:3, :3], T[:3, 3]


def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def check(run, bad, min_base, tag=None):
    seq = os.path.basename(os.path.normpath(run))
    gt = read_gt(seq)
    Rbc, pbc = read_T_bc(seq)
    errs, base_skip, nogt = [], 0, 0
    lens = []
    for m in re.finditer(r"covis assoc (\S+) (\S+) (\S+) (\S+) (\S+) (\S+) (\d+)", open(os.path.join(run, "vins.log"), errors="replace").read()):
        tm, xm, ym, tc, uc, vc, n = (float(x) for x in m.groups())
        if tag is not None and int(n) != tag:
            continue
        a, b = pose_at(gt, tm), pose_at(gt, tc)
        if a is None or b is None:
            nogt += 1
            continue
        Rwm, pwm = a[0] @ Rbc, a[1] + a[0] @ pbc  # world <- camera
        Rwc, pwc = b[0] @ Rbc, b[1] + b[0] @ pbc
        Rcm = Rwc.T @ Rwm
        tcm = Rwc.T @ (pwm - pwc)  # map camera centre in the current camera
        if np.linalg.norm(tcm) < min_base:
            base_skip += 1
            continue
        E = skew(tcm) @ Rcm
        l = E @ np.array([xm, ym, 1.0])
        e = abs(l @ np.array([uc, vc, 1.0])) / math.hypot(l[0], l[1]) * FOCAL
        errs.append(e)
        lens.append(tc - tm)
    errs = np.array(errs)
    nb = int((errs > bad).sum()) if len(errs) else 0
    pct = lambda p: float(np.percentile(errs, p)) if len(errs) else math.nan
    gap = np.array(lens)
    print(f"{run}: judged {len(errs)} (no GT {nogt}, short baseline {base_skip}), epipolar px p50 {pct(50):.2f} p90 {pct(90):.2f} "
          f"p99 {pct(99):.2f}, wrong (> {bad:g} px) {nb} ({100.0 * nb / max(len(errs), 1):.1f}%), "
          f"time since the map keyframe p50 {np.median(gap) if len(gap) else math.nan:.1f} s max {gap.max() if len(gap) else math.nan:.1f} s")
    return len(errs), nb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--bad", type=float, default=3.0)
    ap.add_argument("--min-base", type=float, default=0.05)
    ap.add_argument("--tag", type=int)
    a = ap.parse_args()
    tot = [0, 0]
    for r in a.runs:
        n, b = check(r, a.bad, a.min_base, a.tag)
        tot[0] += n
        tot[1] += b
    if len(a.runs) > 1:
        print(f"total: judged {tot[0]}, wrong {tot[1]} ({100.0 * tot[1] / max(tot[0], 1):.2f}%)")


if __name__ == "__main__":
    main()
