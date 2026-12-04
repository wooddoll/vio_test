#!/usr/bin/env python3
"""GT study of map re-association candidates (reports/E8.md M6).

  map_cand_study.py RUN_DIR [RUN_DIR ...]   RUN_DIR = .../<SEQ> with vins.log from
  E8_MAP=1 E8_MAP_LOGCAND=1 tools/e8/run_pipeline --mode vio

Every "covis cand" line (best candidate per projected map point, before the Hamming / ratio /
PnP tests) is judged by the GT epipolar distance (< 3 px consistent, tools/covis_check.py) and
binned by Hamming distance, ratio to the second best and distance to the projection.
"""
import sys, os, re, math, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import covis_check as cc
for run in sys.argv[1:]:
    seq = os.path.basename(os.path.normpath(run))
    gt = cc.read_gt(seq); Rbc, pbc = cc.read_T_bc(seq)
    rows = []
    for m in re.finditer(r"covis cand (\S+) (\S+) (\S+) (\S+) (\S+) (\S+) (\d+) (\d+) (\S+)", open(os.path.join(run, "vins.log")).read()):
        tm, xm, ym, tc, uc, vc, h1, h2, dpx = (float(x) for x in m.groups())
        a, b = cc.pose_at(gt, tm), cc.pose_at(gt, tc)
        if a is None or b is None: continue
        Rwm, pwm = a[0] @ Rbc, a[1] + a[0] @ pbc
        Rwc, pwc = b[0] @ Rbc, b[1] + b[0] @ pbc
        Rcm = Rwc.T @ Rwm; tcm = Rwc.T @ (pwm - pwc)
        if np.linalg.norm(tcm) < 0.05: continue
        l = cc.skew(tcm) @ Rcm @ np.array([xm, ym, 1.0])
        e = abs(l @ np.array([uc, vc, 1.0])) / math.hypot(l[0], l[1]) * cc.FOCAL
        rows.append((h1, h2, dpx, e, tc - tm))
    r = np.array(rows)
    ok = r[:, 3] < 3
    print(f"== {seq}: {len(r)} candidates, GT-consistent {ok.mean()*100:.1f}%")
    for lo, hi in [(0, 20), (20, 30), (30, 40), (40, 50), (50, 64), (64, 256)]:
        s = (r[:, 0] >= lo) & (r[:, 0] < hi)
        if s.sum(): print(f"  ham {lo:3d}-{hi:3d}: n {s.sum():6d} ok {ok[s].mean()*100:5.1f}%")
    ratio = r[:, 0] / np.maximum(r[:, 1], 1)
    for lo, hi in [(0, .6), (.6, .7), (.7, .8), (.8, .9), (.9, 1.01)]:
        s = (ratio >= lo) & (ratio < hi) & (r[:, 0] < 50)
        if s.sum(): print(f"  ratio {lo:.1f}-{hi:.1f} (ham<50): n {s.sum():6d} ok {ok[s].mean()*100:5.1f}%")
    for lo, hi in [(0, 3), (3, 6), (6, 10), (10, 20), (20, 41)]:
        s = (r[:, 2] >= lo) & (r[:, 2] < hi) & (r[:, 0] < 50)
        if s.sum(): print(f"  pred dist {lo}-{hi} px (ham<50): n {s.sum():6d} ok {ok[s].mean()*100:5.1f}%")
    s = (r[:, 2] < 3)
    print(f"  pred < 3 px any ham: n {s.sum()} ok {ok[s].mean()*100:.1f}%  | median ham of ok {np.median(r[ok,0]):.0f}, of wrong {np.median(r[~ok,0]):.0f}")
