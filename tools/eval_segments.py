#!/usr/bin/env python3
"""Segment-wise evaluation for runs with reinitialization (E3 plan step 2).

A reinitialization (adapter log line "core backend: failure detected at <t> ...") starts a
new, unrelated world frame, so a single alignment of the whole trajectory is meaningless.
The trajectory is cut at those times and every segment is SE3-aligned on its own.

    eval_segments.py --results /vio_test/results/E3s5 --data /data NAME [NAME ...]

Per run (NAME/SEQ):
  n_reinit   reinitializations
  tracked    fraction of the GT time span covered by usable segments (>= --min-span s
             and segment ATE <= --div m); the rest is lost (initializing, short, diverged)
  seg_ate    RMS position error over all usable segments (each SE3-aligned)
  first_ate  ATE of the first segment alone (comparable to runs without reinit until the
             first failure)
  worst_seg  largest segment ATE (diverged segments included)
Writes <results>/segments.csv (rows for the given names, replacing earlier rows of them).
"""
import argparse
import copy
import csv
import math
import re
from pathlib import Path

import numpy as np
from evo.core import metrics, sync
from evo.core.trajectory import PoseTrajectory3D
from evo.tools import file_interface

FIELDS = ["name", "sequence", "n_reinit", "tracked", "seg_ate", "first_ate", "worst_seg", "segments"]
FAIL = re.compile(r"core backend: failure detected at ([0-9.]+)")


def cut(est, times):
    edges = [-math.inf] + sorted(times) + [math.inf]
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (est.timestamps > a) & (est.timestamps <= b)
        if m.sum() >= 2:
            out.append(PoseTrajectory3D(poses_se3=[p for p, k in zip(est.poses_se3, m) if k],
                                        timestamps=est.timestamps[m]))
    return out


def evaluate(gt, est_path, log_path, min_span, div):
    est = file_interface.read_tum_trajectory_file(str(est_path))
    times = [float(m.group(1)) for m in FAIL.finditer(log_path.read_text(errors="ignore"))] if log_path.exists() else []
    span_gt = gt.timestamps[-1] - gt.timestamps[0]
    sq, n, tracked, segs, first, worst = 0.0, 0, 0.0, [], None, 0.0
    for seg in cut(est, times):
        try:
            g, e = sync.associate_trajectories(gt, seg, max_diff=0.01)
        except Exception:
            continue
        span = e.timestamps[-1] - e.timestamps[0]
        if e.num_poses < 3:
            continue
        e = copy.deepcopy(e)
        e.align(g, correct_scale=False)
        ape = metrics.APE(metrics.PoseRelation.translation_part)
        ape.process_data((g, e))
        rmse = float(ape.get_statistic(metrics.StatisticsType.rmse))
        if first is None:
            first = rmse
        worst = max(worst, rmse)
        segs.append(f"{span:.0f}s:{rmse:.3f}")
        if span >= min_span and rmse <= div:
            sq += float(np.sum(ape.error ** 2))
            n += len(ape.error)
            tracked += span
    return {"n_reinit": len(times), "tracked": round(tracked / span_gt, 3),
            "seg_ate": round(math.sqrt(sq / n), 4) if n else "", "first_ate": round(first, 4) if first is not None else "",
            "worst_seg": round(worst, 3), "segments": " ".join(segs)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--min-span", type=float, default=5.0)
    ap.add_argument("--div", type=float, default=5.0)
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    rows = []
    for name in a.names:
        for d in sorted((a.results / name).iterdir()):
            traj = d / "traj.txt"
            if not traj.exists() or traj.stat().st_size == 0:
                continue
            gt = file_interface.read_euroc_csv_trajectory(str(a.data / "euroc" / d.name / "gt_openvins.csv"))
            row = {"name": name, "sequence": d.name}
            try:
                row.update(evaluate(gt, traj, d / "vins.log", a.min_span, a.div))
            except Exception as e:
                row["segments"] = f"error: {e}"[:80]
            rows.append(row)
            print(" | ".join(str(row.get(k, "")) for k in FIELDS))
    out = a.results / "segments.csv"
    old = []
    if out.exists():
        with open(out) as f:
            old = [r for r in csv.DictReader(f) if r["name"] not in a.names]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(old + rows)


if __name__ == "__main__":
    main()
