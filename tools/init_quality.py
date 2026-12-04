#!/usr/bin/env python3
"""Initialization quality signals vs outcome (E3 plan step 2).

For every run results/E3s5/<NAME>/<SEQ>/vins_stats.csv (core backend in VINS), takes the
first NON_LINEAR solves after VINS initialization and relates them to the run's outcome
(ATE from results/E3s5/ate_rpe.csv, diverged = ATE > --div or not ok).

  tools/init_quality.py [--names REGEX] [--window 2.0] [--csv out.csv]

Signals (first solve unless noted):
  c0      initial cost of the first NON_LINEAR solve (VINS initialization result)
  c1      its final cost
  imu1    IMU share of that final cost (0.5 imu_sse / final cost)
  cmax    largest final cost within --window seconds after initialization
  nfeat   features in the first window
"""
import argparse
import csv
import math
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "E3s5")


def load_ate(path):
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            try:
                ate = float(r["ate_se3"]) if r["status"] == "ok" else math.inf
            except ValueError:
                ate = math.inf
            out[(r["baseline"], r["sequence"])] = ate
    return out


def signals(path, window):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["solver_flag"] != "1":
                continue
            try:
                rows.append((float(r["stamp"]), float(r["initial_cost"]), float(r["final_cost"]),
                             float(r["num_parameters"]), int(r["n_features"]), int(r["termination"])))
            except ValueError:
                rows.append((float(r["stamp"]), math.nan, math.nan, math.nan, 0, -3))
    if not rows:
        return None
    t0, c0, c1, imu, nf, _ = rows[0]
    cmax = max((r[2] for r in rows if r[0] - t0 <= window and r[2] == r[2]), default=math.nan)
    return {"c0": c0, "c1": c1, "imu1": imu / c1 if c1 > 0 else math.nan, "cmax": cmax, "nfeat": nf}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", default=".*")
    ap.add_argument("--window", type=float, default=2.0)
    ap.add_argument("--div", type=float, default=5.0, help="ATE (m) above which a run counts as diverged")
    ap.add_argument("--csv")
    a = ap.parse_args()
    ate = load_ate(os.path.join(ROOT, "ate_rpe.csv"))
    runs = []
    for name in sorted(os.listdir(ROOT)):
        d = os.path.join(ROOT, name)
        if not os.path.isdir(d) or not re.search(a.names, name):
            continue
        for seq in sorted(os.listdir(d)):
            p = os.path.join(d, seq, "vins_stats.csv")
            if not os.path.isfile(p) or (name, seq) not in ate:
                continue
            s = signals(p, a.window)
            if s is None:
                continue
            s.update(name=name, seq=seq, ate=ate[(name, seq)], div=ate[(name, seq)] > a.div)
            runs.append(s)
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["name", "seq", "c0", "c1", "imu1", "cmax", "nfeat", "ate", "div"])
            w.writeheader()
            w.writerows(runs)
    nd = sum(r["div"] for r in runs)
    print(f"{len(runs)} runs, {nd} diverged (ATE > {a.div} m)")
    # threshold sweep: flag = signal > thr; report diverged caught / healthy flagged
    for key in ("c0", "c1", "cmax"):
        print(f"\n{key}: thr | flagged | diverged caught | healthy flagged")
        for thr in (500, 1000, 2000, 3000, 5000, 10000, 20000):
            fl = [r for r in runs if r[key] == r[key] and r[key] > thr]
            caught = sum(r["div"] for r in fl)
            print(f"  {thr:>6} | {len(fl):>4} | {caught}/{nd} | {len(fl) - caught}/{len(runs) - nd}")
    print("\ndiverged runs:")
    for r in runs:
        if r["div"]:
            print(f"  {r['name']}/{r['seq']}: c0 {r['c0']:.0f} c1 {r['c1']:.0f} cmax {r['cmax']:.0f} "
                  f"imu1 {r['imu1']:.2f} nfeat {r['nfeat']}")


if __name__ == "__main__":
    sys.exit(main())
