#!/usr/bin/env python3
"""Runtime failure-detection rules replayed on recorded runs (E3 plan step 2: detection delay).

For every run results/E3s5/<NAME>/<SEQ>/ (vins_stats.csv + traj.txt of the core backend in VINS),
replays candidate rules and reports, per rule, the false positives on healthy runs and the
detection time on diverged ones (seconds after the first NON_LINEAR solve).

  tools/detect_signals.py [--names REGEX] [--div 1.0] [--detail]

Outcome: diverged when the ATE (results/E3s5/ate_rpe.csv) is above --div or not ok, or when the
worst segment in results/E3s5/segments.csv is above --div (runs with a reinit). A run that was
reinitialized is replayed only up to its first reinit (what the rule could have seen).

Rules (K = consecutive solves / frames):
  cost C K     final cost > C or solve failure
  feat F K     backend landmarks (n_features) < F
  jump J K     published position step / dt > J m/s (traj.txt)
  speed V K    newest velocity > V m/s          (new stats columns only)
  rev R K      revision of the previous newest frame > R m (new stats columns only)
  ratio Q K    n_features / n_track < Q         (new stats columns only)
"""
import argparse
import csv
import math
import os
import re
from collections import defaultdict

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "E3s5")


def fnum(x, default=math.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def load_outcomes(div):
    out = {}
    p = os.path.join(ROOT, "ate_rpe.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            ate = fnum(r.get("ate_se3"), math.inf) if r.get("status") == "ok" else math.inf
            out[(r["baseline"], r["sequence"])] = ate > div
    p = os.path.join(ROOT, "segments.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            out[(r["name"], r["sequence"])] = fnum(r["worst_seg"], math.inf) > div
    return out


def reinit_time(run_dir):
    p = os.path.join(run_dir, "vins.log")
    if not os.path.exists(p):
        return None
    for line in open(p, errors="replace"):
        m = re.search(r"failure detected at ([0-9.]+)", line)
        if m:
            return float(m.group(1))
    return None


def load_run(run_dir):
    rows = []
    t_stop = reinit_time(run_dir)
    for r in csv.DictReader(open(os.path.join(run_dir, "vins_stats.csv"))):
        if r["solver_flag"] != "1":
            continue
        t = fnum(r["stamp"])
        if t_stop is not None and t > t_stop:
            break
        rows.append({
            "t": t, "cost": fnum(r["final_cost"], math.inf), "term": int(fnum(r["termination"], -3)),
            "nf": int(fnum(r["n_features"], 0)), "ntr": int(fnum(r.get("n_track"), -1)),
            "v": math.sqrt(sum(fnum(r.get(k), 0.0) ** 2 for k in ("vx", "vy", "vz"))) if "vx" in r else None,
            "rev": fnum(r.get("rev"), -1.0) if "rev" in r else None,
        })
    traj = []
    tp = os.path.join(run_dir, "traj.txt")
    if os.path.exists(tp):
        for line in open(tp):
            v = line.split()
            if len(v) >= 4:
                t = float(v[0])
                t = t * 1e-9 if t > 1e12 else t
                if t_stop is not None and t > t_stop:
                    break
                traj.append((t, float(v[1]), float(v[2]), float(v[3])))
    return rows, traj


def first_fire(seq, pred, K):
    """seq: list of (t, value); first t where pred holds K times in a row"""
    run = 0
    for t, x in seq:
        run = run + 1 if pred(x) else 0
        if run >= K:
            return t
    return None


def rules():
    R = []
    for K in (5,):
        R.append(("cost 5000 x%d" % K, "cost", lambda r: r["term"] < 0 or not (r["cost"] <= 5000), K))
    for F in (5, 8, 10, 15):
        for K in (5, 10, 20, 40):
            R.append(("feat <%d x%d" % (F, K), "stats", (lambda F: lambda r: r["nf"] < F)(F), K))
    for J in (5, 8, 12, 20):
        for K in (1, 2, 3):
            R.append(("jump >%d m/s x%d" % (J, K), "traj", J, K))
    for V in (4,):
        R.append(("speed >%d x5" % V, "new_v", (lambda V: lambda r: r["v"] is not None and r["v"] > V)(V), 5))
    for Rv in (0.05, 0.1, 0.2, 0.5):
        for K in (1, 3):
            R.append(("rev >%.2f m x%d" % (Rv, K), "new_rev", (lambda Rv: lambda r: r["rev"] is not None and r["rev"] > Rv)(Rv), K))
    for Q in (0.05, 0.1, 0.2):
        for K in (5, 10, 20):
            R.append(("ratio <%.2f x%d" % (Q, K), "new_ratio",
                      (lambda Q: lambda r: r["ntr"] > 0 and r["nf"] / r["ntr"] < Q)(Q), K))
    return R


def fire(rule, rows, traj):
    name, kind, arg, K = rule
    if kind == "traj":
        seq = []
        for (t0, *p0), (t1, *p1) in zip(traj, traj[1:]):
            dt = t1 - t0
            if dt > 0:
                seq.append((t1, math.dist(p0, p1) / dt))
        return first_fire(seq, lambda s: s > arg, K)
    if kind.startswith("new_"):
        if not rows or (kind == "new_v" and rows[0]["v"] is None) or (kind == "new_rev" and rows[0]["rev"] is None) \
                or (kind == "new_ratio" and rows[0]["ntr"] < 0):
            return "n/a"
    return first_fire([(r["t"], r) for r in rows], arg, K)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", default=".*")
    ap.add_argument("--div", type=float, default=1.0)
    ap.add_argument("--detail", action="store_true")
    a = ap.parse_args()
    outcome = load_outcomes(a.div)
    runs = []
    for name in sorted(os.listdir(ROOT)):
        d = os.path.join(ROOT, name)
        if not os.path.isdir(d) or not re.search(a.names, name):
            continue
        for seq in sorted(os.listdir(d)):
            rd = os.path.join(d, seq)
            if not os.path.exists(os.path.join(rd, "vins_stats.csv")) or (name, seq) not in outcome:
                continue
            rows, traj = load_run(rd)
            if rows:
                runs.append((name, seq, outcome[(name, seq)], rows, traj))
    ndiv = sum(r[2] for r in runs)
    print(f"{len(runs)} runs, {ndiv} diverged (ATE or worst segment > {a.div} m)")
    print(f"{'rule':22s} {'false pos':>10s} {'detected':>9s} {'delay med':>9s} {'max':>6s}  (s after init)")
    detail = defaultdict(dict)
    for rule in rules():
        fp = det = applicable = 0
        delays = []
        for name, seq, bad, rows, traj in runs:
            t = fire(rule, rows, traj)
            if t == "n/a":
                continue
            applicable += 1
            t0 = rows[0]["t"]
            if bad:
                detail[(name, seq)][rule[0]] = None if t is None else t - t0
                if t is not None:
                    det += 1
                    delays.append(t - t0)
            elif t is not None:
                fp += 1
        if applicable == 0:
            continue
        nb = sum(1 for name, seq, bad, rows, traj in runs if bad and fire(rule, rows, traj) != "n/a")
        nh = applicable - nb
        delays.sort()
        med = delays[len(delays) // 2] if delays else math.nan
        mx = delays[-1] if delays else math.nan
        print(f"{rule[0]:22s} {fp:4d}/{nh:<5d} {det:3d}/{nb:<5d} {med:9.1f} {mx:6.1f}")
    if a.detail:
        for (name, seq), d in sorted(detail.items()):
            keys = [k for k in d if k.startswith(("cost", "feat <10 x10", "feat <8 x20", "jump >8 m/s x1", "jump >12"))]
            print(f"{name:24s} {seq:18s} " + " ".join(f"{k}={'-' if d[k] is None else '%.1f' % d[k]}" for k in keys))


if __name__ == "__main__":
    main()
