#!/usr/bin/env python3
"""Output health of runs with the 1a gate (VINS_CORE_PROBATION; vins_stats.csv column health).

Per run results/E3s5/<NAME>/<SEQ>/, the initializations are split as in tools/init_signals.py
(bad: ended by a detected failure, or segment ATE above --div). Time between consecutive stats
rows is attributed to the health of the earlier row.

  tools/eval_health.py [--div 0.5] NAME [NAME ...]     (NAME may be a regex)

Prints per run: initializations (bad), seconds of output marked trusted (health 0) inside bad
segments, trusted share of good segments, seconds degraded (health 3), and the totals.
"""
import argparse
import csv
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import init_signals as I  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--div", type=float, default=0.5)
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    ates = I.seg_ates()
    tot = {"ev": 0, "bad": 0, "bad_tr": 0.0, "bad_s": 0.0, "good_tr": 0.0, "good_s": 0.0, "deg": 0.0, "never": 0}
    print("run | inits (bad) | bad trusted s / bad s | good trusted share | degraded s")
    for name in sorted(os.listdir(I.ROOT)):
        if not any(re.fullmatch(p, name) for p in a.names):
            continue
        for seq in sorted(os.listdir(os.path.join(I.ROOT, name))):
            rd = os.path.join(I.ROOT, name, seq)
            sp = os.path.join(rd, "vins_stats.csv")
            if not os.path.exists(sp) or (name, seq) not in ates:
                continue
            rows = [(I.fnum(r["stamp"]), int(I.fnum(r.get("health"), -1))) for r in csv.DictReader(open(sp))]
            ev = I.events(rd)
            segs = ates[(name, seq)]
            bounds = [e["t0"] for e in ev] + [math.inf]
            nb = 0
            btr = bs = gtr = gs = deg = 0.0
            for i, e in enumerate(ev):
                ate = segs[i][1] if i < len(segs) else math.nan
                bad = e["ended_by_failure"] or not (ate <= a.div)
                nb += bad
                trusted = span = 0.0
                for (t, h), (t2, _) in zip(rows, rows[1:]):
                    if not (bounds[i] <= t < bounds[i + 1]):
                        continue
                    dt = t2 - t
                    span += dt
                    trusted += dt if h == 0 else 0.0
                    deg += dt if h == 3 else 0.0
                if bad:
                    btr += trusted
                    bs += span
                    tot["never"] += trusted == 0.0
                else:
                    gtr += trusted
                    gs += span
            print(f"{name}/{seq} | {len(ev)} ({nb}) | {btr:.1f} / {bs:.1f} | {gtr / gs if gs else math.nan:.3f} | {deg:.1f}")
            tot["ev"] += len(ev)
            tot["bad"] += nb
            tot["bad_tr"] += btr
            tot["bad_s"] += bs
            tot["good_tr"] += gtr
            tot["good_s"] += gs
            tot["deg"] += deg
    print(f"total | {tot['ev']} ({tot['bad']}) | {tot['bad_tr']:.1f} / {tot['bad_s']:.1f}, bad never trusted "
          f"{tot['never']}/{tot['bad']} | {tot['good_tr'] / max(tot['good_s'], 1e-9):.3f} | {tot['deg']:.1f}")


if __name__ == "__main__":
    main()
