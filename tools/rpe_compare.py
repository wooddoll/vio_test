#!/usr/bin/env python3
"""Compare run groups on local accuracy (results/*/rpe.csv from tools/eval_rpe.py).

  rpe_compare.py [--seqs S1,S2] [--metrics rpe5_t50,rpe10_t50,rpe1_t50,rpe5_r50,ate6] LABEL=REGEX ...

Each group is the runs whose name matches REGEX (full match). Per sequence and metric: the median
over the group's runs and, for every group after the first, its change against the first group.
The last column per metric is the noise: the median within-group spread ((max - min) / median)
of the groups with >= 3 runs, so a change smaller than it is not a difference.
"""
import argparse
import csv
import math
import os
import re

ROOTS = ["results/E3s5/rpe.csv", "results/E0/rpe.csv", "results/E8/rpe.csv"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seqs")
    ap.add_argument("--metrics", default="rpe5_t50,rpe10_t50,rpe1_t50,rpe5_r50,ate6")
    ap.add_argument("groups", nargs="+")
    a = ap.parse_args()
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    rows = []
    for p in ROOTS:
        fp = os.path.join(here, p)
        if os.path.exists(fp):
            rows += list(csv.DictReader(open(fp)))
    groups = [g.split("=", 1) for g in a.groups]
    mets = a.metrics.split(",")
    seqs = a.seqs.split(",") if a.seqs else sorted({r["sequence"] for r in rows for _, rx in groups if re.fullmatch(rx, r["name"])})

    def vals(rx, s, m):
        return sorted(float(r[m]) for r in rows if r["sequence"] == s and re.fullmatch(rx, r["name"]) and r[m] not in ("", "nan"))

    med = lambda v: v[len(v) // 2] if v else math.nan
    for m in mets:
        print(f"### {m}")
        print("| seq | " + " | ".join(f"{l} (n)" for l, _ in groups) + " | spread |")
        print("|---|" + "---|" * (len(groups) + 1))
        tot = [[] for _ in groups]
        for s in seqs:
            cells, spreads = [], []
            base = med(vals(groups[0][1], s, m))
            for gi, (l, rx) in enumerate(groups):
                v = vals(rx, s, m)
                if len(v) >= 3 and med(v) > 0:
                    spreads.append((v[-1] - v[0]) / med(v))
                x = med(v)
                if gi == 0 or math.isnan(base) or math.isnan(x) or base == 0:
                    cells.append(f"{x:.3f} ({len(v)})")
                else:
                    cells.append(f"{x:.3f} ({len(v)}, {100 * (x / base - 1):+.0f}%)")
                    tot[gi].append(x / base)
            print(f"| {s} | " + " | ".join(cells) + f" | {100 * med(sorted(spreads)):.0f}% |" if spreads else f"| {s} | " + " | ".join(cells) + " | - |")
        print("| geo. mean change | - | " + " | ".join(
            f"{100 * (math.exp(sum(math.log(x) for x in t) / len(t)) - 1):+.1f}%" if t else "-" for t in tot[1:]) + " | |")
        print()


if __name__ == "__main__":
    main()
