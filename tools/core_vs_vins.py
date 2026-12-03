#!/usr/bin/env python3
"""ATE of core-backend runs (results/E3s5/ate_rpe.csv) against the median of the E0 VINS runs.

    core_vs_vins.py NAME [NAME ...]

Rows: sequences any NAME has; columns: VINS median and range of its runs (vins_mono*),
then each NAME with its change against the median. ATE > 100 m is shown as diverged.
"""
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ORDER = ["MH_01_easy", "MH_02_easy", "MH_03_medium", "MH_04_difficult", "MH_05_difficult", "V1_01_easy",
         "V1_02_medium", "V1_03_difficult", "V2_01_easy", "V2_02_medium", "V2_03_difficult"]


def main():
    names = sys.argv[1:]
    vins = defaultdict(list)
    for r in csv.DictReader(open(ROOT / "results/E0/ate_rpe.csv")):
        if r["baseline"].startswith("vins_mono") and r["ate_se3"]:
            vins[r["sequence"]].append(float(r["ate_se3"]))
    core = defaultdict(dict)
    for r in csv.DictReader(open(ROOT / "results/E3s5/ate_rpe.csv")):
        if r["dataset"] == "euroc" and r["ate_se3"]:
            core[r["baseline"]][r["sequence"]] = float(r["ate_se3"])
    seqs = [s for s in ORDER if any(s in core[n] for n in names)]

    def fmt(x):
        return f"{x:.3f}" if x < 100 else f"diverged ({x:.0f})"

    print("| sequence | VINS median | VINS min..max | " + " | ".join(names) + " |")
    print("|---|---|---|" + "---|" * len(names))
    for s in seqs:
        m = statistics.median(vins[s])
        cells = []
        for n in names:
            x = core[n].get(s)
            if x is None:
                cells.append("-")
            elif x >= 100:
                cells.append(fmt(x))
            else:
                cells.append(f"{fmt(x)} ({100 * (x / m - 1):+.0f}%)")
        print(f"| {s} | {m:.3f} | {min(vins[s]):.3f}..{fmt(max(vins[s]))} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
