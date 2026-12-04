#!/usr/bin/env python3
"""Pool the forward-backward distance histograms of track_bench (fb_bin lines) over sequences.

    e4_fb_hist.py results/E4/track/fbhist/bl3 [more dirs ...]

Per directory: share of FB candidates per FB-distance bin (EuRoC and UZH-FPV separately, by
candidate count), and for EuRoC the GT epipolar outlier rates per bin (pooled by epi_n), plus
the cumulative view "keep everything up to threshold T": kept share and its epi > 2 px / > 5 px
rate, i.e. what a FB threshold T would let through. UZH-FPV has no epipolar columns (its GT
orientation is an estimate).
"""
import sys
from pathlib import Path


def read(path):
    bins = []
    for line in path.read_text().splitlines():
        if line.startswith("fb_bin ") and not line.startswith("fb_bin upper"):
            _, up, share, n, e1, e2, e5 = line.split()
            bins.append((up, float(share), int(n), float(e1), float(e2), float(e5)))
    tot = None
    for line in path.read_text().splitlines():
        if line.startswith("frames="):
            kv = dict(x.split("=") for x in line.split())
            tot = float(kv["tracks_per_frame"]) * float(kv["frames"])
    return bins, tot


def main():
    for d in map(Path, sys.argv[1:]):
        acc = {}
        for f in sorted(d.glob("*.txt")):
            bins, tot = read(f)
            if not bins:
                continue
            ds = "uzh" if f.stem.startswith("indoor") or f.stem.startswith("outdoor") else "euroc"
            a = acc.setdefault(ds, {})
            for up, share, n, e1, e2, e5 in bins:
                s = a.setdefault(up, [0.0, 0, 0.0, 0.0, 0.0])
                s[0] += share * (tot or 1.0)
                s[1] += n
                s[2] += e1 * n
                s[3] += e2 * n
                s[4] += e5 * n
        print(f"## {d}")
        for ds, a in acc.items():
            tot = sum(v[0] for v in a.values())
            print(f"### {ds}")
            print("| FB bin upper (px) | share | cum. share | epi>1 | epi>2 | epi>5 | kept up to here: epi>2 / epi>5 |")
            print("|---|---|---|---|---|---|---|")
            cum = cn = c2 = c5 = 0.0
            for up, v in a.items():
                cum += v[0]
                n = v[1]
                cn += n
                c2 += v[3]
                c5 += v[4]
                if ds == "euroc" and n:
                    row = f"{v[2]/n:.3f} | {v[3]/n:.3f} | {v[4]/n:.3f} | {c2/cn:.3f} / {c5/cn:.3f}"
                else:
                    row = "- | - | - | -"
                print(f"| {up} | {v[0]/tot:.4f} | {cum/tot:.4f} | {row} |")
        print()


if __name__ == "__main__":
    main()
