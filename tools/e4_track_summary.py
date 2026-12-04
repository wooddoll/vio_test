#!/usr/bin/env python3
"""Table of tools/e4/track_bench summaries: results/E4/track/<NAME>/<mode>/<SEQ>.txt.
epi_* (GT relative pose) are shown for EuRoC only: the UZH-FPV GT orientation is not reliable.

    tools/e4_track_summary.py results/E4/track/<NAME> [--keys k1,k2,...]
"""
import argparse
import os
import sys

KEYS = ["tracks_per_frame", "track_len_mean", "track_len_p90", "len_ge10", "lost_per_frame", "lk_fail",
        "fb_reject", "epi_med_px", "epi_gt2", "epi_gt5", "low_frames"]


def read(path):
    with open(path) as f:
        for line in f:
            if line.startswith("frames="):
                return dict(kv.split("=", 1) for kv in line.split())
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--keys", default=",".join(KEYS))
    a = ap.parse_args()
    keys = a.keys.split(",")
    modes = [m for m in ("none", "cv", "gyro") if os.path.isdir(os.path.join(a.dir, m))]
    seqs = sorted({f[:-4] for m in modes for f in os.listdir(os.path.join(a.dir, m)) if f.endswith(".txt")})
    for key in keys:
        print(f"\n{key}")
        print("| sequence | " + " | ".join(modes) + " |")
        print("|---|" + "---|" * len(modes))
        for s in seqs:
            cells = []
            for m in modes:
                p = os.path.join(a.dir, m, s + ".txt")
                r = read(p) if os.path.exists(p) else None
                if r and key.startswith("epi") and s.startswith("indoor_"):
                    cells.append("-")  # UZH-FPV GT orientation is an estimate: no GT-pose metrics
                else:
                    cells.append(r.get(key, "-") if r else "error")
            print(f"| {s} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    sys.exit(main())
