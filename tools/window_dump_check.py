#!/usr/bin/env python3
"""Read and sanity-check E1 window dumps written by the VINS vio-stats patch.

    window_dump_check.py <results/E0/vins_mono> [--out summary.csv]

Walks <root>/<SEQ>/windows/<case>/ and, for each case, evaluates the vision-only
reprojection residual (normalized image plane, no loss) of
  - the initial state (kf_poses.bin + points.bin)  -> sse_before
  - the VINS state right after the solve (vins_after.bin) -> sse_after
and counts points with inverse depth <= 0 or behind a target camera.

Dump format: see dev_plan.md E1 and window_dump.h in the patch.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

OBS_DTYPE = np.dtype([("point_idx", "<u2"), ("kf_idx", "u1"), ("pad", "u1"),
                      ("x", "<f4"), ("y", "<f4")])


def load_case(d: Path):
    num_kf, num_pts, num_obs, stamp = open(d / "meta.txt").read().split()
    num_kf, num_pts, num_obs = int(num_kf), int(num_pts), int(num_obs)
    poses = np.fromfile(d / "kf_poses.bin", "<f4").reshape(num_kf, 12)
    pts = np.fromfile(d / "points.bin", "<f4").reshape(num_pts, 4)
    obs = np.fromfile(d / "obs.bin", OBS_DTYPE)
    after = np.fromfile(d / "vins_after.bin", "<f4")
    assert len(obs) == num_obs, f"{d}: obs count"
    assert after.size == num_kf * 12 + num_pts, f"{d}: vins_after size"
    return dict(stamp=float(stamp), poses=poses, pts=pts, obs=obs,
                poses_after=after[:num_kf * 12].reshape(num_kf, 12),
                invdep_after=after[num_kf * 12:])


def residuals(poses, pts, invdep, obs):
    """Return (r [n,2], z_target [n]) in float64."""
    R = poses[:, :9].reshape(-1, 3, 3).astype(np.float64)
    t = poses[:, 9:].astype(np.float64)
    pi = obs["point_idx"].astype(int)
    host = pts[pi, 0].astype(int)
    tgt = obs["kf_idx"].astype(int)
    xh = np.stack([pts[pi, 2], pts[pi, 3], np.ones(len(pi))], 1).astype(np.float64)
    Xc_h = xh / invdep[pi, None].astype(np.float64)
    Xw = np.einsum("nji,nj->ni", R[host], Xc_h - t[host])        # R_cw^T (X - t)
    Xc_t = np.einsum("nij,nj->ni", R[tgt], Xw) + t[tgt]
    z = Xc_t[:, 2]
    r = Xc_t[:, :2] / z[:, None] - np.stack([obs["x"], obs["y"]], 1)
    return r, z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()

    rows = []
    for d in sorted(args.root.glob("*/windows/*/meta.txt")):
        d = d.parent
        c = load_case(d)
        if c["obs"].size == 0:
            continue
        rb, zb = residuals(c["poses"], c["pts"], c["pts"][:, 1], c["obs"])
        ra, za = residuals(c["poses_after"], c["pts"], c["invdep_after"], c["obs"])
        rows.append(dict(
            seq=d.parent.parent.name, case=d.name, stamp=c["stamp"],
            num_kf=len(c["poses"]), num_points=len(c["pts"]), num_obs=len(c["obs"]),
            max_obs_per_point=int(np.bincount(c["obs"]["point_idx"]).max()),
            sse_before=float((rb ** 2).sum()), sse_after=float((ra ** 2).sum()),
            rms_px_before=float(np.sqrt((rb ** 2).sum(1).mean()) * 460),
            rms_px_after=float(np.sqrt((ra ** 2).sum(1).mean()) * 460),
            neg_invdep_before=int((c["pts"][:, 1] <= 0).sum()),
            neg_invdep_after=int((c["invdep_after"] <= 0).sum()),
            behind_before=int((zb <= 0).sum()), behind_after=int((za <= 0).sum()),
        ))
    if not rows:
        print("no window dumps found under", args.root, file=sys.stderr)
        return 1

    def q(key, p):
        return float(np.percentile([r[key] for r in rows], p))

    print(f"cases: {len(rows)} in {len({r['seq'] for r in rows})} sequences")
    print("| quantity | p50 | p90 | max |\n|---|---|---|---|")
    for k in ["num_points", "num_obs", "max_obs_per_point", "rms_px_before", "rms_px_after",
              "neg_invdep_before", "behind_before", "behind_after"]:
        print(f"| {k} | {q(k, 50):.3g} | {q(k, 90):.3g} | {q(k, 100):.3g} |")
    print("(rms_px uses f = 460 px only for scale; residuals are on the normalized plane)")
    if args.out:
        with open(args.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
