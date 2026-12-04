#!/usr/bin/env python3
"""Local accuracy of recorded EuRoC runs: multi-distance RPE and 4-DoF ATE, reinitialization-aware.

ATE with one alignment is dominated by drift (yaw and position are unobservable for VIO; one
early yaw error inflates the whole run), so variants are compared on relative errors:

  rpe<D>_t   translation error of the relative pose over D m of GT path, % of D (median, p90)
  rpe<D>_r   rotation error of that relative pose, deg (median, p90)
  ate4       ATE RMSE after a 4-DoF (yaw + translation) alignment per segment, pooled (reference)
  ate6       the same after an SE3 alignment (the metric of the earlier reports)
  rev_t/r    revisit error: pose j and the earlier pose i of the same segment at the same place
             (GT within 1 m, viewing direction within 30 deg, at least 10 s and 5 m of GT path apart), one j per
             second; error of their relative pose vs GT, m and deg (median, p90). What map reuse
             (relocalization, covisibility BA, loop closure) is meant to improve

Runs with reinitialization (adapter log "failure detected at <t>") are cut there; pairs never
cross a cut and each segment is aligned on its own. Segments shorter than 5 s are skipped.
GT: gt_openvins.csv only. EuRoC MH: the GT attitude is not measured (Leica position only), so
rotation errors there carry GT error; translation over short D is little affected.

  eval_rpe.py --root results/E3s5 [--names REGEX] [--dist 1,5,10] [--csv out.csv]
Prints one row per run/sequence.
"""
import argparse
import bisect
import csv
import math
import os
import re

import numpy as np

DATA = os.environ.get("VIO_DATA", os.path.expanduser("~/Workspace/vio_data"))


def quat_to_R(w, x, y, z):
    n = math.sqrt(w * w + x * x + y * y + z * z)
    w, x, y, z = w / n, x / n, y / n, z / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def rot_deg(R):
    return math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2))))


GT_CACHE = {}


def read_gt(seq):
    if seq in GT_CACHE:
        return GT_CACHE[seq]
    p = os.path.join(DATA, "euroc", seq, "gt_openvins.csv")
    if not os.path.exists(p):
        GT_CACHE[seq] = None
        return None
    t, P, Q = [], [], []
    for line in open(p):
        if line.startswith("#") or not line.strip():
            continue
        v = line.split(",")
        t.append(float(v[0]) * 1e-9)
        P.append([float(x) for x in v[1:4]])
        Q.append(quat_to_R(*(float(x) for x in v[4:8])))
    GT_CACHE[seq] = (np.array(t), np.array(P), np.array(Q))
    return GT_CACHE[seq]


def read_tum(p):
    t, P, Q = [], [], []
    for line in open(p):
        v = line.split()
        if len(v) != 8 or line.startswith("#"):
            continue
        t.append(float(v[0]))
        P.append([float(x) for x in v[1:4]])
        Q.append(quat_to_R(float(v[7]), float(v[4]), float(v[5]), float(v[6])))
    return np.array(t), np.array(P), np.array(Q)


def associate(t, gt):
    """GT pose (interpolated position, nearest attitude) at each t; mask of valid ones"""
    tg, Pg, Qg = gt
    P = np.full((len(t), 3), np.nan)
    R = np.zeros((len(t), 3, 3))
    ok = np.zeros(len(t), bool)
    for i, x in enumerate(t):
        j = bisect.bisect_left(tg, x)
        if j <= 0 or j >= len(tg) or tg[j] - tg[j - 1] > 0.06:
            continue
        s = (x - tg[j - 1]) / (tg[j] - tg[j - 1])
        P[i] = Pg[j - 1] + s * (Pg[j] - Pg[j - 1])
        R[i] = Qg[j - 1] if s < 0.5 else Qg[j]
        ok[i] = True
    return P, R, ok


def align(src, dst, yaw_only):
    ms, md = src.mean(0), dst.mean(0)
    A, B = src - ms, dst - md
    if yaw_only:
        num = np.sum(A[:, 0] * B[:, 1] - A[:, 1] * B[:, 0])
        den = np.sum(A[:, 0] * B[:, 0] + A[:, 1] * B[:, 1])
        th = math.atan2(num, den)
        c, s = math.cos(th), math.sin(th)
        Rm = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    else:
        U, _, Vt = np.linalg.svd(A.T @ B)
        D = np.eye(3)
        D[2, 2] = np.sign(np.linalg.det(Vt.T @ U.T))
        Rm = Vt.T @ D @ U.T
    return Rm, md - Rm @ ms


def evaluate(run_dir, seq, dists):
    gt = read_gt(seq)
    tp = os.path.join(run_dir, "traj.txt")
    if gt is None or not os.path.exists(tp):
        return None
    t, P, Q = read_tum(tp)
    if len(t) < 20:
        return None
    Pg, Rg, ok = associate(t, gt)
    cuts = []
    lp = os.path.join(run_dir, "vins.log")
    if os.path.exists(lp):
        cuts = sorted(float(m.group(1)) for m in re.finditer(r"failure detected at ([0-9.]+)", open(lp, errors="replace").read()))
    edges = [-math.inf] + cuts + [math.inf]
    rpe = {d: ([], []) for d in dists}
    rev = ([], [])
    sq4 = sq6 = 0.0
    n_al = 0
    span = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        idx = np.where((t > a) & (t <= b) & ok)[0]
        if len(idx) < 10 or t[idx[-1]] - t[idx[0]] < 5.0:
            continue
        span += t[idx[-1]] - t[idx[0]]
        for yaw_only in (True, False):
            Rm, tm = align(P[idx], Pg[idx], yaw_only)
            e2 = np.sum((P[idx] @ Rm.T + tm - Pg[idx]) ** 2, 1).sum()
            if yaw_only:
                sq4 += e2
            else:
                sq6 += e2
        n_al += len(idx)
        # revisit pairs
        seg = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(Pg[idx], axis=0), axis=1))])
        last = -1e9
        for jj in range(len(idx)):
            j = idx[jj]
            if t[j] - last < 1.0:
                continue
            em = (t[idx[:jj]] < t[j] - 10.0) & (seg[:jj] < seg[jj] - 5.0)
            early = idx[:jj][em]
            if len(early) == 0:
                continue
            d = np.linalg.norm(Pg[early] - Pg[j], axis=1)
            fwd = np.einsum("nij,i->nj", Rg[early], Rg[j][:, 2])[:, 2]  # cos of the optical-axis angle
            cand = np.where((d < 1.0) & (fwd > math.cos(math.radians(30))))[0]
            if len(cand) == 0:
                continue
            i = early[cand[np.argmin(d[cand])]]
            last = t[j]
            Rgr = Rg[i].T @ Rg[j]
            pgr = Rg[i].T @ (Pg[j] - Pg[i])
            pe = Q[i].T @ (P[j] - P[i])
            rev[0].append(float(np.linalg.norm(pe - pgr)))
            rev[1].append(rot_deg(Rgr.T @ (Q[i].T @ Q[j])))
        # GT path length along the segment
        seg = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(Pg[idx], axis=0), axis=1))])
        for d in dists:
            j = 0
            for k in range(len(idx)):
                if j <= k:
                    j = k + 1
                while j < len(idx) and seg[j] - seg[k] < d:
                    j += 1
                if j >= len(idx):
                    break
                i0, i1 = idx[k], idx[j]
                if t[i1] - t[i0] > 0.5 * len(idx):  # never
                    continue
                Re = Q[i0].T @ Q[i1]
                pe = Q[i0].T @ (P[i1] - P[i0])
                Rgr = Rg[i0].T @ Rg[i1]
                pgr = Rg[i0].T @ (Pg[i1] - Pg[i0])
                # error of the relative pose: E = inv(T_gt_rel) * T_est_rel
                pt = Rgr.T @ (pe - pgr)
                rpe[d][0].append(100.0 * float(np.linalg.norm(pt)) / (seg[j] - seg[k]))
                rpe[d][1].append(rot_deg(Rgr.T @ Re))
    if n_al == 0:
        return None
    pct = lambda v, p: float(np.percentile(v, p)) if v else math.nan
    out = {"n_reinit": len(cuts), "span_s": round(span, 1), "ate4": math.sqrt(sq4 / n_al), "ate6": math.sqrt(sq6 / n_al)}
    out.update(rev_t50=pct(rev[0], 50), rev_t90=pct(rev[0], 90), rev_r50=pct(rev[1], 50), rev_r90=pct(rev[1], 90), rev_n=len(rev[0]))
    for d in dists:
        out[f"rpe{d:g}_t50"] = pct(rpe[d][0], 50)
        out[f"rpe{d:g}_t90"] = pct(rpe[d][0], 90)
        out[f"rpe{d:g}_r50"] = pct(rpe[d][1], 50)
        out[f"rpe{d:g}_r90"] = pct(rpe[d][1], 90)
        out[f"rpe{d:g}_n"] = len(rpe[d][0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="results/E3s5")
    ap.add_argument("--names", default=".*")
    ap.add_argument("--dist", default="1,5,10")
    ap.add_argument("--csv")
    a = ap.parse_args()
    dists = [float(x) for x in a.dist.split(",")]
    rows = []
    for name in sorted(os.listdir(a.root)):
        d = os.path.join(a.root, name)
        if not os.path.isdir(d) or not re.fullmatch(a.names, name):
            continue
        for seq in sorted(os.listdir(d)):
            r = evaluate(os.path.join(d, seq), seq, dists)
            if r:
                r.update(name=name, sequence=seq)
                rows.append(r)
    keys = ["name", "sequence", "n_reinit", "span_s", "ate6", "ate4"] + [f"rpe{d:g}_{k}" for d in dists for k in ("t50", "t90", "r50", "r90", "n")] \
        + ["rev_t50", "rev_t90", "rev_r50", "rev_r90", "rev_n"]
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in rows:
                w.writerow({k: (round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in keys})
    hdr = "run | seq | reinit | ate6 | ate4 | " + " | ".join(f"rpe{d:g} t50/t90 % r50 deg" for d in dists) + " | revisit t50/t90 r50"
    print(hdr)
    for r in rows:
        print(f"{r['name']} | {r['sequence']} | {r['n_reinit']} | {r['ate6']:.3f} | {r['ate4']:.3f} | "
              + " | ".join(f"{r[f'rpe{d:g}_t50']:.2f}/{r[f'rpe{d:g}_t90']:.2f} {r[f'rpe{d:g}_r50']:.2f}" for d in dists)
              + f" | rev {r['rev_t50']:.3f}/{r['rev_t90']:.3f} m {r['rev_r50']:.2f} deg n{r['rev_n']}")


if __name__ == "__main__":
    main()
