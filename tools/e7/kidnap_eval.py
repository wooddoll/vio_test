#!/usr/bin/env python3
"""Kidnapped scenario: anchor the VIO segments after a sensor gap to the map of the segment before it.

The VINS run (adapter VINS_FT_GAP=T,D drops IMU and images for D s, VINS_CORE_GAP reinitializes
on the gap) gives trajectory segments in unrelated VIO frames: s1 before the gap failure, then
one segment per initialization after it (a bad initialization ends in another failure).
tools/e7/reloc_bench builds an ORB keyframe map on the s1 poses (--map-traj) and relocalizes
later frames in it with up_c from their own VIO attitude (--query-traj); every accepted query
gives a 4-DoF transform A = T_map_c * inv(T_seg_c) from its segment into s1.

Anchor rule, per segment: K accepted queries within W s whose transforms agree (yaw within --yaw
deg, the newest query position mapped by each within --dist m) -> anchor = the newest transform.
--trusted: only queries where the VIO output is trusted (vins_stats health 0, after probation).

Truth is local, because the map carries the drift of s1 where it was built: for a query at GT
position x, the s1 poses within --local m of x and the segment poses within +-10 s of the query
are SE3-aligned to GT on their own; A* = inv(T1_local) * Tseg_local.
  query error   |A(p) - A*(p)| at the query position p and the yaw of A vs A*; wrong if > 0.3 m / 5 deg
  stitched ATE  s1 plus every anchored segment after its anchor (mapped by the anchor), one SE3
                alignment to GT; compare with the ATE of a run without the gap (--control traj.txt)
  covered       share of the time after the gap with anchored output
  overlap       share of queries within 1 m (GT) of the s1 trajectory: could relocalize at all

  kidnap_eval.py --run RUN_DIR --seq SEQ_DIR --csv bench.csv [--control TRAJ] [--trusted]
Prints a final "SUMMARY key=value ..." line.
"""
import argparse
import bisect
import csv
import math
import re

import numpy as np


def quat_to_R(w, x, y, z):
    n = math.sqrt(w * w + x * x + y * y + z * z)
    w, x, y, z = w / n, x / n, y / n, z / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def yaw_of(R):
    return math.degrees(math.atan2(R[1, 0], R[0, 0]))


def rot_deg(R):
    return math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1) / 2))))


def read_tum(p, with_rot=False):
    t, P, Q = [], [], []
    for line in open(p):
        v = line.split()
        if len(v) != 8 or line.startswith("#"):
            continue
        t.append(float(v[0]))
        P.append([float(x) for x in v[1:4]])
        Q.append(quat_to_R(float(v[7]), float(v[4]), float(v[5]), float(v[6])))
    return (np.array(t), np.array(P), np.array(Q)) if with_rot else (np.array(t), np.array(P))


def read_gt(seq):
    t, P, Q = [], [], []
    for line in open(seq + "/gt_openvins.csv"):
        if line.startswith("#") or not line.strip():
            continue
        v = line.split(",")
        t.append(float(v[0]) * 1e-9)
        P.append([float(x) for x in v[1:4]])
        Q.append([float(x) for x in v[4:8]])
    return np.array(t), np.array(P), np.array(Q)


def gt_rot_at(tg, Qg, x):
    """GT body attitude at x (nearest sample within 0.06 s) or None"""
    j = bisect.bisect_left(tg, x)
    best = None
    for k in (j - 1, j):
        if 0 <= k < len(tg) and abs(tg[k] - x) < 0.06 and (best is None or abs(tg[k] - x) < abs(tg[best] - x)):
            best = k
    return None if best is None else quat_to_R(*Qg[best])


def rot_mean(Rs):
    """chordal L2 mean of rotations"""
    U, _, Vt = np.linalg.svd(sum(Rs))
    D = np.eye(3)
    D[2, 2] = np.sign(np.linalg.det(U @ Vt))
    return U @ D @ Vt


def interp(tg, Pg, t):
    """GT position at times t (linear), nan outside or across a gap"""
    out = np.full((len(t), 3), np.nan)
    for i, x in enumerate(t):
        j = bisect.bisect_left(tg, x)
        if j <= 0 or j >= len(tg) or tg[j] - tg[j - 1] > 0.06:
            continue
        s = (x - tg[j - 1]) / (tg[j] - tg[j - 1])
        out[i] = Pg[j - 1] + s * (Pg[j] - Pg[j - 1])
    return out


def umeyama(src, dst):
    """R, t with dst ~ R src + t (no scale)"""
    ms, md = src.mean(0), dst.mean(0)
    H = (src - ms).T @ (dst - md)
    U, _, Vt = np.linalg.svd(H)
    D = np.eye(3)
    D[2, 2] = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ D @ U.T
    return R, md - R @ ms


def align(P, G):
    m = ~np.isnan(G[:, 0])
    if m.sum() < 10:
        return None
    R, t = umeyama(P[m], G[m])
    return R, t, math.sqrt(np.mean(np.sum((P[m] @ R.T + t - G[m]) ** 2, 1)))


def well_spread(P):
    """the points span enough for a rotation: second singular value of the centred set > 0.15 m rms"""
    if len(P) < 20:
        return False
    s = np.linalg.svd(P - P.mean(0), compute_uv=False) / math.sqrt(len(P))
    return s[1] > 0.15


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--seq", required=True)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--control")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument("--w", type=float, default=3.0)
    ap.add_argument("--yaw", type=float, default=1.5)
    ap.add_argument("--dist", type=float, default=0.15)
    ap.add_argument("--local", type=float, default=1.0)
    ap.add_argument("--trusted", action="store_true")
    ap.add_argument("--min-inl", type=int, default=0, help="accepts with fewer inliers do not count for the anchor")
    ap.add_argument("--track", action="store_true",
                    help="re-anchor: every later accept that passes the same agreement rule replaces the anchor "
                         "(continuous correction); without it the first anchor holds for the whole segment")
    a = ap.parse_args()

    log = open(a.run + "/vins.log").read()
    gaps = [float(m.group(1)) for m in re.finditer(r"failure detected at ([0-9.]+)[^\n]*sensor gap", log)]
    if not gaps:
        print("no sensor-gap failure in vins.log")
        print("SUMMARY status=no_gap")
        return
    tf = gaps[0]
    fails = sorted(float(m.group(1)) for m in re.finditer(r"failure detected at ([0-9.]+)", log))
    bounds = [x for x in fails if x >= tf - 1e-6] + [math.inf]
    t, P, Q = read_tum(a.run + "/traj.txt", with_rot=True)
    tg, Pg, Qg = read_gt(a.seq)
    GR = [gt_rot_at(tg, Qg, x) for x in t]
    G = interp(tg, Pg, t)
    pre = [x for x in fails if x < tf - 1e-6]
    t0 = pre[-1] if pre else -math.inf  # s1 is the continuous segment that ends at the gap
    m1 = (t > t0 + 1e-6) & (t < tf - 1e-6)
    al1 = align(P[m1], G[m1])
    R1, t1, ate1 = al1
    segs = []
    for b0, b1 in zip(bounds[:-1], bounds[1:]):
        m = (t > b0 + 1e-6) & (t < b1 - 1e-6)
        if m.sum() >= 5:
            segs.append((b0, b1, m))
    health = []
    for r in csv.DictReader(open(a.run + "/vins_stats.csv")):
        health.append((float(r["stamp"]), int(float(r.get("health", -1) or -1))))
    hs = [h[0] for h in health]

    def health_at(x):
        j = bisect.bisect_right(hs, x) - 1
        return health[j][1] if j >= 0 else -1

    P1g, G1 = P[m1], G[m1]
    g1ok = ~np.isnan(G1[:, 0])

    idx1 = np.where(m1)[0]

    def pose_tf(i):
        """T_gt<-vio from the pose pair at trajectory index i (full pose, no spread needed)"""
        if GR[i] is None or np.isnan(G[i, 0]):
            return None
        R = GR[i] @ Q[i].T
        return R, G[i] - R @ P[i]

    def local_truth(x_t, x_gt, seg_m):
        """A* (R, p) from the segment into s1 near the query, or None: T_gt<-s1 averaged over the
        s1 poses within --local m (GT) of the query place, T_gt<-segment from the pose at the query"""
        d = np.linalg.norm(np.nan_to_num(G1, nan=1e9) - x_gt, axis=1)
        near = [idx1[k] for k in np.argsort(d)[:20] if d[k] < a.local]
        tfs = [x for x in (pose_tf(i) for i in near) if x is not None]
        if len(tfs) < 3:
            return None
        R1l = rot_mean([x[0] for x in tfs])
        t1l = np.mean([x[1] for x in tfs], axis=0)
        j = int(np.argmin(np.abs(np.where(seg_m, t, 1e18) - x_t)))
        if abs(t[j] - x_t) > 0.15:
            return None
        tk = pose_tf(j)
        if tk is None:
            return None
        return R1l.T @ tk[0], R1l.T @ (tk[1] - t1l)

    rows = list(csv.DictReader(open(a.csv)))
    nq = nacc = nwrong = nover = nlt = ngross = 0
    dev = []  # accepted queries after an anchor: disagreement with the anchor transform
    stitched_P, stitched_G = [P1g[g1ok]], [G1[g1ok]]
    covered = 0.0
    post_span = 0.0
    anchors = []
    anchored = []  # (mask of the anchored poses, anchor chain)
    jumps = []
    for si, (b0, b1, segm) in enumerate(segs):
        post_span += min(b1, t[segm][-1]) - b0
        q = []
        for r in rows:
            x_t = float(r["t"])
            if not (b0 < x_t < b1):
                continue
            nq += 1
            xg = interp(tg, Pg, np.array([x_t]))[0]
            if not np.isnan(xg[0]) and g1ok.any() and np.min(np.linalg.norm(G1[g1ok] - xg, axis=1)) < 1.0:
                nover += 1
            if r["up_acc"] != "1":
                continue
            Rs = quat_to_R(*(float(r[k]) for k in ("up_qw", "up_qx", "up_qy", "up_qz")))
            ps = np.array([float(r[k]) for k in ("up_px", "up_py", "up_pz")])
            Rv = quat_to_R(*(float(r[k]) for k in ("vio_qw", "vio_qx", "vio_qy", "vio_qz")))
            pv = np.array([float(r[k]) for k in ("vio_px", "vio_py", "vio_pz")])
            RA = Rs @ Rv.T
            pA = ps - RA @ pv
            lt = None if np.isnan(xg[0]) else local_truth(x_t, xg, segm)
            e_pos = e_yaw = math.nan
            wrong = False
            if lt is not None:
                nlt += 1
                e_pos = float(np.linalg.norm((RA @ pv + pA) - (lt[0] @ pv + lt[1])))
                e_yaw = rot_deg(RA @ lt[0].T)
                wrong = e_pos > 0.3 or e_yaw > 5.0
                ngross += e_pos > 1.0 or e_yaw > 20.0
            nacc += 1
            nwrong += wrong
            if int(r["up_inl"]) < a.min_inl:
                continue
            q.append({"t": x_t, "RA": RA, "pA": pA, "pv": pv, "e_pos": e_pos, "e_yaw": e_yaw, "wrong": wrong,
                      "h": health_at(x_t)})
        anchor = None
        chain = []  # every candidate passing the agreement rule, in time order
        for i, c in enumerate(q):
            if a.trusted and c["h"] != 0:
                continue
            win = [o for o in q[: i + 1] if c["t"] - o["t"] <= a.w and (not a.trusted or o["h"] == 0)]
            agree = [o for o in win if abs((yaw_of(o["RA"]) - yaw_of(c["RA"]) + 180) % 360 - 180) <= a.yaw
                     and np.linalg.norm((o["RA"] @ c["pv"] + o["pA"]) - (c["RA"] @ c["pv"] + c["pA"])) <= a.dist]
            if len(agree) >= a.k:
                chain.append(c)
                if not a.track:
                    break
        anchor = chain[0] if chain else None
        # re-anchor jumps: change of the corrected pose when the anchor is replaced
        for c0, c1 in zip(chain[:-1], chain[1:]):
            jumps.append((float(np.linalg.norm((c1["RA"] @ c1["pv"] + c1["pA"]) - (c0["RA"] @ c1["pv"] + c0["pA"]))),
                          abs((yaw_of(c1["RA"]) - yaw_of(c0["RA"]) + 180) % 360 - 180)))
        if anchor is not None:
            for o in q:
                if o["t"] > anchor["t"]:
                    dy = abs((yaw_of(o["RA"]) - yaw_of(anchor["RA"]) + 180) % 360 - 180)
                    dp = float(np.linalg.norm((o["RA"] @ o["pv"] + o["pA"]) - (anchor["RA"] @ o["pv"] + anchor["pA"])))
                    dev.append((dp, dy))
        seg_ate = align(P[segm], G[segm])
        line = f"segment {si + 1}: {b0 - tf:+.1f}..{(min(b1, t[segm][-1]) - tf):+.1f} s, {segm.sum()} poses, " \
               f"own ATE {seg_ate[2] if seg_ate else math.nan:.3f} m, {'ended by a failure' if b1 < math.inf else 'to the end'}"
        if anchor is None:
            print(line + "; no anchor")
            continue
        anchors.append(anchor)
        ma = segm & (t >= anchor["t"])
        anchored.append((ma, chain))
        ct = np.array([c["t"] for c in chain])
        for j in np.where(ma)[0]:
            c = chain[max(0, int(np.searchsorted(ct, t[j], side="right")) - 1)]
            stitched_P.append((c["RA"] @ P[j] + c["pA"])[None])
        stitched_G.append(G[ma])
        covered += t[ma][-1] - anchor["t"]
        print(line + f"; anchor at +{anchor['t'] - b0:.1f} s ({'trusted' if anchor['h'] == 0 else 'health %d' % anchor['h']}), "
                     f"local error {anchor['e_pos']:.3f} m / {anchor['e_yaw']:.2f} deg")
    # revisit pairs (local, no global alignment): an anchored pose j at a place s1 passed (GT within
    # 1 m) is compared with that s1 pose i as a relative pose, against the GT relative pose; the run
    # without the gap gives the same pairs (same stamps) as the reference of uninterrupted tracking
    ctl = None
    if a.control:
        tc, Pc, Qc = read_tum(a.control, with_rot=True)
        cfails = [float(m.group(1)) for m in re.finditer(r"failure detected at ([0-9.]+)", open(a.control.rsplit("/", 1)[0] + "/vins.log").read())]
        ctl = (tc, Pc, Qc, cfails)

    def ctl_at(x):
        j = int(np.argmin(np.abs(ctl[0] - x)))
        return (ctl[1][j], ctl[2][j]) if abs(ctl[0][j] - x) < 0.06 else None

    def rel_err(Ri, pi, Rj, pj, Rgi, pgi, Rgj, pgj):
        dt = float(np.linalg.norm(Ri.T @ (pj - pi) - Rgi.T @ (pgj - pgi)))
        dr = rot_deg((Ri.T @ Rj).T @ (Rgi.T @ Rgj))
        return dt, dr

    rev, revc, rev_seg = [], [], []
    for si, (ma, chain) in enumerate(anchored):
        ct = np.array([c["t"] for c in chain])
        last = -1e9
        bad = []
        for j in np.where(ma)[0]:
            if t[j] - last < 1.0 or GR[j] is None or np.isnan(G[j, 0]):
                continue
            d = np.linalg.norm(np.nan_to_num(G1, nan=1e9) - G[j], axis=1)
            k = int(np.argmin(d))
            if d[k] > 1.0:
                continue
            i = idx1[k]
            if GR[i] is None:
                continue
            last = t[j]
            anc = chain[max(0, int(np.searchsorted(ct, t[j], side="right")) - 1)]
            Rj, pj = anc["RA"] @ Q[j], anc["RA"] @ P[j] + anc["pA"]
            e = rel_err(Q[i], P[i], Rj, pj, GR[i], G[i], GR[j], G[j])
            rev.append(e)
            bad.append(e)
            if ctl is not None and not any(t[i] < f < t[j] for f in ctl[3]):
                ci, cj = ctl_at(t[i]), ctl_at(t[j])
                if ci is not None and cj is not None:
                    revc.append(rel_err(ci[1], ci[0], cj[1], cj[0], GR[i], G[i], GR[j], G[j]))
        rev_seg.append(bad)
    pct = lambda v, p: sorted(v)[min(len(v) - 1, int(p * len(v)))] if v else math.nan
    SP, SG = np.vstack(stitched_P), np.vstack(stitched_G)
    ok = ~np.isnan(SG[:, 0])
    R, tt = umeyama(SP[ok], SG[ok])
    ate_st = math.sqrt(np.mean(np.sum((SP[ok] @ R.T + tt - SG[ok]) ** 2, 1)))
    ate_ctl = math.nan
    if a.control:
        tc, Pc = read_tum(a.control)
        al = align(Pc, interp(tg, Pg, tc))
        ate_ctl = al[2] if al else math.nan
    wrong_anchor = sum(1 for x in anchors if x["wrong"])
    print(f"gap failure {tf:.3f}, s1 {m1.sum()} poses ATE {ate1:.3f} m; {len(segs)} segment(s) after the gap")
    print(f"queries {nq} (overlap {nover}), accepted {nacc}, judged {nlt}, over 0.3 m / 5 deg {nwrong}, gross (1 m / 20 deg) {ngross} (vs local truth)")
    dp90 = sorted(d[0] for d in dev)[int(0.9 * len(dev))] if dev else math.nan
    dy90 = sorted(d[1] for d in dev)[int(0.9 * len(dev))] if dev else math.nan
    print(f"later accepts vs the anchor transform: {len(dev)}, p90 {dp90:.3f} m / {dy90:.2f} deg")
    print(f"anchors {len(anchors)}, wrong anchors {wrong_anchor}; covered {covered / max(post_span, 1e-9):.2f} of the time after the gap")
    print(f"revisit pairs {len(rev)}: translation p50/p90 {pct([x[0] for x in rev], .5):.3f}/{pct([x[0] for x in rev], .9):.3f} m, "
          f"rotation p50/p90 {pct([x[1] for x in rev], .5):.2f}/{pct([x[1] for x in rev], .9):.2f} deg; run without the gap, "
          f"{len(revc)} pairs: {pct([x[0] for x in revc], .5):.3f}/{pct([x[0] for x in revc], .9):.3f} m, "
          f"{pct([x[1] for x in revc], .5):.2f}/{pct([x[1] for x in revc], .9):.2f} deg")
    print(f"stitched ATE {ate_st:.3f} m (s1 + anchored segments, one SE3 alignment); run without the gap {ate_ctl:.3f} m")
    first = anchors[0]["t"] - tf if anchors else math.nan  # from the gap failure
    jm90 = pct([x[0] for x in jumps], .9)
    jy90 = pct([x[1] for x in jumps], .9)
    jmax = max([x[0] for x in jumps], default=math.nan)
    big = sum(1 for x in jumps if x[0] > 0.5 or x[1] > 5.0)  # the output was off by that much before the jump
    if a.track:
        print(f"re-anchors {len(jumps)}: jump of the corrected pose p90 {jm90:.3f} m / {jy90:.2f} deg, max {jmax:.3f} m, over 0.5 m / 5 deg {big}")
    print(f"SUMMARY status=ok segs={len(segs)} queries={nq} overlap={nover} acc={nacc} judged={nlt} wrong={nwrong} "
          f"gross={ngross} dev_m_p90={dp90:.3f} dev_deg_p90={dy90:.2f} anchors={len(anchors)} wrong_anchors={wrong_anchor} first_anchor_s={first:.1f} reanchors={len(jumps)} jump_m_p90={jm90:.3f} jump_deg_p90={jy90:.2f} jump_max={jmax:.3f} big_jumps={big} covered={covered / max(post_span, 1e-9):.2f} "
          f"ate_s1={ate1:.3f} ate_stitched={ate_st:.3f} ate_control={ate_ctl:.3f} rev_n={len(rev)} "
          f"rev_t50={pct([x[0] for x in rev], .5):.3f} rev_t90={pct([x[0] for x in rev], .9):.3f} rev_r90={pct([x[1] for x in rev], .9):.2f} "
          f"revc_n={len(revc)} revc_t50={pct([x[0] for x in revc], .5):.3f} revc_t90={pct([x[0] for x in revc], .9):.3f} revc_r90={pct([x[1] for x in revc], .9):.2f}")


if __name__ == "__main__":
    main()
