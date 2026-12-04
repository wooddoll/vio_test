#!/usr/bin/env python3
"""Initialization-quality signals on recorded runs (1a gate: judge an initialization early).

Every initialization (solver_flag 0 -> 1, the first one and each one after a reinit) of every
run results/E3s5/<NAME>/<SEQ>/ is one event. Per event: the final cost of the first N
NON_LINEAR solves, the newest speed, the time span until the next reinit (or the end), and the
outcome of that segment:

  bad   the segment was ended by a detected failure (followed by a reinit), or its segment
        ATE (segments.csv, else ate_rpe.csv for runs without reinit) is above --div
  good  otherwise

  tools/init_signals.py [--names REGEX] [--div 0.5] [--n 5] [--csv out.csv]

Prints, per candidate gate rule on the first solves, how many bad and good events it fires on.
"""
import argparse
import csv
import math
import os
import re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "E3s5")


def fnum(x, default=math.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def seg_ates():
    out = {}
    p = os.path.join(ROOT, "segments.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            segs = []
            for s in r["segments"].split():
                d, a = s.split(":")
                segs.append((float(d.rstrip("s")), fnum(a, math.inf)))
            out[(r["name"], r["sequence"])] = segs
    p = os.path.join(ROOT, "ate_rpe.csv")
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            k = (r["baseline"], r["sequence"])
            if k not in out:
                ate = fnum(r.get("ate_se3"), math.inf) if r.get("status") == "ok" else math.inf
                out[k] = [(None, ate)]
    return out


def events(run_dir):
    reinits = []
    lp = os.path.join(run_dir, "vins.log")
    if os.path.exists(lp):
        for line in open(lp, errors="replace"):
            m = re.search(r"failure detected at ([0-9.]+)", line)
            if m:
                reinits.append(float(m.group(1)))
    ev, cur, prev_flag = [], None, 0
    for r in csv.DictReader(open(os.path.join(run_dir, "vins_stats.csv"))):
        flag = int(fnum(r["solver_flag"], 0))
        t = fnum(r["stamp"])
        if flag == 1 and prev_flag == 0:
            cur = {"t0": t, "solves": []}
            ev.append(cur)
        if flag == 1 and cur is not None:
            v = math.sqrt(sum(fnum(r.get(k), 0.0) ** 2 for k in ("vx", "vy", "vz"))) if "vx" in r else math.nan
            cur["solves"].append((t, fnum(r["final_cost"], math.inf), int(fnum(r["termination"], -3)), v,
                                  int(fnum(r["n_features"], 0))))
        prev_flag = flag
    for i, e in enumerate(ev):
        t_next = ev[i + 1]["t0"] if i + 1 < len(ev) else math.inf
        e["ended_by_failure"] = any(e["t0"] <= t < t_next for t in reinits)
    return ev


IMU_CACHE = {}


def imu_stats(seq, t0, span):
    """gyro norm mean / max and accel norm std over [t0 - span, t0] (EuRoC imu0, host data dir)"""
    base = os.environ.get("VIO_DATA", os.path.expanduser("~/Workspace/vio_data"))
    p = os.path.join(base, "euroc", seq, "mav0", "imu0", "data.csv")
    if not os.path.exists(p):
        return (math.nan,) * 3
    if p not in IMU_CACHE:
        rows = []
        for line in open(p):
            if line.startswith("#"):
                continue
            v = [float(x) for x in line.split(",")]
            rows.append((v[0] * 1e-9, math.sqrt(v[1] ** 2 + v[2] ** 2 + v[3] ** 2), math.sqrt(v[4] ** 2 + v[5] ** 2 + v[6] ** 2)))
        IMU_CACHE[p] = rows
    w = [r for r in IMU_CACHE[p] if t0 - span <= r[0] <= t0]
    if not w:
        return (math.nan,) * 3
    g = [r[1] for r in w]
    a = [r[2] for r in w]
    ma = sum(a) / len(a)
    return sum(g) / len(g), max(g), math.sqrt(sum((x - ma) ** 2 for x in a) / len(a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", default=".*")
    ap.add_argument("--div", type=float, default=0.5)
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--csv")
    ap.add_argument("--prob", nargs="*", help="time probation specs T,V,K (V 0 = no speed rule)")
    ap.add_argument("--gate", nargs="*", help="probation gate specs C,M,TMIN,TMAX")
    ap.add_argument("--imu-span", type=float, default=2.0, help="IMU window before the first solve, s")
    a = ap.parse_args()
    ates = seg_ates()
    rows = []
    for name in sorted(os.listdir(ROOT)):
        if not re.search(a.names, name):
            continue
        d = os.path.join(ROOT, name)
        if not os.path.isdir(d):
            continue
        for seq in sorted(os.listdir(d)):
            rd = os.path.join(d, seq)
            if not os.path.exists(os.path.join(rd, "vins_stats.csv")) or (name, seq) not in ates:
                continue
            ev = events(rd)
            segs = ates[(name, seq)]
            # segments.csv lists the usable and unusable segments in time order, one per event
            for i, e in enumerate(ev):
                ate = segs[i][1] if i < len(segs) else math.nan
                bad = e["ended_by_failure"] or not (ate <= a.div)
                c = [s[1] if s[2] >= 0 else math.inf for s in e["solves"][: a.n]]
                v = [s[3] for s in e["solves"][: 2 * a.n]]
                gm, gx, astd = imu_stats(seq, e["t0"], a.imu_span)
                rows.append({"name": name, "seq": seq, "event": i, "bad": int(bad), "ate": ate,
                             "failure": int(e["ended_by_failure"]), "costs": c,
                             "vmax": max(v) if v else math.nan, "gm": gm, "gx": gx, "astd": astd,
                             "solves": e["solves"], "t0": e["t0"], "t_end": e["solves"][-1][0] if e["solves"] else e["t0"]})
    nb = sum(r["bad"] for r in rows)
    print(f"events {len(rows)}: bad {nb}, good {len(rows) - nb} (div {a.div} m)")
    print("rule | fires on bad | fires on good")
    for C in (2000, 5000, 10000, 20000, 50000):
        for k in (1, 2, 3):
            fb = sum(1 for r in rows if r["bad"] and len(r["costs"]) >= k and all(not (x <= C) for x in r["costs"][:k]))
            fg = sum(1 for r in rows if not r["bad"] and len(r["costs"]) >= k and all(not (x <= C) for x in r["costs"][:k]))
            print(f"first {k} solves cost > {C} | {fb}/{nb} | {fg}/{len(rows) - nb}")
    for V in (2, 3, 4):
        fb = sum(1 for r in rows if r["bad"] and r["vmax"] > V)
        fg = sum(1 for r in rows if not r["bad"] and r["vmax"] > V)
        print(f"speed > {V} m/s in first {2 * a.n} solves | {fb}/{nb} | {fg}/{len(rows) - nb}")
    if a.gate:
        print()
        print("probation gate replay: output trusted after M solves in a row with cost <= C (and solve ok),")
        print("at least TMIN s after the first solve; still on probation after TMAX s -> failure (reinit)")
        print("C M TMIN TMAX | bad: trusted share of bad time, bad events never trusted | good: delay p50/p90/max s, timeouts")
        for spec in a.gate:
            C, M, tmin, tmax = (float(x) for x in spec.split(","))
            bt = bn = 0.0
            never = 0
            delays, tos = [], 0
            for r in rows:
                sol = r["solves"]
                if not sol:
                    continue
                t0, tend = sol[0][0], sol[-1][0]
                run, t_ok = 0, None
                for t, cost, term, v, nf in sol:
                    run = run + 1 if (term >= 0 and cost <= C) else 0
                    if run >= M and t - t0 >= tmin:
                        t_ok = t
                        break
                    if t - t0 > tmax:
                        break
                if r["bad"]:
                    span = max(1e-3, tend - t0)
                    bn += span
                    if t_ok is not None:
                        bt += tend - t_ok
                    else:
                        never += 1
                else:
                    if t_ok is None:
                        if tend - t0 > tmax:
                            tos += 1
                    else:
                        delays.append(t_ok - t0)
            delays.sort()
            q = lambda p: delays[min(len(delays) - 1, int(p * len(delays)))] if delays else math.nan
            print(f"{C:.0f} {M:.0f} {tmin:g} {tmax:g} | {bt / max(bn, 1e-9):.3f}, {never}/{nb} | "
                  f"{q(0.5):.2f}/{q(0.9):.2f}/{(delays[-1] if delays else math.nan):.2f}, {tos}/{len(rows) - nb}")
    if a.prob:
        print()
        print("time probation replay: output untrusted for T s after the first solve; during it |v| > V for K")
        print("solves is a failure. bad time trusted = bad-segment time after the probation ended")
        print("T V K | bad: trusted share of bad time, bad events never trusted, caught by speed | good: trusted share, false speed failures")
        for spec in a.prob:
            T, V, K = (float(x) for x in spec.split(","))
            bt = bn = gt = gn = 0.0
            never = caught = fp = 0
            for r in rows:
                sol = r["solves"]
                if not sol:
                    continue
                t0, tend = sol[0][0], sol[-1][0]
                span = max(1e-3, tend - t0)
                run, t_fail = 0, None
                for t, cost, term, v, nf in sol:
                    if t - t0 > T:
                        break
                    run = run + 1 if (V > 0 and v > V) else 0
                    if run >= K:
                        t_fail = t
                        break
                trusted = 0.0 if t_fail is not None else max(0.0, tend - (t0 + T))
                if r["bad"]:
                    bn += span
                    bt += trusted
                    never += trusted == 0.0
                    caught += t_fail is not None
                else:
                    gn += span
                    gt += trusted
                    fp += t_fail is not None
            print(f"{T:g} {V:g} {K:.0f} | {bt / max(bn, 1e-9):.3f}, {never}/{nb}, {caught} | {gt / max(gn, 1e-9):.3f}, {fp}/{len(rows) - nb}")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["name", "seq", "event", "bad", "failure", "ate", "vmax", "gyro_mean", "gyro_max", "acc_std"]
                       + [f"cost{i+1}" for i in range(a.n)])
            for r in rows:
                w.writerow([r["name"], r["seq"], r["event"], r["bad"], r["failure"], r["ate"], r["vmax"], r["gm"], r["gx"],
                            r["astd"]] + r["costs"])


if __name__ == "__main__":
    main()
