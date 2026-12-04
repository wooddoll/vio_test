#!/usr/bin/env python3
"""E8 M5 parity summary over the perturbation set (reports/E8.md 4, 8).

  m5_summary.py [--root results/E8/runs] [--prefix m5_] [--ref m4e]

Run dirs <root>/<prefix>o<offset>_s<seed>/<SEQ>/vins.log (tools/e8/run_pipeline --mode vio).
Per run: resets and their reasons, the time from the first frame (start offset applied) to the
first initialization, the output coverage (output span / frame span after the first init) and
the init kind. Prints per-sequence and overall counts; the reference group (deterministic clean
run) is listed alongside.
"""
import argparse
import collections
import glob
import os
import re

DATA = os.environ.get("VIO_DATA", os.path.expanduser("~/Workspace/vio_data"))


def first_frame(seq):
    p = os.path.join(DATA, "euroc", seq, "mav0", "cam0", "data.csv")
    with open(p) as f:
        for line in f:
            if line[0].isdigit():
                return int(line.split(",")[0]) * 1e-9
    return None


def parse(run):
    log = open(os.path.join(run, "vins.log")).read()
    r = {"done": "run_pipeline vio:" in log}
    m = re.search(r"perturb offset ([\d.]+)", log)
    r["offset"] = float(m.group(1)) if m else 0.0
    r["resets"] = re.findall(r"failure detected at [\d.]+ \(([^)]*)\)", log)
    r["dyn"] = len(re.findall(r"init attempt at [\d.]+:.*accepted", log))
    st = re.findall(r"static init at ([\d.]+)", log)
    inits = sorted([float(x) for x in re.findall(r"init attempt at ([\d.]+):[^\n]*accepted", log)] + [float(x) for x in st])
    r["static"] = len(st)
    r["t_init"] = inits[0] if inits else None
    r["n_init"] = len(inits)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="results/E8/runs")
    ap.add_argument("--prefix", default="m5_")
    ap.add_argument("--ref", default="m4e")
    a = ap.parse_args()
    runs = sorted(glob.glob(os.path.join(a.root, a.prefix + "*", "*", "vins.log")))
    per = collections.defaultdict(list)
    for p in runs:
        d = os.path.dirname(p)
        if "run_pipeline vio:" not in open(p).read():
            continue  # still running
        per[os.path.basename(d)].append((os.path.basename(os.path.dirname(d)), parse(d)))
    reasons = collections.Counter()
    tot = dict(runs=0, done=0, with_reset=0, resets=0, no_init=0)
    print("| sequence | runs | runs with reset | resets | init delay s (min / median / max) | static inits | ref init delay s |")
    print("|---|---|---|---|---|---|---|")
    for seq in sorted(per):
        t0 = first_frame(seq)
        rows = per[seq]
        delays = []
        nres = nwith = nst = 0
        for name, r in rows:
            tot["runs"] += 1
            tot["done"] += r["done"]
            nres += len(r["resets"])
            nwith += bool(r["resets"])
            nst += r["static"] > 0
            for why in r["resets"]:
                reasons[re.sub(r"[\d.]+", "#", why)] += 1
            if r["t_init"] is None:
                tot["no_init"] += 1
            else:
                delays.append(r["t_init"] - (t0 + r["offset"]))
        tot["resets"] += nres
        tot["with_reset"] += nwith
        delays.sort()
        ref = os.path.join(a.root, a.ref, seq)
        rd = "-"
        if os.path.exists(os.path.join(ref, "vins.log")):
            rr = parse(ref)
            rd = "%.1f" % (rr["t_init"] - t0) if rr["t_init"] else "none"
        ds = "%.1f / %.1f / %.1f" % (delays[0], delays[len(delays) // 2], delays[-1]) if delays else "-"
        print("| %s | %d | %d | %d | %s | %d | %s |" % (seq, len(rows), nwith, nres, ds, nst, rd))
    print()
    print("runs %(runs)d (finished %(done)d), runs with a reset %(with_reset)d, resets %(resets)d, never initialized %(no_init)d" % tot)
    for why, n in reasons.most_common():
        print("  reset reason: %s x%d" % (why, n))


if __name__ == "__main__":
    main()
