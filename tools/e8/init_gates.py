#!/usr/bin/env python3
"""E8 M3: acceptance gates of the linear VI initialization from run_pipeline --mode init.

  tools/e8/init_gates.py results/E8/m3_init [--rms 1.5] [--cond 50] [--points 30]

Per sequence: attempts, accepted under the gates, and the errors of the accepted ones against
GT (scale = estimated / GT displacement over the window, only windows with >= 0.2 m GT
displacement; gravity direction; gyro bias). A bad accept: scale off by > 30 % or gravity
> 3 deg; these are what the gates must keep at zero (stability first)."""
import argparse, csv, glob, math, os

ap = argparse.ArgumentParser()
ap.add_argument("root")
ap.add_argument("--rms", type=float, default=1.5)
ap.add_argument("--cond", type=float, default=50)
ap.add_argument("--points", type=int, default=30)
ap.add_argument("--min-disp", type=float, default=0.2)
ap.add_argument("--path", type=float, default=0.2)
a = ap.parse_args()

def pct(v, q):
    if not v: return float("nan")
    v = sorted(v); return v[min(len(v) - 1, int(q * (len(v) - 1) + 0.5))]

print(f"gates: rms <= {a.rms} px, cond <= {a.cond}, points >= {a.points}, path >= {a.path} m")
print(f"{'seq':16s} {'try':>4s} {'ok':>4s} {'acc':>4s} {'first_s':>7s} {'sc_p50':>6s} {'sc_p90err':>9s} {'g_p50':>5s} {'g_max':>5s} {'bg_p50':>6s} {'bad':>3s} {'ms':>5s}")
tot = [0, 0, 0, 0]
for f in sorted(glob.glob(os.path.join(a.root, "*", "init.csv"))):
    seq = f.split("/")[-2]
    rows = list(csv.DictReader(open(f)))
    if not rows: continue
    t00 = float(rows[0]["t0"])
    ok = [r for r in rows if r["status"] == "0"]
    acc = [r for r in ok if float(r["rms_px"]) <= a.rms and float(r["cond"]) <= a.cond and int(r["n_points"]) >= a.points
       and float(r.get("path") or 1e9) >= a.path]
    sc = [float(r["scale"]) for r in acc if float(r["disp_gt"]) >= a.min_disp]
    scerr = [abs(x - 1) for x in sc]
    ge = [float(r["g_err_deg"]) for r in acc]
    be = [float(r["bg_err"]) for r in acc]
    bad = [r for r in acc if (float(r["disp_gt"]) >= a.min_disp and abs(float(r["scale"]) - 1) > 0.3) or float(r["g_err_deg"]) > 3]
    first = (float(acc[0]["t1"]) - t00) if acc else float("nan")
    ms = pct([float(r["ms"]) for r in rows], 0.5)
    print(f"{seq:16s} {len(rows):4d} {len(ok):4d} {len(acc):4d} {first:7.1f} {pct(sc,.5):6.3f} {pct(scerr,.9):9.3f} {pct(ge,.5):5.2f} {max(ge) if ge else float('nan'):5.2f} {pct(be,.5):6.4f} {len(bad):3d} {ms:5.1f}")
    tot[0] += len(rows); tot[1] += len(acc); tot[2] += len(bad)
print(f"total attempts {tot[0]}, accepted {tot[1]}, bad accepts {tot[2]}")
