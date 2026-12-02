#!/usr/bin/env python3
"""Summarize VINS backend statistics (vins_stats.csv from the vio-stats patch).

    vins_stats_summary.py --results results/E0/vins_mono

Reads <results>/<SEQ>/vins_stats.csv. Only optimizations with a full sliding
window in the NON_LINEAR phase are summarized (solver_flag == 1 and
frame_count == WINDOW_SIZE), i.e. the steady-state problem sizes.

Writes <results>/stats_summary.csv (per sequence and "ALL", p50/p90/max) and
<results>/stats_summary.md, and prints the "ALL" table.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

WINDOW_SIZE = 10  # VINS: 11 frames (0..10)
COLS = ["n_features", "n_obs", "n_vis_res", "n_imu", "prior_dim", "prior_blocks",
        "iterations", "t_solver_ms", "t_marg_ms", "t_whole_ms", "marg_m", "marg_n"]


def summarize(df: pd.DataFrame) -> dict:
    out = {"n_opt": len(df)}
    for c in COLS:
        v = df[c].to_numpy(dtype=float)
        if c in ("marg_m", "marg_n"):
            v = df.loc[df.marginalized == 1, c].to_numpy(dtype=float)
        if len(v) == 0:
            continue
        out[f"{c}_p50"] = float(np.percentile(v, 50))
        out[f"{c}_p90"] = float(np.percentile(v, 90))
        out[f"{c}_max"] = float(v.max())
    out["frac_marg_old"] = float((df.marg_flag == 0).mean())
    out["frac_hit_iter_cap"] = float((df.termination == 1).mean())  # NO_CONVERGENCE
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, required=True)
    args = ap.parse_args()

    rows, frames = [], []
    for f in sorted(args.results.glob("*/vins_stats.csv")):
        df = pd.read_csv(f)
        steady = df[(df.solver_flag == 1) & (df.frame_count == WINDOW_SIZE)]
        resets = int(((df.solver_flag.shift(1) == 1) & (df.solver_flag == 0)).sum())
        r = {"sequence": f.parent.name, "n_total": len(df), "resets": resets}
        r.update(summarize(steady))
        rows.append(r)
        frames.append(steady)
    if not rows:
        raise SystemExit(f"no vins_stats.csv under {args.results}")
    allr = {"sequence": "ALL", "n_total": sum(r["n_total"] for r in rows),
            "resets": sum(r["resets"] for r in rows)}
    allr.update(summarize(pd.concat(frames)))
    rows.append(allr)

    out = pd.DataFrame(rows)
    out.to_csv(args.results / "stats_summary.csv", index=False, float_format="%.4g")

    lines = ["VINS backend per optimization (steady state: NON_LINEAR, full window), all sequences", "",
             "| quantity | p50 | p90 | max |", "|---|---|---|---|"]
    for c in COLS:
        if f"{c}_p50" in allr:
            lines.append(f"| {c} | {allr[c + '_p50']:.4g} | {allr[c + '_p90']:.4g} | {allr[c + '_max']:.4g} |")
    lines += ["", f"optimizations: {allr['n_opt']}, MARGIN_OLD fraction: {allr['frac_marg_old']:.3f}, "
                  f"hit iteration/time cap (NO_CONVERGENCE): {allr['frac_hit_iter_cap']:.3f}, "
                  f"failure resets: {allr['resets']}"]
    md = "\n".join(lines) + "\n"
    (args.results / "stats_summary.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
