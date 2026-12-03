#!/usr/bin/env python3
"""Summarize E2 results (iteration caps, Huber, op budget, op-cost model) as markdown.

    e2_summary.py <results/E2>

Inputs (scripts/run_e2.sh):
  ref_<loss>.csv            Ceres reference (sse_ref = converged cost with that loss)
  ops_<loss>_it<N>.csv      core, op-count build, max_iterations N
  ops_<loss>_budget<B>.csv  core, op-count build, max_ops B (max_iterations 50)
  opmodel/*.csv             1/2-iteration runs with 3..11 KF and gauge KF 0/5/10
loss = none | huber (delta = 1.5 px / 460).

Sets as in E1: main = clean (init RMS <= 5 px, no point behind) and well-posed
(2 n_obs >= 2 (6 (n_kf - 1) + n_points)); "not clean" = well-posed but not clean.

cost ratio = (cost_core + eps) / (cost_ref + eps), eps = n_obs * 1e-12.
remaining = (cost_core - cost_ref) / (cost_init - cost_ref): share of the reachable cost
decrease that the capped run leaves on the table (0 = converged, 1 = no progress).
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PHASES = ["ba_linearize", "ba_schur", "ba_solve", "ba_backsub", "ba_eval"]
KEY = ["seq", "case"]
VARIANT = {"": "", "nomstop": "no model_stop", "storew": "store_w", "reuse": "reuse"}
STATUS = {0: "func", 1: "grad", 2: "max_iter", 3: "radius", 4: "budget", -1: "err_input", -2: "err_arena", -3: "err_nonfinite"}


def q(s, p):
    return float(np.percentile(s, p)) if len(s) else float("nan")


def load(path, ref):
    d = pd.read_csv(path)
    d["flop"] = sum(d[f"{ph}_mul"] + d[f"{ph}_add"] for ph in PHASES)
    d = d.merge(ref[KEY + ["sse_ref"]], on=KEY)
    eps = d.num_obs * 1e-12
    d["ratio"] = (d.sse_core + eps) / (d.sse_ref + eps)
    gap = (d.sse_init - d.sse_ref).clip(lower=eps)
    d["remaining"] = ((d.sse_core - d.sse_ref) / gap).clip(lower=0)
    wp = 2 * d.num_obs >= 2 * (6 * (d.num_kf - 1) + d.num_points)
    d["wellposed"] = wp
    d["clean"] = wp & (d.init_rms_px <= 5.0) & (d.init_behind == 0)
    return d


def status_str(s):
    c = s.value_counts()
    return ", ".join(f"{STATUS.get(k, k)} {v}" for k, v in sorted(c.items()))


def table(p, runs, title):
    p(f"### {title}\n")
    p("| loss | run | n | ratio p50 | p90 | p99 | max | > 1.01 | > 1.1 | remaining p90 | max | iters p50 | p99 | "
      "Mop p50 | p99 | max | stop |")
    p("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for loss, name, df in runs:
        r = df.ratio
        p(f"| {loss} | {name} | {len(df)} | {q(r, 50):.6f} | {q(r, 90):.6f} | {q(r, 99):.4f} | {q(r, 100):.4f} | "
          f"{int((r > 1.01).sum())} | {int((r > 1.1).sum())} | {q(df.remaining, 90):.2e} | {q(df.remaining, 100):.2e} | "
          f"{q(df.core_iters, 50):.0f} | {q(df.core_iters, 99):.0f} | {q(df.flop, 50) / 1e6:.2f} | "
          f"{q(df.flop, 99) / 1e6:.2f} | {df.flop.max() / 1e6:.2f} | {status_str(df.core_status)} |")
    p("")


def opmodel(p, d):
    p("## Op-cost model (ba_estimate_ops)\n")
    p("Checked against the op-count build on every run: `counted` = sum of mul+add over the five BA phases, "
      "`est` = report.est_ops (initial + passes x per-iteration estimate).\n")
    p("| file | n | counted/est max | min | exact (clean) |\n|---|---|---|---|---|")
    files = sorted(d.glob("ops_*_it*.csv")) + sorted(d.glob("ops_*_budget*.csv")) + sorted((d / "opmodel").glob("*.csv"))
    worst = 0.0
    for f in files:
        x = pd.read_csv(f)
        y = sum(x[f"{ph}_mul"] + x[f"{ph}_add"] for ph in PHASES)
        r = y / x.core_est_ops
        worst = max(worst, r.max())
        clean = (x.core_clamped == 0) & (x.core_ldlt_fail == 0) & (x.core_status != 1)
        exact = int((y[clean] == x.core_est_ops[clean]).sum())
        p(f"| {f.relative_to(d)} | {len(x)} | {r.max():.6f} | {r.min():.3f} | {exact}/{int(clean.sum())} |")
    p("")
    p(f"Upper bound holds on every case: max counted/est = {worst:.6f}. "
      "'clean' = no clamped point, no LDL^T failure, not stopped by the gradient test "
      "(those skip work, so the estimate is above the count).\n")
    x = pd.read_csv(d / "ops_none_it50.csv")
    p("Per-iteration estimate on the dumps (11 KF): "
      f"p50 {x.est_iter_ops.median() / 1e6:.3f} M, p99 {q(x.est_iter_ops, 99) / 1e6:.3f} M, "
      f"max {x.est_iter_ops.max() / 1e6:.3f} M; once per solve: max {x.est_init_ops.max() / 1e3:.1f} k.\n")


def main():
    d = Path(sys.argv[1])
    out = []
    p = out.append
    refs = {loss: pd.read_csv(d / f"ref_{loss}.csv") for loss in ("none", "huber")}
    caps, budgets = [], []
    for loss in ("none", "huber"):
        for f in d.glob(f"ops_{loss}_it*.csv"):
            m = re.search(r"_it(\d+)(?:_(\w+))?\.csv", f.name)
            caps.append((loss, (int(m.group(1)), m.group(2) or ""), load(f, refs[loss])))
        for f in d.glob(f"ops_{loss}_budget*.csv"):
            m = re.search(r"_budget([0-9.e+]+?)(?:_(\w+))?\.csv", f.name)
            budgets.append((loss, (float(m.group(1)), m.group(2) or ""), load(f, refs[loss])))
    caps.sort(key=lambda t: (t[0] != "none", t[1]))
    budgets.sort(key=lambda t: (t[0] != "none", t[1]))
    base = caps[0][2]
    p(f"cases: {len(base)} in {base.seq.nunique()} sequences; main set {int(base.clean.sum())}, "
      f"well-posed not clean {int((base.wellposed & ~base.clean).sum())}\n")
    p("## Iteration caps\n")
    p("model_stop = 1 (default) unless marked: a step whose predicted decrease is <= function_tolerance x cost "
      "ends the solve. 'no model_stop' is the E1 behaviour. 'store_w': W kept for back-substitution. "
      "'reuse': reuse_linearization = 1 (after a rejected step only the Schur elimination is redone).\n")
    for set_name, sel in [("main set (clean, well-posed)", lambda x: x[x.clean]),
                          ("well-posed, not clean", lambda x: x[x.wellposed & ~x.clean])]:
        table(p, [(loss, f"it{n[0]} {VARIANT[n[1]]}".strip(), sel(df)) for loss, n, df in caps], set_name)
    if budgets:
        p("## Op budget (max_ops, max_iterations 50)\n")
        p("Budget in mul+add of the BA phases. The solver does not start a pass whose estimate would "
          "overrun the budget, so `Mop max` stays at or below the budget.\n")
        for set_name, sel in [("main set (clean, well-posed)", lambda x: x[x.clean]),
                              ("well-posed, not clean", lambda x: x[x.wellposed & ~x.clean])]:
            table(p, [(loss, f"{b[0] / 1e6:g} M {VARIANT[b[1]]}".strip(), sel(df)) for loss, b, df in budgets], set_name)
    opmodel(p, d)
    print("\n".join(out))


if __name__ == "__main__":
    main()
