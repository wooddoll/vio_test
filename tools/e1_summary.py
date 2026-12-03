#!/usr/bin/env python3
"""Summarize E1 results (core BA vs Ceres reference, op counts, arena) as markdown.

    e1_summary.py <results/E1>

Reads e1_core.csv, e1_ops.csv, e1_ops_storew.csv. A case is "clean" when the dumped
initial state has reprojection RMS <= 5 px (f = 460 px scale) and no point behind a
camera (same rule as tools/window_dump_check.py), and "well-posed" when it has at least
twice as many residuals as unknowns (2 n_obs >= 2 (6 (n_kf - 1) + n_points)); VINS
windows from diverged stretches can have 1-3 points, where vision-only BA has an exact
fit and the SSE ratio means nothing. The main set is clean and well-posed.

SSE ratio = (sse_core + eps) / (sse_ref + eps), eps = n_obs * 1e-12 (a residual floor of
1e-6 on the normalized plane, ~0.0005 px), so two near-exact fits compare as 1.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PHASES = ["ba_linearize", "ba_schur", "ba_solve", "ba_backsub", "ba_eval"]
OPS = ["mul", "add", "div", "sqrt", "other"]


def q(s, p):
    return float(np.percentile(s, p)) if len(s) else float("nan")


def row(name, s, fmt="{:.4g}"):
    return f"| {name} | " + " | ".join(fmt.format(q(s, p)) for p in (50, 90, 100)) + " |"


def main():
    d = Path(sys.argv[1])
    core = pd.read_csv(d / "e1_core.csv")
    ops = pd.read_csv(d / "e1_ops.csv")
    opsw = pd.read_csv(d / "e1_ops_storew.csv")
    wellposed = 2 * core.num_obs >= 2 * (6 * (core.num_kf - 1) + core.num_points)
    core["clean"] = (core.init_rms_px <= 5.0) & (core.init_behind == 0) & wellposed
    core["wellposed"] = wellposed
    eps = core.num_obs * 1e-12
    core["ratio"] = (core.sse_core + eps) / (core.sse_ref + eps)
    key = ["seq", "case"]
    ops = ops.merge(core[key + ["clean"]], on=key)
    opsw = opsw.merge(core[key + ["clean"]], on=key)
    for df in (ops, opsw):
        for ph in PHASES:
            df[f"{ph}_flop"] = df[f"{ph}_mul"] + df[f"{ph}_add"]
        df["total_mul"] = sum(df[f"{ph}_mul"] for ph in PHASES)
        df["total_add"] = sum(df[f"{ph}_add"] for ph in PHASES)
        df["total_div"] = sum(df[f"{ph}_div"] for ph in PHASES)
        df["total_sqrt"] = sum(df[f"{ph}_sqrt"] for ph in PHASES)
        df["total_other"] = sum(df[f"{ph}_other"] for ph in PHASES)
        df["total_flop"] = df.total_mul + df.total_add
        df["flop_per_lin"] = df.total_flop / df.core_lin.clip(lower=1)

    out = []
    p = out.append
    clean = core[core.clean]
    p(f"cases: {len(core)} in {core.seq.nunique()} sequences; well-posed {int(core.wellposed.sum())}, "
      f"main set (clean + well-posed) {len(clean)}\n")

    p("## SSE ratio core / reference (both evaluated in double)\n")
    p("| set | n | p50 | p90 | max | > 1.001 | > 1.01 |\n|---|---|---|---|---|---|---|")
    for name, df in [("main (clean, well-posed)", clean), ("well-posed, not clean", core[core.wellposed & ~core.clean]),
                     ("not well-posed", core[~core.wellposed]), ("all", core)]:
        r = df.ratio
        p(f"| {name} | {len(df)} | {q(r, 50):.6f} | {q(r, 90):.6f} | {q(r, 100):.6f} | "
          f"{int((r > 1.001).sum())} | {int((r > 1.01).sum())} |")
    p("")
    bad = core[(core.ratio > 1.01) & core.wellposed].sort_values("ratio", ascending=False)
    if len(bad):
        p("well-posed cases with ratio > 1.01:\n")
        p("| seq | case | clean | init RMS px | init behind | ratio | core status | core iters | clamped | ref iters |\n|---|---|---|---|---|---|---|---|---|---|")
        for _, b in bad.head(20).iterrows():
            p(f"| {b.seq} | {b.case:05d} | {b.clean} | {b.init_rms_px:.1f} | {b.init_behind} | {b.ratio:.4f} | {b.core_status} | "
              f"{b.core_iters} | {b.core_clamped} | {b.ref_iters} |")
        p("")

    p("## Validity of the core solution\n")
    p(f"- points with inverse depth <= 0: {int(core.core_nonpos_rho.sum())} (all cases)")
    p(f"- observations behind a camera after the solve: {int(clean.core_behind.sum())} (main set), "
      f"{int(core.core_behind.sum())} (all; initial {int(core.init_behind.sum())}); "
      f"reference: {int(clean.ref_behind.sum())} (main), {int(core.ref_behind.sum())} (all)")
    st = core.core_status.value_counts().to_dict()
    p(f"- core status counts: {st} (0 function tol, 1 gradient, 2 max iterations, 3 radius underflow)")
    p(f"- LDL^T failures (not positive definite, step rejected): {int(core.core_ldlt_fail.sum())} in "
      f"{int((core.core_ldlt_fail > 0).sum())} cases; cheirality rejects: {int(core.core_cheir_rej.sum())}")
    p("")

    p("## Iterations (main set)\n")
    p("| quantity | p50 | p90 | max |\n|---|---|---|---|")
    p(row("core LM iterations (accepted + rejected)", clean.core_iters))
    p(row("core accepted steps", clean.core_ok))
    p(row("core linearizations (passes)", clean.core_lin))
    p(row("core clamped inverse depths", clean.core_clamped))
    p(row("reference iterations", clean.ref_iters))
    p("")

    p("## Operation counts per solve (main set, W recomputed)\n")
    oc = ops[ops.clean]
    p("| phase | mul p50 | add p50 | div p50 | sqrt p50 | other p50 | mul+add p50 | mul+add p90 | mul+add max |\n"
      "|---|---|---|---|---|---|---|---|---|")
    for ph in PHASES:
        p(f"| {ph} | {q(oc[ph + '_mul'], 50):.3g} | {q(oc[ph + '_add'], 50):.3g} | {q(oc[ph + '_div'], 50):.3g} | "
          f"{q(oc[ph + '_sqrt'], 50):.3g} | {q(oc[ph + '_other'], 50):.3g} | {q(oc[ph + '_flop'], 50):.3g} | "
          f"{q(oc[ph + '_flop'], 90):.3g} | {q(oc[ph + '_flop'], 100):.3g} |")
    p(f"| **total** | {q(oc.total_mul, 50):.3g} | {q(oc.total_add, 50):.3g} | {q(oc.total_div, 50):.3g} | "
      f"{q(oc.total_sqrt, 50):.3g} | {q(oc.total_other, 50):.3g} | {q(oc.total_flop, 50):.3g} | "
      f"{q(oc.total_flop, 90):.3g} | {q(oc.total_flop, 100):.3g} |")
    p("")
    p("| per linearization pass | p50 | p90 | max |\n|---|---|---|---|")
    p(row("mul+add per pass (all phases / passes)", oc.flop_per_lin, "{:.3g}"))
    p(row("observations", core[core.clean].num_obs, "{:.0f}"))
    p(row("points", core[core.clean].num_points, "{:.0f}"))
    p("")

    p("## W recomputed vs stored (main set)\n")
    ow = opsw[opsw.clean]
    p("| variant | arena peak p50 [B] | arena peak max [B] | mul+add p50 | mul+add max | backsub mul+add p50 |\n"
      "|---|---|---|---|---|---|")
    p(f"| recompute W | {q(oc.arena_peak, 50):.0f} | {q(oc.arena_peak, 100):.0f} | {q(oc.total_flop, 50):.3g} | "
      f"{q(oc.total_flop, 100):.3g} | {q(oc.ba_backsub_flop, 50):.3g} |")
    p(f"| store W | {q(ow.arena_peak, 50):.0f} | {q(ow.arena_peak, 100):.0f} | {q(ow.total_flop, 50):.3g} | "
      f"{q(ow.total_flop, 100):.3g} | {q(ow.ba_backsub_flop, 50):.3g} |")
    same = (ops.set_index(key).core_iters == opsw.set_index(key).core_iters).mean()
    p(f"\nsame iteration count in both variants: {same * 100:.1f}% of cases\n")

    p("## PC time (reference only, single thread)\n")
    p("| solver | p50 [ms] | p90 [ms] | max [ms] |\n|---|---|---|---|")
    p(f"| core float32 | {q(clean.t_core_us, 50) / 1e3:.2f} | {q(clean.t_core_us, 90) / 1e3:.2f} | {q(clean.t_core_us, 100) / 1e3:.2f} |")
    p(f"| Ceres double (tolerances 1e-15) | {q(clean.t_ref_us, 50) / 1e3:.2f} | {q(clean.t_ref_us, 90) / 1e3:.2f} | {q(clean.t_ref_us, 100) / 1e3:.2f} |")
    print("\n".join(out))


if __name__ == "__main__":
    main()
