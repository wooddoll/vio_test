#!/usr/bin/env python3
"""Table of the kidnapped runs per anchor rule (results/E7/kidnap/<NAME>/<SEQ>.txt, written by
scripts/run_kidnap.sh).

  kidnap_summary.py NAME [NAME ...]

Per rule: runs, runs anchored, wrong anchors (revisit translation p50 more than --wrong m above
the run without the gap at the same places: the anchored output disagrees with the map where it
passes again), median first-anchor delay (s after the gap failure), mean covered share, revisit
translation p50 / p90 per run (median over runs) next to the run without the gap, and for the
re-anchoring rules (*_track) the p90 jump of the corrected pose at a re-anchor (p90 and max over runs).
"""
import argparse
import math
import os
import re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "E7", "kidnap")


def parse(path):
    out, rule = {}, None
    for line in open(path):
        m = re.match(r"== (\S+)", line)
        if m:
            rule = m.group(1)
        if line.startswith("SUMMARY") and rule:
            out[rule] = dict(kv.split("=", 1) for kv in line.split()[1:])
    return out


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return math.nan


def med(v):
    v = sorted(x for x in v if not math.isnan(x))
    return v[len(v) // 2] if v else math.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wrong", type=float, default=0.3)
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    runs = []
    for n in a.names:
        d = os.path.join(ROOT, n)
        for fn in sorted(os.listdir(d)):
            if fn.endswith(".txt") and not fn.endswith(".bench.txt"):
                runs.append((n, fn[:-4], parse(os.path.join(d, fn))))
    rules = []
    for x in runs:
        rules += [r for r in x[2] if r not in rules]
    print("| rule | runs | anchored | wrong anchors | first anchor s (median) | covered (mean) | revisit p50 / p90 m (median) | without gap p50 / p90 m | re-anchor jump p90 m (p90 / max over runs) | jumps over 0.5 m / 5 deg (runs) |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for r in rules:
        rs = [x[2][r] for x in runs if r in x[2] and x[2][r].get("status") == "ok"]
        anch = [x for x in rs if int(x["anchors"]) > 0]
        wrong = [x for x in anch if f(x["rev_t50"]) - (f(x["revc_t50"]) if not math.isnan(f(x["revc_t50"])) else 0.0) > a.wrong]
        jp = [f(x.get("jump_m_p90")) for x in anch if not math.isnan(f(x.get("jump_m_p90")))]
        print(f"| {r} | {len(rs)} | {len(anch)} | {len(wrong)} | {med([f(x['first_anchor_s']) for x in anch]):.1f} | "
              f"{sum(f(x['covered']) for x in rs) / max(len(rs), 1):.2f} | {med([f(x['rev_t50']) for x in anch]):.3f} / "
              f"{med([f(x['rev_t90']) for x in anch]):.3f} | {med([f(x['revc_t50']) for x in anch]):.3f} / {med([f(x['revc_t90']) for x in anch]):.3f} | "
              + (f"{sorted(jp)[int(0.9 * len(jp)) if len(jp) > 1 else 0]:.3f} / {max(jp):.3f} | "
                 f"{sum(int(f(x.get('big_jumps')) or 0) for x in anch if not math.isnan(f(x.get('big_jumps'))))} "
                 f"({sum(1 for x in anch if f(x.get('big_jumps')) > 0)}) |" if jp else "- | - |"))
    print()
    show = [r for r in ("all", "trusted_inl50", "trusted_inl50_track") if r in rules]
    print(f"per run ({' / '.join(show)}): anchors, first anchor s, revisit p50 m (without gap)")
    for n, s, d in runs:
        cells = []
        for r in show:
            x = d.get(r)
            if not x or x.get("status") != "ok":
                cells.append("-")
                continue
            cells.append(f"{x['anchors']} @{f(x['first_anchor_s']):.1f}s rev {f(x['rev_t50']):.3f} ({f(x['revc_t50']):.3f}) n{x['rev_n']}")
        print(f"{n}/{s}: " + " | ".join(cells))


if __name__ == "__main__":
    main()
