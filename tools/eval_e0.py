#!/usr/bin/env python3
"""Evaluate baseline trajectories against EuRoC ground truth with evo.

    eval_e0.py --results results/E0 --data /data

Expects <results>/<baseline>/<SEQ>/traj.txt (TUM) and ground truth at
<data>/euroc/<SEQ>/gt_openvins.csv (EuRoC csv) or <data>/uzhfpv/<SEQ>/gt.txt (TUM).
UZH-FPV: only ATE is meaningful (GT orientation is an estimate, unreliable), so rpe_1m_r and rpe_1m_t
(relative poses are expressed in the GT orientation) are left empty.
Writes <results>/ate_rpe.csv (one row per baseline x sequence) and
<results>/ate_rpe.md (ATE RMSE table), and prints the table.

Metrics (positions in metres):
  ate_se3   ATE RMSE after SE3 Umeyama alignment
  ate_sim3  ATE RMSE after Sim3 alignment (scale reported as sim3_scale)
  rpe_1m_t  RPE translation RMSE over 1 m segments (SE3-aligned)
  rpe_1m_r  RPE rotation RMSE over 1 m segments, degrees
  coverage  fraction of the GT time span covered by associated estimates
"""
import argparse
import copy
import csv
import subprocess
from pathlib import Path

from evo.core import metrics, sync
from evo.tools import file_interface

EUROC = ["MH_01_easy", "MH_02_easy", "MH_03_medium", "MH_04_difficult", "MH_05_difficult",
         "V1_01_easy", "V1_02_medium", "V1_03_difficult",
         "V2_01_easy", "V2_02_medium", "V2_03_difficult"]
FIELDS = ["baseline", "dataset", "sequence", "status", "n_est", "n_assoc", "coverage",
          "ate_se3", "ate_sim3", "sim3_scale", "rpe_1m_t", "rpe_1m_r"]


def sequences(data: Path):
    """[(dataset, seq, gt_path)] for EuRoC plus every prepared UZH-FPV sequence."""
    out = [("euroc", s, data / "euroc" / s / "gt_openvins.csv") for s in EUROC]
    uzh = data / "uzhfpv"
    if uzh.is_dir():
        out += [("uzhfpv", p.parent.name, p) for p in sorted(uzh.glob("*/gt.txt"))]
    return out


def evaluate(gt_path: Path, est_path: Path, rot_ok: bool) -> dict:
    if gt_path.suffix == ".csv":
        gt = file_interface.read_euroc_csv_trajectory(str(gt_path))
    else:
        gt = file_interface.read_tum_trajectory_file(str(gt_path))
    est = file_interface.read_tum_trajectory_file(str(est_path))
    n_est = est.num_poses
    gt_s, est_s = sync.associate_trajectories(gt, est, max_diff=0.01)
    span_gt = gt.timestamps[-1] - gt.timestamps[0]
    span = est_s.timestamps[-1] - est_s.timestamps[0]

    est_se3 = copy.deepcopy(est_s)
    est_se3.align(gt_s, correct_scale=False)
    ape = metrics.APE(metrics.PoseRelation.translation_part)
    ape.process_data((gt_s, est_se3))

    est_sim3 = copy.deepcopy(est_s)
    _, _, scale = est_sim3.align(gt_s, correct_scale=True)
    ape_s = metrics.APE(metrics.PoseRelation.translation_part)
    ape_s.process_data((gt_s, est_sim3))

    rpe_vals = {}
    for key, rel in (("rpe_1m_t", metrics.PoseRelation.translation_part),
                     ("rpe_1m_r", metrics.PoseRelation.rotation_angle_deg)):
        rpe = metrics.RPE(rel, delta=1.0, delta_unit=metrics.Unit.meters, all_pairs=False)
        rpe.process_data((gt_s, est_se3))
        rpe_vals[key] = rpe.get_statistic(metrics.StatisticsType.rmse)

    return {
        "status": "ok", "n_est": n_est, "n_assoc": est_s.num_poses,
        "coverage": round(span / span_gt, 3),
        "ate_se3": round(ape.get_statistic(metrics.StatisticsType.rmse), 4),
        "ate_sim3": round(ape_s.get_statistic(metrics.StatisticsType.rmse), 4),
        "sim3_scale": round(float(scale), 4),
        "rpe_1m_t": round(rpe_vals["rpe_1m_t"], 4) if rot_ok else "",
        "rpe_1m_r": round(rpe_vals["rpe_1m_r"], 3) if rot_ok else "",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--data", type=Path, required=True)
    args = ap.parse_args()
    if args.data.name == "euroc":  # old calling convention: --data /data/euroc
        args.data = args.data.parent
    seqs = sequences(args.data)

    baselines = sorted(p.name for p in args.results.iterdir() if p.is_dir())
    rows = []
    for b in baselines:
        for ds, s, gt in seqs:
            row = {"baseline": b, "dataset": ds, "sequence": s}
            est = args.results / b / s / "traj.txt"
            if not est.exists() or est.stat().st_size == 0:
                row["status"] = "missing"
            else:
                try:
                    row.update(evaluate(gt, est, rot_ok=(ds == "euroc")))
                except Exception as e:  # diverged / too few poses
                    row["status"] = f"error: {e}"[:80]
            rows.append(row)

    with open(args.results / "ate_rpe.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)

    try:
        commit = subprocess.check_output(["git", "-C", str(args.results), "rev-parse", "--short", "HEAD"],
                                         text=True).strip()
    except Exception:
        commit = "unknown"
    by = {(r["baseline"], r["sequence"]): r for r in rows}
    cell = lambda r: f'{r["ate_se3"]:.3f}' if r.get("status") == "ok" else r.get("status", "-")[:10]
    lines = [f"ATE RMSE [m], SE3 alignment, GT = OpenVINS ov_data (repo commit {commit})", "",
             "| sequence | " + " | ".join(baselines) + " |",
             "|---|" + "---|" * len(baselines)]
    for _, s, _ in seqs:
        lines.append(f"| {s} | " + " | ".join(cell(by[(b, s)]) for b in baselines) + " |")
    md = "\n".join(lines) + "\n"
    (args.results / "ate_rpe.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
