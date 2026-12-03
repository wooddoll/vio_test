#!/usr/bin/env bash
# TODO "영상 밝기 전처리 ablation" stage 1: OpenVINS mono with histogram_method
# NONE / HISTOGRAM / CLAHE on hard EuRoC sequences + UZH-FPV, repeated.
#
#   scripts/run_clahe_ablation.sh [REPS]      # default 2
#
# Output: results/X_clahe/ov_<method>_r<k>/<SEQ>/traj.txt, results/X_clahe/ate_rpe.{csv,md}
# MH_04 starts 14 s into the bag: OpenVINS' static initializer fails on the handheld
# motion at the start (reports/E0.md), which would hide the preprocessing effect.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
source "$REPO/scripts/lib_seq.sh"
REPS="${1:-2}"
SEQS=(MH_04_difficult MH_05_difficult V1_03_difficult V2_03_difficult)
while read -r s; do [ -n "$s" ] && SEQS+=("$s"); done < <(uzhfpv_seqs)
export OV_ROOT=results/X_clahe
for r in $(seq 1 "$REPS"); do
    for m in NONE HISTOGRAM CLAHE; do
        for s in "${SEQS[@]}"; do
            echo "== r$r $m $s"
            play=""; [ "$s" = MH_04_difficult ] && play="--start-offset 14"
            OV_NAME="ov_${m,,}_r$r" OV_PARAMS="histogram_method:=$m" OV_PLAY_ARGS="$play" \
                "$REPO"/scripts/run_openvins.sh "$s" mono 1.0 > /dev/null 2>&1 || echo "FAILED r$r $m $s"
        done
    done
done
"$REPO"/docker/ros2/run.sh "python3 /vio_test/tools/eval_e0.py --results /vio_test/$OV_ROOT --data /data"
