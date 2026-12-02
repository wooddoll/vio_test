#!/usr/bin/env bash
# E0: run all baselines on all prepared sequences (EuRoC + UZH-FPV), then evaluate.
#
#   scripts/run_e0.sh [SEQ ...]      # default: 11 EuRoC + every prepared UZH-FPV sequence
#   BASELINES="vins_mono basalt" scripts/run_e0.sh
#
# Runs are sequential on purpose: VINS and OpenVINS play bags in real time, so a
# concurrent job would change their results.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
source "$REPO/scripts/lib_seq.sh"
SEQS=("$@")
if [ ${#SEQS[@]} -eq 0 ]; then
    SEQS=("${EUROC_SEQS[@]}")
    while read -r s; do [ -n "$s" ] && SEQS+=("$s"); done < <(uzhfpv_seqs)
fi
BASELINES=(${BASELINES:-vins_mono openvins_mono basalt})

for b in "${BASELINES[@]}"; do
    for seq in "${SEQS[@]}"; do
        echo "== $b $seq"
        case "$b" in
            vins_mono)       "$REPO"/scripts/run_vins.sh "$seq" 1.0 ;;
            openvins_mono)   "$REPO"/scripts/run_openvins.sh "$seq" mono 1.0 ;;
            openvins_stereo) "$REPO"/scripts/run_openvins.sh "$seq" stereo 1.0 ;;
            basalt)          "$REPO"/scripts/run_basalt.sh "$seq" ;;
            *) echo "unknown baseline $b"; false ;;
        esac || echo "FAILED $b $seq"
    done
done

"$REPO"/docker/ros2/run.sh "python3 /vio_test/tools/eval_e0.py --results /vio_test/results/E0 --data /data"
"$REPO"/docker/ros2/run.sh "python3 /vio_test/tools/vins_stats_summary.py --results /vio_test/results/E0/vins_mono"
