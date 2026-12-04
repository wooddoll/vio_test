#!/usr/bin/env bash
# E4 frontend tracking bench (tools/e4/track_bench) over sequences and KLT starting-point
# modes. Single-threaded per run; runs JOBS (default 2) at a time inside the ROS2 container.
#
#   scripts/run_track_bench.sh <NAME> <SEQ,SEQ,...|euroc|uzh|all> [track_bench args ...]
#
# Modes: none / cv / gyro (each with the given extra args). Output:
#   results/E4/track/<NAME>/<mode>/<SEQ>.txt   summary line (key=value)
# then tools/e4_track_summary.py prints the table for NAME.
set -uo pipefail
NAME="${1:?usage: run_track_bench.sh NAME SEQS [args]}"
SET="${2:?seqs}"
shift 2
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
source scripts/lib_seq.sh
case "$SET" in
    euroc) SEQS="${EUROC_SEQS[*]}" ;;
    uzh) SEQS="$(uzhfpv_seqs | tr '\n' ' ')" ;;
    all) SEQS="${EUROC_SEQS[*]} $(uzhfpv_seqs | tr '\n' ' ')" ;;
    *) SEQS="${SET//,/ }" ;;
esac
OUT=results/E4/track/$NAME
CMDS=""
for mode in none cv gyro; do
    mkdir -p "$OUT/$mode"
    for s in $SEQS; do
        seq_info "$s" || exit 1
        ds=euroc; [ "$DATASET" = uzhfpv ] && ds=uzh
        CMDS+="/vio_test/build/tools/e4/track_bench --seq $DATA_DIR --dataset $ds --pred $mode --uzh-config /vio_test/configs/uzhfpv/vins $* > /vio_test/$OUT/$mode/$s.txt 2>&1"$'\n'
    done
done
printf '%s' "$CMDS" > build/scratch/track_bench_cmds.txt
docker/ros2/run.sh "xargs -P ${JOBS:-2} -d '\n' -I{} sh -c '{}' < /vio_test/build/scratch/track_bench_cmds.txt"
python3 tools/e4_track_summary.py "$OUT"
