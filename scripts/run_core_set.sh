#!/usr/bin/env bash
# VINS-Fusion with the core backend (local GPL branch vio-core-backend, dev_plan E3 step 5)
# on a sequence set, then ATE against the VINS runs of E0.
#
#   scripts/run_core_set.sh <quick|all|SEQ,SEQ,...> <NAME> [VINS_CORE_X=val ...]
#
# quick: one sequence per behaviour class (reports/E3.md, step 5), all four in parallel:
#   MH_01_easy       easy, reproducible, small gap to VINS (also MH_02, MH_03, V1_01)
#   V1_02_medium     consistent gap to VINS (+36..46 %)
#   MH_04_difficult  dark segment, few points -> divergence
#   V2_03_difficult  fast motion -> divergence (also V1_03)
#   not in quick: MH_05, V2_01, V2_02 (VINS itself diverges in some runs: noisy reference)
# all: the 11 EuRoC sequences, two at a time. Run only when a change needs it.
#
# Output: results/E3s5/<NAME>/<SEQ>/ (traj.txt, vins_stats.csv; prior.csv not in git),
# then tools/core_vs_vins.py prints the table for NAME.
set -uo pipefail
SET="${1:?usage: run_core_set.sh <quick|all|SEQ,...> <NAME> [ENV=val ...]}"
NAME="${2:?name}"
shift 2
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
case "$SET" in
    quick) SEQS="MH_01_easy V1_02_medium MH_04_difficult V2_03_difficult"; PAR=4 ;;
    all) SEQS="MH_01_easy MH_02_easy MH_03_medium MH_04_difficult MH_05_difficult V1_01_easy V1_02_medium V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult"; PAR=2 ;;
    *) SEQS="${SET//,/ }"; PAR=4 ;;
esac
mkdir -p build/scratch results/E3s5
one() {
    local s=$1; shift
    env VINS_DUMP_EVERY=0 VINS_CORE_BACKEND=1 "$@" \
        VINS_CORE_PRIOR_LOG="/vio_test/results/E0/$NAME/$s/prior.csv" \
        scripts/run_vins.sh "$s" 1.0 "$NAME" > "build/scratch/${NAME}_$s.log" 2>&1
    mkdir -p "results/E3s5/$NAME"
    rm -rf "results/E3s5/$NAME/$s"
    mv "results/E0/$NAME/$s" "results/E3s5/$NAME/"
}
i=0
for s in $SEQS; do
    one "$s" "$@" &
    i=$((i + 1))
    sleep 5
    [ $((i % PAR)) -eq 0 ] && wait
done
wait
rmdir "results/E0/$NAME" 2>/dev/null
for s in $SEQS; do
    n=$(grep -c "failed" "results/E3s5/$NAME/$s/vins.log" 2>/dev/null)
    [ "${n:-0}" -gt 0 ] && echo "$s: $n core failures (see vins.log)"
done
docker/ros2/run.sh "python3 /vio_test/tools/eval_e0.py --results /vio_test/results/E3s5 --data /data > /dev/null 2>&1"
python3 tools/core_vs_vins.py "$NAME"
