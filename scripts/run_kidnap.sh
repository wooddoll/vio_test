#!/usr/bin/env bash
# Kidnapped scenario (1b): VINS + core backend with a sensor gap, then relocalization of the
# segment after the gap in a keyframe map of the segment before it (tools/e7/kidnap_eval.py).
#
#   scripts/run_kidnap.sh <SEQ,SEQ,...|all> <NAME> <GAP_T> <GAP_D> [ENV=val ...]
#
# GAP_T: gap start, s after the first sensor message; GAP_D: gap length, s. The adapter drops IMU
# and images in the gap (VINS_FT_GAP, local GPL branch vio-core-backend) and reinitializes on it
# (VINS_CORE_GAP=1.0). The rest is the current baseline (1a gate included).
# Output: results/E3s5/<NAME>/<SEQ>/ (VINS run), results/E7/kidnap/<NAME>/<SEQ>.{csv,txt} (bench
# and evaluation). SKIP_VINS=1 reuses the VINS runs; CONTROL=<name> is a run of the same set
# without the gap (results/E3s5/<CONTROL>/<SEQ>/traj.txt) for the revisit-pair reference.
# Evaluation: anchor rules (all accepts / trusted only) x (any inliers / >= 50 inliers), each
# also with re-anchoring (*_track: every later agreeing accept replaces the anchor). EVAL_ONLY=1
# reruns only the evaluation on the existing bench CSVs.
set -uo pipefail
SET="${1:?usage: run_kidnap.sh <SEQ,...|all> <NAME> <GAP_T> <GAP_D> [ENV=val ...]}"
NAME="${2:?name}"
GT="${3:?gap start}"
GD="${4:?gap length}"
shift 4
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
[ "$SET" = all ] && SET="MH_01_easy,MH_02_easy,MH_03_medium,MH_04_difficult,MH_05_difficult,V1_01_easy,V1_02_medium,V1_03_difficult,V2_01_easy,V2_02_medium,V2_03_difficult"
BASE="VINS_CORE_SQRT=1 VINS_CORE_FREE_GAUGE=2 VINS_CORE_KEEP_CONST=0 VINS_CORE_GAUGE_PROJ=1 VINS_CORE_REINIT=5,5000 VINS_CORE_REINIT_VMAX=4 VINS_CORE_REINIT_JUMP=5,3 VINS_CORE_PROBATION=8,2.5,3 VINS_CORE_DEGRADED=3,30"
# shellcheck disable=SC2086
[ "${SKIP_VINS:-0}" = 1 ] || [ "${EVAL_ONLY:-0}" = 1 ] || scripts/run_core_set.sh "$SET" "$NAME" $BASE VINS_CORE_GAP=1.0 "VINS_FT_GAP=$GT,$GD" "$@" > "build/scratch/kidnap_$NAME.log" 2>&1
OUT="results/E7/kidnap/$NAME"
mkdir -p "$OUT"
S="build/scratch/kidnap_$NAME.sh"
echo "#!/bin/sh" > "$S"
for s in ${SET//,/ }; do
    R="results/E3s5/$NAME/$s"
    tf=$(grep -o "failure detected at [0-9.]*[^,]*.*sensor gap" "$R/vins.log" | head -1 | awk '{print $4}')
    if [ -z "$tf" ]; then echo "$s: no sensor-gap failure" > "$OUT/$s.txt"; continue; fi
    # the map is the continuous segment that ends at the gap: from the last failure before it
    m0=$(grep -o "failure detected at [0-9.]*" "$R/vins.log" | awk -v tf="$tf" '$4 < tf - 1e-6 {x = $4} END {if (x == "") print 0; else printf "%.6f\n", x + 0.5}')
    m1=$(python3 -c "print($tf - 0.5)")
    q1=1e18
    echo "/vio_test/build/tools/e7/reloc_bench --map /data/euroc/$s --query /data/euroc/$s --map-traj /vio_test/$R/traj.txt --map-time $m0,$m1 --query-traj /vio_test/$R/traj.txt --query-time $tf,$q1 --q-step 4 --min-par 3 --nbr 3 --views 3 --csv /vio_test/$OUT/$s.csv > /vio_test/$OUT/$s.bench.txt 2>&1 &" >> "$S"
done
echo "wait" >> "$S"
[ "${EVAL_ONLY:-0}" = 1 ] || docker/ros2/run.sh nice -n 19 sh "/vio_test/$S"
for s in ${SET//,/ }; do
    [ -f "$OUT/$s.csv" ] || continue
    C=""
    [ -n "${CONTROL:-}" ] && [ -f "results/E3s5/$CONTROL/$s/traj.txt" ] && C="--control results/E3s5/$CONTROL/$s/traj.txt"
    for rule in "all:" "trusted:--trusted" "all_inl50:--min-inl 50" "trusted_inl50:--trusted --min-inl 50" \
        "all_track:--track" "all_inl50_track:--min-inl 50 --track" "trusted_inl50_track:--trusted --min-inl 50 --track"; do
        echo "== ${rule%%:*}"
        # shellcheck disable=SC2086
        python3 tools/e7/kidnap_eval.py --run "results/E3s5/$NAME/$s" --seq "${VIO_DATA:-$HOME/Workspace/vio_data}/euroc/$s" --csv "$OUT/$s.csv" $C ${rule#*:}
    done > "$OUT/$s.txt" 2>&1
done
for s in ${SET//,/ }; do echo "## $s"; cat "$OUT/$s.txt"; done
