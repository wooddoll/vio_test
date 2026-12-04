#!/usr/bin/env bash
# Run VINS-Fusion ROS2 (mono + IMU, no loop closure) on one sequence (EuRoC or UZH-FPV).
#
#   scripts/run_vins.sh <SEQ> [RATE] [NAME]     # e.g. scripts/run_vins.sh MH_01_easy 1.0
#
# Output: results/E0/<NAME:-vins_mono>/<SEQ>/
#   traj.txt         TUM trajectory of /odometry (IMU body frame in world)
#   vins_stats.csv   backend statistics per optimization (vio-stats patch)
#   config/          exact config used
#   vins.log         node stdout/stderr
#   windows/         E1 window dumps (vio-stats patch), every VINS_DUMP_EVERY-th
#                    steady-state optimization (env, default 20, 0 = off; not in git)
#
# Environment VINS_CORE_*, VINS_FT_* (frontend experiment) and VINS_FRAME_PARITY (local vio-core-backend branch, dev_plan E3 step 5) are passed
# to the node, e.g. VINS_CORE_BACKEND=1 for the core float32 backend.
#
# Note: VINS limits solver time (max_solver_time), so results depend on CPU
# load and playback rate and are not bit-exact between runs.
set -euo pipefail

SEQ="${1:?usage: run_vins.sh <SEQ> [RATE] [NAME]}"
RATE="${2:-1.0}"
NAME="${3:-vins_mono}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
source "$REPO/scripts/lib_seq.sh"
seq_info "$SEQ"

[ -f "$VIO_DATA/${DATA_DIR#/data/}/ros2/metadata.yaml" ] || { echo "missing ROS2 bag for $SEQ; run scripts/prepare_$DATASET.sh" >&2; exit 1; }

OUT="$REPO/results/E0/$NAME/$SEQ"
rm -rf "$OUT"; mkdir -p "$OUT"
case "$DATASET" in
    euroc)
        cp -r "$VIO_WS/src/VINS-Fusion-ROS2/config/euroc" "$OUT/config"
        CFG=config/euroc_mono_imu_config.yaml ;;
    uzhfpv)
        cp -r "$REPO/configs/uzhfpv/vins" "$OUT/config"
        CFG=config/uzhfpv_mono_imu_config.yaml ;;
esac
C=/vio_test/results/E0/$NAME/$SEQ
sed -i -e "s|^output_path:.*|output_path: \"$C/\"|" \
       -e "s|^show_track:.*|show_track: 0|" "$OUT/$CFG"

CORE_ENV="$(env | grep -E '^VINS_(CORE_|FT_|FRAME_PARITY=)' | tr '\n' ' ' || true)"
"$REPO"/docker/ros2/run.sh "
$CORE_ENV VINS_DUMP_EVERY=${VINS_DUMP_EVERY:-20} ros2 run vins vins_node $C/$CFG > $C/vins.log 2>&1 &
VINS=\$!
python3 /vio_test/tools/odom_to_tum.py --topic /odometry --out $C/traj.txt > $C/recorder.log 2>&1 &
REC=\$!
sleep 3
ros2 bag play $DATA_DIR/ros2 --rate $RATE --topics $IMU_TOPIC $CAM0_TOPIC > $C/play.log 2>&1
sleep 3
kill -INT \$REC 2>/dev/null || true
# the recorder occasionally ignores SIGINT (seen once): give it 10 s, then force it
for i in 1 2 3 4 5 6 7 8 9 10; do kill -0 \$REC 2>/dev/null || break; sleep 1; done
kill -TERM \$REC 2>/dev/null || true
wait \$REC 2>/dev/null || true
# vins_node ignores SIGINT; give it a moment, then force it.
kill -TERM \$VINS 2>/dev/null || true
sleep 2
kill -KILL \$VINS 2>/dev/null || true
cat $C/recorder.log
"
echo "trajectory: $OUT/traj.txt ($(wc -l < "$OUT/traj.txt") poses)"
