#!/usr/bin/env bash
# Run Basalt VIO (stereo + IMU; Basalt has no mono VIO mode) on one sequence (EuRoC or UZH-FPV).
#
# UZH-FPV uses the ASL copy made by prepare_uzhfpv.sh, whose image stamps are already
# shifted onto the IMU clock (Basalt VIO ignores cam_time_offset_ns).
#
#   scripts/run_basalt.sh <SEQ>
#
# Output: results/E0/basalt/<SEQ>/
#   traj.txt      TUM trajectory (IMU body frame in world)
#   config/       calibration + config used
#   basalt.log    stdout/stderr
#
# Basalt processes the ASL folder as fast as possible (not real-time playback),
# so results are close to deterministic for a fixed thread count.
set -euo pipefail

SEQ="${1:?usage: run_basalt.sh <SEQ>}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
BASALT=/ws/third_party/basalt
source "$REPO/scripts/lib_seq.sh"
seq_info "$SEQ"

[ -f "$VIO_DATA/${DATA_DIR#/data/}/mav0/cam0/data.csv" ] || { echo "missing ASL data for $SEQ; run scripts/prepare_$DATASET.sh" >&2; exit 1; }

OUT="$REPO/results/E0/basalt/$SEQ"
rm -rf "$OUT"; mkdir -p "$OUT/config"
cp "$VIO_WS/third_party/basalt/data/euroc_config.json" "$OUT/config/config.json"
case "$DATASET" in
    euroc)  cp "$VIO_WS/third_party/basalt/data/euroc_ds_calib.json" "$OUT/config/calib.json" ;;
    uzhfpv) cp "$REPO/configs/uzhfpv/basalt/uzhfpv_kb4_calib.json" "$OUT/config/calib.json" ;;
esac

C=/vio_test/results/E0/basalt/$SEQ
"$REPO"/docker/ros2/run.sh "
cd $C && $BASALT/build/release/basalt_vio \
    --dataset-path $DATA_DIR/ --dataset-type euroc \
    --cam-calib $C/config/calib.json --config-path $C/config/config.json \
    --show-gui 0 --num-threads 3 --save-trajectory tum --result-path $C/basalt_ate.txt \
    > $C/basalt.log 2>&1
[ -f trajectory.txt ] && mv trajectory.txt traj.txt
"
echo "trajectory: $OUT/traj.txt ($(wc -l < "$OUT/traj.txt") poses)"
