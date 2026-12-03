#!/usr/bin/env bash
# Run OpenVINS (GPL-3.0, black-box baseline) on one sequence.
#
#   scripts/run_openvins.sh <SEQ> [mono|stereo] [RATE]     # default: mono, 1.0
#
# Output: results/E0/openvins_<mode>/<SEQ>/
#   traj.txt      TUM trajectory of /ov_msckf/poseimu (filter estimate, IMU frame)
#   config/       OpenVINS config used (euroc_mav or uzhfpv_indoor, unmodified)
#   openvins.log  node output
#
# Like VINS, OpenVINS runs on real-time bag playback; results vary slightly run to run.
#
# Environment (for ablations):
#   OV_PARAMS="name:=value ..."   extra ROS params, override estimator_config.yaml entries
#   OV_NAME=<name>                result dir name (default openvins_<mode>)
#   OV_ROOT=<dir under repo>      result root (default results/E0)
#   OV_PLAY_ARGS="..."            extra ros2 bag play args (e.g. --start-offset 12)
#   OV_ENV="NAME=value ..."       environment for the estimator (local patch switches,
#                                 e.g. OV_HIST_LAG=1 on the vio-histlag branch)
set -euo pipefail

SEQ="${1:?usage: run_openvins.sh <SEQ> [mono|stereo] [RATE]}"
MODE="${2:-mono}"
RATE="${3:-1.0}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
source "$REPO/scripts/lib_seq.sh"
seq_info "$SEQ"

case "$MODE" in
    mono)   STEREO=false; NCAM=1; TOPICS="$IMU_TOPIC $CAM0_TOPIC" ;;
    stereo) STEREO=true;  NCAM=2; TOPICS="$IMU_TOPIC $CAM0_TOPIC $CAM1_TOPIC" ;;
    *) echo "mode must be mono or stereo" >&2; exit 1 ;;
esac
case "$DATASET" in
    euroc)  OVCFG=euroc_mav ;;
    uzhfpv) OVCFG=uzhfpv_indoor ;;
esac

[ -f "$VIO_DATA/${DATA_DIR#/data/}/ros2/metadata.yaml" ] || { echo "missing ROS2 bag for $SEQ" >&2; exit 1; }

NAME="${OV_NAME:-openvins_$MODE}"
ROOT="${OV_ROOT:-results/E0}"
OUT="$REPO/$ROOT/$NAME/$SEQ"
PARAMS=""
for kv in ${OV_PARAMS:-}; do PARAMS+=" -p $kv"; done
rm -rf "$OUT"; mkdir -p "$OUT"
cp -r "$VIO_WS/src/open_vins/config/$OVCFG" "$OUT/config"

C=/vio_test/$ROOT/$NAME/$SEQ
echo "${OV_PARAMS:-} ${OV_PLAY_ARGS:-} ${OV_ENV:-}" > "$OUT/params.txt"
"$REPO"/docker/ros2/run.sh "
env ${OV_ENV:-} ros2 run ov_msckf run_subscribe_msckf --ros-args -r __ns:=/ov_msckf \
    -p config_path:=$C/config/estimator_config.yaml -p verbosity:=WARNING \
    -p use_stereo:=$STEREO -p max_cameras:=$NCAM$PARAMS > $C/openvins.log 2>&1 &
python3 /vio_test/tools/odom_to_tum.py --topic /ov_msckf/poseimu --type posecov --out $C/traj.txt > $C/recorder.log 2>&1 &
REC=\$!
sleep 3
ros2 bag play $DATA_DIR/ros2 --rate $RATE ${OV_PLAY_ARGS:-} --topics $TOPICS > $C/play.log 2>&1
sleep 3
kill -INT \$REC 2>/dev/null || true
wait \$REC 2>/dev/null || true
cat $C/recorder.log
"
echo "trajectory: $OUT/traj.txt ($(wc -l < "$OUT/traj.txt") poses)"
