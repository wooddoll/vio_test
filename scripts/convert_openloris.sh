#!/bin/bash
# Extract the OpenLORIS-Scene rosbag tars and convert every sequence to ASL (+ wheel odometry).
#
#   scripts/convert_openloris.sh [t265|d400] [SEQ,SEQ,...]
#
# Input:  $VIO_DATA/OpenLORIS-Scene/{*-rosbag.tar, groundtruth.zip}
# Output: $VIO_DATA/OpenLORIS-Scene/bags/<seq>.bag (extracted once, kept),
#         $VIO_DATA/openloris/<sensor>/<seq>/  (mav0/..., calib.yaml)
# Runs at low priority; do not run during real-time VINS benchmarks (CPU and disk load).
set -euo pipefail
cd "$(dirname "$0")/.."
SENSOR="${1:-t265}"
ONLY="${2:-}"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
SRC="$VIO_DATA/OpenLORIS-Scene"
mkdir -p "$SRC/bags" "$SRC/gt"
[ -d "$SRC/gt/per-sequence" ] || unzip -q -o "$SRC/groundtruth.zip" -d "$SRC/gt"
for tarf in "$SRC"/*-rosbag.tar; do
    for b in $(tar tf "$tarf" | grep '\.bag$'); do
        [ -f "$SRC/bags/$b" ] || nice -n 19 ionice -c3 tar xf "$tarf" -C "$SRC/bags" "$b"
    done
done
CMDS=""
for bag in "$SRC"/bags/*.bag; do
    s=$(basename "$bag" .bag)
    if [ -n "$ONLY" ] && [[ ",$ONLY," != *",$s,"* ]]; then continue; fi
    out="/data/openloris/$SENSOR/$s"
    CMDS+="nice -n 19 python3 /vio_test/tools/openloris_to_asl.py --bag /data/OpenLORIS-Scene/bags/$s.bag --gt /data/OpenLORIS-Scene/gt/per-sequence/$s/groundtruth.txt --sensor $SENSOR --out $out"$'\n'
done
mkdir -p build/scratch
printf '%s' "$CMDS" > build/scratch/openloris_cmds.txt
docker/ros2/run.sh "xargs -P ${JOBS:-2} -d '\n' -I{} sh -c '{}' < /vio_test/build/scratch/openloris_cmds.txt"
# IMU-frame GT (gt_imu.csv) and base_link GT (gt_base.txt) for every converted sequence
docker/ros2/run.sh "python3 /vio_test/tools/openloris_gt.py \$(ls -d /data/openloris/$SENSOR/*/)"
