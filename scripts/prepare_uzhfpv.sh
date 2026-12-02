#!/usr/bin/env bash
# Prepare UZH-FPV Snapdragon sequences (indoor forward, with ground truth).
#
# Input:
#   $VIO_DATA/UZH_FPV_Dataset/<SEQ>_snapdragon_with_gt.bag
#   $OPEN_VINS/ov_data/uzhfpv_indoor/<SEQ>_snapdragon_with_gt.txt   (ground truth)
#   $OPEN_VINS/config/uzhfpv_indoor/kalibr_imucam_chain.yaml         (calibration)
#
# Output ($VIO_DATA/uzhfpv/<SEQ>/):
#   ros2/      ROS2 bag (VINS-Fusion, OpenVINS)
#   mav0/      ASL layout with image stamps shifted onto the IMU clock (Basalt)
#   gt.txt     TUM ground truth (Leica position; per OpenVINS docs, use ATE only:
#              the GT orientation is not reliable)
# and configs/uzhfpv/ in this repo (VINS + Basalt calibration).
#
#   scripts/prepare_uzhfpv.sh [SEQ ...]   # default: every *_with_gt.bag that has GT
#
# Environment: VIO_DATA (default ~/Workspace/vio_data), OPEN_VINS (default ~/Workspace/open_vins)
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
OPEN_VINS="${OPEN_VINS:-$HOME/Workspace/open_vins}"
SRC="$VIO_DATA/UZH_FPV_Dataset"
GTDIR="$OPEN_VINS/ov_data/uzhfpv_indoor"
KALIBR="$OPEN_VINS/config/uzhfpv_indoor/kalibr_imucam_chain.yaml"

python3 "$REPO/tools/make_uzh_configs.py" --kalibr "$KALIBR" \
    --vins-template "$VIO_WS/src/VINS-Fusion-ROS2/config/euroc/euroc_mono_imu_config.yaml" \
    --basalt-template "$VIO_WS/third_party/basalt/data/euroc_ds_calib.json" \
    --out "$REPO/configs/uzhfpv"
SHIFT=$(cat "$REPO/configs/uzhfpv/timeshift_cam_imu.txt")

SEQS=("$@")
if [ ${#SEQS[@]} -eq 0 ]; then
    for b in "$SRC"/*_snapdragon_with_gt.bag; do
        s=$(basename "$b" _snapdragon_with_gt.bag)
        [ -f "$GTDIR/${s}_snapdragon_with_gt.txt" ] && SEQS+=("$s")
    done
fi

for seq in "${SEQS[@]}"; do
    out="$VIO_DATA/uzhfpv/$seq"
    bag="${seq}_snapdragon_with_gt.bag"
    mkdir -p "$out"
    echo "== $seq"
    if [ ! -s "$out/gt.txt" ]; then
        # keep "t x y z qx qy qz qw" (drop the covariance columns)
        awk '!/^#/ && NF>=8 {print $1,$2,$3,$4,$5,$6,$7,$8}' "$GTDIR/${seq}_snapdragon_with_gt.txt" > "$out/gt.txt"
    fi
    if [ ! -f "$out/ros2/metadata.yaml" ]; then
        rm -rf "$out/ros2"
        "$REPO"/docker/ros2/run.sh "rosbags-convert --src /data/UZH_FPV_Dataset/$bag --dst /data/uzhfpv/$seq/ros2"
    fi
    if [ ! -f "$out/mav0/imu0/data.csv" ]; then
        rm -rf "$out/mav0"
        "$REPO"/docker/ros2/run.sh "python3 /vio_test/tools/uzh_to_asl.py --bag /data/UZH_FPV_Dataset/$bag --out /data/uzhfpv/$seq --cam-shift $SHIFT"
    fi
done
echo "done: $VIO_DATA/uzhfpv"
