#!/usr/bin/env bash
# Prepare EuRoC MAV sequences for the baselines and evaluation.
#
# Input  ($VIO_DATA, as downloaded from the ETH Research Collection):
#   {machine_hall,vicon_room1,vicon_room2}/<SEQ>/<SEQ>.{bag,zip}
#
# Output ($VIO_DATA/euroc/<SEQ>/):
#   mav0/                 ASL format (Basalt --dataset-type euroc), incl. ASL ground truth
#   ros2/                 ROS2 bag converted from the ROS1 bag (VINS-Fusion ROS2)
#   gt_openvins.csv       OpenVINS ov_data ground truth (V1_01_easy re-computed with vicon2gt)
#
#   scripts/prepare_euroc.sh [SEQ ...]     # default: all 11 sequences
#
# Idempotent: steps whose output already exists are skipped.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
ALL=(MH_01_easy MH_02_easy MH_03_medium MH_04_difficult MH_05_difficult
     V1_01_easy V1_02_medium V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult)
SEQS=("$@")
[ ${#SEQS[@]} -eq 0 ] && SEQS=("${ALL[@]}")

# OpenVINS ground truth, pinned to a commit of rpng/open_vins.
OV_COMMIT=69488123ed9362dd44b6f28e7f4680abbff1442b
OV_URL=https://raw.githubusercontent.com/rpng/open_vins/${OV_COMMIT}/ov_data/euroc_mav

group_of() {
    case "$1" in
        MH_*) echo machine_hall ;;
        V1_*) echo vicon_room1 ;;
        V2_*) echo vicon_room2 ;;
        *) echo "unknown sequence $1" >&2; return 1 ;;
    esac
}

for seq in "${SEQS[@]}"; do
    grp=$(group_of "$seq")
    src="$VIO_DATA/$grp/$seq"
    out="$VIO_DATA/euroc/$seq"
    mkdir -p "$out"
    echo "== $seq"

    if [ ! -f "$out/mav0/cam0/data.csv" ]; then
        echo "  extract ASL"
        unzip -q -o "$src/$seq.zip" -d "$out"
    fi

    if [ ! -f "$out/gt_openvins.csv" ]; then
        echo "  fetch OpenVINS ground truth"
        curl -fsSL "$OV_URL/$seq.csv" -o "$out/gt_openvins.csv.tmp"
        mv "$out/gt_openvins.csv.tmp" "$out/gt_openvins.csv"
    fi

    if [ ! -f "$out/ros2/metadata.yaml" ]; then
        echo "  convert ROS1 bag -> ROS2 bag"
        rm -rf "$out/ros2"
        "$REPO"/docker/ros2/run.sh "rosbags-convert --src /data/$grp/$seq/$seq.bag --dst /data/euroc/$seq/ros2"
    fi
done
echo "done: $VIO_DATA/euroc"
