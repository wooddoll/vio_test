#!/usr/bin/env bash
# Clone and build OpenVINS (GPL-3.0) in the vio-ros2 container, as a black-box baseline.
#
# The code lives in $VIO_WS/src/open_vins (outside this repo).
#
#   scripts/setup_openvins.sh
#
# Environment: VIO_WS (default ~/Workspace/vio_ws)
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
URL=https://github.com/rpng/open_vins.git
COMMIT=69488123ed9362dd44b6f28e7f4680abbff1442b   # 2025-11-30, master (same as the GT pin in prepare_euroc.sh)
DST="$VIO_WS/src/open_vins"

mkdir -p "$VIO_WS/src"
if [ ! -d "$DST/.git" ]; then
    git clone "$URL" "$DST"
fi
git -C "$DST" fetch -q origin || true
# Local branch vio-qos (if present) holds the IMU QoS fix below plus an IMU-gap counter.
if git -C "$DST" rev-parse -q --verify vio-qos >/dev/null; then
    git -C "$DST" checkout -q vio-qos
else
    git -C "$DST" checkout -q "$COMMIT"
fi

# Transport fix (not an algorithm change): upstream subscribes to the IMU with
# SensorDataQoS (best effort, depth 5). While the camera callback waits on the
# processing thread, the node's callbacks stall and IMU messages are dropped
# (~25% at 1.0x on EuRoC MH_02, measured 2026-12-03), which makes mono diverge.
# Use a reliable, depth-1000 subscription instead.
sed -i 's|create_subscription<sensor_msgs::msg::Imu>(topic_imu, rclcpp::SensorDataQoS(),|create_subscription<sensor_msgs::msg::Imu>(topic_imu, rclcpp::QoS(rclcpp::KeepLast(1000)),|' \
    "$DST/ov_msckf/src/ros/ROS2Visualizer.cpp"
grep -q 'topic_imu, rclcpp::QoS(rclcpp::KeepLast(1000))' "$DST/ov_msckf/src/ros/ROS2Visualizer.cpp" \
    || { echo "IMU QoS patch did not apply" >&2; exit 1; }

# ArUco support needs opencv-contrib; not needed for EuRoC / UZH-FPV.
"$REPO"/docker/ros2/run.sh "cd /ws && MAKEFLAGS=-j3 colcon build --symlink-install \
    --packages-up-to ov_msckf --parallel-workers 1 \
    --cmake-args -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_LAUNCHER=ccache -DENABLE_ARUCO_TAGS=OFF"
