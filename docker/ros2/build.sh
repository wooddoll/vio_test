#!/usr/bin/env bash
# Build the ROS2 Humble image (vio-ros2:humble) with the host user's UID/GID.
set -euo pipefail
cd "$(dirname "$0")"
docker build \
    --build-arg USER_UID="$(id -u)" \
    --build-arg USER_GID="$(id -g)" \
    -t vio-ros2:humble \
    "$@" .
