#!/usr/bin/env bash
# Clone and build the VINS-Fusion ROS2 baseline (GPL-3.0) in the vio-ros2 container.
#
# The GPL code lives in $VIO_WS/src (outside this repo) and is only run as a
# black-box baseline; nothing from it is copied into core.
#
#   scripts/setup_vins_fusion.sh
#
# Environment: VIO_WS (default ~/Workspace/vio_ws)
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
URL=https://github.com/zinuok/VINS-Fusion-ROS2.git
COMMIT=72023bc5d2abb14faa4c02a5c040d84f996b587a   # 2026-04-15, main
DST="$VIO_WS/src/VINS-Fusion-ROS2"

mkdir -p "$VIO_WS/src"
if [ ! -d "$DST/.git" ]; then
    git clone "$URL" "$DST"
fi
git -C "$DST" fetch -q origin

# The backend statistics dump (E0) is a local commit on branch "vio-stats" on
# top of $COMMIT, kept inside the GPL clone only (dev_plan.md 1.1). It writes
# <output_path>/vins_stats.csv, one row per optimization() call.
if git -C "$DST" rev-parse -q --verify vio-stats >/dev/null; then
    git -C "$DST" merge-base --is-ancestor "$COMMIT" vio-stats \
        || { echo "vio-stats is not based on $COMMIT" >&2; exit 1; }
    git -C "$DST" checkout -q vio-stats
else
    echo "warning: branch vio-stats not found; building unpatched $COMMIT (no vins_stats.csv)" >&2
    git -C "$DST" checkout -q "$COMMIT"
fi

# global_fusion (GPS fusion) is not needed and requires GeographicLib.
"$REPO"/docker/ros2/run.sh "cd /ws && MAKEFLAGS=-j3 colcon build --symlink-install \
    --packages-up-to vins loop_fusion --parallel-workers 1 \
    --cmake-args -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER_LAUNCHER=ccache"
