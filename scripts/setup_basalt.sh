#!/usr/bin/env bash
# Clone and build Basalt VIO (BSD-3-Clause) in the vio-ros2 container.
#
# Basalt is plain CMake + vcpkg (not a ROS package), so it lives in
# $VIO_WS/third_party, which has a COLCON_IGNORE marker.
#
#   scripts/setup_basalt.sh
#
# Environment: VIO_WS (default ~/Workspace/vio_ws)
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
URL=https://gitlab.com/VladyslavUsenko/basalt.git
COMMIT=0f3b2b52c807f70ff4e2973ce253c73329eea7bc   # 2026-03-22, master
DST="$VIO_WS/third_party/basalt"

mkdir -p "$VIO_WS/third_party" "$VIO_WS/.vcpkg-cache"
touch "$VIO_WS/third_party/COLCON_IGNORE"
if [ ! -d "$DST/.git" ]; then
    git clone "$URL" "$DST"
fi
git -C "$DST" fetch -q origin
git -C "$DST" checkout -q -- vcpkg.json   # undo the local edit below before switching
git -C "$DST" checkout -q "$COMMIT"
git -C "$DST" submodule update --init --recursive

# Drop realsense2 from the vcpkg manifest: it is only needed for the T265
# tools (find_package(realsense2 QUIET) in Basalt's CMake), and its bundled
# libusb fails to build here. EuRoC evaluation does not need it.
python3 - "$DST/vcpkg.json" <<'EOF'
import json, sys
p = sys.argv[1]
m = json.load(open(p))
name = lambda d: d if isinstance(d, str) else d["name"]
m["dependencies"] = [d for d in m["dependencies"] if name(d) != "realsense2"]
m["overrides"] = [o for o in m.get("overrides", []) if o["name"] != "realsense2"]
if not m["overrides"]:
    del m["overrides"]
json.dump(m, open(p, "w"), indent=2)
EOF

# -j3 / VCPKG_MAX_CONCURRENCY=3: the host has 4 cores and 7 GB RAM.
# Basalt builds with -Werror, tuned for newer compilers; GCC 11 (Ubuntu 22.04)
# and the vcpkg Boost raise extra warnings (unused-variable, deprecated-declarations).
"$REPO"/docker/ros2/run.sh "cd /ws/third_party/basalt \
    && { [ -x thirdparty/vcpkg/vcpkg ] || ./thirdparty/vcpkg/bootstrap-vcpkg.sh -disableMetrics; } \
    && export VCPKG_MAX_CONCURRENCY=3 \
    && cmake --preset release -DCMAKE_CXX_FLAGS=-Wno-error \
    && cmake --build --preset release -j3"
