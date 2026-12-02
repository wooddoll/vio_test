#!/usr/bin/env bash
# Start the vio-ros2 container.
#
#   docker/ros2/run.sh              # interactive shell (attaches if one is already running)
#   docker/ros2/run.sh <cmd...>     # run a command in its own, fresh container
#
# Command runs never share a container: each gets a unique name, a private
# network namespace and ROS_LOCALHOST_ONLY=1, so parallel runs neither kill nor
# hear each other (no DDS cross-talk between e.g. two VINS runs).
#
# Mounts:
#   this repo        -> /vio_test
#   $VIO_WS          -> /ws    (colcon workspace for baselines; GPL code stays out of the repo)
#   $VIO_DATA        -> /data  (datasets, read-write)
#
# Environment overrides: VIO_WS (default ~/Workspace/vio_ws),
#                        VIO_DATA (default ~/Workspace/vio_data).
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
VIO_WS="${VIO_WS:-$HOME/Workspace/vio_ws}"
VIO_DATA="${VIO_DATA:-$HOME/Workspace/vio_data}"
NAME=vio-ros2
IMAGE=vio-ros2:humble

mkdir -p "$VIO_WS/src" "$VIO_DATA"

# Non-interactive commands: source ROS explicitly instead of bash -i (avoids job-control noise).
ROS_ENV='source /opt/ros/humble/setup.bash; [ -f /ws/install/setup.bash ] && source /ws/install/setup.bash;'

# Interactive shells share one container (host network, for rviz2 / ros2 CLI).
if [ $# -eq 0 ] && [ -n "$(docker ps -q -f name="^${NAME}$")" ]; then
    exec docker exec -it "$NAME" bash
fi

GUI_ARGS=()
# WSLg / X11 forwarding for rviz2 and plots, when available.
if [ -d /tmp/.X11-unix ]; then
    GUI_ARGS+=(-v /tmp/.X11-unix:/tmp/.X11-unix -e DISPLAY="${DISPLAY:-:0}")
fi
if [ -d /mnt/wslg ]; then
    GUI_ARGS+=(-v /mnt/wslg:/mnt/wslg -e WAYLAND_DISPLAY="${WAYLAND_DISPLAY:-wayland-0}"
               -e XDG_RUNTIME_DIR=/mnt/wslg/runtime-dir -e PULSE_SERVER=/mnt/wslg/PulseServer)
fi

TTY_ARGS=(-i)
[ -t 0 ] && TTY_ARGS=(-it)

CMD=(bash)
NET_ARGS=(--name "$NAME" --net=host --ipc=host)
if [ $# -gt 0 ]; then
    CMD=(bash -c "$ROS_ENV $*")
    NET_ARGS=(--name "$NAME-$$-$RANDOM" -e ROS_LOCALHOST_ONLY=1)
fi

exec docker run --rm "${TTY_ARGS[@]}" \
    "${NET_ARGS[@]}" \
    -v "$REPO":/vio_test \
    -v "$VIO_WS":/ws \
    -v "$VIO_DATA":/data \
    -v vio-ros2-ccache:/home/dev/.ccache \
    "${GUI_ARGS[@]}" \
    "$IMAGE" "${CMD[@]}"
