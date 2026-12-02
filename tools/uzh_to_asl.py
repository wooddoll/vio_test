#!/usr/bin/env python3
"""Convert a UZH-FPV Snapdragon ROS1 bag to the EuRoC/ASL folder layout (for Basalt).

    uzh_to_asl.py --bag X.bag --out <dir> --cam-shift -0.016684572

Writes <out>/mav0/{cam0,cam1}/data/<t_ns>.png + data.csv and <out>/mav0/imu0/data.csv.

Image timestamps are shifted by the Kalibr timeshift_cam_imu (t_imu = t_cam + shift)
so they are on the IMU clock: Basalt VIO does not apply cam_time_offset_ns itself.
Stereo pairs are kept only when both images exist (same original stamp).
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image
from rosbags.highlevel import AnyReader

CAMS = {"/snappy_cam/stereo_l": "cam0", "/snappy_cam/stereo_r": "cam1"}
IMU = "/snappy_imu"


def stamp_ns(msg) -> int:
    return msg.header.stamp.sec * 1_000_000_000 + msg.header.stamp.nanosec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bag", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cam-shift", type=float, required=True, help="seconds, t_imu = t_cam + shift")
    args = ap.parse_args()
    shift_ns = int(round(args.cam_shift * 1e9))

    mav = args.out / "mav0"
    for c in CAMS.values():
        (mav / c / "data").mkdir(parents=True, exist_ok=True)
    (mav / "imu0").mkdir(parents=True, exist_ok=True)

    stamps = {c: set() for c in CAMS.values()}
    imu_rows = []
    with AnyReader([args.bag]) as reader:
        conns = [c for c in reader.connections if c.topic in CAMS or c.topic == IMU]
        for conn, _, raw in reader.messages(connections=conns):
            msg = reader.deserialize(raw, conn.msgtype)
            t = stamp_ns(msg)
            if conn.topic == IMU:
                w, a = msg.angular_velocity, msg.linear_acceleration
                imu_rows.append((t, w.x, w.y, w.z, a.x, a.y, a.z))
                continue
            cam = CAMS[conn.topic]
            if msg.encoding not in ("mono8", "8UC1"):
                raise SystemExit(f"unexpected encoding {msg.encoding} on {conn.topic}")
            img = np.frombuffer(msg.data, dtype=np.uint8).reshape(msg.height, msg.step)[:, :msg.width]
            ts = t + shift_ns
            Image.fromarray(img).save(mav / cam / "data" / f"{ts}.png")
            stamps[cam].add(ts)

    both = sorted(stamps["cam0"] & stamps["cam1"])
    for cam in CAMS.values():
        for ts in stamps[cam] - set(both):  # drop unpaired frames
            (mav / cam / "data" / f"{ts}.png").unlink()
        with open(mav / cam / "data.csv", "w") as f:
            f.write("#timestamp [ns],filename\n")
            f.writelines(f"{ts},{ts}.png\n" for ts in both)

    imu_rows.sort()
    with open(mav / "imu0" / "data.csv", "w") as f:
        f.write("#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],"
                "a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]\n")
        for r in imu_rows:
            f.write(f"{r[0]},{r[1]:.9g},{r[2]:.9g},{r[3]:.9g},{r[4]:.9g},{r[5]:.9g},{r[6]:.9g}\n")
    print(f"{args.bag.name}: {len(both)} stereo frames, {len(imu_rows)} imu, shift {shift_ns} ns")


if __name__ == "__main__":
    main()
