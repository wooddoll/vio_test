#!/usr/bin/env python3
"""Convert an OpenLORIS-Scene ROS1 bag (ground robot) to the EuRoC/ASL folder layout plus wheel odometry.

    openloris_to_asl.py --bag office1-3.bag --gt groundtruth.txt --out <dir> [--sensor t265|d400]

Writes under <out>/mav0/:
  cam0/, cam1/          images (t265: fisheye1 / fisheye2 stereo pairs; d400: color as gray, cam0 only)
  imu0/data.csv         ASL IMU: gyro timestamps, accel linearly interpolated onto them (accel and gyro
                        are separate topics at different rates: t265 62 / 200 Hz, d400 250 / 400 Hz)
  odom0/data.csv        wheel odometry (/odom, base_link in base_odom): pose + body twist
  state_groundtruth_estimate0/data.csv   GT of base_link (TUM file from groundtruth.zip), ASL order
  calib.yaml            intrinsics from camera_info, every extrinsic from /tf_static as 4x4 matrices
                        (T_a_b maps b coordinates to a), and the chains needed for VIO and for odometry:
                        T_imu_cam0, T_imu_cam1, T_base_imu, T_base_cam0

Image stamps are the header stamps (same clock as the IMU in the RealSense driver). Gyro samples
before the first or after the last accel sample are dropped (no extrapolation).
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image
from rosbags.highlevel import AnyReader

SENSORS = {
    "t265": {
        "cams": {"/t265/fisheye1/image_raw": "cam0", "/t265/fisheye2/image_raw": "cam1"},
        "info": {"/t265/fisheye1/camera_info": "cam0", "/t265/fisheye2/camera_info": "cam1"},
        "frames": {"cam0": "t265_fisheye1", "cam1": "t265_fisheye2", "imu": "t265_imu"},
        "gyro": "/t265/gyro/sample",
        "accel": "/t265/accel/sample",
    },
    "d400": {
        "cams": {"/d400/color/image_raw": "cam0"},
        "info": {"/d400/color/camera_info": "cam0"},
        "frames": {"cam0": "d400_color", "imu": "d400_imu"},
        "gyro": "/d400/gyro/sample",
        "accel": "/d400/accel/sample",
    },
}
ODOM = "/odom"
TF_STATIC = "/tf_static"


def stamp_ns(msg) -> int:
    return msg.header.stamp.sec * 1_000_000_000 + msg.header.stamp.nanosec


def quat_to_R(x, y, z, w):
    n = np.sqrt(x * x + y * y + z * z + w * w)
    x, y, z, w = x / n, y / n, z / n, w / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def tf_matrix(tf):
    T = np.eye(4)
    q, t = tf.transform.rotation, tf.transform.translation
    T[:3, :3] = quat_to_R(q.x, q.y, q.z, q.w)
    T[:3, 3] = [t.x, t.y, t.z]
    return T


def chain(edges, a, b):
    """T_a_b from parent->child edges {(parent, child): T_parent_child}, by search over the tree."""
    adj = {}
    for (p, c), T in edges.items():
        adj.setdefault(p, []).append((c, T))
        adj.setdefault(c, []).append((p, np.linalg.inv(T)))
    stack, seen = [(a, np.eye(4))], {a}
    while stack:
        f, T = stack.pop()
        if f == b:
            return T
        for g, Tg in adj.get(f, []):
            if g not in seen:
                seen.add(g)
                stack.append((g, T @ Tg))
    raise SystemExit(f"no tf chain {a} -> {b}")


def yaml_mat(name, T, indent="  "):
    rows = ",\n".join(f"{indent}  [{', '.join(f'{v:.9f}' for v in r)}]" for r in T)
    return f"{indent}{name}: [\n{rows}]\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bag", type=Path, required=True)
    ap.add_argument("--gt", type=Path, help="per-sequence groundtruth.txt (TUM: t px py pz qx qy qz qw)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--sensor", choices=SENSORS, default="t265")
    args = ap.parse_args()
    S = SENSORS[args.sensor]

    mav = args.out / "mav0"
    for c in S["cams"].values():
        (mav / c / "data").mkdir(parents=True, exist_ok=True)
    for d in ("imu0", "odom0", "state_groundtruth_estimate0"):
        (mav / d).mkdir(parents=True, exist_ok=True)

    stamps = {c: set() for c in S["cams"].values()}
    gyro, accel, odom = [], [], []
    info, edges = {}, {}
    topics = set(S["cams"]) | set(S["info"]) | {S["gyro"], S["accel"], ODOM, TF_STATIC}
    with AnyReader([args.bag]) as reader:
        conns = [c for c in reader.connections if c.topic in topics]
        for conn, _, raw in reader.messages(connections=conns):
            msg = reader.deserialize(raw, conn.msgtype)
            topic = conn.topic
            if topic == S["gyro"]:
                w = msg.angular_velocity
                gyro.append((stamp_ns(msg), w.x, w.y, w.z))
            elif topic == S["accel"]:
                a = msg.linear_acceleration
                accel.append((stamp_ns(msg), a.x, a.y, a.z))
            elif topic == ODOM:
                p, q = msg.pose.pose.position, msg.pose.pose.orientation
                v, w = msg.twist.twist.linear, msg.twist.twist.angular
                odom.append((stamp_ns(msg), p.x, p.y, p.z, q.w, q.x, q.y, q.z, v.x, v.y, v.z, w.x, w.y, w.z))
            elif topic == TF_STATIC:
                for tf in msg.transforms:
                    edges[(tf.header.frame_id, tf.child_frame_id)] = tf_matrix(tf)
            elif topic in S["info"]:
                cam = S["info"][topic]
                if cam not in info:
                    info[cam] = msg
            else:
                cam = S["cams"][topic]
                t = stamp_ns(msg)
                if msg.encoding in ("mono8", "8UC1"):
                    img = np.frombuffer(msg.data, dtype=np.uint8).reshape(msg.height, msg.step)[:, :msg.width]
                elif msg.encoding in ("rgb8", "bgr8"):
                    rgb = np.frombuffer(msg.data, dtype=np.uint8).reshape(msg.height, msg.step)[:, :msg.width * 3]
                    rgb = rgb.reshape(msg.height, msg.width, 3).astype(np.float32)
                    r, g, b = (rgb[..., 0], rgb[..., 1], rgb[..., 2]) if msg.encoding == "rgb8" else \
                        (rgb[..., 2], rgb[..., 1], rgb[..., 0])
                    img = np.clip(0.299 * r + 0.587 * g + 0.114 * b + 0.5, 0, 255).astype(np.uint8)
                else:
                    raise SystemExit(f"unexpected encoding {msg.encoding} on {topic}")
                Image.fromarray(img).save(mav / cam / "data" / f"{t}.png")
                stamps[cam].add(t)

    # images: keep only frames present in every camera (stereo pairs)
    cams = list(S["cams"].values())
    common = sorted(set.intersection(*(stamps[c] for c in cams)))
    for cam in cams:
        for t in stamps[cam] - set(common):
            (mav / cam / "data" / f"{t}.png").unlink()
        with open(mav / cam / "data.csv", "w") as f:
            f.write("#timestamp [ns],filename\n")
            f.writelines(f"{t},{t}.png\n" for t in common)

    # IMU: accel interpolated onto gyro stamps
    g = np.array(sorted(set(gyro)), dtype=np.float64)
    a = np.array(sorted(set(accel)), dtype=np.float64)
    _, gi = np.unique(g[:, 0], return_index=True)
    _, ai = np.unique(a[:, 0], return_index=True)
    g, a = g[gi], a[ai]
    keep = (g[:, 0] >= a[0, 0]) & (g[:, 0] <= a[-1, 0])
    g = g[keep]
    ai3 = np.stack([np.interp(g[:, 0], a[:, 0], a[:, k]) for k in (1, 2, 3)], axis=1)
    with open(mav / "imu0" / "data.csv", "w") as f:
        f.write("#timestamp [ns],w_RS_S_x [rad s^-1],w_RS_S_y [rad s^-1],w_RS_S_z [rad s^-1],"
                "a_RS_S_x [m s^-2],a_RS_S_y [m s^-2],a_RS_S_z [m s^-2]\n")
        for row, acc in zip(g, ai3):
            f.write(f"{int(row[0])},{row[1]:.9g},{row[2]:.9g},{row[3]:.9g},{acc[0]:.9g},{acc[1]:.9g},{acc[2]:.9g}\n")

    odom.sort()
    with open(mav / "odom0" / "data.csv", "w") as f:
        f.write("#timestamp [ns],p_x [m],p_y [m],p_z [m],q_w,q_x,q_y,q_z,v_x [m s^-1],v_y [m s^-1],v_z [m s^-1],"
                "w_x [rad s^-1],w_y [rad s^-1],w_z [rad s^-1]  (base_link in base_odom; twist in base_link)\n")
        for r in odom:
            f.write(f"{r[0]}," + ",".join(f"{v:.9g}" for v in r[1:]) + "\n")

    n_gt = 0
    if args.gt:
        with open(args.gt) as fi, open(mav / "state_groundtruth_estimate0" / "data.csv", "w") as fo:
            fo.write("#timestamp [ns], p_RS_R_x [m], p_RS_R_y [m], p_RS_R_z [m], q_RS_w [], q_RS_x [], q_RS_y [], "
                     "q_RS_z []  (base_link in gt_map)\n")
            for line in fi:
                if not line.strip() or line.startswith("#"):
                    continue
                v = line.split()
                t_ns = int(round(float(v[0]) * 1e9))  # float seconds: ~0.1 us rounding
                fo.write(f"{t_ns},{v[1]},{v[2]},{v[3]},{v[7]},{v[4]},{v[5]},{v[6]}\n")
                n_gt += 1

    # calibration
    fr = S["frames"]
    with open(args.out / "calib.yaml", "w") as f:
        f.write(f"# OpenLORIS-Scene {args.bag.name}, sensor {args.sensor}. T_a_b maps b coordinates to a.\n")
        for cam in cams:
            m = info[cam]
            f.write(f"{cam}:\n  frame: {fr[cam]}\n  resolution: [{m.width}, {m.height}]\n"
                    f"  distortion_model: \"{m.distortion_model}\"\n"
                    f"  intrinsics: [{m.K[0]:.9g}, {m.K[4]:.9g}, {m.K[2]:.9g}, {m.K[5]:.9g}]  # fx fy cx cy\n"
                    f"  distortion: [{', '.join(f'{d:.9g}' for d in m.D)}]\n")
            f.write(yaml_mat(f"T_imu_{cam}", chain(edges, fr["imu"], fr[cam])))
            f.write(yaml_mat(f"T_base_{cam}", chain(edges, "base_link", fr[cam])))
        f.write("imu:\n")
        f.write(f"  frame: {fr['imu']}\n")
        f.write(yaml_mat("T_base_imu", chain(edges, "base_link", fr["imu"])))
        f.write(f"  gyro_rate_hz: {1e9 * (len(g) - 1) / (g[-1, 0] - g[0, 0]):.1f}\n")
        f.write(f"  accel_rate_hz: {1e9 * (len(a) - 1) / (a[-1, 0] - a[0, 0]):.1f}\n")
        f.write("tf_static:\n")
        for (p, c), T in sorted(edges.items()):
            f.write(yaml_mat(f"{p}__{c}", T))
    print(f"{args.bag.name} [{args.sensor}]: {len(common)} frames x {len(cams)} cams, {len(g)} imu "
          f"(accel {len(a)}), {len(odom)} odom, {n_gt} gt")


if __name__ == "__main__":
    main()
