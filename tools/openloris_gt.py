#!/usr/bin/env python3
"""OpenLORIS GT (base_link in gt_map) -> IMU-frame GT for VIO evaluation, like EuRoC's gt_openvins.csv.

    openloris_gt.py <seq dir with calib.yaml and mav0/> [...]

Reads mav0/state_groundtruth_estimate0/data.csv (base_link, written by openloris_to_asl.py) and
calib.yaml (imu.T_base_imu), writes in the sequence dir:
  gt_imu.csv   EuRoC csv: t_ns, p, q(w x y z) of the IMU in gt_map: T_map_imu = T_map_base T_base_imu
  gt_base.txt  TUM: t_s p q(x y z w) of base_link (for odometry evaluation)
VIO outputs the IMU pose, so ATE against base_link GT would mix in the 0.24 m lever arm on turns.
"""
import sys
from pathlib import Path

import numpy as np
import yaml


def q_to_R(w, x, y, z):
    n = np.sqrt(w * w + x * x + y * y + z * z)
    w, x, y, z = w / n, x / n, y / n, z / n
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def R_to_q(R):
    """(w, x, y, z), w >= 0"""
    tr = np.trace(R)
    if tr > 0:
        s = 2 * np.sqrt(tr + 1)
        q = [0.25 * s, (R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s]
    else:
        i = int(np.argmax(np.diag(R)))
        j, k = (i + 1) % 3, (i + 2) % 3
        s = 2 * np.sqrt(1 + R[i, i] - R[j, j] - R[k, k])
        q = [0.0] * 4
        q[0] = (R[k, j] - R[j, k]) / s
        q[1 + i] = 0.25 * s
        q[1 + j] = (R[j, i] + R[i, j]) / s
        q[1 + k] = (R[k, i] + R[i, k]) / s
    q = np.array(q)
    return q if q[0] >= 0 else -q


def main():
    for d in map(Path, sys.argv[1:]):
        calib = yaml.safe_load(open(d / "calib.yaml"))
        T_bi = np.array(calib["imu"]["T_base_imu"], dtype=float)
        rows = [l.split(",") for l in open(d / "mav0/state_groundtruth_estimate0/data.csv") if not l.startswith("#")]
        with open(d / "gt_imu.csv", "w") as fi, open(d / "gt_base.txt", "w") as fb:
            fi.write("#timestamp [ns], p_RS_R_x [m], p_RS_R_y [m], p_RS_R_z [m], q_RS_w [], q_RS_x [], q_RS_y [], q_RS_z []"
                     "  (IMU in gt_map)\n")
            fb.write("# t px py pz qx qy qz qw  (base_link in gt_map)\n")
            for r in rows:
                t = int(r[0])
                p = np.array(list(map(float, r[1:4])))
                w, x, y, z = map(float, r[4:8])
                T = np.eye(4)
                T[:3, :3], T[:3, 3] = q_to_R(w, x, y, z), p
                Ti = T @ T_bi
                q = R_to_q(Ti[:3, :3])
                fi.write(f"{t},{Ti[0, 3]:.9f},{Ti[1, 3]:.9f},{Ti[2, 3]:.9f},{q[0]:.9f},{q[1]:.9f},{q[2]:.9f},{q[3]:.9f}\n")
                fb.write(f"{t * 1e-9:.9f} {p[0]:.9f} {p[1]:.9f} {p[2]:.9f} {x:.9f} {y:.9f} {z:.9f} {w:.9f}\n")
        print(f"{d.name}: {len(rows)} poses, lever arm |p_base_imu| = {np.linalg.norm(T_bi[:3, 3]):.3f} m")


if __name__ == "__main__":
    main()
