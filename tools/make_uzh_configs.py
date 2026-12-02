#!/usr/bin/env python3
"""Generate VINS-Fusion and Basalt configs for UZH-FPV (Snapdragon, indoor forward)
from the Kalibr camera-IMU calibration.

    make_uzh_configs.py --kalibr <kalibr_imucam_chain.yaml> --vins-template <euroc_mono_imu_config.yaml> \
                        --basalt-template <euroc_ds_calib.json> --out configs/uzhfpv

Only calibration numbers are read from the Kalibr file (data, not code).

Conventions:
  Kalibr T_cam_imu maps IMU-frame points to camera frame; VINS body_T_cam0 and
  Basalt T_imu_cam are its inverse.
  Kalibr timeshift_cam_imu: t_imu = t_cam + shift.  VINS: "image clock + td = IMU clock",
  so td = shift.  Basalt VIO ignores cam_time_offset_ns, so the shift is applied to the
  image timestamps when converting to ASL instead (tools/uzh_to_asl.py) and 0 is written here.
  Kalibr "equidistant" k1..k4 == VINS KANNALA_BRANDT k2..k5 == Basalt kb4 k1..k4.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import yaml


def load_kalibr(path: Path) -> dict:
    text = path.read_text().splitlines()
    if text and text[0].startswith("%YAML"):
        text = text[1:]  # OpenCV-style header is not valid for PyYAML
    return yaml.safe_load("\n".join(text))


def rot_to_quat(R: np.ndarray):
    """Rotation matrix -> (qx, qy, qz, qw), qw >= 0."""
    w = np.sqrt(max(0.0, 1.0 + R[0, 0] + R[1, 1] + R[2, 2])) / 2.0
    x = np.sqrt(max(0.0, 1.0 + R[0, 0] - R[1, 1] - R[2, 2])) / 2.0
    y = np.sqrt(max(0.0, 1.0 - R[0, 0] + R[1, 1] - R[2, 2])) / 2.0
    z = np.sqrt(max(0.0, 1.0 - R[0, 0] - R[1, 1] + R[2, 2])) / 2.0
    x = np.copysign(x, R[2, 1] - R[1, 2])
    y = np.copysign(y, R[0, 2] - R[2, 0])
    z = np.copysign(z, R[1, 0] - R[0, 1])
    q = np.array([x, y, z, w])
    return q / np.linalg.norm(q)


def vins_camera_yaml(cam: dict) -> str:
    fx, fy, cx, cy = cam["intrinsics"]
    k = cam["distortion_coeffs"]
    w, h = cam["resolution"]
    return f"""%YAML:1.0
---
model_type: KANNALA_BRANDT
camera_name: camera
image_width: {w}
image_height: {h}
projection_parameters:
   k2: {k[0]:.12g}
   k3: {k[1]:.12g}
   k4: {k[2]:.12g}
   k5: {k[3]:.12g}
   mu: {fx:.12g}
   mv: {fy:.12g}
   u0: {cx:.12g}
   v0: {cy:.12g}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kalibr", type=Path, required=True)
    ap.add_argument("--vins-template", type=Path, required=True)
    ap.add_argument("--basalt-template", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    kal = load_kalibr(args.kalibr)
    cams = [kal["cam0"], kal["cam1"]]
    T_imu_cam = [np.linalg.inv(np.array(c["T_cam_imu"], dtype=float)) for c in cams]
    shift = float(cams[0]["timeshift_cam_imu"])

    # ---- VINS-Fusion (mono + IMU, cam0) ----
    (args.out / "vins").mkdir(exist_ok=True)
    for i, c in enumerate(cams):
        (args.out / "vins" / f"cam{i}_kb.yaml").write_text(vins_camera_yaml(c))
    tpl = args.vins_template.read_text().splitlines()
    out, skip = [], 0
    T = T_imu_cam[0]
    for line in tpl:
        if skip:
            skip -= 1
            continue
        key = line.split(":")[0].strip()
        if key == "imu_topic":
            line = 'imu_topic: "/snappy_imu"'
        elif key == "image0_topic":
            line = 'image0_topic: "/snappy_cam/stereo_l"'
        elif key == "image1_topic":
            line = 'image1_topic: "/snappy_cam/stereo_r"'
        elif key == "cam0_calib":
            line = 'cam0_calib: "cam0_kb.yaml"'
        elif key == "cam1_calib":
            line = 'cam1_calib: "cam1_kb.yaml"'
        elif key == "image_width":
            line = f"image_width: {cams[0]['resolution'][0]}"
        elif key == "image_height":
            line = f"image_height: {cams[0]['resolution'][1]}"
        elif key == "td":
            line = f"td: {shift:.9f}                             # Kalibr timeshift_cam_imu"
        elif key == "body_T_cam0":
            rows = ",\n           ".join(", ".join(f"{v:.12g}" for v in r) for r in T)
            out += ["body_T_cam0: !!opencv-matrix", "   rows: 4", "   cols: 4", "   dt: d",
                    f"   data: [{rows}]"]
            skip = 7  # template: rows, cols, dt, then "data: [" spanning 4 lines
            continue
        out.append(line)
    text = "\n".join(out) + "\n"
    assert text.count("body_T_cam0") == 1 and "0, 0, 0, 1]" not in text.split("body_T_cam0")[1][:20]
    (args.out / "vins" / "uzhfpv_mono_imu_config.yaml").write_text(text)

    # ---- Basalt (stereo + IMU) ----
    b = json.loads(args.basalt_template.read_text())
    v = b["value0"]
    v["T_imu_cam"] = []
    v["intrinsics"] = []
    for c, Tic in zip(cams, T_imu_cam):
        qx, qy, qz, qw = rot_to_quat(Tic[:3, :3])
        v["T_imu_cam"].append({"px": Tic[0, 3], "py": Tic[1, 3], "pz": Tic[2, 3],
                               "qx": qx, "qy": qy, "qz": qz, "qw": qw})
        fx, fy, cx, cy = c["intrinsics"]
        k1, k2, k3, k4 = c["distortion_coeffs"]
        v["intrinsics"].append({"camera_type": "kb4", "intrinsics": {
            "fx": fx, "fy": fy, "cx": cx, "cy": cy, "k1": k1, "k2": k2, "k3": k3, "k4": k4}})
    v["resolution"] = [c["resolution"] for c in cams]
    v["calib_accel_bias"] = [0.0] * 9
    v["calib_gyro_bias"] = [0.0] * 12
    v["cam_time_offset_ns"] = 0  # applied in ASL timestamps instead (Basalt VIO ignores it)
    v["vignette"] = []
    (args.out / "basalt").mkdir(exist_ok=True)
    (args.out / "basalt" / "uzhfpv_kb4_calib.json").write_text(json.dumps(b, indent=2))

    (args.out / "timeshift_cam_imu.txt").write_text(f"{shift:.9f}\n")
    print(f"wrote configs to {args.out} (timeshift_cam_imu = {shift:.6f} s)")


if __name__ == "__main__":
    main()
