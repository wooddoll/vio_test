#!/usr/bin/env python3
"""Record a nav_msgs/Odometry or geometry_msgs/PoseWithCovarianceStamped topic
to a TUM trajectory file.

    odom_to_tum.py --topic /odometry --out traj.txt
    odom_to_tum.py --topic /ov_msckf/poseimu --type posecov --out traj.txt

Each line: "t x y z qx qy qz qw" with t = header.stamp in seconds (ns precision).
The file is flushed per message so a killed process still leaves a usable file.
"""
import argparse

import rclpy
from rclpy.node import Node
from rclpy.qos import QoSProfile, ReliabilityPolicy, HistoryPolicy
from nav_msgs.msg import Odometry
from geometry_msgs.msg import PoseWithCovarianceStamped

TYPES = {"odom": Odometry, "posecov": PoseWithCovarianceStamped}


class OdomRecorder(Node):
    def __init__(self, topic: str, out: str, msg_type: str):
        super().__init__("odom_to_tum")
        self.f = open(out, "w")
        self.n = 0
        qos = QoSProfile(reliability=ReliabilityPolicy.RELIABLE,
                         history=HistoryPolicy.KEEP_LAST, depth=1000)
        self.create_subscription(TYPES[msg_type], topic, self.cb, qos)

    def cb(self, m):  # both message types carry header + pose.pose
        t = m.header.stamp.sec + m.header.stamp.nanosec * 1e-9
        p, q = m.pose.pose.position, m.pose.pose.orientation
        self.f.write(f"{t:.9f} {p.x:.6f} {p.y:.6f} {p.z:.6f} "
                     f"{q.x:.9f} {q.y:.9f} {q.z:.9f} {q.w:.9f}\n")
        self.f.flush()
        self.n += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--topic", default="/odometry")
    ap.add_argument("--out", required=True)
    ap.add_argument("--type", choices=sorted(TYPES), default="odom")
    args, ros_args = ap.parse_known_args()
    rclpy.init(args=ros_args)
    node = OdomRecorder(args.topic, args.out, args.type)
    try:
        rclpy.spin(node)
    except (KeyboardInterrupt, rclpy.executors.ExternalShutdownException,
            rclpy._rclpy_pybind11.RCLError):
        pass  # SIGINT shuts the context down; spin may then raise RCLError
    finally:
        node.f.close()
        print(f"odom_to_tum: wrote {node.n} poses to {args.out}")


if __name__ == "__main__":
    main()
