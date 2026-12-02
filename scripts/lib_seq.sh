# Sourced by run_*.sh: map a sequence name to its dataset, data dir and topics.
#
#   seq_info <SEQ>   sets DATASET (euroc|uzhfpv), DATA_DIR (container path),
#                    IMU_TOPIC, CAM0_TOPIC, CAM1_TOPIC, GT_FILE (container path)

EUROC_SEQS=(MH_01_easy MH_02_easy MH_03_medium MH_04_difficult MH_05_difficult
            V1_01_easy V1_02_medium V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult)

seq_info() {
    case "$1" in
        MH_*|V1_*|V2_*)
            DATASET=euroc
            DATA_DIR=/data/euroc/$1
            IMU_TOPIC=/imu0; CAM0_TOPIC=/cam0/image_raw; CAM1_TOPIC=/cam1/image_raw
            GT_FILE=$DATA_DIR/gt_openvins.csv ;;
        indoor_forward_*)
            DATASET=uzhfpv
            DATA_DIR=/data/uzhfpv/$1
            IMU_TOPIC=/snappy_imu; CAM0_TOPIC=/snappy_cam/stereo_l; CAM1_TOPIC=/snappy_cam/stereo_r
            GT_FILE=$DATA_DIR/gt.txt ;;
        *) echo "unknown sequence: $1" >&2; return 1 ;;
    esac
}

# Sequences prepared under $VIO_DATA/uzhfpv (host path).
uzhfpv_seqs() {
    local d="${VIO_DATA:-$HOME/Workspace/vio_data}/uzhfpv"
    [ -d "$d" ] || return 0
    for s in "$d"/*/; do [ -f "$s/ros2/metadata.yaml" ] && basename "$s"; done
}
