# OpenLORIS-Scene (지상 로봇, 휠 오도메트리 결합 시험용)

사용자가 받아 둔 Segway 바퀴 로봇 데이터셋. 같은 장소를 서로 다른 시간에 여러 번 녹화해서, 저장한 지도로 재위치추정하는 시나리오를 그대로 시험할 수 있다. 데이터는 git 밖에 있다(`$VIO_DATA`).

## 준비

```bash
scripts/convert_openloris.sh t265
```

- 입력: `$VIO_DATA/OpenLORIS-Scene/{cafe1-1_2,home1-1_5,office1-1_7}-rosbag.tar`, `groundtruth.zip`
- 출력: `$VIO_DATA/openloris/t265/<seq>/`
  - `mav0/cam0, cam1`: T265 어안 스테레오 848×800, 30 Hz
  - `mav0/imu0`: 자이로 200 Hz 시각에 가속도(62 Hz)를 선형 보간해 합침
  - `mav0/odom0`: 휠 odom 20 Hz (base_link in base_odom, 평면 pose + v_x, w_z)
  - `gt_imu.csv`: IMU 기준 GT, EuRoC csv. VIO 평가용
  - `gt_base.txt`: base_link 기준 GT, TUM. odom 평가용
  - `calib.yaml`: camera_info의 내부 파라미터, `/tf_static`의 모든 변환, `T_imu_cam0/1`, `T_base_imu`, `T_base_cam0/1`
- 변환 도구: `tools/openloris_to_asl.py`(`--sensor d400`이면 D435i 컬러를 흑백으로 바꿔 cam0에 씀), `tools/openloris_gt.py`. 14개 변환에 약 40분(병렬 3), 결과 15 GB, 풀어 둔 bag 31 GB.

## 확인 결과 (2026-12-04)

| 시퀀스 | 영상 | GT 주기 | GT가 덮는 영상 구간 | GT 최대 공백 |
|---|---|---|---|---|
| office1-1~7 | 12~53 s | 228~240 Hz | 100% | 0.01~0.28 s |
| cafe1-1, 1-2 | 57, 90 s | 40 Hz | 100% | 0.03 s |
| home1-1~5 | 26~153 s | 9~27 Hz | 99.5~99.9% | 0.16~0.35 s |

- 휠 odom은 모든 시퀀스에서 영상 구간 전체에 있다.
- home1-2는 GT가 평균 9 Hz이고, 0.2초 넘는 공백을 모두 더하면 16초다. 짧은 간격 RPE에는 주의.
- 좌표계 점검: T265 IMU 축은 어안 카메라 축에서 z축으로 180° 돌아가 있다. 정지 상태에서 가속도 +9.83이 IMU의 y축에 나오고, `T_base_imu`가 IMU y축을 base z축(위쪽)으로 보낸다.
- 레버암: IMU는 base_link에서 0.927 m 떨어져 있다(높이 0.89 m, 수평 0.24 m). VIO 출력은 IMU pose이므로 base_link GT와 바로 비교하면 회전할 때 레버암 오차가 섞인다. `gt_imu.csv`를 쓴다.
- 카메라 높이는 0.9 m로, 로봇청소기(약 0.1 m)보다 훨씬 높다.

## 주의

- 평면 운동이라 롤·피치 움직임이 거의 없다. IMU 초기화(중력, 스케일)와 bias 관측성이 약해질 수 있으므로, 안정성 측면에서 먼저 시험할 항목이다. 휠 odom 결합의 근거이기도 하다.
- 런타임 감지기의 위치 도약·속도 임계는 플랫폼 최대 속도에 묶인 값이다(EuRoC 4~5 m/s). 지상 로봇은 휠 odom과의 불일치 검사로 바꾼다.
