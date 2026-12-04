# 
개발 계획: 임베디드 DSP용 VIO 알고리즘 (오픈 소스 기반)

---

## 0. 배경 요약

- **목표:** 단안 카메라 + IMU VIO를 on-chip SRAM이 작은(수백 KB) 벡터 DSP에서 실시간으로 실행한다.
- **참조 알고리즘:** VINS-Mono/Fusion. 윈도우 11 키프레임, frame당 feature 최대 200개.
- **목표 구조:** "매 frame은 가볍게, 무거운 결합 최적화는 키프레임에서만".
  - 매 frame 경로: 특징점 추적(KLT), pose-only 최적화, depth filter(1/d 확률 갱신)
  - 키프레임 경로: 1/d(host-target) 점 + IMU preintegration + marginalization sliding window BA
- **이미 확인된 사실:** float32 vision-only BA는 이 규모(11뷰, 약 150점, 약 1300관측)에서 double 기준과 SSE 차이 0.2% 이내다. 정밀도 때문에 double을 쓸 필요가 없다.

## 1. 공통 규칙

### 1.1 라이선스

- **core 라이브러리는 직접 작성한다.** GPL 코드(VINS-Fusion, SVO Pro, DSO/DM-VIO, OpenVINS, ORB-SLAM3 등)를 복사하거나 번역하지 않는다. GPL 프로젝트는 블랙박스 baseline으로만 실행해 비교한다.
- 허용적 라이선스(BSD/MIT/Apache, 예: Basalt)의 코드를 참고했다면 출처를 명시한다.
- 각 프로젝트의 라이선스는 직접 확인하고 보고서에 기록한다.

### 1.2 core 라이브러리 제약 (DSP 이식성)

| 항목 | 규칙 |
|---|---|
| 언어 | C++17, 예외/RTTI 없음, 헤더 의존 최소 |
| 의존성 | core 백엔드(BA, marginalization, depth filter 등)에는 Eigen/Ceres/OpenCV를 쓰지 않는다. frontend의 이미지 처리(KLT, 특징점 검출)는 OpenCV를 써도 된다(E4 참고). 도구, IO, 기준 해(reference) 쪽에서는 모두 사용해도 된다 |
| 수치 | hot path는 float32만 쓴다. double은 기준 해와 평가에만 쓴다 |
| 메모리 | hot path에서 동적 할당을 하지 않는다. 모든 작업 버퍼는 **arena allocator**에서 받는다. arena 크기(예산)는 런타임 인자다 |
| 크기 상한 | 컴파일 타임 상수: `MAX_KF=11`, `MAX_FEAT_PER_FRAME=200`, `MAX_LANDMARKS`(예: 300) |
| 레이아웃 | 벡터화하기 쉽도록 SoA를 쓴다. SIMD 폭은 파라미터 `LANES`(예: 16/32/64)로 두고, 루프는 `LANES` 단위로 패딩한다 |
| 분기 | 내부 루프에서 데이터 의존 분기를 최소화한다(마스크/select 형태 선호) |
| 계측 | phase별로 **연산 수**(mul/add, div, sqrt, 기타)와 **arena 최대 사용량**을 세는 계측 빌드 옵션을 둔다 |

phase 구분: `frontend_track`, `pose_only`, `depth_filter`, `ba_linearize`, `ba_schur`, `ba_solve`, `ba_backsub`, `ba_eval`(후보 step 비용 평가, E1에서 추가), `marginalize`, `msckf_update`(E4b), `reloc_search`, `reloc_pnp`, `pose_graph`(E7).

### 1.3 평가 공통

- **데이터:** EuRoC MAV 전체(MH_01~05, V1_01~03, V2_01~03).
  - https://docs.openvins.com/gs-datasets.html 에서 ground truth가 있는 데이터를 추가
- **정확도:** `evo`로 ATE(SE3/Sim3 정렬)와 RPE를 계산한다. 같은 데이터에서 VINS-Fusion(mono+IMU)을 baseline으로 돌린다.
  - **EuRoC GT는 OpenVINS 재추정본(`gt_openvins.csv`, `ov_data`)을 쓴다.** 원본 `mav0/state_groundtruth_estimate0`에는 신뢰할 수 없는 구간이 있다(V1_01_easy는 OpenVINS가 vicon2gt로 다시 계산했다). 원본은 데이터 폴더에 남아 있지만 어떤 평가에도 쓰지 않는다. `scripts/prepare_euroc.sh`가 받아 두고, `eval_e0.py`, `eval_segments.py`, `lib_seq.sh`, `track_bench`(GT 자이로 bias 포함)가 이 파일을 읽는다.
  - **UZH-FPV는 ATE만 쓴다.** GT 자세(orientation)는 추정치라 믿을 수 없다. GT 자세가 들어가는 지표는 UZH에서 쓰지 않는다. 회전·이동 RPE(상대 자세가 GT 자세 좌표계로 표현됨), GT 상대 자세 기반 에피폴라 오차(track_bench), GT 자세로 만든 IMU-frame 변환이 여기에 해당한다. ATE 정렬(Umeyama)은 위치만 쓰므로 괜찮다.
- **비용:** PC 실행 시간이 아니라 **phase별 연산 수와 메모리 최대 사용량**을 주 지표로 쓴다. PC 시간은 참고로만 적는다.
- **재현성:** 모든 결과는 스크립트 하나로 재생성할 수 있어야 한다. 각 결과에 commit hash와 설정을 기록한다.
- **실시간 실행 보호:** VINS 실시간 재생(ROS bag 속도) 중에는 빌드와 테스트 실행 모두 `nice -n 19`, `-j1`로 한다. 몇 초짜리 테스트도 메시지 처리 지연으로 결과를 바꿀 수 있다.
- **검증 순서:** 합성 검증은 구현의 정확성 확인용이다. 모듈의 채택 여부는 실데이터 결과로만 판단한다. 합성으로만 검증된 모듈이 쌓이면 새 구현보다 실데이터 검증을 먼저 한다(2026-12-04 리뷰, `TODO.md`).
- **지상 로봇 데이터:** OpenLORIS-Scene(T265 stereo + IMU, D435i, 휠 odom, GT; `reports/openloris.md`). 목표 제품(로봇청소기)의 평면 운동, 정지, 제자리 회전, 다중 세션 재위치추정을 평가한다.

## 2. 단계별 작업

각 단계 산출물: 코드, `reports/E<n>.md`(아래 3절 템플릿), 원시 결과 CSV.

진행 중 생긴 할 일과 단계 밖 추가 실험(예: 영상 밝기 전처리 ablation)은 [TODO.md](TODO.md)에서 관리한다.

### E0. baseline 환경

- **작업:**
  - EuRoC를 다운로드하고 `evo`를 설치한다.
  - 다음 baseline을 실행한다.
    - VINS-Fusion mono+IMU (필수)
    - Basalt VIO (필수, BSD)
    - OpenVINS mono+IMU (GPL, MSCKF 계열 비교용. E4b의 참고 기준)
    - DM-VIO (가능하면)
    - SVO Pro (가능하면)
  - VINS-Fusion 백엔드 통계를 덤프하는 패치를 만든다. 패치는 GPL 저장소 안에 두고 core로 옮기지 않는다.
    - 최적화 1회당 feature 수, 관측 수, IMU factor 수, prior 크기, 반복 수, 시간을 기록한다.
- **완료 기준:**
  - 11개 시퀀스 × baseline ATE/RPE 표.
  - VINS 윈도우 통계 분포: feature, 관측, 반복 수의 p50/p90/max.

### E1. vision-only 윈도우 BA (core)

- **작업:**
  - 상태: KF pose(SE3, 첫 KF 고정), 점마다 **역깊이 1개(host KF 기준)**.
  - 잔차: host 정규화 좌표 → target 투영 오차. 관측 하나가 host와 target pose 두 개에 걸린다.
  - 풀이: LM, 파라미터별 damping(Ceres식 `diag(JᵀJ)` 스케일링과 radius 갱신).
  - Schur:
    - 점 블록이 스칼라이므로 점 단위로 J를 계산해 S(축소 pose 시스템)와 rhs에 바로 누적한다.
    - **W(pose-점 블록)를 저장하지 않고**, back-substitution 때 다시 계산한다.
  - 축소 시스템 해법: dense LDLᵀ. 비양정이면 damping을 키워 재시도한다.
  - 입력: E0의 VINS 패치로 덤프한 윈도우(아래 형식). 덤프 간격은 20회 최적화마다 1개. `vins_mono_r4`에서 964개 생성.
  - 평가 세트: 깨끗함(초기 재투영 RMS ≤ 5 px, 카메라 뒤 점 0개) + well-posed(잔차 수 ≥ 미지수 × 2)인 762개. VINS 발산 구간에는 점이 1~3개인 윈도우가 있어 제외한다.
  - 역깊이 하한(1e-3): 초기값을 올리고, step 후 클램프하고, 하한에서 바깥으로 밀리는 점은 그 step에서 고정(active set). 기준 해에도 같은 하한을 둔다. loss 없는 잔차에서 outlier 점이 역깊이 0을 넘어가는 비물리적 해를 막기 위해 E2 항목을 앞당겼다.
  - 결과: `reports/E1.md` (주요 세트 SSE 비율 median 1.000000, max 1.0154(예외 1개), arena 27 KB, solve당 mul+add p50 7.7e6)
- **덤프 형식:** VINS 패치(`window_dump.h`, `VINS_DUMP_EVERY`, 기본 20)가 `<결과>/windows/<case>/`에 쓴다. 검증 도구는 `tools/window_dump_check.py`.
  - `meta.txt`: `num_kf num_points num_obs timestamp`
  - `kf_poses.bin`: float32 [KF][R(3×3 row-major), t(3)], world→camera. VINS 최적화 직전 상태(초기값)
  - `points.bin`: float32 [point] (host_kf, 역깊이, host 정규화 좌표 x, y). VINS가 문제에 넣는 점(관측 4개 이상)만, VINS 순서
  - `obs.bin`: 12 B 레코드 [obs] (point_idx u16, kf_idx u8, pad u8, 정규화 좌표 x, y float32). host 관측은 빼고 target 관측만
  - `vins_after.bin`: float32 [KF][12] pose + float32 [point] 역깊이. `ceres::Solve` 직후의 원시 상태(VINS의 yaw/위치 재고정 전, 초기값과 같은 gauge). VINS는 IMU, prior, Huber loss도 쓰므로 참고용
  - mono(camera 0)만. 정규화 좌표라 카메라 모델(pinhole, KB)과 무관
- **완료 기준:**
  - 기준 해(Ceres double, 같은 잔차, loss 없음, 충분한 반복) 대비 SSE 비율: median ≤ 1.001, max ≤ 1.01.
  - 역깊이 ≤ 0 또는 카메라 뒤로 간 점: 0개.
  - phase별 연산 수와 arena 최대 사용량 분포.
  - W를 저장하는 변형과 메모리/연산을 비교한다.

### E2. 실시간 정책

- **작업:**
  - 반복 상한(예: 4/8/16)과 warm start(이전 윈도우 해)를 넣는다.
  - Huber loss(IRLS 가중치)를 넣는다.
  - 역깊이 하한: E1에서 구현함. E2에서는 하한 값과 Huber의 상호작용을 본다.
  - 연산 예산(연산 수 상한)을 초과하면 조기 종료한다.
- **완료 기준:** 반복 상한별 SSE 열화 분포와 연산 수 꼬리(p99, max)를 보고하고, 권장 설정을 제시한다.
- **결과(`reports/E2.md`):** 연산 비용 모델 `ba_estimate_ops`(문제 구조만으로 반복 1회 비용을 계산, 계측 빌드와 정확히 일치하거나 상한)와 예산 조기 종료 `max_ops`, 예측 감소 종료 `model_stop`(평균 연산 −36~52%, 정확도 동일)과 거부 step 선형화 재사용 `reuse_linearization`(추가로 평균 −16~20%, 최악 −27~34%, arena 27 → 80 KB)을 넣었다. 권장 설정은 예산 10 M mul+add(주요 세트 비율 p99 ≤ 1.001), Huber 1.5 px. warm start는 덤프 초기값이 이미 VINS warm start라서 core 자체 warm start는 E3에서 본다.

### E3. IMU + marginalization (core 백엔드 완성)

- **작업:**
  - IMU preintegration(on-manifold, bias Jacobian 1차 보정)을 구현한다.
  - KF 상태를 pose + 속도 + bias(15)로 확장한다. extrinsic과 td는 고정하는 옵션부터 시작한다.
  - marginalization:
    - 가장 오래된 KF 또는 두 번째 최신 KF를 소거하는 VINS식 정책을 따른다.
    - prior는 정보 행렬 형태로 두고 FEJ를 적용한다. (5단계 결과: float32에서는 square-root 형태 + gauge 투영으로 변경)
    - host가 빠지는 점은 역깊이를 다른 KF 기준으로 재기준화한다.
  - 축소 시스템의 IMU 결합(block-tridiagonal) 구조를 활용할 수 있는지 검토한다.
  - **통합 방법:** VINS-Fusion `optimization()`의 Ceres 호출을 core 백엔드 호출로 바꿀 수 있는 어댑터를 만든다. frontend, 초기화, loop가 같은 조건에서 백엔드만 바꿔 비교한다.
- **완료 기준:** 11개 시퀀스 ATE가 VINS-Fusion 대비 +10% 이내이고, 발산하는 시퀀스가 없다. 단계별 연산 수와 메모리를 보고한다.
- **진행(1~2단계, `0beab4c`):** preintegration(`vio/imu.h`)과 IMU factor를 넣은 VI BA를 구현했고 합성 데이터 단위 테스트(`core/tests/test_imu.cpp`)를 통과했다. 고정 KF 기준 좌표 이동은 평행이동만 하도록 바꿨다.
- **남은 단계(세부는 `TODO.md` E3):**
  3. (완료, `reports/E3.md`) 윈도우 공유 bias(데이터시트 잡음에서도 float32 수렴, nv 159 → 99)와 v/bias 선소거 envelope LDLᵀ로 반복당 연산 2539k → 1232k, arena 117 → 54 KB. VI 모드 연산 모델과 `max_ops`. preintegration 샘플당 −48%.
  4. (완료, `reports/E3.md`) 정보 형태 prior + `ba_marginalize`, gauge 정합, 공유 bias random walk, 연산 모델. 연속 윈도우 합성 시뮬레이션에서 prior로 반복 16 → 4회. 소거된 KF의 host 점을 버리면(VINS식 재기준화의 이중 계산 제거) 60 s 위치 RMSE가 절반. 고유값 정리는 45배 비용에 이득 없음. float32 prior의 약한 방향 정밀도 한계는 오프라인 double 기준선으로 오차 비중을 분리한 뒤, core에서는 float32 square-root(QR) 형태를 검토한다(타깃 DSP에 fp64 벡터 유닛 없음).
  5. (권장 구성 확정, `reports/E3.md`) VINS-Fusion 어댑터로 11개 시퀀스 평가. float32 정보 형태 prior는 실데이터에서 부정치가 되고, KF0 6-DoF 고정이 정확한 prior를 망쳤다. **square-root(QR) prior + 4-DoF gauge(기준 KF yaw/위치) + prior의 gauge 방향 투영**으로 혼돈 시퀀스 발산 1/20(VINS 3/20), 소거 1회 1.09M. VINS 자체가 실행마다 ±10%, V2 계열 1/5 발산하므로 완료 기준은 "발산률 ≤ VINS, ATE가 VINS 실행 분포 안"으로 판정한다(반복 통계). 공유 bias 유지. 남은 것: V2_02 정확도, warm start와 radius 이어받기.
  6. 같은 어댑터로 비용/품질 ablation: BA 점 공간 균등 상한과 점당 관측 상한, Powell dogleg(거부 step 재분해 없음), lazy relinearization, 오래된 KF 부분 동결, 역깊이 선최적화, 후반 redescending polish와 적응형 Huber.
- **실행 계획 2단계 (초기화 품질과 재초기화, 진행 중, `reports/E3.md`):**
  - 런타임 실패 감지기를 만들었다. 규칙은 cost > 5000 × 5, solve 실패, |v| > 4 m/s × 5, 위치 도약 > 5 m/s × 3이다.
  - 감지하면 VINS `failureDetection()` 경로로 재초기화한다. 이 경로의 데드락도 고쳤다.
  - 기록된 514회 재생에서 위치 도약 규칙은 오탐 0/460, 감지 53/54였다.
  - 혼돈 셋 × 5회 실측에서 감지 3건은 모두 실제 발산이었고, 재초기화 후 복구했다.
  - 남은 것:
    - 재초기화 직후 품질 판정과 격한 구간 재초기화 보류.
    - 임계가 플랫폼 속도에 묶인 문제. 지상 로봇은 휠 odom 불일치 검사로 바꾼다.

### E4. 매 frame 경로 + 키프레임 분리

- **작업:**
  - **전처리:** 1-pass lagged LUT 밝기 평활화(`HISTLAG_S4E`, `reports/X_clahe.md`)를 기본으로 매 프레임 적용한다. 이미지 전체 undistort는 하지 않고 추적된 점 좌표만 보정한다.
  - **KLT:** 피라미드 Lucas-Kanade, 고정 패치. OpenCV(`calcOpticalFlowPyrLK`)를 그대로 쓴다. 실제 DSP 코드는 어차피 재작성하므로, core는 알고리즘 구성과 정확도를 검증하는 기준 역할에 집중한다. GFTT 또는 FAST 검출(OpenCV)은 키프레임이나 추적 점 부족 시 빈 격자 셀 ROI에서만 보충(lazy detection)한다.
  - **자이로 기반 KLT 초기값:** 직전 프레임부터 현재 프레임까지 자이로를 적분해 회전 R을 구한다. 각 점을 회전 homography `K·R·K⁻¹`로 옮긴 위치(깊이를 아는 점은 IMU 예측 pose로 재투영한 위치)에서 추적을 시작한다. 빠른 회전(UZH-FPV 같은 화면 전환)에서 추적 손실을 줄이는 것이 목적이다. 등속 외삽(VINS-Fusion 방식)과 예측 없음을 함께 비교한다.
  - **추적 손실과 실패 정책:**
    - 추적 점이 임계값 아래로 떨어지면 즉시 재검출하고, 그동안 pose는 IMU 전파로 유지한다.
    - IMU-only 구간이 일정 시간을 넘거나, 백엔드 잔차나 bias가 비정상이면 실패로 판정한다. VINS-Fusion ROS2 포트는 `failureDetection()`이 항상 false라 이 판정이 없다.
    - 실패 시 처리 (`considerations.md` 5.1절 4단계 방어 심층): (1) 키프레임 지도가 있으면 E7 중력 정렬 2-point 재위치추정을 먼저 시도하고, 성공하면 그 자세를 고정한 채 속도·bias만 다시 초기화해 이전 좌표계로 복귀, (2) 안 되면 게이트된 재초기화(격한 움직임 중 보류, 첫 solve cost 검증 후 출력 재개, 새 좌표계와 궤적 끊김을 기록).
    - 재위치추정에 넣는 중력 방향은 VIO 상태(발산했을 수 있음)가 아니라 원시 IMU(저가속 구간 가속도계, 또는 마지막 정상 상태에서 자이로만 전파)에서 구한다.
    - IMU-only 버티기는 0.5 s 안팎을 상한으로 하고, 그 이상은 휠 odom이 있을 때만 허용한다.
    - 실패 감지 횟수, IMU-only 구간 길이, 재초기화 횟수를 보고한다.
  - **pose-only GN:** 점은 고정하고, 재투영 잔차와 IMU 예측 prior로 3~5회 반복한다.
  - **depth filter (Vogiatzis & Hernández 2011, SVO 방식):**
    - seed마다 (역깊이 평균, 분산, Beta a, b)를 둔다.
    - epipolar 탐색으로 측정한 뒤 갱신한다.
    - 수렴한 seed만 백엔드에 넘긴다.
  - **키프레임 정책:** 백엔드(E3)는 키프레임에서만 실행한다. 비키프레임은 pose-only 결과를 출력한다.
  - **frontend 비용 추정:** OpenCV 내부의 반복 수와 메모리 접근은 직접 셀 수 없으므로 해석적 모델로 추정한다.
    - 연산 수: 추적한 특징점 수 × 피라미드 단계 × 반복 상한(또는 OpenCV 종료 조건) × 패치 크기당 연산.
    - 이미지 접근: 전체 이미지가 on-chip에 들어가지 않는다고 가정하고, 특징점마다 단계별 패치(+탐색 여유) 영역을 타일 단위로 환산해 로드 횟수와 바이트를 계산한다.
    - 실측이 필요해지면(예: 반복 수 분포가 비용을 좌우하는 경우) 그때 계측 가능한 얇은 자체 KLT로 바꾼다.
- **완료 기준:**
  - ATE가 E3 대비 +10% 이내.
  - 키프레임 비율을 보고한다.
  - frame당 연산 수와 이미지 바이트 접근량을 보고한다(frontend는 위 해석적 모델 추정치, 백엔드와 pose-only/depth filter는 계측값).
  - 백엔드 실행 빈도가 E3 대비 얼마나 줄었는지 보고한다.
  - KLT 초기값 방식별(예측 없음 / 등속 / 자이로) 추적 길이 분포와 ATE. UZH-FPV를 반드시 포함한다.
  - 전 시퀀스에서 발산 없음. 실패가 감지되면 재초기화나 복귀로 이어져야 한다.

- **진행 (2026-12-04, `reports/E4.md`):**
  - 구현하고 합성 검증한 모듈: 카메라 모델(radtan/KB4, 해석적 Jacobian), 자이로 회전 예측, 지연 LUT, KLT 추적기와 `track_bench`, pose-only GN, 다시점 삼각측량과 역깊이 seed, 자이로 보상 2-point RANSAC.
  - `track_bench` 실데이터 실행 완료(EuRoC 11 + UZH 5): FB 1 px가 붕괴의 주원인이고, FB 끔 + 자이로 2-point가 붕괴 1/20, LK 비용 절반이다.
  - 도입 순서 (2026-12-04 재수립, `TODO.md` 우선순위):
    1. VINS frontend에 FB 끔 / FB 끔 + 2-point를 넣어 혼돈 시퀀스에서 ATE·감지 횟수 비교 (진행 중).
    2. 1a: Health Gate + 게이트된 재초기화.
    3. 1b: 키프레임 지도 + descriptor → 재위치 우선 복구 (E7).
    4. 2단계: Active Rescue, E5 Direct 조건부 폴백 (1단계에서 남는 실패 구간 분석 후).
  - 리뷰에서 나온 보완점:
    - pose-only 연산량: 점·반복당 mul 약 240. Jacobian 고정 GN과 비교한다.
    - seed 공분산 과신: BA prior로 쓰지 못하게 코드에서 막는다.

### E4b. (비교) MSCKF식 매 frame 갱신

- **목적:** E4의 pose-only GN을 MSCKF 갱신으로 바꿨을 때 정확도, 연산, 메모리가 어떻게 달라지는지 확인한다. 그 결과로 매 frame 경로의 방식을 결정한다.
- **작업:**
  - 논문 수식(Mourikis & Roumeliotis 2007, OpenVINS 기술 문서의 유도)을 보고 직접 구현한다. OpenVINS 코드는 GPL이므로 복사하거나 번역하지 않는다. 비교할 때는 블랙박스로만 실행한다.
  - **상태:** IMU 상태(15)와 최근 N개 clone pose(6N)를 둔다. N은 E4 비키프레임 구간에 맞춘다(예: 5~11). 랜드마크는 상태에 넣지 않는다.
  - **갱신:**
    - 트랙이 끝나거나 clone이 빠질 때 점을 삼각측량하고 재투영 잔차를 선형화한다.
    - H_f의 left null space로 투영해 점 항을 소거한다(Givens 회전).
    - 측정을 QR로 압축한 뒤 EKF 갱신을 한 번 한다.
    - 이상치는 Mahalanobis(χ²) 검정으로 거른다.
  - **FEJ**를 적용해 관측 불가능한 방향(yaw, 위치)으로 정보가 잘못 생기는 것을 막는다.
  - **float32 수치 형태:** 공분산 형태와 square-root(또는 정보) 형태를 비교한다. 대칭 강제와 양정치 유지 여부를 확인한다.
  - **키프레임 BA(E3)와의 연결:** 키프레임에서 BA 결과로 필터의 상태와 공분산을 재설정하는 방식을 정한다(예: BA의 marginal 공분산으로 clone 공분산을 초기화).
  - E4와 같은 frontend(KLT), 키프레임 정책, frontend 비용 모델을 공유한다. 매 frame 갱신만 바꿔서 비교한다.
- **완료 기준:**
  - 같은 조건에서 pose-only GN 대비 ATE/RPE와 비키프레임 구간 drift.
  - frame당 연산 수의 p50/p99/max. 트랙이 한꺼번에 끝날 때 비용이 몰리는 꼬리를 따로 보고한다.
  - 상주 메모리(공분산 크기)와 arena 최대 사용량.
  - float32 공분산 형태에서 발산하거나 비양정이 된 횟수.
  - OpenVINS mono(E0 baseline)와 정확도를 참고로 비교한다.
  - 매 frame 경로로 어느 쪽을 채택할지 권고한다.

### E5. (선택) SVO식 sparse image alignment

- **작업:** inverse compositional, 4×4 패치, coarse-to-fine 6DoF 정렬로 KLT를 대체하거나 보조한다. affine 밝기 보정을 포함한다.
- **완료 기준:** KLT 대비 ATE, 연산 수, 이미지 접근량을 비교하고 채택 여부를 권고한다.

### E6. 통합 메모리 예산

- **작업:**
  - 상주 영역과 phase별 arena를 분리하고, 매 frame phase와 키프레임 phase가 같은 arena를 시분할하게 한다.
  - 예산 파라미터를 바꿔가며 sweep한다(예: 32/48/64/96/128 KB).
  - 예산을 초과하면 타일링 fallback 경로로 간다.
- **완료 기준:** 예산별 성공 여부, 정확도, 연산 수 표. 최소 동작 예산을 제시한다.
- 재위치 추정 지도(E7)는 상주 영역과 별도로, 키프레임 수에 비례하는 저장 예산으로 계산한다.

### E7. 재위치 추정과 루프 클로저 (descriptor 기반)

- **목적:** 저장된 지도 안에서 현재 위치를 다시 찾는다. 로봇청소기 같은 제품의 다음 상황에 필요하다.
  - 전원을 켰을 때 위치 찾기
  - 사람이 들어서 옮긴 경우(kidnapped robot)
  - 추적이 끊긴 뒤 이전 좌표계로 복귀(E4 실패 정책과 연결)
  - 같은 곳을 다시 지날 때 drift 제거
- **작업:**
  - **키프레임 지도:** 키프레임마다 pose, binary descriptor(BRIEF 또는 ORB, 점당 32 B), 3D 점(또는 host 역깊이)을 저장한다.
    - 키프레임 수와 키프레임당 특징점 수에 상한을 둔다. 중복 키프레임은 정리한다.
    - descriptor 계산은 키프레임에서만 한다(트래킹 손실 후 재위치 추정 프레임 예외). 매 frame 경로에는 비용을 추가하지 않는다.
    - **키포인트 구성 (KLT 3D + 보충 FAST 2D):** 기존 KLT 점(3D 있음)은 전부 descriptor를 추출하고, 장소 인식 recall과 매칭 밀도를 위해 FAST 2D 점을 보충해 총 250~500개 수준으로 유지한다. BoW 후보 검색은 전체 2D descriptor를 쓰고, 기하 검증(PnP)은 **현재 KF의 KLT 3D 점 ↔ 과거 KF의 전체 2D 점(KLT+FAST)**(또는 반대)으로 푼다.
  - **후보 검색:**
    - 키프레임 수가 작으면 전수 해밍 매칭(XOR + popcount)을 쓴다.
    - 키프레임 수가 크면 BoW(DBoW2식 어휘 트리) 또는 전역 descriptor를 쓴다. 어휘 크기는 메모리 예산 안에서 정한다.
  - **기하 검증:** 2D-3D 매칭 후 PnP RANSAC(EPnP 또는 P3P)으로 pose를 구하고, 인라이어 수와 재투영 오차로 수락 여부를 정한다.
    - (구현, `reports/E7.md`) Lambda Twist P3P(float32) + 4점 RANSAC(MSAC, 방향 벡터 오차라 fisheye 가능).
    - 최적 모델의 외곽점에서 **경쟁 가설**을 따로 탐색한다. 반복 구조나 비슷하게 생긴 다른 장소를 거르는 용도다.
    - pose-only GN으로 다듬은 뒤 수락 판정을 한다: 인라이어 수와 비율, 경쟁 가설 비율, 공분산.
    - 합성 결과: 잘못된 지도와 반복 구조에서 오수락 0.
    - **중력 고정 2점 절대 자세(4-DoF)**: IMU roll/pitch를 쓰면 샘플이 2점이다. 외곽점 80%에서 P3P보다 성공률이 높고(45 vs 31/50), RANSAC 연산은 1/8이다. 다듬은 자세가 IMU 중력과 맞는지도 검사한다. IMU 자세가 있으면 기본으로 쓴다.
  - **좌표계 정렬 및 `odom`/`map` 분리:** IMU로 중력 방향을 알기 때문에, VIO 좌표계와 지도 좌표계 사이는 4-DoF(yaw + 위치)로 정렬한다. 실시간 VIO는 점프 없는 연속 `odom` pose만 출력하고, 루프 클로저·재위치 추정 보정은 별도 4-DoF `map → odom` 변환(pose graph)으로 분리한다.
  - **지도 저장/불러오기:** 직렬화 형식을 정의해 다음 세션에서 재사용한다(multi-session).
  - **core 범위:** 해밍 매칭, PnP, pose graph는 core 규칙(float32, arena, 계측)을 따른다. descriptor 추출은 E4처럼 OpenCV를 써도 되고, 비용은 해석적 모델로 추정한다.
- **평가:**
  - EuRoC는 같은 장소를 여러 번 녹화했다(MH_01~05는 같은 기계실, V1_*와 V2_*는 각각 같은 방).
    - 한 시퀀스로 지도를 만들고, 같은 장소의 다른 시퀀스에서 임의 시점 N개를 골라 재위치 추정을 시도한다.
  - **kidnapped 시나리오:** 시퀀스 중간의 영상과 IMU를 몇 초 잘라 낸다. 복귀까지 걸린 시간과 복귀 후 정확도를 잰다.
  - **OpenLORIS 다중 세션 (제품 목표에 가장 가까움, 1순위):** 같은 장소(office, home, cafe)를 다른 시점에 녹화한 시퀀스가 있다. 한 시퀀스로 지도를 만들고 다른 시퀀스에서 재위치추정을 시도해 GT로 판정한다. 지상 로봇 시점(평면 운동)이다.
  - **baseline (블랙박스):** VINS-Fusion `loop_fusion`(FAST + BRIEF + DBoW2, 4-DoF pose graph)을 켠 조건, 가능하면 ORB-SLAM3 multi-map. 둘 다 GPL이므로 실행해서 비교만 한다.
- **완료 기준:**
  - 재위치 추정 성공률(precision/recall)과 오검출(잘못된 위치를 수락한 경우) 비율. 오검출은 0을 목표로 한다.
  - 성공 시 위치/자세 오차(GT 대비).
  - 시도당 연산 수, 키프레임당 지도 메모리, 전체 지도 크기.
  - 루프 클로저를 켰을 때 ATE 개선량. 같은 시퀀스로 E3/E4 결과와 비교한다.

### E8. 독자 VIO 파이프라인 (2026-12-04 결정, 설계 `reports/E8.md`)

- **목적:** VINS 구조(프론트엔드, 특징 관리, 초기화, ROS 실시간 재생)를 걷어내고 repo 안의 독자 파이프라인으로 바꾼다. 지도를 처음부터 1급 구조로 두고, 결정적 오프라인 재생으로 실행 간 잡음을 없앤다.
- **작업:** M1 실행기(ASL 입력, 섭동 옵션, 기존 출력 형식) → M2 프론트엔드 + 키프레임 관리(GT 자세 오라클 모드로 검증) → M3 core 백엔드 + 정지 초기화 → M4 매 프레임 pose-only + health → M5 동등성 검사 → M6 지도(근접 연관, 앵커 키프레임 단계식, 재위치 복귀, 루프, 저장).
- **완료 기준 (M5):** EuRoC 11개에서 RPE 1/5/10 m와 5 m 회전이 지금 시스템(VINS + core 기준 구성)의 실행 간 편차 안이거나 낫고, 재방문 오차가 나빠지지 않으며, 섭동 세트(시퀀스당 10회)로 잰 실패율이 지금 시스템의 재초기화율보다 높지 않다.
- **규칙:** 클린룸(VINS·OpenVINS·ORB-SLAM 코드를 옮기거나 번역하지 않음), core 규칙(float32, arena, C API) 유지, 조립 계층은 C++17, 이미지 처리만 OpenCV.

### 장기 / 병렬 확장 트랙 (세부는 `TODO.md`)

- **실내 지상 로봇(2D 주행) VIO 확장:** 6-DoF VIO 코어를 유지한 채 옵션 factor로 결합한다 — 휠 오도메트리 / 깊이(RGB-D·ToF·스테레오) factor(스케일 보강), ZUPT(정지 감지·$v=0$ soft prior·gyro bias 갱신), 평면 주행 soft prior(하드 고정 금지).
  - 데이터: OpenLORIS-Scene 변환 완료(`reports/openloris.md`). 평가 전에 센서 간 시간 동기화를 확인한다.
  - 실패 감지는 속도 상한·위치 도약 대신 휠 속도와 VIO 속도의 불일치로 한다.
  - 우선순위는 휠 odom 불일치 감지, ZUPT, 휠 odom preintegration factor 순이다.
- **로컬 매핑 병렬 트랙 (3D Projective TSDF → 2D z-band ESDF):** VIO 모션 트래킹과 깊이 기반 로컬 매핑 파이프라인을 분리한다. Voxel-centric Projective TSDF(고정 크기 voxel block 스트리밍) → 차체 높이 대역 2D 투영 → Separable 1D EDT / 2D Chamfer로 Nav2용 2D occupancy/ESDF 생성.
  - 1차 구현과 합성 검증 완료(`reports/mapping.md`).
  - 남은 것:
    - 실데이터: OpenLORIS D435i 깊이.
    - z-band를 로봇 base 기준으로 바꾸기.
    - 복셀당 나눗셈 제거.
    - VIO 재초기화·큰 자세 수정과의 연동. 분리된 파이프라인이라도 좌표계 끊김 이벤트는 받아야 한다.

## 3. 보고서 템플릿 (`reports/E<n>.md`)

```
# E<n> 제목
- commit: <hash>, 설정: <파일/인자>
- 실행 방법: <명령 1줄>
## 결과 표 (시퀀스/케이스별, p50/p90/max)
## 기준 대비 비교 (baseline, 이전 단계)
## phase별 연산 수 / arena 최대 사용량
## 실패/이상 케이스와 원인
## 결정 사항과 다음 단계 제안
## 라이선스 확인 (참조한 외부 코드)
```

## 4. DSP 이식 인터페이스 (지켜야 할 경계)

- core API는 C 호환 함수와 POD 구조체로 만든다. 예:
  - `ba_solve(const BaProblem*, BaState*, Arena*, const BaOptions*, BaReport*)`
- 모든 수치 커널은 "SoA 배열 + 길이" 형태의 순수 함수로 분리한다(사내에서 DSP intrinsic 커널로 교체한다).
  - 예: 투영과 Jacobian 배치, rank-1 Schur 누적, LDLᵀ, KLT 패치 반복.
- 커널마다 스칼라 기준 구현과 단위 테스트(기준 해 비교)를 함께 제공한다.
- 플랫폼 의존 부분(이미지 타일 로드, 시간 측정, 로그)은 콜백 인터페이스로 분리한다.

## 5. 참고 문헌 / 프로젝트

- **VINS-Mono:** Qin, Li, Shen, *VINS-Mono*, T-RO 2018. VINS-Fusion(GPL).
- **SVO:**
  - Forster et al., *SVO*, ICRA 2014.
  - *SVO: Semidirect VO for Monocular and Multicamera Systems*, T-RO 2017.
  - SVO Pro (GPL): SVO frontend + 키프레임 sliding window VIO backend.
- **DSO와 후속:**
  - Engel et al., *DSO*, TPAMI 2018.
  - von Stumberg et al., *VI-DSO*, ICRA 2018.
  - DM-VIO, RA-L 2022 (GPL).
- **Basalt:** Usenko et al., *Visual-Inertial Mapping with Non-Linear Factor Recovery*, RA-L 2020 (BSD). KLT patch flow와 역거리 landmark를 쓴다.
- **depth filter:** Vogiatzis & Hernández, *Video-based, real-time multi-view stereo*, IVC 2011.
- **역깊이 표현:** Civera, Davison, Montiel, *Inverse Depth Parametrization for Monocular SLAM*, T-RO 2008.
- **IMU preintegration:** Forster et al., *On-Manifold Preintegration*, T-RO 2017.
- **MSCKF / 필터 계열:**
  - Mourikis & Roumeliotis, *A Multi-State Constraint Kalman Filter for Vision-aided Inertial Navigation*, ICRA 2007.
  - Geneva et al., *OpenVINS: A Research Platform for Visual-Inertial Estimation*, ICRA 2020 (GPL). 기술 문서(docs.openvins.com)에 수식 유도가 있다.
  - Huang, Mourikis, Roumeliotis, *Observability-based Rules for Designing Consistent EKF SLAM Estimators*, IJRR 2010 (FEJ).
  - Li & Mourikis, *High-precision, consistent EKF-based visual-inertial odometry*, IJRR 2013 (MSCKF 2.0).
- **재위치 추정 / 루프 클로저:**
  - Calonder et al., *BRIEF: Binary Robust Independent Elementary Features*, ECCV 2010.
  - Rublee et al., *ORB: An efficient alternative to SIFT or SURF*, ICCV 2011.
  - Gálvez-López & Tardós, *Bags of Binary Words for Fast Place Recognition in Image Sequences*, T-RO 2012 (DBoW2).
  - Lepetit, Moreno-Noguer, Fua, *EPnP: An Accurate O(n) Solution to the PnP Problem*, IJCV 2009.
  - Campos et al., *ORB-SLAM3*, T-RO 2021 (GPL). multi-map 재위치 추정 참고.
- **벤치마크:** Delmerico & Scaramuzza, *A Benchmark Comparison of Monocular VIO Algorithms for Flying Robots*, ICRA 2018.
