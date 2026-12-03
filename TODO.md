# TODO

dev_plan.md 단계 진행 중에 생긴 할 일과 추가 실험. 끝난 항목은 `[x]`로 표시하고 결과 위치를 적는다.

## E0 baseline

- [x] 전체 실행: VINS mono(통계 패치), OpenVINS mono, Basalt × EuRoC 11 + UZH-FPV 5 (indoor_forward_5/6/7/9/10) (`scripts/run_e0.sh`, 2026-12-03 완료, 로그는 git 제외)
- [x] ATE/RPE 표 (`results/E0/ate_rpe.md`)와 VINS 윈도우 통계 분포 (`results/E0/vins_mono/stats_summary.md`)
- [x] VINS 실행 간 변동: 같은 빌드 4회(`vins_mono`, `_r2`~`_r4`). 쉬운 시퀀스는 결정적, MH_05 0.27~4.4 m, V2_01/V2_02/V2_03 각 1/4 발산, indoor_forward_6 3/4 발산(`reports/E0.md`)
- [x] `reports/E0.md` 작성 (dev_plan 3절 템플릿)
- [x] E1 입력용 윈도우 덤프를 VINS 패치에 추가(`window_dump.h`, `VINS_DUMP_EVERY`, 검증 `tools/window_dump_check.py`). V1_01 시험 70케이스 정상
- [x] 전체 시퀀스 윈도우 덤프 생성: `vins_mono_r4`, 964케이스(깨끗한 769개), 검사 결과 `results/E0/vins_mono_r4/window_dump_check.csv`
- [ ] indoor_forward_6 재현 발산 분석(r2, r3가 같은 값 197 m로 발산)
- [x] OpenVINS mono EuRoC 발산: 원인은 IMU 구독 QoS(best effort, 깊이 5)로 인한 IMU 메시지 약 25% 손실. 한 줄 QoS 수정 후 재실행 완료(`reports/E0.md` 이상 케이스 1, `results/E0_ovdebug/`)
- [ ] OpenVINS MH_04: 시작 직후 손으로 움직이는 구간에서 정적 초기화가 잘못 걸려 발산(stereo, 동적 초기화도 발산). 14 s 늦게 시작하면 0.167 m. E3 자체 초기화의 정지 판정 설계에 반영
- [ ] Basalt UZH scale 오차(Sim3 scale 1.01~1.12): kb4 변환과 stereo baseline, `euroc_config.json`을 UZH에 그대로 쓴 영향 확인
- [ ] UZH-FPV에서 화면 전환 구간 분석: `vins_stats.csv`의 feature 수 급감 구간과 ATE 오차 구간을 겹쳐 보고, VINS(등속 예측, 실패 감지 없음), OpenVINS, Basalt를 비교
- [ ] (가능하면) DM-VIO, SVO Pro baseline

## E1/E2 core BA

- [x] E1 vision-only 윈도우 BA(core) + Ceres 기준 해 + 연산 수 계측 (`reports/E1.md`)
- [ ] indoor_forward_7 #69(VINS가 scale을 잃은 윈도우, 역깊이 하한에 붙은 점 56개): SSE 비율 1.0154에서 radius underflow. 하한에 붙은 점이 많을 때 LM 모델이 맞지 않는 원인 확인(active set 판정, float32 정밀도)
- [x] (E2) 반복 상한 4/8/16/50, Huber(IRLS), 연산 비용 모델(정확, 상한) + 연산 예산 조기 종료, 예측 감소 종료(`model_stop`) (`reports/E2.md`). 권장: 예산 10 M mul+add, Huber 1.5 px
- [ ] (E3) core 자신의 이전 해로 시작하는 warm start 측정(윈도우를 이어서 푸는 파이프라인 필요)
- [x] (E2) 거부된 step에서 선형화 재사용(`reuse_linearization`, 평균 −16~20%, 최악 −27~34%, arena 80 KB). 기본값은 타겟 메모리 배치(E6)에서 결정
- [x] (E3, considerations 3) 고정 KF 기준 좌표 이동(`to_local`)을 평행이동만 하도록 변경(회전 유지, IMU 중력 방향 보존). vision-only 주요 세트 결과 불변, not-clean 세트는 혼돈적으로 흔들림(none 최대 비율 21 → 35)
- [ ] (E3) FEJ prior가 들어오면 prior 정합 단위 테스트 추가
- [ ] (E3) 초기 radius를 이전 윈도우의 마지막 radius로 이어받기(MH_02 #72처럼 처음 몇 step이 모두 거부되는 경우)
- [ ] (E2/E3) Schur 누적 비용 절감: 현재 solve 연산의 60%. 점마다 (관측 수 + 1)²/2개 6×6 블록 rank-1 갱신

## E3 core IMU + marginalization

- [x] 1단계: IMU preintegration(`vio/imu.h`, Forster error-state + midpoint 회전, bias 1차 Jacobian, 9×9 공분산 whitening). 200 Hz 1 s에서 float−double 차 dR 2.4e-7, dv 4.3e-6, dp 4e-7. 샘플당 mul 1740 + add 1561
- [x] 2단계: IMU factor를 넣은 VI BA(KF당 pose 6 + v/ba/bg 9, `BaProblem.imu`, `vision_weight`). 합성 11 KF 2.5 s: 잡음 없으면 정확히 복원, 1 px + IMU 잡음에서 10회 반복, 최종 cost가 참값 cost보다 낮음(pos 8 mm, rot 3 mrad, vel 3 cm/s). nv 159에서 반복당 약 2.5 M mul+add, solve(LDLᵀ)가 55%
- [ ] float32에서 bias random walk가 데이터시트 값(gyr_w 2e-6)이면 bias 정보(~1e12)가 preintegration 정보를 덮어 잡음 없이도 수렴하지 않음(VINS 설정값 acc_w 1e-3, gyr_w 1e-4는 정상). 후보: 윈도우 공유 bias(nv 159 → 99, solve 비용 약 1/4) 또는 상대 bias 매개화. 실데이터(E3 어댑터)에서 결정
- [ ] 3단계: marginalization(가장 오래된 KF / 두 번째 최신 KF), FEJ prior, float에서 고유값 절단, host 재기준화
- [ ] VI 모드 연산 비용 모델(`ba_estimate_ops`)과 `max_ops` 지원(지금은 IMU와 함께 쓰면 거부)
- [ ] 축소 시스템에서 v/bias 블록 구조 활용(block-tridiagonal 또는 v/bias 선소거) 검토
- [ ] VINS-Fusion 어댑터(로컬 GPL 브랜치에서만, 저장소에 넣지 않음)로 11개 시퀀스 비교

## E4 frontend (dev_plan E4에 반영됨)

- [ ] 자이로 기반 KLT 초기값(회전 homography `K·R·K⁻¹`, 깊이를 아는 점은 IMU 예측 pose로 재투영)을 구현하고, 예측 없음 / 등속 외삽과 비교 (UZH-FPV 필수)
- [ ] 추적 손실과 실패 정책: 재검출, IMU-only 유지 시간 상한, 실패 판정(잔차, bias, IMU-only 구간 길이), 재초기화. 실패 횟수와 IMU-only 구간 길이 보고

## 추가 실험

### 영상 밝기 전처리 ablation (CLAHE vs 전역 평활화 vs 패치 정규화)

- **질문:** 매 프레임 CLAHE(DSP 라이브러리에 있음)를 적용하면 추적 안정성과 정확도가 나아지는가? 이미지 접근 비용만큼의 가치가 있는가?
- **배경:**
  - VINS-Mono는 CLAHE를 매 프레임 켬(clip 3.0, 8×8). VINS-Fusion ROS2 포트는 같은 코드를 꺼 둠.
  - OpenVINS는 `histogram_method: NONE / HISTOGRAM / CLAHE` 옵션이 있고, 기본값은 HISTOGRAM.
  - Basalt는 평활화 없이 패치를 평균 밝기로 정규화해서 추적.
  - CLAHE는 타일별 매핑이 프레임마다 바뀌어 KLT의 밝기 불변 가정을 깰 수 있다. 전체 이미지를 두 번 읽어야 해서, on-chip 제약에서 이미지 접근 비용이 매 프레임 추가된다.
- [x] **1단계 (블랙박스, E0 직후):** OpenVINS mono로 `NONE` / `HISTOGRAM` / `CLAHE` 비교. → `reports/X_clahe.md`: 정규화 없음은 기하평균 1.30배 나쁨(V1_03에서 7배), CLAHE ≈ 전역 평활화(0.98배). 특징점 수는 블랙박스 로그에 없어서 2단계에서 측정. 지연 LUT(이전 프레임 히스토그램, 4×4 subsample, EMA 0.5)는 HISTOGRAM과 구분 안 됨(기하평균 1.02배) → E4 기본값은 1패스 전역 정규화로 시작
  - 시퀀스: EuRoC MH_04, MH_05, V1_03, V2_03(어둡거나 빠른 구간) + UZH-FPV 3개.
  - 지표: ATE, 추적 특징점 수, 실패/재초기화 여부.
  - 실행마다 결과가 흔들리므로 조건당 2~3회 반복한다.
- **2단계 (E4, 자체 frontend):** 아래 네 가지와 기준선(1패스 지연 LUT 전역 평활화)을 비교한다. 급격한 밝기 변화(조명 전환, AE 점프)와 LUT 리셋 규칙도 본다.
  - 원본
  - CLAHE 매 프레임
  - CLAHE는 키프레임 검출에만 적용
  - 원본 추적 + 패치 정규화(평균 정규화 또는 affine gain/bias, E5와 연결)
- **완료 기준:** 조건별 ATE, 추적 길이 분포, frame당 이미지 접근량(해석적 모델)을 비교하고, frontend 전처리 방식을 권고한다.

### descriptor 기반 재위치 추정 (relocalization) → dev_plan E7

- **왜 필요한가:** 로봇청소기 같은 제품에서 매우 중요하다.
  - 전원을 켰을 때, 저장된 지도 안에서 현재 위치를 찾아야 한다.
  - 사람이 들어서 옮긴 뒤(kidnapped robot), 또는 추적이 끊긴 뒤에 이전 좌표계로 복귀해야 한다.
  - 같은 방을 다시 지날 때 루프를 닫아 drift를 지워야 한다.
  - KLT만으로는 한 번 끊긴 추적을 이전 지도에 다시 붙일 수 없다.
- **구성 요소:**
  - 키프레임마다 binary descriptor(BRIEF/ORB, 점당 32 B)와 3D 점을 저장한다. 특징점 수와 키프레임 수 상한으로 메모리를 제한한다.
  - 후보 검색: 키프레임 수가 적으면 전수 해밍 매칭, 많으면 BoW(DBoW2식) 또는 전역 descriptor를 쓴다. 해밍 거리는 XOR + popcount라 DSP에 잘 맞는다.
  - 기하 검증: 2D-3D 매칭 + PnP RANSAC, 인라이어 수 임계값.
  - 복귀: VIO 좌표계와 지도 좌표계 사이의 4-DoF 변환(yaw + 위치, 중력 방향은 IMU로 고정)을 추정하고, 필요하면 pose graph를 최적화한다.
  - 지도 저장/불러오기: 다음 세션에서 재사용한다(multi-session).
- **평가 방법:**
  - EuRoC는 같은 장소를 여러 번 녹화했다(MH_01~05는 같은 기계실, V1_*와 V2_*는 각각 같은 방). 한 시퀀스(예: MH_01)로 지도를 만들고, 다른 시퀀스의 임의 시점에서 재위치 추정을 시도한다.
  - 지표: 재위치 성공률, 위치/자세 오차(GT 대비), 시도당 연산 수, 지도 메모리(키프레임당 바이트).
  - kidnapped 시나리오: 시퀀스 중간에 영상과 IMU를 몇 초 잘라 내고, 복귀까지 걸린 시간과 정확도를 잰다.
- **baseline (블랙박스):** VINS-Fusion `loop_fusion`(FAST + BRIEF + DBoW2, pose graph). E0에서는 끄고 돌렸으므로 켠 조건을 추가한다. ORB-SLAM3(GPL)의 multi-map 재위치 추정도 참고 대상이다.
- **dev_plan 연결:** dev_plan E7(재위치 추정과 루프 클로저)로 올림(2026-12-03). 아래 baseline 실행은 E7 착수 전에 해 둔다.

### 병행 트랙: 로컬 매핑 (3D Projective TSDF → 2D z-band ESDF)

VIO 코어와 인터페이스가 `(pose, depth) → 2D ESDF / costmap`으로 분리되므로 E3~E7과 독립적으로 병행 프로토타이핑 가능.

- **목표:** ROS2 Nav2(장애물 회피·경로 계획)에 직접 넘길 수 있는 저메모리·규칙적 메모리 접근 기반 로컬 TSDF/ESDF 알고리즘 검증.
- **구성:**
  - **1단계 (3D Voxel-centric Projective TSDF):** 고정 크기 voxel block(`8×8×8` 또는 `16×16×16`) 단위로 depth 프레임 투영 및 truncated SDF 가중 평균 누적.
  - **2단계 (2D z-band 투영 + 2D ESDF):** 로봇 차체 높이 대역($z \in [z_{\min}, z_{\max}]$)을 2D occupancy 격자(예: `128×128`, 5 cm 해상도 = 6.4 m × 6.4 m)로 투영한 뒤 Separable 1D EDT(Felzenszwalb-Huttenlocher) 또는 2D Chamfer/Fast Sweeping으로 2D ESDF 산출.
  - **3D ESDF 확장(필요 시):** 우선순위 큐 기반 Wavefront 대신 3D Chamfer/Fast Sweeping 또는 3-pass Separable 1D EDT 비교.
- **할 일:**
  - [ ] 공개 RGB-D 데이터셋(TUM RGB-D / ICL-NUIM 등, GT pose 사용)으로 Projective TSDF → 2D z-band ESDF 프로토타입 작성
  - [ ] 2D EDT(정확) vs 2D Chamfer/Fast Sweeping(근사) 거리 오차·연산 수·작업 메모리 비교
  - [ ] block 크기(`8³` vs `16³`) 및 truncation 거리/해상도별 메모리·정확도 트레이드오프 측정

### 실내 지상 로봇 VIO 확장 (E3/E4 이후 옵션 트랙)

일반 6-DoF 3D VIO 코어(E3~E7)를 유지하되, 실내 지상 로봇(등속 직진·정지·제자리 회전이 많은 환경)을 위한 선택적 factor와 보조 모듈을 붙인다. (자이로 기반 KLT는 E4, 재위치 추정은 E7에서 선행)

- **배경:** 지상 주행은 가속도 여기가 부족해 단안+IMU 스케일이 표류하기 쉽고, 문턱·경사로·진동 때문에 3-DoF 하드 고정은 위험하다.
- **할 일:**
  - [ ] 실내 지상 로봇 벤치마크 데이터셋 선정(예: OpenLORIS-Scene 등 wheel odom / RGB-D / IMU 포함 시퀀스)
  - [ ] E3 최적화기에 옵션 factor 확장점 반영: **ZUPT**(정지 시 $v=0$ soft prior + 키프레임/BA 중단), **평면 주행 soft prior**(z/roll/pitch 약한 공분산), **wheel odom preintegration factor**, **depth factor**
  - [ ] 단안+IMU 기본선 대비 옵션 factor 조합별 ATE·스케일 오차·연산량 변화 비교

## 정리/결정 대기

- [x] `docker/`, `scripts/`, `tools/` 커밋. `configs/`는 생성물(VINS 설정은 GPL 템플릿 파생)이라 제외
- [x] `results/`: 궤적, `vins_stats.csv`, 요약 표만 커밋. 로그, 설정 복사본, `vio.csv`, Basalt `stats_*.ubjson` 등은 `.gitignore`
