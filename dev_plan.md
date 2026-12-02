# 외부 개발 계획: 임베디드 DSP용 VIO 알고리즘 (오픈 소스 기반)

이 문서는 **사내 대외비 자료 없이** 외부 에이전트가 수행할 작업을 정의한다. 특정 DSP 아키텍처, SDK, 내부 측정값은 포함하지 않는다. 결과물은 사내에서 DSP로 이식(porting)한다.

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
| 의존성 | core에는 Eigen/Ceres/OpenCV를 쓰지 않는다. 도구, IO, 기준 해(reference) 쪽에서는 사용해도 된다 |
| 수치 | hot path는 float32만 쓴다. double은 기준 해와 평가에만 쓴다 |
| 메모리 | hot path에서 동적 할당을 하지 않는다. 모든 작업 버퍼는 **arena allocator**에서 받는다. arena 크기(예산)는 런타임 인자다 |
| 크기 상한 | 컴파일 타임 상수: `MAX_KF=11`, `MAX_FEAT_PER_FRAME=200`, `MAX_LANDMARKS`(예: 300) |
| 레이아웃 | 벡터화하기 쉽도록 SoA를 쓴다. SIMD 폭은 파라미터 `LANES`(예: 16/32/64)로 두고, 루프는 `LANES` 단위로 패딩한다 |
| 분기 | 내부 루프에서 데이터 의존 분기를 최소화한다(마스크/select 형태 선호) |
| 계측 | phase별로 **연산 수**(mul/add, div, sqrt, 기타)와 **arena 최대 사용량**을 세는 계측 빌드 옵션을 둔다 |

phase 구분: `frontend_track`, `pose_only`, `depth_filter`, `ba_linearize`, `ba_schur`, `ba_solve`, `ba_backsub`, `marginalize`.

### 1.3 평가 공통

- **데이터:** EuRoC MAV 전체(MH_01~05, V1_01~03, V2_01~03).
- **정확도:** `evo`로 ATE(SE3/Sim3 정렬)와 RPE를 계산한다. 같은 데이터에서 VINS-Fusion(mono+IMU)을 baseline으로 돌린다.
- **비용:** PC 실행 시간이 아니라 **phase별 연산 수와 메모리 최대 사용량**을 주 지표로 쓴다. PC 시간은 참고로만 적는다.
- **재현성:** 모든 결과는 스크립트 하나로 재생성할 수 있어야 한다. 각 결과에 commit hash와 설정을 기록한다.

## 2. 단계별 작업

각 단계 산출물: 코드, `reports/E<n>.md`(아래 3절 템플릿), 원시 결과 CSV.

### E0. baseline 환경

- **작업:**
  - EuRoC를 다운로드하고 `evo`를 설치한다.
  - 다음 baseline을 실행한다.
    - VINS-Fusion mono+IMU (필수)
    - Basalt VIO (필수, BSD)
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
  - 입력: E0의 VINS 패치로 덤프한 윈도우(아래 형식). 덤프 간격은 20회 최적화마다 1개, 전체 약 300~600개 케이스.
- **덤프 형식(제안):** 케이스 디렉터리마다 다음 파일을 둔다.
  - `meta.txt`: `num_kf num_points num_obs timestamp`
  - `kf_poses.bin`: float32 [KF][R(3×3 row-major), t(3)], world→camera
  - `points.bin`: float32 [point] (host_kf, 역깊이, host 정규화 좌표 x, y)
  - `obs.bin`: [obs] (point_idx u16, kf_idx u8, 정규화 좌표 x, y float32)
  - `vins_after.bin`: VINS 최적화 직후 상태(참고용)
- **완료 기준:**
  - 기준 해(Ceres double, 같은 잔차, loss 없음, 충분한 반복) 대비 SSE 비율: median ≤ 1.001, max ≤ 1.01.
  - 역깊이 ≤ 0 또는 카메라 뒤로 간 점: 0개.
  - phase별 연산 수와 arena 최대 사용량 분포.
  - W를 저장하는 변형과 메모리/연산을 비교한다.

### E2. 실시간 정책

- **작업:**
  - 반복 상한(예: 4/8/16)과 warm start(이전 윈도우 해)를 넣는다.
  - Huber loss(IRLS 가중치)를 넣는다.
  - 역깊이 하한 클램프를 넣는다.
  - 연산 예산(연산 수 상한)을 초과하면 조기 종료한다.
- **완료 기준:** 반복 상한별 SSE 열화 분포와 연산 수 꼬리(p99, max)를 보고하고, 권장 설정을 제시한다.

### E3. IMU + marginalization (core 백엔드 완성)

- **작업:**
  - IMU preintegration(on-manifold, bias Jacobian 1차 보정)을 구현한다.
  - KF 상태를 pose + 속도 + bias(15)로 확장한다. extrinsic과 td는 고정하는 옵션부터 시작한다.
  - marginalization:
    - 가장 오래된 KF 또는 두 번째 최신 KF를 소거하는 VINS식 정책을 따른다.
    - prior는 정보 행렬 형태로 두고 FEJ를 적용한다.
    - host가 빠지는 점은 역깊이를 다른 KF 기준으로 재기준화한다.
  - 축소 시스템의 IMU 결합(block-tridiagonal) 구조를 활용할 수 있는지 검토한다.
  - **통합 방법:** VINS-Fusion `optimization()`의 Ceres 호출을 core 백엔드 호출로 바꿀 수 있는 어댑터를 만든다. frontend, 초기화, loop가 같은 조건에서 백엔드만 바꿔 비교한다.
- **완료 기준:** 11개 시퀀스 ATE가 VINS-Fusion 대비 +10% 이내이고, 발산하는 시퀀스가 없다. 단계별 연산 수와 메모리를 보고한다.

### E4. 매 frame 경로 + 키프레임 분리

- **작업:**
  - **KLT:** 피라미드 Lucas-Kanade, 고정 패치. OpenCV는 기준으로만 쓰고 core에서는 직접 구현한다. GFTT 또는 FAST 검출은 키프레임에서만 한다.
  - **pose-only GN:** 점은 고정하고, 재투영 잔차와 IMU 예측 prior로 3~5회 반복한다.
  - **depth filter (Vogiatzis & Hernández 2011, SVO 방식):**
    - seed마다 (역깊이 평균, 분산, Beta a, b)를 둔다.
    - epipolar 탐색으로 측정한 뒤 갱신한다.
    - 수렴한 seed만 백엔드에 넘긴다.
  - **키프레임 정책:** 백엔드(E3)는 키프레임에서만 실행한다. 비키프레임은 pose-only 결과를 출력한다.
  - **이미지 접근:** 전체 이미지가 on-chip에 들어가지 않는다고 가정한다. 타일 또는 패치 단위 접근 API로 감싸고, 타일 로드 횟수와 바이트를 센다.
- **완료 기준:**
  - ATE가 E3 대비 +10% 이내.
  - 키프레임 비율을 보고한다.
  - frame당 연산 수와 이미지 바이트 접근량을 보고한다.
  - 백엔드 실행 빈도가 E3 대비 얼마나 줄었는지 보고한다.

### E5. (선택) SVO식 sparse image alignment

- **작업:** inverse compositional, 4×4 패치, coarse-to-fine 6DoF 정렬로 KLT를 대체하거나 보조한다. affine 밝기 보정을 포함한다.
- **완료 기준:** KLT 대비 ATE, 연산 수, 이미지 접근량을 비교하고 채택 여부를 권고한다.

### E6. 통합 메모리 예산

- **작업:**
  - 상주 영역과 phase별 arena를 분리하고, 매 frame phase와 키프레임 phase가 같은 arena를 시분할하게 한다.
  - 예산 파라미터를 바꿔가며 sweep한다(예: 32/48/64/96/128 KB).
  - 예산을 초과하면 타일링 fallback 경로로 간다.
- **완료 기준:** 예산별 성공 여부, 정확도, 연산 수 표. 최소 동작 예산을 제시한다.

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

## 4. 사내 이식 인터페이스 (지켜야 할 경계)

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
- **벤치마크:** Delmerico & Scaramuzza, *A Benchmark Comparison of Monocular VIO Algorithms for Flying Robots*, ICRA 2018.
