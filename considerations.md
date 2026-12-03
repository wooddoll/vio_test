# 개발 고려사항 (`considerations.md`)

작성: 2026-12-03 (E4 착수 전 갱신)

이 저장소는 추후 이식 전에 사용할 **알고리즘 베이스라인 검증**이 목적이다.
E2~E3(1~2단계)에서 확인된 사항을 반영하고, **E3 잔여 ~ E7**에서 추가로 고려할 알고리즘·예산 사항을 정리한다.

---

## 1. E2 이후 남은 확인 항목 (E3 파이프라인에서 검증)
- **연속 프레임 warm start + `max_ops` 조기 종료 + 초기 radius 이어받기:** E2는 VINS warm start 덤프 기준이었다. E3 어댑터에서 core 자체 warm start로 연속 실행할 때 `max_ops` 조기 종료가 다음 프레임으로 오차를 누적시키는지(ATE 영향) 확인한다. 또한 `MH_02 #72`처럼 초기 radius `1e4`가 커서 초반 step이 연속 거부되는 경우를 줄이기 위해 이전 윈도우의 마지막 radius를 이어받는 방식도 함께 검증한다.
- **Huber 최종 채택 여부:** E2에서 클램프 감소(주요 597→531, 비정상 2850→2153)는 확인했으나 vision-only라 ATE 이득은 미측정. E3 궤적 기준으로 채택 여부를 확정한다.
- **`reuse_linearization` 기본값 및 `#69` 예외:** 거부 step 선형화 재사용(`reuse_linearization`)은 E2에서 구현·검증 완료(평균 −16~20%, 최악 −27~34%, arena `27 → 80 KB`). 기본값 활성화 여부는 E6(통합 메모리 예산)에서 결정한다. `indoor_forward_7 #69`(하한 고정 56점)의 active set/LM 모델 불일치 원인은 별도 확인한다.

## 2. float32 정밀도 취약 지점 (E3: IMU & Marginalization)
- **IMU preintegration & bias random walk:** 200 Hz 1 s 적분 자체는 float32/double 차가 작음을 확인(`0beab4c`: `dR 2.4e-7`, `dv 4.3e-6`, `dp 4e-7`). 반면 데이터시트급 작은 bias random walk(`gyr_w = 2e-6`)는 bias 정보($\sim 10^{12}$)가 preintegration 정보를 덮어 수렴을 깨므로, **윈도우 공유 bias(`nv 159 → 99`)** 또는 상대 bias 매개화를 실데이터에서 비교해 확정한다.
- **Marginalization prior (고유값 절단 & 대칭성):** `H_marg`에서 작은 고유값을 잘라 `J_prior`/`e_prior`를 만들 때, float32에서 condition number가 커지면 null-space(yaw, 위치)에 가짜 정보가 새어 들어가거나 비양정이 될 수 있다. float32 기준의 고유값 절단 임계값과 대칭 강제 정책을 검증한다.

## 3. 원점 시프트와 Marginalization prior의 정합 (E3)
- 평행이동 전용 `to_local`(회전·속도·중력 방향 유지)은 `0beab4c`에서 반영 완료.
- 3단계 FEJ prior 도입 시 **prior의 pose 선형화점도 같은 평행이동 `c_f`로 함께 이동**시켜야 잔차·Jacobian이 일치하므로, prior 정합 단위 테스트를 반드시 추가한다.

## 4. 축소 시스템 크기 증가(60×60 → ~165×165)와 구조 활용 (E3)
- 11 KF × 15상태(pose 6 + v 3 + bias 6) = **165차원**(고정 KF 제외 159)이 되면 dense `LDLᵀ` 연산이 VI BA의 ~55%를 차지하고 행렬 크기도 `101 KB`(reuse 시 `202 KB`)로 급증한다.
- 윈도우 공유 bias(`nv = 99`, `S` 39 KB, `LDLᵀ` 약 1/4) 채택 여부와 함께, **v/bias 선소거 또는 block-tridiagonal 구조 활용**을 연산량(`opcount`)과 arena 메모리 기준으로 비교해 결정한다.

## 5. 매 frame 경로 + 키프레임 분리 (E4)
- **왜곡 모델을 포함한 자이로 KLT 초기값:** 회전 homography `K·R·K⁻¹`은 정규화 평면 기준이다. 광각/어안 카메라(UZH-FPV KB4, EuRoC radtan)에서는 픽셀을 그대로 변환하면 가장자리 오차가 크므로, **`unproject → R 적용(깊이가 있으면 예측 pose 재투영) → project`(왜곡 포함)** 경로로 초기 위치를 예측해야 한다.
- **KLT outlier 제거 비용 (Forward-Backward vs 자이로 보상 2-point RANSAC):** Forward-Backward KLT는 추적 비용과 이미지 접근량을 2배로 늘린다. 자이로 회전 `R`을 알고 있을 때 회전 보상 기반 **2-point RANSAC(또는 pose-only 재투영 검정)**으로 FB 검증을 대체할 수 있는지 정확도·연산량·이미지 접근량 기준으로 비교한다.
- **Depth filter vs KLT 트랙 삼각측량:** E4는 매 프레임 KLT로 특징점을 추적한다. 별도 epipolar 패치 탐색을 수행하는 SVO식 depth filter가 **KLT 트랙 관측을 그대로 쓰는 경량 depth filter 또는 다중 뷰 삼각측량** 대비 정확도·수렴 속도·이미지 접근량에서 실제 이득이 있는지 비교한다. 어떤 방식을 쓰든 순수 회전·정지·저시차 구간에서는 seed 갱신을 보류해 깊이 오염을 막는다.
- **전처리 2단계 (지연 LUT vs 패치 정규화) & 급변 조명 대응:** `X_clahe` 1단계 권고(1패스 지연 LUT, 4×4 subsample + EMA 0.5)를 기본선으로 두고, 2단계에서 패치 정규화(평균/affine)가 전역 LUT 패스를 대체할 수 있는지 확인한다. 아울러 조명 전환·AE 점프 시 지연 LUT가 깨지지 않도록 히스토그램 평균 급변 기반 LUT 리셋 규칙을 검증한다.
- **특징점 공간 분포 · 검출기(FAST vs GFTT) · 멀티레벨 검출/추적:** 키프레임 검출 시 격자 버킷팅과 최소 거리 마스크로 특징점 쏠림을 방지하고, FAST와 GFTT의 추적 길이·ATE 차이를 비교한다. 또한 `pyr0` 단독 검출 대비 **멀티레벨 검출(`pyr0` 우선 채움 + 빈 셀만 `pyr1`/`pyr2` 보충)**을 ablation으로 검토한다. 특징점에 `level`을 저장해 KLT 종료 레벨(`L_max → level`), depth filter 분산($\times 4^l$), BA/pose-only 가중치($\times 2^{-l}$)에 반영하면, 모션 블러(UZH-FPV)·저텍스처 구간 강건성과 `pyr0` 추적 비용 절감 효과를 함께 확인할 수 있다.
- **Pose-only GN 강건성 및 비동기 BA 대비 인터페이스:** 매 프레임 pose-only GN은 랜드마크가 고정이므로 Huber loss와 outlier 제거가 필수이며, 특징점이 급감한 구간에서도 IMU 예측 prior에 안정적으로 의존하도록 가중치를 맞춘다. 또한 추후 비동기 키프레임 BA를 대비해 "최신 BA 완료 키프레임 상태 + 이후 IMU preintegration"을 기준으로 동작하도록 인터페이스를 분리해 둔다.
- **키프레임 정책 및 정지/초기화 판정:** 시차·추적 점 수·시간 간격에 따른 키프레임 비율과 백엔드 호출 빈도·ATE 트레이드오프를 측정한다. 정지 구간에서 불필요한 키프레임과 드리프트가 쌓이지 않도록 정지 판정(ZUPT 연계)을 두고, E0 OpenVINS `MH_04` 사례처럼 시작 직후 흔들림 구간에서 정적 초기화가 오작동하지 않도록 IMU 분산 기반 정지 판정과 동적 초기화 전환 조건을 명확히 한다.

## 6. Relocalization / Loop Closure의 Orientation 필터링 (E7)
- binary descriptor(BRIEF/ORB, 32 B/점) 매칭 직후에는 outlier 비율이 높아 P3P/EPnP RANSAC 반복이 급증할 수 있다.
- 키프레임 특징점에 방향각(`uint8_t`, 1 B/점)을 함께 저장해 **orientation histogram(예: 30-bin, 상위 3개 bin 유지)**으로 사전 필터링했을 때의 **RANSAC 반복 수·재위치 성공률·오검출률** 차이를 ablation으로 확인한다.
- 효과가 확실하면 이식 대상 descriptor 추출기에도 방향각 출력을 요구사항으로 반영한다.

## 7. 추가 알고리즘 아이디어 백로그 (단계별 · 장기 검토)

당장 필수 항목은 아니지만, E3~E7 진행 중 또는 장기 고도화 시 적은 비용으로 정확도·강건성·연산량 개선이 기대되는 아이디어들을 정리한다.

### 7.1 Frontend (E4 / E5)
- **Inverse Compositional(IC) KLT:** 검출(키프레임) 시점에 기준 패치의 gradient와 $H^{-1}$를 한 번만 계산해 저장해 두고, 매 프레임 반복에서는 잔차와 내적만 수행한다. KLT 연산량 절감과 함께 키프레임 기준 추적으로 프레임 간 누적 드리프트를 줄인다(큰 회전/스케일 변화 시 패치 warp 또는 2D 회전 보정 검토).
- **Zero-mean / ZNCC 패치 잔차:** 추적 패치 자체의 평균을 빼거나(또는 `a*I + b` 1차 보정) 정규화해 노출(AE) 변화 내성을 확보하고, 전역 LUT 패스를 생략할 수 있는지 E4 2단계에서 확인한다.
- **Lazy Detection (빈 셀 ROI 검출):** 매 키프레임 전체 이미지 검출 대신, 추적 점이 충분한 격자 셀은 건너뛰고 비어 있는 셀 ROI에서만 FAST를 수행해 검출 비용과 이미지 접근량을 줄인다.
- **움직임 방향 기반 경계 우선 보충:** 전진·회전 시 새 시야가 유입되는 방향의 빈 셀에 검출 우선순위를 두어 특징점 수명을 늘린다.
- **카메라 왜곡 LUT (Undistort Grid):** 광각/어안(KB4 등)의 반복적 `unproject` 대신 저해상도 격자(예: `32×24` float2 ≈ 6 KB)에 정규화 좌표를 사전 계산해 bilinear 보간으로 대체한다.

### 7.2 Backend (E3 / E6)
- **관측 수 상한 (Max Obs per Landmark / Track Subsampling):** `ba_schur` 비용이 점당 관측 수 $n$에 대해 $O(n^2)$이므로, 관측이 많은 점은 시차가 큰 대표 뷰 $k$개(예: 5~6개)만 BA에 넣어 정확도 손실 없이 Schur 비용과 tail 연산량을 줄인다.
- **Marginalization 시 저품질 특징점 사전 드롭:** 키프레임 소거 시 저시차·고잔차·역깊이 고분산 점은 marginalization Schur에서 제외해 잘못 선형화된 점이 FEJ prior를 영구 오염시키는 것을 막는다.
- **Host 자동 승격 (Best-Parallax Host):** 기존 host KF가 소거될 때 단순히 다음 KF로 넘기지 않고, 시차가 크고 화각 중앙에 가까운 KF를 새 host로 선택해 역깊이 Jacobian 조건수를 개선한다.
- **적응형 Huber $\delta$ (MAD 기반):** 고정 $\delta$ 대신 직전 프레임/반복 잔차의 중앙값(MAD)에 비례해 $\delta$를 완만히 조정해 모션 블러·진동 구간의 과도한 감쇠를 방지한다.
- **IMU 바이어스 이상치 클램프 & 가속도 포화 감지:** 강한 충격이나 저가 IMU 포화(clipping) 시 `ba`/`bg` 물리적 상한을 두고 포화 샘플 포함 IMU factor의 가중치를 낮춰 윈도우 발산을 막는다.
- **온라인 시간 오프셋($t_d$) 1차 근사 보정:** 픽셀 속도 $\dot{u}$를 이용해 관측 잔차를 $u(t) + \dot{u}\cdot t_d$로 보정하는 저비용 $t_d$ 추정 옵션을 검토한다.

### 7.3 초기화 · 실패 복구 · 실전 운용 (E4 / E7 / 장기)
- **자이로 보상 잔여 광류 기반 초기화 트리거:** 자이로 회전을 제거한 순수 평행이동 광류(translation-induced parallax)가 충분할 때만 초기화를 시도해 순수 회전 구간의 스케일 붕괴를 막는다.
- **동적 물체 사전 마스킹:** 자이로 보상 후 다수 특징점과 일관되지 않은 광류(사람·반려동물 등)를 추적 단계에서 즉시 제외하고 해당 격자 셀의 재검출을 일시 보류한다.
- **Relocalization용 경량 전역 기술자:** 대규모 BoW 어휘 트리 대신 극저해상도 정규화 썸네일(예: `16×12` SAD/L1)이나 키프레임 ORB 비트별 다수결(32 B/KF)로 1차 Top-K 후보를 필터링해 메모리와 검색 비용을 줄인다.
- **Rolling Shutter 1차 보정:** 저가 롤링 셔터 카메라 대응 시 각 특징점의 행 좌표 $y$에 비례해 IMU 각속도·선속도로 촬영 시점 포즈를 1차 선형 보간해 투영한다.
