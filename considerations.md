# 개발 고려사항 (`considerations.md`)

작성: 2026-12-03 (갱신: 2026-12-04, E3 5단계·실패 감지 완료, E4 `track_bench`·E5·E7 2-point PnP 반영)

이 저장소는 추후 이식 전에 사용할 **알고리즘 베이스라인 검증**이 목적이다.
E2~E3(1~6단계), E4(`track_bench`), E5, E7에서 확인된 사항과 코드 리뷰 결과를 반영하고, **실패 없는 추적을 위한 4단계 방어 심층(Defense-in-Depth) 전략** 및 남은 알고리즘·예산 사항을 정리한다.

---

## 1. E2 이후 남은 확인 항목 (E3 5~6단계 어댑터에서 검증)
- **연속 프레임 warm start + `max_ops` 조기 종료 + 초기 radius 이어받기:** E2는 VINS warm start 덤프 기준이었다. E3 5단계에서 `BaReport.final_radius`가 추가되었으므로, core 자체 warm start 연속 실행 시 `max_ops` 조기 종료의 오차 누적 여부와 이전 윈도우 `final_radius` 이어받기 효과를 검증한다.
- **`reuse_linearization` 보류 및 `#69` 예외:** 6단계 실데이터에서 최악 solve 연산 −16~18% 절감을 확인했으나, NaN 수정 후 재시험에서 극단적 불량 초기화(cost 19.7만) 직후 1/12 발산이 있어 **보류** 상태다. 초기화 품질 판정/재초기화 도입 후 재판정하고, VI 모드 arena 증가량과 함께 E6에서 최종 결정한다. `indoor_forward_7 #69`(하한 고정 56점)의 active set/LM 모델 불일치 원인은 별도 확인한다.

## 2. float32 정밀도 · 수치 안정성 · 메모리 정리 (E3: IMU & Marginalization)
- **IMU preintegration & 공유 bias (확정):** 200 Hz 1 s 적분 자체는 float32/double 차가 작고, 실데이터에서도 KF별 bias는 V1_03/V2_03에서 발산해 **윈도우 공유 bias(`imu_shared_bias`)**로 확정했다.
- **float32 Square-root(QR) prior 전환 (완료):** 실데이터에서 정보 형태 raw prior는 부정치가 되어 발산(`MH_01` 57 s)했고, 오프라인 double 기준선으로 prior 정밀도가 주원인임을 확인했다. 순수 float32 **Square-root(QR) prior**(`BaMargOptions.sqrt`, 소거 1.09 M/회 = 고유값 정리 18.7 M의 1/17)로 전환해 PSD를 구조적으로 보장했고, NaN marginalization 버그(`gauge_project` 잔여 `~1e-20` 열의 Householder 제곱합 언더플로 → `beta = inf`) 수정 후 혼돈 시퀀스 발산 **0/24**를 달성했다.
- **`ba_prior_bias_walk` 수치 안정화 (완료):** 정보 형태는 $S(I + S H_{bb} S)^{-1}S$, sqrt 형태는 선두 6행 QR 소거로 구현 완료.
- **코드 리뷰 개선 사항 처리 현황 (`96b4545`):**
  1. **`ba_prior_finite` `-ffast-math` 대응 (완료):** `uint32_t` 비트 복사 후 지수부 검사(`(bits & 0x7F800000u) != 0x7F800000u`)로 교체 완료.
  2. **`qr_columns` `k == 1` 하한 가드 (완료):** `k == 1`에도 `|a| <= 1e-15f` 하한을 적용해 잔여 `~1e-20` 피벗 채택 차단.
  3. **메모리 낭비 정리:**
     - `ba_marginalize` sqrt 분기의 미사용 `Hf`/`Vm` 할당(**~88 KB**) 제거 및 `ba_prior_bias_walk` 로컬 배열(**~7.5 KB**) arena 스크래치 이전 **완료**.
     - *(E6/이식 시 검토 남음)* `BaPrior`가 `H[150×150]`(90 KB)와 `R[150×150]`(90 KB)을 **이중 보관**해 `sizeof(BaPrior) ≈ 185 KB`에 달한다. 공유 bias 상한(`dim ≤ 96`) 분리 및 `R`만 보관(`ba_solve` 시작 시 arena 스크래치에 `H = R^T R` 1회 생성)하는 구조는 E6 메모리 예산 정리 시 반영한다.

## 3. 원점 시프트 · Gauge · 윈도우 소거 · 초기화 안정성 (E3)
- **평행이동 원점 시프트 & prior 정합 (완료):** `to_local` 평행이동 전용화 및 pose 블록 Jacobian 정합 완료.
- **4-DoF Gauge + Gauge 투영 (확정):** 6-DoF 고정은 roll/pitch 과구속으로 V1_02 격차와 발산을 유발했다. **4-DoF gauge(`free_gauge = 2`) + 소거 전 stacked rows gauge 투영(`gauge_project = 1`) + prior 상수 버림**을 권장 구성으로 확정했다.
  - **`ba_estimate_ops` `free_gauge` 정합 (완료, `96b4545`):** 330/336 케이스에서 정확 일치 확인.
  - **초기화 직후 격차 & 공유 bias 조기 잠김 (조사 남음):** 권장 구성의 남은 격차(V2_02 초반 20 s 오차, MH_01 +12%, V1_03 +17%) 중 V2_02는 초기화 직후 구간에 몰려 있고 조기 종료(`ftol`/`model_stop`)는 원인이 아님이 확인됐다. 초기화 직후 불량한 `ba` 추정치가 작은 공유 bias random walk(`~7e-5`)에 의해 일찍 잠기는지 확인하고, **초기화 후 첫 2~5 s 동안 bias random walk 완화(또는 초기 bias prior 완화)**를 검토한다. 또한 `marg_sqrt`의 vision Cholesky(`vision_pivot = 1e-6`)가 초기화 직후 약한 스케일 방향을 과도하게 자르는지도 함께 확인한다.
- **소거 KF의 host 점 처리 정책 (확정):** 합성 시뮬레이션과 달리 실데이터(EuRoC)에서는 host 점 버림이 크게 나빠(`MH_02 +71%`, `MH_04 +181%`) **VINS식 재기준화**로 확정했다.
- **런타임 실패 감지 + 재초기화 (`9cfaf40`, 1차 완료):** 첫 solve cost > 5000(5회 연속), solve 실패, `|v| > 4 m/s`, 위치 점프 5 m/s(3회 연속) 감지로 오프라인 **53/54 감지 · 오탐 0/460**, 혼돈 시퀀스 **3/3 복구**를 확인했다. 향후 E4/E7 통합 시 **E7 중력 정렬 2-point 재위치추정을 재초기화보다 우선 시도**하고, 격렬한 모션 중 재초기화 보류 및 첫 solve cost 검증 게이트를 결합한다.

## 4. 축소 시스템 구조와 남은 병목 (E3 6단계)
- **안정성 최우선 채택 원칙:** 혼돈 시퀀스(MH_05, V2_01~03) 반복 실행에서 발산률이 기준 구성 이하일 때만 비용 절감 옵션을 채택한다.
- **점/관측 상한 기각:** 점당 관측 상한 4개는 최악 solve 연산을 −37% 줄였으나 혼돈 시퀀스 발산이 증가(2/20)해 기각, 점 상한 100/60은 V1_02 정확도 열화(+21~35%)로 기각했다.
- **남은 비용 절감 후보:**
  - **Powell dogleg:** arena 증가 없이 거부 step 재분해를 줄이는 대안(LM 거부율 11~18%).
  - **`marg_sqrt`의 `gauge_project` 비용 절감(559k → 1091k):** 소거 전 전체 행에 투영하면 희소 행이 dense해져 QR 비용이 2배가 된다. 소거 후 남는 `R` 블록에만 투영하거나 `Q`가 0인 bias 열·행 스킵으로 절감 여부를 확인한다.
  - **초기화 판정 이후 `reuse_linearization` 재판정:** 최악 solve −16~18% 이득을 안정성 훼손 없이 가져올 수 있는지 확인한다.

## 5. 매 frame 경로 + 키프레임 분리 (E4)

### 5.1 실패 없는 추적을 위한 4단계 방어 심층(Defense-in-Depth) 전략 (기본 정책)

실사용 환경에서는 최소 연산보다 **추적이 끊기지 않고 침묵 실패(silent failure)가 발생하지 않는 신뢰성**을 최우선으로 둔다. 정상 구간에서는 가볍고 견고하게 동작하되, 위험 신호가 감지될 때만 상위 방어층을 조건부로 가동한다.

1. **1단계 — 손실 예방 (Prevent Loss, 매 프레임 상시):**
   - **전처리:** `HISTLAG_S4E` (+ 급변 조명/AE 점프 시 히스토그램 평균 기반 LUT 리셋).
   - **자이로 예측 + 피라미드 2~3단 유지:** `track_bench`(`2bb76aa`)에서 `1단 + gyro + 2-point`가 어려운 구간에서 3단과 동등했으나, 안전 최우선 정책에서는 **자이로 예측을 피라미드 축소(1단)가 아니라 빠른 수렴과 급회전·IMU 스파이크·모션 블러 대비 안전망(L2~L3 유지)**으로 사용한다.
   - **FB 제거 → 2-point RANSAC + pose-only Huber (`track_bench` 실증 완료):** FB(1 px)는 매 프레임 정상 트랙의 8.6%를 버려 붕괴 프레임(트랙 < 50)을 시퀀스당 43.6회 유발했다. FB를 끄고 **자이로 보상 2-point RANSAC**만 쓰면 붕괴가 **20배 감소(43.6→2.2회)**, 트랙 길이 1.3~1.5배, `epi > 2 px` 3.7%→0.9%, LK 비용은 절반으로 줄어든다. 에피폴라선 방향 잔여 오매칭은 pose-only Huber + 2-pass outlier 제거로 차단한다.
   - **패치 강건화:** IC-KLT 패치 Affine Warp(예측 포즈 기반 스케일·회전 보상) + 멀티레벨 검출(`pyr0` 우선 채움, 빈 셀만 `pyr1` 보충).
2. **2단계 — 능동 유지 (Maintain, 조건부):**
   - **상시 Lazy ROI 보충:** 키프레임을 기다리지 않고 추적 점 수가 안전선(예: 120~150개) 아래로 내려가면 매 프레임 빈 격자 셀 ROI에서만 즉시 FAST/GFTT 보충.
   - **놓친 랜드마크 재투영 구출 (Active Rescue):** 직전 프레임에 놓친 3D 랜드마크를 예측 포즈로 재투영해 화면 내 10~30개만 국소 KLT 1~2회로 되살려 급회전·왕복 구간 장기 트랙을 보존한다.
3. **3단계 — 단절 구간 버티기 & 이종 보완 (Coast-through / Redundancy, 비상 시):**
   - **관성 버티기(Coast-through):** 일시적 시야 가림·암전·극심한 블러 시 나쁜 영상 관측을 억지로 넣지 않고 IMU 적분으로 버티되, $O(t^2)$ 드리프트를 막기 위해 **IMU-only 상한은 ~0.5 s**로 제한한다(그 이상은 지상 로봇 휠 오도메트리가 있을 때만 허용). 버티는 동안 출력에는 **상태 플래그(정상 / IMU-only / 재초기화 중)와 공분산**을 함께 내보낸다.
   - **E5 Direct(`sparse_align`) 조건부 폴백:** 추적 점 < 50 또는 저텍스처(흰 벽·어두운 복도) 구간에서만 `sparse_align`(4×4 IC coarse-to-fine, affine 밝기 보정, 200점 기준 ~47 KB)으로 포즈를 유지한다. 정상 구간 연산 비용은 0이다.
4. **4단계 — 다중 신호 Health Gate & 안전한 복구 (Fail-safe & Recovery):**
   - **Health Gate:** BA cost·수렴 여부, 속도/위치 점프(또는 휠 오도메트리 불일치), IMU bias 상한 클램프, `ba_prior_finite`로 이상 상태를 즉시 감지해 침묵 실패를 차단한다(`pose_only` 잔차·공분산 신호는 core frontend 구현 후 추가). 신호를 추가할 때마다 오프라인 460창 오탐 재검사를 수행한다.
   - **복구 우선순위 (Pose-anchored Reinit):** 키프레임 지도와 descriptor가 준비된 상태(1b단계 이후)에서는 **E7 중력 정렬 2-point 4-DoF PnP(`vio_pnp_ransac_up`, 오수락 0, ~0.3M ops)**를 먼저 시도한다. E3 감지의 다수가 백엔드 발산($v$/bias 오염)이므로 PnP로 자세만 덮어쓰지 않고 **PnP 자세를 고정한 재초기화(좌표계 유지, $v$/bias 재추정)**로 정의한다.
   - **중력 방향 `up_c` 출처 및 6-DoF 폴백:** 발산한 VIO 상태의 roll/pitch를 쓰면 2° tilt 게이트가 정답을 거부하므로, `up_c`는 **원시 IMU**(저가속 구간 가속도계 평균, 또는 **마지막 정상 확인 시점의 `bg` 스냅샷**으로 자이로만 전파)에서 구한다. 급기동 지속 등으로 `up_c` 신뢰도가 낮을 때는 이미 구현된 **6-DoF `vio_pnp_ransac`(Lambda Twist P3P)**으로 자동 폴백해 복구 데드락을 방지한다.
   - **게이트된 안전 재초기화:** 재위치추정이 불가할 때만 재초기화하되, 격렬한 모션 중에는 보류하고 첫 solve cost가 정상 기준을 통과할 때만 출력을 재개한다. 무한 보류(livelock)를 막기 위해 최대 보류 시간·재시도 주기·상위 제어기용 타임아웃 플래그를 함께 둔다.

- **비용/메모리 트레이드오프:** FB 제거(LK −50%, 398→188 pt/frame)의 절감분이 2-point RANSAC(+80k ops)보다 크므로, 2~3단 피라미드 + 2-point RANSAC 상시 가동은 기존 FB+3단 KLT 대비 저비용(LK 기준 잠정 −25~35%, 피라미드·검출·보충을 포함한 **프레임 전체 해석 모델 비용은 `track_bench`에서 재측정**)이며 최소 1단 구성 대비 1.3~1.5배 수준이다. E5 Direct(~47 KB)와 E7 2-point PnP(~0.3M ops)는 비상 시에만 실행되고 phase 시분할로 메모리를 공유하므로 평소 부담이 없다.
- **단계별 도입 원칙 (오버엔지니어링 방지, `b0f9e13` 리뷰 반영):**
  - **1a단계 (frontend + Health Gate + 게이트된 재초기화):** 자이로 예측 + 2~3단 KLT + 2-point RANSAC(FB 끔, VINS 통합 시 기존 `rejectWithF` 대체) + 상시 Lazy ROI 보충(core frontend) + Health Gate + 게이트된 재초기화(보류 타임아웃 포함)를 먼저 통합·검증한다.
  - **1b단계 (키프레임 지도 + descriptor → 재위치 우선 복구):** KLT 3D + FAST 보충에 binary descriptor, 해밍 매칭, `vio_pnp_ransac_up`(신뢰도 부족 시 6-DoF P3P 폴백), 자세 고정 재초기화를 붙여 EuRoC kidnapped 및 OpenLORIS(시간 동기화 확인 후)에서 검증한다.
  - **2단계 (표적 보강):** 1a/1b 이후 남는 실제 실패 구간(저텍스처, 급회전 복귀 등)을 분석해 Active Rescue와 E5 Direct 조건부 폴백을 순차 추가한다.

### 5.2 세부 설계 및 ablation 항목
- **왜곡 모델을 포함한 자이로 KLT 초기값:** 회전 homography `K·R·K⁻¹`은 정규화 평면 기준이다. 광각/어안 카메라(UZH-FPV KB4, EuRoC radtan)에서는 픽셀을 그대로 변환하면 가장자리 오차가 크므로, **`unproject → R 적용(깊이가 있으면 예측 pose 재투영) → project`(왜곡 포함)** 경로로 초기 위치를 예측해야 한다.
- **KLT outlier 제거 (`track_bench` `2bb76aa` 결과 반영):** 실데이터 벤치에서 **FB 제거 + 자이로 보상 2-point RANSAC**이 FB 대비 붕괴 20배 감소·LK 비용 절반을 달성했다. 남은 확인 항목은 VIO 전체 파이프라인 통합 시 ATE·발산률 비교와 에피폴라선 방향 잔여 오매칭의 pose-only 차단 여부다.
- **Depth filter vs KLT 트랙 삼각측량:** E4는 매 프레임 KLT로 특징점을 추적한다. 별도 epipolar 패치 탐색을 수행하는 SVO식 depth filter가 **KLT 트랙 관측을 그대로 쓰는 경량 depth filter 또는 다중 뷰 삼각측량** 대비 정확도·수렴 속도·이미지 접근량에서 실제 이득이 있는지 비교한다. 어떤 방식을 쓰든 순수 회전·정지·저시차 구간에서는 seed 갱신을 보류해 깊이 오염을 막는다.
- **전처리 2단계 (지연 LUT vs 패치 정규화) & 급변 조명 대응:** `X_clahe` 1단계 권고(1패스 지연 LUT, 4×4 subsample + EMA 0.5)를 기본선으로 두고, 2단계에서 패치 정규화(평균/affine)가 전역 LUT 패스를 대체할 수 있는지 확인한다. 아울러 조명 전환·AE 점프 시 지연 LUT가 깨지지 않도록 히스토그램 평균 급변 기반 LUT 리셋 규칙을 검증한다.
- **특징점 공간 분포 · 검출기(FAST vs GFTT) · 멀티레벨 검출/추적:** 키프레임 검출 시 격자 버킷팅과 최소 거리 마스크로 특징점 쏠림을 방지하고, FAST와 GFTT의 추적 길이·ATE 차이를 비교한다. 또한 `pyr0` 단독 검출 대비 **멀티레벨 검출(`pyr0` 우선 채움 + 빈 셀만 `pyr1`/`pyr2` 보충)**을 ablation으로 검토한다. 특징점에 `level`을 저장해 KLT 종료 레벨(`L_max → level`), depth filter 분산($\times 4^l$), BA/pose-only 가중치($\times 2^{-l}$)에 반영하면, 모션 블러(UZH-FPV)·저텍스처 구간 강건성과 `pyr0` 추적 비용 절감 효과를 함께 확인할 수 있다.
- **KLT 추적 안정성(생존율) 비교 — 피라미드 스케일(2.0 vs $\sqrt{2}$) vs IC-KLT 패치 Affine Warp:** 실사용에서는 정확도보다 추적이 끊기지 않는 안정성(적정 수의 특징점 유지)이 우선이다. 피라미드 스케일 배율(`2.0` vs `√2 ≈ 1.414`, `1.2`는 비용 대비 이득이 적어 제외)과 `2.0` 피라미드 + **IC-KLT 기준 패치 Affine Warp(예측 포즈 기반 스케일·회전 동시 보상)**를 **트랙 생존율·평균 트랙 길이·실패 횟수·피라미드/추적 연산량·이미지 접근량** 기준으로 비교한다.
- **Pose-only GN 강건성 및 비동기 BA 대비 인터페이스:** 매 프레임 pose-only GN은 랜드마크가 고정이므로 Huber loss와 outlier 제거가 필수이며, 특징점이 급감한 구간에서도 IMU 예측 prior에 안정적으로 의존하도록 가중치를 맞춘다. 또한 추후 비동기 키프레임 BA를 대비해 "최신 BA 완료 키프레임 상태 + 이후 IMU preintegration"을 기준으로 동작하도록 인터페이스를 분리해 둔다.
- **키프레임 정책 및 정지/초기화 판정:** 시차·추적 점 수·시간 간격에 따른 키프레임 비율과 백엔드 호출 빈도·ATE 트레이드오프를 측정한다. 정지 구간에서 불필요한 키프레임과 드리프트가 쌓이지 않도록 정지 판정(ZUPT 연계)을 두고, E0 OpenVINS `MH_04` 사례처럼 시작 직후 흔들림 구간에서 정적 초기화가 오작동하지 않도록 IMU 분산 기반 정지 판정과 동적 초기화 전환 조건을 명확히 한다.
- **E4b Hybrid MSCKF + 소수 SLAM 랜드마크 (Google Tango / OC-MSCKF 참고):** E4b에서 MSCKF를 비교할 때 순수 MSCKF뿐만 아니라 장기 트랙 10~20개만 상태에 유지하는 **Hybrid MSCKF(MSCKF + SLAM features)**를 함께 평가한다. 특히 Square-root(QR) 형태와 OC/FEJ를 결합하면 정지·저속·왕복 구간 드리프트 억제와 float32 수치 안정성($\kappa^2 \to \kappa$)을 동시에 검증할 수 있다.

## 6. Relocalization / Loop Closure 설계 및 Orientation 필터링 (E7)
- **중력 정렬 2-point 4-DoF PnP 기본 채택 (`70a1fd4`, `reports/E7.md`):** IMU 자세(중력 방향)가 있을 때는 Lambda Twist P3P(4점 샘플, 1.32M mul) 대신 **중력 고정 2-point 절대 자세(`vio_p2p_up` / `vio_pnp_ransac_up`)**를 기본으로 사용한다. RANSAC 연산 **1/8(168k mul)**, 외곽점 80%에서 성공률 **45/50**(P3P 31/50), 오차 1.9 mm(vs 4.5 mm), 오수락 **0**을 확인했다. 가설 생성 시 자세 오차 $2\sigma$ 완화 + 다듬기 후 IMU 중력 $2^\circ$ 초과 시 거부 규칙을 유지하며, 5.1절 4단계 추적 실패 복구 시 재초기화보다 우선 시도한다.
- **Orientation histogram 사전 필터링:** binary descriptor(BRIEF/ORB, 32 B/점) 매칭 직후에는 outlier 비율이 높아 PnP RANSAC 반복이 급증할 수 있다. 키프레임 특징점에 방향각(`uint8_t`, 1 B/점)을 함께 저장해 **orientation histogram(예: 30-bin, 상위 3개 bin 유지)**으로 사전 필터링했을 때의 **RANSAC 반복 수·재위치 성공률·오검출률** 차이를 ablation으로 확인한다. 효과가 확실하면 이식 대상 descriptor 추출기에도 방향각 출력을 요구사항으로 반영한다.
- **`odom` vs `map` 좌표계 분리 (Google Tango `START_OF_SERVICE` / `AREA_DESCRIPTION` 참고):** 재위치 추정이나 루프 클로저 발생 시 실시간 VIO 상태(`odom → base_link`)를 강제로 점프시키지 않고, 연속적인 로컬 궤적은 유지한 채 보정량만 별도 4-DoF 변환(`map → odom`)으로 출력한다(ROS2/Nav2 표준과 정합).
- **ADF식 경량 multi-session 지도 직렬화:** 키프레임 원본 이미지는 버리고 `(pose, binary descriptor, 3D 점, 경량 전역 기술자/covisibility)`만 압축 직렬화해 다음 세션 재위치 추정에 재사용한다.

## 7. 추가 알고리즘 아이디어 백로그 (단계별 · 장기 검토)

당장 필수 항목은 아니지만, E3~E7 진행 중 또는 장기 고도화 시 적은 비용으로 정확도·강건성·연산량 개선이 기대되는 아이디어들을 정리한다.

### 7.1 Frontend (E4 / E5)
- **Inverse Compositional(IC) KLT:** 검출(키프레임) 시점에 기준 패치의 gradient와 $H^{-1}$를 한 번만 계산해 저장해 두고, 매 프레임 반복에서는 잔차와 내적만 수행한다. KLT 연산량 절감과 함께 키프레임 기준 추적으로 프레임 간 누적 드리프트를 줄인다(큰 회전/스케일 변화 시 패치 warp 또는 2D 회전 보정 검토).
- **피라미드 레벨별 차등 KLT 패치 크기:** `pyr0`만 $7\times7$(또는 $9\times9$)을 쓰고 상위 레벨(`pyr2` 이상)은 $5\times5$ 패치로 줄여 탐색 범위는 유지하면서 상위 단계 연산과 메모리 접근을 절감한다.
- **키프레임 신규 FAST 코너 Sub-pixel 정밀화:** 새로 검출된 정수 픽셀 FAST 코너에만 3×3 2차 포물면 피팅(또는 gradient sub-pixel 1~2회)을 적용해 host 관측 양자화 오차(±0.5 px)를 줄이고 초기 삼각측량 정밀도를 높인다.
- **놓친 랜드마크 재투영 구출 (Local Map Re-tracking / Active Rescue):** KLT에서 놓친 3D 랜드마크를 바로 버리지 않고 예측 포즈로 재투영해 화면 안에 들어온 10~30개만 국소 IC-KLT 1~2회로 되살린다. 왕복·회전 복귀 구간에서 장기 트랙을 유지해 루프 클로저 없이도 드리프트를 줄인다.
- **Zero-mean / ZNCC 패치 잔차:** 추적 패치 자체의 평균을 빼거나(또는 `a*I + b` 1차 보정) 정규화해 노출(AE) 변화 내성을 확보하고, 전역 LUT 패스를 생략할 수 있는지 E4 2단계에서 확인한다.
- **카메라 노출 시간(Exposure Time) 메타데이터 선형 보정:** 드라이버에서 프레임별 노출 시간 $t_{\text{exp}}$·게인을 얻을 수 있으면 패치 비교 시 $I_2 \cdot (t_{\text{exp},1}/t_{\text{exp},2})$로 선형 보정해 AE 점프에 의한 KLT 끊김을 줄인다.
- **Lazy Detection (빈 셀 ROI 검출):** 매 키프레임 전체 이미지 검출 대신, 추적 점이 충분한 격자 셀은 건너뛰고 비어 있는 셀 ROI에서만 FAST를 수행해 검출 비용과 이미지 접근량을 줄인다.
- **움직임 방향 기반 경계 우선 보충:** 전진·회전 시 새 시야가 유입되는 방향의 빈 셀에 검출 우선순위를 두어 특징점 수명을 늘린다.
- **카메라 왜곡 LUT (Undistort Grid):** 광각/어안(KB4 등)의 반복적 `unproject` 대신 저해상도 격자(예: `32×24` float2 ≈ 6 KB)에 정규화 좌표를 사전 계산해 bilinear 보간으로 대체한다.

### 7.2 Backend (E3 / E6)
- **관측 수 상한 (Max Obs per Landmark / Track Subsampling):** `ba_schur` 비용이 점당 관측 수 $n$에 대해 $O(n^2)$이므로, 관측이 많은 점은 시차가 큰 대표 뷰 $k$개(예: 5~6개)만 BA에 넣어 정확도 손실 없이 Schur 비용과 tail 연산량을 줄인다.
- **BA 투입 랜드마크 공간 균등 상한 (Spatial Capping):** 200개를 추적하더라도 BA에는 격자별 균등 분포 + 장기 트랙·고시차 우선으로 100~120개만 투입해 정확도 손실 없이 `ba_linearize`/`ba_schur` 비용을 ~40% 절감한다.
- **오래된 KF 부분 동결 (Partial Pose Freeze):** 11-KF 윈도우 앞쪽의 변화량이 미미한 오래된 KF 3~4개를 고정(관측 제약은 유지, 변수에서만 제외)해 축소 시스템 차원 $n_v$와 `LDLᵀ`($O(n^3)$)·`ba_schur` 비용을 줄인다.
- **Joint BA 직전 1D 역깊이 선최적화 (Depth-only Pre-polish):** 포즈를 고정한 채 점별 스칼라 1D GN을 2~3회 먼저 수행해 초기 역깊이 오차를 줄이고 Joint BA 수렴 반복 수를 1~2회 단축한다.
- **Preintegration 재적분 시 9×9 공분산 재사용:** 바이어스 임계값 초과로 재적분할 때 상태(`dR, dv, dp`)와 bias Jacobian만 다시 적분하고 기존 `cov`/`Linv`를 재사용해 재적분 연산을 절반 이하로 줄인다.
- **후반 1~2회 Redescending M-estimator(Cauchy/Tukey) 또는 Outlier 제거 후 Polish:** Huber loss의 잔여 outlier 편향을 없애기 위해 수렴 직전 마지막 1~2회만 Cauchy/Tukey 가중치로 전환하거나 $3\sigma$ 초과 관측 제거 후 1회 polish를 수행한다.
- **원거리 점(저시차)의 Bearing-only(회전 전용) 활용:** 시차각 임계값(예: $< 1^\circ$) 미만인 원거리 점은 역깊이를 고정($\rho = 0$ 또는 소상수)해 회전 구속에만 활용해 하한 클램프·조건수 악화를 막고 yaw/pitch 안정성을 높인다.
- **Marginalization 시 저품질 특징점 사전 드롭:** 키프레임 소거 시 저시차·고잔차·역깊이 고분산 점은 marginalization Schur에서 제외해 잘못 선형화된 점이 FEJ prior를 영구 오염시키는 것을 막는다.
- **Host 자동 승격 (Best-Parallax Host):** 기존 host KF가 소거될 때 단순히 다음 KF로 넘기지 않고, 시차가 크고 화각 중앙에 가까운 KF를 새 host로 선택해 역깊이 Jacobian 조건수를 개선한다.
- **적응형 Huber $\delta$ (MAD 기반):** 고정 $\delta$ 대신 직전 프레임/반복 잔차의 중앙값(MAD)에 비례해 $\delta$를 완만히 조정해 모션 블러·진동 구간의 과도한 감쇠를 방지한다.
- **비가속 구간 중력 방향 Soft Prior:** 가속도 크기가 중력과 거의 같은 구간($\big|\|a\| - g\big| < \epsilon$)에서 약한 tilt prior를 걸어 저속·정지 시 roll/pitch 드리프트와 `ba_z`–중력 공선성을 억제한다.
- **IMU 바이어스 이상치 클램프 & 가속도 포화 감지:** 강한 충격이나 저가 IMU 포화(clipping) 시 `ba`/`bg` 물리적 상한을 두고 포화 샘플 포함 IMU factor의 가중치를 낮춰 윈도우 발산을 막는다.
- **온라인 시간 오프셋($t_d$) 1차 근사 보정:** 픽셀 속도 $\dot{u}$를 이용해 관측 잔차를 $u(t) + \dot{u}\cdot t_d$로 보정하는 저비용 $t_d$ 추정 옵션을 검토한다.

### 7.3 초기화 · 실패 복구 · 실전 운용 (E4 / E7 / 장기)
- **자이로 보상 잔여 광류 기반 초기화 트리거:** 자이로 회전을 제거한 순수 평행이동 광류(translation-induced parallax)가 충분할 때만 초기화를 시도해 순수 회전 구간의 스케일 붕괴를 막는다.
- **동적 물체 사전 마스킹:** 자이로 보상 후 다수 특징점과 일관되지 않은 광류(사람·반려동물 등)를 추적 단계에서 즉시 제외하고 해당 격자 셀의 재검출을 일시 보류한다.
- **Relocalization용 경량 전역 기술자:** 대규모 BoW 어휘 트리 대신 극저해상도 정규화 썸네일(예: `16×12` SAD/L1)이나 키프레임 ORB 비트별 다수결(32 B/KF)로 1차 Top-K 후보를 필터링해 메모리와 검색 비용을 줄인다.
- **Sparse Stereo 착탈식 확장 (옵션):** 스테레오 카메라가 있을 때 `BaState`(`nv=99`)·prior·솔버 구조 변경 없이 `BaProblem.obs_cam`(`NULL` = 단안)과 고정 `(R_rl, t_rl)`만 추가해 켜고 끌 수 있다. 동일 KF 좌–우 관측은 포즈에 무관해 `V_p`(1×1)에만 기여하며, 첫 KF부터 즉시 metric 스케일을 확정해 단안 초기화 실패·등속 주행 스케일 표류를 차단한다. (Dense Stereo는 DSP 비용·무늬 없는 벽 한계로 로컬 매핑용으로는 제외.)
- **Rolling Shutter 1차 보정:** 저가 롤링 셔터 카메라 대응 시 각 특징점의 행 좌표 $y$에 비례해 IMU 각속도·선속도로 촬영 시점 포즈를 1차 선형 보간해 투영한다.
