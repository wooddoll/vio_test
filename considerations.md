# 개발 고려사항 (`considerations.md`)

작성: 2026-12-03 (E3 4단계 완료 후 갱신)

이 저장소는 추후 이식 전에 사용할 **알고리즘 베이스라인 검증**이 목적이다.
E2~E3(1~4단계)에서 확인된 사항을 반영하고, **E3 5~6단계 ~ E7**에서 추가로 고려할 알고리즘·예산 사항을 정리한다.

---

## 1. E2 이후 남은 확인 항목 (E3 5~6단계 어댑터에서 검증)
- **연속 프레임 warm start + `max_ops` 조기 종료 + 초기 radius 이어받기:** E2는 VINS warm start 덤프 기준이었다. E3 5단계 어댑터에서 core 자체 warm start로 연속 실행할 때 `max_ops` 조기 종료가 다음 프레임으로 오차를 누적시키는지(ATE 영향) 확인한다. 또한 `MH_02 #72`처럼 초기 radius `1e4`가 커서 초반 step이 연속 거부되는 경우를 줄이기 위해 이전 윈도우의 마지막 radius를 이어받는 방식도 함께 검증한다.
- **Huber 최종 채택 여부:** E2에서 클램프 감소(주요 597→531, 비정상 2850→2153)는 확인했으나 vision-only라 ATE 이득은 미측정. E3 5단계 실데이터 궤적 기준으로 채택 여부를 확정한다.
- **`reuse_linearization` 기본값 및 `#69` 예외:** 거부 step 선형화 재사용(`reuse_linearization`)은 E2에서 구현·검증 완료(평균 −16~20%, 최악 −27~34%, arena `27 → 80 KB`). 기본값 활성화 여부는 E6(통합 메모리 예산)에서 결정한다. `indoor_forward_7 #69`(하한 고정 56점)의 active set/LM 모델 불일치 원인은 별도 확인한다.

## 2. float32 정밀도 취약 지점 (E3: IMU & Marginalization)
- **IMU preintegration & bias random walk (해결):** 200 Hz 1 s 적분 자체는 float32/double 차가 작고(`dR 2.4e-7`, `dv 4.3e-6`, `dp 4e-7`), 데이터시트급 bias random walk(`gyr_w = 2e-6`)의 정보 폭발(`~1e12`)은 **윈도우 공유 bias(`imu_shared_bias`, `32570e2`)**로 해소했다. 실데이터의 온도 드리프트 대응 여부만 5단계에서 최종 확인한다.
- **정보 형태 Marginalization prior의 $\kappa^2$ 정밀도 한계 (핵심 후속):** 4단계(`c77decb`)에서 대각 스케일링 Jacobi 고유값 정리는 비용만 45배(`18.6M` vs `0.43M`) 늘고 정확도 이득이 없어 기본 `raw`로 정리했다. 반면 정보 행렬 `H = J^T J`는 조건수가 제곱되어 가장 약한 방향(스케일/속도/ba, 정보 `~20`)이 `H` 원소(`~1e6`)의 float32 반올림 한계에 걸린다.
  - **주의:** 타겟 DSP는 fp32 벡터 연산만 지원하므로(`dev_plan.md` 1.2절: hot path float32 전용) core 내부에서 double을 쓰는 방향은 채택하지 않는다. 또한 `ba_marginalize`의 Schur만 double로 계산하더라도 `BaPrior.H`를 float32로 저장하면 BA 내부 `b + H dx`에서 동일한 $\kappa^2$ 반올림 손실이 남는다.
  - 따라서 double 구현은 **60 s 드리프트 중 float32 정보 형태 prior가 차지하는 오차 몫을 분리하는 오프라인 기준 해**로만 쓰고, 실제 오차가 유의미하다면 core 채택 후보는 **순수 float32 Square-root(QR) prior**(`R dx + r` 직접 유지, 조건수 $\kappa^2 \to \kappa$ 완화)로 전환한다.
- **`ba_prior_bias_walk`의 `Q⁻¹` 스케일링 (해결):** `d301797`에서 $Q^{1/2}(I + Q^{1/2} H_{bb} Q^{1/2})^{-1} Q^{1/2}$ 형태로 변경해 VINS/데이터시트 잡음 모두 double 공분산 형태와 `1e-7` 이내로 일치함을 확인했다.

## 3. 원점 시프트 · Gauge · 윈도우 소거 정책 (E3)
- **평행이동 원점 시프트 & prior 정합 (완료):** `to_local` 평행이동 전용화(`0beab4c`)와 pose 블록 Jacobian `[I 0; [R c_f]× I]` 기반 prior 정합·단위 테스트(`c77decb`) 완료.
- **4-DoF Gauge 전환 검토:** 현재는 가장 오래된 KF의 pose 6-DoF를 고정해 roll/pitch까지 과구속된다. 중력 방향이 IMU로 관측되므로 **yaw + 위치(4-DoF)만 고정**하는 방식과 5단계 실데이터에서 비교한다.
- **소거 KF의 host 점 처리 정책:** 4단계 합성 시뮬레이션에서 소거된 KF에 host된 점을 marginalize 후 버리는 방식(이중 계산 제거)이 VINS식 재기준화 대비 60 s 위치 RMSE를 절반으로 줄였다(`1.19 → 0.62 m`, 데이터시트 `0.67 → 0.37 m`). 실데이터는 트랙 길이가 길어 오래된 KF에 host된 점이 많으므로, 5단계 어댑터에서 두 정책을 다시 비교해 확정한다.

## 4. 축소 시스템 구조와 남은 병목 (E3)
- 3단계(`32570e2`)에서 **공유 bias(`nv = 99`) + v/bias 선소거 envelope `LDLᵀ`**를 적용해 solve 비용을 `1415k → 197k`(−86%), 반복당 총 연산을 `2539k → 1232k`(−51%), arena를 `117 → 54 KB`로 줄였다.
- 이제 남은 1순위 병목은 **vision Schur 누적(`619k`, 전체의 50%)**이다. 6단계에서 BA 투입 점 수 상한(Spatial Capping)과 점당 관측 수 상한(Track Subsampling)의 정확도–연산 트레이드오프를 측정한다.

## 5. 매 frame 경로 + 키프레임 분리 (E4)
- **왜곡 모델을 포함한 자이로 KLT 초기값:** 회전 homography `K·R·K⁻¹`은 정규화 평면 기준이다. 광각/어안 카메라(UZH-FPV KB4, EuRoC radtan)에서는 픽셀을 그대로 변환하면 가장자리 오차가 크므로, **`unproject → R 적용(깊이가 있으면 예측 pose 재투영) → project`(왜곡 포함)** 경로로 초기 위치를 예측해야 한다.
- **KLT outlier 제거 비용 (Forward-Backward vs 자이로 보상 2-point RANSAC):** Forward-Backward KLT는 추적 비용과 이미지 접근량을 2배로 늘린다. 자이로 회전 `R`을 알고 있을 때 회전 보상 기반 **2-point RANSAC(또는 pose-only 재투영 검정)**으로 FB 검증을 대체할 수 있는지 정확도·연산량·이미지 접근량 기준으로 비교한다.
- **Depth filter vs KLT 트랙 삼각측량:** E4는 매 프레임 KLT로 특징점을 추적한다. 별도 epipolar 패치 탐색을 수행하는 SVO식 depth filter가 **KLT 트랙 관측을 그대로 쓰는 경량 depth filter 또는 다중 뷰 삼각측량** 대비 정확도·수렴 속도·이미지 접근량에서 실제 이득이 있는지 비교한다. 어떤 방식을 쓰든 순수 회전·정지·저시차 구간에서는 seed 갱신을 보류해 깊이 오염을 막는다.
- **전처리 2단계 (지연 LUT vs 패치 정규화) & 급변 조명 대응:** `X_clahe` 1단계 권고(1패스 지연 LUT, 4×4 subsample + EMA 0.5)를 기본선으로 두고, 2단계에서 패치 정규화(평균/affine)가 전역 LUT 패스를 대체할 수 있는지 확인한다. 아울러 조명 전환·AE 점프 시 지연 LUT가 깨지지 않도록 히스토그램 평균 급변 기반 LUT 리셋 규칙을 검증한다.
- **특징점 공간 분포 · 검출기(FAST vs GFTT) · 멀티레벨 검출/추적:** 키프레임 검출 시 격자 버킷팅과 최소 거리 마스크로 특징점 쏠림을 방지하고, FAST와 GFTT의 추적 길이·ATE 차이를 비교한다. 또한 `pyr0` 단독 검출 대비 **멀티레벨 검출(`pyr0` 우선 채움 + 빈 셀만 `pyr1`/`pyr2` 보충)**을 ablation으로 검토한다. 특징점에 `level`을 저장해 KLT 종료 레벨(`L_max → level`), depth filter 분산($\times 4^l$), BA/pose-only 가중치($\times 2^{-l}$)에 반영하면, 모션 블러(UZH-FPV)·저텍스처 구간 강건성과 `pyr0` 추적 비용 절감 효과를 함께 확인할 수 있다.
- **KLT 추적 안정성(생존율) 비교 — 피라미드 스케일(2.0 vs $\sqrt{2}$ vs 1.2) vs IC-KLT 패치 Affine Warp:** 실사용에서는 정확도보다 추적이 끊기지 않는 안정성(적정 수의 특징점 유지)이 우선이다. 피라미드 스케일 배율(`2.0` vs `√2 ≈ 1.414` vs `1.2`)을 좁혀 다중 스케일에서 추적하는 방식과, `2.0` 피라미드를 유지하되 **IC-KLT 기준 패치에 예측 포즈 기반 Affine Warp(스케일·회전 동시 보상)**를 적용하는 방식을 **트랙 생존율·평균 트랙 길이·실패 횟수·피라미드/추적 연산량·이미지 접근량** 기준으로 비교한다.
- **Pose-only GN 강건성 및 비동기 BA 대비 인터페이스:** 매 프레임 pose-only GN은 랜드마크가 고정이므로 Huber loss와 outlier 제거가 필수이며, 특징점이 급감한 구간에서도 IMU 예측 prior에 안정적으로 의존하도록 가중치를 맞춘다. 또한 추후 비동기 키프레임 BA를 대비해 "최신 BA 완료 키프레임 상태 + 이후 IMU preintegration"을 기준으로 동작하도록 인터페이스를 분리해 둔다.
- **키프레임 정책 및 정지/초기화 판정:** 시차·추적 점 수·시간 간격에 따른 키프레임 비율과 백엔드 호출 빈도·ATE 트레이드오프를 측정한다. 정지 구간에서 불필요한 키프레임과 드리프트가 쌓이지 않도록 정지 판정(ZUPT 연계)을 두고, E0 OpenVINS `MH_04` 사례처럼 시작 직후 흔들림 구간에서 정적 초기화가 오작동하지 않도록 IMU 분산 기반 정지 판정과 동적 초기화 전환 조건을 명확히 한다.
- **E4b Hybrid MSCKF + 소수 SLAM 랜드마크 (Google Tango / OC-MSCKF 참고):** E4b에서 MSCKF를 비교할 때 순수 MSCKF뿐만 아니라 장기 트랙 10~20개만 상태에 유지하는 **Hybrid MSCKF(MSCKF + SLAM features)**를 함께 평가한다. 특히 Square-root(QR) 형태와 OC/FEJ를 결합하면 정지·저속·왕복 구간 드리프트 억제와 float32 수치 안정성($\kappa^2 \to \kappa$)을 동시에 검증할 수 있다.

## 6. Relocalization / Loop Closure 설계 및 Orientation 필터링 (E7)
- **Orientation histogram 사전 필터링:** binary descriptor(BRIEF/ORB, 32 B/점) 매칭 직후에는 outlier 비율이 높아 P3P/EPnP RANSAC 반복이 급증할 수 있다. 키프레임 특징점에 방향각(`uint8_t`, 1 B/점)을 함께 저장해 **orientation histogram(예: 30-bin, 상위 3개 bin 유지)**으로 사전 필터링했을 때의 **RANSAC 반복 수·재위치 성공률·오검출률** 차이를 ablation으로 확인한다. 효과가 확실하면 이식 대상 descriptor 추출기에도 방향각 출력을 요구사항으로 반영한다.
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
- **Rolling Shutter 1차 보정:** 저가 롤링 셔터 카메라 대응 시 각 특징점의 행 좌표 $y$에 비례해 IMU 각속도·선속도로 촬영 시점 포즈를 1차 선형 보간해 투영한다.
