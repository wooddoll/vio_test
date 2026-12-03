# 개발 고려사항 (`considerations.md`)

작성: 2026-12-03 (E2 완료 후 갱신)

이 저장소는 추후 이식 전에 사용할 **알고리즘 베이스라인 검증**이 목적이다.
E2에서 결론이 난 항목은 정리하고, **E3(IMU + Marginalization) ~ E7**에서 추가로 고려할 알고리즘·예산 사항을 정리한다.

---

## 1. E2 이후 남은 확인 항목 (E3 파이프라인에서 검증)
- **연속 프레임 warm start + `max_ops` 조기 종료 + 초기 radius 이어받기:** E2는 VINS warm start 덤프 기준이었다. E3 어댑터에서 core 자체 warm start로 연속 실행할 때 `max_ops` 조기 종료가 다음 프레임으로 오차를 누적시키는지(ATE 영향) 확인한다. 또한 `MH_02 #72`처럼 초기 radius `1e4`가 커서 초반 step이 연속 거부되는 경우를 줄이기 위해 이전 윈도우의 마지막 radius를 이어받는 방식도 함께 검증한다.
- **Huber 최종 채택 여부:** E2에서 클램프 감소(주요 597→531, 비정상 2850→2153)는 확인했으나 vision-only라 ATE 이득은 미측정. E3 궤적 기준으로 채택 여부를 확정한다.
- **`reuse_linearization` 기본값 및 `#69` 예외:** 거부 step 선형화 재사용(`reuse_linearization`)은 E2에서 구현·검증 완료(평균 −16~20%, 최악 −27~34%, arena `27 → 80 KB`). 기본값 활성화 여부는 E6(통합 메모리 예산)에서 결정한다. `indoor_forward_7 #69`(하한 고정 56점)의 active set/LM 모델 불일치 원인은 별도 확인한다.

## 2. float32 정밀도 취약 지점 (E3: IMU & Marginalization)
- **IMU preintegration:** 200 Hz 적분(`dt = 0.005 s`)에서 위치·속도 누적과 공분산/bias Jacobian 전파의 float32 드리프트를 double 기준과 비교해 확인한다.
- **Marginalization prior (고유값 절단 & 대칭성):** `H_marg`에서 작은 고유값을 잘라 `J_prior`/`e_prior`를 만들 때, float32에서 condition number가 커지면 null-space(yaw, 위치)에 가짜 정보가 새어 들어가거나 비양정이 될 수 있다. float32 기준의 고유값 절단 임계값과 대칭 강제 정책을 검증한다.

## 3. 원점 시프트와 Marginalization prior의 정합 (E3)
- E1에서 원거리 `|t|` 정밀도 손실을 막기 위해 고정 KF 기준 좌표 이동을 도입했다.
- E3에서는 prior 선형화 지점(FEJ)과 IMU 중력 방향이 걸리므로, 매 solve마다 임의의 회전 변환을 하면 prior와 중력 벡터도 함께 변환해야 한다. **회전은 유지하고 평행이동만** 기준 KF로 원점 시프트하는 방식이 안전하며, prior와의 정합을 단위 테스트로 검증한다.

## 4. 축소 시스템 크기 증가(60×60 → ~165×165)와 구조 활용 (E3)
- 11 KF × 15상태(pose 6 + v 3 + bias 6) = **165차원**이 되면 dense `LDLᵀ` 연산은 $(165/60)^3 \approx 20$배, 행렬 크기는 `14 KB → 109 KB`로 급증한다.
- 속도·bias(99차원)는 비전 관측에 직접 연결되지 않고 인접 KF 간 IMU factor(block-tridiagonal)에만 연결된다.
- dense 165×165 `LDLᵀ`로 둘지, **v/bias를 먼저 소거하거나 block-sparse 구조를 활용할지**를 연산량(`opcount`)과 arena 메모리 기준으로 비교해 결정한다.

## 5. Relocalization / Loop Closure의 Orientation 필터링 (E7)
- binary descriptor(BRIEF/ORB, 32 B/점) 매칭 직후에는 outlier 비율이 높아 P3P/EPnP RANSAC 반복이 급증할 수 있다.
- 키프레임 특징점에 방향각(`uint8_t`, 1 B/점)을 함께 저장해 **orientation histogram(예: 30-bin, 상위 3개 bin 유지)**으로 사전 필터링했을 때의 **RANSAC 반복 수·재위치 성공률·오검출률** 차이를 ablation으로 확인한다.
- 효과가 확실하면 이식 대상 descriptor 추출기에도 방향각 출력을 요구사항으로 반영한다.
