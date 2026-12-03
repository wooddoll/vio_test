# 개발 고려사항 (`considerations.md`)

작성: 2026-12-03

이 저장소는 추후 이식 전에 사용할 **알고리즘 베이스라인 검증**이 목적이다.
현재 단계(E2~E7)에서 알고리즘 설계·예산 검증 시 추가로 고려할 사항을 정리한다.

---

## 1. 최악 케이스(max) 제어와 반복 예산 (E2~E3)
- E1 실측에서 주요 세트 연산량은 p50 `7.7M` / p90 `22M` / max `60M` ops(약 8배 꼬리)다. 실시간 시스템 예산은 평균이 아니라 p90/max로 잡아야 한다.
- **수락 step 상한**뿐 아니라 **거부 포함 총 시도(attempt) 상한**을 명시적으로 두고(예: 수락 4~8회, 총 시도 8~16회), warm start 환경에서 상한 도달 시의 ATE/SSE 영향을 평가한다.

## 2. 거부된 LM step에서의 재계산 제거 (E2)
- E1 주요 세트 기준 LM 반복 p50 9회 중 수락은 4회(절반 이상 거부)였으나, 현재는 거부 시에도 축소 시스템을 처음부터 다시 만든다.
- 감쇠 전 `H_cc`, `W`, `H_pp`를 유지하면 거부된 step에서는 `obs_linearize`와 `point_accumulate`를 생략하고 `mu`만 바꿔 Schur 소거 + `LDLᵀ`만 재실행할 수 있다.
- Huber(IRLS)를 도입하더라도 가중치는 step이 **수락**될 때만 갱신되므로 거부 step 재사용은 그대로 유효하다.
- `store_w=1`(arena 최대 ~66 KB) + 감쇠 전 `H_cc`(최대 ~15 KB) 조합이 메모리 예산 내에서 허용된다면, `W` 재계산 대비 연산 절감 폭이 E1의 13%보다 훨씬 커진다.

## 3. Robust loss와 역깊이 하한(active set) 상호작용 (E2)
- E1 예외 케이스(`indoor_forward_7 #69`, 역깊이 하한 고정 56점)처럼 하한에 걸린 점이 많을 때 LM 모델 예측과 실제 감소가 어긋나는 현상을 확인한다.
- Huber loss 적용 시 "깨끗하지 않음" 세트 154개에서 outlier 억제와 카메라 뒤 점 방지가 동시에 안정적으로 동작하는지 검증한다.

## 4. 연산량 계측(`opcount`) 해석 시 주의점 (E2~E5)
- 현재 `opcount`는 산술 연산(mul/add/div/sqrt)만 센다.
- `gather()`와 `schur_rank1()`의 비연속 메모리 접근(scatter)은 산술 연산 대비 실제 비용이 크므로, 구조 비교(W 재계산 vs W 저장 vs 블록 단위 갱신) 시 필요하면 메모리 접근량 또는 scatter 횟수를 보조 지표로 함께 본다.

## 5. Relocalization / Loop Closure의 Orientation 필터링 (E7)
- binary descriptor(BRIEF/ORB, 32 B/점) 매칭 직후에는 outlier 비율이 높아 P3P/EPnP RANSAC 반복이 급증할 수 있다.
- 키프레임 특징점에 방향각(`uint8_t`, 1 B/점)을 함께 저장해 **orientation histogram(예: 30-bin, 상위 3개 bin 유지)**으로 사전 필터링했을 때의 **RANSAC 반복 수·재위치 성공률·오검출률** 차이를 ablation으로 확인한다.
- 효과가 확실하면 이식 대상 descriptor 추출기에도 방향각 출력을 요구사항으로 반영한다.
