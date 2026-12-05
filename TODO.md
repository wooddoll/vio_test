# TODO

dev_plan.md 단계 진행 중에 생긴 할 일과 추가 실험. 끝난 항목은 `[x]`로 표시하고 결과 위치를 적는다.

## 독자 파이프라인 전환 (E8, 2026-12-04 결정)

- [x] 설계 문서 `reports/E8.md`, dev_plan E8
- [x] gauge 투영 판정(gp1~3): **gp3(FEJ 투영) 채택**, 재초기화 5/21 → 0/21 (reports/eval_rpe.md)
- [x] covis 근접 연관 시범(cv_base / cv_r3) 판정: **(P) 단독 기각** — 오연관 59%, 재방문 이동 +84% (reports/eval_rpe.md). (D) 앵커 단계식은 E8 M6에서
- [ ] ~~M1 실행기~~ ✅ → ~~M2 프론트엔드 + 키프레임 관리(오라클)~~ ✅ (reports/E8.md 8절) → ~~M3 백엔드 + 초기화(동적·정지·영속도 고정)~~ ✅ 리셋 0/11, RPE 5 m −21% → ~~M4 매 프레임 + health~~ ✅ 리셋 0/11, RPE 1 m −5.8%, 센서 끊김 리셋 → ~~M5 동등성 검사~~ ✅ 통과(리셋 2/110, RPE 5 m −24% vs gp3; marginalization float32 붕괴 수정) → M6 지도: v1 (D) 기각(오연관 33%, RPE 5 m +20%; 재방문 시 KLT 특징에 원래 코너가 없음, upright ORB 무력) → v2 (ORB 피라미드 + 레벨 선택 투영 탐색) 불채택(RPE 5 m +7%, 재방문 −1%) → 사용자 결정 (b) 보정을 VIO 밖으로(2026-12-05) → 출력 변환: 재방문 −7.4/−8.4%(속도 곡선 무릎 0.5 cm/m, RPE 10 m +0.8%), 리셋 0, VIO 불변 → KF 단위 covis BA(사용자 정정, mode 2): 재연결점 5~11개로 PnP 보정보다 못함(재방문 0/−1.5%). 기본값 끔 → (D) 2단계 근접 연관·따라가기 이득 없음 → 추적점 300개 + 3 s 웜업: 재방문 −14.5%, 리셋 0/33 (기본값 150 유지) → ORB-SLAM3 기준선: 재방문 −65~73%(루프 끔도 같음) → 분리 구조(지도 층 지속 covis BA + KF 추가 ORB 점) 기각: 지도 KF 궤적이 raw보다 나쁨(시각 전용, 관성 제약 상실). → 교체 구조(window + 고정 공시 지도 KF + 지도점, 매 KF 국소 지도 추적 + PnP 게이트, mode 3) 기각: 오연관 22% → 5.4%였지만 RPE 1/5/10 m +27/+32/+33%, 재방문 p50 −27% (고정 지도가 window보다 국소적으로 부정확, 출력 점프). → 재시험(considerations 2절: 다중 뷰 고정 관측 + window gauge 유지 + prior 이중 계산 배제): ATE −11.9%, RPE 1/5/10 m +1.6/+1.1/−7.3%, 리셋 0/44 (MH_03 RPE 5 m +54% 미해결, 재방문 미확인). **다음: 재방문·MH_03 확인** (현황 `reports/E8_status.md`, 세부 reports/E8.md M6)
  - [ ] core `ba_marginalize` 기본 `vision_pivot` 1e-6과 나머지(c0) 음수 검사를 core 쪽으로 옮길지 검토. VINS 어댑터 실행에도 같은 붕괴가 있었을 수 있다(과거 cost 실패의 일부). reports/E8.md M5
  - [x] pose graph 루프 검출 recall: 추가 ORB 점 + 자세 예측 없는 검색 + yaw σ 조정, 최종 궤적 재방문 −56/−60% (results/E8/m8_summary.txt)
  - [x] 자세 예측 없는 검색 비용: 다중 색인 해싱 + 인라인 popcnt, 시도당 90~225 → 4~7 ms (results/E8/m9_summary.txt)
  - [x] 루프 엣지 오수락 GT 검사: 3.0% → yaw 문턱 2°로 1.2% (tools/loop_check.py, results/E8/m10_summary.txt)
  - [ ] 남은 오수락 13개(1.2%) 원인, 섭동 반복, 이어 붙인 시퀀스
  - [ ] window 자세 R의 정규직교성이 시간이 갈수록 무너진다(V1_01에서 R·Rᵀ−I 최대 4e-5). VIO 자체에 영향이 있는지 보고, BA 갱신 뒤 R을 다시 정규화할지 정한다. 지도 삽입 쪽은 정규화로 막았다(reports/E8.md M6 분리 구조 재점검)
- 이후 지도 기능(앵커 키프레임 단계식 등)은 VINS 어댑터가 아니라 새 파이프라인에서 만든다

## 개발 리뷰와 우선순위 (2026-12-04)

지금까지의 진행을 돌아본 결과다. 아래 각 절의 할 일에도 같은 내용을 반영했다.

**가장 큰 문제: 실데이터 검증보다 구현이 앞서 있다.**
- E4/E5 모듈(KLT + 자이로 예측, 2-point RANSAC, pose-only GN, 삼각측량, depth seed, sparse alignment), E7 기하 검증, 로컬 매핑은 모두 **합성 데이터로만** 검증했다.
- `track_bench`는 E4 첫 커밋 때 만들어 두고 전체 실행을 한 번도 하지 않았다.
- 새 모듈을 더 쌓기 전에 이미 만든 것을 실데이터에 올리는 것이 먼저다.

**보완할 점**

| 분야 | 문제 | 조치 (해당 절) |
|---|---|---|
| E3 실패 감지 | 위치 도약 5 m/s와 속도 4 m/s 임계는 EuRoC 기체 속도에 묶인 값이다. cost 규칙은 넓은 집합에서 오탐 52/460이라 단독으로 쓸 수 없다 | 지상 로봇은 휠 속도와 VIO 속도의 불일치 검사로 바꾼다 (지상 로봇 트랙) |
| E3 재초기화 | 재초기화 직후 품질을 판정하지 않는다. 격한 구간 한가운데서도 재초기화한다(두 번째 구간 1.21 m) | 재초기화 직후 품질 판정, 격한 움직임 중 재초기화 보류 조건 (E3 2단계) |
| OpenLORIS | T265 카메라, T265 IMU, GT(모캡/레이저) 시계가 같은지 확인하지 않았다 | 평가 전에 시간 동기화와 td 확인 (지상 로봇 트랙) |
| 로컬 매핑 | z-band가 월드 z 기준이라 경사로나 문턱에서 로봇이 기울면 대역이 어긋난다 | 로봇 base 기준 대역으로 바꾼다 (로컬 매핑) |
| 로컬 매핑 | 복셀마다 1/z 나눗셈(프레임당 15만 회)을 해서 DSP에서 비싸다 | 블록 단위 frustum 컬링, 역수 LUT 또는 증분 계산 (로컬 매핑) |
| 로컬 매핑 | VIO가 재초기화하거나 자세를 크게 고치면 로컬 맵이 틀어지는데, 연결돼 있지 않다 | 재초기화·큰 수정 시 맵 비우기 또는 재정합 (로컬 매핑) |
| pose-only GN | 점·반복당 mul 약 240이다 | Jacobian 고정 GN 변형과 비교 (E4) |
| depth seed | 수렴 기준이 엄격할수록 3σ 포함률이 62%까지 떨어진다(과신) | 공분산을 BA prior로 쓰지 못하게 코드에서 막는다. 지금은 문서에만 있다 (E4) |
| P3P | float32에서 근-퇴화 배치 실패율 0.1~0.6%(double은 0.02%) | RANSAC에서는 영향 없음. 기록만 한다 (`reports/E7.md`) |
| 작업 방식 | VINS 실시간 실행 중에 nice 없이 테스트를 몇 초씩 돌렸다(rep_rj_1이 영향받았을 수 있음) | 벤치 중에는 빌드와 테스트 실행 모두 `nice -n 19` (dev_plan 1.3) |

**추가 아이디어**
- **OpenLORIS 다중 세션 재위치추정 벤치:** 같은 장소를 다른 날 녹화했고 GT가 있다. "저장된 지도로 재위치추정"이라는 제품 목표를 그대로 평가할 수 있어서, EuRoC 기반 E7 평가보다 제품에 가깝다.
- **휠 odom 기반 실패 감지:** 지상 로봇에서는 속도 상한보다 정확하고 이르게 잡을 수 있다.
- **ZUPT:** 휠과 IMU가 모두 정지를 가리키면 속도 0 prior를 넣고, 자이로 bias를 갱신하고, 키프레임 생성을 멈춘다. 정지와 제자리 회전이 많은 로봇청소기에 효과가 클 것이다.
- **중력 고정 2점 절대 자세(4-DoF):** IMU로 roll/pitch를 알기 때문에 RANSAC 샘플이 2점으로 준다. 외곽점이 많아도 빨리 끝나고 퇴화에도 강하다. (2026-12-04 구현, `reports/E7.md`)
- **매핑과 VIO 연동:** 위 표의 재초기화·큰 수정 대응과 같은 항목이다.

### 4단계 방어 심층 정책 검토 (2026-12-04, `considerations.md` 5.1절)

구조(평소에는 가볍게, 위험 신호가 있을 때만 상위 층 가동)와 2단계 점진 도입은 안정성 우선 원칙에 맞고, 피라미드를 1단으로 줄이지 않고 2~3단을 유지하는 것도 `track_bench` 결과와 맞는다. 그대로 따른다. 다만 1단계 통합 전에 정리할 점이 있다.

| 항목 | 문제 | 조치 |
|---|---|---|
| 4단계 "E7 2-point 우선 복구" | `vio_pnp_ransac_up`은 2D-3D 매칭이 있어야 한다. 추적이 끊기면 KLT 연속성이 없으므로 descriptor와 키프레임 지도가 필요한데, 둘 다 아직 없다 | 1단계를 1a(frontend + Health Gate + 게이트된 재초기화)와 1b(키프레임 지도 + descriptor → 재위치 우선 복구)로 나눈다 |
| 복구 대상 | E3 감지 53건은 거의 모두 백엔드 발산(불량 초기화 뒤 속도·bias 오염)이고 추적 손실이 아니다. PnP는 자세만 돌려주므로 속도·bias는 틀린 채 남는다 | 재위치 복구는 "PnP 자세를 고정한 재초기화"로 정의한다(속도·bias는 다시 추정, 좌표계는 유지) |
| 중력 방향 `up_c`의 출처 | 발산한 상태의 roll/pitch를 그대로 넣으면 tilt 게이트가 정답을 거부해 복구가 안 된다(오수락은 아니지만 복구 실패) | `up_c`는 VIO 상태가 아니라 원시 IMU에서 구한다: 저가속 구간의 가속도계 평균, 또는 마지막 정상 확인 시점의 `bg` 스냅샷으로 자이로만 전파. 급기동 지속 등으로 `up_c` 신뢰도가 낮으면 6-DoF `vio_pnp_ransac`(Lambda Twist P3P)으로 자동 폴백 |
| 관성 버티기 0.5~2 s | IMU-only 위치 오차는 시간의 제곱으로 커지고, 진입 시 속도 오차가 있으면 더 크다. 드론급 움직임에서 2 s는 위험하다 | IMU-only는 0.5 s 안팎을 상한으로 두고, 그 이상은 휠 odom이 있을 때만 허용한다. 버티는 동안 출력에 상태 플래그와 공분산을 붙인다 |
| Health Gate 신호 추가 | cost 규칙 단독 오탐 52/460처럼 신호마다 오탐이 있다 | 신호를 추가할 때마다 오프라인 460창 오탐 검사를 다시 한다. `pose_only` 잔차·공분산 신호는 core frontend가 생긴 뒤 넣는다 |
| 게이트된 재초기화 보류 | 격한 모션이 계속되면 보류 상태에 영구 고착(livelock)될 수 있다 | 최대 보류 시간, 재시도 주기, 상위 제어기용 타임아웃 플래그를 함께 정의한다 |
| 비용 "~25~35% 저비용" | LK 점 수(398 → 188)만으로 낸 추정이다. 피라미드 생성, 검출, 2-point, 보충 검출 비용이 빠져 있다 | `track_bench`에 frame당 전체 비용(해석적 모델)을 출력하게 해 다시 계산한다 |
| Lazy ROI 보충 | VINS는 이미 매 프레임 `MAX_CNT`까지 보충하므로 지금의 VINS 통합 실험은 이 조건을 포함한다 | core frontend를 만들 때 안전선(120~150)과 빈 셀 ROI로 구현한다 |
| 검증 데이터 | 1단계 검증에 OpenLORIS가 들어가 있지만 센서 시간 동기화를 확인하지 않았다 | OpenLORIS 평가 전에 시간 동기화와 td 확인을 끝낸다 |

**우선순위 (2026-12-04 재수립, 안정성 우선 원칙에 따라)**
1. **(진행 중) frontend 후보를 VIO에서 검증:** VINS frontend에 FB 끔 / FB 끔 + 자이로 2-point(기존 `rejectWithF` 대체, 이중 필터링 방지)를 넣어 혼돈 4개 시퀀스 ×3 실행. FB 0.5 px(`rep_rj`) 대비 구간 ATE·감지 횟수·평균 트랙 길이/시차 분포를 비교해 채택 여부를 정한다. 같이 `track_bench` frame당 전체 비용을 다시 계산한다.
2. **1a단계: Health Gate + 게이트된 재초기화 (E3 2단계 잔여):** 격한 움직임 중 재초기화 보류(최대 보류 시간·재시도 주기 포함), 재초기화 직후 첫 solve cost 게이트를 통과할 때만 출력 재개, 출력 상태 플래그(정상 / IMU-only / 재초기화 중). 오탐 재검사.
   - [x] (2026-12-04, `reports/E3.md` 1a 게이트) 초기화마다 8 s 검증 구간(health 1)을 두고, 그 동안 속도 2.5 m/s × 3이면 실패로 본다. `vins_stats` health 열(0 정상 / 1 검증 중 / 2 초기화 중 / 3 반복 실패), 30 s 안에 3회 실패면 반복 실패 플래그. 실측에서 초기화형 실패 5/5가 한 번도 신뢰로 표시되지 않았고, 정상 구간 신뢰 출력은 92.6%다
     - 격한 움직임 중 보류와 첫 cost 게이트는 데이터로 기각했다. 불량·정상 초기화가 같은 시점, 같은 IMU 데이터에서 갈리고, 불량 창도 cost가 곧 정상 수준이 된다. 보류가 없으니 livelock 방지도 필요 없다
     - [ ] 느린 오차형(시퀀스 ATE 0.5 m 안팎, 82 s에 도약 규칙으로 감지)은 게이트 대상이 아니다. 1b 재위치추정의 위치 검증으로 다룬다
     - [ ] 출력 토픽 / core frontend 출력 API에 health 싣기. 지상 로봇은 V를 플랫폼 속도 또는 휠 불일치로
3. **1b단계: 키프레임 지도 + descriptor → 재위치 우선 복구:** KLT 3D 점 + FAST 보충에 binary descriptor, 해밍 매칭, `vio_pnp_ransac_up`, 자세 고정 재초기화. EuRoC kidnapped 시나리오(영상·IMU 몇 초 잘라내기)로 복귀 시간·정확도·오수락을 평가한다.
   - [x] (2026-12-04, `reports/E7.md` 1b 절) GT 자세 위 ORB 키프레임 지도로 EuRoC 재위치추정 벤치(`tools/e7/reloc_bench`)를 만들었다. 같은 방의 다른 세션 8쌍 + self 3개, 1108 질의에서 2점 475 수락, 큰 오수락(0.5 m / 10° 초과) 0건이다. P3P는 420 수락에 큰 오수락 8건(최대 2.25 m / 38°)이다
     - **P3P 폴백은 하지 않는다.** `up_c`를 믿을 수 없으면 재위치추정을 미룬다
     - `up_c`는 마지막 정상 자세를 자이로 + bias 스냅샷으로 적분해 얻는다(20 s 뒤에도 tilt 0.5° 안). 원시 가속도는 정지 시에만 쓴다
     - 0.3 m / 5° 기준 오수락 13건: MH GT 자세 오차(Leica는 위치만 잼) 8건, 키프레임에서 먼 질의(1.3~2.8 m)의 거리 꼬리 3건, 실제 오차 2건. 게이트는 유지한다
   - [x] (2026-12-04, `reports/E7.md` kidnapped 절) EuRoC kidnapped 시나리오: 어댑터에 센서 끊기(`VINS_FT_GAP`)와 gap 실패(`VINS_CORE_GAP`)를 넣었다. gap 이전 VIO 궤적으로 지도를 만들고, gap 이후를 재위치추정해 앵커 변환으로 지도 좌표계에 잇는다(`scripts/run_kidnap.sh`). 평가는 재방문 쌍(같은 곳을 지난 s1 자세와의 상대 자세 오차, gap 없는 실행이 기준)이다
     - **채택: inlier ≥ 50 수락만, 일치할 때마다 앵커 갱신, 출력 신뢰는 VIO health를 따름.** 22 run 중 19 run 앵커, 잘못된 앵커 0, 첫 앵커 13.4 s(중앙값), 재방문 오차 p50 0.13 m(gap 없는 VIO 0.20 m)
     - 약한 수락(inlier < 50)은 첫 앵커를 2 m 안팎 틀리게 한다(3건). 한 번 고정한 앵커는 이후 VIO drift가 남는다(g40 MH_03에서 0.63 m vs 갱신 0.06 m)
     - 재위치 자세를 VIO 사전값으로 넣는 방식은 보류한다. marginalization prior와 지도 관측의 정보 이중 계산을 먼저 풀어야 한다. 지금은 출력 변환만 보정한다
   - [ ] 앵커 변환을 어댑터/core 출력에 실시간으로 적용(지금은 평가기에서 오프라인 적용)
   - [ ] VIO 자세로 만든 지도, 저장/불러오기. 어두운 MH_04/05의 낮은 성공률(7~8%) 개선(키프레임 밀도, 특징 수)
   - [ ] **covisibility local BA 시험 (사용자 결정 2026-12-04: 실시간 경로의 약간의 비용 증가는 감당 가능).** 단계:
     1. 기준선: ORB-SLAM3 mono-inertial(GPL, `~/Workspace/vio_ws`에만)과 VINS loop_fusion 켬. 이득의 상한을 먼저 본다
     2. 평가 도구: 전체 실행용 재방문 지표(같은 곳을 10 s 이상 지나 다시 지날 때의 상대 자세 오차) + 지도 매칭 오연관률(GT 기준)
     3. core BA: 창 밖 고정 키프레임(포즈 고정, IMU·prior 없음)을 host로 하는 지도점과 창 키프레임의 관측을 받게 한다. 별도 상한 `VIO_MAX_MAP_KF`(prior 크기와 분리). 고정 키프레임이 있으면 gauge가 지도에 묶이므로 투영을 끈다
     4. 지도: marginalize되는 키프레임과 그 점(BA 역깊이)을 보관. 새 키프레임에서 재연관, 두 방식을 변형으로 비교(연관 수, GT 에피폴라 오연관률, 서브픽셀 정확도):
        - (P) 투영 + 검출점 근접 연관(사용자 제안 2026-12-04): 지도점을 현재 키프레임에 투영해, 반경(3σ 투영 오차, 몇 px 넘으면 시도 안 함) 안 검출점이 하나뿐이고 둘째 후보가 충분히 멀면 그 점으로 보고 KLT 추적을 이어 간다. 기대 스케일(최초/현재 거리)에 맞는 피라미드 레벨의 검출점과 비교, 거리 비 2배 이상이면 안 함. 몇 프레임 추적이 지도점 투영과 계속 일치할 때만 BA에 넣는다(시간 확인). 끊겼다 다시 검출된 같은 코너를 새 landmark로 버리던 정보를 되살리는 것이 주 이득. 변형: 시간 확인 없음 / 후보에만 descriptor 외관 검사(지도점당 32 B) / 검출 피라미드 배율 2만 vs 키프레임에서만 중간 레벨 추가(원본 2/3 축소 1.5배 + octave, BRISK식; 사용자 결정: 정확한 √2가 아니라 효과 유지 + 저비용, 가능하면 투영 위치 주변만 검출). KLT 피라미드는 배율 2 유지. 거리 비 구간별 연관 성공률·오연관률과 키프레임당 비용으로 판정
        - (D) 앵커 키프레임 단계식(사용자 제안 2026-12-04). **목적은 키프레임 단위 covis BA로 drift를 줄이는 것**이고(사용자 정정 2026-12-05), 아래는 그 BA에 넣을 재방문 연관을 찾는 방법이다. 2026-12-05 구현: 연속 관측은 KLT 트랙, 재방문 재연결만 descriptor(투영·PnP·두 수락 일치), BA는 VIO 창 밖 지도 층에서 돌리고 결과는 출력 보정에만 쓴다(reports/E8.md M6 covis BA). 원래 메모: KLT가 시작되는 키프레임에서만 ORB(VINS 특징 위치) → covisible 지도점과 투영 유도·넓은 반경 해밍 매칭 → 2점 PnP RANSAC 검증(오연관 제거 + 앵커 예측 자세 보정) → 바로잡힌 예측으로 나머지는 (P) 근접 연관. 매칭은 별도 BA로 자세를 정해 사전값으로 넣지 않고 `kf_fixed` 경로로 창 BA에 관측으로 넣는다(이중 계산 방지). 추적기에 이미지 링버퍼 필요. drift가 반경을 넘는 재방문에서 (P)가 놓치는 연관을 잡는 것이 목적
     5. 변형: 지도 관측 가중 1 / 팽창, 지도점 역깊이 고정 / 자유. prior는 그대로(이중 계산은 측정으로 판단). 판정은 RPE·재방문·재초기화·오연관, 같은 바이너리 같은 시각 대조
   - [ ] **다음 트랙 후보: 지도 재사용과 지도 최적화(ATE 상한).** VIO의 yaw·위치 drift는 국소 정확도로는 속도만 줄어든다. 전역 오차를 묶으려면 일관된 지도와 그 지도에 대한 지속 정합이 필요하다(kidnapped 갱신 결과가 단순한 형태의 근거)
     - ORB-SLAM3(stereo-inertial, GPL → `~/Workspace/vio_ws`에만)을 기준선으로 추가하고 VINS(loop_fusion 켬/끔)·core와 RPE, 재방문 일관성, ATE(참고), 실패·재초기화 수로 비교
     - KLT 추적 + 키프레임에서만 descriptor. 추적이 끊긴 점은 키프레임에서 투영 유도 매칭으로 다시 잇는다. 지도점마다 관측 방향·거리 범위·대표 descriptor·매칭 성공률을 두어 "보이지만 매칭 안 되는" 점을 거른다
     - 핵심 난점은 계산량이 아니라 정보 이중 계산(창 prior + 지도 관측)과 오매칭 안정성이다. 후보: 지도점을 공분산을 키운 고정 landmark로 넣기, 또는 보정을 VIO 밖(포즈 그래프·출력 변환)에서만 하기
4. **지상 로봇:** OpenLORIS 시간 동기화와 VINS 기준선 → 다중 세션 재위치추정 벤치, 휠 odom 불일치 실패 감지, ZUPT, 휠 odom factor.
5. **2단계 표적 보강:** 1단계에서 남은 실패 구간을 분석한 뒤 Active Rescue, E5 Direct 조건부 폴백 순서로 붙인다.
6. 매핑 실데이터, VIO 재초기화와 매핑 연동.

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
- [x] (E2) 거부된 step에서 선형화 재사용(`reuse_linearization`, 평균 −16~20%, 최악 −27~34%, arena 80 KB). 기본값은 타겟 메모리 배치(E6)에서 결정
- [x] (E3, considerations 3) 고정 KF 기준 좌표 이동(`to_local`)을 평행이동만 하도록 변경(회전 유지, IMU 중력 방향 보존). vision-only 주요 세트 결과 불변, not-clean 세트는 혼돈적으로 흔들림(none 최대 비율 21 → 35)
- [ ] (E2/E3) Schur 누적 비용 절감: 현재 solve 연산의 60%. 점마다 (관측 수 + 1)²/2개 6×6 블록 rank-1 갱신 → E3 6단계 점/관측 상한으로 다룸

## E3 core IMU + marginalization

### 실행 계획 (2026-12-04 갱신, considerations.md 리뷰 반영)

안정성 최우선. 각 단계는 혼돈 시퀀스(MH_05, V2_01~03) 반복으로 발산률이 기준(권장 구성, NaN 수정 후 0/24) 이하인지 먼저 본다.

1. **코드 리뷰 수정(안정성·이식, considerations 2·3):** 동작이 바뀌지 않거나 무시할 크기만 바뀌는 수정이라 먼저 한다.
   - [x] `ba_prior_finite`: `x - x` 대신 비트 복사 후 지수부 검사(`-ffast-math`에서도 유효)
   - [x] `qr_columns` `k == 1` 분기에도 같은 하한(|a| ≤ 1e-15 → 0)
   - [x] `ba_estimate_ops`에 `free_gauge` 반영(4-DoF에서 `max_ops` 예산이 맞도록), 계측 빌드와 대조(336개 중 330 정확, 6 상한)
   - [x] 메모리: sqrt 소거에서 `Hf`/`Vm`(2·nv², ~88 KB) 할당 제거, `ba_prior_bias_walk`의 `B`(~7.5 KB 스택) arena로. `BaPrior` H/R 이중 보관(~185 KB)은 구조 변경이라 E6에서
   - 검증: 단위 테스트, 합성 시퀀스 결과 동일(확인), 혼돈 2회 + 빠른 셋 1회 회귀 없음
   - [ ] (후속) 실데이터 `ldlt_failures` 기록: 4-DoF penalty(1e4 × 최대 대각)가 float32 LDLᵀ 비양정을 늘리는지
2. **초기화 품질 판정 + 재초기화(1순위):**
   - [ ] 기존 실행 전부(약 150개)에서 초기화 직후 신호(첫 solve cost, IMU 잔차 몫, 특징점 수, 초기 ba/scale)와 결과(발산, 첫 20 s 오차)를 대조해 판정 기준과 임계값을 고른다. 오탐(정상 초기화를 버림)도 센다
   - [x] 런타임 감지기(`tools/init_quality.py`로 기존 213회 대조): 최종 cost > 5000이 5회 연속 또는 solve 실패 → 발산 11/11, 오탐 0/202. 속도 상한 |v| > 4 m/s(EuRoC 정상 최대 3.4, 발산 13건 모두 초과, 대부분 2~8 s 안) 추가
   - [x] 어댑터: 감지 시 VINS `failureDetection()` 경로로 재초기화. reboot가 `mProcess`를 다시 잠그는 데드락 수정(unlock 뒤로 지연)
   - [x] 평가 도구 `tools/eval_segments.py`(구간별 SE3 ATE, 추적 비율, 재초기화 횟수). 혼돈 4개 × 5회 두 벌: cost 규칙만(데드락 수정 전) 감지 2/2이나 첫 구간 ATE 631 / 141 m, 복구 없음 → 속도 상한 + 수정 후 감지 1회, 첫 구간 5.95 m, reboot → 재초기화 → 두 번째 구간 1.21 m. 정상 19회 오탐 0
   - [ ] 감지 지연: 위치 도약(34 s, 차분 속도 14 m/s)에서 감지(42 s)까지 8 s. 추정 속도가 5회 연속 4 m/s를 넘지 않음
     - [x] 오프라인 재생(`tools/detect_signals.py`, 기록된 514회, 발산 54): 발행 위치 증분 속도 > 5 m/s × 3 solve가 오탐 0/460, 감지 53/54(중앙 9.3 s). cost 규칙(5000 × 5)은 이 집합에서 오탐 52/460. 백엔드 특징점 수 규칙은 오탐 없이는 늦음(< 15 × 20: 27/54, 중앙 64 s). 정상 실행 최대 3.0 m/s(1회 4.0) → 여유 1.7배. rep_rv4_1 V2_03에서 실제 감지보다 약 7 s 이름
     - [x] 어댑터: `VINS_CORE_REINIT_JUMP=5,3`(최신 카메라 중심의 solve 간 증분 / dt), stats에 `n_track`(트래커 특징점, 상태 무관), 최신 p/v, `rev`(직전 최신 프레임의 수정량) 열 추가
     - [x] 혼돈 4 × 5회(`rep_rj_*`): 감지 3회 모두 초기화 직후 실제 발산(5~7 s, 구간 ATE 0.7~2.7 m) → 재초기화 후 복구(V2_02 104 s 0.072 m). 정상 17회 오탐 0. 새 열 재생: 비율 규칙 탈락(< 0.2 × 20 감지 0, × 5 오탐 4/18). `rev` > 0.2 m × 3은 오탐 0/18, 감지 1/2로 표본 부족 → 보류
     - [ ] 늦게 시작하는 위치 도약형 발산(rep_rv4 V2_03 같은)에서 도약 규칙이 실제로 감지를 앞당기는지 실측(이번 5회에는 없었음)
     - 임계는 플랫폼 최대 속도에 묶인 값(EuRoC 5 m/s). 지상 로봇은 휠 odom과의 불일치로 대체
   - [ ] 재초기화 품질: 격한 구간 한가운데서 재초기화한 두 번째 구간 1.21 m. 재초기화 직후 품질 판정(첫 solve cost) 연계
     - 격한 움직임 중에는 재초기화를 보류한다(자이로 크기, 가속도 분산, 추적 비율 기준). 보류 중에는 IMU 전파만 하고, 실패로 기록한다
     - 재초기화하면 로컬 맵(매핑 트랙)과 재위치추정 기준 좌표계에 알린다(좌표계 끊김 이벤트)
   - [ ] 낮은 임계로 재초기화 복구 경로 스트레스 실행(예: `VINS_CORE_REINIT=2,800`)
3. **초기화 직후 격차(considerations 3 개선점 2):** V2_02 첫 20 s, MH_01 +12%, V1_03 +17%
   - [ ] 공유 bias random walk가 초기 불량 ba를 일찍 잠그는지: 초기화 후 2~5 s bias walk 완화 실험
   - [ ] `vision_pivot`(1e-6)이 초기 약한 스케일 방향을 자르는지: 1e-7/1e-5 비교
4. **비용 절감 재판정(2·3단계 이후, 모두 혼돈 시퀀스 7회 발산률로 판정):**
   - [ ] 선형화 재사용 재판정
   - [ ] sqrt gauge 투영 비용(559k → 1091k): 소거 후 남는 R에만 투영 / Q가 0인 열 생략
   - [ ] Powell dogleg(거부 step 재분해 제거, arena 증가 없음)
   - [ ] warm start + `max_ops` 조기 종료 누적 오차, `final_radius` 이어받기(`VINS_CORE_RADIUS_CARRY`, 미시험)
5. **E3 마무리:** 전체 11개 3회로 완료 기준 확인 → 보고서 정리 → E4(자체 초기화는 2단계 결과를 정지 판정·초기 prior 설계에 반영)

- [x] 1단계: IMU preintegration(`vio/imu.h`, Forster error-state + midpoint 회전, bias 1차 Jacobian, 9×9 공분산 whitening). 200 Hz 1 s에서 float−double 차 dR 2.4e-7, dv 4.3e-6, dp 4e-7. 샘플당 mul 1740 + add 1561
- [x] 2단계: IMU factor를 넣은 VI BA(KF당 pose 6 + v/ba/bg 9, `BaProblem.imu`, `vision_weight`). 합성 11 KF 2.5 s: 잡음 없으면 정확히 복원, 1 px + IMU 잡음에서 10회 반복, 최종 cost가 참값 cost보다 낮음(pos 8 mm, rot 3 mrad, vel 3 cm/s). nv 159에서 반복당 약 2.5 M mul+add, solve(LDLᵀ)가 55%
남은 단계는 아래 순서로 진행한다. 아이디어 번호는 `considerations.md` 절 번호. (내 제안)은 이번 계획 수립 때 추가한 항목.

**3단계: 축소 시스템 구조와 bias 표현** (`reports/E3.md`)
- [x] 윈도우 공유 bias(`imu_shared_bias`): 데이터시트 bias random walk에서도 float32 수렴(KF별 bias는 미수렴), nv 159 → 99, arena 117 → 54 KB. 상대 bias 매개화는 공유 bias로 충분해 보류(윈도우 내 bias 변화 σ_w√T가 추정 오차보다 세 자릿수 작음)
- [x] v/bias 선소거(envelope LDLᵀ, `vi_dense = 0` 기본): solve 1415k → 370k(KF별) / 197k(공유). 반복당 총 2539k → 1232k
- [x] VI 모드 연산 모델(`ba_estimate_ops`)과 `max_ops`: 96개 구성 중 92개 정확, 4개 상한(경계 점)
- [x] preintegration 공분산 전파 블록 구조: 샘플당 3301 → 1725 mul+add, 결과 비트 동일
- [x] 단일 윈도우는 스케일/속도/ba가 약하게 관측됨(30 시드 평균 최대 위치 오차 0.13 m, 모두 cost < 참값 cost). 4단계 연속 윈도우 시뮬레이션으로 측정 완료(60 s 끝 `ba` 오차 0.156 → 0.018~0.019, 반복 16.3 → 3.9~4.2회)

**4단계: marginalization** (`reports/E3.md`)
- [x] 정보 형태 prior(`BaPrior`, world 선형화점 고정), `ba_marginalize`(가장 오래된 KF + host 점 Schur 소거), 공유 bias random walk(`ba_prior_bias_walk`), gauge 정합(평행이동 Jacobian) 단위 테스트, 연산 모델(112개 중 108 정확, 4 상한)
- [x] 고유값 정리(대각 스케일링 + Jacobi)는 18.6M/회로 raw(0.43M)의 45배인데 정확도 차이 없음 → 기본 raw
- [x] 연속 윈도우 합성 시뮬레이션: prior로 반복 16 → 4회, 60 s 위치 RMSE 1.26 → 1.19 m(VINS식 재기준화), host 점 버림 0.62 m
- [x] **윈도우 정책:** 합성(긴 트랙)에서는 host 점 버림이 60 s RMSE 절반이었지만, 실데이터(EuRoC, 5단계)에서는 버림이 더 나쁨(MH_02 +71%, MH_04 +181%) → **VINS식 재기준화로 결정**
- [x] (해결: sqrt prior 채택) float32 prior 정밀도: 약한 방향 정보(~20)가 H(~1e6)의 반올림 수준 → 재풀이가 같은 cost에서 수 mm~2 cm 이동. double 기준 해는 오프라인 드리프트 몫 분리 전용으로만 사용하고(DSP hot path는 float32 전용), 실제 오차가 유의미하면 **순수 float32 square-root(QR) prior**(`R dx + r`, 조건수 $\kappa$ 유지)로 전환
- [x] `ba_prior_bias_walk` 수치 안정화: $S(I + S H_{bb} S)^{-1}S$, $S = Q^{1/2}$ 형태로 변경(`Q⁻¹` 미생성). double 공분산 형태 기준과 비교해 VINS/데이터시트 잡음 모두 H 상대 오차 1e-7
- [x] (해결: 4-DoF + 투영 채택) 4-DoF gauge: 지금은 가장 오래된 KF의 pose 6개를 고정(roll/pitch도 고정 → 과구속). yaw + 위치만 고정하는 방식과 비교
- [ ] 두 번째 최신 KF 소거(VINS의 비키프레임 처리)는 E4에서 비키프레임을 윈도우에 넣지 않으므로 보류
- [ ] 소거 시 저품질 점 제외(7.2), best-parallax host(7.2)는 윈도우 정책 비교와 함께

**5단계: VINS-Fusion 어댑터와 실데이터 평가 (E3 완료 기준)**
- 순서 결정(2026-12-03): float prior 정밀도 분석보다 어댑터를 먼저 한다. VINS-Fusion(Ceres, double)이 시스템 수준 double 기준이므로, core가 ATE +10% 이내면 float prior는 병목이 아니고, 벗어날 때만 오프라인 double 분석 → float32 QR prior로 간다
- 어댑터 설계: VINS `optimization()`만 교체(초기화, outlier 제거, 실패 판정은 VINS 그대로). VINS 윈도우는 비키프레임 포함 11 프레임 = `VIO_MAX_KF`. preintegration은 VINS의 acc/gyr 버퍼를 core `imu_preint`로 다시 적분. prior는 어댑터가 core `BaPrior`로 따로 유지: MARGIN_OLD → `ba_marginalize(0)` 후 번호 이동, MARGIN_SECOND_NEW → 그 프레임 영상 관측은 버리고(VINS와 같음) prior가 그 프레임을 포함할 때만 prior 블록만 소거(IMU factor는 VINS가 다음 preintegration에 이어 붙이므로 소거하면 이중 계산). Huber 1.0(whitened) = core `huber_delta` 1.5/460 + `vision_weight` 460/1.5
- [x] 어댑터: 로컬 GPL 브랜치 `vio-core-backend`(`VINS_CORE_*` 환경변수, `scripts/run_vins.sh`가 전달). 같은 상태에서 core cost = Ceres cost(808.25 vs 808.06). core 수정: prior-only VI 소거, 부분 구속 KF 소거 ridge 재시도
- [x] **E3 권장 구성 확정(2026-12-04):** sqrt prior + 4-DoF gauge + gauge 투영 + 상수 버림. 혼돈 시퀀스 5회 반복 발산 1/20(VINS 3/20, clean_fg 4/20). 완료 기준을 "발산률 ≤ VINS, ATE가 VINS 실행 분포 안"으로 재정의(VINS 자체 변동 때문, `reports/E3.md`)
- [ ] 남은 격차: V2_02 정확도 +16~124%(발산은 안 함), MH_01 +12%, V1_03 +17%(둘 다 재현됨)
- [ ] **(안정성 최우선) 초기화 품질 판정 + 재초기화:** sqrt_g4_gp 발산 3건 모두 초기화 불량(첫 solve cost 4천~9만) 뒤. 첫 solve cost/IMU 잔차/특징점 붕괴로 불량 초기화를 감지해 재초기화하는 정책을 어댑터에서 먼저 시험하고, E4 자체 초기화 설계(정지 판정, 초기 prior)에 반영
- [x] **(안정성) NaN marginalization 수정:** 권장 구성 발산 5건 모두 sqrt 소거가 NaN prior를 낸 뒤 prior 리셋이 반복되며 발산. 원인은 gauge 투영 잔여(~1e-20) 열에서 Householder 제곱합 언더플로(beta = inf). QR에서 무시할 열을 건너뛰고, `ba_prior_finite` + 소거 status −4, 어댑터 대체 경로(투영 없이 → 정보 형태) 추가
- [ ] (6단계) 선형화 재사용: 7회 발산 2/28(둘 다 NaN 경로), NaN 수정 후 1/12(초기화 불량 cost 19.7만 뒤, 기준은 수정 후 0/24) → 보류 유지. 초기화 판정/재초기화 후 반복 재판정, 이후 VI 모드 arena 측정(E6)
- [x] (6단계) 점당 관측 상한 4: 최악 solve −37%지만 혼돈 시퀀스 발산 2/20 → 기각. 점 상한 100/60: V1_02 +21~35% → 기각. 반복 끝까지(ftol 1e-9): 효과 없음 → 기각
- [x] 실행 간 변동 원인: VINS 프레임 parity(`VINS_FRAME_PARITY`)로는 재현성 안 생김 → 비동기 KLT 예측. 반복 통계로 판단
- [ ] (이전 기록) **11개 시퀀스 ATE가 VINS 대비 +10% 이내, 발산 없음** — 1차(`reports/E3.md` 5단계): 8개는 VINS 수준(−67~+46%), MH_04/V1_03/V2_03에서 간헐 발산. solve 2.5 ms vs Ceres 15.7 ms
- [x] float32 정보 형태 prior는 실데이터에서 부정치가 됨(raw는 MH_01 57 s 발산) → 고유값 정리(18.7M/회) 필수. LDLᵀ pivot 클램프(`clean = 2`, 0.97M)는 bias 정보를 잃어 기본값 불가
- 평가 방식(2026-12-03): 전체 11개 대신 경향별 대표 4개 빠른 셋(`scripts/run_core_set.sh quick`, MH_01 / V1_02 / MH_04 / V2_03, 약 4분). 전체는 꼭 필요할 때만
- [x] double prior 기준선(`VINS_CORE_PRIOR=vins`: VINS double 소거 → 매 solve `BaPrior` 변환, 초기화 prior handoff 포함): MH_01 +15% → −2%, MH_04 발산/+10~21% → −24%. **prior 정밀도가 주원인** 확인. V1_02 +36%와 V2_03 발산은 그대로(다른 원인)
- [x] **float32 square-root(QR) prior**(`BaMargOptions.sqrt`): PSD 구조적 보장, 소거 0.56M/회(고유값 정리 18.7M의 1/33). KF0 6-DoF 고정에서는 고유값 정리보다 나빴음(MH_01 +105%) → free gauge와 함께 써야 함. prior 상수는 매 소거 뒤 버림(`VINS_CORE_KEEP_CONST=0`, float32 cost 해상도)
- [x] **free gauge**(`BaOptions.free_gauge = 1`, KF 고정 없음, VINS가 KF0 yaw/위치 재정합): 11개 전체에서 V1_02 +46% → ±1%, V1_03/V2_01/V2_03 발산 제거. clean_fg 발산 0, 9/11이 +10% 이내(MH_02 +16%, V2_02 +95%). sqrt_fg 8/11 +13% 이내, V2_02 1회 발산 (`reports/E3.md`)
- [x] (권장 구성으로 확정) 4-DoF gauge(`free_gauge = 2`, 기준 KF의 yaw + 위치 증분에 강한 penalty): 투영 없이는 free gauge보다 나쁨(clean_g4 전체 발산 2, sqrt_g4 V1_02 +83~125%). prior의 반올림 gauge 정보가 원인 → `BaMargOptions.gauge_project`로 4방향 제거하면 sqrt_g4 빠른 셋 4개 모두 생존(V1_02 −5%). 반복/전체 실행으로 기본값 결정
- [ ] (→ 실행 계획 4) sqrt gauge 투영 비용 절감: 소거 전 행 투영으로 559k → 1091k. 남는 블록만 투영하거나 IMU 행의 희소성을 유지하는 순서 검토
- 참고: 합성 시뮬레이션은 첫 윈도우를 참값에서 시작해 KF 고정이 참값 roll/pitch를 주입하므로 gauge 비교에 쓸 수 없음 → 초기 prior(roll/pitch, ba) 추가 후 재비교
- [ ] 남은 격차: MH_02(+16~26%), V2_02(clean_fg +95%, sqrt_fg 발산). 반복 실행으로 실행 변동과 구분한 뒤 원인 조사(공유 bias random walk 크기 VINS 환산 7e-5, preintegration 선형화 bias, 점 300 상한)
- [x] (sqrt 선택: 발산 clean_fg 4/20) sqrt vs 고유값 정리 최종 선택: 정확도는 clean_fg가 약간 우세, 비용은 sqrt가 33배 저렴. 반복 실행 2~3회로 판단
- [x] 3단계의 bias 표현을 실데이터에서 확정 (1차: KF별 bias는 V1_03/V2_03 모두 발산 → 공유 bias 유지)
- [ ] (E3) core 자신의 이전 해로 시작하는 warm start(이전 윈도우 해 + IMU 전파로 신규 KF 초기값) 측정
- [ ] (E3) 초기 radius를 이전 윈도우의 마지막 radius로 이어받기(MH_02 #72처럼 처음 몇 step이 모두 거부되는 경우)
- [ ] td는 처음엔 고정. 온라인 td 1차 근사(7.2)는 VINS의 td 추정과 같은 조건에서 비교

**6단계: 실데이터 위 백엔드 비용/품질 ablation (5단계 어댑터로 한 번에)**
- 채택 원칙(2026-12-04): **안정성 최우선.** 혼돈 시퀀스 반복에서 발산률이 기준(sqrt_g4_gp, 1/20) 이하일 때만 채택. 비용은 평균과 최악값
- 연산 절감
  - [ ] BA 투입 점 공간 균등 상한(격자 균등 + 장기 트랙/고시차 우선, 7.2)과 점당 관측 상한(시차 큰 대표 뷰 k개, 7.2). Schur 누적(vision solve의 60%)이 대상
  - [ ] (내 제안) Powell dogleg: 거부 step에서 재분해 없이 trust region만 줄여 GN/Cauchy step을 다시 조합. 지금 LM은 거부마다 감쇠를 바꿔 `LDLᵀ`를 다시 함. `reuse_linearization`과 달리 arena 증가 없음
  - [ ] (내 제안) lazy relinearization: 반복 후반에 host/관측 KF 변화가 임계값 이하인 점은 이전 Schur 기여를 재사용(점당 블록 캐시, 메모리는 E6 예산과 trade-off)
  - [ ] 오래된 KF 부분 동결(7.2). IMU chain 때문에 v/bias는 남으므로 v/bias 선소거와 함께 측정
  - [ ] joint BA 전 역깊이 1D 선최적화 2~3회(7.2): 반복 수 감소 확인
- 품질
  - [ ] 수렴 직전 1~2회 Cauchy/Tukey 또는 3σ 제거 후 polish(7.2), MAD 기반 적응형 Huber δ(7.2)
  - [ ] 원거리 저시차 점 역깊이 고정(bearing-only, 7.2). 역깊이 매개화는 ρ→0을 이미 다루므로 이득은 하한 클램프 사례에 한정될 것으로 예상, indoor_forward_7 #69 조사와 묶음
- 보류(조건부)
  - [ ] 비가속 구간 중력 soft prior(7.2): 실데이터에서 roll/pitch 드리프트나 `ba_z`-중력 공선성이 확인될 때만. 지상 로봇 트랙 후보
  - [ ] IMU bias 상한 클램프와 가속도 포화 감지(7.2): E4 실패 정책과 함께

## E4 frontend (dev_plan E4에 반영됨)

- **추적 설계 원칙(2026-12-04, `considerations.md` 5.1절 · 상단 `b0f9e13` 검토 반영): 실패 없는 4단계 방어 심층 & 점진 도입**
  - **안전 최우선 기본선:** 자이로 예측을 피라미드 1단 축소가 아니라 **2~3단 피라미드 유지 + 빠른 수렴/급회전 안전망**으로 활용하고, FB 제거 + 2-point RANSAC으로 붕괴를 억제한다(전체 프레임 비용은 `track_bench`에서 재계산; 1단 구성은 ablation 참고치로만 유지).
  - **1a단계:** 자이로 예측 + 2~3단 KLT + 2-point RANSAC(FB 끔) + 안전선(120~150점) 하회 시 상시 Lazy ROI 보충(core frontend) + Health Gate(460창 오탐 재검사) + 게이트된 안전 재초기화(보류 타임아웃·상태 플래그 포함).
    - **(2026-12-04 실측, 재검토 필요) "FB 끔"은 아직 근거가 없다.** VIO 통합 1차에서 FB 끔과 FB 끔 + 2-point가 모두 기각됐다. FB 거리 분포를 보면 1 px 초과 기각의 과반이 실제 외곽점이다(`reports/E4.md`). 이 ROS2 포트는 `rejectWithF`가 이미 꺼져 있어서 대체할 대상이 없고, FB가 유일한 외곽점 필터다. 1a 기본선은 "FB(0.5~1 px) 유지 + 2-point 추가 여부"로 후속 실험 결과를 보고 정한다
  - **1b단계:** 키프레임 지도 + descriptor → **E7 중력 정렬 2-point 4-DoF PnP(`vio_pnp_ransac_up`, 자이로 적분 `up_c`; P3P 폴백은 실데이터에서 안전하지 않아 뺐다) 기반 자세 고정 재초기화** 우선 복구.
  - **2단계:** 1a/1b 실데이터 검증 후 남는 실패 구간(저텍스처·급회전 복귀 등)에 **Active Rescue**와 **E5 Direct(`sparse_align`) 조건부 폴백**(트랙 < 50일 때만, 평소 비용 0)을 추가한다.
- [x] **(리뷰 1순위) `track_bench` 전체 실행**(2026-12-04, `reports/E4.md`): 피라미드 3단에서는 예측 방식의 차이가 없다. FB(1 px)는 매 프레임 트랙의 8.6%를 버려 붕괴 프레임(트랙 < 50) 43.6회/시퀀스. 2-point만(gyro, FB 끔)이면 붕괴 2.2회, 트랙 1.3~1.5배, epi > 2 px 3.7% → 0.9%, LK 비용 절반. gyro 예측은 피라미드를 1단으로 줄일 때 붕괴를 135 → 91(EuRoC), 33.5 → 12.5(UZH)로 줄인다
  - [ ] VIO에 통합해 frontend 후보(2-point만 + gyro, 피라미드 2~3단 기본 vs 1단 비교) vs FB의 ATE와 발산률 비교. 채택은 이 결과로
    - 1차(VINS frontend, 혼돈 4개 시퀀스 ×3, `reports/E4.md`): FB 끔 + 2-point는 V2_03 불량 초기화 3/3, MH_05 +38%. FB 끔만 쓰면 V2_03 ATE 2.2배. 둘 다 기각한다. VINS는 매 프레임 보충하므로 FB가 붕괴로 이어지지 않는다
    - [x] 후속(2차): FB 0.5 + 2-point는 V2_03이 좋아지지만(0.324 → 0.244 m) MH_05 +19%, V2_01 +29%이고 재초기화 1/12라 보류한다. FB 끔 + 초기화 뒤 2-point는 V2_03 재초기화 7회로 기각한다(초기화 전 외곽점 제거가 없음)
    - [x] 3차 + 대조 실행: FB 1 px는 V2_03 −39%, FB 0.5 + 2-point는 −32%다. 하지만 둘 다 V2_01·V2_02가 나빠지고 시작 직후 재초기화가 1/3 났다. 현재 바이너리 기준선(`ft_base`)은 0/12다. **VINS는 FB 0.5 px를 유지한다.** FB 거리 분포상 3 px 이상은 이득이 작아(트랙 +1.9%p, 늘어난 트랙의 약 절반이 외곽점) 실험하지 않았다
      - 교훈: 이전 바이너리 기준선(`rep_rj`)과 비교하면 MH_05가 0.257 ↔ 0.319 m로 달라, 1·2차의 "MH_05 악화"는 기준선 차이였다. 앞으로 대조군은 같은 바이너리로 같은 시기에 돌린다. 반복이 같은 값을 내므로 시퀀스 수를 늘리거나 재생 조건을 흔든다
      - [ ] 1a 재초기화 게이트(첫 solve cost 검증)를 붙인 뒤 FB 1 px / FB + 2-point를 EuRoC 11개 전체에서 다시 비교한다 (불량 초기화가 모두 시작 0~6 s에 났다)
  - [ ] 2-point만 쓸 때 남는 에피폴라선 방향 오매칭을 pose-only가 받는지 확인
- [ ] 자이로 기반 KLT 초기값(회전 homography `K·R·K⁻¹`, 깊이를 아는 점은 IMU 예측 pose로 재투영)을 구현하고, 예측 없음 / 등속 외삽과 비교 (UZH-FPV 필수)
  - [x] 회전 전용 예측 구현(`vio/frontend.h`, 왜곡 포함 unproject → R → project), 합성 검증(`reports/E4.md`). 실데이터 비교는 위 track_bench 전체 실행으로
- [ ] 추적 손실과 실패 정책: 재검출, IMU-only 유지 시간 상한, 실패 판정(잔차, bias, IMU-only 구간 길이), 재초기화. 실패 횟수와 IMU-only 구간 길이 보고
- [ ] 자이로 KLT 초기값은 왜곡 포함 `unproject → R → project` 경로로(광각/어안, considerations 5). 반복적인 unproject는 저해상도 왜곡 LUT(7.1)로
- [ ] (내 제안) 예측 불확실성에 맞춘 KLT 시작 레벨: 자이로/IMU 예측이 좋으면(예측 공분산이 작으면) 상위 피라미드를 건너뛰고 낮은 레벨에서 시작. 상위 레벨 패치 축소(7.1)와 함께 측정
- [ ] KLT outlier 제거: Forward-Backward vs 자이로 보상 2-point RANSAC / pose-only 재투영 검정 (considerations 5)
  - [x] 2-point RANSAC(회전 전용 모델 포함) 구현과 합성 검증: 재현율 97~99.7%, 외점 유출은 에피폴라 한계(참 R,t) 근처. `track_bench --r2 1` 연결. 실데이터 비교 대기
- [ ] IC-KLT(키프레임 기준 패치의 gradient와 H⁻¹ 1회 계산, 7.1)와 기존 forward-additive KLT 비교: 연산량, 드리프트
- [ ] KLT 추적 안정성 ablation: 피라미드 스케일 배율(`2.0` vs `√2 ≈ 1.414`) vs `2.0` 피라미드 + IC-KLT 패치 Affine Warp(예측 포즈로 스케일·회전 보상). 트랙 생존율, 트랙 길이, 실패 횟수, 피라미드 생성/추적 연산량 및 이미지 접근량 비교 (considerations 5)
- [ ] 키프레임 검출: 격자 버킷팅 + 최소 거리, FAST vs GFTT, 빈 셀 ROI만 검출(lazy detection), 진행 방향 경계 우선, 신규 코너 sub-pixel 정밀화, 멀티레벨 검출(level 저장 → KLT 종료 레벨, 분산, BA 가중치) (considerations 5, 7.1)
- [ ] (내 제안) 트랙 품질 가중치: KLT 최종 잔차와 패치 최소 고유값으로 관측 σ를 조정해 BA/pose-only에 반영(추가 비용 거의 없음)
- [ ] 놓친 랜드마크 재투영 구출(10~30개만 국소 KLT 1~2회, 7.1): 왕복·회전 복귀 구간 장기 트랙
- [ ] 전처리 2단계: 지연 LUT vs 패치 정규화(zero-mean/ZNCC, `a·I+b`), 밝기 급변 시 LUT 리셋 규칙. 노출 시간 메타데이터 보정(7.1)은 EuRoC/UZH-FPV에 노출값이 없으므로 타겟 센서 단계로
- [ ] depth filter vs KLT 트랙 다중 뷰 삼각측량, 순수 회전/정지/저시차 구간 seed 갱신 보류 (considerations 5)
  - [x] 다시점 삼각측량과 역깊이 seed(Vogiatzis) 구현과 합성 검증. seed는 과신한다(수렴비 1000에서 3σ 포함 62%)
  - [ ] seed 공분산이 BA prior로 들어가지 못하게 코드에서 막는다(초기 깊이로만 사용, API 주석과 검사)
- [x] pose-only GN: Huber + outlier 제거, IMU 예측 prior 가중치, "최신 BA 완료 KF 상태 + 이후 preintegration" 기준 인터페이스(비동기 BA 대비) (considerations 5). 합성 검증(`reports/E4.md`)
  - [ ] 연산 절감: 점·반복당 mul 약 240. Jacobian 고정 GN(첫 반복 Jacobian 재사용)과 정확도·연산 비교
  - [ ] 실데이터: VINS 키프레임 사이 프레임에서 pose-only 출력 vs GT
- [ ] 키프레임 정책과 정지 판정(ZUPT 연계), 초기화 트리거는 자이로 보상 잔여 광류(평행이동 시차) 기준(7.3), MH_04식 시작 직후 흔들림 대응
- [ ] 동적 물체 사전 마스킹(자이로 보상 후 다수와 불일치하는 광류, 7.3)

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
- **진행 (2026-12-04): 기하 검증 코어 구현, 합성 검증** → [reports/E7.md](reports/E7.md)
  - `vio_p3p`(Lambda Twist, float32), `vio_pnp_ransac`(4점 샘플, MSAC, 경쟁 가설 탐색, pose-only 다듬기, 수락 판정).
  - 합성: 외곽점 50%까지 50/50 성공. 잘못된 지도 600회와 반복 구조 50% 50회에서 오수락 0. 시도당 mul 약 1.4 M.
  - 다음:
    - [x] 중력 고정 2점 절대 자세(`vio_p2p_up`, `vio_pnp_ransac_up`): 외곽점 80%에서 45/50(P3P 31/50), 50%에서 반복 159(P3P 1044), RANSAC 연산 1/8, 오수락 0. 가설만 자세 오차 2σ로 넓힌 임계로 매기고, 다듬은 자세가 IMU 중력과 2° 넘게 다르면 거부(`reports/E7.md`). IMU 자세가 있으면 기본 방식으로 쓴다
    - [x] σ_tilt 실측: 자이로 적분 `up_c`로 0.06~0.6°(p50), 원시 가속도는 MAV에서 4.8°(`reports/E7.md` 1b 절)
    - [x] descriptor(ORB + 해밍, `vio_match_nn2`) 매칭과 GT 자세 위 키프레임 지도로 EuRoC 벤치(1b 절). [ ] VIO 지도, 저장/불러오기
    - [ ] **OpenLORIS 다중 세션 벤치(평가 1순위):** 같은 장소(office/home/cafe)의 한 시퀀스로 지도를 만들고 다른 시퀀스에서 재위치추정. 성공률, 오수락, 오차를 GT로 잰다. EuRoC 평가보다 제품(로봇청소기 전원 켜기, kidnapped)에 가깝다
    - [x] 수락 판정을 실데이터로 점검: 경쟁 가설은 다듬은 뒤 비교하고, σ에 max(1, rms)를 곱한다. 임계(σ_pos 0.10 m, 비율 2)는 유지. 정상 수락의 오차 / σ는 여전히 p90 3.8로 낙관적이다
- **추가 ablation 후보:** orientation histogram 사전 필터(considerations 6: RANSAC 반복 수, 성공률, 오검출률), 경량 전역 기술자로 1차 Top-K(저해상도 썸네일 SAD 또는 KF ORB 비트 다수결 32 B/KF, 7.3) vs BoW.

### 병행 트랙: 로컬 매핑 (3D Projective TSDF → 2D z-band ESDF)

VIO 코어와 인터페이스가 `(pose, depth) → 2D ESDF / costmap`으로 분리되므로 E3~E7과 독립적으로 병행 프로토타이핑 가능.

- **목표:** ROS2 Nav2(장애물 회피·경로 계획)에 직접 넘길 수 있는 저메모리·규칙적 메모리 접근 기반 로컬 TSDF/ESDF 알고리즘 검증.
- **구성:**
  - **1단계 (3D Voxel-centric Projective TSDF):** 고정 크기 voxel block(`8×8×8` 또는 `16×16×16`) 단위로 depth 프레임 투영 및 truncated SDF 가중 평균 누적.
  - **2단계 (2D z-band 투영 + 2D ESDF):** 로봇 차체 높이 대역($z \in [z_{\min}, z_{\max}]$)을 2D occupancy 격자(예: `128×128`, 5 cm 해상도 = 6.4 m × 6.4 m)로 투영한 뒤 Separable 1D EDT(Felzenszwalb-Huttenlocher) 또는 2D Chamfer/Fast Sweeping으로 2D ESDF 산출.
  - **3D ESDF 확장(필요 시):** 우선순위 큐 기반 Wavefront 대신 3D Chamfer/Fast Sweeping 또는 3-pass Separable 1D EDT 비교.
- **할 일:**
  - [x] 1차 구현 + 합성 검증(`reports/mapping.md`): `vio/tsdf.h`(블록 풀 + 해시, 투영 갱신, 실루엣 건너뛰기, 끝점 hits, 축출), `vio/esdf2d.h`(z-band, 정확 EDT, Chamfer, Nav2 costmap). 합성 방: 장애물 구멍 0/552, trunc 밖 오탐 0, ESDF 오차 5 mm
  - [ ] 실데이터 프로토타입: TUM RGB-D 대신 OpenLORIS D435i 정렬 깊이 + GT pose(지상 로봇, 변환기에 깊이 출력 추가)
  - [x] 2D EDT(정확) vs Chamfer 3×3/5×5: 과대추정 평균 4.6/1.1%, 최대 8.2/2.7%. 128×128 정확 EDT mul 98 k + add 340 k + div 91 k
  - [ ] Fast Sweeping 비교
  - [ ] block 크기(`8³` vs `16³`) 및 truncation 거리/해상도별 메모리·정확도 트레이드오프 측정
  - [ ] (리뷰) z-band를 로봇 base 기준으로: 지금은 월드 z라 경사로·문턱에서 로봇이 기울면 대역이 어긋난다. 복셀 z 대신 base 좌표계 높이(또는 지면 추정 기준)로 투영
  - [ ] (리뷰) 복셀당 1/z 나눗셈 제거: 블록 단위 frustum 컬링, 블록 안 증분 투영, 역수 LUT
  - [ ] (리뷰) VIO 연동: 재초기화나 큰 자세 수정(재위치추정, 루프)이 오면 로컬 맵을 비우거나 블록 pose를 보정. 지금은 연결이 없다

### 실내 지상 로봇 VIO 확장 (E3/E4 이후 옵션 트랙)

일반 6-DoF 3D VIO 코어(E3~E7)를 유지하되, 실내 지상 로봇(등속 직진·정지·제자리 회전이 많은 환경)을 위한 선택적 factor와 보조 모듈을 붙인다. (자이로 기반 KLT는 E4, 재위치 추정은 E7에서 선행)

- **배경:** 지상 주행은 가속도 여기가 부족해 단안+IMU 스케일이 표류하기 쉽고, 문턱·경사로·진동 때문에 3-DoF 하드 고정은 위험하다.
- **할 일:**
  - [x] 실내 지상 로봇 벤치마크 데이터셋 선정: OpenLORIS-Scene 14개 시퀀스 변환 완료(T265 stereo/IMU, D435i, 휠 odom, GT, `reports/openloris.md`)
  - [ ] 시간 동기화 확인: T265 카메라, T265 IMU(자이로 200 Hz, 가속도 62 Hz 보간 병합), 휠 odom, GT 시계가 같은지. 회전 구간 자이로 적분 vs 영상 회전 상호상관으로 td 추정
  - [ ] VINS 기준선(T265 stereo/mono + IMU) 실행과 ATE(`gt_imu.csv` 기준, 레버암 0.927 m 주의). 평면 운동이라 IMU 초기화가 불안정할 수 있는지 먼저 본다
  - [ ] 휠 odom 기반 실패 감지: 휠 속도와 VIO 속도(base 좌표계로 변환)의 불일치가 K회 연속이면 실패. 속도 상한·위치 도약 규칙의 지상 로봇판. 미끄러짐(휠 공회전)과 구분할 임계 측정
  - [ ] E3 최적화기에 옵션 factor 확장점 반영: **ZUPT**(정지 시 $v=0$ soft prior + 키프레임/BA 중단), **평면 주행 soft prior**(z/roll/pitch 약한 공분산), **wheel odom preintegration factor**, **depth factor**
  - [ ] 단안+IMU 기본선 대비 옵션 factor 조합별 ATE·스케일 오차·연산량 변화 비교

### Sparse Stereo VIO 옵션 확장 (착탈식, 단안 코어 비침습)

기존 벤치마크(EuRoC, UZH-FPV, OpenLORIS)가 모두 스테레오를 제공하므로, 단안 코어를 완성한 뒤 **켜고 끄기 쉬운 착탈식 옵션**으로 확장한다. (Dense Stereo는 SP250 연산·DDR 부담과 흰 벽 구멍 한계로 TSDF용으로는 제외하고, 로컬 매핑은 ToF/RGB-D 깊이에 맡긴다.)

- **비침습 설계 원칙:**
  - `BaState`(`nv=99`), IMU preintegration, Marginalization(`BaPrior`/QR), `LDLᵀ` 솔버, E5/E7/로컬 매핑은 **변경 없음**.
  - `BaProblem`에 `const uint8_t *obs_cam`(`NULL`이면 기존 단안과 동일) 및 고정 extrinsic `(R_rl, t_rl)`만 추가.
  - 동일 키프레임 좌→우 관측(`obs_kf == host`, `cam == 1`)은 포즈에 무관하고 역깊이 $\rho_p$에만 의존($X' = R_{rl} b_p + \rho_p t_{rl}$)하므로 `S`/`W` 변경 없이 점 스칼라 항 `V_p`(1×1)만 갱신.
- **할 일:**
  - [ ] Frontend: `has_stereo == 1`일 때 키프레임에서 우측 이미지에 좌→우 매칭(epipolar 탐색 또는 KLT)으로 즉시 metric `inv_depth` 초기화
  - [ ] Backend: `BaProblem.obs_cam` + `(R_rl, t_rl)` 지원 추가(동일 KF 좌–우 관측 우선, 타 KF 우측 관측은 옵션 비교)
  - [ ] 초기화 분기: `has_stereo == 1`일 때 첫 키프레임부터 즉시 스케일 확정(단안 SfM 초기화 대기 생략)
  - [ ] EuRoC · UZH-FPV · OpenLORIS에서 단안+IMU 대비 Sparse Stereo+IMU의 ATE, 초기화 실패율, 스케일 표류, 추가 연산량 비교

## 장기 (타겟 센서 확정 후)

- [ ] rolling shutter 1차 보정(행 좌표 비례 포즈 보간, 7.3), 노출 시간 메타데이터 보정(7.1)

## 정리/결정 대기

- [x] `docker/`, `scripts/`, `tools/` 커밋. `configs/`는 생성물(VINS 설정은 GPL 템플릿 파생)이라 제외
- [x] `results/`: 궤적, `vins_stats.csv`, 요약 표만 커밋. 로그, 설정 복사본, `vio.csv`, Basalt `stats_*.ubjson` 등은 `.gitignore`
