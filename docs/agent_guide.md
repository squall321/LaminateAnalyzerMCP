# 에이전트 사용 가이드 (agent_guide)

LLM 에이전트가 laminate-analyzer를 (materialtwin과 함께) 쓰는 표준 절차. 서버 instructions와
`laminate://guide` 리소스의 확장판이다.

## 0. 철칙

1. **ABD·중립면·지표를 암산하지 않는다.** 수치는 전부 Tool 호출로 얻는다.
2. 응답의 `warnings`(특히 W110 단위 의심)와 `assumptions`는 사용자 보고에 반드시 포함한다.
3. `payload_hash`를 보고서에 남기면 동일 입력 재현이 보장된다(결정론 서버).
4. 스키마가 헷갈리면 `get_reference_cases()` 예시를 그대로 따라 만든다.

## 1. 규약 3줄 요약

- `laminae[0]` = **최하단** ply. 각도는 deg, +x→섬유 1축 CCW 양수.
- `unit_system` 필수. `"SI"`(Pa·m·kg/m³) 또는 `"SI_mm"`(MPa·mm·t/mm³).
- 하중 N·M은 **단위 폭당** 물리량 (N: N/m|N/mm, M: 둘 다 N).

## 2. 표준 플로우

| 상황 | 호출 |
|---|---|
| "이 적층 평가해줘" | `analyze_laminate(laminate)` 원샷 |
| 기준 만족 판정 | `evaluate_laminate(laminate, criteria={"max_coupling_ratio":0.05, "min_quasi_isotropy_score":0.9})` |
| 하중 응답/유효 강성 | `solve_load_response(laminate, loads={"N":[100,0,0]})` |
| 후보 N개 탐색 | 후보 생성(에이전트) → `batch_evaluate_laminates(candidates)` → 상위만 `analyze_laminate` |
| 공차 강건성 | `run_sensitivity_analysis(laminate)` |
| 보고서 | `generate_design_report(laminate, criteria, language="ko")` → report_markdown 저장 |
| 적층안 건전성 1차 검토 | `check_design_rules(laminate)` — 대칭·밸런스·10%·인접각·연속·외층 관례 |
| 층별 응력·파손 | `recover_ply_stresses(laminate, loads, delta_T?)` — strength 있으면 Tsai-Wu R·FPF |
| 한계하중(첫 파손 이후) | `run_progressive_failure(laminate, loads)` → ultimate_R |
| 좌굴·공진 | `compute_buckling(laminate, panel, ...)` / `compute_natural_frequencies(laminate, panel)` |
| 열·흡습 휨 | `compute_thermal_response(laminate, delta_T=, delta_C=, panel=)` (+`homogenize_layer`) |

설계 최적화 루프는 서버가 아니라 **에이전트가 돈다**. 후보를 만들고 batch로 치고 선별을 반복한다.

## 3. materialtwin 연계 — 물성을 모를 때

재료 해석 체인(계획서 §16.3)의 실행 절차.

1. `materialtwin`의 `list_materials(query="AL6061")` 또는 `search_by_property("E_GPa", ...)`
   (참고: list 반환 tool은 MCP가 **원소별 content 항목**으로 직렬화한다 — 첫 항목만 읽지 말 것)
2. `get_material(id)` — **valid=true 시험만** 채택, confidence 확인
3. **단위 브리지: materialtwin의 `E_GPa` × 1000 = SI_mm의 MPa.** (×1000 실수하면
   laminate 쪽 W110이 잡아준다 — 경고가 뜨면 즉시 재검토)
4. 인장시험은 E만 준다. ν·G는 가정값을 쓰고 다음처럼 표기한다.

```json
{"type": "isotropic", "E": 68900.0, "nu": 0.33, "name": "AL6061-T6",
 "source": {"type": "assumed", "ref": "materialtwin:material/12/test/34 (E measured, nu assumed 0.33)",
            "confidence": "high"}}
```

→ 응답에 W120 경고와 assumptions 줄이 생겨 가정이 추적된다.

5. 해석 카드가 필요하면 다시 materialtwin의 `get_mat_card(test_id, units=...)`로 마무리
   (재료 실측 → ply 카드 → 적층 해석 → LS-DYNA 카드의 digital thread).

## 4. 오류 자가 복구

모든 오류는 `{code, message, field, suggestion}` — **suggestion을 그대로 수행하고 재호출**하면 된다.

| 자주 만나는 코드 | 대응 |
|---|---|
| E101 | unit_system을 "SI" 또는 "SI_mm"로 명시 |
| E100 (field 참조) | 해당 필드 타입/형식 수정. 예시는 get_reference_cases |
| E201 | \|ν₁₂\| < √(E₁/E₂) 위반 — 물성 재확인 |
| W110 | 단위 자릿수 의심 — GPa/MPa/Pa 혼동 여부를 사용자에게 확인 |
| E500 | ply 수·배치 크기를 줄여 분할 호출 |

## 5. 결과 해석 요령

- `coupling_ratio` ≥ 0.2 (W200): 경화 후 뒤틀림·해석 커플링 위험 — 대칭화 권고.
- `dominant_coupling_terms`: 어느 B 성분이 비대칭의 주범인지 — B16/B26이면 앵글플라이 반대칭성.
- `ns_offset_ratio`: 0에서 멀수록 강성 비대칭. beam 관점 중립축 이동량은 `compute_neutral_axis`.
- `quasi_isotropy_score` > 0.95: 면내 준등방 — 방향성 요구가 없으면 무난.
- 대칭 적층에서 B≈0, ζ=0.5는 **정상**이다(버그 아님).

## 6. HEAXHub(hwax) 경유 접속

로컬 stdio 대신 포털 배포본을 쓸 때.

```bash
claude mcp add --transport http laminate-analyzer \
  <포털베이스>/apps/laminate_analyzer_mcp/mcp
```

같은 방식으로 materialtwin도 슬러그 주소로 접속 가능해지면 두 서버 모두 IP 없이 연결된다.

## 7. 열 휨(PCB warpage)과 크랙 차폐 워크플로 (v0.3.0)

**PCB 리플로우 휨 경향** — 동박률이 층마다 다른 기판.

1. 각 동박층: `homogenize_layer([{Cu(E=110000, ν=0.34, α=17e-6), f=동박률}, {수지(E=3500, ν=0.35, α=60e-6), f=1−동박률}])`
2. 유전체 층은 α 포함 물성으로 직접 입력 → laminae 구성 (비대칭 동박 분포가 휨의 원인)
3. `compute_thermal_response(laminate, delta_T=+235(리플로우) 또는 −(경화 냉각), panel={"Lx":100,"Ly":60})`
   → `warpage.range`(coplanarity), `effective_cte`, ply 잔류응력. Tg 이상 α 급변은 미반영(가정 명시됨)
4. 경향 탐색: 동박률·두께를 바꿔가며 재호출 — 결정론이라 비교가 곧 감도

**크랙 차폐(보호층/피보호층)** — 예: PSA/UTG유리/PSA.

1. 보호층 material에 `viscoelastic: {E0, Einf, tau_s}` (materialtwin 완화시험 값 그대로)
2. `assess_crack_shielding(laminate, target_ply=유리, fracture={"applied_strain":..., "gamma_target":..., "gamma_interface":..., "gamma_next_layer":...})`
3. 해석 요령: `initiation_threshold.sigma_critical`(박층일수록↑ — h 절반이면 ×√2),
   Dundurs α>0이면 유연 이웃이라 개구 증폭 경향, `interface_deflection`(Γi/Γℓ<0.25 → 계면에서 저지),
   `viscoelastic.transfer_length_growth`(이완 후 구속 저하 √(E0/E∞)) — 시간·고온에서 차폐가 얼마나 풀리는지

## 8. 스프린트 A 도구 사용 요령 (v0.5.0)

**check_design_rules** — 아이디어 단계의 첫 관문. severity가 `hard`인 위반(대칭·밸런스)은
설계 결함으로 다루고, `guideline`은 검토 신호로만 다룬다(불합격 아님). 각 항목의
found/why_it_matters/fix_hint를 그대로 사용자에게 전달하면 근거 있는 설명이 된다.
`single_ply_angle_group`은 판정이 아니라 방향 분포 요약(info)이다.

**compute_buckling / compute_natural_frequencies** — `panel={"Lx","Ly"}` 필수(길이 단위).
좌굴은 **압축을 양수**로 보며 `load_ratio = Ny/Nx` 다. 전단(Nxy)이 섞이면 `loads` 로 준다(§25).
`applied_Nx`를 주면 margin.factor = N_cr/Nx. 진동은 **전 ply에 rho** 필요.
경계조건의 기본값은 4변 단순지지다 — 실제 경계가 고정단이면 보수적(낮게) 나온다.
다른 경계는 `boundary` 로 준다(§17·§30).
응답의 `mode.at_scan_boundary`가 true면 스캔 상한에 걸린 것이니 결과를 과신하지 말 것(W130 동반).
비대칭 적층은 축소강성 D*로 근사되며 W130이 함께 온다.

**run_progressive_failure** — `ultimate_R`이 핵심: 입력 하중 패턴의 **최대 지지 배수**다
(loads×ultimate_R = 한계하중). `events`는 사건 순서(ply·모드·R)이고, `termination`이
`load_carrying_collapse`면 강성 붕괴로 정상 종료된 것이다. 첫 파손의 상세(위치·양 기준)는
`recover_ply_stresses`로 따로 본다. strength 없는 ply는 탄성 유지(비파손)로 가정된다.

**흡습(delta_C)** — `compute_thermal_response`에 `delta_C` [%M]와 재료 `beta`(또는 beta1/beta2)를
주면 열과 동일한 기계로 계산된다. ΔT와 ΔC를 함께 주면 총 응답만 반환한다(유효 계수는 분리 호출).

**공통 함정** — 이 도구들은 CLT 기반이라 두꺼운 판·샌드위치 코어(횡전단 지배)에서는 부정확하다.
응답의 `assumptions`와 W130 경고를 반드시 사용자에게 전달할 것.

## 9. 층간·감쇠·두께 한계 (v0.6.0)

**compute_interlaminar_stresses** — `shear={"Vx","Vy"}`는 **굽힘 모멘트의 공간 구배(전단력)**이지
면내 전단(Nxy)이 아니다. 반환의 `critical_location`이 최악 지점(계면 또는 ply 내부)이며
margin<1이면 박리 예상. `ilss_unevaluated`가 있으면 그 위치는 강도 미입력이라 평가에서 빠진
것이니 최악이 바뀔 수 있다고 보고할 것. 자유단 순위는 정성 지표(W130 동반).

**감쇠·횡전단** — `compute_natural_frequencies`가 전 ply에 loss_factor가 있으면 1차 모드 기준
모달 η와 Q를 준다(일부만 주면 W120으로 알림). `transverse_shear.R_s`는 **임계 모드 기준**이며
0.02를 넘으면 CLT가 비보수적이라는 뜻 — corrected_f1_hz·corrected_N_cr을 함께 보고할 것.
샌드위치는 A55가 코어 전단에 지배되어 R_s가 크게 나오는 것이 정상이다(CLT 한계의 정량 신호).

## 10. 피로 (v0.7.0)

`estimate_fatigue_life(laminate, loads_max, loads_min?)` — 각 ply에 `strength`와
`fatigue{model_type:"log_linear"|"basquin", k|b}`가 있어야 한다(둘 중 하나라도 없는 ply는
평가에서 빠지고 **W120으로 경고** — 그 ply가 임계면 수명이 과대평가이므로 반드시 사용자에게 전달).

- **사이클 표현**: `loads_min` 생략 = 영-인장(R=0). 완전반복(R=−1)은 `loads_min`에 부호 반대
  하중을 명시한다 — 이게 보통 가장 가혹하다. 압축 전용(0→−200)도 표현 가능하며,
  두 인자의 순서는 결과에 영향을 주지 않는다.
- **해석**: `governing_component`(σ1=섬유, σ2=횡/기지, τ12=전단)가 어느 손상 모드인지 알려준다.
  CFRP 인장 피로는 보통 σ2(기지) 지배 — 이건 정적 FPF와 같은 물리다.
- **한계 보고 필수**: 등진폭·비례하중 1차 근사이고, S-N은 시험 데이터 범위(1e4~1e7) 밖에서
  외삽이다. 큰 N은 자릿수만 참고하라고 전할 것. `at_cap=true`는 사실상 무한수명 신호.

## 11. 기하 비선형 — 선형 CLT가 깨지는 영역 (v0.8.0)

**언제 넘어가야 하는가.** `compute_thermal_response`가 panel을 받으면 `warpage.w_over_thickness`를
같이 준다. **이 값이 0.3을 넘으면 선형 결과를 그대로 보고하지 말 것** — W130으로도 알린다.
소변형 가정을 벗어나 실제 곡률은 그보다 작고, 비대칭 적층이면 형상 자체가 다를 수 있다.

**`compute_bistable_shapes(laminate, panel, delta_T)`** — 비대칭 적층의 경화 후 실제 형상.
선형 CLT는 판 크기와 무관하게 **안장 하나**만 준다. 실제로는 판이 임계 크기를 넘으면 안장이
불안정해지고 서로 거울상인 **원통 두 개**로 분기한다. 원통은 전개 가능면이라 막 에너지 벌점이
없고 안장은 L⁴ 벌점을 받는 것이 원인이다.

- 실측 예: [0/90] CFRP 0.25mm, ΔT=−150K → 임계 한 변 **18.9mm**. 100mm 판이면 이미 쌍안정이고,
  선형이 준 안장 κ=∓10.2 [1/m]는 실현되지 않는다(실제는 원통 κ=−9.90, +0.003).
- `critical_panel`은 종횡비를 유지한 채 판을 키울 때의 분기점이다. **두께에 정비례**하므로
  얇을수록 작은 판에서 쌍안정이 된다.
- `energy_barrier`는 스냅스루를 막는 장벽(단위면적). **스냅 하중 자체는 주지 않는다** — 그건
  하중 인가 평형 추적이 필요하다. 액추에이터 설계 질문이면 이 한계를 먼저 알릴 것.
- **한계**: κxy = 0 이라 **비틀림 형상을 표현하지 못한다**. 선형 CLT의 |κxy|/max(|κx|,|κy|) 로
  판정해 0.05 초과면 W130, **0.3 초과면 "형상 판정을 신뢰하지 말 것"** 이 뜬다 — 그때는
  `compute_thermal_response` 의 κ 3성분을 대신 보고할 것. `linear_reference.kappa_xy` 로 직접
  대조할 수 있다. (적대 검증 전에는 A/B/D 의 16·26 성분비라는 대리지표를 써서 [0/90/45/90]
  같은 케이스를 통째로 놓쳤다.)
- `energy_barrier.min_barrier` 가 스냅스루 지배 장벽이다 — **얕은 우물이 먼저 넘어간다**.
  `per_stable_shape` 로 형상별 장벽을 볼 수 있다. 가장 깊은 우물 기준 단일 값을 쓰면 최대
  19배 낙관적이 된다.
- `stability` 가 `marginal` 인 정지점이 있으면 판이 분기점 바로 근처라 안정성 단정이 무의미하다
  — `stable_count` 를 그대로 보고하지 말 것.

**`compute_large_deflection(laminate, panel, pressure, edge_condition)`** — w > h 영역의 처짐.
선형은 w ∝ q 지만 막 신장이 개입하면 실제 처짐이 훨씬 작아진다(`stiffening_ratio`가 그 배수).

- **`edge_condition`이 지배적 가정이다.** movable(면내 이동 자유, 기본·보수적) vs immovable
  (면내 구속)에서 β가 등방 정사각 기준 3.86배 차이난다. 실제 경계를 모르면 **두 극단을 모두
  돌려 범위로 보고할 것.**
- `w/h < 0.3` 이면 선형으로 충분하다고, `w/h > 3` 이면 1항 근사 범위를 벗어났다고 W130이 뜬다.

**`compute_postbuckling(laminate, panel, applied_Nx)`** — `compute_buckling`은 N_cr까지만 답한다.
박판은 좌굴 후에도 하중을 더 받으며, 면내 접선강성이 떨어지고 하중이 가장자리로 재분배된다.
`stiffness_ratio`, `effective_width_ratio`(b_eff/b=√(N_cr/N)), `amplitude_over_thickness`를 준다.
N_cr·모드는 `compute_buckling`과 동일하다.

- **강성비는 2축 하중비 R = Ny/Nx 에 크게 좌우된다.** 등방 정사각 R=0 에서 정확히 0.5 지만
  R=1(2축 등압축)에서 0.26, R=2 에서 0.12 로 떨어진다. R 을 안 넣고 0.5 를 가정하면 남은
  강성을 최대 4배 과대평가한다.
- 종횡비가 크거나(>2) A16/A26 이 유의한 불균형 적층이면 1항 근사 오차를 W130으로 알린다.

**`solve_nonlinear_shear_response(laminate, loads)`** — 위 셋은 **기하** 비선형(형상이 커서
생기는 것)이고 이것은 **재료** 비선형이다. UD 복합재의 면내 전단은 기지 지배라 뚜렷이
비선형이라(γ12 = τ12/G12 + S6666·τ12³), 전단 지배 적층에서는 이쪽이 훨씬 크게 작용한다.

- 실측 예: [±45]s CFRP에 Nx=50 N/mm → ply τ12 = 50 MPa, 할선 G12가 선형의 58%,
  적층 **Ex가 선형의 61%**. 선형 CLT만 믿으면 강성을 60% 과대평가한다.
- ply에 `material.shear_nonlinear = {"S6666": ...}` 필요. 단위 **1/응력³**
  (SI: 1/Pa³, SI_mm: 1/MPa³, CFRP는 1/MPa³ 기준 1e-8 자릿수). 없는 ply는 선형으로 두고 W120.
- **재미있는 불변식**: [±45]에서 적층 Gxy는 전혀 안 변하고 Ex만 떨어진다(45°에서 Q̄66의
  Q66 의존이 정확히 상쇄되기 때문). 전단 비선형이 적층 수준에서 어디로 나타나는지는
  적층각에 따라 완전히 다르다 — 직관으로 넘겨짚지 말 것.
- **필수 주의**: 3차식에는 강도 한계가 없어 **파손 이후에도 계속 답을 낸다**.
  γ12 > 0.05 면 W130이 뜬다 — 그때는 `recover_ply_stresses`로 파손 판정을 반드시 병행하고,
  사용자에게 "이 값은 이미 파손했을 영역"이라고 전할 것.
- `solve_load_response`에 shear_nonlinear 물성이 있는 적층을 넣으면 W130으로 이 도구를 가리킨다.

**공통 주의.** §18 도구는 §17까지와 달리 **폐형해가 아니라 Rayleigh–Ritz/Galerkin 저차 근사**다.
분기·임계값·경향은 신뢰하되 **절대값은 FE 대비 오차**가 있다(선형 극한에서도 등방 정사각 +2.4%).
응답의 assumptions를 반드시 함께 보고할 것.

## 11. REST 표면 (v0.7.2) — MCP가 없는 소비자용

같은 서버가 두 표면을 제공한다. 계산·검증·응답 envelope는 동일하다.

| 목적 | REST |
|---|---|
| 어떤 도구가 있나 | `GET /api/v1/tools` — 21종의 이름·설명·입력 JSON Schema |
| 한 도구 상세 | `GET /api/v1/tools/{name}` |
| 실행 | `POST /api/v1/tools/{name}` (본문 = 인자 객체) |
| 사용 규약 | `GET /api/v1/guide` (laminate://guide와 동일) |
| 서버 정보 | `GET /api/v1/info` · 대화형 문서 `/docs` |

HTTP 코드 규약: 계산 오류는 **200 + envelope**(status=error, errors[].suggestion으로 자가 복구),
없는 도구는 404, 인자가 스키마와 안 맞으면 422. 도구는 MCP 레지스트리를 단일 소스로 쓰므로
새 도구를 추가하면 REST에 자동 반영된다.

## 12. 자유 가장자리 박리 (v0.10.0) — 면내가 통과해도 여기서 먼저 뜯긴다

**언제 반드시 호출해야 하는가.** `recover_ply_stresses` 가 "여유 있음"이라고 답했을 때,
적층에 **각도 차가 큰 계면**이 있으면 그것만으로 안전을 보고하지 말 것.
실측: `[±30/90]s` 에 Nx=150 N/mm — 면내 Tsai-Wu R = 1.33("33% 여유")인데
현실적 G_Ic = 0.10 N/mm 기준 **가장자리 개시 여유는 0.91 로 이미 넘었다.**

`assess_free_edge_delamination(laminate, loads, fracture?)` — O'Brien 폐형해
G = (ε_x²·h/2)·(E_LAM − E*), ε_c = √(2G_c/(h·ΔE)). 박리 길이에 무관해 임계 변형률이
닫힌 형태로 나온다.

- `fracture={"G_c": ...}` 를 주면 계면별 **개시 변형률과 여유율**까지, 없으면 G 순위만이다
  (W120으로 알린다). G_c 단위는 SI: J/m², SI_mm: N/mm. 탄소/에폭시 G_Ic ≈ 0.1~0.3 N/mm.
- **`dominant_driver` 가 핵심 정보다.** `peel`(σz 개구) / `transverse_shear`(τyz) /
  `in_plane_shear`(τxz) / `none`. `[±45]` 계열은 σy 가 0이라 **전단 지배**,
  `[0/90]` 계열 중앙면은 **peel 지배**로 갈린다 — 직관으로 넘겨짚지 말 것.
- `G > 0` 인데 `dominant_driver: none` 이면 그 계면은 **재료 불연속이 없어 실제 개시가
  어렵다**는 뜻이다(예: `[±45]s` 의 −45/−45 중앙면). 에너지는 있지만 구동력이 없다.
- **`model_valid: false` + `G: null` 은 "안전"이 아니다.** 비대칭 적층에서 ΔE < 0 이면
  이 모델이 적용되지 않는다는 뜻이다. 사용자에게 "이 계면은 판정할 수 없다"고 전할 것.
- **혼합모드 분리를 하지 않는다.** 총 G 만 준다. G_Ic ≪ G_IIc 이므로 보수적으로
  G_Ic 를 넣어 판정하고, 그 사실을 보고에 반드시 포함할 것.
- 구동력은 경계층 평형 논증에서 나온 크기 규모 지표다 — 실제 자유 가장자리 응력은
  특이점을 갖는 3D 문제라 개시 계면이 다를 수 있다(W130).

## 13. 물성 체인과 게이트 (v0.11.0)

**ply 물성을 모를 때 — `derive_lamina_from_constituents(fiber, matrix, Vf)`**
섬유+수지에서 직교이방 lamina 를 만든다. materialtwin 실측 수지 → 이 도구 → 적층 해석으로
체인이 이어진다. **반드시 `bounds`(Reuss–Voigt)를 함께 보고할 것** — E2·G12 는 기지 지배라
불확실성이 크다(AS4/3501-6 에서 G12 가 문헌 대비 42% 낮게 나온다). 실측이 있으면 그걸 쓰고,
없으면 ξ 를 역보정하라.
⚠ **`homogenize_layer` 를 UD ply 생성에 쓰지 말 것.** 등방 Voigt 병렬이라 섬유/수지에 넣으면
E2 를 15배 과대, α2 를 260배 과소로 준다. 그 도구의 `scope` 필드가 용도를 명시한다.

**흡습에 시간이 필요할 때 — `compute_moisture_uptake(laminate, diffusion, time_s?, mode?)`**
τ = D·t/h² 하나가 지배한다 — **두께가 2배면 시간이 4배**다. `mode="desorption"` 이 베이크다.
결과의 `delta_C_for_thermal_tool` 을 `compute_thermal_response(delta_C=...)` 에 그대로 넘겨라.

**경계조건 — `boundary="clamped"`**
`compute_buckling`·`compute_natural_frequencies` 가 지원한다. 실제 패널이 고정단에 가까우면
N_cr 이 2.5배 달라진다. **단 고정단 좌굴값은 1항 Ritz 상계라 +6.6% 비보수다** — SS 값을 하한으로
함께 보고해 참값을 감싸라. 진동수는 정확도가 좋다(1항 근사가 수렴값보다 +0.8% 안으로 높다 —
CCCC 비 1.8293 대 1.8230).
`panel` 에 `Lx`/`Ly` 외의 키를 넣으면 E100 이다 — 경계조건은 `boundary` 인자로 준다.

## 14. 반드시 함께 봐야 하는 조합 (조용한 오답 방지)

이 서버가 **자신 있게 답하는데 틀릴 수 있는** 자리들이다. 실측으로 확인된 것만 적는다.

| 상황 | 단독 호출이 주는 답 | 실제 | 대응 |
|---|---|---|---|
| **면내 압축** | `recover_ply_stresses` 가 R=7.07 "7배 여유" | 좌굴 여유 0.017 (**410배 모순**) | `panel` 을 함께 주면 `governing_mode` 가 정렬해 준다. 안 주면 W130 |
| **대칭 적층 가열** | `compute_thermal_response` warpage 7e-16 "무시 가능" | 면내 구속 시 **ΔT_cr = 24.9 K** | `panel` 을 주면 `restrained_buckling` 이 나온다 |
| **면내 인장 + 각도 차 큰 계면** | 면내 R=1.33 "33% 여유" | 가장자리 개시 여유 0.91 | `assess_free_edge_delamination` |
| **전단 지배 적층** | `solve_load_response` 선형 Ex | 실제 Ex 61% | `solve_nonlinear_shear_response` |
| **얇은 비대칭 적층 냉각** | 선형 안장 곡률 | 원통 두 개로 분기 | `compute_bistable_shapes` |

압축 하중을 받으면 **강도만 보고하지 말 것.** 열해석에서 "휨 없음"이 나오면 **구속 조건을 확인할 것.**

## 15. 열잔류와 혼합모드 (v0.12.0)

**경화 냉각 잔류를 빼면 파손·피로가 통째로 비보수다.**
`run_progressive_failure`·`estimate_fatigue_life` 에 `delta_T` 를 반드시 넘겨라.
실측 [0/90]s CFRP: ΔT=−150 K 에서 **FPF 하중이 81% 낮아지고**, 피로 수명은
1.23e8 → 1 회로 무너진다(90° 층 횡인장 잔류가 Yt 여유를 거의 다 먹는다).
CTE 가 있는데 `delta_T` 를 안 주면 W130 이 뜬다 — 그 경고를 무시하지 말 것.
`first_ply_failure_R = 0` 은 **기계 하중 없이 잔류만으로 이미 파손**이라는 뜻이다.

**박리 인성은 모드를 갈라 줘야 정확하다.**
`assess_free_edge_delamination` 의 `fracture` 에 `{G_Ic, G_IIc}` 를 주면 계면별로 판정한다.
- `mode_mix.basis == "mirror_symmetry"` → 두 부분적층이 거울상이라 **순수 Mode I** 이다.
  여기서 G_Ic 를 쓰는 것은 보수가 아니라 **정확**하다.
- `basis == "unknown"` → 분할에 3D 해석이 필요하다. `onset_strain` 은 **보수적인 Mode I 값**이고
  `onset_strain_range` 가 실제 범위다. 사용자에게 범위로 보고할 것.

## 16. 순응층이 있으면 CLT 굽힘강성을 믿지 말 것 (v0.13.0)

폴더블 스택(UTG/OCA/UTG)처럼 **무른 중간층**이 끼면 두 면재가 서로 미끄러져 실제 굽힘강성이
CLT 보다 훨씬 낮다. CLT 는 항상 완전합성(f=1)을 가정한다.

`assess_partial_composite_bending(laminate, span, core_ply?)` — **span 이 필수다.**
실측 UTG/OCA/UTG (OCA G=0.3 MPa): L=1mm 에서 CLT 가 **22.1배**, L=10mm 에서 **10.1배**
과대평가하고 L=200mm 면 1.03배로 수렴한다. 같은 스택이 스팬에 따라 완전히 다르다.

- `clt_overprediction` 이 헤드라인이다 — CLT 기반 처짐·좌굴·진동수가 모두 그만큼 낙관적이다.
- `compute_buckling`·`compute_natural_frequencies` 는 짧은 변을 스팬으로 써서 자동으로 W130 을
  띄운다. 그 경고가 뜨면 굽힘 관련 값을 그대로 보고하지 말 것.
- `αL < 1` 이면 전단 전달이 거의 없어 면재가 사실상 따로 굽는다.
- 순응층에 G13 이 없으면 G12 로 대체하고 W120 을 붙인다 — α ∝ √G_c 라 민감하다.

## 17. 판 경계조건 (v0.14.0)

`compute_buckling`·`compute_natural_frequencies` 의 `boundary` 가 **4글자 코드**를 받는다 —
앞 두 글자가 x 방향 두 변, 뒤 두 글자가 y 방향 두 변이다(`"CCSS"` = x변 고정-고정,
y변 단순-단순). SS/CC/CS 조합 9종. `"simply_supported"`·`"clamped"` 별칭도 그대로 쓴다.

- **SSSS 만 정해다.** 나머지는 1항 Rayleigh–Ritz 상계라 **비보수**다.
  실측 오차(등방 정사각 압축)는 경계에 따라 **+0.6% ~ +11.2%** 다 — CCCC +6.6%, SSCC +1.1%,
  CSCC +11.2%. `"SSSS"` 값을 하한으로 함께 보고해 참값을 감쌀 것.
  (v0.29 까지 "SSCC +11.6% — 혼합 경계일수록 커진다" 고 적었는데 **틀렸다** — 정사각 값을
  종횡비 최솟값 6.97 과 견준 것이었다.)
- **좌굴은 `loads={"Nx":…}` 로 부르면 S·C 16종을 다항 Ritz 로 정확히 푼다**(§28·§30).
- 진동수는 훨씬 정확하다 — 1항 근사가 수렴값보다 1~6차에서 +0.8% 안으로 높다(CCCC 1차 비
  1.8293 대 1.8230). 좌굴만 주의하면 된다. (v0.30.0 까지 "CSCS +9.0%" 라 적었는데 **틀렸다** —
  견준 문헌값 1.265 가 다른 경계의 것이었고 실제는 +0.59% 다.)
- **자유변(F)은 E100 으로 거부된다.** 1항 Ritz 가 강체 모드를 놓쳐 6.4배 비보수가 되기
  때문이다 — 근사값을 내주지 않는다. 자유변이 있는 패널은 FE 로 보내라.
- `panel` 에 경계조건을 넣으면 E100 이다. 반드시 `boundary` 인자로 준다.

## 18. 변위 제어 (v0.15.0) — 굽힘반경을 주고 싶을 때

`solve_prescribed_curvature(laminate, bend_radius=..., width=...)` — 폴더블·롤투롤·맨드릴
굽힘의 실제 구속이다. **M = D·κ 로 암산하지 말 것**: 비대칭 스택 R=5mm 에서 실측 **+244.8% 과대**다.

- **`width` 를 반드시 정하라.** `"free"`(M_y=0, 반곡률 생김) vs `"constrained"`(κ_y=0, 폭 반력).
  실측 9.6% 차이다. 실제 지그가 폭을 잡는지 확인할 것.
- `equivalent_loads` 의 N·M 을 `recover_ply_stresses` 에 그대로 넘기면 파손 판정까지 이어진다.
- `surface_strain` 이 `assess_crack_shielding` 의 `applied_strain` 이다 — (z−z_ns)/R 을 손으로
  계산하지 말 것.
- `naive_D_kappa.overprediction_Mx` 가 지름길의 오차 배수다. 1에서 멀면 W130 이 뜬다.

## 19. 방향·목표 축 도구 (v0.16.0)

**`compute_failure_envelope(laminate, plane, magnitude?, delta_T?)`** — 하중 **방향**에 대한
포락선을 고정 72방향으로 준다. 지금까지 최약 방향을 찾으려면 비결정론적 반복 호출뿐이었다.
`weakest`(가장 약한 방향·임계 ply·모드)와 `anisotropy_ratio`(최강/최약 비)가 헤드라인이다.
`failure_load` 를 그대로 걸면 R=1 이 나온다(검산됨). 5도 해상도라 뾰족한 꼭짓점은 놓칠 수 있다.

**`solve_required_thickness_scale(laminate, panel, applied_Nx, target_margin)`** —
목표 좌굴 여유의 **최소 두께 배율**을 폐형해로 역산한다. N_cr ∝ s³ 이 정확하므로
s = (target/current)^(1/3) 다. `compute_buckling` 을 이분법으로 반복 호출하지 말 것.
**균일 배율만 유효하다** — 적층 순서를 바꾸면 지수 법칙이 깨진다.

**항복 게이트** — 등방 재료에 `sigma_y` 를 주면 `recover_ply_stresses` 가 von Mises 로
탄성 가정 이탈을 판정한다. 실측 Cu/FR-4/Cu PCB 에 Nx=60 N/mm 에서 **항복강도의 2.19배**.
`yielding` 블록이 나오면 응력·곡률·잔류가 모두 과대평가이니 그대로 보고하지 말 것.

## 20. 샌드위치와 스펙트럼 (v0.17.0)

**`assess_sandwich_local_failure(laminate, core, applied?, shear?)`** —
`compute_natural_frequencies`·`compute_buckling` 의 `R_s > 0.02` 경고가 이제 이 도구를 지목한다.
실측 CFRP/노멕스에서 **재료 강도 여유 4.0 인데 코어 전단 1.58 이 지배**했다.
- `core = {"Ez", "Gc", "cell_size"?, "shear_strength"?}` — 허니콤은 면내 E 와 E_z 가 크게
  달라 ply 물성으로 대체할 수 없다. 반드시 따로 준다.
- **주름 계수 k 는 0.5~0.825 로 갈린다(1.65배).** `sigma_conservative` 로 판정하고
  범위를 사용자에게 함께 전할 것.
- `governing.mode` 가 `face_material` 이 아니면 CLT 파손 판정만으로 안전을 보고하지 말 것.

**`estimate_spectrum_life(laminate, blocks, delta_T?)`** — 변진폭 스펙트럼을 손으로 합산하지 말 것.
블록마다 지배 성분(σ2 vs τ12)과 임계 ply 가 다르면 손합산은 정합을 놓쳐 틀린다.
`total_damage`(D)와 `repeats_to_failure`(1/D)가 헤드라인이다.
Miner 는 **순서를 무시**하므로 자릿수 판단용이다.

## 21. 동박 패턴층은 직교이방이다 (v0.18.0)

`homogenize_layer` 는 **등방** Voigt 라 `angle_deg` 가 무효다 — 패턴 방향만 다른 스택업
A/B 에 **바이트 동일한 답**을 준다(실측 κ=1.85e-18 양쪽). PCB 의 실린더/새들 형상은
그 방향 비대칭이 만드는 것이라 원리적으로 나올 수 없었다.

`homogenize_patterned_layer(components)` — 같은 입력 형식으로 **직교이방** 물성을 준다.
동박 60% 실측: E1/E2 = **8.55배**, α2/α1 = **2.24배**.

- **반환 material 을 넣고 `angle_deg` 를 트레이스 방향으로 설정**해야 한다. 그게 전부다.
  그러면 A/B 가 갈리고 안장 형상이 나온다(warpage 4.6e-15 → 4.43 mm).
- E1·ν12·α1 은 `homogenize_layer` 와 정확히 같다. 달라지는 건 E2·G12·α2 다.
- E2·G12 는 등응력 **하한**이라 보수적이다 — 실제는 E2 와 E1 사이다.
- 전 상이 같은 물성이면 등방 도구와 정확히 일치한다(안전한 대체재).

## 22. 이음·노치·이완 (v0.19.0)

**`assess_bonded_lap_joint`** — "겹침을 늘리면 강해진다"를 반박한다. 실측 Al 2mm 에서
25→100 mm 로 4배 늘려도 **τ_peak 가 133.6 MPa 로 그대로**이고 실효 비율만 30%→7.5% 로 떨어진다.
`saturation_overlap` 을 넘는 겹침은 무의미하다 — 접착층 두께·더 무른 접착제·테이퍼를 검토하라.
**`joint_type="single_lap"` 이면 결과가 비보수다** — 편심 굽힘의 peel 을 모델링하지 않는다.

**`assess_notched_strength`** — K_T 는 **폐형해**(등방 3.00, [0/90]s 4.92, UD 6.75)이고
σ_OH 는 **조건부**다. d0/a0 를 안 주면 σ_OH 를 **의도적으로 내지 않는다** — 그 상수는
시험 피팅이고 실측으로 d0=0.5~2.0mm 에서 σ_OH 가 234~368 MPa 로 갈린다.
`confidence` 필드로 두 값의 신뢰 등급을 구분해 보고할 것.

**`solve_stress_relaxation`** — 곡률을 고정한 채 점탄성층이 이완하는 것을 본다.
**두 경로를 모두 보라**: CLT 모멘트 이완은 0.0% 인데(순응층은 ABD 기여가 작다)
`span` 을 주면 부분합성 유효 굽힘강성이 **0.373배**로 무너진다(62.7% 감소).
순응층의 진짜 역할은 굽힘강성이 아니라 전단 결합이기 때문이다.

## 23. 파괴역학 네 도구 — 어느 것을 언제 (v0.22.0)

| 묻는 것 | 도구 | 등급 |
|---|---|---|
| 선단 응력·소성역·LEFM 써도 되나 | `assess_crack_tip_field` | A (등방 전용) |
| 이 결함이 깨뜨리나·얼마나 버티나 | `assess_brittle_fracture` | A |
| 적층·계면 균열, 혼합모드 | `assess_interface_crack` | A |
| 반복하중에 얼마나 자라나 | `assess_crack_growth_rate` | **B (피팅 종속)** |

**σ 를 손으로 계산하지 말 것.** 네 도구 모두 응력을 스칼라로 받는다.
`solve_prescribed_curvature`(굽힘반경 → surface_strain.applied_strain_x) 나
`recover_ply_stresses`(하중 → ply 응력)에서 받아 넘긴다.

**등방/직교이방을 갈라 쓴다.** `assess_crack_tip_field`·`assess_brittle_fracture`·
`assess_crack_growth_rate` 는 등방 ply 만 받고 직교이방이면 **E100 으로 거절한다** —
고전 LEFM 의 K 식이 등방 가정이고 같은 K 에서 G 가 최대 10배 다르기 때문이다.
섬유 복합재·층간은 `assess_interface_crack` 이다.

**세 가지를 반드시 함께 읽는다.**
- `assess_brittle_fracture` 의 `slow_crack_growth.allowable_for_duration.governing` —
  `static_fatigue` 면 **즉시 여유가 넉넉해도 수명 안에 깨진다**(실측 R=5mm 에서 즉시
  2.38배인데 응력부식이 지배).
- `assess_interface_crack` 의 `dundurs.mixity_shift_deg` — 모드비는 계면 균열의 재료
  상수가 아니다. 인용할 때 기준길이를 함께 적는다.
- `assess_crack_growth_rate` 의 `paris.cycles.threshold_conflict` — `true` 면 반복수를
  수명으로 쓰면 안 된다(자라지 않는 것이 답이다).

**B등급은 확정값과 섞지 않는다.** `assess_crack_growth_rate` 의 모든 블록과
`assess_interface_crack` 의 `r_curve` 는 `confidence: requires_fitted_constants` 다 —
C·m·ΔK_th·γ·H·ΔG_b·ℓ_b 가 전부 시험에서 와야 한다. 문헌 대표값으로 수명을 약속하지 말 것.

**러프니스로는 예측하지 않는다.** 파면 거칠기 → 인성의 확립된 폐형해가 없어 측정한 Hurst
지수를 되읽는 지표만 낸다. 수명·인성을 물으면 그것이 불가능하다고 답한다.

## 24. StepForge 형상에서 laminate 만들기 (v0.23.0)

`build_laminate_from_geometry` — StepForge `stackup_profile`/`bend_profile` 출력을 이
서버의 입력으로 바꾼다. **형상이 알 수 없는 것은 지어내지 않고 거절한다.**

| 형상이 주는 것 | 형상이 못 주는 것 | 어디서 받나 |
|---|---|---|
| 층 두께·순서, 외곽 치수, 굽힘 반경 | 섬유 적층각 | 적층 스펙(도면·공정) → `angles=[...]` |
| | E·ν·강도·피로 | MaterialTwin → `materials={이름: 물성}` |
| | 하중 축 | 설계 의도 → `load_axis="L1"` 또는 `"L2"` |

**`ready` 를 먼저 본다.** `true` 면 `data.laminate`·`data.panel` 을 다른 도구에 그대로
넣는다. `false` 면 `data.missing[].where` 가 무엇을 어디서 받는지 말한다 — **반쯤 채운
laminate 는 나오지 않는다.**

**`load_axis` 를 주는 편이 낫다.** StepForge 의 `L1 ≥ L2` 는 기하 순서이고 이 서버의
`{Lx, Ly}` 는 하중 순서다(Nx 가 Lx 축을 따른다). 안 주면 긴 변을 Lx 로 두고 경고하는데,
세장 판에서 뒤집으면 N_cr 이 **최대 4.0배** 달라진다(순응층 게이트는 `min(a,b)` 라 무관).

**`panel_resolution` 을 읽는다.** `source` 가 어느 길로 판 치수를 읽었는지 말한다.
`equivalent_square`·`equivalent_square_legacy` 면 **종횡비를 잃은 것**이고, 그때 오차 방향은
도구마다 반대다 — 좌굴은 보수적(실측 18.6배 낮게)이지만 순응층 게이트는 비보수다(5.82배
과대평가 경고가 아예 안 뜬다). 실제 치수를 알면 `panel={"Lx":…, "Ly":…}` 로 덮어쓸 것.

**`fill` 이 0.9 아래면 직사각 이상화가 약하다.** 이 서버의 판 해석은 전부 직사각 a×b
가정(Navier·Ritz)이다. 구멍·둥근 모서리·L 자 외곽이면 그만큼 근사다.

**`material_name` 을 쓴다.** `material` 로 적어 보내면 거절하고 키를 고치라고 말한다
(`material` 은 StepForge `layers[]` 쪽 이름이다). 둘 다 다른 값으로 오면 `material_name`
을 쓰고 버렸다고 알린다 — 조용히 버리지 않는다.

**굽힘은 `bend` 로.** `bend_profile` 을 넣으면 가장 작은 반경을 골라
`solve_prescribed_curvature` → `assess_brittle_fracture` 로 이어지는 길이 열린다(포털 절차
R1 이 이 길이다). 이때 `slow_crack_growth` 의 정적 피로 게이트를 반드시 읽을 것 — 즉시
여유가 넉넉해도 수명 안에 깨질 수 있다.

## 25. 전단이 섞인 좌굴 (v0.24.0)

| 하중 | 쓰는 것 |
|---|---|
| 1축·2축 압축만 | `compute_buckling(load_ratio=Ny/Nx)` — 폐형해, 횡전단 FSDT 보정까지 |
| **전단이 섞이면** | `compute_buckling(loads={"Nx":…,"Ny":…,"Nxy":…})` — 다항 Ritz |

**둘을 함께 줄 수 없다**(E100). 하중을 말하는 방식이 둘이면 어느 쪽이 참인지 응답에서 알 수
없기 때문이다.

**`critical.multiplier` 는 배수다.** 작용 하중 집합을 이 배수만큼 키우면 좌굴한다 — **1 보다
작으면 이미 좌굴이다.** `applied_Nx` 처럼 따로 줄 필요가 없다. 실제 작용 하중을 그대로
`loads` 에 넣으면 그 값이 곧 여유율이다.

**전단 부호를 모르면 `governing_multiplier` 를 쓴다.** D16/D26(각적층·비대칭)이 있으면
+Nxy 와 −Nxy 의 임계값이 **갈린다** — 실제 [45/−45/45] 탄소 판에서 4.53 대 0.91, **4.96배**
다. `critical.multiplier` 만 읽으면 그만큼 비보수다. 부호가 갈리면 W130 이 뜬다.

**`convergence` 를 반드시 읽는다.** Ritz 는 **상계**라 참값이 보고값 아래에 있다(비보수).
- `converged: false` → 항수를 늘릴 때 값이 아직 움직인다. 비등방에서 자주 뜬다
- `gap` → 거친 격자와 조밀 격자의 차이, 남은 비수렴의 크기
- **`convergence` 는 `critical.multiplier` 의 것이다.** `reversed_load_set`·`shear_sign_reversed`
  는 각자 `convergence_gap` 을 싣고, 수렴하지 않았으면 그 칸에 W130 이 붙는다. 압축에 전단을
  조금 섞으면 `reversed_load_set`(하중 전체를 뒤집은 **인장 지배** 경우)이 수렴하지 않는 것이
  흔하다 — critical 의 답과는 상관없다
- 간격이 **정확히 1.0** 이고 W130 이 "아예 담지 못했다" 면 거친 격자가 그 좌굴 모드를 담지 못해
  수렴을 **잴 수 없었다**는 표지다(`multiplier_coarse` 를 읽는 커널에서는 `null`). 그 값은
  상한으로만 볼 것

**고유값이 없다는 것과 좌굴하지 않는다는 것은 다르다.** 인장이 지배하는 하중(인장 + 작은 전단)은
주름이 아주 짧아(인장 방향 판 길이의 1/√(2·인장/주압축+1)) 기저에 들어가지 않을 수 있다.
- E100 "압축 주방향이 있지만 … 좌굴 고유값을 담지 못했습니다" → **좌굴하지 않는다는 뜻이
  아니다.** 판은 그보다 높은 배수에서 좌굴한다. "전부 인장이면 좌굴하지 않습니다" 만 좌굴 없음이다
- `reversed_load_set: null` 도 같다 — 기저가 담는 범위에 반대 하중의 고유값이 없다는 뜻이다
- `critical.mode` 가 기저 끝을 밀면 W130 — 담지 못한 더 높은 모드가 참 임계일 수 있다
  (아주 세장한 띠, 종횡비 200 에서 실측 +17.4%)

**경계는 S·C 16종을 푼다**(v0.24 에서는 SSSS 전용이었다 — 고정단 §28, 혼합 §30). 횡전단(FSDT)은
SSSS 에서 삼각 기저로(§27), 다른 경계에서 다항 기저로(§31) 푼다. 자유변(F)은 E100 으로
거절한다(없는 답을 만들지 않는다).

**순압축이면 두 경로가 같은 값을 준다**(상대차 0) — 교차 확인에 쓸 수 있다.

## 26. 전단이 섞이면 게이트도 전단으로 푼다 (v0.25.0)

`recover_ply_stresses`·`compute_thermal_response` 의 좌굴 교차 확인이 **전단까지 간다.**
`governing_mode.buckling.method` 가 `ritz_multi_term` 이면 §22 경로로 푼 것이다.

**읽는 순서는 그대로다** — `governing_mode` 가 `buckling` 이면 강도 판정만 보고하면 안 된다.
실측 [±45] 0.5mm 150×150 에 Nxy = 20 N/mm 를 걸면 강도 여유 **7.82배**인데 전단 좌굴 여유가
**0.0867배**다(90배 모순). 축이 둘 다 인장이어도 Nxy 가 만든 주응력은 압축이라 좌굴한다.

**전단 섞인 좌굴 블록에서 더 볼 것**
- `driven_by: "shear"` → 축 성분은 압축이 아니고 전단만으로 좌굴한다
- `multiplier_shear_reversed` → 전단 부호를 뒤집은 값. 갈리면 W130 이 뜬다
- `converged: false` → 주어진 전단 부호의 값이 아직 수렴 안 했다. 상계라 참 여유는 더
  작다(비보수). `multiplier_shear_reversed` 의 비수렴은 W130 으로 따로 온다
- `governing_mode` 가 없고 W130 "좌굴 판정에서 빠져 있다" → 인장이 지배해 기저가 주름을 담지
  못했다. 함께 오는 "주압축만 걸면 x 배" 는 **엄밀한 하한**이다(인장은 좌굴을 늦출 뿐이다). 그
  하한이 강도 여유보다 작아 어느 쪽이 지배하는지 이 서버로는 가를 수 없다 — 막처럼 얇은 판은
  실제로 좌굴이 지배할 수 있다(0.16 mm 판 2000×2000 실측 7배). 하한이 강도 여유를 넘으면 경고
  없이 강도 판정만 온다
- `shear_flexibility_applied` → 1/(1+R_s) 를 보수 쪽으로만 걸었다. 전단 FSDT 해는 아직 없다

**열 구속에서는** `restrained_buckling.with_shear` 와 `governing_load_factor` 를 본다.
축 성분만 본 `load_factor_to_buckling` 은 전단을 뺀 값이라 비보수다 — 실측 1.35배.
축이 둘 다 인장이면 블록 전체가 `method: ritz_multi_term` 이고 `delta_T_critical` 이 함께 온다.

## 27. 샌드위치·두꺼운 판의 전단 좌굴 (v0.26.0)

`compute_buckling(loads={...})` 이 횡전단 유연성을 담는다. **`critical.multiplier` 만 읽으면
샌드위치에서 실측 13.5배 비보수다.**

**읽는 순서**
1. `governing_multiplier.value` — 판정에 쓸 값이다(전단 두 방향 + FSDT 중 가장 작은 것)
2. `transverse_shear_fsdt.exact` — 정상은 `true` 다. `coupled: true` 면 D16/D26 이 있어
   w·φx·φy 세 장을 함께 푼 3MN 결합 풀이다(§23.4). 90° 층이 남기는 반올림 크기의 D16
   (√(D11·D22) 의 1e-16 배)은 없는 것으로 본다 — 직교적층은 `coupled: false` 다.
   `exact: false` 는 결합 풀이가 고유값을 못 찾은 드문 자리로, 강성비를 걸어 보수 쪽으로만 쓴
   지시값이다
2b. `transverse_shear_fsdt.multiplier_shear_reversed` — 전단 부호를 뒤집은 쪽의 FSDT 값이다.
   각적층은 **약한 부호가 지배**하므로 이 값이 더 작을 수 있다(실측 ±45 판에서 5.1배).
   그 수렴 간격은 `convergence_gap_shear_reversed` 다
2c. `transverse_shear_fsdt` 의 W130 — FSDT 값(두 부호)이 수렴하지 않았거나, 지배 모드가 기저
   끝을 밀거나, 결합 풀이가 자유도 상한에 걸려 격자를 줄였으면(`truncated: true`) 뜬다.
   **지배값은 대개 이 값이다** — 고전 값의 `convergence` 가 수렴이어도 이 경고를 따로 볼 것
3. `transverse_shear_fsdt.mode` — CPT 모드보다 **고차로 옮겨가면** 코어 전단 크림핑이다
4. `transverse_shear.R_s` — 0.02 초과면 횡전단이 유의하다는 진단 지표다

**무른 코어에서 `converged: false` 는 흔하다.** 크림핑 포화로 고차 모드 강성이 거의 같아
지배 모드가 축퇴되기 때문이다 — 300×200 실측으로 기저를 4배 늘려도 값은 0.67% 만 움직인다.
`transverse_shear_fsdt.convergence_gap` 을 보고 그 크기를 판단할 것. **긴 판은 다르다** — FSDT
반파가 고전 판보다 짧아 지배 모드가 기저 끝에 닿고(W130 "기저 끝"), 200×4800 에서는 간격이
0.30 이었다. 그때 값은 상한으로만 볼 것.

**압축만이면 `load_ratio` 경로가 더 낫다** — 모드 스캔이 4096까지 가고 FSDT 전 모드 최소를
낸다. 두 경로의 FSDT 값은 전단이 없을 때 **1e-16 으로 일치**하므로 교차 확인에 쓸 수 있다.

**`frequency_factor` 는 아직 1차 근사다**(`1/√(1+R_s)`). 좌굴 쪽만 정확해로 바꿨다 —
진동수는 §17.6.3 의 정의를 그대로 쓴다.

## 28. 고정단 전단 좌굴 (v0.28.0)

`compute_buckling(loads={...}, boundary="clamped")` 가 풀린다 — 전에는 E100 이었다.

| 경계 | 전단·조합하중 | 압축만 |
|---|---|---|
| SSSS | 이중사인 다항 Ritz (§22) | 폐형해 + FSDT 전 모드 최소 |
| **CCCC** | **cos 차 다항 Ritz (§24)** | `loads={"Nx":…}` 가 1항보다 정확하다 |
| 혼합(CS·SSCC 등) | 반홀수 조화 다항 Ritz (v0.30.0 — §30) | `loads={"Nx":…}` 가 1항보다 정확하다 |

**`basis` 를 보면 무엇으로 풀었는지 안다** — `double_sine` · `clamped_cos_difference` ·
`mixed_per_axis`(§30).

**고정단 압축은 `loads` 경로가 더 정확하다.** 1항 Ritz 는 등방 정사각에서 `k = 10.738`,
다항은 `10.0767`(문헌 10.07)이라 **1항이 1.066배 비보수**다. `boundary='clamped'` 를 압축으로
쓰고 있었다면 `loads={"Nx": …}` 로 바꾸는 것이 낫다.

**고정단의 FSDT 도 푼다(0.31.0, §31).** 회전까지 고정단 기저로 편 다항 풀이다
(`transverse_shear_fsdt.basis: "integrated_legendre"`). 0.30 까지는 강성비를 건 지시값
(`exact: false`)이었고 샌드위치에서 최대 3.7배 비보수였다.

**수렴을 본다.** 고정단 전단은 수렴이 느려 `converged: false` 가 흔하다(정사각 실측 간격
0.12%). Ritz 상계라 참값은 보고값 아래다.

## 29. 이 서버의 모든 도구는 읽기다 (v0.29.0)

43종 전부가 `readOnlyHint=true` · `destructiveHint=false` · `idempotentHint=true` ·
`openWorldHint=false` 를 단다. **확인 카드 없이 불러도 된다.**

이름에 `run` 이 들어간 둘(`run_progressive_failure` · `run_sensitivity_analysis`)도 읽기다 —
`run` 은 "반복 계산" 을 뜻하고 저장하거나 잡을 걸지 않는다. 게이트웨이가 이름만 보고 쓰기로
판정하던 것을 표지로 고쳤다.

근거는 실측이다 — `app/` 전체에 파일 쓰기·네트워크·DB·서브프로세스·스레드가 **하나도 없고**,
도구를 불러도 모듈 수준 상태가 바뀌지 않으며, 같은 입력이면 바이트 동일이다(같은 빌드 안에서 —
§23 참고). 물성·형상도 **인자로** 받으므로 바깥 세계를 읽지 않는다.


## 30. 혼합 경계 전단 좌굴 (v0.30.0)

`compute_buckling(loads={...}, boundary="CSSC")` 처럼 **S·C 로 쓴 16종이 모두 풀린다** — 전에는
SSSS·CCCC 만 풀고 나머지는 E100 이었다. 자유변(F)은 여전히 E100 이다.

**네 글자는 `x=0 · x=Lx · y=0 · y=Ly` 순서다.** 응답의 `boundary_edges` 가 읽은 결과다 —
어느 변이 고정으로 읽혔는지 거기서 확인할 것.

| 응답 필드 | 뜻 |
|---|---|
| `basis` | `double_sine`(SSSS) · `clamped_cos_difference`(CCCC) · `mixed_per_axis`(그 밖) |
| `basis_axes` | 축마다 쓴 기저 — `sine` · `cos_difference` · `half_odd_cos_difference`(고정–단순) · `half_odd_sin_sum`(단순–고정) |
| `boundary_edges` | 네 변을 무엇으로 읽었는지(`simply_supported` · `clamped`) |
| `critical.mode` | SSSS 밖에서는 **지배 기저 함수의 번호**다 — 반파 수가 아니다 |

**순서가 값을 바꾸는 것은 네 코드뿐이다.** 판을 180° 돌리면 같은 판이므로 `CSSS ≡ SCSS`,
`SSCS ≡ SSSC`, `CSCC ≡ SCCC`, `CCCS ≡ CCSC`, `CSCS ≡ SCSC`, `CSSC ≡ SCCS` 다(값이 마지막
자리까지 같다 — 실측 상대차 2e-16 이하). 16종은 서로 다른 판 10개다. **두 방향 모두 한쪽 변만 고정**인 `{CSCS, SCSC}` 와
`{CSSC, SCCS}` 만 서로 다른 판이다 — 고정 변 둘이 만나는 모서리가 어디인지가 다르다.

**그 넷은 D16/D26 없이도 전단 방향에 따라 값이 갈린다.** 등방 정사각 CSCS 의 전단 좌굴계수가
방향에 따라 11.72 와 11.90 이다(1.0155배, 훑어본 최대 1.026배). 경고 문턱(1.05배) 아래라
W130 은 대개 뜨지 않는다 — **전단 부호를 모르면 언제나 `governing_multiplier` 를 쓸 것.**

**`load_ratio` 경로(1항)는 축마다 `SC` 를 `CS` 로 접는다.** 그 경로는 Nxy·D16·D26 을 보지
않으므로 접어도 옳지만 값이 상계다(§17 — +0.6% ~ +11.2%). 고정·혼합 경계의 압축은
`loads={"Nx":…}` 가 낫다 — 등방 정사각 SSCC 가 1항 `k = 7.778`, 다항 `7.6931`, 정해 `7.6913` 이다.

**`converged` 가 말하는 것.** `critical.multiplier` 의 `convergence.gap`(두 격자의 차)이 1e-3
이하라는 뜻이다. 참오차와 같은 말이 아니다 —
- D16=D26=0 이면 gap 이 참오차의 약 2배(고정·혼합 변) ~ 5배(SSSS)다. gap 을 오차의 상한으로
  읽어도 된다. 고정단이 낀 전단은 `converged: false` 가 흔하지만 그때도 참오차는 gap 의 절반쯤이다
- **D16/D26 이 있고 단순지지 변이 있으면 참오차가 gap 보다 크다**(D16/D11 = 0.3 에서 2 ~ 2.8배).
  `converged: true` 가 가린 참오차의 실측 최대가 1.5e-3 이다
- 어느 쪽이든 Ritz 는 **상계**다 — 참값은 보고값 아래에 있다

**FSDT 는 SSSS 밖에서도 푼다(0.31.0, §31).** `exact: false` 가 남는 것은 횡전단 보정이
1e-6 보다 작아(아주 얇은 판) 풀이 대신 강성비를 건 자리뿐이다 — 그 차이는 무시해도 된다.

**아주 긴 판은 `critical.mode` W130 을 반드시 볼 것.** 항수는 유효 종횡비
(a/b)·(D짧은방향/D긴방향)^¼ 에 긴 변 구속 계수(단순지지 1 · 한쪽 고정 1.25 · 양쪽 고정 1.5)를
곱한 값을 따라 늘고(0.30.1), 그 곱이 약 96 을 넘으면 상한(96항)에 걸린다. 그 경고가 뜨면
`converged: true` 여도 값을 믿으면 안 된다 — 임계 모드가 기저 밖에 있다(곱 110 압축에서
+2 ~ 3.5%). 0.30.0 까지는 기하 종횡비만 봐서 직교이방(D22/D11=30) SSSS a/b=16 이 +41.5%,
같은 재료 SSCC a/b=24 가 +193% 였다.

## 31. 고정·혼합 경계의 FSDT (v0.31.0)

`compute_buckling(loads=…, boundary=…)` 의 `transverse_shear_fsdt` 가 **SSSS 밖에서도 풀린 값**이다.
회전 φx·φy 까지 같은 경계의 다항 기저(적분 Legendre)로 펴서 푼다 — 고정단은 φ=0, 단순지지 변은
접선 회전 0 이다.

| 칸 | 읽는 법 |
|---|---|
| `basis` | `"integrated_legendre"` 면 이 풀이, `"double_sine"` 이면 SSSS 의 삼각 기저 풀이(§27) |
| `terms` | 다항 풀이에서는 **방향마다의 차수**다(항수가 아니다) |
| `mode` | 다항 풀이에는 반파 번호가 없어 `null` 이다 |
| `convergence_gap` · `converged` | 차수를 4 낮춘 풀이와의 차 — 고전 값과 따로 본다(§27 의 W130) |
| `truncated` | 자유도 상한(2400)이 차수를 줄였다 — 긴 변이 고정인 a/b ≳ 20 에서 걸린다 |
| `multiplier_shear_reversed` | 전단 부호를 뒤집은 값. 변 쌍 하나라도 대칭(SS·CC)이면 거울상이라 같다 |

**옛 지시값은 틀렸다.** 0.30 까지 고정·혼합 경계의 FSDT 는 "고전 값 × 단순지지 모드의 강성비"
였다. 도구 응답 1044건 가운데 고정·혼합 경계 850건을 풀어 견주면, 지시값은 풀린 값의 0.79배 ~
**3.74배**였고 263건이 5% 넘게 높았다(비보수). 지배값(`governing_multiplier`)이 1% 넘게 높았던
것이 412건이다. 가장 큰 것은 무른 코어 샌드위치다 — 코어 전단 크림핑이 지배하면 경계가 거의
상관없는데(4800×200 전단이 SSSS · SSCC · CCSS · CCCC 모두 278.4 ~ 278.6), 강성비는 그것을 모른다.

**검증.** 한 축이 단순지지인 판은 강형 Lévy–Mindlin 해(독립 오라클)와 4e-6 안이고 그보다 낮지
않다(상계). 얇은 극한은 다항 CPT 와, SSSS 는 §27 의 정확해와 맞는다.

**남은 것.** 횡전단 보정이 1e-6 보다 작으면 풀지 않고 강성비를 건다(`exact: false` — 풀이의
반올림이 보정을 덮을 수 있는 크기라서다). 무른 코어의 크림핑 구간(전단 파라미터 ~5)은 파장이
한없이 짧아지는 쪽으로 수렴해 차수를 늘려도 값이 천천히 내려간다 — `convergence_gap` 을 볼 것.


## 32. 대표 업무 다섯과 입구 (포털 계약 R2 · R3)

도구 고르기의 길잡이는 `laminate://guide`(REST `GET /api/v1/guide`)의 **대표 업무 다섯**이다 —
적층안 평가 · 하중 아래 강도와 파손 · 판 좌굴과 진동 · 열과 흡습 휨 · 폴더블과 형상 연계. 업무마다
입구 도구와 차례를 적었고, 나머지 도구는 "그 밖의 도구" 색인에 있다. 확인할 쓰기는 없다(§29 — 모든
도구가 읽기다). 서버 지침(instructions)이 그 리소스를 가리킨다.

**입구(R3)는 `analyze_laminate`** 다. 처음이면 `get_reference_cases` 의 입력 예시를 그대로 넣고,
입력 칸 전체는 `get_server_info` 의 `input_schemas.laminate` 에서 본다. 시험이 guide 가 43종을 모두
가리키고 없는 도구 이름을 적지 않는 것을 지킨다.
