# Laminate Neutral Surface & ABD 평가 MCP 서버 — 구현 계획서

| 항목 | 내용 |
|---|---|
| 문서 버전 | v2.5 (v2.4 + V1·Phase4·hwax 기동 실증 — MVP+V1 완료, 서버 0.2.0) |
| 작성일 | 2026-07-16 |
| 상태 | 구현 착수 가능 (미결 사항은 §15에 기본값과 함께 명시) |
| 대상 독자 | **이 계획서를 읽고 그대로 구현하는 코딩 에이전트**, 그리고 검토자(사람) |
| 최종 소비자 | **LLM 에이전트** — 완성된 MCP 서버의 Tool을 호출해 적층판 계산 결과를 얻는다 |

---

## 0. 이 문서의 사용법 (구현 에이전트에게)

- 이 문서는 브레인스토밍이 아니라 **실행 사양서**다. §3(확정 사양)과 §4(수학 사양)의 내용은 동결되어 있으므로 임의로 바꾸지 않는다.
- §15(미결 사항)의 항목은 사용자 확인이 없으면 **명시된 기본값으로 진행**한다.
- 구현 순서는 §12(단계 계획)를 따르고, 각 단계의 DoD(완료 정의)를 통과하기 전에 다음 단계로 넘어가지 않는다.
- 진행하면서 §13(체크리스트)의 체크박스를 직접 갱신한다.
- 설계 원칙 한 줄 요약. **이 서버의 사용자는 사람이 아니라 LLM 에이전트다.** Tool 이름, 스키마의 필드 설명, 오류 메시지, 응답 구조 전부가 "에이전트가 오해 없이 쓸 수 있는가"를 기준으로 판단된다.

---

## 1. 프로젝트 목표

### 1.1 핵심 목표
- 적층 복합재 입력(층 두께, 재료상수, 적층각)을 받아 다음을 계산해 반환하는 MCP 서버를 만든다.
  - 중립면 위치 `z_ns` (여러 정의 지원)
  - ABD 행렬 (A, B, D)
  - 엔지니어링 판단용 정량 지표(커플링, 이방성, 준등방성 등)
- LLM은 계산을 직접 하지 않는다. 수치는 전부 MCP Tool 호출로만 획득한다.
- 재현 가능한 결정론적 계산 파이프라인을 보장한다.
- **설계 반복(최적화 탐색)은 서버가 아니라 에이전트가 주도한다.** 서버는 빠르고 결정론적인 계산 커널만 제공하고, "각도를 바꿔가며 목표 강성에 맞추는" 식의 루프는 에이전트가 Tool을 반복 호출하며 수행한다. 이것이 Tool 범위를 정하는 기준선이다.

### 1.2 성공 기준 (측정 가능 형태)
| # | 기준 | 측정 방법 |
|---|---|---|
| S1 | 동일 입력 → 바이트 단위 동일 출력 | 같은 payload 2회 호출 후 응답 JSON 비교 테스트 |
| S2 | 단위/좌표계 오해의 시스템적 차단 | 모든 응답에 단위 명세 포함 + 단위 오입력 휴리스틱 경고(W110) 테스트 |
| S3 | 기준 케이스 20개 이상 통과 | 폐형해 5 + 성질 기반 6 + 오라클/문헌 벤치마크 9 이상, `pytest` 녹색 |
| S4 | 실패 시 명확한 오류 코드와 수정 가이드 | §6.4 오류 코드 전수에 대해 유발 테스트 존재 |
| S5 | 에이전트가 문서 없이 사용 가능 | Tool description과 스키마만 보고 Claude가 올바른 첫 호출을 구성하는 시나리오 테스트 (§12 Phase 5) |

---

## 2. 원안(v1.0) 검증 결과 요약

원안을 항목별로 검증한 결과다. 아래 조치는 모두 본문에 반영되어 있다.

| 원안 항목 | 판정 | 조치 |
|---|---|---|
| ABD 적분 공식 (§3.3) | ✅ 정확 | 유지. Q, Q̄ 전개식이 없었으므로 §4에 전량 명기 |
| 중립면 공식 (§3.2) | ⚠️ 모호 | beam 모드의 `E_eq` 미정의 → `E_x(θ)=1/S̄₁₁`로 확정. CLT 모드가 `z=B₁₁/A₁₁`과 동치임을 명시. 완전 커플링 정의(하중 기반)를 V1로 추가 |
| `find_available_port`를 MCP Tool로 노출 | ❌ 설계 오류 | Tool 목록에서 제거. LLM은 포트를 관리하지 않는다. stdio 전송이 기본이라 포트 자체가 불필요하고, HTTP 모드에서는 서버 기동 옵션(`--port 0` 자동 할당)으로 이동 (§6.1, §10) |
| `abd_condition_number` | ⚠️ 함정 | A/B/D는 단위가 서로 달라(N/m, N, N·m) 원시 6×6 조건수는 무의미. 합동변환 정규화(§4.6) 후 계산하도록 확정 |
| 적층 순서/각도 부호/전단 규약 | ❌ 누락 | 상호운용 버그 1순위. §3에 동결 규약으로 추가 (D1–D3) |
| 단위계 `SI \| ENG` | ⚠️ 모호 | `ENG`가 psi·in인지 MPa·mm인지 불명. `SI`(Pa·m)와 `SI_mm`(MPa·mm)로 확정, imperial은 V1로 연기 (§3 D4) |
| 결정론 요구 vs `metadata.timestamp` | ⚠️ 모순 | timestamp는 기본 응답에서 제외. 결정론 보장 범위를 §6.5에 명문화 |
| 기준 케이스 20개 | ⚠️ 정답 출처 미정 | 폐형해(수식 내장) + 성질 기반 테스트 + sympy 독립 오라클 + 문헌 벤치마크의 4원 전략으로 구체화 (§8) |
| `warpage_tendency_score` | ⚠️ 전제 누락 | 제조 후 뒤틀림은 열잔류변형(CTE, ΔT)이 지배 → 열 하중이 없는 MVP에서는 B 기반 간접 지표만 가능함을 명시하고 본 지표는 V2(열 확장 포함)로 이동 |
| 최적화 루프 (V2) | ⚠️ 범위 재검토 | 반복 탐색은 에이전트가 Tool 호출 루프로 수행하는 것이 MCP 설계에 부합 → 서버 내 최적화 Tool은 범위에서 제외 (§1.1) |
| 층별 응력/변형률 복원 | ➕ 누락 보완 | 하중 응답(V1)의 자연스러운 확장이자 V2 파손 판정의 전제 조건이므로 V2 범위에 명시 |
| Tool 구성 | ➕ 개선 | 에이전트 왕복 횟수를 줄이는 원샷 Tool `analyze_laminate` 추가, few-shot 자가 학습용 `get_reference_cases` 추가 (§6.2) |
| 아키텍처/일정 | ✅ 타당 | 날짜 기반 일정 → 에이전트 구현에 맞는 Phase + DoD 게이트로 재구성 (§12) |

---

## 3. 확정 사양 (Frozen Decisions)

구현 전 반드시 숙지할 동결 규약. 코드, 스키마, 문서, 테스트가 전부 이 표를 따른다.

| ID | 항목 | 결정 |
|---|---|---|
| D1 | 적층 순서 | `laminae[0]`이 **최하단(bottom) ply**. k = 1..n이 아래→위. ply k는 [z_{k-1}, z_k] 구간을 차지 |
| D2 | 좌표계와 각도 | 두께 방향 +z(위쪽), x–y는 적층판 면내. 적층각 θ는 **적층판 +x축에서 섬유 1축으로, +z축 기준 반시계(CCW) 회전이 양수**. 입력은 도(deg) 단위 `angle_deg`, 권장 범위 [-90, 90], (-360, 360) 입력은 정규화 |
| D3 | 전단 규약 | 공학 전단변형률(engineering shear, γ = 2ε₁₂) 기반 Voigt 표기. Q̄ 변환식은 §4.2의 것을 그대로 사용 |
| D4 | 단위계 | `unit_system` ∈ {`SI`, `SI_mm`}. `SI` = (Pa, m, kg/m³), `SI_mm` = (MPa, mm, t/mm³). 내부 계산은 항상 SI로 정규화. imperial(psi, in)은 V1 |
| D5 | 기준면 | 내부 계산은 항상 **midplane 기준** (z=0이 두께 중앙). 중립면 출력은 midplane 기준, bottom 기준, 무차원(ζ=(z−z_bot)/h) 세 가지를 항상 병기 |
| D6 | 전송(transport) | **stdio가 기본**. `--transport http`(streamable HTTP)는 운영 옵션. 포트 탐색은 HTTP 모드의 서버 기동 로직(§10)이며 MCP Tool이 아님 |
| D7 | 상태 관리 | **완전 무상태(stateless)**. 세션·캐시·서버측 저장 없음. 모든 Tool은 완결된 payload를 받아 완결된 응답을 반환 |
| D8 | 결정론 | 기본 응답은 바이트 단위 결정론적. 시각·소요시간 등 비결정 요소는 `include_debug=true`일 때만 `debug` 블록에 포함 (§6.5) |
| D9 | 수치 표현 | 내부 float64. 응답 직렬화는 Python `repr` 기반 shortest round-trip(전정밀도). 서버측 반올림 없음 |
| D10 | 언어 | ~~영어~~ → **한국어로 개정** (v2.4, Q8 채택). materialtwin이 한국어 오류 관례를 5라운드 적대 리뷰로 확정한 상태라, 같은 생태계에서 함께 쓰는 본 서버도 Tool description·오류·suggestion을 한국어로 정렬 |
| D11 | 명명 | Tool·필드 snake_case. 서버 이름 `laminate-analyzer`. 문서 용어는 "중립면(neutral surface)"이되 beam 모드 설명에서만 neutral axis 허용 |
| D12 | 구현 스택 | Python ≥ 3.11, 공식 `mcp` Python SDK(FastMCP), numpy ≥ 1.26, pydantic ≥ 2.7, pytest + hypothesis, sympy(테스트 전용 오라클). scipy 불필요 |

---

## 4. 수학 사양 (완전판)

### 4.1 재료 강성 Q (plane stress reduced stiffness)

직교이방성 ply (`E1, E2, G12, nu12`) 에 대해

$$
\nu_{21}=\nu_{12}\frac{E_2}{E_1},\qquad
\Delta = 1-\nu_{12}\nu_{21}
$$

$$
Q_{11}=\frac{E_1}{\Delta},\quad
Q_{22}=\frac{E_2}{\Delta},\quad
Q_{12}=\frac{\nu_{12}E_2}{\Delta},\quad
Q_{66}=G_{12},\quad
Q_{16}=Q_{26}=0
$$

등방성 ply (`E, nu`)는 E₁=E₂=E, ν₁₂=ν, G₁₂=E/(2(1+ν))로 위 식에 대입한다(각도 무관).

**물성 유효성 조건 (위반 시 오류)**
- E₁, E₂, G₁₂ > 0
- Δ = 1 − ν₁₂ν₂₁ > 0, 즉 |ν₁₂| < √(E₁/E₂)
- 등방성은 −1 < ν < 0.5

### 4.2 좌표 변환 Q̄

m = cos θ, n = sin θ 로 두면

$$
\begin{aligned}
\bar{Q}_{11}&=Q_{11}m^4+2(Q_{12}+2Q_{66})m^2n^2+Q_{22}n^4\\
\bar{Q}_{22}&=Q_{11}n^4+2(Q_{12}+2Q_{66})m^2n^2+Q_{22}m^4\\
\bar{Q}_{12}&=(Q_{11}+Q_{22}-4Q_{66})m^2n^2+Q_{12}(m^4+n^4)\\
\bar{Q}_{66}&=(Q_{11}+Q_{22}-2Q_{12}-2Q_{66})m^2n^2+Q_{66}(m^4+n^4)\\
\bar{Q}_{16}&=(Q_{11}-Q_{12}-2Q_{66})m^3n+(Q_{12}-Q_{22}+2Q_{66})mn^3\\
\bar{Q}_{26}&=(Q_{11}-Q_{12}-2Q_{66})mn^3+(Q_{12}-Q_{22}+2Q_{66})m^3n
\end{aligned}
$$

beam 모드용 방향별 공학 탄성계수는 컴플라이언스 변환으로 구한다.

$$
S_{11}=\tfrac{1}{E_1},\; S_{22}=\tfrac{1}{E_2},\; S_{12}=-\tfrac{\nu_{12}}{E_1},\; S_{66}=\tfrac{1}{G_{12}}
$$

$$
\bar{S}_{11}(\theta)=S_{11}m^4+(2S_{12}+S_{66})m^2n^2+S_{22}n^4,
\qquad E_x(\theta)=\frac{1}{\bar{S}_{11}(\theta)}
$$

### 4.3 z-좌표 생성

총 두께 h = Σtₖ. midplane 기준으로

$$
z_0=-\frac{h}{2},\qquad z_k=z_{k-1}+t_k\;(k=1..n),\qquad \bar z_k=\frac{z_{k-1}+z_k}{2}
$$

### 4.4 ABD 적분

$$
A_{ij}=\sum_k \bar{Q}_{ij}^{(k)}(z_k-z_{k-1}),\qquad
B_{ij}=\frac{1}{2}\sum_k \bar{Q}_{ij}^{(k)}(z_k^2-z_{k-1}^2),\qquad
D_{ij}=\frac{1}{3}\sum_k \bar{Q}_{ij}^{(k)}(z_k^3-z_{k-1}^3)
$$

구성 방정식 (N은 단위 폭당 힘 [N/m], M은 단위 폭당 모멘트 [N·m/m = N] — **단위 폭당 물리량**임을 스키마 description에 반드시 명시할 것).

$$
\begin{bmatrix}\mathbf{N}\\\mathbf{M}\end{bmatrix}
=\begin{bmatrix}\mathbf{A}&\mathbf{B}\\\mathbf{B}&\mathbf{D}\end{bmatrix}
\begin{bmatrix}\boldsymbol{\varepsilon}_0\\\boldsymbol{\kappa}\end{bmatrix}
$$

### 4.5 중립면 정의 (3종)

`mode` 파라미터로 선택하며, 서로 값이 다를 수 있음을 응답의 `axis_definition`으로 항상 밝힌다.

**(a) `beam_equivalent`** — 환산단면(transformed section) 중립축. ply별 공학 계수 E_x(θₖ) 가중 도심.

$$
z_{ns}=\frac{\sum_k E_x(\theta_k)\,t_k\,\bar z_k}{\sum_k E_x(\theta_k)\,t_k}
$$

가정. 1축 응력 상태(측방 수축 자유), 폭 방향 커플링 무시. 좁은 스트립/보 해석에 적합.

**(b) `clt_weighted`** — Q̄₁₁(x방향) 또는 Q̄₂₂(y방향) 가중 도심. ABD와 다음 관계로 동치다(구현은 이 식으로 검증).

$$
z_{ns,x}=\frac{\sum_k \bar Q_{11}^{(k)} t_k \bar z_k}{\sum_k \bar Q_{11}^{(k)} t_k}=\frac{B_{11}}{A_{11}},
\qquad z_{ns,y}=\frac{B_{22}}{A_{22}}
$$

**(c) `clt_full_coupled` (V1)** — 하중 기반 정의. N = 0, M = (M̂,0,0) 를 완전 ABD 역산으로 풀어 ε₀, κ를 얻고

$$
z_{ns,x}=-\frac{\varepsilon_{0x}}{\kappa_x}\quad(\kappa_x\neq 0)
$$

포아송·전단 커플링을 모두 반영한 값. **비대칭 적층에서는 중립면이 하중 조합에 의존**하므로 이 모드는 하중 케이스별로 보고한다.

공통 성질. 대칭 적층이면 세 정의 모두 z_ns = 0 (midplane). 이는 성질 기반 테스트 P5의 검증 항목이다.

### 4.6 정규화 ABD (지표·조건수 계산 전용)

A, B, D는 단위가 달라 그대로 섞어 쓸 수 없다. 전 항목이 Pa 차원이 되도록 다음 **프로젝트 표준 정규화**를 정의한다.

$$
\hat{\mathbf{A}}=\frac{\mathbf{A}}{h},\qquad
\hat{\mathbf{B}}=\frac{\sqrt{12}\,\mathbf{B}}{h^2},\qquad
\hat{\mathbf{D}}=\frac{12\,\mathbf{D}}{h^3},\qquad
\hat{\mathbf{K}}=\begin{bmatrix}\hat{\mathbf{A}}&\hat{\mathbf{B}}\\\hat{\mathbf{B}}&\hat{\mathbf{D}}\end{bmatrix}
$$

B의 계수가 2가 아니라 **√12**인 이유. K̂ = S·[A B; B D]·S, S = diag(h^{-1/2}I₃, (12/h³)^{1/2}I₃) 인 **합동변환(congruence)** 이 되려면 비대각 계수가 √(1/h)·√(12/h³) = √12/h² 이어야 한다. 합동변환이므로 양정치성이 원행렬과 정확히 보존되고, 균질 단일재 판에서 Â = D̂ = Q̄가 되어 해석이 직관적이며, 두께 균등 스케일링(t→αt)에 대해 K̂이 불변이라 조건수·지표가 두께 절대값에 오염되지 않는다.

- `abd_condition_number` := cond₂(K̂)
- `positive_definite` := K̂에 대한 Cholesky 성공 여부

### 4.7 하중 응답과 유효 공학 상수 (V1)

완전 역산으로 컴플라이언스를 얻는다.

$$
\begin{bmatrix}\boldsymbol{\varepsilon}_0\\\boldsymbol{\kappa}\end{bmatrix}
=\begin{bmatrix}\boldsymbol{\alpha}&\boldsymbol{\beta}\\\boldsymbol{\beta}^{T}&\boldsymbol{\delta}\end{bmatrix}
\begin{bmatrix}\mathbf{N}\\\mathbf{M}\end{bmatrix}
$$

역산은 역행렬 대신 `numpy.linalg.solve`(또는 Cholesky) 사용. 유효 막 공학 상수는

$$
E_x^{\mathrm{eff}}=\frac{1}{h\,\alpha_{11}},\quad
E_y^{\mathrm{eff}}=\frac{1}{h\,\alpha_{22}},\quad
G_{xy}^{\mathrm{eff}}=\frac{1}{h\,\alpha_{66}},\quad
\nu_{xy}^{\mathrm{eff}}=-\frac{\alpha_{12}}{\alpha_{11}}
$$

(비대칭 적층은 α에 B 커플링 효과가 포함된 값임을 응답 assumption으로 명시. 굽힘 유효 상수는 δ 기반으로 동일 패턴.)

### 4.8 모델 가정 (모든 응답의 `assumptions[]`로 노출)

- Kirchhoff–Love 판이론(CLT). 횡전단 변형 무시 → 두꺼운 판·샌드위치 코어에는 부정확
- 평면응력 상태의 선형 탄성, 완전 접착(층간 슬립 없음), 층 두께 균일
- 열·흡습 잔류변형 미포함 (V2)
- N, M은 단위 폭당 물리량

---

## 5. 평가 지표 명세

원안 §4의 브레인스토밍을 "정의식이 있는 지표"로 승격했다. 모든 지표는 무차원이고, 정의식·전형 범위·등급 기준을 함께 반환한다. 등급은 임의 점수화 대신 **원시값 + 등급 밴드** 로 보고한다(에이전트가 원시값으로 추가 판단 가능하도록).

### 5.1 MVP 지표

| 지표 | 정의 | 등급 밴드 (기본값) |
|---|---|---|
| `total_thickness` | h | — |
| `areal_mass` | Σρₖtₖ (밀도 입력 시에만) | — |
| `coupling_ratio` | ‖B̂‖_F / √(‖Â‖_F‖D̂‖_F) | <0.01 negligible / <0.05 low / <0.2 moderate / ≥0.2 high |
| `is_symmetric_stack` | 적층 정의의 기하학적 회문 검사 (재료·두께·각도) | bool |
| `membrane_anisotropy` | Â₁₁/Â₂₂ | 0.5~2 balanced / 그 외 directional |
| `bending_anisotropy` | D̂₁₁/D̂₂₂ | 동일 |
| `shear_extension_coupling` | max(\|Â₁₆\|, \|Â₂₆\|) / √(Â₁₁Â₂₂) | <0.01 balanced / <0.1 mild / ≥0.1 strong |
| `bend_twist_coupling` | max(\|D̂₁₆\|, \|D̂₂₆\|) / √(D̂₁₁D̂₂₂) | 동일 |
| `quasi_isotropy_score` | 1 − min(1, (e₁+e₂+e₃)/3), 아래 정의 | >0.95 quasi-isotropic / >0.8 near / ≤0.8 anisotropic |
| `ns_offset_ratio` | z_ns,x / h ∈ [−0.5, 0.5] | \|·\|<0.01 centered / <0.1 offset / ≥0.1 strongly offset |
| `abd_condition_number` | cond₂(K̂) (§4.6) | >1e8이면 W401 경고 |
| `positive_definite` | Cholesky(K̂) 성공 여부 | false면 E402 |

`quasi_isotropy_score`의 편차항 (Q_ref = (Â₁₁+Â₂₂)/2).

$$
e_1=\frac{|\hat A_{11}-\hat A_{22}|}{Q_{ref}},\quad
e_2=\frac{|\hat A_{16}|+|\hat A_{26}|}{Q_{ref}},\quad
e_3=\frac{|\hat A_{66}-\tfrac{1}{2}(\hat A_{11}-\hat A_{12})|}{Q_{ref}}
$$

(등방 재료 단일층에서 e₁=e₂=e₃=0 → score 1이 되는 것이 단위 테스트 항목이다.)

### 5.2 V1 지표

| 지표 | 정의 |
|---|---|
| `membrane_bending_leakage` | 단위 막하중 N=(N̂,0,0) (N̂=1 정규화), M=0 에서 완전 역산 후 (h/2)‖κ‖₂ / ‖ε₀‖₂. 대칭이면 0 |
| `twist_under_bending` | M=(M̂,0,0), N=0 에서 \|κ_xy\|/\|κ_x\| |
| `effective_constants` | §4.7의 E_x, E_y, G_xy, ν_xy (막/굽힘 각각) |
| `in_plane_principal_direction` | E_x^eff(φ)를 φ∈[0°,180°) 1° 간격 스캔한 최대 강성 방향(결정론적 그리드, 난수 없음) |
| `specific_stiffness` | E_x^eff / (areal_mass/h) — 밀도 입력 시에만 |
| `unit_load_response_library` | 단위 하중 6케이스 (N_x, N_y, N_xy, M_x, M_y, M_xy 각 1) 에 대한 ε₀, κ 표 |
| `dominant_coupling_terms` | B̂ 성분을 크기순 정렬한 상위 항 목록 (B11, B16 등 어느 커플링이 지배적인지) |

### 5.3 V2로 이동한 지표

- `warpage_tendency_score` — 제조 후 뒤틀림은 경화 냉각의 열잔류변형이 지배하므로 **CTE(α₁, α₂)와 ΔT 입력이 추가되는 V2에서** 열 모멘트 기반으로 계산한다. MVP에서는 `coupling_ratio`와 `dominant_coupling_terms`가 간접 지표 역할을 한다는 주석을 응답에 포함.
- `manufacturing_robustness_score` — V1 `run_sensitivity_analysis` 결과의 요약 통계로 정의(별도 지표가 아니라 민감도 Tool의 파생값).
- `target_stiffness_gap` — 목표 A/D 대비 거리. 목표 스키마가 필요하므로 V1 `evaluate_laminate`의 선택 입력 `criteria`로 흡수.

### 5.4 지표 공통 규칙

- 분모가 0에 접근하는 지표(비율류)는 |분모| < 1e-30(SI) 이면 값 대신 `null` + W402 경고를 반환한다. NaN/Inf는 어떤 경우에도 응답에 포함하지 않는다.
- 모든 지표는 `indices` 객체에 {value, grade, definition} 형태로 담는다. definition은 한 줄 영어 수식 문자열(에이전트가 재검산 가능하도록).

---

## 6. MCP 인터페이스 명세

### 6.1 서버 기동과 전송

- 기본 전송은 **stdio**. Claude Code/Desktop 로컬 등록 시 포트가 필요 없다.
- `--transport http --host 127.0.0.1 --port 0` 으로 streamable HTTP 모드 지원(공유 서버 운영용). port 0이면 OS 자동 할당, 선택된 포트는 stderr 기동 로그로 출력.
- **stdio 모드에서 stdout에는 JSON-RPC 외 어떤 바이트도 쓰지 않는다.** 로그는 전부 stderr. (`print()` 한 줄이 프로토콜을 깨는 대표 사고 지점이므로 lint 규칙으로 차단.)
- 기동 로그(stderr): server_version, engine_version, transport, port(HTTP일 때), pid.

### 6.2 Tool 카탈로그

| # | Tool | 단계 | 목적 |
|---|---|---|---|
| 1 | `analyze_laminate` | MVP | **에이전트 권장 진입점.** 검증→ABD→중립면→지표를 한 번에 수행하는 원샷 Tool. `include` 옵션으로 부분 선택 가능 |
| 2 | `validate_laminate_input` | MVP | 검증만 수행(계산 없음). 대화형 입력 구성 단계에서 사용 |
| 3 | `compute_abd_matrix` | MVP | ABD만 계산 |
| 4 | `compute_neutral_axis` | MVP | 중립면만 계산 (mode 선택) |
| 5 | `evaluate_laminate` | MVP | 지표 + 등급 + (선택) 사용자 기준 대비 pass/fail + 권고 |
| 6 | `get_reference_cases` | MVP | 내장 기준 케이스의 입력/기대출력 반환. **에이전트가 스키마를 few-shot으로 학습하고 서버를 자가 검증하는 용도** |
| 7 | `get_server_info` | MVP | 버전, 지원 단위계, 한계값(§11), 지표 목록 |
| 8 | `solve_load_response` | V1 | N, M 입력 → ε₀, κ, 유효 공학 상수, 단위하중 라이브러리 |
| 9 | `run_sensitivity_analysis` | V1 | 각도/두께/물성 섭동에 대한 주요 출력의 민감도(중앙차분, 결정론). 에이전트가 20회 호출할 것을 1회로 줄이는 배치 성격 |
| 10 | `generate_design_report` | V1 | 사람용 Markdown 리포트 + LLM용 요약 JSON |
| 11 | `batch_evaluate_laminates` | V1 | 최대 32개 적층안 일괄 평가(에이전트 주도 탐색 루프 가속용) |

원안 대비 변경. `get_server_health` → `get_server_info`로 통합(MCP에 ping이 내장되어 있어 health 전용 Tool은 불필요). `find_available_port` 삭제(§2). V2 후보는 §14 뒤 로드맵 참고.

### 6.3 대표 Tool 명세

공통 입력인 `laminate` 객체는 §7.1을 따른다. 아래는 개별 파라미터만 기술한다.

**`analyze_laminate`**
- 입력: `laminate` (필수), `include` (선택, 기본 ["abd","neutral_axis","indices"]), `neutral_axis_mode` (선택, 기본 "clt_weighted"), `include_debug` (선택, 기본 false)
- 출력: envelope의 `data`에 §7.2의 abd/neutral_surface/indices 블록
- 오류: 입력 검증 실패 시 E1xx/E2xx/E3xx, 수치 실패 시 E4xx

**`compute_neutral_axis`**
- 입력: `laminate`, `mode` ∈ {"beam_equivalent","clt_weighted","clt_full_coupled"(V1)}
- 출력: `neutral_surface` 블록(§7.2). clt_weighted는 x/y 두 값을 모두 반환
- 특기. mode별 정의와 적용 한계를 `axis_definition` 문자열로 응답에 포함(에이전트가 사용자에게 그대로 전달 가능한 한 문장)

**`evaluate_laminate`**
- 입력: `laminate`, `criteria` (선택) — 예: {"max_coupling_ratio": 0.05, "min_quasi_isotropy": 0.9, "target_D11": {...}}
- 출력: `indices` + `evaluation` {pass_fail[], recommendations[]}. criteria 미제공 시 pass_fail은 생략하고 등급만 반환

**`get_reference_cases`**
- 입력: `case_id` (선택, 생략 시 목록 반환)
- 출력: {case_id, description, input(완전한 laminate payload), expected(핵심 기대값과 허용오차)}

### 6.4 공통 응답 envelope와 오류 코드

```json
{
  "status": "ok | warning | error",
  "data": { ... } ,
  "errors":   [{"code": "E200", "message": "...", "field": "laminae[2].material.E1", "suggestion": "..."}],
  "warnings": [{"code": "W110", "message": "...", "field": "...", "suggestion": "..."}],
  "assumptions": ["Classical Lamination Theory (Kirchhoff-Love): transverse shear neglected", "..."],
  "metadata": {
    "server_version": "0.1.0", "engine_version": "0.1.0",
    "unit_system_in": "SI_mm", "units": {"E": "MPa", "thickness": "mm", "A": "N/mm", "B": "N", "D": "N*mm"},
    "method": "clt", "payload_hash": "sha256:..."
  }
}
```

- `status`는 errors가 있으면 error(이때 `data`는 null), warnings만 있으면 warning.
- 오류 코드 체계 (전수. 각 코드는 유발 테스트를 가져야 함 — 성공 기준 S4).

| 코드 | 이름 | 설명 / suggestion 방향 |
|---|---|---|
| E100 | SCHEMA_INVALID | pydantic 검증 실패. 실패 필드 경로와 기대 타입 |
| E101 | UNKNOWN_UNIT_SYSTEM | 지원 목록 제시 |
| E102 | EMPTY_LAMINATE | laminae ≥ 1 필요 |
| E103 | TOO_MANY_PLIES | 한계값(§11)과 분할 제안 |
| E104 | PAYLOAD_TOO_LARGE | 한계값 제시 |
| E200 | NON_POSITIVE_MODULUS | 해당 ply 인덱스, 필드 지목 |
| E201 | POISSON_UNSTABLE | Δ ≤ 0. \|ν₁₂\| < √(E₁/E₂) 조건 제시 |
| E202 | INVALID_MATERIAL_TYPE | isotropic/orthotropic_2d 중 택일 |
| E300 | NON_POSITIVE_THICKNESS | 해당 ply 인덱스 지목 |
| E301 | ANGLE_OUT_OF_RANGE | 정규화 범위 안내 |
| E400 | SINGULAR_SYSTEM | 완전 역산 불가. 적층/물성 재검토 제안 |
| E402 | NOT_POSITIVE_DEFINITE | 물리적으로 불가능한 강성. 물성 입력 오류 가능성 안내 |
| E403 | NAN_INF_DETECTED | 내부 방어선. 입력 echo와 함께 버그 리포트 안내 |
| E500 | COMPUTE_TIMEOUT | 한계값 제시 |
| E501 | INTERNAL_ERROR | stack trace 비노출, 오류 id만 |
| W110 | SUSPICIOUS_UNIT_MAGNITUDE | 단위 오입력 휴리스틱. 예) SI(Pa)인데 E₁=200 → "200 Pa is implausibly soft; did you mean 200e9 Pa or unit_system SI_mm?" |
| W111 | VERY_THIN_PLY | tₖ/h < 1e-6 |
| W112 | EXTREME_MODULUS_RATIO | E₁/E₂ > 1e4 등 |
| W401 | ILL_CONDITIONED | cond₂(K̂) > 1e8 |
| W402 | INDEX_UNDEFINED | 분모 소멸로 일부 지표 null (§5.4) |
| W200 | HIGH_COUPLING | coupling_ratio ≥ 0.2 정보성 경고 |

- W110은 성공 기준 S2의 핵심 장치다. 판정 휴리스틱(기본값). SI에서 1 ≤ E < 1e6 Pa, 또는 thickness > 1 m, SI_mm에서 E > 1e7 MPa 등이면 발동.

### 6.5 결정론 정책과 payload_hash

- 결정론 보장 범위. `data`, `errors`, `warnings`, `assumptions`, `metadata`(payload_hash 포함) 전부. 보장 제외. `include_debug=true`일 때의 `debug`{elapsed_ms, timestamp} 블록.
- `payload_hash` = sha256(canonical_json(입력 payload)). canonical_json은 UTF-8, 키 정렬, 구분자 `(",", ":")`, float는 repr 그대로. 동일 입력 재현·감사 추적용.
- 난수·시각·딕셔너리 순회 순서에 의존하는 코드 금지. 병렬화 없음(단일 요청 계산이 ms 단위라 불필요).

### 6.6 에이전트 UX 규칙 (Tool 작성 지침)

- **description이 곧 문서다.** 각 Tool description에는 (1) 한 줄 목적, (2) 단위 규약 요약("all per-unit-width"), (3) 대표 호출 예 1개, (4) 언제 다른 Tool을 쓸지 한 줄을 포함한다. 각 필드 description에는 단위와 유효 범위를 명시한다.
- 행렬은 3×3 중첩 배열(row-major)로 반환. 6×6 ABD 결합 행렬은 기본 미포함(`include_abd_6x6=true` 옵션) — 토큰 절약.
- 응답 크기 상한을 의식한다. `analyze_laminate` 전체 응답이 대략 4KB를 넘지 않도록 설계하고, `batch_evaluate`는 케이스당 요약(핵심 지표만)을 기본으로 한다.
- 오류의 `suggestion`은 "무엇을 어떻게 바꿔 재호출하라"는 실행 가능한 문장으로 쓴다(에이전트의 자가 복구 루프 전제).
- 서버 수준 `instructions` 필드(MCP 초기화 시 호스트에 전달)에 권장 호출 순서와 단위 규약을 3~5줄로 기술한다(§10.3 템플릿).

---

## 7. 데이터 스키마

### 7.1 입력 `laminate` 객체

| 필드 | 타입 | 필수 | 설명 |
|---|---|---|---|
| `unit_system` | "SI" \| "SI_mm" | ✔ | §3 D4 |
| `laminae` | array, 1..512 | ✔ | **index 0 = 최하단 ply** (§3 D1) |
| `laminae[].thickness` | number > 0 | ✔ | m 또는 mm |
| `laminae[].angle_deg` | number | ✔ | §3 D2 규약 |
| `laminae[].material` | object | ✔ | 아래 두 형태 중 하나 |
| `laminae[].material.type` | "isotropic" \| "orthotropic_2d" | ✔ | |
| (isotropic) `E`, `nu` | number | ✔ | |
| (orthotropic_2d) `E1`, `E2`, `G12`, `nu12` | number | ✔ | 1축 = 섬유 방향 |
| `laminae[].material.rho` | number > 0 | – | 밀도. 있으면 질량 지표 계산 |
| `laminae[].material.name` | string | – | 추적용 라벨 |
| `name` | string | – | 적층안 라벨 (batch 식별용) |
| `reference_output` | "midplane" \| "bottom" \| "top" | – | 기본 midplane. **출력 표기 선호일 뿐이며 어떤 값이든 세 표기 모두 반환** (§3 D5) |

원안과의 차이. `geometry{width,length}`는 ABD·중립면·지표 계산에 불필요하므로 MVP 입력에서 제거했다(beam 절대 강성 EI나 총질량이 필요한 V1 리포트에서 선택 입력으로 부활). `reference_z`는 입력 기하에 영향이 없고 출력 선호일 뿐이므로 `reference_output`으로 개명. `mode`는 laminate 객체에서 빼서 `compute_neutral_axis`의 파라미터로 이동(ABD 계산과 무관하므로).

V1 추가 예정. `materials` 레지스트리(중복 물성 참조용 `material_id`), `layup_notation`("[0/45/90]s" 문자열 파서), CTE 필드(V2).

### 7.2 출력 `data` 블록

```json
{
  "laminate_summary": {"n_plies": 4, "total_thickness": 0.0005, "areal_mass": 0.8, "is_symmetric_stack": true},
  "abd": {
    "A": [[...3x3...]], "B": [[...]], "D": [[...]],
    "A_hat": [[...]], "B_hat": [[...]], "D_hat": [[...]]
  },
  "neutral_surface": {
    "mode": "clt_weighted",
    "x": {"z_from_midplane": 0.0, "z_from_bottom": 0.00025, "zeta": 0.5},
    "y": {"z_from_midplane": 0.0, "z_from_bottom": 0.00025, "zeta": 0.5},
    "axis_definition": "Q11-weighted centroid, equals B11/A11; direction-decoupled approximation"
  },
  "indices": {
    "coupling_ratio": {"value": 0.0, "grade": "negligible", "definition": "||B_hat||_F / sqrt(||A_hat||_F * ||D_hat||_F)"},
    "quasi_isotropy_score": {"value": 0.62, "grade": "anisotropic", "definition": "..."}
  },
  "evaluation": {"pass_fail": [], "recommendations": []}
}
```

### 7.3 완전한 호출 예시 (문서·description·테스트 공용 픽스처)

입력 ([0/90]s, T300/5208급 물성, SI_mm).

```json
{
  "laminate": {
    "unit_system": "SI_mm",
    "name": "cross_ply_symmetric",
    "laminae": [
      {"thickness": 0.125, "angle_deg": 0,  "material": {"type": "orthotropic_2d", "E1": 181000, "E2": 10300, "G12": 7170, "nu12": 0.28, "name": "T300/5208"}},
      {"thickness": 0.125, "angle_deg": 90, "material": {"type": "orthotropic_2d", "E1": 181000, "E2": 10300, "G12": 7170, "nu12": 0.28}},
      {"thickness": 0.125, "angle_deg": 90, "material": {"type": "orthotropic_2d", "E1": 181000, "E2": 10300, "G12": 7170, "nu12": 0.28}},
      {"thickness": 0.125, "angle_deg": 0,  "material": {"type": "orthotropic_2d", "E1": 181000, "E2": 10300, "G12": 7170, "nu12": 0.28}}
    ]
  }
}
```

기대 성질(수치는 Phase 1에서 확정해 `get_reference_cases`와 회귀 테스트에 내장). B ≈ 0, z_ns = 0, A₁₆ = A₂₆ = 0, D₁₁ ≠ D₂₂(외측 0° ply가 굽힘 지배), status = "ok".

---

## 8. 검증 계획

정답의 출처를 4원화한다. **(1) 폐형해, (2) 성질 기반, (3) 독립 오라클, (4) 문헌 벤치마크.** 수치 정답을 사람이 손으로 박아 넣는 방식은 이 문서에서 금지한다(전사 오류가 그대로 "정답"이 되는 위험 차단).

### 8.1 폐형해 기준 케이스 (수식을 테스트에 내장)

| ID | 케이스 | 기대값 (기호 수식 그대로 코드화) |
|---|---|---|
| R1 | 등방 단일층 (E, ν, h) | A = hQ_iso, B = 0, D = (h³/12)Q_iso, z_ns = 0, quasi_isotropy_score = 1 |
| R2 | 직교이방 단일층 0° (h) | A = hQ, B = 0, D = (h³/12)Q, z_ns = 0 |
| R3 | [0/90] 비대칭 2층 (각 t) | A₁₁=A₂₂=(Q₁₁+Q₂₂)t, A₁₂=2Q₁₂t, A₆₆=2Q₆₆t, A₁₆=0, B₁₁=−B₂₂=(Q₂₂−Q₁₁)t²/2, B₁₂=B₆₆=B₁₆=B₂₆=0, D₁₁=D₂₂=(Q₁₁+Q₂₂)t³/3, z_ns,x=B₁₁/A₁₁=t(Q₂₂−Q₁₁)/(2(Q₁₁+Q₂₂)), beam 모드는 t(E₂−E₁)/(2(E₁+E₂)) |
| R4 | [0/90]s 대칭 4층 (각 t) | B = 0, A₁₁=A₂₂=2t(Q₁₁+Q₂₂), D₁₁=(14Q₁₁+2Q₂₂)t³/3, D₂₂=(2Q₁₁+14Q₂₂)t³/3, z_ns=0 |
| R5 | [+θ/−θ] 반대칭 2층 (각 t) | A₁₆=A₂₆=0, D₁₆=D₂₆=0, B₁₁=B₁₂=B₂₂=B₆₆=0, B₁₆=−t²Q̄₁₆(θ), B₂₆=−t²Q̄₂₆(θ) |

R3~R5는 D1(bottom-first) 규약 하의 도출이다. 구현이 규약을 어기면 부호가 뒤집혀 즉시 검출된다(규약 준수 테스트를 겸함).

### 8.2 성질 기반 테스트 (hypothesis로 무작위 적층 생성)

| ID | 성질 | 근거 |
|---|---|---|
| P1 | ply 순서를 임의로 섞어도 **A는 불변** | A는 각도 다중집합에만 의존 |
| P2 | 적층 상하 반전 시 A, D 불변, **B는 부호 반전** | z → −z 대칭 |
| P3 | 두께 균등 스케일 t→αt 시 A→αA, B→α²B, D→α³D, 그리고 K̂·조건수·모든 무차원 지표 불변 | 적분 차수 / §4.6 정규화 |
| P4 | 전 ply 공통 회전 φ에 대해 M∈{A,B,D} 각각 I₁(M)=M₁₁+M₂₂+2M₁₂ 와 I₂(M)=M₆₆−M₁₂ 불변 | 회전 불변량 (본 문서 작성 시 대수적으로 재확인 완료) |
| P5 | 대칭 적층 생성기 → ‖B̂‖_F ≤ tol, 세 중립면 정의 모두 z_ns ≈ 0 | 정의 |
| P6 | 유효 물성 범위의 임의 적층 → K̂ 양정치, Cholesky 성공 | 변형 에너지 양정치성 |
| P7 | balanced 적층(±θ 쌍) 생성기 → A₁₆=A₂₆≈0 | 정의 |
| P8 | 동일 payload 2회 호출 → 응답 바이트 동일 | 결정론 (S1) |

### 8.3 독립 오라클 (이중 구현)

- `tests/oracle/` 에 **sympy 기반 CLT를 별도로 구현**한다(운영 코드와 알고리즘·저자 분리, 유리수 연산). 무작위 케이스 N=50에 대해 numpy 엔진과 rtol 1e-9로 대조.
- 오라클 구현은 운영 코드를 import하지 않는다(복사-붙여넣기 오류 전파 차단).

### 8.4 문헌 벤치마크

- 재료. T300/5208급 흑연/에폭시 (E₁=181 GPa, E₂=10.3 GPa, G₁₂=7.17 GPa, ν₁₂=0.28) — Jones, *Mechanics of Composite Materials* 계열 교과서의 표준 예제 물성.
- Phase 4에서 교과서 예제([±45], [0/90], quasi-isotropic 등)의 공표값을 대조하고, 검증된 수치를 `get_reference_cases`와 회귀 테스트에 **그때** 고정한다(계획 단계에서 수치를 옮겨 적지 않는 이유는 §8 서두 참조).

### 8.5 허용오차 정책 (`tolerance_policy`로 문서화·응답 노출)

| 대조 대상 | 기준 |
|---|---|
| 엔진 vs 폐형해 | rtol 1e-12, atol 스케일 = 1e-12·‖A‖ 등 성분별 |
| 엔진 vs sympy 오라클 | rtol 1e-9 |
| 엔진 vs 문헌값 | rtol 5e-3 (공표값 반올림 감안) |
| B≈0 판정 (P5) | ‖B̂‖_F ≤ 1e-9·‖Â‖_F |

---

## 9. 아키텍처

```
LaminateAnalyzerMCP/
├─ pyproject.toml              # 패키징, [project.scripts] laminate-mcp
├─ server/
│  ├─ main.py                  # FastMCP 서버, Tool 등록, transport 선택 (엔진 로직 없음)
│  ├─ config.py                # 한계값(§11), 허용오차, 버전 상수
│  ├─ schemas.py               # pydantic v2 입력/출력 모델 (필드 description = 에이전트 문서)
│  ├─ errors.py                # 오류/경고 코드 enum + suggestion 템플릿 (§6.4의 단일 소스)
│  ├─ solver/                  # ★ 순수 함수 계층. MCP/pydantic을 import하지 않는다
│  │  ├─ material.py           # Q, Q̄, S̄, E_x(θ), 물성 유효성
│  │  ├─ abd.py                # z좌표, A/B/D, 정규화 K̂ (§4.6)
│  │  ├─ neutral_axis.py       # 3종 중립면 (§4.5)
│  │  └─ response.py           # V1: 하중 응답, 유효 상수
│  └─ services/
│     ├─ validation.py         # 스키마 이후의 물리 검증, W110 휴리스틱
│     ├─ evaluation.py         # §5 지표, 등급, 권고
│     └─ envelope.py           # 공통 응답 조립, canonical json, payload_hash
├─ tests/
│  ├─ test_material.py, test_abd.py, test_neutral_axis.py
│  ├─ test_properties.py       # §8.2 (hypothesis)
│  ├─ test_reference_cases.py  # §8.1, §8.4
│  ├─ test_mcp_stdio.py        # 프로토콜 스모크 (tools/list, 호출, 오류 envelope)
│  ├─ test_determinism.py      # P8, payload_hash
│  └─ oracle/clt_sympy.py      # §8.3 (운영 코드 import 금지)
└─ docs/
   ├─ mcp_laminate_planning.md # 본 문서
   ├─ math_spec.md             # §4의 유도 상세 (Phase 4)
   └─ agent_guide.md           # 에이전트용 사용 가이드 (Phase 5)
```

원칙.
- `solver/`는 numpy만 아는 순수 함수 계층으로 유지한다. MCP 없이 단독 테스트·재사용(다른 프로젝트에서 import) 가능해야 한다.
- 오류 코드와 suggestion 문구는 `errors.py` 한 곳에서만 정의한다(문서·테스트가 이를 소스로 참조).
- 의존성은 §3 D12로 고정. lock은 `uv`.

---

## 10. 운영 계획

- 로컬 등록(개발 기본). `claude mcp add laminate-analyzer -- uv run --directory /home/koopark/claude/LaminateAnalyzerMCP laminate-mcp`
- HTTP 모드(선택). `laminate-mcp --transport http --port 0` → stderr에 실제 포트 출력. 우선순위는 사용자 지정 포트 → 42000–42999 스캔 → OS 자동 할당(원안 정책 유지, 위치만 Tool에서 기동 옵션으로 이동).
- graceful shutdown(SIGTERM 처리), systemd/재기동 스크립트는 HTTP 운영 채택 시 Phase 6에서 작성.
- 버전 정책. `server_version`(인터페이스)과 `engine_version`(수치 커널)을 분리해 metadata로 노출(원안 유지).

### 10.3 서버 instructions 템플릿 (MCP 초기화 시 호스트로 전달)

```
Laminate analyzer: deterministic CLT calculations for composite laminates.
Start with analyze_laminate (one-shot). laminae[0] is the BOTTOM ply.
Angles in degrees, CCW from laminate x-axis. N/M are per-unit-width.
unit_system "SI" = Pa/m, "SI_mm" = MPa/mm. Never compute ABD yourself;
call get_reference_cases for worked examples.
```

---

## 11. 보안/안정성 한계값

| 항목 | 값 | 초과 시 |
|---|---|---|
| 최대 ply 수 | 512 | E103 |
| 최대 payload | 1 MiB | E104 |
| 계산 타임아웃 | 10 s | E500 |
| batch 크기 | 32 | E103 준용 |
| NaN/Inf 입력 | 금지 | E100 |
| NaN/Inf 출력 | 방어선 | E403 |
| stack trace | 응답 비노출, stderr 로그만 | E501 |
| 파일/네트워크 접근 | payload로부터 일절 없음 (경로·URL 필드 자체가 없음) | — |

---

## 12. 구현 단계 (Phase + DoD 게이트)

에이전트 구현 기준이므로 날짜 대신 게이트로 관리한다. 각 Phase는 DoD 통과 전 다음으로 진행 금지.

**Phase 0 — 사양 확정**
- 작업: §15 미결 사항을 사용자에게 확인(불가 시 기본값 채택 기록), 리포지토리 `git init` + 본 문서 커밋.
- DoD: §15 전 항목에 결정 기록 존재.

**Phase 1 — 계산 엔진 (solver/)**
- 작업: material.py, abd.py, neutral_axis.py 구현. §8.1 폐형해 + §8.2 P1~P7 테스트 작성.
- DoD: `pytest tests/ -x` 녹색, `pytest --cov=server/solver --cov-fail-under=90`.

**Phase 2 — MCP 래핑**
- 작업: schemas.py(필드 description 포함), errors.py, envelope.py, main.py(stdio). MVP Tool 7종 등록. 결정론 테스트(P8).
- DoD: `test_mcp_stdio.py` 녹색. MCP Inspector(`mcp dev server/main.py`)로 `analyze_laminate` 호출 데모. 모든 E/W 코드에 유발 테스트 존재(S4).

**Phase 3 — 평가 계층**
- 작업: evaluation.py(§5.1 지표 전부), W110 휴리스틱, `evaluate_laminate`·`get_reference_cases` 완성.
- DoD: 지표별 단위 테스트(등방 단일층 quasi_isotropy=1, 대칭 적층 coupling=0 등) 녹색.

**Phase 4 — 검증 강화**
- 작업: sympy 오라클(§8.3), 문헌 벤치마크 수치 확정·내장(§8.4), 강건성 테스트(극단 물성비·초박층·512 ply), math_spec.md.
- DoD: 기준 케이스 총 20개 이상 녹색(S3). 오라클 대조 rtol 1e-9 통과.

**Phase 5 — 에이전트 통합**
- 작업: agent_guide.md, 서버 instructions, Claude Code에 실제 등록 후 시나리오 테스트 — "이 적층 평가해줘" 한 문장으로 에이전트가 올바른 Tool 시퀀스를 밟는지, 오류 유발 입력에서 suggestion만으로 자가 복구하는지.
- DoD: S5 시나리오 통과 기록(대화 로그를 docs/에 보관).

**Phase 6 — 운영 옵션 (선택)**
- 작업: HTTP transport, 포트 자동 할당, 재기동 스크립트, 배포 가이드.
- DoD: HTTP 모드 스모크 테스트.

이후 V1(Tool 8~11, §5.2 지표), V2(열/흡습 CTE·ΔT와 warpage, 층별 응력 복원, Tsai-Wu/Tsai-Hill/Max Stress 파손 판정 — 강도 입력 Xt, Xc, Yt, Yc, S 스키마 추가)로 확장한다.

---

## 13. 구현 체크리스트

구현 에이전트가 직접 갱신할 것. (2026-07-16 구현 세션 반영 — 상세는 리포지토리 `context-notes.md`)

- [x] P0. §15 결정 기록(Q1~Q8 기본값 채택), git init, 초기 커밋
- [x] P1. material.py (Q, Q̄, S̄, E_x, 물성 검증)
- [x] P1. abd.py (z좌표, ABD, K̂ 정규화)
- [x] P1. neutral_axis.py (beam_equivalent, clt_weighted)
- [x] P1. 폐형해 테스트 R1~R5
- [x] P1. 성질 테스트 P1~P7 (hypothesis)
- [x] P1. solver 커버리지 ≥ 90% (실측 98%, services 포함)
- [x] P2. schemas.py + errors.py + envelope.py
- [x] P2. stdio 서버, MVP Tool 7종 (패키지는 `server/` 대신 `app/` — HEAXHub fastapi 스택 정합, 부록 C 14)
- [x] P2. 결정론 테스트 P8 + payload_hash
- [x] P2. 오류/경고 코드 유발 테스트 — E400(하중응답 V1)·E500(타임아웃 V1)만 트리거 유예, 카탈로그 전수 테스트로 대체
- [x] P2. 실프로세스 stdio 왕복 + uvicorn(root-path) 스모크로 Inspector 데모 대체
- [x] P3. evaluation.py 지표 + 등급 밴드 (9지표 + summary 3항목)
- [x] P3. W110 단위 휴리스틱 (+W111/W112/W120)
- [x] P3. get_reference_cases 내장 케이스 3종 (자가 검증 루프 테스트 포함)
- [x] P4. sympy 오라클(변환행렬 T·Reuter 독립 경로) + 무작위 50케이스 rtol 1e-9 대조
- [ ] P4. 문헌 벤치마크 수치 확정·내장 (유일한 잔여 — 교과서 공표값 대조)
- [x] P4. 강건성 테스트 (512 ply, 극단 물성비, 초박층, 각도 경계)
- [x] P4. math_spec.md (√12 합동변환 유도, B11/A11 동치 증명, 불변량 포함)
- [x] P5. 서버 instructions + `laminate://guide` 리소스 + agent_guide.md
- [x] P5. `.mcp.json` 상호 등록 + **S5 시나리오 로그** (docs/s5_scenario_log.md — 두 MCP 실 stdio 세션으로 materialtwin 실측 E→적층 해석→W110 복구→리포트 체인 기록)
- [x] P6. HTTP transport (streamable HTTP + /health) — hwax 등록 요구로 선행 구현
- [x] P6+. **HEAXHub 등록 완료**: integrations/ 심볼릭 링크(in-tree 통합) + 스캐너 실행 → 카탈로그 등록(v0.2.0)·빌드(6.1s)·서비스 기동(9117, /health 200)·Caddy 라우트 등록까지 실증. 포털 경유 접속은 authz 게이트(team) 통과용 토큰만 남음
- [x] V1. Tool 4종 (solve_load_response/run_sensitivity_analysis/batch_evaluate_laminates/generate_design_report) + §5.2 지표(누출/비틀림/유효상수/주강성방향/비강성/지배커플링항) + E400·E500 실트리거

---

## 14. 최종 산출물 정의

- 실행 가능한 MCP 서버 (stdio 기본, `uv run laminate-mcp`)
- Tool API 문서 = 스키마 description 그 자체 + agent_guide.md
- 검증 케이스/회귀 테스트 세트 (폐형해 + 성질 + 오라클 + 문헌, 20+)
- 수학 사양 문서 (math_spec.md)
- 운영/등록 가이드 (Claude Code 등록 명령 포함)

---

## 15. 미결 사항 (기본값 포함 — 결정 없이도 진행 가능)

| # | 질문 | 기본값 (미확인 시 채택) |
|---|---|---|
| Q1 | 기본 단위계를 SI_mm(MPa·mm)로 할까? (FEA 실무 관례) | 기본값 없음·필수 입력으로 강제 (unit_system 생략 시 E101 → 단위 실수 원천 차단) |
| Q2 | imperial(psi·in) 지원 필요? | V1로 연기 |
| Q3 | HTTP transport를 MVP에 포함? | 미포함 (stdio만, Phase 6 선택) |
| Q4 | `generate_design_report` 언어 | 한국어 기본 + 영어 옵션 |
| Q5 | V2 우선순위 (열 warpage vs 파손 판정) | 열 warpage 우선 (원안 4.4의 warpage 지표 의도 복원) |
| Q6 | materialtwin 소규모 증분(orientation 노출·입력, attributes 쓰기 — §16.4)의 진행 시점 | 본 프로젝트 V1 착수 시점에 MaterialTwinWeb 백로그로 함께 진행 (그 전까지는 시편 label 규약으로 우회) |
| Q7 | `estimate_ply_properties` (미시역학 추정 Tool) 시점 | V2 (열 warpage와 함께) |
| Q8 | 오류 메시지 언어 — materialtwin은 한국어 dict 관례 확정, 본 계획 D10은 영어 | ✅ **채택 완료(v2.4)** — 한국어로 정렬, D10 개정됨 |

---

## 16. 지식 축적과 materialtwin MCP 연계 (현황 실측 기반, MVP 범위 아님)

반복 사용으로 "특정 재료·물성 조합에 대한 이해"가 쌓이게 하되, D7(무상태)·D8(결정론)을 깨지 않는 설계. 본 절은 MaterialTwinWeb의 **실제 MCP 구현을 코드 레벨로 확인한 결과**(2026-07-16, `backend/mcp_server.py` 937줄, `docs/MCP.md`)에 기반한다.

### 16.1 연계 대상 현황 — materialtwin MCP는 이미 존재한다

| 항목 | 실측 내용 |
|---|---|
| 서버 | FastMCP `"materialtwin"`, stdio. `backend/mcp_server.py` 단일 파일. 웹과 동일 SQLite+Parquet 공유 |
| 도구 | **20종** — 조회 13 (`list_materials`, `get_material`, `get_curve`, `get_fits`, `get_mat_card`, `search_by_property`, `find_materials_in_property_range`, `database_summary`, `material_taxonomy`, `property_distribution`, `coverage_gaps`, `plot_curve`, `plot_ashby`) + 등록·수정·삭제 7 (`register_material`, `register_tensile_test`, `register_relaxation_test`, `update_material`, `delete_material`, `delete_test`, `recompute_properties`) |
| 리소스/프롬프트 | `materialtwin://guide`, `materialtwin://taxonomy` 리소스 + `find_material`, `register_test_data` 프롬프트 |
| 단위 관례 | 응답의 E는 **GPa(소수 3자리 반올림)**, 응력 MPa(2자리). 등록 입력은 strain 무차원 + stress MPa. LS-DYNA ton·mm·s 관례 |
| 오류 관례 | dict 도구는 `{"error": "한국어 사유"}` (MCP isError 아님, 한국어 확정 — 5라운드 적대 리뷰 거침) |
| 데이터 규칙 | `list_materials`/`search_by_property`는 **유효(valid=true) 시험만** 대표값으로 사용. `get_material`은 valid 플래그를 노출해 이상치 오인을 차단 |
| 등록 스코프 | `.mcp.json`이 **MaterialTwinWeb 프로젝트 스코프** — 본 프로젝트에서 함께 쓰려면 이쪽 `.mcp.json`(또는 user scope)에 materialtwin 등록을 추가해야 한다 |

따라서 v2.1에서 제안했던 "MCP 파사드 신설"은 **철회**한다. 필요한 것은 신설이 아니라 (a) 본 프로젝트에서의 등록, (b) 에이전트 조합 절차, (c) 아래 16.4의 소규모 갭 보완뿐이다.

### 16.2 원칙 — 지식은 3층으로 분리, 계산기는 끝까지 무상태

| 층 | 내용 | 저장소 | 기록 주체 |
|---|---|---|---|
| L1 재료 지식 | 실측 E·항복·UTS·구성방정식 피팅·점탄성(Prony) | **materialtwin DB** (조회·등록 모두 MCP로 이미 가능) | materialtwin MCP |
| L2 설계 이력 | 평가한 적층안의 payload_hash + 입력 요약 + 핵심 지표 | 사용 프로젝트의 `laminate_runs.jsonl` | **에이전트** (매 호출 후 1줄 append) |
| L3 설계 인사이트 | "유리/카본 하이브리드는 비대칭 시 coupling_ratio가 쉽게 0.2를 넘는다" 류 정성 지식 | 에이전트 메모리 / 프로젝트 CLAUDE.md | 에이전트 |

계산 서버에 지식을 넣지 않는 이유. 상태가 생기면 D7·D8이 무너지고, 재료 DB는 materialtwin과 중복 구축이 된다. L2 로그가 있으면 "전에 평가한 유사 적층 찾기"는 에이전트가 jsonl을 grep하는 것으로 충분하다.

### 16.3 재료 해석 체인 — "강성을 모를 때" 에이전트 표준 동작 (실제 도구명 기준)

1. 사용자 제공 인라인 물성
2. LaminateAnalyzer 내장 `materials` 레지스트리 (V1)
3. **materialtwin 조회** — `list_materials(query=...)` 또는 `search_by_property(prop="E_GPa", ...)` → `get_material(id)`로 상세 확인(**valid=true 시험만** 채택) → 필요 시 `get_curve`/`get_fits`로 근거 확인
4. **미시역학 추정** — `estimate_ply_properties` Tool (V2 신규, Q7). 섬유/기지 물성 + V_f → E₁(혼합법칙), E₂·G₁₂(Halpin-Tsai), ν₁₂(혼합법칙). 결정론적 순수 함수라 본 서버 철학에 부합
5. 문헌 대표값 + 명시적 경고, 그래도 없으면 사용자에게 질문

**단위 브리지 (에이전트 책임 + 서버 크로스체크).** materialtwin의 `E_GPa`를 본 서버 `SI_mm`(MPa)로 넘길 때 ×1000 변환은 에이전트가 수행한다. 실수하면 본 서버의 W110(자릿수 휴리스틱)이 잡아내는 이중 방어 구조다. E_GPa가 소수 3자리 반올림(=1 MPa 분해능)이라는 점은 적층 계산 입력으로 충분함을 명시해 둔다.

**provenance 스키마 확장 (V1, MVP 스키마 불변).**
- `laminae[].material.source` 선택 필드: `{"type": "measured | estimated | assumed | user", "ref": "materialtwin:material/42/test/7", "confidence": "high"}` — 응답 `assumptions[]`에 "E1 measured (materialtwin material 42, test 7), nu12 assumed 0.30" 형태로 전파
- 경고 코드 신설: **W120 ASSUMED_CONSTANT** (실측 없이 가정한 상수가 섞였을 때 어느 상수인지 명시)

**실측 데이터의 한계 (materialtwin 현황 기준 사실).**
- materialtwin에는 **ν(포아송비)와 G가 없다** — 단축 인장 기반이므로 당연하다. 등방 ply조차 ν는 가정값(금속 ~0.3, 폴리머 ~0.35)+W120으로 처리한다.
- 직교이방 ply 카드(E₁/E₂/G₁₂/ν₁₂)를 실측으로 구성하려면 0°/90°/±45° 쿠폰(ASTM D3518)이 필요한데, **웹 스키마의 `specimen.orientation`이 MCP 표면에는 노출·입력 모두 안 된다**(`register_tensile_test`에 orientation 파라미터 없음, `get_material`도 미반환). 갭 보완 전 임시 우회는 시편 label 명명 규약("L0-0deg" 등)이다.
- materialtwin의 E 신뢰도 정보(crosshead 저평가, R² confidence)는 `get_material` 상세에서 확인해 `source.confidence`로 넘겨받는다.

### 16.4 현황 대비 갭 — MaterialTwinWeb 백로그 제안 (소규모 증분)

파사드·신규 서버가 아니라 기존 `mcp_server.py`에 대한 작은 증분이다. 진행 시점은 Q6.

| 갭 (실측) | 최소 변경 제안 |
|---|---|
| orientation 미노출·미입력 | `register_tensile_test`에 `orientation` 선택 파라미터 추가 + `get_material` 시편 정보에 orientation 반환 (웹 스키마엔 이미 컬럼 존재 — 스키마 변경 0) |
| `attributes` 쓰기 불가 (`register_material`이 `{"source":"mcp"}` 하드코딩, `update_material`은 name/category/description/code만) | `update_material`에 `attributes` 병합 파라미터 추가 → 에이전트가 도출한 직교이방 ply 카드를 `attributes.ply_card`로 영속화하는 슬롯 확보 (읽기는 `get_material`이 이미 attributes를 반환하므로 즉시 왕복 성립) |
| 직교이방 카드 조합 도구 없음 | 위 두 갭이 닫히면 "orientation별 유효 시험 → E₁/E₂/G₁₂ 조합 → attributes 저장"은 에이전트 절차로 충분하므로 전용 `get_ply_card` 도구는 **보류** (과설계 방지) |
| 오류 관례 상이 (materialtwin 한국어 dict vs 본 계획 D10 영어) | 생태계 정합 관점의 결정 필요 — **Q8** |

### 16.5 Twin 검증 루프 (V2)와 전체 체인

- 순방향. 본 서버가 예측한 적층판 유효 강성 E_x^eff ↔ materialtwin에 등록된 **라미네이트 쿠폰 실측 E**(`get_material`) 대조. 오차 임계(예: 5%) 초과 시 ply 물성 재검토 신호.
- 역방향(캘리브레이션). 실측에 맞도록 ply 물성을 조정하는 역문제는 §1.1 원칙대로 **에이전트 주도 반복 호출**로 수행한다.
- 전체 체인이 이미 절반 존재한다. 재료 탐색(`find_material` 프롬프트, Ashby 검색) → ply 물성 확보(16.3 체인) → **적층 평가(본 서버)** → 해석용 카드 도출(`get_mat_card`, *MAT_024/*MAT_098) → 시험 등록으로 환류(`register_tensile_test`). 본 서버는 이 체인에서 비어 있는 "적층 이론 계산" 칸을 채우는 조각이며, 추적성은 test_id ↔ source.ref ↔ payload_hash로 연결된다.
- 정합 벤치마크. materialtwin의 guide 리소스·프롬프트 패턴은 본 서버 §6.6(instructions)·§10.3과 같은 사상이므로, 구현 시 `laminate://guide` 리소스를 동일 패턴으로 제공하는 것을 Phase 5에 포함한다.

### 16.6 hwax portal(HEAXHub) 기반 주소 체계 — IP 대신 슬러그 (현황 실측 기반)

서버 간·에이전트-서버 간 주소를 IP:port로 관리하지 않는다. HEAXHub 실측 결과(2026-07-16, `backend/app/services/integration_launcher.py`, `config/stacks.yaml`, `docs/API_REFERENCE.md`) 포털이 이미 슬러그 기반 주소 체계를 제공한다.

**실측으로 확인된 포털의 기존 능력**
- 런처가 앱에 `$PORT`(loopback 전용 바인드)와 `$ROOT_PATH=/apps/{slug}`를 주입하고, Caddy admin API로 `/apps/{slug}/* → 127.0.0.1:<port>` 라우트를 동적 등록한다. **포트는 런처만 알고, 클라이언트는 슬러그만 안다.**
- `proxy` 모드 — HEAXHub가 프로세스를 직접 돌리지 않아도 **외부 upstream URL을 `/apps/{slug}/*`에 매핑**할 수 있다(기존 서비스를 슬러그화하는 데 사용 가능).
- 카탈로그 API `GET /apps`, `GET /apps/{id}` — 에이전트가 슬러그를 **동적으로 발견**하는 레지스트리로 쓸 수 있다.
- 전체 경로 체인. `https://hwax.sec.samsung.net/heax-hub/apps/<slug>/...` → 상위 포털이 `/heax-hub/` strip → HEAXHub Caddy가 `/apps/<slug>` strip → 앱. 상위 포털은 websocket(`/ws`)도 이미 통과시키는 실적이 있다.

**본 프로젝트 적용 (Phase 6과 연동)**
- 로컬 개발(현 단계)은 stdio + `.mcp.json`이라 IP 문제 자체가 없다. 슬러그 주소는 **원격/공유 배포 단계**의 이야기다.
- 배포 시 본 서버를 `--transport http`(D6에 이미 존재)로 켜고 HEAXHub integration(fastapi 계열 service 스택 또는 proxy 모드)으로 등록 → 고정 주소 `…/apps/laminate-mcp/mcp`. 에이전트 등록은 `claude mcp add --transport http laminate <URL>` 한 줄.
- materialtwin MCP는 현재 stdio 전용이나 FastMCP transport 전환은 소규모(런 모드 인자 추가 수준) — MaterialTwinWeb 백로그(§16.4)에 병기.
- 서버끼리는 여전히 직접 통신하지 않으므로(§16.3 원칙), "상호 발견"은 결국 **에이전트가 두 슬러그를 아는 것**으로 축소된다. 정적(슬러그 관례 고정)이 기본, 동적(`GET /apps` 질의)은 선택.

**배포 전 검증 항목 (2026-07-16 PAT E2E로 완결 — 잔여 1건)**
1. ~~DNS rebinding Host 검증~~ ✅ 해소 — 포털 Host로 421 나던 것을 loopback 바인드+프록시 경계 전제로 비활성화, 포털 도메인 Host 헤더로 200/SSE 실증
2. ✅ **SSE의 Caddy 통과 실증** — Bearer PAT로 `:4180/apps/laminate_analyzer_mcp/mcp` initialize 호출 → 200 + `text/event-stream` 스트림 정상 수신
3. ✅ **포털 인증 완결** — HEAXHub에 PAT 기능을 정식 구현(commit 6221405: `POST/GET/DELETE /api/v1/auth/tokens`, sha256 해시 저장, 폐기·만료·audit). authz/deps가 `heax_pat_` 프리픽스로 분기. 익명 401 유지 확인. 접속: `claude mcp add --transport http laminate-analyzer <포털베이스>/apps/laminate_analyzer_mcp/mcp --header "Authorization: Bearer <PAT>"`
4. ✅ **`Mcp-Session-Id` 프록시 통과 실증** — initialize 응답 헤더 수신 → 동일 세션으로 notifications/initialized(202)·tools/list(Tool 11종 반환)까지 세션 지속 확인
5. cae00 오프라인 배포 제약(사전 빌드 산출물 배송 방식)에 MCP 서버 포함 — 미착수 (유일 잔여)
6. HEAXHub에 MCP 전용 스택 정의가 없음 — **fastapi 스택으로 등록·빌드·기동까지 실증 완료**, 전용 스택은 불필요로 판명
비고. 상위 HWAX 포털(hwax.sec.samsung.net) 1단이 추가된 운영 환경(cae00)에서는 5번 배송과 함께 재확인한다 — websocket 통과 실적상 리스크 낮음.

---

## 17. V2-1차: 열탄성 휨 + 크랙 차폐 해석해 (2026-07-16 밤 확정 사양, 서버 0.3.0)

사용자 확정 방향. (a) 동박률·층두께·판 크기로 고온 곡률/휨을 해석해로 계산, (b) 피보호층
주변 보호층의 점탄성과 크랙 발생·진전 메커니즘의 해석적 계산식을 넣을 수 있는 만큼 탑재.
"기능을 하나씩 넣어 경향을 설명"하는 목적 — 전 수식이 폐형해·결정론이다.

### 17.1 열탄성 확장 (compute_thermal_response)

- 재료에 선택 CTE 추가: isotropic `alpha`, orthotropic `alpha1, alpha2` [1/K].
  (|α|>1e-3 이면 ppm 입력 착오 의심 → W110 계열 경고. 탄소섬유 α₁<0 허용.)
- α 변환: αx = α₁m²+α₂n², αy = α₁n²+α₂m², αxy = 2mn(α₁−α₂) (공학 전단).
- 열하중: N_th = ΔT Σ Q̄α t_k, M_th = ΔT Σ Q̄α z̄_k t_k → K[ε₀;κ] = [N_th;M_th] (자유 열변형).
- 산출: 유효 CTE(αx,αy,αxy = ε₀/ΔT), 열곡률 κ, **ply별 잔류응력** σ = Q̄(ε₀+z̄κ−αΔT)
  (평형 검증: Σσt=0, Σσz̄t−적분 모멘트=0이 단위 테스트).
- **휨(warpage)**: 판 {Lx,Ly} 주어지면 w(x,y) = −½(κx x²+κy y²+κxy xy)의 9점(모서리4+변중4+중심)
  범위 = coplanarity. 순수 κx 실린더에서 w = κLx²/8 검증.
- ΔT 규약: T_현재 − T_무응력기준. 가정 명시: 선형 CTE(Tg 전이 미반영 — FR-4는 Tg 이상에서
  α 급변), 자유 경계, 소변형.
- **동박률 균질화 (homogenize_layer)**: 성분 [{material(iso, E·ν·α·ρ), volume_fraction}] →
  면내 병렬(Voigt) E=Σf·E, ν=Σf·ν, **α=Σf·E·α/Σf·E**(힘 평형), ρ=Σf·ρ. Σf=1 검증.
  동박층 = {Cu f=동박률, 수지 f=1−동박률}. 상한 모델임을 assumption으로 명시.
- 검증 폐형해: **Timoshenko 바이메탈** κ = 24Δα·ΔT/(h(14+n+1/n)) (등두께, n=E₁/E₂, 동일 ν
  이면 판=보 동일 — 유도 근거 math_spec) + 대칭 적층 κ_th=0 + 단일재 α_eff=α.

### 17.2 크랙 발생·차폐 해석해 (assess_crack_shielding)

대상 구도: 취성 피보호층(target ply)과 이웃 보호층. 전부 문헌 확립 폐형해, 가정 명시.

| 량 | 식 | 판단 |
|---|---|---|
| 평면변형 계수 | Ē = E/(1−ν²) | — |
| 터널(채널) 크랙 G_ss | G_ss = πσ_t²h_t/(4Ē_t) (균질 근사) | 크랙 진전 구동력 |
| 임계 채널링 응력/변형률 | σ_c = √(4Ē_tΓ_t/(πh_t)), ε_c ≈ σ_c/E_t | **크랙 발생 문턱** — h_t↓ ⇒ σ_c↑ (박층 유리) |
| 크랙 개구(COD) | δ_max = 2σ_t h_t/Ē_t (중앙크랙 프로파일) | 개구 크기 |
| Dundurs α,β (target/이웃) | α=(Ē_t−Ē_n)/(Ē_t+Ē_n), β 표준식 | α<0 = 이웃이 강성 → 차폐↑, α>0 = 유연 이웃 → 증폭 (부호·경향 지표로 보고, g(α) 수치보정은 미탑재 명시) |
| 계면 편향(He–Hutchinson) | α≈0에서 Γ_i/Γ_ℓ < 1/4 ⇒ 계면으로 편향(저지) | **보호층이 크랙을 계면에서 멈추는가** |
| shear-lag 전달길이 | ℓ = √(E_t h_t h_n / G_n) | ℓ↑ ⇒ 개구 구속 약화, 멀티플 크래킹 간격 척도 |
| **점탄성 차폐 이완** | 보호층 E(t)=E∞+(E₀−E∞)e^(−t/τ) (준탄성 근사) → ℓ(t→∞)/ℓ(0)=√(E₀/E∞), α(t) 이동 | **시간·고온에서 crack-opening 저지력이 얼마나 풀리는가** |

- 재료에 선택 `viscoelastic: {E0, Einf, tau_s}` 필드 추가 (materialtwin Prony와 단위 정합 — MPa·s).
- 입력 강도/인성(Γ_t, Γ_interface)은 선택 — 없으면 문턱값 대신 임계식과 필요 데이터 안내.
- 미탑재 명시(정직성): 채널링 g(α,β) 수치 보정표, 모드믹스 ψ 의존 계면인성, R-curve,
  피로 진전(Paris) — 문헌 보정계수의 수기 이식 리스크 때문. 경향 판단은 Dundurs 부호+상기
  폐형해로 충분하며, 정밀치가 필요해지면 표 데이터를 출처와 함께 별도 탑재.

### 17.2b 층별 응력 복원 + 파손 판정 (recover_ply_stresses, §17.4로도 참조)

- 재료에 선택 `strength: {Xt, Xc, Yt, Yc, S}` (압축 양수 관례, SI: Pa / SI_mm: MPa).
- 응력 복원: [ε₀;κ] = K⁻¹[N+N_th; M+M_th] (ΔT 선택 중첩) → ply별 bottom/mid/top에서
  σ_xyz = Q̄(ε₀+zκ−αΔT) → 재료축 σ₁/σ₂/τ₁₂ (표준 응력 변환).
- 판정: **Tsai-Wu 강도비 R**(aR²+bR=1의 양근 — 하중 R배에서 파손면, R>1 여유,
  F12=−½√(F11F22) 표준) 주지표 + **Max Stress 지배 모드**(섬유/횡/전단 인장·압축) 설명자.
- first_ply_failure = 전 ply·전 위치 최소 R. strength 없는 ply는 응력만(노트로 안내).
- 검증: 막 σ=N/h·굽힘 표면 σ=6M/h²(정역학 항등)·45° 변환 폐형해·막힘 평형 ΣσT=N·
  Tsai-Wu 단축 환원(R=Xt/σ 등)·[0/90]s FPF가 90°ply 횡인장이며 하중×R 재해석 시 R→1.

### 17.3 도구·검증

- 신규 Tool 3종: `compute_thermal_response(laminate, delta_T, panel?)`,
  `homogenize_layer(components)`, `assess_crack_shielding(laminate, target_ply, fracture?)`,
  `recover_ply_stresses(laminate, loads?, delta_T?)` → 총 15종.
- 오류: **E203 MISSING_THERMAL_PROPERTY** (CTE 없는 ply로 열해석 요청 시, ply 지목).
- 테스트: Timoshenko 대조, 대칭→κ_th=0, 단일재 α_eff=α·κ=0, 잔류응력 평형(ΣF=ΣM=0),
  warpage 실린더 기하, ROM 극한(f=1/0)·단조성, Griffith↔터널 G_ss 항등, He–H 문턱,
  shear-lag 극한(G_n→∞ ⇒ ℓ→0), 점탄성 단조성(E∞<E₀ ⇒ ℓ비>1), 단위 브리지, 도구 E2E.

---

## 17.5 V2-2차: 설계규칙·좌굴·진동·진행성 파손·흡습 (2026-07-31 확정 사양, 서버 0.5.0)

전부 데이터 불필요(강도는 진행성만)·폐형해·결정론. Tool 4종 신설 + 열해석 1종 확장 → 총 19종.

### 17.5.1 check_design_rules — 적층 설계 규칙 검사기

업계 표준 규칙을 코드화. 각 규칙은 {rule, severity, pass|not_applicable, found, why_it_matters, fix_hint} 반환.

| rule | severity | 판정 |
|---|---|---|
| symmetry | hard | 기하 회문(기존 fingerprint) — 위반 시 coupling_ratio 증거 병기 |
| balance | hard | 0/90 외 각도의 ±θ 짝 — 각도(tol 0.5°)·두께·재료까지 일치해야 짝. 미짝 ply 나열, A16/A26 병기 |
| ten_percent | guideline | 쿼드 적층일 때 각 방향 **두께 비율** ≥10% (매수 기준은 두께 불균일에서 오판 — F3). 비쿼드는 not_applicable |
| contiguity | guideline | 동일 각도 연속 ≤ N매 (기본 4, 파라미터) |
| adjacent_angle | guideline | 인접 ply 각도차 ≤45° (계면 층간응력 저감 — 0/90 직접 접촉 지적) |
| outer_protection | guideline | 최외층 ±45 권장 (충격·가공 손상 허용) |
| single_ply_angle_group | info | 방향별 매수 분포 요약 (판정 아님) |

### 17.5.2 compute_buckling / compute_natural_frequencies — Navier 폐형해

단순지지 직교이방 판(a=Lx, b=Ly), m,n = 1..10 결정론 스캔.

- 좌굴(2축 압축, R = Ny/Nx, 압축 양수): N_cr(m,n) = π²[D11(m/a)⁴+2(D12+2D66)(m/a)²(n/b)²+D22(n/b)⁴] / [(m/a)²+R(n/b)²], 최소값·모드(m,n)·(하중 주면) 여유율. Nxy 미지원(E100). **스캔은 경계 도달 시 배가 확장(상한 160)** — 고정 상한은 장판·직교이방에서 참 최소를 놓쳐 비보수적(적대 검증 NAV-2). 압축 지배 모드가 없으면 E100.
- 고유진동수: ω²(m,n) = π⁴[D11(m/a)⁴+2(D12+2D66)(m/a)²(n/b)²+D22(n/b)⁴]/ρ_areal, f=ω/2π [Hz]. 전 ply rho 필수. 스캔 = max(10, n_modes) (f는 m·n 단조 증가 — NAV-3).
- **비대칭 적층은 축소 굽힘강성 D\* = D − B A⁻¹ B 사용** (표준 근사) + W130 경고.
- D16/D26 유의(비율 > 0.05)면 W130 — Navier는 specially orthotropic 가정이라 비보수적일 수 있음을 명시.
- 검증 폐형해: 등방 정사각 SS 판 N_cr = 4π²D/b² (D=Eh³/12(1−ν²)), 장판 a/b=2에서 m=2 모드 전환(k=4 유지), 등방 진동 ω = π²[(m/a)²+(n/b)²]√(D/ρ_a).

### 17.5.3 run_progressive_failure — ply discount 진행성 파손

- 하중 패턴 P=(N,M) 고정, 강성 갱신 반복: ① 현 강성으로 단위응답→ply별 bottom/mid/top 3점 응력(중앙만 보면 굽힘에서 파손 누락 — 적대 검증 PROG-2) ② 미파손 ply의 Tsai-Wu R (기지 파손된 ply는 섬유 항만: R=Xt/σ₁ 또는 Xc/|σ₁|) ③ 최소 R에서 사건 기록 ④ 지배 모드별 강성 저하 — 기지/전단 모드: E2,G12,ν12 ×η, 섬유 모드: 전 성분 ×η (ply 사망). η 기본 0.1.
- 종료: **하중 지지 붕괴(같은 하중의 응답이 초기 10배 초과)** / 전 파손가능 ply 섬유 파손 / K̂ 비양정치 / 파손 가능 ply 없음. 사건 ≤ 2×n_plies (결정론).
- 스퓨리어스 방지: 응력이 참조 스케일의 1e-6 미만인 지점은 판정 제외 (σ1≈0에서 R~1e18 오염 차단 — PROG-1).
- 출력: events[{step, ply, mode, R}], **ultimate_R = 붕괴 전까지의 max R (하중 제어 용량)**, last_ply_R, 사건별 유효 Ex 저하 곡선, 종료 사유. strength 없는 ply는 탄성 유지(비파손, note).
- 한계 명시: 하중 제어 재시작(quasi-static restart) 표준 근사, 열잔류 미중첩(후속).

### 17.5.4 흡습 팽창 — compute_thermal_response 확장

- 재료 선택 필드: `beta`(등방)/`beta1,beta2`(직교) [1/%M], 입력 `delta_C` [%M 변화].
- 자유변형 ε_free = αΔT + βΔc — 열 기계 그대로 재사용(단일 자유변형 벡터). delta_T·delta_C 중 최소 하나.
- E203 재사용(detail로 α/β 구분). **등가 검증**: αΔT = βΔc 로 맞춘 두 해석이 동일 κ (바이메탈).

### 17.5.5 검증·경고

- W130 MODEL_APPLICABILITY 신설 — Navier 가정 이탈(비대칭 D\* 사용, D16/D26 유의) 명시용.
- 신규 few-shot: 등방 정사각 좌굴(4π²D/b² 기대값 내장) 케이스.
- 구현 후 멀티에이전트 적대 검증(수식 재유도 3렌즈 + 엣지 + 에이전트 UX) 수행.

---

## 17.6 V2-3차: 층간 응력·감쇠·횡전단 유연성 (2026-07-31 확정 사양, 서버 0.6.0)

CLT의 마지막 사각지대 셋을 채운다. Tool 1종 신설 + 진동 확장 + 적용성 경고 → 총 20종.

### 17.6.1 compute_interlaminar_stresses — 평형법 층간 전단

CLT는 σ_z·τ_xz를 직접 주지 않는다. 3D 평형식으로 사후 복원한다(표준 후처리).

- 원통형 굽힘 가정(∂Mx/∂x = Vx, 나머지 구배 무시). **막-굽힘 연성 포함**이 필수 —
  N_x=0·dM_x/dx=V의 2×2 연성계 det=A₁₁D₁₁−B₁₁², ε0'=−B₁₁V/det, κ'=A₁₁V/det 를 풀어

  **τxz(z) = −∫_{−h/2}^{z} Q̄11(ζ)(ε0' + κ'ζ) dζ**, 동일하게 τyz(z)는 22 성분으로.

  (적대 검증 IL-1: midplane·생 D₁₁ 식은 비대칭 적층에서 자유표면 τ=0을 깨고 계면 τ를
  최대 수백 배 과소평가 — 비보수. 대칭이면 ε0'=0이라 종전 식과 동일.)

- 검증 폐형해: 등방 단일층에서 τxz(z) = (6Vx/h³)(h²/4 − z²) → **τmax = 1.5·Vx/h** (포물선, 중앙 최대).
- 상하면 τ=0(자유표면)이 자동 만족 — 엔진 불변식으로 테스트.
- ply 경계마다 값 계산(연속, 기울기만 점프) → 최대값·위치·계면 목록 반환.
- `ilss`가 있으면 **계면과 ply 내부 극값 모두**에서 여유율 = ILSS/|τ| (IL-4/IL-02: 계면만 보면 최대 τ가 내부일 때 비보수). 미입력 위치는 ilss_unevaluated로 보고.
- **자유단 박리 경향(정성)**: 인접 ply 각도차·Q̄ 불일치가 클수록 자유단 층간응력 집중 —
  각 계면의 `mismatch = |Q̄11_k − Q̄11_{k+1}|/max(...)` 와 각도차를 순위로 보고(정량 아님, W130 동반).

### 17.6.2 모달 감쇠 (compute_natural_frequencies 확장)

- 재료 선택 필드 `loss_factor` η (재료 감쇠). 점탄성만 있고 η가 없으면 유도 불가 — 미보고.
- **모달 변형에너지법(MSE)**, 진동수와 동일 기저·동일 모드로 가중:
  η = navier(D_η, m, n)/navier(D, m, n), D_η = Σ η_k·Q̄_k·I_k, I_k는 **중립면 기준** 3차 모멘트.
  (MSE-01/02: midplane·Q̄11 고정 가중은 비대칭·비정사각에서 2.5~30배 어긋남.)
- 출력: `modal_loss_factor`, Q factor = 1/η. 검증: 균질 단일재 → η_modal = η (환원).
- 모드별 상이한 감쇠는 미탑재(굽힘 지배 1차 근사) — assumption 명시.

### 17.6.3 횡전단 유연성 (좌굴·진동 적용성)

- 재료 선택 필드 `G13`, `G23` (없으면 등방은 G, 직교이방은 G12로 근사 + W120류 표기).
- 횡전단 강성: ply 각도 변환(Q̄55 = G13c²+G23s², Q̄44 = G23c²+G13s²) 후
  **에너지등가(Whitney)** A55 = 1/∫[τ̂(z)]²/Q̄55(z)dz (τ̂ = 단위 전단력의 τ 분포, 3점 Gauss 적분).
  (5/6)ΣG·t 균질식은 샌드위치에서 코어 전단을 30배 과대평가 — 이 기능의 목적을 무너뜨림(TS-03/05).
- **전단 유연성 지표**는 **임계 모드 정합**: R_s(m,n) = π²·navier(m,n)/(k²·S_eff),
  S_eff = (A55α²+A44β²)/k², α=m/a·β=n/b, k²=α²+β². 원통형(n→0)에서 π²D11/(A55a²)로 환원.
  (IL-2/TS-01/FLEX-01: Lx·D11 고정식은 좁은 판·고차 모드에서 400배 과소평가하며 W130이 침묵.)
  R_s > 0.02면 W130 + 1차 보정 병기: f ≈ f_CLT/√(1+R_s), N_cr ≈ N_cr/(1+R_s).
- 샌드위치(코어 전단 지배) 판정의 정량 근거 — CLT 한계를 숫자로 보여준다.

### 17.6.4 검증

등방 1.5V/h 포물선·자유표면 0·평형(∫τ 관계), 균질 η 환원, R_s 극한(G→∞ ⇒ R_s→0, 보정=CLT),
ILSS 여유율 스케일링, 단위 브리지, 결정론, 엣지(V=0·ilss 부분 입력).

---

## 17.7 V2-4차: 피로 수명 + 문헌 벤치마크 완결 (2026-07-31, 서버 0.7.0)

### 17.7.1 estimate_fatigue_life — 정규화 파손지수 S-N

- 재료 선택 필드 `fatigue: {model_type: "log_linear"|"basquin", k|b}`.
- **성분별 부호 보존이 필수**: 초기 설계였던 FI=1/R(Tsai-Wu) 기반은 FI가 항상 양수라
  **부호가 소실**되어 완전반복(R=−1, 가장 가혹)이 진폭 0 → '무한수명'으로 뒤집혔다
  (적대 검증 FAT-01, 최악의 비보수). 따라서 재료축 σ1·σ2·τ12 각각에서
  σ_a=(σ_max−σ_min)/2, σ_m=(σ_max+σ_min)/2 를 부호와 함께 구하고,
  성분·부호에 맞는 강도로 정규화한 뒤 **표준 Goodman**(인장 평균만 감산) → S-N.
- log_linear: N = 10^((1−r_ar)/k) [CFRP 관례 k≈0.1] · basquin: N = r_ar^(−1/b) [금속].
  N_CAP은 거듭제곱 **전에** 지수 한계로 적용(작은 k에서 OverflowError 차단).
- ply×3점×3성분 중 최소 수명이 ply 대표, 전 ply 최소가 life_cycles. 지배 성분 병기.
- 사이클 입력은 두 인자의 **순서에 무관**(성분별로 max/min 정렬), 압축 전용 사이클도 표현 가능.
  strength/fatigue 없는 ply는 제외하고 **W120으로 경고**(임계 ply가 빠지면 과대평가).
- 한계 명시: 등진폭·비례하중, 층간/박리 피로·잔류강도 저하·하중 순서·환경 효과 미포함.
- 검증: Goodman 손계산, log-linear/basquin 역산, 평균응력 효과(같은 진폭에서 평균↑ ⇒ 수명↓),
  진폭 0 ⇒ 무한, 정적 FPF와 FI 정합.

### 17.7.2 문헌 벤치마크 (P4 완결)

검증 정답의 4번째 출처를 채웠다(`tests/test_literature.py`).

- T300/5208 Q 상수를 교과서 공표값(Q11=181.8, Q12=2.897, Q22=10.35, Q66=7.17 GPa)과 rtol 5e-3 대조.
- 준등방 [0/45/−45/90]s의 유효 E_x·ν_xy를 **Tsai–Pagano 불변량**(U1, U4)으로 독립 계산해 대조 —
  엔진의 Q̄ 변환·ABD 적분 경로를 전혀 쓰지 않는 교차 검증이며 문헌 인용값(69.7 GPa, 0.296)과 일치.
- 단방향 환원, 적층별 강성 순서([90]<[±45]<준등방<[0]), ±45의 4G12 근사도 함께 고정.

### 17.7.3 미탑재 유지 (정직성)

채널링 g(α,β) 수치 보정표는 계속 미탑재한다 — 문헌 표의 수기 이식은 오타 리스크가 크고,
경향 판단은 Dundurs 부호+폐형해로 충분하다(§17.2 원칙). 필요해지면 출처와 함께 별도 탑재.

---

## 부록 A. 기호표

| 기호 | 의미 | SI 단위 |
|---|---|---|
| tₖ, h | ply 두께, 총 두께 | m |
| zₖ | k번째 계면 좌표 (midplane 기준, z₀=−h/2) | m |
| θₖ | 적층각 (D2 규약) | deg 입력, 내부 rad |
| Q, Q̄ | (변환) 감축 강성 | Pa |
| A, B, D | 막/커플링/굽힘 강성 | N/m, N, N·m |
| Â, B̂, D̂, K̂ | 정규화 강성 (§4.6) | Pa |
| N, M | 단위 폭당 하중/모멘트 | N/m, N |
| ε₀, κ | 중립면 변형률, 곡률 | –, 1/m |
| z_ns, ζ | 중립면 위치, 무차원 위치 (z−z_bot)/h | m, – |

## 부록 B. 용어 대응

| 한국어 | 영어 (코드/응답 표기) |
|---|---|
| 중립면 | neutral surface (`neutral_surface`, beam 모드 한정 neutral axis) |
| 적층판 | laminate |
| 층(플라이) | ply / lamina (`laminae[]`) |
| 막-굽힘 커플링 | membrane-bending coupling (B matrix) |
| 준등방성 | quasi-isotropy |
| 대칭 적층 | symmetric layup |

## 부록 C. 원안(v1.0) 대비 변경 이력

1. `find_available_port` Tool 삭제 → HTTP 모드 기동 옵션으로 이동 (§2 판정 참조).
2. 조건수·양정치성 판정을 합동변환 정규화 K̂ 기반으로 재정의 (√12 계수 유도 포함).
3. 적층 순서(bottom-first)·각도 부호(CCW)·전단 규약(engineering) 동결 (D1~D3).
4. 단위계 `SI|ENG` → `SI|SI_mm` + 필수 입력화, imperial은 V1.
5. beam 모드 E_eq = 1/S̄₁₁ 확정, clt 모드 = B₁₁/A₁₁ 동치 명시, 완전 커플링 모드 V1 추가.
6. `analyze_laminate` 원샷 Tool과 `get_reference_cases` 신설. `get_server_health` → `get_server_info`.
7. 결정론 정책 명문화 (timestamp 분리, canonical JSON 해시).
8. 검증 정답 4원화 (폐형해 수식 내장 + 성질 + sympy 오라클 + 문헌), 수기 수치 금지.
9. `warpage_tendency_score` V2 이동 (CTE·ΔT 필요), 서버측 최적화 Tool 범위 제외 (에이전트 주도 원칙).
10. 일정을 날짜에서 Phase + DoD 게이트로 재구성, 구현 체크리스트 신설.
11. (v2.1) §16 신설 — 지식 축적 3층 구조(무상태 원칙 유지), 재료 해석 체인(강성 미상 시 MaterialTwinWeb 조회→미시역학 추정), MaterialTwinWeb MCP 파사드 제안, Twin 검증 루프. `source` provenance 필드(V1)와 W120 경고 코드 예약.
12. (v2.2) §16을 **materialtwin MCP 실측 현황 기반으로 재작성** — 파사드 신설 제안 철회(도구 20종 MCP 실존), 실제 도구명·단위(E_GPa)·오류 관례(한국어 dict)·valid 규칙 반영, orientation 미노출·attributes 쓰기 불가 갭을 소규모 증분 백로그로 정리, `.mcp.json` 스코프 이슈 명시, Q6 교체·Q8(오류 언어 정합) 신설.
13. (v2.3) §16.6 신설 — hwax portal(HEAXHub) 실측 결과 슬러그 기반 주소 체계(`/apps/{slug}/` Caddy 동적 라우트, proxy 모드, `GET /apps` 카탈로그)가 이미 존재함을 확인. 배포 시 IP:port 대신 슬러그 주소 채택, 원안 §10의 포트 스캔 정책은 로컬 HTTP 모드 한정으로 축소. 미실측 검증 5항목을 Phase 6 DoD로 이관.
14. (v2.4, 구현 세션) MVP 구현 완료를 반영한 개정 — (a) 패키지 레이아웃 `server/` → `app/` (HEAXHub fastapi 스택 기본 entrypoint `app.main:app` 정합, §9의 파일명은 app/ 하위로 읽을 것), (b) D10 언어 규약을 한국어로 개정(Q8 채택), (c) HTTP transport를 Phase 6에서 선행 구현(hwax 등록 요구) — MCP SDK의 DNS rebinding Host 검증은 loopback 바인드+프록시 경계 전제로 비활성화(§16.6 검증 항목 1건 해소), (d) E400·E500은 트리거 경로가 V1 기능(하중응답·타임아웃)에 있어 유발 테스트 유예, (e) StreamableHTTPSessionManager는 프로세스당 1회 기동 제약 확인(운영 영향 없음), (f) HEAXHub 스키마 v2 실검증 결과 — `health_check`/`restart_policy`는 `launch` 하위, `build.type` 필수, `source.ref` 불허 (materialtwin-web 오버레이는 이 세 가지를 위반한 채 스택 기본값으로 동작 중 — 해당 프로젝트에 전달 권장).
15. (v2.5, 완성 세션) V1 Tool 4종·§5.2 지표·sympy 오라클·강건성·math_spec/agent_guide/S5 로그 완료. hwax 등록을 심볼릭 링크 in-tree 통합으로 전환해 **카탈로그 등록(v0.2.0)·빌드·기동·Caddy 라우트까지 실증**(§16.6 검증 항목 갱신 — authz 게이트 확인, SSE 포털 통과는 토큰 확보 후). E400·E500 실트리거 확보로 v2.4(d) 유예 해소. 서버/엔진 0.2.0.

---

## 18. V3: 기하 비선형 (von Karman) — bistability·대처짐·좌굴후 (2026-08-01 사양, 서버 0.8.0)

### 18.0 착수 근거 (실측)

[0/90] CFRP 0.25mm, ΔT=−150K에서 선형 CLT가 20mm 판에 w/h=4.1, 200mm 판에 w=102mm(w/h=409)를
예측한다. von Karman 유효한계(w/h≈0.3~0.5)를 한참 넘고 형상도 안장형(κx=−κy)으로 나오지만,
Hyer(1981) 실험은 큰 비대칭 판이 두 원통형으로 스냅함을 보인다 — **현재 열 warpage는 얇은
비대칭 적층에서 크기·형상 모두 틀린다.** §18은 이 결함을 메우고 선형 도구에 유효범위 게이트를 단다.

### 18.1 성격 선언 (이번 확장만의 규약)

§17까지는 전부 폐형해였다. §18은 **Rayleigh–Ritz/Galerkin 1항 근사**다. 따라서:
- **분기·임계값·경향 판정은 신뢰**하되 **곡률·처짐 절대값은 FE 대비 오차**가 있음을 응답에 명시.
- 검증 기준을 바꾼다 — "FE와 몇 % 일치"가 아니라 ① **극한 환원**(작은 판/작은 하중 → 선형해 수렴),
  ② **에너지 감소**(찾은 해가 정지점이며 안정해가 더 낮은 에너지), ③ **불변식**(대칭성·부호·단조성).
- 근사 차수와 가정을 assumptions에 명시하고 W130을 동반한다.

### 18.2 bistable_shapes — Hyer 모델 (비대칭 적층 실제 형상)

**정식화.** w = −½(a x² + b y²) (a=κx, b=κy 상수 곡률). 면내 변형은 von Karman **적합조건**

  ε_x,yy + ε_y,xx − γ_xy,xy = w,xy² − w,xx·w,yy = −a·b

를 만족해야 한다. 이를 만족하는 최소 다항족을 Ritz 부분공간으로 쓴다:

  ε_x⁰ = c₁ − d₁y²,  ε_y⁰ = c₂ + (d₁ − ab/2)x²,  γ_xy⁰ = 0   (자유도 c₁, c₂, d₁)

**이 적합조건이 §18의 핵심이다.** a·b = 0(원통)이면 우변이 0이라 균일 변형이 적합하므로
**막 에너지 벌점이 전혀 없고**(원통은 전개 가능면), a·b ≠ 0(안장·구면)이면 변형이 2차로
변해야 해 L⁴ 벌점이 붙는다. 판이 커질수록 안장이 불리해져 원통 두 개로 분기하는 것이 곧
쌍안정성이다.

> ⚠ 초기 사양은 Hyer의 다항 가정을 ε⁰ = (c₁ − ½a²x², c₂ − ½b²y², 0) 으로 적었는데, 이는
> 적합 잔차가 0 이어서 **필요값 −ab와 어긋난다**(sympy로 확인). 구현해 보니 원통에 없는
> a⁴ 벌점을 물리고 안장에는 아무 벌점도 안 물려 **분기가 통째로 사라졌다** — 판을 키울수록
> 곡률이 0으로 가는 물리적으로 틀린 답을 냈다. 위 적합족으로 교체해 해결했다.

총 포텐셜(판 [−Lx/2,Lx/2]×[−Ly/2,Ly/2] 적분):

  U = ∬[½ε⁰ᵀAε⁰ + ε⁰ᵀBκ + ½κᵀDκ − N_fᵀε⁰ − M_fᵀκ] dxdy

기저 f = [1, x², y²] 의 그램 행렬(∫f_i f_j)로 조립한다. 필요 적분: S0=LxLy,
Sx2=Lx³Ly/12, Sy2=LxLy³/12, Sx4=Lx⁵Ly/80, Sy4=LxLy⁵/80, Sx2y2=Lx³Ly³/144.

**해법(결정론).** U는 (c₁,c₂,d₁)에 대해 2차이므로 3×3 선형계로 **정확히 소거**한다. 남은
∂U/∂a=∂U/∂b=0 은 **고정 격자(GRID_N=15) 전수 스캔 + 고정 반복수(40) 뉴턴**으로 푼다 —
난수·적응 종료 없음(바이트 동일 보장). c가 최적이므로 (a,b) 도함수는 **포락선 정리**로
정확히 얻는다(수치 미분 대조로 상대오차 1e-10 확인). 각 해의 Hessian 최소 고윳값 부호로
**안정/불안정**을 판정한다.

**탐색 폭.** 선형 CLT 곡률로 격자를 잡으면 안 된다 — 비선형이 억제한 실제 곡률이 훨씬
작을 수 있어 관심 영역이 격자 한 칸보다 작아진다(실측: 잘못된 정식화에서 선형 10.2 vs
실제 0.2 [1/m]). b=0(순수 원통)이면 ∂U/∂a 가 a에 대해 **정확히 선형**이므로 두 점으로 그
근을 정확히 잡아 선형 곡률과 함께 폭을 정한다.

**임계 판 크기.** 매 배율마다 전수 스캔을 다시 도는 대신(≈1초/회) **안장 가지를 연속 추적**
한다 — 배율을 로그 격자(81점)로 키우며 직전 해를 시작점으로 뉴턴 1회만 돌리고, Hessian
최소 고윳값의 부호가 바뀌는 구간을 고정 반복(30회) 이분법으로 좁힌다.

**출력.** `equilibria[{kappa_x, kappa_y, shape: cylindrical|saddle|spherical|flat, stable,
energy_per_area, warpage_range}]`, `stable_count`, `bistable`, `critical_panel{Lx,Ly,scale_vs_input}`,
`energy_barrier`(불안정해−안정해 단위면적 에너지 = 스냅스루 장벽), `linear_reference`(선형 CLT 대조).

**계산하지 않는 것.** **스냅 하중**은 주지 않는다 — 하중을 인가한 상태의 평형 가지를 추적해
한계점을 찾아야 하는데 이 도구는 무하중 형상만 푼다. 에너지 장벽까지만 주고 그렇게 명시한다.

**한계.** γxy⁰=0·κxy=0 이라 **비틀림 형상을 표현하지 못한다**. [±θ] 반대칭의 실제 경화 형상은
비틀림이므로 A/B/D의 16·26 성분이 유의하면 W130으로 알린다.

**독립 오라클 — 정사각 판 폐형해 (§8 다중경로).** 면내 자유도를 c₁,c₂만 남기고
d₁ = κxκy/4 로 **고정**하면 에너지가 닫힌 2변수 다항식으로 축소된다:

  Π/S = ½κᵀD*κ − M*·κ + Q·κx²κy²,  Q = (A11·Ly⁴ + A22·Lx⁴)/5760   (A12는 소거 후 사라짐)

대칭 크로스플라이 정사각에서는 분기가 pitchfork로 인수분해되어 랜드마크가 전부 닫힌 형태다:

  κ_lin = M*x/(D*11−D*12)  (L→0, 안장 = 선형 CLT 해)
  κ_c   = M*x/(2·D*11)     (분기점)
  κ_∞   = M*x/D*11         (L→∞, 원통)     →  **κ_c = κ_∞/2 는 정확한 항등식**
  L_crit = [5760·D*11²(D*11+D*12) / (A11·M*x²)]^(1/4)

격자 스캔+뉴턴과 완전히 다른 경로인데 **임계 크기가 rel 5e-12로 일치**한다(ΔT·두께 4조합).
κ_∞도 소수 6자리 일치. 구현 전체의 독립 검증으로 테스트에 넣었다.

**단, 정사각 전용이다.** d₁ = κxκy/4 는 정사각에서만 3자유도 최소화의 최적값과 같다.
직사각(200×50mm)에서는 최적 d₁이 그 1.99배이고(면내 에너지를 더 낮춘다), 폐형해 임계 크기는
53~65% 빗나간다. 실제 거동은 **짧은 변이 지배**한다(200×50과 150×50의 임계 Ly가 동일) —
폐형해가 못 잡는 부분이다. 서버는 일반 수치해를 쓰고 폐형해는 오라클로만 둔다. 이 경계는
`test_closed_form_oracle_is_square_only`가 못박는다(미래 세션의 오채택 방지).

**검증(구현됨, tests/test_nonlinear.py).** ① 적합조건 만족 ② gradient가 에너지 수치미분과 일치
③ 작은 판(2mm) 극한에서 선형 CLT κ에 rtol 2e-3 수렴 ④ 큰 판에서 안정 원통 2 + 불안정 안장 1
⑤ 두 원통해가 (a,b)→(−b,−a) 거울쌍이고 에너지 동일 ⑥ 안정해 에너지 < 불안정해 ⑦ 대칭 적층은
평평한 유일해, critical_scale=None ⑧ 임계 크기 ∝ 두께(L/h 불변, rtol 1e-6) ⑨ 임계 크기가
전수 스캔의 해 개수 변화(1↔3)를 정확히 괄호 ⑩ SI/SI_mm 일치 ⑪ 결정론.

### 18.2b 적대 검증 반영 (배포 전 관문, 확정 13건)

배포 직전 4개 렌즈(수학·통합·결정론·비보수) 탐색 + 반증 기본값 검증을 돌려 후보 23건 중
**13건 확정 / 7건 반증**했다. 확정된 것 중 모델을 바꾼 것과 게이트를 추가한 것:

**모델 변경 — γxy⁰ 자유도 추가 (가장 중요).** 초기 구현은 γxy⁰ = 0 으로 묶었는데, 이는 안장
가지의 막 벌점을 과대평가해 **없는 쌍안정을 만들어낸다**. 실측: [0/0/90] 이 제약 모델에서는
안정해 2개, 자유도를 푼 모델에서는 1개. γxy⁰ = k·x·y 를 넣으면 적합조건이
ε_y⁰ = c₂ + (d₁ + (k−ab)/2)x² 로 바뀌고, 중심 원점 사각영역에서 xy 와 {1,x²,y²} 의 교차적분이
모두 0이라 **A66·k²·∫(xy)² 벌점으로만** 들어간다(A16/A26·B16/B26·N6 항은 소멸). 4×4 선형계로
여전히 해석적 소거가 된다. 임계 판 크기는 [0/90] 기준 18.87 → 23.34 mm (+24%).

**κxy 게이트 (비보수).** A/B/D 의 16·26 성분비는 **대리지표**라 [0/90/45/90](κxy가 κx의 59%)을
놓쳤다 — 경고 없이 "saddle, 단안정"을 단정했다. 선형 CLT의 실제 κxy 로 판정하도록 바꿨다
(`linear_curvature_vector`). 0.05 초과 W130, 0.3 초과면 "형상 판정을 신뢰하지 말 것".
linear_reference 에 kappa_xy 도 싣는다.

**energy_barrier (비보수).** `min(unstable) − min(stable)` 은 **가장 깊은 우물** 기준이라 얕은
우물의 실제 스냅 장벽을 최대 19배 과대평가했다. 안정형상별 장벽을 모두 싣고 `min_barrier` 를
지배값으로 보고한다.

**postbuckling 강성비 (비보수).** S = a11/(a11+p⁴/8β) 는 2축 하중비 R 을 무시해 R=1 에서
0.5 대 0.259(1.93배 과대), R=2 에서 4.25배였다. 유도를 R 까지 전개해
**S = (a11+R·a12)/[(a11+R·a12) + p²(p²+R·q²)/(8β)]** 로 고쳤다. R=0 등방 정사각 0.5 는 유지.

**막 컴플라이언스 (비보수).** Airy 적합조건의 a_ij 는 **3×3 A 역행렬**의 좌상 2×2 다.
2×2 블록만 뒤집으면 A16/A26 이 있는 불균형 적층에서 β를 과대평가한다 — [30]₄ 에서 β 1.91배,
처짐 0.81배. `inv(A)[:2,:2]` 로 고치고 immovable 항도 그 역으로 바꿨다.

**그 외.** 세장 판(종횡비>2) 처짐 과소평가 W130, 안정해 0개·분기점 한계 안정성(marginal) 경고,
`bistable=true` 인데 임계 크기 추적 실패 시 모순 해명 경고, `classify_shape` 의 a·b 언더플로
부호 뒤집힘, 유한 입력의 수치 초과가 E501 로 새던 경로 → E100/E400.

**폐형해 오라클의 위치 재정의.** §18.2의 정사각 폐형해는 **γxy⁰=0 제약 모델**의 해다.
A66 → ∞ 로 k=0 을 강제하면 rel 1e-8 로 그대로 일치한다(테스트로 고정). κ_lin(L→0)과
κ_∞(L→∞)는 두 모델에서 동일하다 — 평면·원통 극한에는 면내 전단이 개입하지 않기 때문이다.
출하 모델의 L_crit 은 제약을 풀었으므로 **항상 더 크다**(엄격 부등식으로 테스트).

### 18.3 large_deflection — 대처짐 하중–처짐 (1항 Galerkin)

**정식화.** SS 판, w = W·sin(px)sin(qy) (p=π/Lx, q=π/Ly), 균일압력 q_z. Airy 함수 F의
적합조건 a22F,xxxx + (2a12+a66)F,xxyy + a11F,yyyy = w,xy² − w,xx w,yy 의 특수해를 평형식에
Galerkin 투영하면 (a = A의 2×2 면내 컴플라이언스, sympy로 대수 검증):

  α·W + β·W³ = 16q_z/π²
  α = D11p⁴ + 2(D12+2D66)p²q² + D22q⁴
  β_movable   = p⁴/(16a11) + q⁴/(16a22)
  β_immovable = β_movable + (A11p⁴ + 2A12p²q² + A22q⁴)/8

**면내 경계조건이 지배적 가정이다.** movable(가장자리 면내 이동 자유, 평균 막력 0)과
immovable(면내 구속, 평균 면내변형 0)에서 β가 등방 정사각 기준 (3−ν)/(1−ν) ≈ 3.86배
차이난다. 어느 쪽인지에 따라 답이 크게 갈리므로 **명시 입력**(`edge_condition`)으로 두고
기본값은 보수적인 movable로 한다.

**해법.** α,β>0 이므로 실근 1개 — **Cardano 폐형해**, 반복 없음.
**출력.** w_center(비선형), w_center_linear, w_over_thickness, stiffening_ratio(=w_linear/w_center),
membrane_dominant(w/h>1), edge_condition, applicability.
**검증(구현됨).** ① 선형 극한이 1항 Navier 정확값 4/π⁶·qL⁴/D 와 rtol 1e-12 일치(Levy 정해
0.004062 대비 +2.4% — 알려진 1항 오차, assumptions에 명시) ② Cardano 근이 방정식을 만족
③ q→0에서 stiffening_ratio가 1로 단조 수렴 ④ immovable/movable β비 = (3−ν)/(1−ν) 정확
⑤ 압력 부호 반전 시 처짐도 정확히 반전(홀함수) ⑥ w/h<0.3·>3 경고.

### 18.4 postbuckling — 좌굴 후 거동

**정식화.** §18.3과 같은 1항 Galerkin에서 압력 대신 압축 막력을 넣으면
αW − N(p² + R·q²)W + βW³ = 0. 좌굴은 N_cr = α/(p²+Rq²) 이고 — 이는 기존
`compute_buckling`의 Navier 식과 **동일**하므로 임계 모드 (m,n)과 N_cr을 그 솔버에서
그대로 받아 쓴다 — 좌굴 후는

  W = √((α/β)(N/N_cr − 1)),  b_eff/b = √(N_cr/N) (von Karman 유효폭)

**강성비는 하드코딩하지 않는다.** 끝단 수축 e = a11·N + W²p²/8 을 미분해

  S = (dN/de)_post/(dN/de)_pre = a11/(a11 + p⁴/(8β))

를 얻는다. 등방 정사각·movable에서 정확히 **0.5**(고전값)로 환원되고, 면내 비대칭
(a11≠a22) 적층에서는 0.5가 아니다.

**출력.** N_cr, mode{m,n}, buckled, load_over_critical, amplitude·amplitude_over_thickness,
stiffness_ratio, effective_width_ratio.
**검증(구현됨).** ① 등방 정사각 S=0.5 정확 ② W ∝ √(N/N_cr−1) ③ b_eff/b=√(N_cr/N)
④ N<N_cr이면 buckled=False ⑤ N_cr·모드가 compute_buckling과 rtol 1e-12 일치
⑥ 불균형 적층은 S≠0.5 ⑦ 입력 오류 E100.

### 18.5 게이트 — 선형 도구의 유효범위 경고

`compute_thermal_response`가 panel을 받으면 **w/h를 계산해 응답에 싣고(warpage.w_over_thickness),
0.3 초과 시 W130** + `compute_bistable_shapes`로 안내한다. 이것이 §18의 실질 가치 절반이다 —
기존 도구가 조용히 틀린 답을 주는 것을 막는다.

`solve_load_response`에는 게이트를 걸지 않는다. panel 입력이 없어 곡률만으로는 w/h를 만들
길이 척도가 없기 때문이다. 대신 열 도구의 게이트와 대처짐 도구의 w/h<0.3 경고가 같은 역할을
한다(양쪽에서 선형/비선형 경계를 알려준다).

### 18.6 신규 Tool 3종 → 총 24종

- `compute_bistable_shapes(laminate, panel, delta_T?, delta_C?)` — panel 필수(분기가 크기 의존).
- `compute_large_deflection(laminate, panel, pressure, edge_condition="movable"|"immovable")`.
- `compute_postbuckling(laminate, panel, applied_Nx, load_ratio?)`.

### 18.7 항목 4 — 재료 면내 전단 비선형 (Hahn–Tsai)

§18.2~18.4는 **기하** 비선형(형상이 커서 생기는 것)이다. 이것은 **재료** 비선형이며, 전단 지배
적층에서는 이쪽이 훨씬 크게 작용한다.

**정식화.** UD 복합재의 면내 전단은 기지 지배라 뚜렷이 비선형이다 (Hahn–Tsai 1973, 1파라미터):

  γ12 = τ12/G12 + S6666·τ12³   →   G_sec(τ12) = 1 / (1/G12 + S6666·τ12²)

`material.shear_nonlinear = {model_type: "hahn_tsai", S6666 ≥ 0}`. 단위는 **1/응력³**
(SI: 1/Pa³, SI_mm: 1/MPa³ — 변환 계수 1e-18). CFRP는 1/MPa³ 기준 1e-8 자릿수.

**해법(결정론).** ply별 할선 G12를 갱신하며 ABD를 다시 조립하는 **고정 40회** 반복.
저완화 0.5 고정(할선 반복은 진동할 수 있다). 수렴 판정으로 조기 종료하지 않는다.

**수렴의 척도는 구성식 잔차다.** |γ12 − (τ12/G12 + S6666·τ12³)| / |γ12| 의 ply 최대값을
반환한다. τ의 반복간 변화량이 아니라 **구성식을 실제로 만족하는가**를 본다. 실측 잔차는
Nx=1e4~4e5 N/m 전 구간에서 1e-11 이하.

**ply 내 평가점은 |τ12| 최대(하단·중앙·상단 3점)다.** ply당 할선 G 하나를 쓰므로 구성식은
그 점에서만 정확하다. 중앙면만 보면 굽힘 지배 하중에서 연화를 과소평가하는데 그쪽이
비보수라 최대점을 택했다(할선 G가 더 작아 더 무르게 = 보수적).

**검증(구현됨, tests/test_shear_nonlinear.py, 19종).**
① S6666=0 → 선형 CLT와 완전 일치 ② 수렴해가 구성식을 만족(잔차 < 1e-9, 하중 5수준)
③ **[±45]s 단축인장의 τ12 = Nx/(2h) 폐형해와 rel 1e-12 일치**
④ **[±45]에서 Q̄66은 Q66와 정확히 상쇄되므로 적층 Gxy가 불변(비 = 1.0)이고 Ex만 떨어진다**
 — 할선 갱신이 올바른 성분에 들어갔는지 보는 강한 불변식 ⑤ 하중에 대한 단조 연화
⑥ 소하중 극한에서 선형 수렴 ⑦ [0/90]s는 전단이 없어 영향 없음(물리 감별)
⑧ 굽힘 지배에서 외층이 더 연화 ⑨ SI/SI_mm 일치 ⑩ 결정론 ⑪ 입력 오류 E100.

**한계와 게이트.** 3차식에는 **강도 한계가 없어** 파손 이후에도 계속 답을 낸다(실측:
Nx=4e5 N/m 에서 γ12 = 2.6 = 260%). 따라서 γ12 > 0.05 이면 W130으로 "이미 전단 파손했을
가능성이 크다, recover_ply_stresses로 파손 판정을 병행하라"고 알린다. 강도 데이터가 없으면
W120도 함께 붙인다. E1·E2·ν12는 선형으로 둔다 — 섬유 지배 방향 비선형은 범위 밖.

**역게이트.** ply에 shear_nonlinear가 있는데 `solve_load_response`(선형)를 쓰면 W130으로
알린다. 전단 지배 적층에서 강성을 크게 과대평가하기 때문이다(실측: [±45]s, Nx=50 N/mm →
Ex가 선형의 61%).

### 18.8 Tool 총계 → 25종

`solve_nonlinear_shear_response(laminate, loads)` 추가.

## 19. V4: 파손 모드 확장 — 자유 가장자리 박리 (2026-08-28 사양, 서버 0.10.0)

### 19.0 착수 근거 (실측)

`[±45]s` 에 Nx=30 N/mm 를 걸면 `recover_ply_stresses` 가 Tsai-Wu **R = 2.075, 경고 0건**으로
"2.1배 여유"라고 답한다. 그런데 각 ply 는 τxy = ±26 MPa 를 지고 있고 자유 가장자리에서는
이게 0이 되어야 한다 — 그 불균형이 층간으로 넘어가는데 **물어볼 도구가 없었다**.
`compute_interlaminar_stresses` 는 횡전단력 {Vx,Vy} 가 필수라 순수 면내 인장에서 τxz ≈ 3e-9 을
돌려준다. 즉 **볼 수 없는 파손 모드를 침묵으로 넘기고 있었다** — §18에서 반복 확인한 그 패턴이다.

실측 확인: `[±30/90]s` 에 Nx=150 N/mm, 취성 에폭시의 현실적 G_Ic = 0.10 N/mm 일 때
면내 Tsai-Wu 는 R = 1.332("33% 여유")인데 **가장자리 개시 여유는 0.91 — 이미 넘었다.**

### 19.1 assess_free_edge_delamination

**정식화 1 — O'Brien(1985) 가장자리 박리 ERR (엄밀 폐형해).**

  G = (ε_x²·h/2)·(E_LAM − E*),   E* = Σ E_i·t_i / h

E_LAM 은 온전한 적층의 축방향 막 유효탄성계수, E* 는 그 계면에서 갈라진 부분적층들의 두께
가중 평균이다. 부분적층이 자체로 비대칭이면 자유단에서 굽으므로 **그 연화까지 포함한 막 Ex**
를 쓴다(자체 ABD 의 α 블록). **박리 길이에 무관**한 정상상태 값이라 임계 변형률이 닫힌
형태로 나온다: **ε_c = √(2·G_c/(h·ΔE))**.

**정식화 2 — 계면별 구동력 지표.** G 는 "그 계면이 뜯기면 방출될 에너지"만 말하고 **어느
계면이 먼저 뜯기는지**는 말하지 않는다. 자유 가장자리에서 각 ply 의 σ_y·τ_xy 가 0이 되어야
하므로, 계면 위쪽 부분적층이 지고 있는 불균형을 적분한다:

  peel_moment = Σ σ_y,i·t_i·(z̄_i − z_k) → σ_z (개구)
  transverse_force = Σ σ_y,i·t_i        → τ_yz
  shear_force = Σ τ_xy,i·t_i            → τ_xz

경계층 폭을 h 로 잡아 응력 규모(M/h², F/h)로 환산해 지배 성분을 고른다. **크기 규모 지표이지
응력장이 아니다** — 실제 자유 가장자리는 계면에서 특이점을 갖는 3D 탄성 문제다.

이 분해가 물리를 정확히 가른다(실측). `[±45]s` 는 **σ_y 가 모든 ply 에서 0** 이라 전단 지배
(`in_plane_shear`), `[0/90]s` 중앙면은 σ_y 합력이 0이고 모멘트만 남아 **peel** 지배,
0/90 계면은 합력이 남아 **transverse_shear** 지배다. `[±45]s` 중앙면(−45/−45)은 재료 불연속이
없어 **G > 0 인데 구동력은 none** 으로 나온다 — 이 구분이 이 도구의 요점이다.

**ΔE < 0 은 0으로 자르지 않는다.** 비대칭 적층에서는 B 커플링으로 온전한 적층의 막강성이
이미 연화돼 있어 갈라진 부분적층이 오히려 더 뻣뻣하다(실측 `[0/45/−45/90]` 계면1 에서
ΔE = −31.6 GPa). 이건 **모델이 적용되지 않는다**는 뜻이지 "구동력이 없다"가 아니다 —
0으로 자르면 응답이 '안전'으로 읽혀 위험하다. `model_valid: false` + `G: null` + W130 으로 낸다.
단일방향처럼 ΔE 가 정확히 0 인 경우만 G = 0 (구동력 없음이 맞다).

**한계.** 총 G 만 주고 **G_I/G_II 혼합모드 분리를 하지 않는다**(W130). 층간 인성은 모드
의존이 크므로(보통 G_Ic ≪ G_IIc) 보수적으로 G_Ic 를 쓰라고 안내한다. 대칭 적층·균일 축인장
전제이며 M 이 걸리거나 비대칭이면 W130.

**검증(구현됨, tests/test_free_edge.py 18종).**
① 단일방향은 E* = E_LAM → G = 0 (물리 감별) ② 대칭 적층은 항상 E* ≤ E_LAM (G ≥ 0 의 근거)
③ 비대칭은 ΔE < 0 → model_valid=false·G=null·W130 (0으로 잘라 '안전'으로 읽히지 않는지)
④ G ∝ ε² (rel 1e-12) ⑤ ε_c ∝ √G_c (rel 1e-12) ⑥ `[±45]` 전단 지배·peel_moment ≈ 0,
`[0/90]` 중앙면 peel 지배·shear_force ≈ 0 ⑦ 동일 ply 계면은 구동력 none 인데 G > 0
⑧ 대칭 적층의 거울 계면 G 일치 ⑨ ε_c 는 하중 무관, 여유율만 반비례 ⑩ SI/SI_mm 일치
⑪ 결정론 ⑫ **면내는 통과하는데 가장자리가 이미 넘은 케이스**(G_c=0.10 에서 여유 0.91 < 1)
⑬ 기준 케이스 R14 — [0/90]s 4×4 대칭 분해 폐형해와 rel 1e-9 일치.

### 19.2 Tool 총계 → 26종

`assess_free_edge_delamination(laminate, loads, fracture?)` 추가.

### 19.3 derive_lamina_from_constituents — 미시역학 (체인의 시작점)

**착수 근거(실측).** materialtwin 이 수지 실측을 줘도 받아서 ply 물성으로 바꿀 다리가 없었다.
더 나쁜 것은 이름이 비슷한 `homogenize_layer` 를 오용하기 쉽다는 점이다 — T300 60% + 에폭시를
넣으면 **status ok · 경고 0건**으로 `{isotropic, E: 139400, α: 1.08e-7}` 을 돌려준다.
E1 은 맞지만 **E2 를 9 GPa 대신 139 GPa(15배), α2 를 28e-6 대신 1.08e-7(260배 과소)** 로 준다.

**정식화.** E1·ν12·ρ = ROM(섬유 지배, 신뢰도 높음). E2·G12 = Halpin–Tsai(ξ 조정 가능) 또는
Chamis. α = Schapery. **Halpin–Tsai 의 ξ 극한이 곧 경계다** — ξ→0 이면 Reuss(하한), ξ→∞ 이면
Voigt(상한)로 정확히 수렴한다(테스트로 rel 1e-9 고정).

**단일 추정값을 내지 않는 것이 설계의 핵심이다.** E2·G12 는 기지 지배라 불확실성이 크다 —
AS4/3501-6 Vf=0.6 에서 E1 은 140 vs 문헌 142 GPa(1.4%)로 좋지만 **G12 는 4.21 vs 7.2 GPa(42% 낮음)**
이다. 그래서 Reuss–Voigt 경계를 항상 함께 싣고 W120 으로 실측 보정을 지시한다. 단일값만 냈다면
이 도구 자체가 새로운 조용한 오답원이 됐을 것이다.

**역게이트.** `homogenize_layer` 에 `data["scope"]` 를 **항상** 실어 용도(동일 평면 혼합층 전용)를
명시하고, 강성비가 50 을 넘으면 W130 으로 이 도구를 지목한다. 문턱을 낮추면 정당한 주용도인
동박층(비 ≈33)이 매번 경고를 받아 경고 피로가 생긴다 — 입력만으로는 "동일 평면인가"를 판별할
수 없으므로 항상 보이는 note + 확실한 경우만 경고로 나눴다.

### 19.4 compute_moisture_uptake — Fickian 확산 동역학

**착수 근거.** `compute_thermal_response` 는 흡습 **변형**(delta_C)만 다루고 **시간**이 없었다.
PCB 도메인의 1급 질문("85/85 며칠이면 포화하나", "리플로우 전 베이크 몇 시간")에 답할 수 없었다.

**정식화.** 양면 노출 1D Fick 해석해(Shen–Springer):
M/M∞ = 1 − (8/π²)Σ exp(−(2n+1)²π²τ)/(2n+1)², τ = D·t/h².
**τ 하나가 전부를 지배한다 — 두께가 2배면 시간이 4배다.** 두께방향 분포도 같은 급수로 준다.
`mode="desorption"` 이면 베이크(남은 수분)를 답한다 — 수학은 동일하다.

**결정론.** 급수 항수 고정(500), 역산은 고정 반복 이분법(200)만 쓴다.
**독립 검증**으로 초기 √t 점근 M/M∞ ≈ 4√(τ/π) 와 대조해 τ ≤ 0.01 에서 rel 1e-9 일치를 확인했다.
τ_50 = 0.0492 로 문헌 표준값과 일치.

**체인.** 결과의 `delta_C_for_thermal_tool` 을 `compute_thermal_response(delta_C=...)` 에 넣으면
흡습 변형·곡률·판 휨까지 이어진다(테스트로 고정).

### 19.5 boundary — 경계조건 확장 (SS → 고정단)

**착수 근거.** `compute_buckling`·`compute_natural_frequencies` 가 4변 단순지지 고정이었다.
실제 패널은 고정단에 가까운 경우가 많고 N_cr 이 2.5배 이상 달라진다.

**정식화.** 고정단에는 폐형해가 없어 고정-고정 보 고유함수를 시험함수로 쓰는 1항 Rayleigh–Ritz 다.
모드별 두 상수 p = ∫(φ')²/∫φ², q = ∫(φ'')²/∫φ² 만 있으면 **두 경계가 같은 식을 공유한다**:

  N_cr = [D11(qφ/pφ)/a² + 2(D12+2D66)pψ/b² + D22a²qψ/(pφb⁴)] / (1 + R(a²/b²)pψ/pφ)
  ω²   = [D11qφ/a⁴ + 2(D12+2D66)pφpψ/(a²b²) + D22qψ/b⁴] / ρ_areal

SS 는 p=(mπ)²·q=(mπ)⁴ 이고 이를 넣으면 **기존 Navier 식으로 정확히 환원된다**(rel 1e-12 테스트).
CC 는 λ_n 을 고정 이분법으로, p 를 고정 노드 Simpson 으로 구한다 — q = λ_n⁴ 항등식이 그 적분의
독립 검증이 된다(rel 1e-8).

**⚠ 1항 Ritz 는 상계다.** 등방 정사각 고정단에서 k = 10.74 vs 정해 10.07 (**+6.6% 비보수**).
N_cr 을 과대평가하므로 W130 으로 명시하고 SS 값을 하한으로 함께 보라고 안내한다.
진동수는 정확도가 좋다 — 고정/SS 비 1.8293 이 수렴값 1.8230 보다 +0.34% 높다(처음에 "문헌
1.83" 이라 적은 것은 수렴값이 아니었다. §19.13 의 바로잡음).

**부수 수정 — panel 미지 키 침묵 차단.** 적대 검증에서
`panel={"Lx","Ly","edge_condition":"clamped"}` 와 `{"Lx","Ly","typo_Lx":999}` 가 **둘 다 status=ok**
로 통과했다. `_panel_to_si` 가 두 키만 읽고 나머지를 버렸기 때문이다 — 에이전트는 고정단을
요청했다고 믿고 단순지지 값을 보고하게 된다. 화이트리스트로 바꿔 E100 으로 실패시킨다.

### 19.6 governing_mode — 압축 하중의 안정성 침묵 봉쇄

**착수 근거(실측). 이번 확장에서 가장 값진 항목이다.**
`[0/90]s` CFRP h=0.5mm 에 `recover_ply_stresses(N=[−60,0,0])` → **Tsai-Wu R = 7.070,
fails=false, 경고 0건**. 같은 적층·같은 하중의 150×150 판은 `compute_buckling` 으로
**margin = 0.0173** — 이미 58배 초과다. **모순 배율 410, 두 응답 어느 쪽도 상대를 언급하지 않았다.**
준등방 1mm 판(200×200, Nx=−100)에서도 61배가 재현된다. agent_guide 가 강도 판정의 표준
진입점으로 `recover_ply_stresses` 를 지목하고 있어 압축 질문은 구조적으로 이 경로로 들어온다.

**정식화(물리가 아니라 규칙).** ① 면내 압축인데 `panel` 이 없으면 W130 + `compute_buckling` 지목.
② `panel` 이 오면 **같은 배수 척도로 정렬**한다 — strength = Tsai-Wu R, buckling = N_cr/|Nx|.
`governing_mode = argmin`. 좌굴이 지배하면 배율 차이를 넣어 강하게 경고한다.
③ 인장이면 침묵한다 — 기존 응답이 바이트 동일하게 유지된다(경고 피로 방지, 테스트로 고정).

**부수 수정.** `compute_interlaminar_stresses` 의 자유단 W130 이 같은 커밋에 있는
`assess_free_edge_delamination` 을 두고 "3D 해석 필요"라고 답하고 있었다 — 자기 서버의 새 능력을
에이전트가 영영 쓰지 않게 만드는 stale 안내라 도구를 지목하도록 고쳤다.

### 19.7 restrained_buckling — 열 구속 좌굴

**착수 근거(실측).** `compute_thermal_response` 는 자유 경계만 풀어서 대칭 적층이면 κ≈0 을 준다.
`[±45/0/90]s` h=1.0mm, ΔT=+100, 200×200 → **warpage.range = 7.1e-16 mm, 경고 0건**.
에이전트 결론은 "열변형 무시 가능"이다. 그런데 면내를 완전 구속하면 반력 N_x = 15.08 N/mm 인데
같은 판의 N_cr = 3.75 N/mm — **ΔT_cr = 24.9 K 로 이미 4배 초과**다. `[0/90]s` 0.5mm 는
ΔT_cr = 7.7 K 로 리플로우 냉각 235 K 의 3.3% 다.

**반증에 필요한 N^T 는 이미 내부에서 계산되고 있었는데 응답에 없었다.**

**정식화.** `N^T = Σ Q̄_k ᾱ_k t_k ΔT`, `M^T = Σ Q̄_k ᾱ_k z̄_k t_k ΔT` 를 항상 노출한다.
면내 완전 구속이면 작용하중은 N = −N^T 이고, 기존 Navier 고유치를 재사용해
`load_factor = N_cr/|N_구속|`, ΔT 단독이면 `ΔT_cr = |ΔT|·load_factor`.
**냉각은 구속 시 인장이라 좌굴과 무관하므로 게이트가 침묵한다**(테스트로 고정).
자유·완전구속 두 극단만 주고 부분 구속은 정의로 명시한다.

**검증.** 대칭 적층에서 M^T = 0 이 정확히 나오는 것이 불변식이다. 위 두 실측 케이스를 회귀로 고정.

### 19.8 Tool 총계 → 28종

`derive_lamina_from_constituents`, `compute_moisture_uptake` 추가.
`compute_buckling`·`compute_natural_frequencies` 에 `boundary`,
`recover_ply_stresses` 에 `panel` 인자 추가(기본값은 기존 동작 보존).

## 19.9 박리 혼합모드 분리 (2순위 1번)

**착수 근거.** `assess_free_edge_delamination` 이 **스스로 W130 으로** "총 G 만 주고 G_I/G_II 를
나누지 않는다"고 선언한 자리다. 서버가 자기 다음 단계를 명시한 유일한 지점이었다.

**정식화.** Benzeggagh–Kenane `Gc = G_Ic + (G_IIc − G_Ic)·(G_II/G_T)^η` (η 기본 2.0).
문제는 G_II/G_T 를 어떻게 구하느냐다 — Suo–Hutchinson 위상각 ω(α,β)는 **수치표**라
§17.7.3 원칙(수기 표 이식 금지)상 넣지 않는다.

**대신 대칭 논증으로 확정할 수 있는 곳만 확정한다.** 계면 k 에서 갈린 두 부분적층이
**거울상이면** 축강성이 정확히 같아 상대 미끄러짐이 0 이다 — 수치 근사가 아니라
대칭만으로 **순수 Mode I** 이다. 실측으로 거울 분할은 대칭 적층의 중앙면에서만 성립하고
거기서 E1 = E2 가 rel 1e-12 로 맞는다.

- 거울 계면 → `mode_II_fraction: 0.0, basis: "mirror_symmetry"`, Gc = G_Ic (**보수가 아니라 정확**)
- 그 외 → `basis: "unknown"`, `onset_strain_range: {conservative_mode_I, optimistic_mode_II}`
  대표값은 **보수적인 Mode I** 쪽을 쓰고, 분할 불가를 W130 으로 알린다

**검증.** ① 거울 분할 판정이 대칭 중앙면에서만 참 ② 거울 계면의 부분적층 축강성 일치(rel 1e-12)
③ B-K 극한(비 0 → G_Ic, 1 → G_IIc) ④ 거울 계면에서 {G_Ic,G_IIc} 와 {G_c: G_Ic} 가 동일 답
⑤ 입력 검증(G_IIc<G_Ic·미지 키·eta 음수 → E100).

## 19.10 열잔류를 파손·피로 판정에 반영 (2순위 2번)

**착수 근거(범위 정정).** 원 후보의 "잔류응력 중첩이 통째로 없다"는 절반이 사실이 아니다 —
`recover_ply_stresses` 는 이미 `delta_T` 를 받는다. 실제로 빈 곳은
`run_progressive_failure`·`estimate_fatigue_life` 두 개였다.

**핵심은 R 의 의미다.** 잔류응력은 **하중 배수 R 과 함께 커지지 않는다** —
σ(R) = R·σ_mech + σ_res 다. 비례하중 가정의 `tsai_wu` 를 그대로 쓰면 잔류분까지 R 배 되어
답이 틀린다. 파손면 도달 조건을 R 의 2차식으로 풀어 정확히 처리한다(`tsai_wu_with_offset`):

  a·R² + b·R + c = 1,  a = F11σm1²+F22σm2²+F66τm²+2F12σm1σm2
  b = F1σm1+F2σm2 + 2(F11σm1σr1+F22σm2σr2+F66τmτr) + 2F12(σm1σr2+σm2σr1)
  c = F1σr1+F2σr2 + F11σr1²+F22σr2²+F66τr²+2F12σr1σr2

**c ≥ 1 이면 하중 없이 이미 파손**이라 R = 0 을 준다 — 이 사건을 버리면 조용히 비보수다.
σ_res = 0 이면 기존 식과 정확히 일치한다(rel 1e-15 테스트).

**진행성 파손은 단계마다 잔류를 재계산한다.** 강성을 깎으면 열하중 합력 N_th = ΣQ̄ε_free t 도
바뀌므로 한 번 계산해 재사용하면 안 된다. 지배 모드도 **파손 시점의 총 응력**(R·σm + σr)으로
판정한다 — 기계 응력만 보면 잔류가 지배할 때 모드가 틀린다.

**피로는 평균응력 이동이다.** 잔류는 사이클 두 끝에 같은 값으로 더해지므로 **진폭은 그대로,
평균만 이동**한다. Goodman 이 인장 평균에 벌점을 주므로 냉각 잔류가 인장인 ply 는 수명이
급감한다.

**실측 효과.** [0/90]s CFRP, Nx=100 N/mm:
| ΔT | FPF R | 대비 |
|---|---|---|
| 없음 | 1.864 | — |
| −100 K | 0.857 | −54% |
| −150 K | 0.353 | **−81%** |
| −200 K | 0.000 | 잔류만으로 파손 |

피로는 더 극적이다 — Nx=60 N/mm 에서 수명이 1.23e8 → (−100 K) 6.2e4 → (−150 K) 1 회.
90° 층의 횡인장 잔류가 Yt 여유를 거의 다 먹기 때문이다.

**게이트.** CTE 가 있는데 `delta_T` 를 주지 않으면 두 도구 모두 W130 으로 "잔류가 빠졌다"고
알린다. CTE 가 없으면 경고하지 않는다(경고 피로 방지).

## 19.11 Tool 인자 변경 요약

`assess_free_edge_delamination` 의 `fracture` 가 `{G_Ic, G_IIc, eta?}` 를 받는다(기존 `{G_c}` 유지).
`run_progressive_failure`·`estimate_fatigue_life` 에 `delta_T` 추가(기본 None = 기존 동작).

## 19.12 순응층 부분합성 굽힘 (2순위 3번)

**착수 근거.** CLT 는 모든 층이 **완전합성**으로 함께 굽는다고 가정한다(평면 유지). 폴더블
스택처럼 무른 중간층(OCA·PSA)이 끼면 두 면재가 서로 미끄러져 굽힘강성이 훨씬 낮다 —
**CLT 가 원리적으로 못 보는 것**이다. 한 서버 안에서 `R_s`(횡전단 유연성)는 W130 을 띄우는데
굽힘 도구들은 스팬을 안 받아 침묵하고 있었다.

**정식화(shear-lag 3층 보).**

  α² = (G_c/t_c)·(1/EA₁ + 1/EA₂ + d²/EI_layered)
  f  = 1 − tanh(αL/2)/(αL/2)
  EI_eff = EI_layered + f·(EI_full − EI_layered)

EA_i·EI_i 는 각 면재의 자체 ABD 에서 구한다 — 비대칭 면재는 자유단에서 굽으므로
**축소 굽힘강성 D\* = D − B·A⁻¹·B** 가 "혼자 굽을 때" 남는 강성이다. EI_full 은 전체 적층의
CLT D11 그 자체다.

**d² 를 직접 구하지 않는다.** EI_full − EI_layered 가 정확히 평행축 항
(EA₁EA₂/(EA₁+EA₂))·d² 이므로 거기서 역산하면 두 값과 **항상 정합**한다 — 중립축을 따로
계산해 생기는 불일치가 없다. 실측 검산: UTG/OCA/UTG 에서 d = 82.0 µm (면재 중심 거리 80 µm
+ OCA 축강성 기여).

**두 극한이 정확히 닫힌다** — G_c→0 이면 f=0(EI=EI_layered), G_c→∞ 이면 f=1(EI=CLT).

**실측(UTG 30µm/OCA 50µm/UTG 30µm, OCA G=0.3 MPa).**
| 스팬 | 합성도 f | CLT 과대비 | αL |
|---|---|---|---|
| 1 mm | 1.29% | **22.06배** | 0.35 |
| 5 mm | 24.82% | 17.04배 | 1.77 |
| 10 mm | 57.40% | **10.09배** | 3.55 |
| 50 mm | 97.46% | 1.54배 | 17.7 |
| 200 mm | 99.84% | 1.03배 | 70.9 |

**스팬이 필수 입력인 이유가 이 표다** — 같은 스택이 스팬에 따라 22배에서 1.03배까지 갈린다.

**결합은 선형이 아니라 조화형이다(적대 검증 PC-01).** 처음에는
`EI_eff = EI_layered + f·(EI_full − EI_layered)` 로 썼는데 Newmark ODE `N″ − α²N = −α²N_p`
를 다시 풀면 `κ(x) = (M/EI₀)[(1−r) + r·cosh(αx)/cosh(X)]`, 즉
`EI_eff = EI_layered/(1 − r·f)`(r = ΔEI/EI_full)다. 두 형태는 f=0 과 f=1 에서 **똑같이
닫히므로 극한 시험으로는 절대 잡히지 않았고**, 중간 구간에서만 2.4~6.1배 비보수로 벗어났다.
§18.2 의 γxy⁰ 함정과 같은 유형이다 — 극한만으로 보간식을 검증할 수 없다.

**교차 게이트.** 판 크기가 있는 `compute_buckling`·`compute_natural_frequencies` 는 짧은 변을
스팬으로 써서 합성도를 계산하고 0.9 미만이면 W130 으로 과대평가 배수를 알린다.
순응층이 없거나 스팬이 충분히 길면 침묵한다(경고 피로 방지, 테스트로 고정).

**자동 탐지.** 이웃보다 횡전단강성이 10배 이상 낮은 중간층만 순응층으로 인정한다.
없으면 E100 으로 "CLT 가 이미 맞다"고 답한다. `core_ply` 로 명시 지정도 된다.

**검증.** ① 두 극한이 정확히 닫힘 ② 평행축 항등식 재검산(rel 1e-12) ③ 스팬 단조 증가
④ 실측 랜드마크(f 57.4%, 10.09배) ⑤ 짧은 스팬 αL<1 경고 ⑥ 강한 중간층 미탐지
⑩ 중간 구간에서 조화형 고정(선형결합이면 4배 이상 벌어짐 — PC-01 회귀)
⑦ SI/SI_mm 일치 ⑧ 결정론 ⑨ 교차 게이트 발화·침묵.

## 19.13 임의 경계조건 Rayleigh–Ritz (2순위 4번)

**착수 근거.** §19.5 에서 `panel` 의 미지 키(`edge_condition` 등)를 E100 으로 막았더니
"그럼 답은 뭐냐"가 즉시 생겼다. 지원 경계가 SSSS·CCCC 2종뿐이었다.

**정식화.** §19.5 의 (p, q) 커널이 그대로 재사용된다 — **보 함수만 갈아끼우면 된다.**
p = ∫(φ′)²/∫φ², q = ∫(φ″)²/∫φ² 두 상수가 Rayleigh 몫의 유일한 재료다.

| 변 쌍 | 특성방정식 | λ₁ (문헌) |
|---|---|---|
| SS | sin λ = 0 | π = 3.1416 |
| CC | cos λ·cosh λ = 1 | 4.7300 |
| CS | tan λ = tanh λ | 3.9266 |

`boundary` 는 **4글자 코드**다 — 앞 두 글자가 x 방향 두 변, 뒤 두 글자가 y 방향 두 변
(예: `"CCSS"` = x변 고정-고정, y변 단순-단순). SS/CC/CS 조합 **9종**을 지원하고
`"simply_supported"`·`"clamped"` 는 SSSS·CCCC 별칭으로 유지한다.

**q = λ⁴ 항등식이 수치적분의 독립 검증이다.** 부분적분의 경계항 [φ″φ′ − φ‴φ] 가
S(φ=φ″=0)·C(φ=φ′=0) 양쪽에서 0 이므로 어느 조합에서도 성립한다(rel 1e-8 테스트).

**⚠ 자유변(F)은 거부한다 — 근사하지 않는다.** 1항 Ritz 는 보의 첫 **탄성** 모드를 쓰는데
자유변이 있으면 **강체 모드**(λ=0: 병진·회전)가 실제 변형을 지배한다. 그걸 빼면 판이
과도하게 구속돼 좌굴하중이 크게 과대평가된다 — 실측으로 SSSF 정사각에서 k=8.96 이
나왔는데 문헌은 1.40 이다(**6.4배 비보수**). CFCF·CCCF 도 같은 방향으로 틀렸다.
그럴듯한 오답을 내느니 E100 으로 거부하고 이유를 밝힌다. 자유변을 제대로 다루려면
다항식 기저의 다항 Ritz 가 필요하고 그건 이 커널의 범위 밖이다.

**측정된 상계 오차(등방 정사각, 좌굴).**
| 경계 | k (Ritz) | 정해 | 오차 |
|---|---|---|---|
| SSSS | 4.0000 | 4.00 | **정확** (Navier 환원) |
| CCCC | 10.7381 | 10.07 | +6.6% |
| SSCC | 7.7777 | 7.6913 | +1.1% |
| CSCC | 8.9906 | 8.0870 | **+11.2%** (최대) |

1항 Ritz 는 항상 상계라 비보수다. W130 으로 이 표를 알리고 `"SSSS"` 값을 하한으로 함께 보라고
안내한다.

> **바로잡음(§25.6).** 이 표는 v0.14.0 부터 "SSCC 6.97 · +11.6%" 였고 "혼합 경계일수록 오차가
> 커진다" 는 문장이 붙어 있었다. 6.97 은 정사각의 값이 아니라 **종횡비에 대한 최솟값**
> (a/b=0.661)이다. 16종을 전부 재면 +0.6% ~ +11.2% 이고 가장 큰 것은 CSCC 다 — 혼합이라서
> 커지는 것이 아니다.

**진동수는 정확도가 훨씬 좋다.** 등방 정사각 1차 모드가 +0.16% ~ +0.59% 높다.

> **바로잡음(0.30.1).** 이 자리는 v0.14.0 부터 "CCCC 비 1.8293 vs 문헌 1.830 (−0.0%). 다만
> CSCS 는 1.3786 vs 1.265 (+9.0%) 로 혼합 경계에서는 역시 벌어진다" 였다. 둘 다 틀렸다. 1.830 은
> 수렴값이 아니라 1항 값 1.8293 과 거의 같은 숫자였다 — 수렴값은 1.8230(문헌 35.985/19.739)이고
> 오차는 +0.34% 다. 1.265 는 이 경계(이웃한 두 변 고정)의 값이 아니다 — 수렴값 1.3706 에 1항
> 1.3786 은 +0.59% 다. 시험도 1항 값을 1.830 에 묶고 "문헌" 이라 불렀다. 지금은 다항식 기저로
> 수렴시킨 값(오라클 `poly_freq`, 운영 코드와 겹치지 않는다)과 맞댄다.
>
> | 고정한 변 | 수렴값(SSSS 비) | 1항 | 오차 |
> |---|---|---|---|
> | 한 변 (CSSS) | 1.19794 | 1.20139 | +0.29% |
> | 마주 보는 두 변 (SSCC) | 1.46667 | 1.46900 | +0.16% |
> | 이웃한 두 변 (CSCS) | 1.37058 | 1.37860 | +0.59% |
> | 세 변 (CCCS) | 1.61232 | 1.61920 | +0.43% |
> | 네 변 (CCCC) | 1.82303 | 1.82929 | +0.34% |
>
> 2 ~ 6차는 +0.8% 안이고, 직교이방 직사각(두 재료 × 종횡비 넷 × 경계 일곱)은 1 ~ 6차가 모두
> +0.5% 안이다. 1항 값이 수렴값보다 낮은 경우는 없었다(상계).

**검증.** ① 보 고유값 3종 문헌 일치 ② q=λ⁴ 항등식(3쌍 × 3모드) ③ 경계 코드 정규화·거부
④ SSSS 가 기존 Navier 와 rel 1e-12 일치(하중비 3종) ⑤ 문헌 대조 ⑥ 구속 순서
(SSSS < 혼합 < CCCC) ⑦ CCSS ≠ SSCC (축 배정 반영) ⑧ 별칭 하위호환 ⑨ 결정론.

## 19.14 변위 제어 — 곡률 지정 (1순위 미완 항목)

**착수 근거.** 서버의 모든 하중 입력이 힘 제어(N/M)였다. 그런데 폴더블·롤투롤·맨드릴
굽힘·척킹 평탄화의 실제 구속은 **변위 제어**다. 그래서 에이전트가 M = D·κ 지름길을 쓰는데,
비대칭 UTG/PSA/PI 스택에 R=5mm 를 걸면 참값 0.371 N 대 지름길 1.278 N — **+244.8% 과대**다.
더 나쁜 것은 `assess_crack_shielding` 이 요구하는 `applied_strain` 스칼라를 만들려고
ε=(z−z_ns)/R 을 손으로 계산하게 된다는 점이다 — 서버가 "ABD 를 암산하지 말라"고 지시해
놓고 바로 그 행위를 강요한다.

**정식화(새 물리 아님).** K[ε⁰;κ] = [N;M] 의 **지정/미지 자유도 분할**이다. 지정된 자유도는
일반변형률이 알려지고 대응 일반력이 반력(미지)이 된다. 나머지는 반대다. 자유 자유도만
모아 부분행렬을 풀고 반력을 되계산한다.

**환원 항등식(테스트로 고정).**
- 대칭 적층 + κ 전부 지정 → **M = D·κ** (rel 1e-12)
- 비대칭 + N 자유 + κ 전부 지정 → **M = D\*·κ = (D − B A⁻¹ B)κ** (rel 1e-9)
- 왕복: 얻은 N·M 을 힘 제어로 되풀면 원래 ε⁰·κ 복원 (abs 1e-12)

**자유 폭과 구속 폭은 다른 문제다 — 이 구분이 도구 가치의 절반이다.**
`width="free"`(M_y=0, 반곡률 발생) vs `width="constrained"`(κ_y=0, 폭 반력 발생).
실측 M_x 가 0.3707 대 0.4064 로 **9.6% 다르다**. 어느 쪽인지 모르면 답을 낼 수 없다.

**체인.** `equivalent_loads`(N·M)를 `recover_ply_stresses`·`run_progressive_failure` 에 그대로
넘기면 파손 판정까지 이어지고, `surface_strain` 을 `assess_crack_shielding` 의
`applied_strain` 에 넣으면 손계산이 사라진다(테스트로 두 경로 모두 고정).

**경고.** 지름길 M=D·κ 와의 대조를 항상 싣고 5% 이상 어긋나면 W130. 자유 폭 기본값은
지그 확인을 요청하고, 비대칭 적층은 "곡률 지정 시 막변형이 함께 생긴다"고 알린다.

**부수 수정.** `units.TO_SI` 에 곡률 키가 없었다(FROM_SI 에만 있었음). 추가하고
TO_SI × FROM_SI = 1 을 테스트로 고정했다.

## 19.15 항복·선형성 게이트 (2순위 15번)

**착수 근거.** 서버 전체에 항복 개념이 0건이었다. 완전탄성이면 하중 경로가 원점으로 돌아올 때
곡률도 항상 0이 된다 — 리플로우 후 잔류 휨을 원리적으로 못 낸다. **소성 솔버를 짓기 전에
"탄성 가정이 깨졌다"만 말해도 이 문제 가치의 대부분**이다(탐색 보고서의 판단이기도 하다 —
전체 소성 솔버는 "결정론적으로 틀린 답을 확신 있게 내는" 쪽이라 명시적으로 반려됐다).

**정식화.** 등방 재료에 `sigma_y` 1필드를 추가하고, `recover_ply_stresses` 가 ply 내 3점의
평면응력 von Mises √(σx² − σxσy + σy² + 3τxy²) 최대값을 σ_y 와 비교한다.
검증 랜드마크: 단축 = σ, 등2축 = σ, 순수전단 = √3·τ.

**실측.** Cu(35µm, σ_y=250 MPa)/FR-4(200µm)/Cu PCB 에 Nx=60 N/mm → von Mises 547.6 MPa 로
**항복강도의 2.19배**. 이 상태에서 서버가 주는 응력·곡률·잔류는 모두 과대평가다.
σ_y 가 없으면 `yielding` 블록 자체를 만들지 않는다(경고 피로 방지).

## 19.16 파손 포락선 — 하중 **방향** 축 (2순위 8번)

**착수 근거.** 방향 축의 결정론이 없었다. 최소점을 찾는 유일한 방법이 비결정론적 반복 호출이었다.

**정식화.** 고정 **72방향** 격자(5도 간격)에서 방향마다 단위 하중을 걸고 Tsai-Wu 강도비 R 을
한 번씩 구해 `failure_load = R × 방향벡터` 로 포락선을 만든다. `delta_T` 를 주면 §19.10 의
2차식(`tsai_wu_with_offset`)으로 잔류를 정확히 처리한다.
평면: `Nx-Ny`(기본) / `Nx-Nxy` / `Mx-My`.

**검증.** ① 탐침 하중 크기가 결과를 바꾸지 않는다(R 이 흡수) ② `failure_load` 를 그대로 걸면
`recover_ply_stresses` 의 R 이 1.0 (rel 1e-6) ③ [0/90]s 최약 방향이 횡인장 지배
④ 열잔류를 넣으면 포락선이 줄어든다 ⑤ 결정론·JSON 직렬화.

**한계.** 5도 해상도라 뾰족한 꼭짓점은 놓칠 수 있다(W130). first-ply-failure 기준이라
한계하중은 `run_progressive_failure` 다.

## 19.17 필요 두께 배율 역산 (2순위 9번)

**착수 근거.** 26종 전부가 "주어진 적층을 평가"였다. 목표를 주고 되묻는 경로가 없어
에이전트가 `compute_buckling` 을 이분법으로 5~10회 부르게 된다.

**정식화(폐형해).** 전 ply 를 균일 배율 s 로 키우면 A ∝ s, D ∝ s³ 이므로 **N_cr ∝ s³** 이다.
실측으로 s=1.5/2.0/3.0 에서 N_cr 비가 3.375000/8.000000/27.000000 로 **전 자리 일치**한다.
따라서 **s = (target/current)^(1/3)** 가 닫힌 형태다 — 반복 탐색이 사라진다.

**검증.** 목표 0.5/1.0/2.0/4.0 각각에 대해 배율을 적용한 적층을 `compute_buckling` 으로
직접 풀어 실제 여유가 목표와 rel 1e-9 로 일치함을 확인했다. 경계조건도 반영된다
(고정단이면 이미 뻣뻣해 필요 배율이 작다).

**한계.** **균일 배율만 유효하다** — 일부 ply 만 두껍게 하거나 적층 순서를 바꾸면 지수 법칙이
깨진다. W130 으로 명시한다.

## 19.18 착수하지 않은 것과 이유

**전단 좌굴(Nxy, 2순위 5번) — 유보.** 탐색 보고서 스스로 "closed_form/small 분류가 틀렸다"고
정정했다. 직교이방 판의 전단 좌굴은 Nxy 항이 사인 모드들을 서로 커플링시켜 단일 모드로
분리되지 않는다. 지금의 **1항 보함수 Ritz 로는 정직하게 풀 수 없고**, 단일 모드 근사식을
만들어 폐형해로 표시하면 그 오차가 비보수 방향인데 assumptions 에 안 남는다.
`compute_buckling` 의 현재 E100 은 "답할 수 있는데 안 답하는" 것이 아니라 **정직한 거부**다.
다항식 기저 다항 Ritz 커널이 들어간 뒤에 착수한다.

## 19.19 샌드위치 국부 파손 (2순위 6번)

**착수 근거.** §17.6.3 이 `R_s > 0.02` 로 "샌드위치는 CLT 밖"을 정량 경고해 놓고 **지목할
도구가 없었다** — 게이트는 있는데 출구가 없는 가장 나쁜 형태다.

**정식화(전부 대수식).**
1. 면재 주름 Hoff–Mautner: σ_wr = k·(E_f·E_z·G_c)^(1/3)
2. 셀 내 딤플링: σ_d = 2E_f/(1−ν²)·(t_f/s)²
3. 코어 전단: τ_c = V/d (d = 면재 중심 거리)

**k 를 단일값으로 내지 않는다.** 문헌 계수가 0.5~0.825 로 갈려 **응력이 1.65배 차이**난다.
단일값을 만들면 그 자체가 새 오답원이 되므로 `sigma_conservative`/`sigma_optimistic` 로
범위를 주고 보수값으로 판정한다.

**허니콤은 면내 E 와 두께방향 E_z 가 크게 달라 ply 물성으로 대체할 수 없다** — `core` 블록으로
따로 받는다(`Ez`, `Gc`, `cell_size`?, `shear_strength`?). 코어 ply 자체는 §19.12 의
`detect_compliant_core` 로 자동 탐지한다.

**실측(CFRP 1mm 면재 + 노멕스 20mm 코어, Nx=−300 N/mm, V=20 N/mm).**
| 모드 | 여유 |
|---|---|
| face_material | 4.00 (**재료만 보면 안전**) |
| face_wrinkling | 2.51 |
| core_shear | **1.58 (지배)** |

재료 강도 판정이 4배 여유를 주는데 실제 지배는 코어 전단이다. §17.6.3 의 R_s 경고가 이제
이 도구를 지목한다.

## 19.20 하중 스펙트럼 Miner (2순위 7번)

**착수 근거.** `estimate_fatigue_life` 가 등진폭 단일 블록만 받아 에이전트가 손으로 Σn/N 을
합산하게 만든다 — "ABD 를 암산하지 않는다"는 서버 지침 위반이다. 더 나쁜 것은 블록마다
**지배 성분과 임계 ply 가 다르면** 손합산이 정합을 놓쳐 틀린다는 점이다.

**정식화.** D = Σ n_i/N_f,i (Miner 선형 누적), `repeats_to_failure = 1/D`.
블록별 수명은 `estimate_fatigue_life` 와 **같은 경로**로 계산한다(단일 블록에서 값 일치 테스트).
`delta_T` 는 모든 블록에 §19.10 의 평균응력 이동으로 반영된다.

**실측(준등방 8층, 3블록 스펙트럼).**
| 블록 | n | N_f | 손상 | 지배 |
|---|---|---|---|---|
| 열사이클 | 1e3 | 2.90e9 | 3.5e-7 | ply3 σ2 |
| 진동 | 1e6 | 2.58e9 | 3.9e-4 | ply0 τ12 |
| 취급충격 | 50 | 2.65e8 | 1.9e-7 | ply3 σ2 |

**지배 성분이 σ2 와 τ12 로, 임계 ply 가 0 과 3 으로 갈린다** — 손합산이 틀리는 정확한 이유다.
ΔT=−150 K 를 넣으면 D 가 0.0004 → 50.0 으로 뛰어 이미 파손이다.

**한계.** Miner 는 하중 **순서를 무시**한다(고-저와 저-고의 실제 수명은 다르다). 자릿수
판단용임을 W130 으로 명시한다. 블록별 최임계를 합하므로 `total_damage` 는 보수적 상한이다.

## 19.21 방향성 패턴층 직교이방 균질화 (2순위 12번)

**착수 근거(실측).** `homogenize_layer` 가 **등방** Voigt 만 돌려주므로 `angle_deg` 가 아무
효과가 없다. 동박 패턴 방향만 다른 스택업 A(0/FR4/90)와 B(90/FR4/0)에 서버가
**바이트 동일한 답**(κ = 1.85e-18 양쪽, warpage 4.6e-15 mm)을 주고 있었다.
PCB 의 실린더/새들 형상은 바로 그 방향 비대칭이 만드는 것이라 **원리적으로 나올 수 없었다**.

**정식화(평행 스트라이프 2상).** 1축이 스트라이프(트레이스) 방향이다.

  E1 = Σf·E              (등변형 — 정확)
  E2 = 1/Σ(f/E)          (등응력 — 두 상이 모두 층 두께를 관통할 때)
  G12 = 1/Σ(f/G),  ν12 = Σf·ν
  α1 = Σf·E·α / Σf·E     (강성 가중)
  α2 = Σf·(1+ν)·α − α1·ν12   (Schapery)

**회귀 불변식 두 개.** ① E1·ν12·α1 이 기존 `homogenize_layer` 결과와 **정확히 일치**한다
(같은 Voigt 식이다). ② 전 상이 같은 물성이면 E1 = E2, α1 = α2 로 등방 도구와 완전히 일치한다.

**실측(동박 60% + 수지 40%).** E1 = 71600 / E2 = 8374 MPa (**8.55배**),
α1 = 17.8 / α2 = 39.9 ppm/K (**2.24배**). 이 이방성이 그대로 사라지고 있었다.

**효과.** 같은 스택업 A/B 가 이제 갈리고 **안장 형상**(κx·κy < 0)이 나온다 —
warpage 가 4.6e-15 mm 에서 4.43 mm 로 바뀐다. 거울상 스택업은 곡률 부호가 정확히 뒤집힌다
(테스트로 고정).

**사용법이 절반이다.** 반환 material 을 `laminae` 에 넣고 **`angle_deg` 를 트레이스 방향으로**
설정해야 한다 — 그것이 패턴 방향이 형상에 반영되는 유일한 경로다. `usage` 필드로 명시한다.

**한계.** 평행 스트라이프 이상화다. 실제 패턴은 불규칙하고 국부 밀도가 다르다. E2·G12 는
등응력 **하한**이라 보수적이고 실제는 E2 와 E1 사이다(W130). `homogenize_layer` 의 scope 가
방향성 패턴층에 대해 이 도구를 지목한다.

## 19.22 접착 겹치기 이음 (2순위 17번)

**착수 근거.** 서버가 가진 것은 shear-lag 전달길이 스칼라 하나뿐이라 "겹침을 늘리면
강해진다"는 직관을 **반박할 수단이 없었다**. materialtwin 에 박리 414건·랩전단 63건으로
데이터가 가장 촘촘한 영역이기도 하다.

**정식화(Volkersen).** ω² = (G_a/t_a)(1/EA₁ + 1/EA₂),
τ(x) = (Pω/2)cosh(ωx)/sinh(ωL/2), τ_peak/τ_avg = (ωL/2)coth(ωL/2).

**핵심 결과 — 겹침을 늘려도 피크가 줄지 않는다.** ωL/2 ≫ 1 이면 coth → 1 이라
τ_peak → Pω/2 로 **겹침 길이에 무관**해진다. 실측(Al 2mm, G_a=1 GPa, t_a=0.2mm):
| L | ωL/2 | 피크/평균 | τ_peak | 실효 비율 |
|---|---|---|---|---|
| 5 mm | 0.67 | 1.14 | 228.9 | 87.4% |
| 25 mm | 3.34 | 3.35 | 134.0 | 29.9% |
| 50 mm | 6.68 | 6.68 | 133.6 | 15.0% |
| 100 mm | 13.36 | 13.36 | 133.6 | **7.5%** |

25→100 mm 로 4배 늘려도 피크는 그대로다. `overlap_efficiency`(τ_avg/τ_peak)와
`saturation_overlap`(ωL/2 = 3 이 되는 길이)을 헤드라인으로 준다.

**⚠ 단일 겹치기는 비보수다.** 하중선이 어긋나 굽힘이 생기고 그 peel 응력(σ_z)이 보통
전단보다 먼저 파손시키는데 Volkersen 은 peel 을 모델링하지 않는다. `joint_type` 으로
구분해 `single_lap` 이면 W130 으로 강하게 알린다. 이중 겹치기는 편심이 없어 유효하다.

## 19.23 원공 노치 강도 (2순위 14번, 조건부 착수)

**착수 조건이 있었다** — 탐색 보고서가 "K_T(확정값)와 σ_OH(조건부값)를 **분리 보고**하고
d0/a0 미지정 시 W130" 을 조건으로 달았다. 그대로 지켰다.

**K_T 는 순수 폐형해다.** K_T∞ = 1 + √(2(√(Ex/Ey) − νxy) + Ex/Gxy) 로
`solve_load_response` 가 이미 주는 유효상수만으로 나온다. 등방에서 정확히 3.0 (10자리 확인).
적층별: 준등방 3.00, [0/90]s 4.92, UD 6.75 — **2배 이상 갈린다.**

**σ_OH 는 다르다.** Whitney–Nuismer 의 d0(점응력)·a0(평균응력)는 **재료·적층별 시험 피팅
상수**이고 답이 여기에 강하게 민감하다 — 실측 [±45/0/90]s φ6.35 에서 d0 = 0.5~2.0 mm 만
바꿔도 σ_OH 가 234~368 MPa 로 갈린다(d0=1.0mm 가 실측 288 MPa 를 재현하지만, 그건 거기에
맞춘 값이다).

**그래서 d0/a0 를 주지 않으면 σ_OH 를 아예 내지 않는다.** 임의 기본값을 쓰면 그럴듯한
오답이 되기 때문이다. `confidence` 필드로 K_T = closed_form,
notched_strength = requires_fitted_constants 를 명시한다.
극한 검증: d0·a0 → 0 이면 1/K_T, → ∞ 이면 1 로 환원(K_T 3종에서 확인).

## 19.24 준탄성 응력 이완 (2순위 10번)

**탐색 보고서가 "단독으로는 과대 포장"이라고 정확히 지적했고 실측으로 확인됐다.**
Cu/PSA/PI 스택에서 PSA 를 E0=1 → E∞=0.05 MPa 로 이완시켜도 **CLT 기준 모멘트 이완이
0.0%** 다 — 얇고 무른 층은 ABD 기여가 거의 없다.

**그런데 순응층의 진짜 역할은 굽힘강성 기여가 아니라 전단 결합이다.** §19.12 의 부분합성으로
보면 같은 이완이 전혀 다른 그림을 준다(곡률 고정, L=10mm):
| t | G_core | 합성도 | EI_eff |
|---|---|---|---|
| 0 | 0.336 MPa | 73.1% | 4.891 |
| 1h(=τ) | 0.134 | 58.1% | 4.058 |
| 3h | 0.033 | 29.1% | 2.444 |
| 10h | 0.017 | 18.0% | 1.826 |

**유효 굽힘강성이 0.373배로 무너진다(62.7% 감소).** CLT 경로 0.0% 와 부분합성 경로 62.7% —
같은 물리를 두 관점에서 본 것이고, 둘 다 내고 그 차이를 W130 으로 설명한다.
`span` 을 주면 부분합성을 함께 내고, 순응층이 있는데 span 이 없으면 W120 으로 알린다.

**곡률 지정(§19.14)이 있어야 성립하는 도구다** — 자유 경계로는 물을 수 없는 질문이다.
준탄성 근사(유전적분 없음)·단일 지수 완화라는 한계를 W130 으로 명시한다.

## 19.25 적대 검증 2차 라운드 — 게이트·체인 17건 (v0.20.0)

후보 32 · 확정 17 · 반증 3. 반증된 NC-06·PAT-01·DOC-10 은 손대지 않았다.
**결함의 성격이 1차 라운드와 다르다** — 솔버 수식이 아니라 *게이트가 언제 침묵하는가* 와
*도구 사이 체인이 실제로 통하는가* 에 몰려 있다. 도구가 늘수록 이 표면이 넓어진다.

### 반복해서 드러난 세 가지 유형

**① 조용한 실패가 큰 소리 실패보다 위험하다.**
GATE-01 은 `panel` 키가 틀리면 게이트가 `return None` 해서 `status=ok, warnings=[]` 이
나갔다 — `panel` 을 아예 안 준 것보다 위험하다. 사용자는 검사가 돌았다고 믿는다.
NC-03(면재 압축이 없으면 코어 전단이 `governing` 에서 통째로 빠짐)·NC-05(혼합모드
경로에서 headline 이 조용히 빔)·GATE-03(y축만 압축이면 열 좌굴 게이트가 완전 침묵)도
같은 유형이다. **게이트를 새로 짤 때는 "언제 아무 말도 안 하는가"를 먼저 적는다.**

**② 극한만 맞는 보간식.** PC-01 은 부분합성 결합을 선형으로 썼는데 참값은 조화형이다.
두 극한(f=0·f=1)에서 정확히 같아 제가 짠 극한 시험 두 개를 모두 통과했고, 중간
구간에서만 2.4~6.1배 비보수였다. §18.2 의 γxy⁰ 함정과 정확히 같다.
**극한 시험만으로는 보간식을 검증할 수 없다** — 중간값을 문헌이나 재유도로 못 박아야 한다.

**③ 지수 법칙은 보정항까지 따라 커진다.** NC-01 의 `N_cr ∝ s³` 은 CLT 에서만 참이고,
횡전단 유연성은 `R_s ∝ s²` 로 함께 커진다(실측 8자리 일치). 그래서 두껍게 할수록
보정이 더 아파진다 — 샌드위치에서 s=0.678 로 답했는데 그 두께의 실제 여유는 1.07
(목표 1.5, 29% 미달)이었다. 이제 3차식을 고정 400회 이분법으로 푼다.

### 확정 17건

| ID | 도구 | 증상 | 조치 |
|---|---|---|---|
| PC-01 | assess_partial_composite_bending | 선형결합(중간 구간 2.4~6.1배 비보수) | 조화형 `EI₀/(1−r·f)` |
| NC-01 | solve_required_thickness_scale | 횡전단 무시(s³) → 목표 29% 미달 | 3차식 이분법 |
| NC-02 | recover_ply_stresses | 순수 전단 Nxy 에 침묵 | 주응력 판정 |
| NC-03 | assess_sandwich_local_failure | 면재 압축 0 이면 코어 전단 누락 | 독립 후보 |
| NC-05 | assess_free_edge_delamination | 혼합모드에서 headline 빔 | 항상 싣고 여유<1 경고 |
| NC-07 | 코어 자동 탐지 | 쪼갠 코어를 "순응층 없음" | 구간 병합(기하평균 경계) |
| GATE-01 | recover_ply_stresses | panel 오류 시 조용히 게이트 해제 | W130 |
| GATE-02 | 지배모드 게이트 | 원시 CLT N_cr(샌드위치 220배) | 횡전단 보정 |
| GATE-03 | compute_thermal_response | y축만 압축이면 침묵 | x↔y 교환 해 |
| GATE-04 | assess_sandwich_local_failure | 면재 여유에 코어 Xc 혼입 | 코어 구간 제외 |
| GATE-05 | solve_required_thickness_scale | Ritz 상계 경고 없음 | W130 |
| GATE-06 | 지배모드 게이트 | N≈−7e-33 을 압축으로 오인 | 규모 기준에 M/h |
| GATE-07 | solve_prescribed_curvature | 문서의 체인이 E100 | applied_strain_x 병기 |
| GATE-08 | solve_prescribed_curvature | 항복 게이트 없음 | 게이트 이식 |
| GATE-09 | compute_moisture_uptake | 불균일 프로파일에 균일 delta_C | 균일도 + 경고 |
| F1 | compute_failure_envelope | R=0 이면 ZeroDivision → E501 | None + 경고 |
| DIF-01 | compute_moisture_uptake | 500항 급수가 τ<1e-6 에서 97% 오차 | 폐형해 분기(τ<0.01) |

### 함께 고친 것 (검증 중 발견)

`compute_buckling` 의 headline `margin.factor` 가 CLT 기준이라 샌드위치에서 4.82 를
내는데 보정값은 2.57 이었다(1.87배 낙관). 보정 인자가 `transverse_shear` 블록 안에만
있어 에이전트가 합치지 않으면 그대로 읽힌다 — `factor_shear_corrected` 와
`governing_factor` 를 나란히 낸다.

### 검증

테스트 506개. 새 회귀 시험의 성격은 셋이다.
① **중간값 고정** — 조화형/선형이 4배 이상 갈리는 지점을 못 박는다(PC-01 회귀).
② **교차 검산** — 게이트가 낸 값을 해당 전용 도구에 직접 넣어 일치를 확인한다
(GATE-03 은 90도 회전 적층의 `compute_buckling` 과 1e-12, NC-01 은 배율 적용 후
`compute_buckling` 여유가 목표와 1e-6).
③ **침묵 시험** — 게이트가 발화해야 할 때와 **침묵해야 할 때를 짝으로** 고정한다.
경고 피로를 막는 쪽도 회귀 대상이다.

## 19.26 적대 검증 3차 라운드 — 모델·커널 27건 (v0.21.0)

후보 31 · 확정 22 · 반증 9, 완결성 비평 5건 추가. **2차와 성격이 또 다르다** —
게이트가 아니라 **모델 자체와 수치 커널**이 틀린 자리들이었다. 2차에서 게이트를 촘촘히
깔아 놓으니 그 아래 깔린 물리가 드러난 셈이다.

### 두 개의 뿌리

**① 부분합성 모델이 계면 하나만 가정했다.** 유리/OCA/유리/OCA/유리 는 이 프로젝트의
표준 폴더블 스택인데 계면이 둘이다. 2층 폐형해로 하나만 모델링하면 나머지 미끄러짐이
통째로 사라져 실측 **6.6배**(L=1mm 에서 15배) 비보수였다 — CLT 과대비를 3.40 이라
답했으나 참값은 22.30 이다. N개 부분적층 + N−1개 계면의 Newmark 정해로 일반화했다.

    T″ = R·T + p·M,  R = diag(K)·S,  S = BᵀDiag(1/EA)B + d dᵀ/EI₀
    √K S √K 는 대칭 양정 → eigh 로 모드 분해 (결정론 유지)
    δ = [(M + φT_p)L²/8 + φ·h(R)·(−T_p)]/EI₀,  h(λ) = (1 − sech(√λ L/2))/λ

계면이 하나면 기존 폐형해와 **12자리** 일치하고, 독립 유한요소와 2·3·4 부분적층 전
구간에서 **2e-5** 이내로 맞는다. 두 극한(ΣEI_i, CLT)도 닫힌다.

함께 드러난 것. 규약을 EA=Ex·h(자유 횡수축)와 EI=3×3 D* 로 **섞어 쓰고 있었다**.
평행축 항등식이 닫히지 않아 d 가 각도적층에서 69% 부풀었다. 1D(A11, B11/A11 중립축,
D11−B11²/A11)로 통일하니 비대칭 부분적층을 포함해 **12자리로 닫힌다**.

**② 횡전단 보정을 CLT 임계모드에서만 걸었다.** 전단이 유효하면 FSDT 임계 모드가 고차
m 으로 옮겨가는데 다시 최소화하지 않았다. 좌굴 1.53배, 열 경로 111배 비보수.
`min over (m,n) of N_cr(m,n)/(1+R_s(m,n))` 로 바꾸니 **m→∞ 에서 A55 로 포화**해
코어 전단 크림핑 한계가 자동으로 잡힌다(A55=661.88 vs 폐형해 G_c·d²/t_c=661.5, 0.06%).
덤으로 모드 스캔을 정사각 전수 160 에서 다중해상도로 바꿨다 — 세장 판의 최적 m 은
수백이라(실측 m=409) 상한 절단이 N_cr 을 1.8배 과대로 만들었다.

### 확정 27건

| ID | 심각도 | 도구 | 증상 |
|---|---|---|---|
| PC2-01 | critical | 부분합성 | 순응층 2개 중 1개만 모델링 (6.6~15배) |
| PC2-01 | critical | 필요배율 | 임계모드를 s=1 고정 → 크림핑 한계 초과 |
| PC2-01 | critical | 좌굴 게이트 | CLT 모드에서만 보정 (1.53배) |
| SW-01 | critical | 샌드위치 | 전역 σx 를 섬유 Xc 와 비교 (6~7.5배) |
| SW-02 | critical | 샌드위치 | σx 만 봐서 Ny 압축이면 면재 모드 소멸 (16.8배) |
| LJ-01 | critical | 겹치기 | Volkersen 비대칭 항 누락 (1.67배) |
| PC2-02 | high | 부분합성 | EA·EI 규약 불일치 → d 69% 과대 |
| PC2-02 | high | 필요배율 | 비단순지지 스캔 상한 8 (1.39배) |
| PC2-02 | high | 코어탐지 | 문턱이 최외곽 ply 에 오염 |
| PC2-04 | high | 이완 | 코어 횡전단에 면내 G12 |
| PC2-02 | high | 좌굴 게이트 | 스캔 상한 도달 침묵 (2.68배) |
| PC2-01 | high | 열 좌굴 | 횡전단 보정 누락 (2.56~111배) |
| PC2-02 | high | 열 좌굴 | 전단 지배 주응력에 완전 침묵 |
| DIF-D1 | high | 흡습 | 탈습 프로파일 상하 반전 |
| RLX-01 | high | 이완 | bend_axis 무시 → "100% 이완" |
| NT-01 | high | 노치 | 비 > 1 ("구멍이 더 강하다") |
| PC2-03 | medium | 좌굴 게이트 | 두 축 인장인데 "y만 압축" |
| PC2-07 | medium | 코어탐지 | g13 각도 변환 누락 (10배) |
| PC2-03 | medium | 열 좌굴 | 스캔 상한 침묵 (1.81배) |
| SW-03 | medium | 샌드위치 | 코어 전단이 합력 아닌 max (1.414배) |
| LJ-02 | medium | 겹치기 | sinh/cosh 오버플로 → 응답 소멸 |
| PC2-04/05 | medium | 부분합성 | definition 이 폐기된 식 그대로 (5.98배) |
| PC2-06 | medium | 부분합성 | W120 이 구조적으로 미발화 |
| DOC-01 | low | 이완 | docstring 수치 낡음 |

### 이번에 배운 것

**"경고가 발화하는가"를 넘어 "경고가 담은 숫자가 맞는가"를 봐야 한다.** PC2-01 에서
W130 은 정상 발화했지만 알려 주는 과대배수가 3.40(참값 22.30)이었다. 이 도구에서
경고는 부가 단서가 아니라 답 그 자체다.

**같은 물리량을 두 경로가 계산하면 반드시 교차 검산한다.** SW-01 은 서버 자신의
`recover_ply_stresses` 가 같은 입력에 "파손"이라 답하는데 샌드위치 도구는 "여유 4.8배"라
답한 것이다. 회전 불변성(SW-02)·축 교환(GATE-03)·다른 도구와의 일치(SW-01)를 시험에
넣었다.

**보정 인자는 headline 옆에 둔다.** `transverse_shear` 블록 안에만 있으면 에이전트가
합치지 않는다. `governing_factor` 처럼 판정용 값을 나란히 낸다.

### 검증

테스트 547개. 새 회귀 시험의 축은 넷이다.
① **독립 유한요소 대조** — 부분상호작용은 층별 축변위 + 공유 처짐 + 분포 전단스프링
FE 로 2e-5, Volkersen 은 6자리.
② **폐형해 환원** — 일반해가 2층 폐형해와 12자리, FSDT 포화가 크림핑 폐형해와 0.06%.
③ **불변성** — 회전 불변, 축 교환 일치, 코어 분할 불변(2·3·5분할이 1e-12).
④ **물리 상한** — 노치 비 ∈ [1/K_T, 1], 약속 N_cr ≤ 크림핑 한계, 이방비 ≥ 1.

# 20. 파괴역학 — 균열선단·취성·계면·성장 (v0.22.0)

사용자 요청은 "크랙 모드와 러프니스, 크랙팁 식들, 소성과 취성 — 실제 현상 설명 가능한
모든 요소" 였다. 그대로 담으면 안 됐다. **근거 등급이 셋으로 갈리기 때문이다.**

| 등급 | 성격 | 처분 |
|---|---|---|
| A | 문헌 폐형해. 결정론 계약에 그대로 맞는다 | §20.1~20.3 으로 담았다 |
| B | 폐형해지만 **시험 피팅 상수**에 종속 | §20.4 로 분리, `confidence` 표시 |
| C | FEM 없이는 안 됨 | **담지 않았다** — 아래에 왜 |

C등급으로 뺀 것 — 임의 형상의 J·구속 Q 모수, 균열 경로 예측, 응집영역 전파. 이것들은
수치해석이 있어야 하고, 근사로 흉내내면 그럴듯한 오답이 된다.

## 20.1 균열선단 장과 소성 (`assess_crack_tip_field`)

**이 서버에 K 가 아예 없었다.** 파괴 쪽은 에너지 기반 폐형해(터널크랙 G_ss · O'Brien ERR ·
BK 혼합모드)만 있어 "선단 응력이 얼마냐", "소성역이 두께에 비해 큰가", "LEFM 을 써도
되는가" 를 답할 수단이 없었다.

    K_I = Y·σ·√(πa)
    σ_ij = K/√(2πr)·f_ij(θ) + T·δ_1iδ_1j + …        Williams 전개 1·2항
    r_p = (1/2π)(K/σ_y)²   ·   2r_p = (1/π)(K/σ_y)²   ·   ρ = a[sec(πσ/2σ_y) − 1]
    δ = (8σ_y a/πE)·ln sec(πσ/2σ_y)                   Dugdale CTOD
    J = (K_I² + K_II²)/E′                              소규모항복
    σ_HRR ∝ r^(−1/(n+1))

**판단 셋을 기록한다.**

**등방 전용을 E100 으로 막았다.** 고전 LEFM 은 등방·균질 가정이라 직교이방 ply 에 쓰면
틀리고 층간은 이종 계면 균열이다. 경고로 두면 적용될 것이 확실하므로 거절한다 — 자유변(F)
을 거절한 것과 같은 판단이다. §20.3 을 가리킨다.

**소성역을 하나로 내지 않는다.** 계수가 정의마다 다르다.

| 정의 | 계수 | 뜻 |
|---|---|---|
| Irwin r_p | 1/2π = 0.1592 | σ_yy(θ=0) = σ_y 가 되는 r |
| Irwin 보정역 | 1/π = 0.3183 | 응력 재분배를 넣은 전체 폭 |
| Dugdale ρ | π/8 = 0.3927 | strip-yield 전체 길이 |

흔히 뭉뚱그려 '소성역' 이라 하는데 셋은 서로 다른 양이다. 평면응력·평면변형도 나란히 낸다
— 전이가 점진적이라 한쪽으로 단정하면 그 자체가 오답이다.

**HRR 의 I_n 을 지어내지 않는다.** I_n 은 수치로 구한 고유값이고 문헌 표에서 온다. 기억으로
적으면 그럴듯한 오답이 되므로, I_n 없이 정확한 것(지수와 두 반지름 사이의 비)만 내고 절대
진폭은 I_n 을 받았을 때만 낸다.

**검증.** Irwin r_p 를 정의로 되돌려 σ_yy = σ_y 확인(실측 300.000000 MPa) · 중앙균열
β = −1.000000 · Dugdale → SSY 가 **2차로 수렴**(허용오차보다 강한 주장) · HRR n=1 지수
0.5 = LEFM · SI↔SI_mm 10자리.

## 20.2 취성 파괴 (`assess_brittle_fracture`)

폴더블 UTG 의 실제 지배 파손이다. 강도가 하나의 값이 아니고, 습도 속에서 균열이 천천히 자란다.

    a_c = (1/π)(K_Ic/Yσ)²    ·    σ_c = K_Ic/(Y√(πa))        정확히 서로 역함수
    P_f = 1 − exp[−(σ/σ₀)^m·(V/V₀)]                          σ=σ₀·V=V₀ 에서 1−1/e
    σ₁/σ₂ = (V₂/V₁)^(1/m)                                    큰 것이 약하다
    da/dt = A(K_I/K_Ic)^n  →  t_f = [a₀^(1−n/2) − a_c^(1−n/2)]/[C(n/2−1)]

**정적 피로 교차 게이트가 이 절의 핵심이다.** 구현 직후 실측에서 드러났다.

| 굽힘반경 | 작용응력 | 즉시 여유 | 10년 허용 | 지배 |
|---|---|---|---|---|
| 2 mm | 560 MPa | 0.95 | 205 MPa | static_fatigue |
| 3 mm | 373 MPa | 1.43 | 205 MPa | static_fatigue |
| 5 mm | 224 MPa | **2.38** | 205 MPa | **static_fatigue** |
| 10 mm | 112 MPa | 4.77 | 205 MPa | instantaneous |

R=5mm 는 즉시 여유 2.38배로 넉넉해 보이는데 응력부식이 지배한다. **즉시강도만 보면 굽힘반경
을 2배 틀린다**(R=5 로 설계했는데 R=10 이 필요하다). `governing_mode`·`_stability_gate` 와
같은 유형의 교차 게이트를 W130 으로 둔다.

**제 주장 하나가 틀렸고 검산이 잡았다.** SCG 적분에 "n ≤ 2 는 발산한다" 고 적었는데 분자와
분모가 함께 0 으로 가는 0/0 이고 극한은 t_f = ln(a_c/a₀)/C 로 **유한하다**(수치적분과
305914.38 s 로 일치). 그대로 뒀으면 n=2 에서 ZeroDivisionError 가 E501 로 샜다.

**폴더블 실전 수치** — K_Ic 0.75 MPa√m·Y=1.1215 에서 R=1mm 면 a_c = 114 nm, R=3mm 면
1.02 µm, R=10mm 면 11.4 µm 다. **a_c ∝ σ⁻²** 이므로 굽힘반경을 절반으로 줄이면 허용 결함은
1/4 이 된다 — 연마·에지 가공 규격이 여기서 나온다.

## 20.3 복합재·계면 균열 (`assess_interface_crack`)

§20.1 이 막아 둔 자리를 받는다.

    G_I = K_I²·√(a₁₁a₂₂/2)·√( √(a₂₂/a₁₁) + (2a₁₂+a₆₆)/(2a₁₁) )     Sih–Paris–Irwin
    ε = (1/2π)·ln[(1−β)/(1+β)]        cosh²(πε) = 1/(1−β²)
    Δψ = ε·ln(ℓ₂/ℓ₁)                 **규약과 무관하게 정확**
    G_R(Δa) = G_c + ΔG_b(1 − exp(−Δa/ℓ_b))                        B등급

**SPI 가 이 절의 핵심이다.** 같은 K 라도 G 가 적층각에 따라 크게 다르다. 등방을 넣으면
**정확히 1/E 로 환원되는 것**(sympy 잔차 0, 수치 13자리)이 식을 옳게 옮겼다는 유일한 독립
확인이다. T300/에폭시 섬유방향 균열은 같은 K 에서 G 가 등방 대비 **4.66배**, ±30 적층은
**10.1배** 다 — 등방 K 식을 쓰면 그만큼 틀린다.

**모드비가 계면 균열의 재료 상수가 아니다.** Dundurs β≠0 이면 선단이 r^(−1/2+iε) 로 진동한다.
그런데 절대 모드비는 **K 정규화 규약에 달려 있다** — 문헌에 cosh² 를 K 정의 안에 넣는 쪽도
있어 같은 기호가 다른 양을 뜻한다. 그래서 규약을 밝혀 적고(β=0 에서 균질 |K|²/Ē 로
환원되는 쪽, 시험으로 고정), **규약과 무관하게 정확한** Δψ = ε·ln(ℓ₂/ℓ₁) 를 중심에 둔다.

| 계면 | β | ε | Δψ (1µm→1mm) |
|---|---|---|---|
| 유리/OCA | +0.0196 | −0.0062 | −2.5° |
| CFRP/수지 | +0.2201 | −0.0712 | **−28.2°** |
| 구리/폴리이미드 | +0.2140 | −0.0692 | −27.4° |

**±θ 계면의 α=β=0 을 '안전' 으로 오독하지 않게 막았다.** 같은 재료의 각도만 다른 계면은
축방향 불일치가 **정말로** 0 이라 Dundurs 가 0 인 것이 맞다. 그런데 '불일치 없음 = 문제
없음' 으로 읽히면 안 된다 — 그 계면의 구동력은 Q̄16 부호 반전에서 오고 그것은 자유단 박리
도구가 본다. 0 을 그대로 내면서 **무엇이 0 인지** 를 적는다.

**두 혼합모드 기준이 엇갈리면 알린다.** 멱법칙과 Benzeggagh–Kenane 은 같은 입력에 다른 답을
줄 수 있고 어느 쪽이 맞는지는 재료마다 시험이 정한다. 하나를 골라 내면 그 선택이 숨는다.

## 20.4 균열성장 (`assess_crack_growth_rate`) — B등급

식의 모양은 확립이지만 **값이 전부 시험 피팅 상수에 종속된다**(C·m·ΔK_th·γ·H). §19.23 의
d0/a0 가 받는 대우를 그대로 한다 — 상수가 없으면 값을 내지 않고, 있으면 모든 블록에
`confidence: requires_fitted_constants` 를 달아 폐형해값과 갈라 보고한다.

    da/dN = C(ΔK)^m        N = [a₀^(1−m/2) − a_f^(1−m/2)]/[C(YΔσ√π)^m(m/2−1)]
    a_th = (1/π)(ΔK_th/YΔσ)²              ΔK_eq = ΔK/(1−R)^(1−γ)
    σ_h(L) = σ₀(L/L₀)^H                   자기아핀 — **지표이고 예측식이 아니다**

**내부 모순 게이트가 이 절의 수확이다.** 구현 직후 실측에서 드러났다 — `da/dN = 0`(문턱
아래)인데 반복수 95868 이 함께 나왔다. Paris 적분식이 ΔK_th 를 **모르는** 식이라 그냥
적분해 버린 것이다. 둘을 같이 읽으면 모순이고 물리적으로는 '자라지 않는다' 가 답이다.
`threshold_conflict` 플래그와 W130 으로 못 박았다 — 적대 검증에서 반복해 나온 "한 응답
안의 두 값이 서로 모순" 유형을 스스로 잡은 셈이다.

**m=2 함정이 또 나왔다.** §20.2 의 느린 균열성장과 **똑같이** 0/0 이다. 한 번 겪었으니
처음부터 로그 가지를 뒀다. `[a₀^(1−p) − a_f^(1−p)]/(p−1)` 꼴은 p=1 에서 로그다 — 같은
모양의 적분이 또 나오면 또 볼 자리다.

**러프니스는 예측하지 않는다.** 파면 거칠기 → 인성의 확립된 폐형해가 없다. 자기아핀 척도
법칙은 **측정한 파면을 되읽는 지표**이므로 인성도 수명도 내지 않고 H 가 가리키는 영역만
낸다. "러프니스로 인성·수명을 예측할 수 없다" 를 W130 으로 분명히 말한다.

**응력-수명과 다른 질문이다.** `estimate_fatigue_life`·`estimate_spectrum_life` 는
Goodman + S-N·Miner 이고 이쪽은 초기 결함을 가정한 손상허용이다. **같은 부품에서 두 답이
자릿수로 갈릴 수 있고 그때는 짧은 쪽이 지배한다** — `model_split` 필드로 낸다.

## 20.5 이 장에서 다시 확인된 것

**같은 모양의 적분은 같은 자리에서 터진다.** `[x^(1−p) − y^(1−p)]/(p−1)` 가 §20.2 와
§20.4 에 각각 나왔고 둘 다 p=1 에서 0/0 이었다. 한 번 겪은 함정을 유형으로 기억해 두면
두 번째는 처음부터 피한다.

**한 응답 안의 두 값이 모순되지 않는지 본다.** 정적 피로 게이트(§20.2)와 문턱-반복수 게이트
(§20.4)가 둘 다 구현 직후 실측에서 드러났다. 적대 검증이 세 라운드에 걸쳐 잡아낸 유형이고,
이제는 만들면서 스스로 찾는다.

**모르는 것은 입력으로 받는다.** HRR 의 I_n(§20.1), 브리징 법칙(§20.3), Paris C·m(§20.4)
— 전부 지어내지 않고 받거나 안 낸다. 지어낸 숫자는 틀린 것보다 나쁘다. 틀린 것은 검산에
걸리지만 지어낸 것은 그럴듯해서 안 걸린다.

# 21. StepForge 형상 연계 — 형상이 아는 것과 모르는 것 (v0.23.0)

사용자 요청은 "StepForge 가 STEP 에서 메시를 짤 수 있으니 특정 위치를 분석할 때 쓰자" 였다.
**전제를 먼저 고쳐야 했다.** StepForge 등록 185종에 응력·변형·해석 도구가 **0개다**. 메시는
짜지만(`remesh_parts`·`mesh_forecast`·`mesh_size_advice`·`part_mesh_map`) 그것은 솔버 준비이고
풀지 않는다. 거기서 응력을 받아올 수 없다.

**그런데 연계는 이미 살아 있었다 — 내가 몰랐다.** 포털 절차 R1(적층 굴곡 수명)이
`bend_profile` 로 형상에서 R·t·w 를 읽어 이 서버에 넘기고 **2026-09-14 부터 실주행** 중이고,
StepForge 의 `stackup_profile` 은 **이 서버의 `laminate` 인자 모양을 인용해서** 만들어졌다.
그러니 할 일은 새 길을 내는 것이 아니라 **끊어진 자리를 메우는 것**이었다.

## 21.1 끊어진 네 군데 (실호출, StepForge main 47cd7a1 · 포트 9520)

| 이 서버가 받는 것 | StepForge 실측 | 성격 |
|---|---|---|
| `laminae[].thickness` | `thickness` | 그대로 통한다 |
| `laminae[].angle_deg` | **없음** | 형상이 알 수 없다 — 섬유각은 공정 스펙이다 |
| `laminae[].material` | `material_name`(실측 null) | 형상에 물성이 없다 |
| `panel {Lx, Ly}` | `{"L1": √area}` | **키도 값도 다르다** — 등가 정사각 한 변 |

앞의 둘은 그쪽이 요청서에 스스로 적어 둔 결손이다. **`panel` 은 아무도 몰랐던 것 같다** —
요청서는 `{"Lx": 70, "Ly": 69}` 를 제안했는데 구현은 `{"L1": √outline.area}` 였다. 그대로
넣으면 `compute_buckling` 은 E100 이고 강도 도구는 GATE-01 경로로 떨어져 `governing_mode`
를 내지 못한다.

**'보수적' 이라고 적을 수 없었다.** 면적 4830 mm² 를 고정해 재 보니 오차 방향이 도구마다
반대였다.

- 좌굴: 등가정사각 N_cr 1445 vs 실제 300×16.1 판 26929 → **18.6배 낮게**(보수적·과설계)
- 순응층 게이트: 참 스팬 16.1 을 69.5 로 4.3배 크게 보니 **"5.82배 과대평가" 경고가 아예
  안 뜬다**(비보수·위험)

한쪽은 과설계고 한쪽은 위험이라 단순 편향보다 나쁘다. 경고 문구와 시험
(`test_aspect_ratio_loss_direction_really_flips`)에 두 방향을 그대로 고정했다.

## 21.2 받거나 거절한다 (`build_laminate_from_geometry`)

형상이 모르는 것이 빠지면 `ready: false` 와 `missing[].where` 를 내고 **반쯤 채운 laminate
를 내보내지 않는다.** 반쯤 채운 입력은 조용히 틀린 답의 출발이고, 그 유형은 GATE-07(문서에
적힌 체인이 실제로는 안 통함)에서 이미 겪었다. 그래서 **만든 laminate 가 실제로 통하는지**
를 시험으로 고정했다(`test_produced_laminate_actually_works`·`test_bend_chain_actually_runs`).

`GEOMETRY_CANNOT_KNOW` 셋 — 적층각, 물성, 그리고 **하중 축**.

**이 도구는 순수하다.** 다른 MCP 를 돌려 부르지 않는다. 물성은 `materials` 인자로 받고
에이전트가 MaterialTwin 에서 가져와 넣는다. 수십 개 도구가 다 그 모양이라(순수·결정론·
네트워크 없음) 여기서 깨면 계약이 무너진다.

## 21.3 하중 축은 기하 순서가 아니다

StepForge 가 `L1 ≥ L2`(넓이 최소 직사각의 두 변) 꼴을 주기로 했을 때 **내 intake 가
`L1→Lx` 를 조용히 매핑하고 있던 것이 드러났다.** 그건 틀렸다 — 그쪽 L1 ≥ L2 는 **기하
순서**이고 이 서버의 `{Lx, Ly}` 는 **하중 순서**다(Nx 가 Lx 축을 따른다).

면적 4830 을 고정하고 Lx·Ly 를 뒤집어 쟀다.

| L1×L2 | Lx=L1 | Lx=L2 | 비 |
|---|---|---|---|
| 70×69 | 1443 | 1402 | 1.03 |
| 100×48.3 | 2948 | 1119 | 2.63 |
| 300×16.1 | 26506 | 6662 | **3.98** |
| 400×12.1 | 46910 | 11749 | 3.99 |

세장 판에서 **최대 4.0배**다(장판 k=4 점근과 맞는다). 순응층 게이트는 `min(a,b)` 라 뒤집어도
같다 — 영향이 좌굴 계열에만 국한되는 것도 시험으로 고정했다. `load_axis`("L1"|"L2")를 받고,
안 주면 긴 변을 Lx 로 두되 **종횡비 숫자와 함께** 경고한다.

## 21.4 판 모양 세 꼴과 전환 구간

그쪽이 "옛 칸의 뜻을 말없이 바꾸지 않는다" 며 `equivalent_square`(= √area, 옛 값)를 한 칸
더 남기기로 했다. 그 결정이 **내 쪽에 함정을 하나 만들었다** — 새 판에서 직사각을 재지 못하면
`{"L1": 긴변, "equivalent_square": √면적}` 이 오는데, 내 `normalize_panel` 은 `L2` 유무만
보고 갈라서 `L1` 하나면 **√면적으로 읽었다.** 300×16.1 판에서 면적을 **18배** 틀리게 본다.

`equivalent_square` 가 있으면 새 모양이라고 갈라 읽는다(`panel_resolution.source` 로 어느
길로 읽었는지 응답에 적는다). 옛 꼴(`L1` 단독)은 `equivalent_square_legacy` 로 표시한다.

**`fill` 도 쓴다.** `outline.fill = area ÷ (L1×L2)` 가 1 보다 작으면 외곽이 직사각에서
멀다는 뜻이고(구멍·둥근 모서리), 이 서버의 판 해석은 전부 직사각 a×b 가정(Navier·Ritz)이라
그만큼 근사다. 0.9 아래면 W130 을 낸다. 없으면 **지어내지 않는다**.

## 21.5 양방향 소비자 계약

그쪽이 `CONSUMERS` 표에 `stackup_profile` 줄을 적어 "이 칸을 말없이 빼면 우리 회귀가
깨진다" 로 만들었다. **한 쪽만 지키면 한 쪽만 안다.** 그래서 이쪽에도 거울을 뒀다 —
`STEPFORGE_FIELDS_READ` 선언과 **실제 조회를 계측 dict 로 맞대는 시험**이다. 선언 밖을
읽기 시작하면(`axis_agreement` 주입으로 실패 확인) "그쪽에 알려라" 가 먼저 걸린다. 선언만
하고 안 읽는 칸도 걸린다(`layers` 가 그렇게 잡혔다).

**두 계약은 다른 집합이다.** 내 쪽은 **만지는 칸**이고 그쪽 표는 **유지해야 하는 칸**이다.
`laminae[].material` 은 내가 만지지만 그쪽이 내지 않으므로 `STEPFORGE_FIELDS_DIAGNOSTIC_ONLY`
로 갈라 뒀다(값 출처 25 · 진단용 1 · 겹침 0). 섞어 두면 "이것도 그쪽이 유지해야 하나" 가
흐려진다.

**원천이 내지 않는 것은 받지 않는다.** 두 자리에서 이 기준을 적용했다.
- `outline.notes` 분기 — 그쪽이 영영 안 낸다고 확인해 제거했다(방어 명목이 없다)
- `laminae[].material` 대안 — 조용히 받고 있었고, 둘 다 다른 값으로 오면 한쪽을 **말없이
  버렸다**. 이 서버의 `panel` 은 모르는 키를 E100 으로 실패시킨다. 같은 자리에서 태도가
  둘이면 안 되므로 값 출처에서 없애고, 무엇이 틀렸는지 말하며 거절한다

## 21.6 이 장에서 다시 확인된 것

**연계를 계획하기 전에 상대 코드를 실측한다.** 사용자 전제(메시 → 응력)와 문서(요청서의
`{Lx, Ly}`)가 둘 다 실제와 달랐다. PLAN 보다 코드가 진실이다.

**상대에게 내 코드의 동작을 말할 때도 코드를 보고 말한다.** 이번에 `geometry_notes` 가
`stackup.notes` 를 올린다고 **거짓으로 말했다** — 올리지 않았다. 그쪽이 그 말을 믿고 설계를
정했다. 기억으로 말한 것이 원인이고, 고친 뒤 기록을 정정했다.

**이번 왕복에서 드러난 내 결함 네 개 전부 상대가 꼼꼼해서 드러났다.** `L1→Lx` 조용한
매핑(4.0배), `L1` 을 √면적으로 오독(18배), notes 거짓 진술, `material` 대안의 조용한 수용.
혼자 보면 넷 다 '동작하는 코드' 로 보였다.

# 22. 전단 좌굴 — 유보를 푼다 (v0.24.0)

§19.18 에 "다항식 기저 다항 Ritz 커널이 들어간 뒤에 착수한다" 고 적어 둔 자리다. 그 커널을
`app/solver/plate_ritz.py` 로 넣었다. `compute_buckling` 이 `loads={"Nx","Ny","Nxy"}` 를
받으면 이 경로로 간다 — 기존 `load_ratio` 경로는 **건드리지 않았다**.

## 22.1 왜 1항으로는 못 푸는가 — 숫자로 확인했다

전단이 하는 일은 `∫∫w,x w,y` 이고 이중사인 기저에서 이 적분은

    ∫₀^a cos(mπx/a) sin(pπx/a) dx = (a/π)·2p/(p²−m²)      (m+p 홀수에서만)
    ∫₀^b sin(nπy/b) cos(qπy/b) dy = (b/π)·2n/(n²−q²)      (n+q 홀수에서만)

이라 **m+p 와 n+q 가 둘 다 홀수**일 때만 살아난다. 단일 모드는 m=p·n=q 라 짝수이고 적분이
0 이다. 실제로 M=N=1 로 풀면 **고유값이 하나도 없다** — 좌굴하지 않는다고 답한다. 유보
기록이 맞았고, 그 성질을 시험으로 고정했다(`test_single_term_cannot_see_shear`).
**두 적분은 서로 전치다.** 같은 꼴로 쓰면 정사각 k_s 가 9.32 대신 7.47 이 된다(실제로 처음
벡터화에서 그렇게 틀렸고, 추측으로 고치지 않고 적분을 다시 유도해서 찾았다).

## 22.2 정식화

    U = ½∫∫[D11 w,xx² + 2D12 w,xx w,yy + D22 w,yy² + 4D16 w,xx w,xy
            + 4D26 w,yy w,xy + 4D66 w,xy²]      → K
    W = ½∫∫[Nx w,x² + Ny w,y² + 2Nxy w,x w,y]   → G
    K A = λ G A,  λ_cr = 최소 양의 λ

K 는 양정이라 Cholesky 로 표준 대칭 문제로 바꿔 `eigh` 하나로 끝낸다(고정 항수·반복 없음 —
결정론). 커플링 항은 전부 `Ix[m,p]·Iy[n,q]` 로 분리되므로 Kronecker 곱으로 조립한다.
**D16/D26 도 같은 규칙으로 들어간다** — 이 경로는 Navier 경로와 달리 비등방을 근사하지 않고
담는다.

## 22.3 검증 — 세 경로

| 경로 | 결과 |
|---|---|
| 문헌 전단 좌굴계수 | 등방 정사각 k_s = **9.3246**(문헌 9.34), a/b=2 → 6.546, a/b=20 → **5.3497**(점근 5.34) |
| 기존 폐형해와 교차 | 순압축을 이 커널로 풀면 Navier `buckling_ncr` 과 **상대차 0**(기준 케이스 값 50.613355903022345 까지) |
| 고전 상호작용식 | `Nx/Nx_cr + (Nxy/Nxy_cr)² = 1` 을 등방에서 **0.07%** 로 맞춤 (Nxy/Nx = 0.25~4) |

**D16/D26 블록에는 문헌값이 없다.** 등방·직교이방 케이스에서는 그 블록이 실행되지도 않으니
"검증되지 않은 채 통과하는 코드" 가 된다. 그래서 계수 벡터를 하나 고정해 **에너지를 직접
수치적분**하고 ½AᵀKA 와 맞댔다. 격자를 2배로 할 때마다 차이가 **정확히 4.00배** 줄어
(2차 수렴) 남은 1e-6 이 적분 오차임을 보였다. 이것이 그 블록의 유일한 검증 경로다.
방향 대칭(Lx↔Ly 를 바꾸고 D 를 전치)도 **1e-15** 로 성립한다.

## 22.4 상계라는 것을 응답에 남긴다

Ritz 는 변위법이라 **상계**다 — 담지 못한 모드가 있으면 판이 실제보다 강해 보인다. 즉 오차가
전부 **비보수** 쪽이다. 그래서 숫자 하나만 내지 않는다.

**① 항수를 종횡비에 비례해 준다.** M=12 는 a/b≤12 에서 0.08% 인데 a/b=20 에서 **+12.5%**,
a/b=40 에서 **+80.6%** 다. 각 변 길이에 1.4 를 곱해 항수를 주고 상한 96 이다(전단 지배 모드
지수가 대체로 0.8·(a/b) 라 a/b≈120 까지 참 모드를 담는다 — a/b=100 에서 모드 80/96 으로
수렴값과 정확히 일치했다).

**② 두 격자로 풀어 수렴 간격을 함께 낸다.** 비등방은 사인 기저가 비틀림 커플링을 잘 못
담아 M=N=64 에서도 값이 움직인다(강비등방 부호비 7.23 → 7.66, 한 단계마다 −0.12%). 문턱
0.1% 는 **실측에서 골랐다** — 등방·직교이방 간격 5e-5~5.7e-5, 비등방 2.5e-3~4.6e-3 이다.
1% 로 두면 수렴하지 않은 것을 "수렴했다" 고 말하게 된다.

**③ 기저 끝을 밀 때만 절단을 경고한다.** 상한이 규칙을 잘랐다는 것만으로 경고하면 거짓
경고가 된다(a/b=100 은 답이 정확한데 상한이 걸린다). 지배 모드가 항수의 90% 를 넘을 때
비로소 담지 못한 모드가 있다는 뜻이다 — a/b=200 에서 모드 94/96 으로 선다.

## 22.5 전단은 **부호가 있다**

D16/D26 이 있으면 +Nxy 와 −Nxy 의 임계값이 다르다. 실측 — 합성 D 로 2.43배, 강비등방
7.66배, 그리고 **실제 [45/−45/45] 탄소 판에서 4.96배**(4.53 대 0.91)다. `critical.multiplier`
만 읽으면 그만큼 비보수다. 그래서 `governing_multiplier`(둘 중 약한 쪽)를 내고 W130 으로
알린다. **1항 경로는 이것을 볼 수조차 없었다** — "굽힘-비틀림 커플링 유의" 경고만 냈다.

압축이 섞여 있으면 `reversed_load_set`(집합 전체 반전 = 인장+반전 전단, 다른 하중 경우)과
`shear_sign_reversed`(압축은 그대로, 전단만 반전)를 갈라 낸다. 순수 전단이면 둘이 같다.

## 22.6 담지 않은 것

**고정단 전단 좌굴.** 이중사인 기저는 단순지지 경계를 만족한다 — 고정단은 고정보 함수 기저가
필요하다. SSSS 가 아니면 **E100 으로 거절한다**(자유변을 거절하는 것과 같은 태도다). 없는
답을 만들지 않는다.

**횡전단(FSDT) 전단 좌굴.** 이 경로는 고전 판이론이다. `R_s` 가 유의하면 그 사실을
`transverse_shear` 블록에 적고 **보정값은 내지 않는다** — 압축만으로 `load_ratio` 경로를
함께 보아 보정 크기를 가늠하라고 지목한다.

## 22.7 이 장에서 다시 확인된 것

**문헌이 닿지 않는 블록은 스스로 검증 경로를 만들어야 한다.** D16/D26 커플링은 문헌 k_s 표가
없어서 등방 시험만으로는 영원히 검증되지 않는다. 에너지 수치적분이 그 답이었고, 수렴 **차수**
(4.00배)까지 보아야 "적분 오차지 정식화 오차가 아니다" 를 말할 수 있다.

**틀린 결과가 나오면 적분을 다시 유도한다.** 벡터화가 7.47 을 냈을 때 계수를 만지는 쪽이
빨라 보였지만, 유도해 보니 두 적분이 전치 관계였다. 숫자를 맞추는 수정은 다른 자리에서
틀린다.

**비용은 재 보고 말한다.** 상한을 올릴지 정하려고 쟀을 때 768 DOF `eigh` 가 8초였다 —
부하 40(32코어)에서 스레드가 서로 밟은 것이고, 스레드 1개로는 45ms 였다. 부하를 비용으로
오해하면 쓸 수 있는 항수를 스스로 깎는다.

## 22.8 게이트를 전단까지 넓힌다 — 거짓이 된 문장 세 개

§22 로 전단을 풀 수 있게 되자 **서버가 하던 말 세 군데가 거짓이 됐다.**

| 자리 | 하던 말 |
|---|---|
| 지배모드 게이트(전단 성분 있음) | "**이 서버는 전단 좌굴을 풀지 못한다**(compute_buckling 은 Nxy 미지원)" |
| 지배모드 게이트(축 둘 다 인장) | "**좌굴 판정 자체가 불가능하다** — 전단 좌굴은 외부 해석으로 확인할 것" |
| 열 구속 반력 | "전단 좌굴을 풀지 못해 판정에서 빠져 있다" (두 자리) |

풀 수 있는데 못 푼다고 말하는 것은 §21 에서 peer 에게 저지른 거짓 진술과 같은 종류다.
그래서 §22 를 끝낸 다음 손질이 아니라 **정확성 결함**으로 처리했다.

**λ 가 곧 배수라 척도를 맞출 일이 없다.** 압축 경로는 `N_cr/|Nx|` 로 환산해야 했는데 Ritz 의
λ 는 "이 하중 집합을 λ 배 하면 좌굴한다" 이므로 Tsai-Wu R 과 **처음부터 같은 물음**에 답한다.

실측 — 150×150, [±45] 0.5mm, Nxy = 20 N/mm.

| | 값 |
|---|---|
| 강도 여유 (Tsai-Wu R) | **7.82배** |
| 전단 좌굴 여유 (λ) | **0.0867배** — 이미 좌굴 |
| 모순 배율 | **90배** |

축이 둘 다 인장인 PC2-03 자리(10, 10, 60)는 강도 2.39배 vs 좌굴 0.0398배로 **60배**다.
열 구속 쪽은 [30/60/60/30] ΔT=100K 에서 축만 보면 ΔT_cr = 1.01 K 인데 **전단을 넣으면
0.75 K**(1.35배 비보수)이고, 축이 둘 다 인장인 PC2-02 자리는 아예 숫자가 없던 데서
ΔT_cr ≈ 1.6 K 가 나왔다.

**부호 규약에서 한 번 틀렸고 실측으로 걸렸다.** 이 서버의 `loads.N` 과 열 구속 반력은 역학
관례로 **압축이 음수**인데 Ritz 커널은 `compute_buckling` 을 따라 **압축이 양수**다. 그대로
넘겨서 압축을 인장으로 읽었고, 축 압축이 지배하는 경우에 고유값을 아예 못 찾았다(경우 B 가
`None` 이었다). 그래서 **미세 전단을 섞으면 폐형해와 같아야 한다** 를 시험으로 박았다 —
`Nxy = 1e-4` 에서 상대차 5.07e-13 이고, 차이가 **Nxy² 로** 줄어든다(10배마다 100배).
부호가 틀리거나 커플링이 깨지면 이 척도가 먼저 어긋난다.

`swap_xy` 경로에서도 하나 더 걸렸다 — 그 경로는 Navier 를 위해 `d_use` 를 **전치**해 두는데
Ritz 는 `lx·ly` 와 하중을 그대로 받으므로 전치 전 D 를 써야 한다.

## 22.9 다항 커널의 항수 규칙 — 유효 종횡비 × 긴 변 구속 (0.30.1)

**결함 둘.** §25 를 재다가 찾았고 §22 부터 있었다(§25.9 에 적어 둔 것).

1. 긴 방향 항수를 기하 종횡비(`ceil(1.4·a/b)`)로만 늘렸다. 임계 반파 수는 **유효 종횡비**
   `(a/b)·(D22/D11)^¼` 를 따르고, 긴 변이 고정이면 반파장이 짧아 더 많다. 그래서 직교이방이거나
   긴 변이 고정인 긴 판에서는 임계 모드가 기저 밖에 있었다. Ritz 는 상계라 높게(비보수) 나온다.
2. 두 격자가 긴 방향 항수를 **같이** 썼다(a/b > 13 이면 둘 다 `ceil(1.4·a/b)`). 간격은 짧은
   방향만 쟀고, 위의 값에 `converged: true` 가 함께 나왔다.

| 판(1축 압축) | 옛 조밀 격자 | 옛 값 | 정해 | 차 |
|---|---|---|---|---|
| D22/D11 = 30, SSSS, a/b = 16 | [23, 18] | 189.342 | 133.808 (Navier) | **+41.5 %** |
| 같은 재료, 긴 변 고정(SS-CC), a/b = 16 | [23, 18] | 788.80 | 276.901 (Lévy) | **+184.9 %** |
| 같은 재료, 긴 변 고정, a/b = 24 | [34, 18] | 810.04 | 276.887 (Lévy) | **+192.6 %** |

**고친 것.**

- `term_counts(a, b, base, Dm, basis)` — 방향마다 `max(기하 종횡비, 유효 종횡비)` 에 **그 방향에
  나란한 변 쌍**의 계수(`BASIS_WAVES` — 단순 1, 한쪽 고정 1.25, 양쪽 고정 1.5)를 곱하고 항수
  비율을 `1.4·base/12` 로 둔다. 계수는 등방 긴 띠의 반파장(양변 단순 b, 한 변 고정 0.79b, 양변
  고정 0.66b — 좌굴 계수 4.00 · 5.41 · 6.97 의 자리)의 역수를 내림한 것이다.
- 조밀 격자가 **어느 방향이든** 거친 격자의 1.5배다 — 간격이 긴 방향의 비수렴도 잰다.
- 항수는 기하 규칙보다 **줄지 않는다.** 고친 기저가 고치기 전 기저를 품으므로 값은 내려가기만
  한다(시험이 등방 · 직교이방 · 비등방 × 기저 둘 × 판 여섯으로 못박는다).
- 3MN 결합 FSDT 의 격자 배분(`fsdt_term_counts`) — 자유도 상한(2400)이 걸리면 긴 방향에
  `ceil(1.25·유효 종횡비)` 를 남기고 나머지를 짧은 방향에 준다. 거친 격자는 조밀 격자에 품기게
  잡는다(짧은 방향 2/3). 두 변을 같은 비율로 줄이던 규칙은 긴 방향이 먼저 모자라 모드를
  놓쳤다 — [60/−60/60] a/b = 36 압축 +3.6 %, [75/−75/75] +18.4 % (같은 예산에서 가장 낮은 값
  대비). 1.25 는 스캔(각적층 ±15 ~ ±75 다섯과 준등방 × a/b 24 ~ 100 × 압축 · 전단)으로 골랐다 —
  1.1 은 그 모드를 놓쳐 최악 +0.73 %, 1.4 는 짧은 방향이 굶어 +1.37 %, 1.15 ~ 1.25 는 +0.52 %
  안이다. `truncated` 는 이제 "자유도 상한이 조밀 격자를 줄였다" 는 뜻이다.
- 상한 W130 문구가 유효 종횡비 × 긴 변 구속 계수로 말한다.

**검증 — 상한(96) 안에서는 정해와 맞는다.**
- 4변 단순지지 압축은 Navier 정해와 반파 지수가 96 이하인 동안 같다(등방 a/b = 100 에서
  +1.7e-3 — 모드가 기저 끝, a/b = 120 에서 +5.1e-2 — 상한 밖).
- 한 축이 단순지지인 판은 Lévy 정해와 곱(유효 종횡비 × 계수)이 96 이하일 때 최대 +3.4e-4 다
  (등방 SS-CC +2.4e-4 · 곱 96 에서 +3.4e-4, 등방 SS-CS +1.0e-4, D22/D11 = 30 과
  [[2,1,0],[1,10,0],[0,0,1.2]] 두 직교이방 SS-CC +1.2e-4 · +2.0e-4). 곱 110 에서는 +2 ~ 3.5 %
  로 벌어진다 — 상한 W130 이 그 자리를 알린다.
- 전단은 지배 지수가 곱의 0.8(등방) ~ 0.94(직교이방)배라 상한이 더 늦게 걸린다 — 등방 SSSS 가
  a/b = 100 까지 더 큰 격자 대비 3.3e-6 안이다.

**전후 비교(1044건).** 451건이 그대로, 593건이 바뀌었다.

| 바뀐 것 | 건수 | 방향 |
|---|---|---|
| `critical.multiplier` | 538 | **오른 것 0** — 최대 −65.8 %(0° 판 200×4800 `Ny` CCSS) |
| `convergence.converged` | 100 | false → true 96 · true → false 4 |
| `convergence.truncated` | 81 | false → true |
| FSDT 정확값(대각) | 136 | 오른 것 0 — 최대 −31.0 % |
| FSDT 정확값(결합) | 34 | 오른 것 0 — 최대 −0.15 % |
| FSDT 지시값(고정 · 혼합 경계) | 850 | **오른 것 9** — 아래 |

- `converged` true → false 넷은 [45/−45/45] 긴 판의 압축 + 전단이다. 두 격자가 긴 방향을 같이
  쓰던 때의 간격 8.0 ~ 8.3e-4 가 긴 방향까지 재자 1.04 ~ 1.84e-3 이 됐고, 값은 그사이 3.6 ~ 4.7 %
  내려갔다. **전에 수렴했다고 한 것이 틀렸던 것이다.**
- 샌드위치 SSSS 의 FSDT 정확값 열하나가 true → false 다. 간격이 0 ~ 2.1e-4 에서 4.2e-3 ~ 0.30
  이 됐고 값은 0.4 ~ 23 % 내려갔다(200×4800 `Ny` 320.97 → 246.92). 무른 코어는 반파가 더 짧아
  지배 모드가 새 조밀 격자의 끝에 닿는다 — 항수 규칙이 CPT 의 반파만 보기 때문이고, 그 W130 은
  FSDT 블록 표지 커밋에서 올린다.
- **지시값 아홉이 올랐다(최대 +154 %).** 고정 · 혼합 경계의 FSDT 는 지배 **기저 번호**에 걸린
  강성비라 항수가 바뀌면 번호가 바뀌어 크게 흔들린다. 샌드위치 4800×200 전단 — SSSS 정확값
  278.4 인데 SSCC 지시값이 361 → 919, CCSS 가 651 → 219 다. 고정 경계는 단순지지보다 약할 수
  없으므로 CCSS 의 219 는 틀린 값이고, 옛 651 은 2배 넘게 비보수였을 것이다. 이 경로는 §26 에서
  풀이로 바꾼다 — 그 전에는 내보내지 않는다.

**비용.** 조밀 격자가 커진 만큼 느려졌다 — 1044건 합 110.9 s → 444.2 s, 중앙값 0.035 → 0.053 s,
99 % 0.94 → 3.77 s, 최대 4.94 → 8.43 s([45/−45/45] 7200×200 압축 + 전단). 결합 FSDT 는 상한에서
한 번 푸는 데 1.5 ~ 2.3 s 다(커널 주석의 "0.3초쯤" 은 틀린 숫자였다). `COMPUTE_TIMEOUT_S`(10 s)는
이 경로에 걸려 있지 않다.

**시험.** 새 시험 6개(매개변수 포함 10건) — Navier 정해(D22/D11 = 30, a/b = 16), Lévy 정해(긴
변 고정, a/b = 16 · 24), 항수 규칙의 숫자, 기하 규칙 아래로 줄지 않음(적층 넷), 조밀 격자가 긴
방향도 큼, 결합 격자의 배분. 고친 것 둘 — 결합 격자 상한 시험을 새 서명으로(거친 격자가 조밀
격자에 품기는지까지), 형상 연계 시험의 항수(27 → 거친 27 · 조밀 40). 직전 커밋으로 돌리면 새
시험과 고친 결합 격자 시험 11건이 전부 실패한다.

## 22.10 인장이 섞인 하중 — 거친 격자가 한 부호를 담지 못한다

**압축에 전단을 조금 섞으면 도구가 죽었다.** 등방 200×200 SSSS 에 `loads={"Nx": 100, "Nxy": 7}`
을 주면 `E501 "내부 오류가 발생했습니다: TypeError"` 다. 다항 경로를 들인 v0.24.0(§22)부터
있던 결함이고 배포된 0.29.1 에도 있다. 같은 커널을 쓰는 강도 도구의 좌굴 관문(§22.8)과 열 구속
반력 좌굴도 함께 죽었다.

| 판(mm) | 경계 | E501 이던 `Nxy/Nx` |
|---|---|---|
| 200×200 | SSSS · CSCS | 7 · 8 · 9 % |
| 200×200 | CCCC | 6 · 7 · 8 · 9 % |
| 500×200 (하중 방향으로 길다) | SSSS · CCCC · CSCS | 3 % |
| 200×500 (하중과 직각으로 길다) | SSSS · CSCS | 20 % |
| 200×500 | CCCC | 15 · 20 % |

물은 비는 1 ~ 10 · 12 · 15 · 20 · 30 · 50 % 이고 `Nx` 는 ±100 N/mm 다. **적층 다섯 종(등방,
0°·30° 한 방향, [45/−45/0/90]s, [45/−45/45])이 전부 같은 띠에서 죽었고**, 압축(`Nx` = +100)과
인장(`Nx` = −100)도 같은 띠다. 강도 관문(`recover_ply_stresses`, SSSS)은 같은 판·같은 비에서
죽었고, 열 구속 반력은 30° 한 방향 판 1600×200 · ΔT = 50 K 이 죽었다. 이렇게 만든 1722건
가운데 211건이 E501 이었다.

### 까닭

다항 Ritz 는 두 격자([12,12]·[18,18])로 풀어 **부호마다** 두 값의 차를 잰다(§22.4). 주어진
하중의 가지(`positive`)와 하중 집합 전체를 뒤집은 가지(`negative`)다. 압축에 전단을 조금 섞으면
뒤집은 가지는 **인장 + 반전 전단**, 인장이 지배하는 다른 하중 경우다. 인장은 좌굴 주름을 짧게
만든다 — 주압축 p 와 직교 인장 q 가 걸리면 주름의 반파 길이가 인장 방향 판 길이의 약
1/√(2q/p + 1) 이다. 그래서 조밀 격자에는 그 주름이 들어가는데 거친 격자에는 들어가지 않는 띠가
생긴다. 코드는 거친 값이 늘 있다고 보고 `c["multiplier"]` 를 읽었다 — `None["multiplier"]` 다.

**띠가 적층과 무관한 까닭.** `K` 가 정부호이면 `K A = λ G A` 의 양의 고유값 개수는 `G` 의 양의
고유값 개수와 같다. Cholesky 로 바꾼 `L⁻¹ G L⁻ᵀ` 가 `G` 와 합동이기 때문이다(실베스터 관성
법칙). 가지가 **있느냐**는 하중·판 모양·기저가 정하고 굽힘 강성은 정하지 않는다. 조밀 격자에
뒤집은 가지가 생기기 시작하는 전단 비를 이분법으로 찾으면 등방과 비등방(D16 ≠ 0)이 1e-8 안에서
같다(정사각 SSSS 6.14255 %, CCCC 5.96911 %).

**둘째 결함 — 수렴을 엉뚱한 가지로 말했다.** 커널 꼭대기의 `convergence_gap` 은 두 가지 중
나쁜 쪽이고, 도구는 그것을 `convergence.gap` 에 그대로 실어 `critical.multiplier` 의 수렴처럼
말했다. 등방 200×200 SSSS 에 전단 10 % 를 섞으면 critical 0.505217 은 두 격자가 1.0e-7 로
같은데 응답은 "항수를 늘릴 때 값이 아직 327.42% 움직인다 — 수렴하지 않았다" 였다. 327% 는 묻지도
않은 뒤집은 가지(배수 5327.91)의 것이다. 강도 관문도 같다 — 0° 한 방향 판 200×200
`N = [−100, 0, 10]` 에서 수렴한 좌굴 여유 0.274987 에 "330.83% 움직인다" 가 붙었다. 1044건
묶음(§22.11)에서 이 까닭 하나로 `converged: false` 였던 응답이 103건이다. 그 103건의 critical
간격은 최대 9.6e-4 다.

### 고친 것

**커널** — 거친 격자가 담지 못한 가지는 `multiplier_coarse: null`, `convergence_gap: 1.0` 이다
(`buckling_multiplier`·`basis_multiplier`). 3MN 결합 FSDT(`fsdt_coupled_multiplier`)도 같은
약속이다. 조밀 격자에 없으면 전처럼 `None`, 거친 격자에만 없으면 1.0 이다.

**왜 1.0 인가.**
- `inf` 는 JSON 에 실을 수 없다 — 응답의 NaN/Inf 방어선(`contains_nan_inf`)이 답 전체를 E403
  으로 바꾼다.
- `null` 이면 간격을 문턱과 견주는 자리(`gap <= 1e-3`)가 전부 깨진다.
- 0 은 수렴했다는 말이 된다. 간격이 1 을 넘으면 두 값이 두 배 넘게 다르다는 뜻이라 "상한일 뿐"
  이상을 말하지 않는다.
- **1.0 은 표지이지 상한이 아니다.** 거친 격자가 겨우 담으면 잰 간격은 더 크다(같은 판 10 % 의
  뒤집은 가지 3.27). 그래서 "못 쟀다" 는 `multiplier_coarse: null` 과 W130 문구로 가른다.

**커널 꼭대기의 `convergence_gap`·`converged` 는 그대로 두 가지 중 나쁜 쪽이다.** "이 풀이가
통째로 수렴했느냐" 를 묻는 자리에는 그것이 맞다. 대신 docstring 에 "한 가지만 보고하는 자리는
그 가지의 간격을 읽을 것" 을 적고 도구가 그렇게 읽게 했다.

**도구 — 보고하는 배수마다 그 가지의 수렴을 말한다.**
- `convergence.gap`·`converged` 는 `critical.multiplier` 의 것이다(`meaning` 에 적었다).
- `reversed_load_set.convergence_gap` 을 새로 싣는다. `shear_sign_reversed.convergence_gap` 은
  전부터 있었다.
- W130 을 값마다 그 칸에 단다. 못 잰 것은 "거친 격자[12, 12]가 … 좌굴 모드를 **아예 담지
  못했다** … 이 값은 상한으로만 볼 것", 잰 것은 "아직 x% 움직인다" 다. 필드는
  `convergence.gap`·`reversed_load_set.convergence_gap`·`shear_sign_reversed.convergence_gap` 이다.
- FSDT 블록(`transverse_shear_fsdt`)의 `converged`·`convergence_gap` 도 주어진 부호의 것이다.
- 강도 관문·열 구속 블록(`_ritz_shear_block`)은 주어진 부호만 보고하므로 그 가지의 간격을 싣는다.
  `multiplier_shear_reversed` 가 수렴하지 않았거나 못 쟀으면 그것도 W130 으로 알린다 — 전에는
  그 값의 수렴을 한 번도 말하지 않았다.

| 하중 (등방 200×200 SSSS) | 옛 답 | 새 답 |
|---|---|---|
| `Nx` 100 · `Nxy` 5 | 0.505904, 간격 2.5e-8 | 같다(`reversed_load_set: null`) |
| `Nx` 100 · `Nxy` 7 | **E501** | 0.505684, 간격 4.9e-8 · 뒤집은 가지 32411.8 은 간격 1.0 + W130 "아예 담지 못했다" |
| `Nx` 100 · `Nxy` 10 | 0.505217 + **"327.42% 움직인다, 수렴하지 않았다"** | 같은 값, 간격 1.0e-7 · 327.42% 는 `reversed_load_set.convergence_gap` 의 W130 으로 |
| `Nx` −100 · `Nxy` 7 | **E501** | 32411.8, 간격 1.0 + W130 — 이번에는 **물은 값**이 못 잰 쪽이다 |

### 전후 비교

1044건 묶음(§22.11)을 고치기 전후로 받아 **구조로** 견줬다. 허용한 변화만 있는지 `assert` 로
못박았다 — `convergence.meaning` 문구, 간격이 **줄어드는** 것(그 가지의 것으로), `converged` 가
false → true 로만 바뀌는 것, 새 칸 `reversed_load_set.convergence_gap`, 수렴 경고의 자리 옮김,
E501 → 답. 배수·모드·`governing_multiplier` 를 비롯한 다른 칸은 하나도 바뀌지 않았다. 위의 띠
묶음 1722건(좌굴 1350 = 적층 5 × 판 3 × 경계 3 × 부호 2 × 비 15, 강도 관문 360, 열 구속 12)도
HEAD 와 같은 방법으로 견줬다.

| 바뀐 것 | 1044건 | 띠 1722건 |
|---|---|---|
| E501 → 답 | 1 (열 구속, 30° 1600×200) | 211 |
| `convergence.converged` false → true | 103 | 153 |
| `transverse_shear_fsdt.converged` false → true | 4 | 31 |
| 관문 `governing_mode.buckling.converged` false → true | 0 | 17 |
| 관문 FSDT `converged` false → true | 0 | 15 |

1044건의 수렴 경고(W130)는 `convergence.gap` 395건이 `convergence.gap` 292 ·
`reversed_load_set.convergence_gap` 276 · `shear_sign_reversed.convergence_gap` 93 이 됐다.
줄어든 103건은 critical 이 수렴했는데 뒤집은 가지 때문에 붙어 있던 것이고, 전부
`reversed_load_set.convergence_gap` 으로 옮겨 갔다(6건은 `shear_sign_reversed` 에도). 옛 꼭대기
간격이 그 뒤집은 가지의 간격과 같다는 것까지 103건마다 확인했다. `shear_sign_reversed` 93건은
**전에는 경고로 말하지 않던** 비수렴이다.

### 남긴 것

- **인장이 지배하는 하중의 "고유값 없음".** 띠 묶음에서 E100 으로 끝난 290건(고치기 전후로
  같다)은 인장 + 작은 전단에서 조밀 격자에도 주름이 들어가지 않은 경우다. 문구는 "전부 인장이면
  좌굴하지 않습니다" 인데 주압축이 있으면 판은 좌굴한다 — 기저가 담지 못했을 뿐이다. 강도
  관문은 같은 경우에 좌굴 판정을 **조용히** 뺀다. 아래 「둘째」 에서 고쳤다.
- FSDT 블록의 `multiplier_shear_reversed` 에는 아직 수렴 표지가 없고, FSDT 의 기저 끝·잘림
  표지는 경고로 올라오지 않는다.
- `convergence.gap` 의 비수렴 W130 은 "D16/D26 이 크면 … 느리게 수렴한다" 고 까닭을 짚는데
  D16 = 0 인 판에서도 같은 문구가 뜬다. 문구만의 문제라 남겼다.

### 시험

19건(매개변수 포함). 커널 — 세 기저(사인·고정·혼합)에서 못 담은 가지의 약속, 하중을 통째로
뒤집으면 두 가지가 자리만 바꾸는 것, 조밀 격자에도 없으면 전처럼 `None` 인 것, 잰 간격은 1.0 을
넘을 수 있다는 것, 결합 FSDT 의 같은 약속(같은 w 격자의 고전 값보다 작다는 것까지). 도구 — 띠
여섯 자리(정사각 SSSS 7·9 %, CCCC 6 %, CSCS 8 %, 하중 방향으로 긴 판 3 %, 가로로 긴 판 20 %),
10 % 의 327.42% 가 제자리로 옮겨 간 것, 인장 + 7 % 에서 물은 값이 못 잰 쪽인 것, 비등방 결합
FSDT 블록, 강도 관문 7 · 10 % 와 30° 큰 판, 열 구속. **옛 코드로 돌리면 17건이 실패한다**
(나머지 2건은 옛 코드도 지키던 성질이다).

### 둘째 — 기저가 담지 못한 것을 "좌굴 없음" 으로 읽지 않는다

띠 묶음에서 E100 으로 끝난 290건은 전부 인장(`Nx` = −100) + 작은 전단이다. 조밀 격자에도
주름이 들어가지 않아 고유값이 없는데, 두 자리가 그것을 "좌굴하지 않는다" 로 읽었다.

- `compute_buckling` — E100 "이 하중 집합에서는 좌굴 고유값이 없습니다 — 전부 인장이면 좌굴하지
  않습니다". 30° 한 방향 판 2000×2000 에 인장 300 + 전단 15 N/mm 를 주면 이 답인데, 같은 판의
  [36,36] · [48,48] 격자 배수는 65.13 · 65.12 다. 판은 좌굴한다.
- 강도 관문 — 같은 경우에 좌굴 판정을 **말없이** 뺐다(`governing_mode` 없음, 경고 없음).

**인장이 지배하면 주름이 짧다.** 주압축 p 에 직교 인장 q 가 걸린 띠는 인장 방향으로 반파 하나,
압축 방향으로 그보다 √(2q/p + 1) 배 촘촘한 주름으로 좌굴한다(등방 띠에서 κ₁² = κ₂²(1 + 2q/p)
로 최소). 위 하중은 q/p = 402 라 반파가 인장 방향 판 길이의 1/28 이고, 한 방향 18항인 기저에는
들어가지 않는다.

**엄밀한 하한.** 기하 강성 `wᵀG(N)w = ∫∇wᵀN∇w` 는 N 에 선형이다. N 을 주압축 몫 `p·e_c e_cᵀ` 와
인장 몫 `−q·e_t e_tᵀ` 로 나누면 인장 몫은 `wᵀGw` 를 깎기만 하고, 강성 `K` 는 하중과 무관하다.
그래서 어느 w 에서든 레일리 몫이 커지고 최솟값도 커진다 — `λ(N) ≥ λ(주압축만)`. 같은 기저
안에서도 성립하고, 하중이 처짐에만 일을 하므로 횡전단(FSDT)이 들어가도 같다. 압축 양수 텐서 C
에 대해 `e_c e_cᵀ = (C + q·I)/(2·rad)` 라 주압축만의 성분이 닫힌 꼴이다 — `k(cx + q)`,
`k(cy + q)`, `k·cxy`, `k = p/(2·rad)`.

하한은 매우 보수적이다(`Nx` −1, `Nxy` s, a/b = 1, SSSS. 참값은 [48,48] 격자).

| 적층 · s | q/p | 하한 | 참값 | 참값/하한 |
|---|---|---|---|---|
| 등방 · 0.05 | 402 | 15823.6 | 6.39549e6 | 404 |
| 등방 · 0.10 | 102 | 3979.99 | 414428 | 104 |
| 등방 · 0.30 | 13.0 | 469.515 | 7145.31 | 15.2 |
| 30° 한 방향(2000×2000, `Nx` −300 N/mm) · 0.05 | 402 | 0.2436 | 65.117 | 267 |
| 같은 판 · 0.10 | 102 | 0.06404 | 5.2564 | 82.1 |
| 같은 판 · 0.30 | 13.0 | 0.009121 | 0.17577 | 19.3 |

참값은 하한의 대략 (1 + q/p) 배다. 그 어림은 등방에서 −0.3 ~ −7.8 % 로 맞지만 30° 판에서
+51 % ~ −27 % 라 코드와 문구에는 쓰지 않는다 — 말하는 것은 하한뿐이다.

**고친 것.**

1. **E100 문구를 가른다.** 주압축이 있는데(`p > 1e-9·max|N|`) 고유값이 없으면 "이 하중
   집합에는 압축 주방향이 있지만 다항 Ritz 기저[18, 18]가 좌굴 고유값을 담지 못했습니다 — 직교
   인장이 주압축의 402배라 좌굴 주름의 반파 길이가 인장 방향 판 길이의 약 1/28 로 짧다 …
   **좌굴하지 않는다는 뜻이 아니다**" 다. 주압축이 없으면(2축 인장, 주값이 정확히 0 인 인장 +
   전단) 전과 같다. 코드는 E100 그대로다 — 카탈로그에 더 맞는 코드가 없고, 새 코드는 공개
   표면을 바꾼다.
2. **관문은 하한으로 판정한다.** 하한을 제 수렴 간격만큼 깎아도 강도 여유 이상이면
   (`floor·(1 − gap) ≥ R`) 좌굴은 지배할 수 없으므로 조용히 있는다. 아니면 W130
   `governing_mode` 로 "좌굴 판정에서 빠져 있다" 를 주름 설명과 하한의 값과 함께 알린다.
   - 늘 알리지 않는 까닭 — 흔한 무해한 하중(0° 판 200×200 에 인장 100 + 전단 5)은 하한만으로
     강도 지배가 증명된다. 늘 알리면 그런 응답이 `ok` 에서 `warning` 이 된다.
   - 수렴 문턱(1e-3)을 그대로 요구하지 않은 까닭 — 준등방 판은 하한의 간격이 1.2e-3 에 머물러,
     하한이 강도 여유의 500 배가 넘어도 경고를 받았다.
3. **지배값 후보의 `elif`(잠재 결함).** 뒤집은 전단 부호의 고유값을 기저가 담지 못하면 하중
   전체를 뒤집은 값(`reversed_load_set`)을 부호 후보로 넣었다. 순수 전단에서만 맞다 — 축 하중이
   섞이면 압축↔인장이 바뀐 다른 하중 경우다. 두 부호의 문턱이 1e-8 안에서 같아 실제로는 거의
   닿지 않지만, 꾸며 보면 등방 판에 "전단 방향에 따라 임계값이 756배 갈린다(D16/D26 굽힘-비틀림
   커플링)" 가 떴다. 순수 전단으로 좁혔다.

**관문 실측.** 인장 + 전단 440건(0° · 30° 한 방향, 준등방 둘[층 0.25 · 0.02 mm], [45/−45/45] ×
판 200×200 · 500×200 · 200×500 · 2000×2000 × 인장 100 · 300 N/mm × 전단 1 ~ 30 %)에서 기저가 담은
것이 210건, 담지 못한 것이 230건이다. 고치기 전에는 230건이 전부 조용했다. 이제 146건은 하한으로
강도 지배가 증명되어 조용하고 84건이 W130 이다. 큰 격자로 가려 본 예는 아래와 같다.

| 적층 · 판 · `N` (N/mm) | 하한 | 참값([36] ~ [60]) | 강도 여유 | 지배 |
|---|---|---|---|---|
| 준등방 0.02 mm 층 · 2000×2000 · [300, 0, 18] | 0.00022 | 0.03346 | 0.239 | **좌굴(7배)** — 고치기 전에는 말이 없었다 |
| 준등방 0.02 mm 층 · 2000×2000 · [300, 0, 9] | 0.00088 | 0.539 | 0.239 | 강도 |
| 0° 2 mm · 2000×2000 · [300, 0, 18] | 0.108 | 8.679 | 7.97 | 강도(9 % 차) |
| 준등방 0.25 mm 층 · 2000×2000 · [300, 0, 18] | 0.429 | 65.36 | 2.98 | 강도 |

경고는 하한만큼 보수적이다. 띠 묶음에서 새로 경고를 받은 다섯 건(0° 판 200×500, 전단 8 ~
15 %)은 하한 5.1 ~ 17.6 배가 강도 여유 11 ~ 19 배에 못 미쳐 가를 수 없는 경우인데, 큰 격자로
풀면 강도가 지배한다(전단 8 % 831 배, 15 % 74.9 배).

**전후 비교.** 1044건은 바이트까지 같다(인장 지배 하중이 없다). 띠 1722건은 E100 문구 290건과
관문 경고 5건(`ok` → `warning`)만 바뀌었고 나머지 1427건은 같다 — 허용한 변화만 있는지 `assert`
로 못박았다.

**남긴 것.**
- E100 문구에 하한 값을 싣지 않았다. 도구 하나에서 풀이를 한 번 더 돌아야 하고, 하한은 위 표처럼
  15 ~ 400 배 보수적이라 판정에 쓰기에는 관문 쪽이 맞다.
- 하중을 보고 항수를 늘리면(√(2q/p + 1) 배) 주름을 담을 수 있다. q/p = 402 면 한 방향 28 반파라
  항수가 두세 배가 된다 — 비용 때문에 권고로 남긴다.
- E100 은 "입력 스키마가 유효하지 않습니다" 로 시작한다. 이 경우에 맞는 코드가 카탈로그에 없다.

**시험.** 12건 — 하한 부등식(등방 · 비등방 × 하중 4종, 사인 · 고정 기저 둘 다), E100 두 문구
(인장 지배와 2축 인장 · 주값 0), 막처럼 얇은 판에서 관문이 하한과 함께 말하는 것(참값 0.0335 <
강도 0.239), 무해한 하중의 침묵, 전체 반전 후보. 직전 커밋으로 돌리면 3건이 실패한다(나머지
9건 — 부등식과 침묵 — 은 그 코드도 지키던 성질이다).

## 22.11 하중의 크기가 답을 바꾸고 있었다 — 고유값 0 판정

배수 λ 는 "이 하중 집합을 λ 배 하면 좌굴한다" 이다. 하중을 s 배 하면 λ 는 1/s 배가 되고
**λ·s 는 변하지 않아야 한다.** 변하고 있었다.

| 입력 | 옛 답 | 참 |
|---|---|---|
| 등방 200×200, 순수 전단 `Nxy` = 3e-11 ~ 1e12 N/mm | λ·Nxy = 117.9874 | 같다 |
| 같은 판, `Nxy` = 1e-11 · 1e-12 · 1e-15 | **E100** "이 하중 집합에서는 좌굴 고유값이 없습니다 — 전부 인장이면 좌굴하지 않습니다" | 117.9874 |
| [45/−45/45] 300×200, `Nxy` = 1e-12 | **E100** (같은 문장) | 87.9658 · FSDT 76.4170 |
| 3MN 결합 FSDT 커널, **순수 인장** `Nx` = −1e6 | **배수 2.98e12 · 수렴 간격 24%** | 고유값이 없다 |
| 같은 자리, `Nx` = −1e9 | **배수 2.50e9 · 수렴 간격 15%** | 고유값이 없다 |

(아래 두 줄은 30° 한 방향 판의 D 에 a/b = 4, A55·b²/D11 = 1e3 이다. 같은 판을 압축하면 임계
배수가 738 이므로 1e6 은 임계의 천 배가 넘는다. 1e5 이하에서는 옛 커널도 `None` 을 냈다.)

**까닭은 하나다.** 풀이는 `K A = λ G A` 를 `μ = 1/λ` 의 표준 문제로 바꿔 풀고, 하중이 일을
하지 않는 모드(`μ = 0`)를 `|μ| > 1e-13` 으로 걸러냈다. 그런데 **`μ` 는 하중에 비례한다.**
절대값 바닥은 하중의 크기에 따라 다른 것을 걸러낸다.

- **작은 쪽** — 참 고유값이 바닥 아래로 내려간다. **배수가 1e13 을 넘는 답은 전부 "고유값
  없음" 이 됐고**, 도구는 좌굴하는 판에 "좌굴하지 않습니다" 라고 답했다.
- **큰 쪽** — 영공간의 잡음이 바닥을 넘는다. 3MN 결합 풀이(§23.4)는 하중이 처짐에만 일을
  하므로 회전 2MN 개의 고유값이 구조적으로 0 이고, 수치로는 `max|μ|` 의 1e-16 배쯤 되는
  잡음이다. 하중이 임계의 천 배쯤 되면 그 잡음이 1e-13 을 넘어 **고유값 행세를 한다** —
  좌굴할 수 없는 순수 인장에서 배수와 "수렴 간격" 까지 갖춘 답이 나온 까닭이다.

### 고친 것

`|μ| > 1e-10·max|μ|` — 바닥을 스펙트럼에 견준다(`RITZ_EIG_REL_FLOOR`, `_signed_modes`).
하중을 s 배 하면 스펙트럼 전체가 s 배가 되므로 바닥도 함께 움직인다. 하중이 전부 0 이면
`μ` 도 전부 0 이라 어느 가지도 없다. 상수의 이름을 바꿔서 절대값으로 쓰던 자리가 남지 않게
했다(커널 세 곳, 시험 두 곳).

**1e-10 은 실측으로 골랐다.** 견주는 대상은 전부 `max|μ|` 에 대한 비율이다.

| 무엇을 | 비율 |
|---|---|
| 영공간 잡음 — 결합 FSDT 96건(등방·30° × a/b 1·8·36 × A55·b²/D11 10 ~ 1e9 × 하중 4종) | 7.5e-17 ~ **8.0e-16** |
| 같은 잡음 — 전단 벌점을 1e16 까지 올려서 | 최대 6.5e-16 |
| 기저가 담은 반대 부호 가지 — 고전, 인장 + 전단 0.07 (58건 가운데 가지가 있던 36건) | **1.9e-6** ~ 7.3e-2 |
| 같은 것 — 결합 FSDT, 인장 + 전단 0.03 (24건 가운데 16건) | 4.7e-5 ~ 1.2e-3 |

잡음과 참 가지 사이가 아홉 자리 넘게 비어 있고 1e-10 은 그 사이다. 벌점을 올려도 잡음이
그대로이므로 판이 얇다고 바닥을 다시 고를 일은 없다.

**고전 풀이는 한쪽 부호 하중에서 바닥에 기대지 않는다.** 순수 압축 116건에는 음의 고유값이,
순수 인장 58건에는 양의 고유값이 **잡음으로도 하나도 없었다** — 기하 행렬이 정부호로
조립된다. 인장 + 전단 0.07 에서 가지가 없던 22건도 양의 고유값이 정확히 0개였다(기저가
주름을 담지 못한 것이지 바닥이 가른 것이 아니다). 바닥이 일하는 자리는 결합 FSDT 의 영공간과
순수 전단의 구조적 0 이다 — 전단은 홀짝이 다른 항끼리만 묶으므로 두 무리의 크기가 다르면 그
차이만큼 `G` 에 0 이 생긴다.

**경계가 연속이라는 점은 그대로 남는다.** 인장에 전단을 조금씩 섞으면 양의 가지는 0 에서
자라난다. 바닥 바로 위의 값은 "반대 부호 가지보다 배수가 1e10 배 크다" 는 뜻이고 바닥 바로
아래의 값은 버려진다 — 어느 쪽도 설계에 쓸 숫자는 아니다.

### 보통 크기에서는 아무것도 바뀌지 않았다

도구 응답 1044건을 고치기 전후로 받아 **응답 통째로** 견줬다(걸린 시간 칸만 뺐다) — 1044건이
전부 같다. 좌굴 1020건(적층 5종 × [종횡비 1 ~ 36 열 가지 × 하중 3종 + 세로로 긴 판 둘 ×
하중 2종] × 경계 6종)과 강도 관문·열 구속 24건이고, 하중은 전부 1 N/mm 근처다.

고친 뒤에는 등방 200×200 순수 전단이 `Nxy` = 1e-30 ~ 1e30 에서 같은 λ·Nxy 를 내고, 결합
FSDT 커널의 순수 인장은 1e-15 ~ 1e15 에서 전부 `None` 이다.

### 시험

- 배수가 하중에 반비례한다 — 사인 기저와 혼합 기저 × 하중 4종(순수 전단 · 2축 압축 ·
  비등방 조합 · 인장 + 전단) × 크기 1e-15 ~ 1e15. λ·s 뿐 아니라 **모드와 가지의 있고
  없음, 수렴 표지**까지 같아야 한다.
- 한쪽 부호 하중은 어느 크기에서도 가지가 하나뿐이다.
- 결합 FSDT 는 순수 인장에서 어느 크기에서도 `None` 이다.
- 도구 — 순수 전단 `Nxy` = 1e-15 · 1e-12 · 1e12, [45/−45/45] 의 결합 FSDT 값 1e-12 · 1e9.

새 시험 20개를 옛 판정(절대값 바닥)으로 돌리면 **14개가 실패한다**(나머지 6개는 옛 판정도
지키던 성질이다).

**건드리지 않은 것** — 시험 오라클(`tests/oracle/plate_buckling.py`)의 `1e-13` 바닥. 단위
크기의 하중에서만 부르고, 판정을 본 코드와 나눠 쓰지 않는 편이 오라클답다.

# 23. FSDT — 모드별 정확해로 고치고 전단까지 (v0.26.0)

§22 의 전단 좌굴이 고전 판이론이라 "FSDT 는 넣지 않았다" 고 적어 뒀다. 그걸 풀려고 Mindlin
기저(w·φx·φy)의 모드별 3×3 을 세웠는데 **기존 코드의 결함이 먼저 나왔다.**

## 23.1 `1/(1+R_s)` 는 근사였다

`buckling_ncr_fsdt` 가 쓰던 `N_cr(m,n)/(1+R_s(m,n))` 는

- 원통 극한(β=0)에서 **정확**하다(손으로 유도해 확인)
- 등방 + A55=A44 에서도 정확하다(1e-16)
- **A55≠A44 거나 D 가 직교이방이면 갈린다**

| 조건 | 비보수 배율 |
|---|---|
| 허니컴 코어(A55/A44 = 2.5) 실제 샌드위치, 모드별 최악 | 1.076 |
| A55=A44, D11/D22 = 50 | 1.124 |
| 전단비 15 × D11/D22 50 (극단) | **5.40** |
| **헤드라인(전 모드 최소), 240 조합 중 최악** | **1.165** |

240 조합 중 68개가 1% 초과, 18개가 5% 초과였다. 반올림 밖에서 **보수인 적은 없다**
(모드별 3000 조합에서 "보수" 로 분류된 291개가 전부 배율 1.0000 — 정확한 구간의 잡음이다).

실제 설계 범위에서 7~16% 라 치명적이지는 않지만 **방향이 비보수**이고 정확한 닫힌 형태가
공짜로 있다. 이 서버는 폐형해가 있는 자리에서 근사를 쓰지 않는다.

## 23.2 모드별 정확해와 안정한 형태

    p = A55 + D11α² + D66β²,   q = (D12+D66)αβ,   r = A44 + D22β² + D66α²
    num = r·A55·α²(D11α²+D66β²) + p·A44·β²(D22β²+D66α²)
          − q²(A55α² + A44β²) + 2q·A55·A44·αβ
    k_eff = num / (p·r − q²)

**교과서 꼴을 그대로 쓰면 안 된다.** `K00 − k_wφᵀK_φφ⁻¹k_wφ` 는 A55 가 크면(얇은 판) 큰
수에서 큰 수를 빼서 자리를 잃는다 — 실측 A55=1e12 에서 1e-5, 1e18 에서 **100%** 틀렸다.
위 형태는 A55·A44 가 곱으로만 남아 1e18 에서도 CPT 극한과 2.9e-16 이다. 경로를 서버가
고르므로 얇은 판이 들어와도 안전해야 한다.

**CPT 수렴은 1/A55 차수다**(물리). A55 를 1000배 하면 차이가 1000배 줄고, 고차 모드는 R_s 가
커서 느리다. 그래서 시험은 값이 아니라 **차수**를 보고, 기계 정밀도 바닥(1e-15) 위에서만 본다.

**D16/D26 은 한 모드 안에서 사라진다** — `∫sin·cos = 0` 이라 모드 **사이**만 묶는다(CPT 와
같은 규칙). 그래서 이 식에 들어오지 않는다.

## 23.3 전단 좌굴의 FSDT — 대각만 바꾸면 된다

A55/A44 블록은 전부 대각이고 Nxy 는 기하 행렬만 묶는다. 그래서 **D16=D26=0 이면 §22 Ritz 의
대각을 이 정확해로 바꾸기만 하면 정확하고 비용이 같다.**

검증 — 전단이 없을 때 Ritz 고유값 풀이가 Navier 모드 스캔(`buckling_ncr_fsdt`)과 **1e-16**
으로 일치한다. 독립 두 경로다.

실측 샌드워치(면재 0.5 / 코어 10 / 면재 0.5, 300×200, G13 40·G23 16) 순수 전단 —

| | λ | 임계 모드 |
|---|---|---|
| CPT | 3780.2 | (2, 2) |
| FSDT | **279.4** | **(11, 11)** |

**CPT 만 보면 13.5배 비보수다.** 임계 모드가 고차로 옮겨간 것이 코어 전단 크림핑의 표식이다.

**무른 코어에서는 모드가 축퇴된다.** R_s = 6.4 에서 보고되는 지배 모드가 기저를 늘릴수록
(9,9) → (15,16) → (25,26) → (36,38) 로 계속 올라가는데 **값은 0.67% 밖에 움직이지 않는다** —
크림핑 포화로 고차 모드 강성이 거의 같기 때문이다. 그래서 단계적 항수 증가 장치를 넣지 않았다
(비용 3배를 1% 미만에 쓰는 일이다). 두 격자 수렴 보고가 그 잔차를 낸다.

## 23.4 D16/D26 이 있으면 3MN 결합 풀이다

굽힘-비틀림 커플링은 회전의 비틀림 곡률 `κxy = φx,y + φy,x` 를 통해 **모드 사이**를 묶으므로
모드별 축약이 성립하지 않는다. 그래서 w·φx·φy 세 장을 모두 미지수로 두고 3MN 계를 푼다.

    κx = φx,x,  κy = φy,y,  κxy = φx,y + φy,x
    γxz = w,x + φx,  γyz = w,y + φy
    J[i,j] = ∫∫Φ_i Ψ_j = SCx[m_i,m_j]·SCy[n_i,n_j]        (Φ = sin·sin, Ψ = cos·cos)

    2D16·κx·κxy →  X_iX_j: −2D16 α_iβ_j J   ·   X_iY_j: −2D16 α_iα_j J
    2D26·κy·κxy →  Y_iX_j: −2D26 β_iβ_j J   ·   Y_iY_j: −2D26 β_iα_j J

A55/A44 블록과 w-φ 결합은 **전부 대각**이고(상수이므로 직교성이 살아 있다) Nxy 는 기하
행렬의 w 블록만 묶는다. `G` 가 특이해서 φ 모드의 고유값은 0 이 되고, `λ = 1/μ` 변환에서
바닥(`RITZ_EIG_REL_FLOOR`)이 그것을 걸러낸다 — §22 의 풀이 기계를 그대로 쓴다. 처음의
절대값 바닥 `1e-13` 은 하중이 크면 이 0 을 걸러내지 못했다(§22.11).

**`Kxy` 는 [X,Y]·[Y,X] 두 자리에 모두 들어가므로 목표 계수의 절반을 담는다.** 처음에 두 배를
넣어 비등방 에너지가 **3.5%** 틀렸고, 에너지 직접 적분이 잡았다(격자 2배마다 4.00배 수렴으로
남은 차이가 적분 오차임을 보였다). D16/D26 블록은 문헌값이 없어 이 경로가 유일한 검증이다.

**검증 셋.**
① 에너지 직접 적분과 일치(2차 수렴 확인) ② D16=D26=0 이면 대각 교체 방식과 **1e-9**
일치(압축·순전단·조합 모두) ③ A55 → ∞ 에서 §22 CPT 와 1e-6(그 자리는 조건수가 1e13 이라
그 이상은 기대할 수 없다 — 그 영역에서는 보정이 무의미하다)

**비용은 자유도로 묶었다.** `(3MN)³` 로 자라므로 `RITZ_FSDT_DOF_CAP = 2400` 에 맞춰 항수를
결정론적으로 줄인다(바닥 6). 실측 972 자유도에서 eigh 120ms(단일 스레드)다.

**전단 두 부호 모두 FSDT 로 푼다.** 약한 부호가 지배하는데 그쪽에 보정을 안 걸면 거꾸로다 —
실측 ±45 판에서 CPT 약한쪽 17.95 vs FSDT 약한쪽 17.27 이고, 보정을 한쪽만 걸면 지배값이
3.9% 비보수가 된다.

실측 [45/−45/45] 0.6mm×3, 300×200, G13 400·G23 160 순수 전단 —

| | 주어진 부호 | 반대 부호 |
|---|---|---|
| CPT | 87.97 | 17.95 |
| FSDT(결합) | **76.42** | **17.27** |

지배값은 17.27 이고 CPT 만 보면 1.04배, 주어진 부호만 보면 **5.1배** 비보수다.

### 반올림 크기의 D16 — 직교적층이 결합 풀이로 갔다

결합 풀이를 고르는 기준이 `D16 != 0 or D26 != 0` 이었다. **90° 층은 cos·sin 반올림으로
D16·D26 을 남긴다** — 2 mm 한 방향 판을 90° 로 놓으면 D16 = 6.1e-14, D26 = 5.9e-12 N·mm 이고
`max|D16,D26|/√(D11·D22)` 가 3.2e-16 이다([0/90]s 는 2e-17). 그래서 90° 층이 하나라도 있으면
D16 = D26 = 0 인 판이 3MN 결합 풀이로 갔다.

- 값은 대개 같다(대각 경로와 1e-14). 다만 7 ~ 10배 느렸고(972 자유도 0.18 ~ 0.35 s 대 0.02 ~
  0.05 s), 응답에 `coupled: true` 와 "D16/D26 ≠ 0 이라 3MN 결합 풀이로 푼다" 는 거짓 문장이
  실렸다.
- **긴 판에서는 값이 틀렸다.** 결합 풀이는 자유도 상한(2400)에 맞춰 항수를 줄이므로 a/b = 36
  에서 격자가 [47, 16] 으로 잘린다. 90° 판 7200×200 의 FSDT 배수가 거울상(0° 판 200×7200, 대각
  경로)보다 압축 +12.0 %, 전단 +6.0 %, 조합 +11.8 % 높았고 **고전 값보다도 컸다**. 그래서
  지배값이 고전 값으로 올라가 0.55 ~ 1.6 % 비보수였다. 강도 관문은 FSDT 값을 그대로 좌굴
  여유로 쓰므로 11.8 % 높았다(17.65 → 15.79). 12000×200 에서는 FSDT 가 +64 % 였다.

**고친 것.** `max|D16,D26|/√(D11·D22) > 1e-12`(`RITZ_TWIST_REL_FLOOR`)일 때만 결합 풀이로 간다 —
`compute_buckling` 과 관문 · 열 구속 블록 두 자리다. 반올림(1e-16 대)과 굽힘-비틀림이 의미를
갖는 크기(0.05 에서 경고) 사이의 아주 낮은 쪽이다. 0.1° 어긋난 층은 그 비가 9.1e-3 이라 여전히
결합 풀이로 간다.

**전후 비교.** 1044건 가운데 90° 한 방향 판 38건만 바뀌었고 나머지 1006건은 바이트까지 같다.
값은 1e-12 안에서 같고 7200×200 의 네 응답만 위처럼 내려갔다(구조 비교 `assert` — 바뀐 값은
반올림이거나 내려가기만 한다). 바뀐 38건의 시간 합이 30.6 s → 3.7 s 다.

**시험.** 6건 — 90° 층이 반올림 D16 을 남긴다는 것 자체, 한 방향 90° 와 [0/90]s 가 대각 경로를
탄다(`compute_buckling` 과 관문), 0.1° 어긋난 층은 결합 경로, 긴 90° 판이 거울상과 같다(압축 ·
전단). 직전 커밋으로 돌리면 5건이 실패한다.

## 23.5 이 장에서 다시 확인된 것

**검증 스크립트의 결론은 `assert` 로 써야 한다.** 처음에 등방·A55=A44 몇 개를 재 보고
"기존 공식은 정확하다" 는 문장을 **조건 없이 출력하도록** 써 뒀다. 조합을 180개로 늘려
최대 상대차 4.395 가 찍혔는데도 그 문장이 함께 나왔다. 출력문은 반박당하지 않는다.

**기존 코드를 의심하기 전에 내 것을 검증한다.** "5.4배 비보수" 는 무거운 주장이라 내 3×3 을
에너지 직접 적분으로 먼저 맞댔다(등방·직교이방·A55≠A44 전부 0~2.8e-16). 그러고 나서야
기존 공식이 근사라고 말할 수 있었다.

**경로를 늘리면 경로끼리 어긋난다.** `buckling_ncr_fsdt` 만 고치자 `solve_required_thickness_scale`
의 검증 시험이 깨졌다 — `_shear_flexibility` 의 `buckling_factor` 가 아직 `1/(1+R_s)` 였고
두 경로가 1.2% 갈렸다. 같은 양을 두 곳에서 계산하면 반드시 갈린다.

**시험이 근사식을 고정하고 있었다.** `test_required_scale_cube_law` 가 `s³/(1+s²R_s)` 항등식을
박아 뒀다. 그 항등식은 근사의 성질이라 정확해로 바꾸면 깨진다. 항등식 대신 **적층을 실제로
키워 푼 것과 같다**는 실체 교차로 바꿨다.

## 23.6 FSDT 의 표지를 경고로 올린다 (0.30.1)

FSDT 블록의 수렴 간격 · 기저 끝 · 자유도 상한이 **값 옆에만** 있었다. 지배값은 대개 FSDT
값인데(1044건 기준 FSDT 비수렴 57건이 전부 지배값이었다) 그 비수렴을 W130 으로 말하지
않았다. 고전 값이 수렴하면 응답 어디에도 경고가 없었다 — 샌드위치 1600×200 전단은 고전 값
간격 3.5e-4, FSDT 간격 1.9e-2 인데 조용했다. 뒤집은 전단 부호의 FSDT 값에는 간격도 없었다.

**고친 것.**
- `transverse_shear_fsdt` 에 W130 — 두 부호 각각의 비수렴(못 쟀으면 그렇다고, 움직이면 얼마나),
  지배 모드가 기저 끝을 밀 때, 결합 풀이가 자유도 상한(2400)에 걸려 격자를 줄였을 때.
- 칸 둘 — `truncated`(결합 풀이는 자유도 상한, 대각 풀이는 항수 상한)와
  `convergence_gap_shear_reversed`.
- 강도 관문 · 열 구속 블록(`_ritz_shear_block`)은 FSDT 값을 그대로 여유로 쓴다 — 그 값의
  비수렴과 기저 끝도 같은 자리(`….buckling`)에 알린다.

**전후 비교(1044건).** 868건이 같고 176건이 바뀌었다 — 새 칸(`truncated` 170건 ·
`convergence_gap_shear_reversed` 110건)과 새 W130 뿐이다(구조 비교 `assert`). 새 W130 은 FSDT
비수렴 95건(주어진 부호 57 · 뒤집은 부호 38), 기저 끝 10건, 자유도 상한 8건, 관문 4건 · 열 구속
2건이다. 주어진 부호 57건 가운데 23건은 고전 값이 수렴해 **전에는 경고가 하나도 없던** 것이다.

**시험.** 5건 — 고전 값이 수렴해도 FSDT 비수렴을 말한다(두 부호), FSDT 기저 끝, 결합 풀이의
자유도 상한, 대각 블록의 `truncated: false`, 관문과 열 구속. 직전 커밋으로 돌리면 전부 실패한다.
§22.10 의 관문 시험 하나는 경고 둘을 세던 것을 셋(여유로 쓰는 FSDT 값까지)으로 고쳤다.

# 24. 고정단 전단 좌굴 — 대칭만으로는 보이지 않는다 (v0.28.0)

§22 가 "고정단 전단 좌굴은 고정보 함수 기저가 필요하고 아직 넣지 않았다" 며 E100 으로
거절하던 자리다. 기저를 넣었다.

## 24.1 기저 고르기 — 반대칭이 있어야 한다

고정단은 양단에서 `w = 0` 과 `w′ = 0` 을 동시에 만족해야 한다. 가장 먼저 떠오르는 꼴은

    X_m = 1 − cos(2mπx/L)

인데 **이 기저는 전단에 눈이 먼다.** `∫₀^L X_m′ X_p dx = 0` 이 모든 m·p 에서 성립하고,
전단이 하는 일이 `∫∫ w,x w,y` 이므로 결합 항이 통째로 사라진다 — §22 의 1항 Ritz 와 **같은
실패**다. 까닭은 `1 − cos(2mπx/L)` 가 전부 `x = L/2` 에 대해 **대칭**이라, 전단 좌굴의
대각 주름(반대칭 성분)을 표현할 수 없기 때문이다.

쓴 기저는

    X_m = cos((m−1)πx/L) − cos((m+1)πx/L),   m = 1, 2, 3, …

다. 양단에서 `w = w′ = 0` 이고(각 항이 따로 0 이 되는 것이 아니라 차가 0 이 된다),
**m 이 홀수면 대칭 · 짝수면 반대칭**이라 두 성분이 모두 있다. 적분도 전부 닫힌 형태다 —
각 함수가 코사인 두 개의 합이므로 필요한 적분은 `cos·cos` · `sin·sin` · `sin·cos` 셋의
조합이고, 마지막 것이 §22 와 같은 **`i+j` 홀수** 규칙을 따른다.

## 24.2 조립은 기저와 분리했다

1차원 적분 행렬 여섯 개(`(0,0)`·`(1,1)`·`(2,2)`·`(2,0)`·`(1,0)`·`(2,1)` 차 미분 짝)를
만들고 Kronecker 곱으로 올린다. **기저를 바꿔도 조립은 같다** — 그래서 단순지지 기저로
부르면 §22 의 `stiffness`/`geometric` 과 같은 값이 나오고, 그것을 거울 시험으로 고정했다
(등방·직교이방·비등방 × 압축·순전단·조합 전부 **1e-9** 이내). 고정단을 위해 물리를 다시
쓰지 않았다.

## 24.3 검증

| | 이 커널 | 문헌 |
|---|---|---|
| CCCC 정사각 1축 압축 `k` | **10.0767** | 10.07 |
| CCCC 정사각 순수 전단 `k_s` | **14.651** | 14.58~14.71 (보고가 갈린다) |
| CCCC 무한띠 전단 `k_s` (a/b=8) | **9.062** | 8.98 |
| SSSS 재현(같은 조립, 사인 기저) | k=4.000000 · k_s=9.32461 | 4 · 9.34 |

전단 `k_s` 는 문헌 보고가 14.58~14.71 로 갈린다. 이 커널은 **14.651 에서 위에서 내려오며**
수렴하므로(Ritz 상계) 참값은 그 아래다 — 흔히 인용되는 14.71 은 항수가 적던 시절의 상계로
보인다. **그래서 값을 하나로 못 박지 않고 범위로 적는다.**

에너지 블록은 문헌값이 없으므로 **직접 적분으로 검산**했다(등방·비등방 × 단순지지·고정단
네 조합). §22·§23.4 에서 이 방법이 전치 오류와 2배 오류를 잡았다.

## 24.4 기존 1항 경로의 비보수를 숫자로 드러냈다

`boundary='clamped'` 의 1항 Ritz 는 등방 정사각 압축에서 `k = 10.738` 이고 다항 기저는
`10.0767` 이다 — **1항이 1.0656배 비보수**다(W130 에 적어 둔 +6.6% 와 일치한다). 그 경고가
이제 정확한 경로를 가리킨다: "4변 고정단이면 `loads={"Nx":…}` 로 불러 다항 고정단 기저로
정확히 풀 수 있다".

1항 경로 자체는 **건드리지 않았다.** 그것은 혼합 경계 9종을 지원하고 다항 기저는 아직
SSSS·CCCC 둘뿐이다(§25 에서 S·C 16종으로 넓혔다). 같은 질문에 두 경로가 다른 답을 주는 것을 없애지는 못했지만, **덜 정확한
쪽이 더 정확한 쪽을 이름으로 가리키게** 해 두었다.

## 24.5 담지 않은 것

**혼합 경계(CS·SSCC 등)의 전단.** 한 변이 단순지지, 다른 변이 고정단인 기저가 필요하다 —
E100 으로 거절하고 압축만이면 1항 경로를 쓰라고 지목한다(상계임을 W130 으로 알린다).
→ **§25 에서 풀었다**(반홀수 조화 기저).

**고정단 기저의 FSDT.** 회전 `φx`·`φy` 도 고정단 기저로 전개해야 한다. 담지 않았고, 모드별
FSDT/CPT 강성비를 걸어 **보수 쪽으로만** 쓴 지시값을 `exact: false` 로 낸다.


# 25. 혼합 경계 전단 좌굴 — 반홀수 조화 기저 (v0.30.0)

§24.5 가 "담지 않았다" 고 적은 첫째다. `compute_buckling(loads=…)` 는 단순지지와 고정이 섞인
경계를 E100 으로 거절하고, 압축만이면 1항 Ritz(상계)를 쓰라고 지목했다. 이제 S·C 로 쓴
**16종을 모두** 다항 Ritz 로 푼다. 자유변(F)은 여전히 거절한다.

## 25.1 기저 — 한끝 고정·한끝 단순지지는 반홀수 조화다

    고정(0)–단순(L)   X_m = cos((m−½)πx/L) − cos((m+½)πx/L)
    단순(0)–고정(L)   X_m = sin((m−½)πx/L) + sin((m+½)πx/L)

고정 끝에서 `w = w′ = 0`, 단순지지 끝에서 `w = w″ = 0` 을 **항마다** 만족한다. §24 의 고정단
기저를 길이 2L 에 놓고 가운데에 대해 반대칭인 것만 고른 것과 같다. 둘은 서로 거울상이다 —
`SC_m(x) = (−1)^(m−1)·CS_m(L−x)`.

**보 고유함수(cosh·sinh)를 쓰지 않았다.** 1항 경로가 쓰는 그 함수는 모드가 높아지면 cosh 와
sinh 가 부동소수에서 같은 수가 되어 먼 끝을 잃고, 적분에 구적이 필요하다. 다항 Ritz 는
모드를 수십 개 쓴다. 반홀수 조화는 적분이 전부 닫힌 꼴이다. (걱정이 실제였다 — §25.8)

## 25.2 적분 — 반홀수에서는 언제나 하나만 산다

    ∫₀^L sin(iπx/L)cos(jπx/L)dx = (L/2π)·[(1−cos sπ)/s + (1−cos dπ)/d],   s = i+j, d = i−j

한 축의 조화수는 전부 정수이거나 전부 반홀수라 s·d 는 언제나 정수다. **정수 조화**(SS·CC)는
s·d 의 홀짝이 같아 둘 다 살거나 둘 다 죽는다 — §22 의 "`i+j` 홀수" 규칙이고 값은
`(L/π)·2i/(i²−j²)` 다. **반홀수 조화**(CS·SC)는 홀짝이 달라 언제나 하나만 산다 —
`(L/π)/s` 또는 `(L/π)/d`. `cos·cos` 와 `sin·sin` 은 조화수가 같을 때만 `L/2` 다.

정수 갈래의 식은 §24 의 것을 **글자 그대로** 남겼다. 그래서 기존 SSSS·CCCC 의 행렬과 응답이
비트까지 같다 — 변경 전후의 도구 응답 540개(적층 셋 × 치수 셋 × [하중 다섯 + 1항 경로] ×
경계 문자열 열)를 맞대 확인했다. 전에 풀리던 216개에 든 숫자 6750개 중 달라진 것이 0 이고,
전에 거절되던 것 중 144개가 풀린다.

닫힌 식은 80점 Gauss 구적과 `rtol 1e-11` 로 맞댔다(미분차수 짝 6종 × 기저 2종).

## 25.3 조립은 그대로다 — 축마다 기저만 고른다

`basis_matrices(…, basis=(x축 기저, y축 기저))`. §24.2 에서 조립을 기저와 분리해 둔 덕에
혼합 경계는 **물리를 새로 쓰지 않는다** — 1차원 적분 행렬 여섯 개를 축마다 만들어 Kronecker
곱으로 올릴 뿐이다. 에너지 직접 적분 검산(§24.3)을 혼합 기저 넷과 축마다 다른 조합 둘로
넓혔다(등방·비등방).

## 25.4 변의 순서 — 어디까지 접어도 되는가

네 글자는 차례로 `x=0 · x=Lx · y=0 · y=Ly` 변이다. 1항 경로의 `normalize_boundary` 는
**축마다** `SC` 를 `CS` 로 접어 9종으로 만든다. 다항 경로에서 그 접기가 옳은지가 문제였다.

**한 축 거울상(x → a−x)은 그 축의 변 쌍을 뒤집고 `Nxy`·`D16`·`D26` 의 부호를 뒤집는다.**
`w,x` 와 `w,xy` 의 부호가 바뀌기 때문이다.

    λ(D ; Nx, Ny, Nxy ; (SC, ·)) = λ(D* ; Nx, Ny, −Nxy ; (CS, ·)),   D* = D16·D26 의 부호를 뒤집은 D

**두 축을 함께 뒤집으면 180° 회전이다.** 부호가 두 번 뒤집혀 되돌아오므로 **같은 판**이다 —
`CSSS ≡ SCSS`, `SSCS ≡ SSSC`, `CSCC ≡ SCCC`, `CCCS ≡ CCSC`, `CSCS ≡ SCSC`, `CSSC ≡ SCCS`.
그래서 S·C 16종은 **서로 다른 판 10개**다.

**순서가 값을 가르는 것은 두 방향 모두 한쪽만 고정인 네 코드뿐이다.** `{CSCS, SCSC}` 와
`{CSSC, SCCS}` 는 서로 다른 판인데(고정 변 둘이 만나는 모서리가 주름 방향과 이루는 각이 다르다)
축마다 접으면 하나가 된다. 1항 Ritz 는 `Nxy`·`D16`·`D26` 을 아예 보지 않으므로 그 경로에서는
접어도 옳다. 다항 경로는 `ordered_boundary` 로 **접지 않고** 읽는다 — 응답의 `boundary_edges`
가 읽은 결과다.

비등방 판(D16=D26=1.8, a/b=1.3, 하중 0.4 : 0.2 : 1.0)으로 잰 열 개의 판 —

| 판 | λ (주어진 하중) | λ 의 크기 (하중 집합을 통째로 뒤집었을 때) |
|---|---|---|
| SSSS | 320.76 | 523.21 |
| CSSS ≡ SCSS | 361.54 | 549.45 |
| CCSS | 425.05 | 584.90 |
| SSCS ≡ SSSC | 439.04 | 610.44 |
| **CSCS ≡ SCSC** | **460.14** | **631.46** |
| **CSSC ≡ SCCS** | **470.78** | **627.62** |
| CCCS ≡ CCSC | 512.66 | 655.93 |
| SSCC | 599.32 | 716.57 |
| CSCC ≡ SCCC | 608.79 | 730.85 |
| CCCC | 639.00 | 749.99 |

이 표에서 180° 회전으로 묶인 짝은 상대차 **0**(비트 동일)이었다. 늘 비트까지 같지는 않다 —
도구를 거친 등방 정사각(Nx : Nxy = 0.3 : 1)에서는 `CSSS` 와 `SCSS` 가 마지막 한 자리(2.2e-16)
달랐다. 같은 판이되 두 기저의 적분식이 달라 부동소수 연산의 순서가 다르다.

**이 넷은 D16/D26 없이도 전단 부호에 따라 값이 갈린다.** 등방 정사각 CSCS 의 전단 좌굴계수는
방향에 따라 **11.72 와 11.90**(1.0155배)이고 CSSC 에서는 두 값이 자리를 바꾼다. 한 방향이라도
대칭(SS·CC)이면 갈리지 않는다. D16=D26=0 인 168 조합(강성 여섯 × 종횡비 일곱 × 하중 넷)을
훑어 갈림은 최대 1.026배였다 — 경고 문턱 1.05 아래라 평소에는 뜨지 않고, 뜰 때는 까닭을
"두 방향 모두 한쪽 변만 고정인 비대칭 경계" 로 적는다(D16/D26 탓으로 돌리지 않는다).

**처음에는 틀리게 적었다.** "전단과 D16/D26 이 있으면 `CSSS` 와 `SCSS` 는 다른 문제다" 라고
계획에 적었고 그 믿음으로 시험을 썼다. 시험이 `assert 0.0 > 0.01` 로 떨어졌다 — 두 값이
마지막 자리까지 같았다. 거울상 하나만 생각하고 **두 거울상의 합성이 회전**이라는 것을 놓쳤다.
구현(순서를 지킨다)은 옳았고 그 까닭으로 든 예가 틀렸다 — 주석·도구 설명·시험을 고쳤다.

## 25.5 검증 — 정해가 있으면 정해와, 없으면 다른 기저와

운영 커널은 삼각 기저의 Ritz 다. 같은 기저로 다시 풀면 같은 버그를 나눠 갖는다. 오라클은
`tests/oracle/plate_buckling.py` 에 두었고 `app/*` 를 import 하지 않는다.

**Lévy 정해.** 한 축이 단순지지면 그 방향이 sin 으로 분리된다. 남은 4계 상미분 방정식을
Chebyshev 선점법으로 **강형 그대로** 푼다 — 변분도 기저도 아니라 Ritz 와 겹치는 코드가 없다.
등방 정사각 1축 압축 —

| | 이 커널 | Lévy 정해 | 문헌 |
|---|---|---|---|
| 하중변 둘 고정 (CCSS) | 6.74321 | 6.74319 | 6.74 |
| 비하중변 둘 고정 (SSCC) | 7.69314 | 7.69128 | 7.69 |
| 하중변 하나 고정 (CSSS) | 4.84715 | 4.84715 | 4.85 |
| 비하중변 하나 고정 (SSCS) | 5.74069 | 5.74021 | 5.74 |

등방·직교이방 × 치수 셋 × 하중 셋 × 경계 여섯 = 108 조합에서 `커널/정해 − 1` 이
`4.1e-10 … 2.5e-4` 다 — **언제나 정해 위**다(상계). 종횡비에 대한 최솟값도 문헌과 맞는다
(비하중변 둘 고정 6.97 at a/b=0.661, 하나 고정 5.41 at a/b=0.79).

**다른 기저의 Ritz.** 전단과 D16/D26 은 분리가 깨져 정해가 없다. 경계를 만족하는 **다항식**
기저 `(1+ξ)^p(1−ξ)^q·P_i(ξ)` 로 다시 풀어 맞댔다(Gauss 구적, 다항식이라 정확). 다항식은
삼각 기저보다 훨씬 빨리 수렴해 같은 상계끼리도 기준이 된다 — 등방 CCCC 압축의 상대오차가
8항에서 2e-7, 10항에서 1e-8 이다. 오라클 자신의 12항·16항 차는 등방·직교이방 4e-6, 비등방
1.5e-4 이하다.

경계 일곱 × 재료 셋 × 치수 둘 × 하중 셋 × 부호 둘 = 252 값의 `커널/오라클 − 1` —
등방 `1.8e-5 … 2.9e-3`, 직교이방 `2.1e-5 … 1.3e-3`, 비등방 `7.0e-4 … 7.5e-3`. 커널이
**언제나 위**다. 등방·직교이방의 큰 쪽 끝은 전부 '압축 + 전단' 을 통째로 뒤집은 하중(인장 +
전단)이고 비등방의 큰 쪽 끝은 단순지지 변을 낀 판이다. 둘 다 `converged: false` 가 함께
뜬다 — 이 252 값에는 `converged: true` 이면서 오차가 1e-3 을 넘는 것이 없다(중간 세기의
커플링까지 훑으면 있다 — §25.7).

등방 정사각 순수 전단 `k_s` (도구를 거친 값) —

| 판 | k_s(+) | k_s(−) | 다항식 오라클 |
|---|---|---|---|
| SSSS | 9.3246 | 9.3246 | 9.3245 |
| 한 변 고정 (CSSS 등) | 10.7073 | 10.7073 | 10.7054 |
| 마주 보는 두 변 고정 (CCSS·SSCC) | 12.5702 | 12.5702 | 12.5654 |
| 이웃한 두 변 고정 CSCS ≡ SCSC | 11.7235 | 11.9047 | 11.7195 · 11.9015 |
| 이웃한 두 변 고정 CSSC ≡ SCCS | 11.9047 | 11.7235 | 11.9015 · 11.7195 |
| 세 변 고정 (CSCC 등) | 13.3898 | 13.3898 | 13.3834 |
| CCCC | 14.6509 | 14.6509 | 14.6420 |

`k_s` 는 `critical.multiplier` 로 읽은 값이다. `governing_multiplier` 는 횡전단 보정까지 넣어
이보다 조금 작다(이 2 mm 알루미늄 판에서 0.2%).

## 25.6 1항 경로의 오차표를 바로잡았다

§19.13 의 표는 "SSCC +11.6%" 였고 거기서 "혼합 경계일수록 오차가 커진다" 는 규칙을 끌어냈다.
**둘 다 틀렸다.** 정사각 값 7.7777 을 견준 6.97 은 **종횡비에 대한 최솟값**(a/b=0.661)이다.
정사각 SSCC 의 정해는 7.6913 이고 1항 오차는 **+1.1%** 다.

등방 정사각 1축 압축의 1항 오차를 16종 전부 쟀다(기준은 Lévy 정해, 없으면 다항식 오라클) —

| 판 | 다항 Ritz | 1항 Ritz | 기준 | 1항 오차 |
|---|---|---|---|---|
| SSSS | 4.00000 | 4.0000 | 4 | 0 |
| SSCS ≡ SSSC | 5.74069 | 5.7734 | 5.74021 | +0.6% |
| SSCC | 7.69314 | 7.7777 | 7.69128 | +1.1% |
| CSSS ≡ SCSS | 4.84715 | 4.9495 | 4.84715 | +2.1% |
| CCSS | 6.74321 | 6.9248 | 6.74319 | +2.7% |
| CCCS ≡ CCSC | 8.06801 | 8.4133 | 8.06726 | +4.3% |
| CSCS ≡ SCSC ≡ CSSC ≡ SCCS | 6.22321 | 6.5173 | 6.22264 | +4.7% |
| CCCC | 10.07666 | 10.7381 | 10.07395 | +6.6% |
| **CSCC ≡ SCCC** | 8.08897 | 8.9906 | 8.08697 | **+11.2%** |

가장 큰 것은 혼합이 아니라 **하중변 하나와 비하중변 둘이 고정**인 판이고, 혼합 가운데 가장
작은 것은 +0.6% 다. 1항 경로의 W130 은 이제 이 범위(+0.6% ~ +11.2%)와 세 값을 적고,
**정확한 경로를 이름으로 가리킨다**(`loads={"Nx":…}`). 시험이 16종을 오라클과 맞대 문장의
숫자를 고정한다.

## 25.7 수렴 — `converged` 가 말하는 것과 말하지 않는 것

`convergence.gap` 은 기준 12항 격자와 기준 18항 격자(긴 변은 종횡비에 따라 늘린다)의 차이고
`converged` 는 그것이 1e-3 이하라는 뜻이다. 참오차와의 관계를 오라클로 쟀다.

- **D16=D26=0, 고정·혼합 변** — gap 이 참오차의 약 **2배**다(1.7 ~ 2.3배). gap 을 오차의
  상한으로 읽어도 된다. 그 대신 **고정단 전단은 예사로 `converged: false` 가 뜬다** — 정사각
  CCCC 전단은 gap 1.2e-3 이라 경고가 뜨지만 참오차는 6e-4 다.
- **D16=D26=0, 4변 단순지지** — gap 이 참오차의 5 ~ 6배다. 넉넉하다.
- **D16/D26 + 단순지지 변** — 사인 기저가 `1/N` 로만 수렴한다. 단순지지의 자연 경계조건은
  `M_n = 0` 인데 D16 이 있으면 그것이 `w″ = 0` 이 아니다(`D11 w,xx + 2 D16 w,xy = 0`).
  기저는 항마다 `w″ = 0` 을 강제하므로 변 근처를 느리게만 맞춘다. 이때는 **참오차가 gap 보다
  크다** — D16/D11 = 0.3 에서 2 ~ 2.8배다. 커플링이 그만큼 세면 gap 도 커서 36 조합 가운데
  34 에 `converged: false` 가 뜬다. 가려지는 것은 **중간 세기**다 — D16=D26=0.8(D11=D22=6),
  SSSS 정사각 1축 압축에서 `converged: true` 인데 참오차가 **1.46e-3** 이었다. 커플링 세기
  다섯 × 36 조합에서 `converged: true` 가 가린 최대가 이 값이다. 약한 커플링(D16 ≤ 0.4)에서는
  참오차가 gap 의 12배까지 가지만 오차 자체가 6e-4 이하다.

문턱은 바꾸지 않았다(§22 부터 나간 계약이다). 바로잡는 길은 둘이고 **둘 다 계약을 바꾼다** —
다항식 기저 커널(오차가 지수적으로 줄지만 기존 응답의 숫자가 전부 움직인다), Richardson 외삽
(`3λ₁₈ − 2λ₁₂` 꼴, 상계 성질을 잃는다). 결정은 사용자에게 올린다.

## 25.8 이 장에서 확인된 것

**까닭으로 든 예도 시험해야 한다.** 구현이 옳아도 설명이 틀릴 수 있다(§25.4). 설명에 든
"다르다" 를 단정으로 썼기에 틀린 것이 드러났다.

**표의 기준값이 같은 양인지 본다.** "+11.6%" 는 정사각 값과 종횡비 최솟값을 견준 것이었다
(§25.6). v0.14.0 부터 경고문·도구 설명·안내서에 실려 나갔다.

**1항 경로의 보 고유함수는 고차 모드에서 무너져 있다(고치지 않았다 — 보고).**
`_shape_funcs` 는 `cosh(λx) − cos(λx) − σ·(sinh(λx) − sin(λx))` 를 그대로 계산한다.
`λx ≳ 37` 이면 cosh 와 sinh 가 같은 부동소수이고 2^53 을 넘어 삼각 항이 반올림에 묻힌다 —
함수가 정확히 **0** 이 된다. 양변 고정 보의 모드 11 은 끝 0.3%, 모드 12 는 5%, 모드 20 은
42%, 모드 40 은 70% 구간에서 함수가 사라진 채로 적분한다. 그 앞(모드 8 부터)에서도 큰 수끼리의
뺄셈으로 자릿수가 깎인다. 그 결과 `p`(`∫φ′²/∫φ²`)가 닫힌 식 `σλ(σλ−2)`(CC) ·
`σλ(σλ−1)`(CS)에서 벗어난다 —

| 모드 | CC 의 `p/닫힌 식 − 1` | CS |
|---|---|---|
| 7 이하 | 4e-8 이하 | 1e-9 이하 |
| 8 · 9 | +1.6e-6 · +3.3e-6 | −2e-8 · −3e-7 |
| 10 | −6.9e-4 | −2.4e-5 |
| 11 | −4.5e-3 | +1.3e-4 |
| 12 | −1.4% | −3.9% |
| 20 | −3.3% | −4.9% |
| 40 | −4.8% | −5.5% |

`q = λ⁴` 항등식은 이 손상을 **보지 못한다** — 모드 12 이상에서 `q/λ⁴ − 1` 이 1.2e-9 이하다.
잘린 자리에서 함수가 순수한 사인이라 부분적분의 경계항이 0 이고, 사라진 구간이 분자와 분모에서
같은 비로 빠진다. 항등식이 어긋나는 것은 오히려 손상이 작은 모드 9 ~ 11 이다(1e-6 ~ 1e-3).
§19.13 이 그 항등식을 "수치적분의 독립 검증" 이라 적었고 `plate_navier.py` 의 주석이 "n=60
에서도 상대오차 1e-9" 를 근거로 모드 상한을 8 에서 40 으로 올렸다. 항등식이 맞아도 함수는 틀릴
수 있다.

도구 값으로는(등방·직교이방 × 경계 넷 × 종횡비 4 ~ 36 을 닫힌 식으로 바꾼 값과 견줌) —
참 임계 `m` 이 9 이하면 2e-6 이하, 10 ~ 11 이면 4e-4 이하, 12 면 +0.5 ~ +0.9%, 16 이상이면
**+1.4 ~ +4.9%** 다. 방향은 **비보수**다(`p` 가 작아지면 `N_cr` 가 커진다). 세장한 고정·혼합
경계 판을 1항 경로로 풀 때만 드러난다. 닫힌 식으로 바꾸면 구적도 캐시도 필요 없지만 기존 응답의 숫자가 움직이므로
이번 범위 밖으로 남기고 보고한다. 다항 경로는 이 함수를 쓰지 않는다.

## 25.9 담지 않은 것

**자유변(F).** 여전히 E100 이다 — 삼각 기저는 강체 모드를 담지 못한다.

**혼합·고정 경계의 FSDT.** `transverse_shear_fsdt.exact` 가 `false` 인 지시값이다. 지시값은
주어진 전단 부호에만 걸려, 반대 부호가 더 약한 판(CSSC 등)에서는 `governing_multiplier` 에
보정이 들어가지 않는다 — §26 에서 두 부호를 모두 풀었다(0.31.0).

**두 경로가 같은 질문에 다른 답을 준다.** 압축만일 때 `load_ratio` 경로(1항)와 `loads` 경로
(다항)가 고정·혼합 경계에서 최대 11.2% 갈린다. 덜 정확한 쪽이 더 정확한 쪽을 이름으로 가리키게
해 두었을 뿐이다. 1항 경로를 다항으로 바꾸면 없앨 수 있으나 기존 응답이 바뀌므로 사용자 결정이다.

**긴 판의 항수 — §22 부터 있던 결함이다(§22.9 에서 고쳤다).** 긴 방향 항수를 기하 종횡비
(`1.4·a/b`)로만 늘린다. 임계 반파 수는 **유효 종횡비** `(a/b)·(D22/D11)^¼` 에 비례하고 긴 변이
고정이면 거기서 1.5배 더 많다. 그래서 직교이방이거나 긴 변이 고정인 긴 판에서는 임계 모드가
기저 밖에 있다 — 실측 과대평가가 등방 CCCC a/b=36 에서 +0.5%, 직교이방(D22/D11=30) SSSS
a/b=16 에서 +41.5%(Navier 정해 133.81 에 189.34), 같은 재료 SSCC a/b=24 에서 **+193%** 였다.
그때마다 `critical.mode` W130 이 뜨기는 하지만 `convergence.gap` 은 0 에 가깝고 `converged:
true` 가 함께 나와 서로 어긋난다(두 격자의 긴 방향 항수가 같아 gap 이 짧은 방향만 잰다).
§25 가 만든 결함이 아니라 §22 의 SSSS 와 §24 의 CCCC 가 같은 규칙을 쓰고 있었고 혼합 경계가
그것을 물려받았다.

# 26. 고정·혼합 경계의 FSDT — 다항 Mindlin p-Ritz (v0.31.0)

§24.5 · §25.9 가 "담지 않았다" 고 적어 둔 둘째 자리다. 고정·혼합 경계의 `transverse_shear_fsdt`
는 **지시값**이었다 — 고전 값에 단순지지 모드의 FSDT/CPT 강성비를 지배 **기저 번호**에서 걸고,
주어진 전단 부호에만 걸었다(`exact: false`). 이제 푼다.

## 26.1 왜 다항 기저인가

회전까지 삼각 기저로 펴는 길은 둘 다 탈이 난다(context-notes 결정 3) — 셋 다 사인이면 얇은
극한에서 잠기고, Kirchhoff 짝 기저는 고정단의 전단변형률 γ = w′ + φ 를 0 으로 묶어 FSDT 가
중요한 무른 판에서 가장 느리다. 적분 Legendre 기저는 계층형이라 변의 종류를 절점 함수 하나로 고른다.

    B_i = (P_{i+1} − P_{i−1})/(2i+1),  B_i′ = P_i,  B_i(±1) = 0      (거품)
    N_L = (P_0 − P_1)/2,  N_R = (P_0 + P_1)/2                        (끝값 1)

- w — 두 방향 모두 거품(모든 변에서 w = 0).
- φx — x 방향에 거품 + **단순지지 끝의 절점 함수**(법선 회전 자유), y 방향에 거품만(y 변에서
  접선 회전 φx = 0 — hard 단순지지, §23 의 삼각 기저와 같은 조건). φy 는 그 거울이다.
- w 와 φ 의 차수를 같게 두면 Kirchhoff 짝 (w, −∇w) 가 공간 안에 있어 잠기지 않는다.

## 26.2 정식화와 풀이

`K` 는 ∫κᵀDκ + A55(w,x+φx)² + A44(w,y+φy)² (κ = φx,x · φy,y · φx,y+φy,x), `G` 는 w 블록의
∫Nx w,x² + Ny w,y² + 2Nxy w,x w,y 다. 1차 도함수만 쓰므로 Gram 행렬이 Legendre 직교성으로 닫힌
식이다(구적 없음). 2차원은 축마다의 Gram 의 크로네커 곱이다.

- **회전을 정적 축약한다.** 하중은 처짐에만 일을 하므로 φ 를 지운 w 만의 문제 `K_c w = λ G w`
  (`K_c = K_ww − K_wφ K_φφ⁻¹ K_φw`)가 같은 고유값을 준다. 크기가 1/3 이라 긴 판 한 번이
  3.1 s → 0.49 s 다(a/b = 20, 단순-고정). 처음 판은 축약 없이 풀었고 1044건에서 한 건이 12.4 s
  였다.
- **차수** — 방향마다 `2 × 반파 수 + 8`(최소 14)이다. 반파 수는 항수 규칙(§22.9)의
  `half_waves`(유효 종횡비 × 긴 변 구속)를 같이 쓴다. 거친 격자는 방향마다 4 낮다 — 거품
  기저라 거친 공간이 조밀 공간에 품겨 두 값의 차가 정직한 수렴 간격이다.
- **자유도 상한** 2400(결합 FSDT 와 같다) — 넘으면 짧은 방향부터 줄이고 `truncated` 로 알린다.
  긴 변이 고정인 a/b ≳ 20 에서 걸린다.
- **풀지 않는 구간** — 횡전단 보정 R_s 가 1e-6 보다 작으면 강성비를 건다(`exact: false`).
  변위형 조립은 전단 강성이 아주 크면 반올림이 보정을 덮는다. 등방 CCCC 압축을 고전 값과
  견주면 전단 파라미터 1e8 에서 −8.3e-7(참 보정), 1e10 에서 −1.2e-8(참 −8e-9), 1e12 에서
  −1.2e-7(반올림)이다. 1e-6 이면 반올림이 보정의 1e-6 배 아래다.
- **거울상** — D16 = D26 = 0 이고 변 쌍 하나라도 대칭(SS · CC)이면 그 축으로 뒤집은 판이 같은
  판이고 Nxy 만 부호가 바뀐다. 다항 기저도 ξ → −ξ 에 닫혀 있어 이산 답까지 같다(실측 7e-16).
  그때는 뒤집은 부호를 다시 풀지 않는다. 두 방향 모두 한쪽만 고정(CSCS 등)이면 따로 푼다 —
  등방에서도 1.5% 갈린다.
- 고유값 판정은 §22 커널의 것(`_solve_pencil` · `_signed_modes`)을 그대로 쓴다 — 0 판정이
  스펙트럼에 상대적이고(§22.11) 못 담은 부호의 약속(§22.10)도 같다.

## 26.3 검증

| 무엇과 | 결과 |
|---|---|
| 에너지 직접 적분(구적점에서 기저를 직접 계산, D16 · D26 있는 판, 경계 셋) | rel 1e-11 |
| 1차원 Timoshenko 보 — Engesser 정해 P = P_E/(1+P_E/A)(단순 · 고정, 프로토타입) | 1e-15 |
| **강형 Lévy–Mindlin 해**(새 오라클 `levy_mindlin` — 평형 방정식 셋을 Chebyshev 선점법으로) | 전단 파라미터 20 이상에서 최대 +3.8e-6, **아래로 간 적 없음**(상계) |
| 얇은 극한 — 다항 CPT 오라클(D16 · D26 있는 판, 경계 셋 × 하중 셋) | 1.7e-4 안(차수 14 대 16) |
| SSSS — §23 의 모드별 정확해(압축) | 1e-8 안 |

오라클 자체는 SSSS 에서 §23 의 정확해와 1e-9 로 묶었다. 전단 파라미터 5(크림핑)에서는 두 풀이가
±6e-3 갈린다 — 임계 하중이 A55 쪽으로 다가가며 파장이 한없이 짧아지는 구간이라 어느 유한 기저도
(오라클의 반파 8 까지 포함) 조금 위에 머문다.

**프로토타입에서 틀렸던 것.** 교차 블록 K[φx,φy] 의 D16 · D26 항에 미분 차수를 엇갈려 넣었다
(⟨u,x v,x⟩ 자리에 ⟨u,x v⟩⟨u v,x⟩ 꼴). 등방 · 직교이방은 그 블록이 0 이라 SSSS · 얇은 극한
시험이 다 통과했고, **비등방 얇은 극한이 다항 CPT 오라클보다 18 ~ 30% 낮게** 나와서야 보였다.
에너지 직접 적분 시험이 그 자리를 지킨다.

## 26.4 옛 지시값은 얼마나 틀렸나

도구 응답 1044건 가운데 고정 · 혼합 경계 850건을 풀어 견줬다.

| | 결과 |
|---|---|
| 옛 지시값 / 풀린 값 | **0.79 ~ 3.74배** — 5% 넘게 높았던 것(비보수) 263건, 5% 넘게 낮았던 것 3건 |
| 옛 지배값 / 새 지배값 | 1% 넘게 높았던 것 **412건**, 1% 넘게 낮았던 것 7건, 최대 3.74배 |

가장 크게 틀린 것은 무른 코어 샌드위치다. 코어 전단 크림핑이 지배하면 경계가 거의 상관없는데
강성비는 그것을 모른다.

| 샌드위치 4800×200 전단 | SSSS(정확해) | SSCC | CCSS | CCCC |
|---|---|---|---|---|
| 풀린 FSDT | 278.43 | 278.43 | 278.56 | 278.43 |
| 옛 지시값(0.30.0) | — | 361.5 | 650.9 | 937.6 |
| 옛 지시값(0.30.1 — 항수가 바뀐 뒤) | — | 919.4 | 219.4 | 937.5 |

고정 경계는 단순지지보다 약할 수 없으므로 0.30.1 의 CCSS 219.4 는 그 자체로 틀린 값이었다
(§22.9 에 적은 그대로). 샌드위치 200×200 전단은 CCCC 가 512.5 → 283.5(1.81배)다.

## 26.5 비용과 전후 비교

1044건 합 407 s → 678 s, 중앙값 0.047 → 0.208 s, 99% 3.25 → 3.75 s, 최대 7.25 → 7.97 s 다. 최대와
5 s 넘는 다섯 건은 손대지 않은 SSSS 결합 풀이([45/−45/45] 긴 판)다.

구조 비교(`assert`) — SSSS 170건은 새 칸 `basis` 하나만, 고정 · 혼합 850건은 FSDT 블록 · 지배값 ·
`transverse_shear.note` · 경고 · 가정 문구만 바뀌었다. 관문 · 열 구속 24건은 그대로다.

## 26.6 시험

46건 — 에너지 직접 적분 3, 강형 Lévy–Mindlin 24(경계 넷 × 적층 둘 × 하중 셋), 오라클을 SSSS
정확해에 묶기 1, 얇은 극한 9, SSSS 정확해 1, 거울상 3, 차수 규칙 1, 도구(고정단이 풀린다 —
옛 "지시값" 시험을 바꿨다, 혼합 경계 두 부호, 얇은 판의 강성비, 결정론) 4.

## 26.7 담지 않은 것

- **크림핑 구간의 느린 수렴** — 전단 파라미터가 아주 작으면 파장이 한없이 짧아지는 쪽으로 값이
  내려간다. `convergence_gap` 이 그 크기를 말한다.
- **긴 판의 자유도 상한** — 긴 변이 고정인 a/b ≳ 20 은 `truncated` 다.
- **SSSS 의 결합 FSDT(D16 ≠ 0)가 이제 가장 느리고 덜 정확하다.** 사인 기저는 D16 이 있는 단순지지
  판에서 느리게 수렴해 다항 풀이보다 0.3 ~ 1.7% 높았다(비등방 D16/D11 = 0.3, a/b = 1.5, 전단
  파라미터 10 ~ 1e5 실측). 같은 축약과
  다항 기저로 바꿀 수 있지만 기존 응답이 바뀌므로 따로 정할 일이다.
- 다항 기저에는 반파 번호가 없어 `mode` 가 비어 있다.
