# LaminateAnalyzerMCP 체크리스트

> 정본 체크리스트는 [계획서 §13](docs/mcp_laminate_planning.md)에 있다. 여기는 세션 단위 실행 상태 요약.
> 결정 근거는 [context-notes.md](context-notes.md).

## 2026-07-16 세션 2 (완성: V1 + Phase 4/5 + hwax 기동 실증) — 서버 0.2.0

### 완료

- [x] V1 Tool 4종 — solve_load_response(ε0/κ·유효상수·누출/비틀림/주강성방향·비강성), run_sensitivity_analysis(중앙차분), batch_evaluate_laminates(≤32), generate_design_report(ko/en)
- [x] E400(특이계)·E500(타임아웃) 실트리거 + dominant_coupling_terms 지표
- [x] Phase 4 — sympy 독립 오라클(T·Reuter 변환행렬 경로) 50케이스 rtol 1e-9 대조, 강건성(512 ply·극단 물성·초박층·각도 경계), math_spec.md
- [x] Phase 5 — agent_guide.md, S5 시나리오 로그(두 MCP 실 stdio 세션: materialtwin 실측 E 200 GPa → 단위 브리지 → 하이브리드 적층 분석 → W110 복구 → 리포트)
- [x] hwax 등록 실증 — integrations 심볼릭 링크(in-tree) 전환 → 스캐너 실행(기동 동일 코드 경로) → 카탈로그 v0.2.0 · 빌드 6.1s · 서비스 기동(9117, /health 200) · Caddy 라우트 등록
- [x] Caddy 라우트 구조 실측 — forward_auth(/api/v1/authz) → strip → proxy. 익명 401은 팀 공개 앱의 정상 게이트
- [x] 테스트 103종 전부 통과

### 남은 것

- [x] ~~포털 경유 MCP 접속 마무리~~ — **HEAXHub에 PAT 기능 정식 구현으로 완결** (commit 6221405). Bearer PAT로 Caddy 경유 initialize→tools/list SSE 세션 관통 실증 (§16.6 항목 2·3·4 완료). E2E용 PAT(`laminate-mcp-e2e`, admin, 365d)는 scratchpad `pat.txt`에 1회 출력됨 — 개인 토큰은 `POST /api/v1/auth/tokens`로 직접 발급, 폐기는 `DELETE /api/v1/auth/tokens/{id}`
- [x] ~~GitHub push~~ — 완료 (2026-07-31, v0.4.1·v0.5.0 반영)
- [x] ~~materialtwin HTTP transport~~ — **완료(2026-07-16 밤, 병행 협업)**: 웹앱 /mcp 마운트(SIF v1.1.0, bare-path 수정), 삭제 툴 HTTP 비노출, manifest opt-in → 게이트웨이 자동 합류(도구 147). 게이트웨이 한 세션에서 재료 실측 E→적층 해석 체인 실증(W120 추적, Â11=E/(1-ν²) 일치)
- [x] 계산도구×페르소나 스케일 설계를 **HWAXPortal에 전달** — `HWAXPortal/docs/CALC-TOOLS-FEDERATION-SCALING.md` (불변식 5 + 백로그 A1/A2/G1/G2). 실행 주체는 포털 관제 측
- [x] ~~V2 열/흡습·층별 응력 복원·파손 판정~~ — 완료 (v0.3.0 열휨+크랙차폐, v0.4.0 응력·Tsai-Wu, v0.5.0 흡습)

## 2026-07-31 세션 3 (피로·문헌 벤치마크·체인 완결) — 서버 0.7.1

- [x] P4 문헌 벤치마크 완결 — 교과서 Q 공표값 + Tsai-Pagano 불변량 독립 교차검증(5종)
- [x] estimate_fatigue_life — **부호 보존 성분별 S-N + 표준 Goodman** (초기 FI 기반 설계는
      완전반복을 '무한수명'으로 뒤집는 비보수 결함이라 재설계). 적대 검증 발견 14종 반영
- [x] materialtwin 갭 2건 완료 확인 + **재료→적층 체인 E2E 실증**
      (0/90/45 쿠폰 → ply 카드 역산 → attributes 저장 → laminate 해석, 출처 추적)
- [x] 게이트웨이 운영 이슈 3건 포털 문서 전달(프로세스 수명·G3 재집계·버전 라벨)
- [x] 배포: SIF 0.7.1 · 카탈로그 · 게이트웨이 196 도구 · 완전반복 E2E 검증
- [x] 테스트 212종 통과
- **주의**: 이번 적대 검증은 verify 에이전트가 주간 한도로 전부 실패해 "확인 0건"으로
      보고됐다 — 미검증을 뜻하므로 finder 발견을 직접 재현·판정했다. 워크플로 결과의
      confirmed 수치는 verify 성공 여부와 함께 읽을 것

## 2026-07-30 세션 (V2-1차: 열 휨 + 크랙 차폐, 서버 0.3.0)

- [x] 열탄성: CTE 스키마(α/α1·α2, ppm 착오 W110) + compute_thermal_response(유효 CTE·열곡률·잔류응력·판 휨) + E203
- [x] 동박률 균질화: homogenize_layer (Voigt, α는 강성 가중)
- [x] 크랙 차폐: assess_crack_shielding (터널 G_ss·σ_c·Dundurs·He-Hutchinson 1/4·shear-lag·점탄성 이완) + material.viscoelastic
- [x] 검증: Timoshenko 바이메탈 rel 1e-6, 평형 불변식, Griffith 항등, 단위 브리지 — 테스트 122종 전부 통과
- [x] mcp<2 핀 (2.0이 FastMCP 제거 — materialtwin과 동일 결정), venv 재생성
- [x] ~~라이브 반영~~ — **push 완료(2026-07-31)**: v0.4.1 SIF 재빌드·재기동(/health 0.4.1), 게이트웨이 재기동으로 신규 4종 노출(188 도구). 카탈로그 라벨 0.4.1 동기화(HEAXHub 커밋)
- [x] 층별 기계 응력 복원 + 파손 판정 — recover_ply_stresses (v0.4.0): σ_xyz/σ1σ2τ12 3점 복원, Tsai-Wu R·Max Stress 모드·FPF, ΔT 중첩. [0/90]s FPF=90°횡인장·하중×R→R=1 검증, 테스트 132
- [x] ~~좌굴·check_design_rules~~ — 완료 (v0.5.0: 설계규칙·좌굴·진동·진행성파손·흡습, 적대 검증 19건 수정)

## 남은 것 (2026-07-31 기준)

### 물리 확장 (다음 스프린트 후보)
- [x] ~~층간(ILSS)~~ — v0.6.0 compute_interlaminar_stresses (평형법·2×2 연성계, 계면+내부 극값 여유율)
- [x] ~~샌드위치/FSDT~~ — v0.6.0 횡전단 유연성 R_s(임계모드 정합) + 에너지등가 A55/A44 + 1차 보정
- [x] ~~점탄성 감쇠 합성~~ — v0.6.0 모달 η·Q (MSE, 1차 모드·중립면 정합)
- [x] ~~간이 피로~~ — v0.7.0 estimate_fatigue_life (정규화 FI + Goodman + log_linear/basquin)
- [x] ~~자유 가장자리 박리~~ — v0.10.0 assess_free_edge_delamination (O'Brien ERR 폐형해 +
      계면별 지배 구동력 peel/τyz/τxz). 면내 R=1.33 통과 케이스가 가장자리 여유 0.91 로
      뒤집히는 것을 실측 확인. 도구 26종, 테스트 299
- [x] ~~미시역학~~ — v0.11.0 derive_lamina_from_constituents (ROM·Halpin–Tsai·Chamis·Schapery,
      ξ 극한이 Reuss/Voigt 와 정확히 일치). homogenize_layer 오용 역게이트 동반
- [x] ~~수분 확산 동역학~~ — v0.11.0 compute_moisture_uptake (Fickian 해석해, 흡습/베이크,
      두께방향 분포, delta_C 체인). τ_50 = 0.0492 문헌 일치
- [x] ~~경계조건 확장~~ — v0.11.0 boundary='clamped' (1항 Rayleigh–Ritz). SS 환원 rel 1e-12,
      등방 정사각 k=10.74(정해 10.07 대비 상계 +6.6%)를 W130으로 명시
- [x] ~~지배 파손모드 게이트~~ — v0.11.0 압축 하중 좌굴 침묵 봉쇄(실측 410배 모순),
      열 구속 좌굴 ΔT_cr, panel 미지 키 침묵 차단, 자유단 W130 이 신규 도구 지목
- [x] ~~박리 혼합모드~~ — v0.12.0 거울 분할은 대칭 논증으로 순수 Mode I(정확), 그 외는
      G_Ic~G_IIc 범위. Benzeggagh–Kenane. Suo–Hutchinson 위상각은 수치표라 미탑재
- [x] ~~열잔류 파손·피로 반영~~ — v0.12.0 tsai_wu_with_offset (R 2차식 정해). 진행성 파손은
      단계마다 잔류 재계산, 피로는 평균응력 이동. ΔT=−150K 에서 FPF −81%, 수명 8자릿수 감소
- [x] ~~순응층 부분합성 굽힘~~ — v0.13.0 assess_partial_composite_bending (shear-lag 폐형해).
      UTG/OCA/UTG L=10mm 에서 CLT 10.09배 과대(PC-01 로 조화형 수정). 좌굴·진동수에 교차 게이트
- [x] ~~임의 경계조건 Ritz~~ — v0.14.0 boundary 4글자 코드(S·C 조합 9종). SSSS 는 Navier
      정해로 환원(rel 1e-12), q=λ⁴ 항등식으로 수치적분 독립 검증. 자유변은 강체 모드를
      놓쳐 6.4배 비보수라 E100 거부. 상계 오차 CCCC +6.6% / SSCC +11.6% 를 W130 에 명시
- [x] ~~변위 제어(곡률 지정)~~ — v0.15.0 solve_prescribed_curvature. 자유도 분할 풀이로
      대칭→D·κ, 비대칭→D*·κ 정확 환원. 자유/구속 폭 9.6% 차이. 지름길 M=D·κ 는 +244.8% 과대
- [x] ~~항복·선형성 게이트~~ — v0.16.0 sigma_y + von Mises. PCB Cu 층에서 2.19배 항복 실측
- [x] ~~파손 포락선~~ — v0.16.0 compute_failure_envelope (고정 72방향, 열잔류 포함).
      failure_load 를 되걸면 R=1 검산
- [x] ~~필요 두께 배율~~ — v0.16.0 solve_required_thickness_scale. N_cr ∝ s³ 전 자리 일치,
      목표 4종에 대해 실제 여유 rel 1e-9 검산
- [x] ~~샌드위치 국부 파손~~ — v0.17.0 assess_sandwich_local_failure (주름·딤플링·코어 전단).
      k 계수 폭 0.5~0.825 를 범위로 노출. R_s 경고가 이 도구를 지목하도록 연결
- [x] ~~하중 스펙트럼 Miner~~ — v0.17.0 estimate_spectrum_life. 블록별 지배 성분·임계 ply 가
      갈리는 것을 경고로 노출(손합산이 틀리는 이유)
- [x] ~~패턴층 직교이방~~ — v0.18.0 homogenize_patterned_layer. 등방 균질화로는 스택업 A/B 가
      바이트 동일했다(κ=1.85e-18). 이제 갈리고 안장 형상(warpage 4.6e-15 → 4.43mm)이 나온다.
      E1·ν12·α1 은 기존 도구와 정확 일치, 등방 극한도 일치
- [x] ~~접착 겹치기~~ — v0.19.0 assess_bonded_lap_joint (Volkersen). 겹침 4배에도 피크 불변,
      실효 비율 30%→7.5%. 단일 겹치기 peel 비보수를 W130
- [x] ~~노치 강도~~ — v0.19.0 assess_notched_strength. K_T 폐형해(등방 3.0000000000)와
      조건부 σ_OH 분리. d0 없으면 의도적으로 안 낸다
- [x] ~~준탄성 이완~~ — v0.19.0 solve_stress_relaxation. CLT 0.0% vs 부분합성 62.7% —
      순응층의 역할이 굽힘강성이 아니라 전단 결합임을 두 경로로 보인다
- [ ] **전단 좌굴 Nxy (§22) — 착수** (유보 해제: 다항 Ritz 커널을 넣는다)
      - [x] 정식화 검산 — 에너지를 직접 수치적분해 행렬과 맞댔다(격자 2배마다 4.00배 수렴 =
            적분 오차이고 정식화 오차 아님). 문헌 k=4.000000 · k_s=9.3248(정사각) ·
            a/b=20 → 5.3497(→5.34 점근)
      - [x] **1항은 전단을 아예 못 본다** 를 숫자로 재현(M=N=1 → 고유값 없음) — 유보 이유다
      - [x] 항수 규칙 실측 — M=12 는 a/b≤12 까지 0.08%, a/b=20 에서 **+12.5%**,
            a/b=40 에서 **+80.6%**. Ritz 는 상계라 전부 **비보수** 쪽이다
      - [x] 비등방 수렴 실측 — D16≠0 은 M=N=64 에서도 안 끝난다(강비등방 부호비 7.23→7.66)
      - [x] 커널 `app/solver/plate_ritz.py` — Kronecker 조립·Cholesky 변환·두 격자 수렴
      - [x] `compute_buckling` 에 `loads={"Nx","Ny","Nxy"}` 경로 (기존 load_ratio 경로 불변)
      - [x] 부호 비대칭(±Nxy)·절단 경고(지배 모드가 기저 끝을 **밀 때만**)·CPT 한계·SSSS 외 거부
      - [x] **D16/D26 블록을 에너지 수치적분으로 검산** — 문헌값이 없어 등방 시험으로는 영원히
            검증되지 않는 블록이다. 수렴 차수(4.00배)까지 시험에 고정
      - [x] 순압축이 기존 Navier 폐형해와 **상대차 0** (기준 케이스 값까지) · 방향 대칭 1e-15
      - [x] 고전 상호작용식 `Nx/Nx_cr+(Nxy/Nxy_cr)²=1` 0.07% · 1항 실패 고정 · 결정론
      - [x] 실제 [45/−45/45] 탄소 판에서 **전단 부호에 따라 4.96배** 갈리는 것을 확인
      - [x] 계획서 §22 · agent_guide §25 · 매니페스트 · 인자 계약 173 · v0.24.0
      - [x] 회귀 1012 통과 (+40) · 기존 경로 불변 시험 포함
- [x] **§22.8 게이트를 전단까지** — §22 가 끝나자 서버가 하던 말 **세 군데가 거짓**이 됐다
      ("이 서버는 전단 좌굴을 풀지 못한다" · "좌굴 판정 자체가 불가능하다" · 열 구속 두 자리).
      풀 수 있는데 못 푼다고 말하는 것은 §21 의 거짓 진술과 같은 종류라 정확성 결함으로 처리
      - [x] λ 가 곧 배수라 Tsai-Wu R 과 같은 척도다 — 환산이 필요 없다
      - [x] 실측 — [±45] 0.5mm 150×150 Nxy=20 에서 강도 7.82배 vs 좌굴 **0.0867배(90배 모순)**,
            축 둘 다 인장인 PC2-03 자리 60배, 열 구속 ΔT_cr 1.01 → 0.75 K
      - [x] **부호 규약에서 틀렸고 실측으로 걸렸다** — loads.N 은 압축 음수, Ritz 는 압축 양수.
            "미세 전단이면 폐형해와 같아야 한다" 를 시험으로 박았다(5.07e-13, 차이가 Nxy² 로 줄어듦)
      - [x] swap_xy 경로가 전치한 D 를 Ritz 에 넘기던 것도 함께 고쳤다
      - [x] 옛 거짓을 고정하던 시험 3개 교체 · 2개 추가 · 회귀 1014 통과 · v0.25.0
- [ ] (보류) 채널링 g(α,β) 보정표 — 수기 이식 리스크로 미탑재 유지 (계획서 §17.7.3)
- [x] **§24 고정단 전단 좌굴** (§22 가 E100 으로 거절하던 자리)
      - [x] **기저 고르기에서 함정 하나** — `1 − cos(2mπx/L)` 은 고정단 조건을 만족하지만
            전부 대칭이라 `∫X′X = 0` 이고 **전단에 눈이 먼다**(1항 Ritz 와 같은 실패).
            `cos((m−1)πx/L) − cos((m+1)πx/L)` 로 가면 대칭·반대칭이 번갈아 나온다
      - [x] 조립을 기저와 분리했다 — 1차원 적분 행렬 여섯 개의 Kronecker 곱. **사인 기저로
            부르면 §22 커널과 1e-9 일치**(거울 시험, 비등방·조합하중 포함)
      - [x] 문헌 검증 — CCCC 압축 k **10.0767**(문헌 10.07) · 전단 k_s **14.651**
            (문헌 14.58~14.71, Ritz 상계라 참값은 아래 — 범위로 적었다) ·
            무한띠 전단 **9.062**(문헌 8.98)
      - [x] 에너지 직접 적분 검증 4조합(등방·비등방 × 단순지지·고정단)
      - [x] **기존 1항 경로가 1.0656배 비보수**임을 숫자로 드러냈고, 그 W130 이 이제 정확한
            경로를 이름으로 가리킨다. 1항 경로 자체는 건드리지 않았다(혼합 경계 9종을 지원한다)
      - [x] 혼합 경계(CS·SSCC)와 고정단 FSDT 는 담지 않고 이유를 적었다
      - [x] 시험 19개 추가 · 회귀 1070 통과 · 계획서 §24 · agent_guide §28 · v0.28.0
- [ ] **§23 FSDT — 모드별 정확해로 고치고 전단까지** (유보 해제: 다항 Ritz 가 들어왔다)
      - [x] 모드별 3×3(w·φx·φy) 세우고 **에너지 직접 적분으로 검증** — 등방·직교이방·
            A55≠A44 전부 기계 정밀도 일치(0~2.8e-16)
      - [x] **기존 `1/(1+R_s)` 가 근사였다** — 원통 극한(β=0)과 등방 A55=A44 에서는 정확하지만
            A55≠A44·직교이방에서 갈린다. 측정 전 구간에서 **항상 비보수**:
            허니컴(A55/A44=2.5) **7.6%** · D11/D22=50 에서 12% · 극단 조합 **5.4배**
      - [x] 축약을 재배열해 **안정한 닫힌 형태**를 얻었다 — 수치 축약은 A55=1e18 에서 100%
            틀리는데(큰 수 뺄셈) 재배열은 CPT 극한과 2.9e-16 이다
      - [x] (A) `buckling_ncr_fsdt`·`buckling_ncr_fsdt_scaled`·`_shear_flexibility`의
            `buckling_factor` 를 정확해로 교체. `R_s`·`frequency_factor` 는 그대로 둔다
            (진동수·경고 문턱이 그 정의를 쓴다)
      - [x] (B) 전단 좌굴에 FSDT — D16=D26=0 이면 Ritz 대각 교체로 정확. 전단 없을 때
            폐형해 전 모드 최소와 **1e-16 일치**(독립 두 경로). 실측 샌드위치 순수 전단에서
            **CPT 가 13.5배 비보수**(λ 3780 → 279, 임계 모드 (2,2) → (11,11))
      - [x] **D16/D26 ≠ 0 도 정확히 푼다 (§23.4)** — w·φx·φy 세 장의 3MN 결합 풀이.
            커플링이 회전의 비틀림 곡률로 모드 사이를 묶어 모드별 축약이 안 된다
            - [x] 교차 블록에 **2배를 넣어 비등방 에너지가 3.5% 틀렸다** — `Kxy` 는 [X,Y]·[Y,X]
                  두 자리에 들어가므로 목표 계수의 절반이어야 한다. 에너지 적분이 잡았다
            - [x] 검증 셋 — 에너지 적분(2차 수렴) · D16=D26=0 에서 대각 방식과 1e-9 ·
                  A55→∞ 에서 CPT 와 1e-6(cond 1e13 이라 그 이상은 기대할 수 없다)
            - [x] 비용을 자유도로 묶었다 — `RITZ_FSDT_DOF_CAP = 2400`, 972 자유도 eigh 120ms
            - [x] **전단 두 부호 모두 FSDT 로 푼다** — 약한 쪽에 보정을 안 걸면 지배값이
                  3.9% 비보수다. 실측 ±45 판에서 주어진 부호만 보면 5.1배 비보수
      - [x] 경로 어긋남 두 개를 같이 고쳤다 — `buckling_factor` 가 아직 근사여서
            `solve_required_thickness_scale` 검증이 1.2% 갈렸고, `test_required_scale_cube_law`
            가 근사 항등식 `s³/(1+s²R_s)` 를 고정하고 있었다(실체 교차로 교체)
      - [x] 단계적 항수 증가는 **넣지 않았다** — 무른 코어에서 모드가 축퇴되어 기저를 4배
            늘려도 값이 0.67% 만 움직인다. 두 격자 보고로 충분하다
      - [x] 시험 16개 추가 · 회귀 1045 통과 · 계획서 §23 · agent_guide §27 · v0.26.0
- [x] ~~기하 비선형 (V3)~~ — v0.8.0: compute_bistable_shapes(Hyer 쌍안정·임계 판 크기)
      + compute_large_deflection(von Karman, movable/immovable) + compute_postbuckling
      + 선형 도구 유효범위 게이트(thermal warpage w/h>0.3 → W130). 도구 24종
- [x] ~~V3 적대 검증~~ — v0.9.1: 후보 23건 중 확정 13/반증 7. γxy⁰ 자유도 추가(허위 쌍안정 제거),
      κxy 게이트(대리지표→실제 곡률), 형상별 에너지 장벽, 좌굴후 강성비 R 반영,
      막 컴플라이언스 3×3 역행렬, 세장판·한계안정성 경고, E501 누출 차단. 테스트 281
- [x] ~~V3 배포~~ — 2026-08-28: push → SIF 재빌드 → 인스턴스 교체(9152→9236, 0.7.2→0.9.1)
      → Caddy 재등록 → 게이트웨이 자동 재집계(도구 구성 변경 0→25, 연합 총 260종).
      MCP·REST 양 표면 라이브 검증, 결정론 응답 해시 동일 확인.
      HEAXHub 오버레이 manifest 도 리포 정본으로 동기화(0.7.2·11종 → 0.9.1·25종)
- [x] ~~재료 전단 비선형~~ — v0.9.0 solve_nonlinear_shear_response (Hahn–Tsai 할선 고정반복,
      구성식 잔차 1e-11, [±45] τ=Nx/2h 폐형해 일치, 선형 도구 역게이트). 도구 25종, 테스트 269

### 품질·플랫폼
- [x] ~~P4 문헌 벤치마크~~ — v0.7.0 완결 (교과서 Q 공표값 + Tsai-Pagano 불변량 독립 교차검증)
- [ ] cae00 오프라인 배송 방식에 포함 (§16.6 항목 5)
- [ ] G3 게이트웨이 재집계 (포털 백로그) — 인스턴스 교체 시 도구 목록 미갱신
- [ ] 게이트웨이 프로세스 관리 (systemd 등) — 세션 종속 기동의 취약성 실측됨
- [x] ~~materialtwin 갭 2건~~ — 병행 작업으로 완료 확인 (orientation 파라미터·get_material 노출, update_material attributes 얕은 병합)
- [ ] (선택) HEAXHub 프론트 PAT 관리 UI

## 2026-07-16 세션 1 (MVP + hwax 등록 준비) — 서버 0.1.0

- [x] Phase 0~3 + HTTP transport 선행 + .mcp.json 상호 등록 + manifest schema v2 검증 (상세는 git 로그와 계획서 §13)

## 세션 4 — 적대 검증 2차 라운드 (2026-08-29, v0.20.0)

- [x] PC-01 부분합성 결합을 조화형으로 (선형은 중간 구간 2.4~6.1배 비보수)
- [x] NC-01/GATE-05 두께 배율이 횡전단 유연성을 함께 푼다 (3차식 고정 400회 이분법)
- [x] GATE-01/NC-02/GATE-02/GATE-06 안정성 게이트 (panel 침묵·주응력·횡전단 보정·M/h 규모)
- [x] NC-03/GATE-04 샌드위치 지배 모드 (코어 전단 독립 후보·면재 여유에서 코어 제외)
- [x] NC-05 자유단 박리 headline 에 개시 변형률·여유 + 여유<1 경고
- [x] NC-07 쪼갠 코어를 구간으로 병합 (기하평균 경계·직렬 조화평균 G)
- [x] GATE-03 열 구속 좌굴이 y축 압축도 푼다 (x↔y 교환)
- [x] GATE-07/08 변위 제어 체인 (applied_strain_x 스칼라·항복 게이트 이식)
- [x] GATE-09 흡습 균일도 측정 + 균일 delta_C 가정 명시
- [x] F1 포락선 이방비 0 나눗셈
- [x] DIF-01 작은 τ 에서 폐형해 분기 (500항 급수는 τ=1e-8 에서 97% 오차)
- [x] compute_buckling margin 에 보정 여유 병기 (검증 중 발견, 1.87배 낙관)
- [x] 테스트 506개 통과 · 문서 §19.25 · v0.20.0
- [ ] 배포 (HEAXHub 스캐너 → SIF → 게이트웨이 재집계)

## 세션 5 — 적대 검증 3차 라운드 (2026-08-29, v0.21.0)

- [x] PC2-01 부분합성을 N층 Newmark 정해로 일반화 (계면 여러 개)
- [x] PC2-02 EA·EI 규약을 1D 로 통일 (평행축 항등식 12자리)
- [x] PC2-02/07 코어 탐지 — 최외곽 오염 제거·각도 변환
- [x] PC2-04 이완 경로 g13 + RLX-01 bend_axis
- [x] PC2-01 계열 좌굴 — FSDT 전모드 최소 + 다중해상도 모드 탐색
- [x] SW-01/02/03 샌드위치 — 재료축 Tsai-Wu·x/y 방향·전단 합력
- [x] LJ-01/02 Volkersen 비대칭 항 + 오버플로
- [x] NT-01 노치 비 물리 상한
- [x] DIF-D1 탈습 프로파일 여집합
- [x] PC2-04/05/06, DOC-01 문서·경고 정합
- [x] 테스트 547개 · 결정론 10경로 확인 · 문서 §19.26 · v0.21.0
- [ ] 배포

## 세션 6 — MCP 인자 설명 (2026-10-31, 포털 B37 §2-1)

- [x] 바꾸기 전 인자 계약 고정본 뜨기 (`tests/fixtures/mcp_arg_contract.json`, main 2d35565)
- [x] 허용값을 코드 상수로 올리기 (DETAIL_MODES · FATIGUE_DETAIL_MODES · BEND_AXES · WIDTH_MODES)
- [x] 도구 넷 · 인자 22개에 inputSchema description (Annotated + Field)
- [x] 시험 — 설명 빠짐 0 · 인자 계약 불변 · 허용값이 상수와 일치 (`tests/test_mcp_arg_descriptions.py`)
- [x] 전체 회귀 581개 통과 · 응답 결정론 불변
- [x] dev SIF 교체 후 게이트웨이 `/tools-map` arg_scores 확인 (described 22, 넷이 worst 에 없음)

## 세션 7 — 인자 설명 앱 전체 확장 (2026-11-07)

- [x] 38 도구 전체 인자 계약 고정본 (`_meta.captured_from` = 113405d, description 미포함)
- [x] 남은 허용값 상수화 (EDGE_CONDITIONS · MICRO_MODELS · MOISTURE_MODES · JOINT_TYPES ·
      ENVELOPE_PLANES · REPORT_LANGUAGES · EVAL.CRITERIA_KEYS)
- [x] `("auto","full")` 중복 정리 — 피로·층간전단이 DETAIL_MODES_AUTO_FULL 하나를 읽는다
- [x] 나머지 34 도구 · 114 인자에 설명 → 앱 전체 136/136
- [x] 시험을 앱 전체로 — 도구 누락 금지 · 공유 설명 재사용 · 자유변 주의 전파 · 상한이 상수에서
- [x] 회귀 736개 통과 · 결정론 불변
- [ ] dev SIF 교체 후 게이트웨이 described 확인 — **지금은 172/172 이다**(그 뒤 파괴역학
      5종이 붙었다). 배포 시점의 수로 볼 것

## 세션 8 — 파괴역학 A등급 (2026-11-07, 단계적)

사용자 결정: A등급(폐형해) 전부를 단계적으로, B등급(피팅 상수 종속)은 분리 보고.

- [x] **1단계 — 균열선단 장·소성** (`app/solver/cracktip.py`, `assess_crack_tip_field`)
      K=Yσ√(πa) · Williams(K-장+T-응력) · 소성역 셋(Irwin·보정역·Dugdale) · CTOD ·
      J=K²/E′ · HRR 반지름 의존 · ASTM E399 · r_p/B 구속 · r_p/a 영역
      등방 전용 게이트, I_n 미제공 시 절대 진폭 안 냄. 시험 29개.
- [x] **2단계 — 취성 파괴** (`app/solver/brittle.py`, `assess_brittle_fracture`)
      a_c=(1/π)(K_Ic/Yσ)² · σ_c 역함수 · Weibull P_f·체적효과 · SCG 적분(n=2 로그 가지) ·
      수명 허용응력 역산 · **정적 피로 교차 게이트**. 시험 45개.
- [x] **3단계 — 복합재·계면** (`app/solver/interface_crack.py`, `assess_interface_crack`)
      Sih–Paris–Irwin 직교이방 G–K(등방 환원 1/E) · 진동지수 ε·cosh² 항등식 ·
      모드비 기준길이 의존 Δψ=ε·ln(ℓ₂/ℓ₁) · 멱법칙 + BK 두 기준 엇갈림 경고 ·
      R-곡선(B등급 분리 보고) · ±θ 계면 α=β=0 오독 방지. 시험 43개.
- [x] **4단계 — B등급 분리 보고** (`app/solver/crack_growth.py`, `assess_crack_growth_rate`)
      Paris da/dN·반복수 적분(m=2 로그 가지) · 문턱 결함크기 · Walker 응력비 ·
      임계 결함크기 교차 게이트 · **문턱-반복수 모순 게이트** · 러프니스 지표(예측 아님).
      모든 블록에 confidence: requires_fitted_constants. 시험 32개.
- [x] 계획서 §20 (A/B/C 등급 구분과 판단 기록) · agent_guide §23 · 매니페스트 42종 · v0.22.0
- [x] 회귀 905개 통과 · 인자 설명 166/166
- [ ] 푸시·배포 (포털의 Drive 올리기 알림 대기 — **푸시가 SIF 재빌드를 부른다**)

## 세션 9 — StepForge 형상 연계 (2026-11-07)

실측으로 확인한 것 — StepForge 에 **솔버가 없다**(185종 중 응력·해석 0). 메시는 짜지만
풀지 않는다. 그런데 **연계는 이미 살아 있었다** — 포털 절차 R1 이 `bend_profile` → 이 서버로
2026-09-14 부터 실주행 중이고, `stackup_profile` 은 이 서버의 `laminate` 모양을 보고 만들어졌다.

- [x] StepForge 실호출로 `for_laminate_analysis` 모양 확인 (main 47cd7a1, 포트 9520)
- [x] 끊어진 네 군데 확정 — `angle_deg` 없음 · 물성 없음 · `panel {"L1": √면적}` 키·값 불일치
- [x] 종횡비 상실의 오차 **방향이 도구마다 반대**임을 실측 (좌굴 보수 18.6배 / 순응층 비보수 5.82배)
- [x] intake 도구 `build_laminate_from_geometry` — 받거나 거절, 반쯤 채운 laminate 금지
- [x] 체인 시험 — 만든 laminate 가 compute_buckling·recover_ply_stresses 에 실제로 통함
- [x] R1 길 시험 — bend_profile → prescribed_curvature → brittle_fracture
- [x] 회귀 935개 통과 · 인자 설명 171/171
- [x] StepForge 에 `outline` 실제 치수(L1·L2) 요청 → **그쪽이 넣어 줬다**
      `panel {"L1": 장변, "L2": 단변, "equivalent_square": √면적}`
- [x] **왕복 교섭에서 내 결함 네 개가 드러났다** (네 번 다 상대가 꼼꼼해서였다)
      ① `L1→Lx` 조용한 매핑 — 세장판 N_cr **4.0배** 오차. `load_axis` 로 명시하게 바꿨다
         (순응층 게이트는 min(a,b) 라 영향 없음을 실측)
      ② 새 모양의 `L1` 을 √면적으로 오독 — **면적 18배**. `equivalent_square` 유무로 모양 판별
      ③ `geometry_notes` 가 `stackup.notes` 를 올린다고 **상대에게 거짓으로 말했다** — 올리지
         않았다. 실제로 올리게 고치고 기록을 정정했다. 코드를 보지 않고 기억으로 말한 것이다
      ④ `laminae[].material` 대안을 조용히 받고, 값이 다르면 한쪽을 말없이 버렸다 — 없앴다
- [x] 양방향 소비자 계약 — 그쪽 `CONSUMERS` 표(유지할 칸) + 내 `STEPFORGE_FIELDS_READ`
      거울(만지는 칸). 계측 dict 로 선언과 실제 조회를 맞대는 시험이 드리프트를 실제로 잡는다
      (`axis_agreement` 주입으로 실패하는 것 확인). 값 출처 25 · 진단용 1 · 겹침 0
- [x] 원천이 내지 않는 것은 받지 않는다 — `outline.notes` 분기 제거(그쪽이 영영 안 낸다고 확인),
      `material` 대안 제거(진단용으로만 남김). `panel` 의 모르는 키를 E100 으로 실패시키는
      태도와 같게 맞췄다
- [x] 회귀 964개 통과 · 인자 설명 172/172
- [x] 계획서 §21 · agent_guide §24 · 매니페스트 43종 · v0.23.0
      (§21 이 도구를 하나 늘렸는데 매니페스트가 42종으로 남아 있었다 — 포털이 읽는 자리다)
- [x] **광고한 표면과 실제 표면 맞대기** (`tests/test_advertised_surface.py`)
      README 가 **21종**에 멈춰 있던 것을 전수 조회로 찾았다(22종이 빠져 있었다).
      매니페스트·README·REST·health·버전을 살아 있는 도구와 맞대는 시험 8개를 두고,
      네 가지 드리프트(수 되돌림·도구 삭제·없는 도구 광고·버전 어긋남)를 주입해 **실제로
      실패하는 것**을 확인했다. 손으로 세는 것은 다음에 또 빠뜨린다
- [x] **비정사각 픽스처 4종 주행 — 막힘 해제** (StepForge D-679 착지, main d2f3c30)
      **포트는 적지 않는다** — 재배포마다 허브가 새로 준다(9520→9524→9525→9526→9527 …).
      부를 일이 있으면 게이트웨이(`heax-step_forge` · :9110)를 쓴다
      - [x] 그쪽이 알려 준 **라이브 실측값 그대로** 내 쪽을 끝까지 돌렸다 — 그쪽 작업공간에
            상태를 만들지 않고 할 수 있는 검증이다(`project_id` 가 필요해 프로젝트를 만들어야
            하므로 호출은 하지 않았다). 300×16.1 판: panel {L1 300 · L2 16.1 ·
            equivalent_square 69.498} → `stepforge_L1_L2` · Lx 300 · Ly 16.1 · 면적 4830 정확
      - [x] 선언된 panel 꼴 셋 전부 — null → `absent` · {equivalent_square} → `equivalent_square`
            · {L1,L2,equivalent_square} → `stepforge_L1_L2`
      - [x] 체인 끝까지 — 순압축 N_cr 981.7(모드 19,1) · 전단 λ 1313(항수 27 = ceil(1.4×18.6),
            수렴·미절단). §22 전단 좌굴까지 통한다
      - [x] L 자 외형 fill 게이트 — 1.0·0.95 침묵 / 0.8·0.5 경고. 타원은 fill=π/4=0.785 로 걸린다
      - [x] 30° 회전판 자세 불변 — `data`·`warnings` 바이트 동일, 전단 λ 가 모든 자리까지 같다.
            `payload_hash` 는 입력이 다르니 달라지는 것이 맞다
      - [x] `outline.L1_axis` 를 응답에 **올린다** — 그쪽이 "하중축은 이걸 보고 정하라" 고 했다.
            값으로 쓰지 않지만 load_axis 경고가 스스로 완결된다(값 출처 26 · 진단용 1)
      - [x] 그 과정에서 내 결함 하나 — 방향 벡터를 **치수 판정 `_num`(양수만)** 으로 걸러
            `[1,0,0]` 이 버려졌다. 치수와 방향은 다른 판정이다
      - [x] **비직사각 실제 외곽 셋을 받아 박았다** (StepForge 라이브, 내가 청해서 받음)
            ㄱ자 fill 0.4667(넓이 2800 — 모서리 20×20 을 공유한다. 내 암산 3200 이 틀렸다) ·
            타원 fill 0.785397(π/4 와 1.5e-6) · **폰 디스플레이 fill 0.9948 → 조용**
            (둥근 모서리까지 경고하면 경고가 쓸모를 잃는다). 셋 다 체인 끝까지 통한다
      - [x] 계약 성질도 박았다 — `equivalent_square² = area`(1e-9) · `area/(L1·L2) = fill`
            (1e-8) · 타원 넓이 = π·a·b(1e-9). 뜻이 또 바뀌면 여기서 걸린다
      - [x] 포트 유랑의 까닭 확인 — 재배포마다 허브가 새 포트를 준다. **바뀌지 않는 길은
            게이트웨이**(`heax-step_forge` · :9110)다. 메모리에 남기고 내 기록에서 포트를
            지웠다 — 숫자를 적어 두면 세션마다 고치게 된다
- [ ] 푸시·배포 — **포털이 2026-11-07 에 "아직이다, 계속 붙들어 달라" 고 확인**(사용자가 dev
      에서 한 줄 돌리기를 기다리는 중, 점검 --dry-run 통과·열쇠 50e5c120…). 끝나면 알려 준다
