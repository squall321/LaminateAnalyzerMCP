# LaminateAnalyzer MCP 서버 — FastMCP tool 등록과 guide 리소스 (계획서 §6.2, §6.6)
from __future__ import annotations

from itertools import product
from typing import Annotated, Any, get_args

from mcp.server.fastmcp import FastMCP
from mcp.server.transport_security import TransportSecuritySettings
from pydantic import BaseModel, ConfigDict, Field, model_serializer
from mcp.types import ToolAnnotations

from app import config, units
from app import schemas as SC
from app.errors import CATALOG, item
from app.services import envelope as ENV
from app.services import pipeline as PIPE
from app.services import evaluation as EVAL
from app.services import reference_cases as REF
from app.solver import plate_navier as NAV

_INSTRUCTIONS = """적층 복합재 중립면·ABD·평가 지표를 결정론적으로 계산하는 서버.
- 진입점은 analyze_laminate (검증→ABD→중립면→지표 원샷). 완전한 입력 예시는 get_reference_cases로 확인.
- laminae[0]이 최하단(bottom) ply. 각도는 deg, +x→섬유1축 CCW 양수. N/M은 단위 폭당 물리량.
- unit_system 필수: "SI"(Pa·m·kg/m³) 또는 "SI_mm"(MPa·mm·t/mm³).
- ABD를 직접 암산하지 말고 반드시 이 서버로 계산할 것. 응답의 assumptions와 warnings를 사용자에게 전달할 것."""

# HTTP 모드는 loopback에만 바인드되고 신뢰 경계는 앞단 프록시(HEAXHub Caddy)다.
# 프록시 체인이 Host를 포털 도메인으로 전달하므로 Host 검증(DNS rebinding 보호)은
# 여기서 끄고, 외부 노출 차단은 127.0.0.1 바인드로 보장한다 (계획서 §16.6 검증 항목).
# **stateless HTTP**(2026-11-27 사용자 결정 — 포털 mcp-modernize 1단계): 요청마다 따로 서고
# 세션을 들고 있지 않는다. 그래서 서버 → 클라이언트 채널(elicitation · sampling ·
# list_changed 알림 · roots)은 쓸 수 없는데, 이 서버는 하나도 쓰지 않는다 — 계산은 인자만으로
# 끝난다. 시험이 원천에서 그 호출이 생기지 않는 것을 지킨다.
mcp = FastMCP(
    config.SERVER_NAME,
    instructions=_INSTRUCTIONS,
    transport_security=TransportSecuritySettings(enable_dns_rebinding_protection=False),
    stateless_http=True,
)


# ── MCP 도구 표지 (2026-11-11) ────────────────────────────────────────────────
# **네 값 모두 실측이다.** 게이트웨이가 이름의 `run` 으로 `run_progressive_failure`·
# `run_sensitivity_analysis` 를 '쓰기' 로 판정해 운영자 확인 카드를 띄우고 있었다(포털 HP-53).
# 실제로는 이 서버의 **43종 전부**가 읽기다 —
#   readOnlyHint   : app/ 전체에 파일 쓰기·네트워크·DB·서브프로세스·스레드가 **하나도 없다**
#   destructiveHint: 지우거나 되돌릴 수 없게 바꾸는 것이 없다
#   idempotentHint : 같은 입력이면 바이트 동일(두 번 불러 확인, 호출 순서도 무관)
#   openWorldHint  : 바깥 세계를 읽지 않는다 — 물성·형상도 **인자로** 받는다
# 표지가 거짓이 되지 않게 시험이 둘을 본다(원천에 쓰기 원시어가 없다 · 불러도 전역이 안 바뀐다).
READ_ONLY = ToolAnnotations(readOnlyHint=True, destructiveHint=False,
                            idempotentHint=True, openWorldHint=False)


class ServerInfo(BaseModel):
    """get_server_info 의 응답 꼴(포털 계약 C7) — 추가 칸을 허용한다."""
    model_config = ConfigDict(extra="allow", json_schema_extra=ENV.no_titles)
    server: str
    server_version: str
    engine_version: str
    unit_systems: dict[str, Any]
    limits: dict[str, Any]
    conventions: dict[str, Any]
    error_codes: dict[str, str]
    input_schemas: dict[str, Any] = Field(description="인자의 칸 전체 스키마(laminate 등)")
    determinism: str


class ReferenceCases(BaseModel):
    """get_reference_cases 의 응답 — 목록(cases · usage), 한 건(case_id · input · expected ·
    tolerance), 모르는 id(error) 셋 중 하나다."""
    model_config = ConfigDict(extra="allow", json_schema_extra=ENV.no_titles)
    cases: list[dict[str, Any]] | None = None
    usage: str | None = None
    case_id: str | None = None
    description: str | None = None
    input: dict[str, Any] | None = None
    expected: dict[str, Any] | None = None
    tolerance: Any = None
    error: Any = None

    @model_serializer(mode="wrap")
    def _present_only(self, handler):
        # 꼴이 셋이라 칸이 다 선택이다 — 받은 칸만 내야 구조 결과가 글 결과와 같은 말을 한다
        return {k: v for k, v in handler(self).items()
                if k in self.model_fields_set or k in (self.model_extra or {})}


def _alts(values) -> str:
    """허용값 목록을 설명에 넣을 꼴로 — 서버 안내문과 같은 "a"|"b" 표기."""
    q = chr(34)
    return "|".join(f"{q}{v}{q}" for v in values)


def _enum(values):
    """닫힌 어휘를 인자 스키마의 enum 으로 알린다(포털 계약 C3) — 받는 타입은 그대로 둔다.

    `Literal` 로 걸면 SDK 가 우리 함수보다 먼저 거절해, E 코드 envelope 와 그 안내문(예: 자유변
    'F' 를 왜 받지 않는지)이 일반 검증 문구로 바뀐다. 그래서 스키마에만 싣고 검증은 서버가 한다
    (context-notes 결정 11). 선택 인자면 null 가지가 아닌 쪽에, 목록이면 원소에 싣는다.
    """
    vals = list(values)

    def extra(schema: dict) -> None:
        for branch in schema.get("anyOf", [schema]):
            if branch.get("type") == "string":
                branch["enum"] = vals
            elif branch.get("type") == "array":
                branch.setdefault("items", {})["enum"] = vals
    return extra


def _range(minimum=None, maximum=None, exclusive_minimum=None, exclusive_maximum=None):
    """받는 범위를 인자 스키마에 알린다(포털 계약 C4) — 받는 형은 그대로 두고 검증은 서버가 한다.

    범위는 서버가 실제로 거르는 것과 같게 적는다(첨자의 위끝은 ply 상한에서 읽는다). 선택 인자면
    null 이 아닌 가지에 싣는다.
    """
    keys = {"minimum": minimum, "maximum": maximum,
            "exclusiveMinimum": exclusive_minimum, "exclusiveMaximum": exclusive_maximum}
    keys = {k: v for k, v in keys.items() if v is not None}

    def extra(schema: dict) -> None:
        for branch in schema.get("anyOf", [schema]):
            if branch.get("type") in ("number", "integer"):
                branch.update(keys)
    return extra


_POSITIVE = _range(exclusive_minimum=0)
_PLY_INDEX = _range(minimum=0, maximum=config.MAX_PLIES - 1)        # 0 ≤ k < ply 수
_INTERFACE_INDEX = _range(minimum=0, maximum=config.MAX_PLIES - 2)  # 0 ≤ k < ply 수 − 1
_CORE_INDEX = _range(minimum=1, maximum=config.MAX_PLIES - 2)       # 안쪽 ply 만(0 < k < n − 1)


def _literal_values(model, field: str) -> list:
    return list(get_args(model.model_fields[field].annotation))


# laminate 의 얕은 스키마(포털 계약 C5) — 맨 위 칸과 ply 칸의 이름 · 형 · 한 줄 뜻만 싣는다.
# 9 KB 인 pydantic 모델을 laminate 를 받는 도구 36개에 그대로 실으면 tools/list 가 약 70 KB →
# 394 KB 가 된다(게이트웨이 2,000 도구 속에서는 그것이 곧 모델의 문맥이다). 선택 칸 전체는
# get_server_info 의 input_schemas.laminate 가 낸다. 값은 모델과 상수에서 읽는다.
_LAMINATE_SHALLOW = {
    "type": "object",
    "required": ["unit_system", "laminae"],
    "additionalProperties": False,
    "properties": {
        "unit_system": {"type": "string", "enum": list(units.SUPPORTED_UNIT_SYSTEMS),
                        "description": "단위계 — SI = Pa·m·kg/m³, SI_mm = MPa·mm·t/mm³"},
        "laminae": {
            "type": "array", "minItems": 1, "maxItems": config.MAX_PLIES,
            "description": "ply 목록 — [0] 이 최하단",
            "items": {
                "type": "object", "required": ["thickness", "angle_deg", "material"],
                "properties": {
                    "thickness": {"type": "number", "exclusiveMinimum": 0,
                                  "description": "두께 (SI m · SI_mm mm)"},
                    "angle_deg": {"type": "number",
                                  "description": "적층각 [deg] — +x → 섬유 1축, CCW 양수"},
                    "material": {
                        "type": "object", "required": ["type"],
                        "properties": {"type": {"type": "string", "enum": [
                            *_literal_values(SC.IsotropicMaterial, "type"),
                            *_literal_values(SC.Orthotropic2DMaterial, "type")]}},
                        "description": ("물성 — isotropic 이면 E · nu, orthotropic_2d 면 E1 · E2 · "
                                        "G12 · nu12 가 필수다. 선택 칸은 get_server_info 의 "
                                        "input_schemas.laminate")}}}},
        "name": {"type": "string", "description": "적층안 라벨"},
        "reference_output": {"type": "string",
                             "enum": _literal_values(SC.Laminate, "reference_output"),
                             "description": "중립면 대표 표기 기준(세 표기는 모두 반환된다)"},
    },
}


def _object(shape: dict):
    """구조를 아는 객체 인자를 스키마로 알린다(포털 계약 C5) — 받는 형은 dict 그대로라 검증은
    서버가 한다(결정 11). 선택 인자면 null 이 아닌 object 가지에 싣는다."""
    def extra(schema: dict) -> None:
        for branch in schema.get("anyOf", [schema]):
            if branch.get("type") == "object":
                branch.update(shape)
    return extra


def _keys(keys, *, closed: bool = False, required=(), strings=("geometry",)):
    """칸 이름과 형만 아는 객체 — 값은 숫자, 형상 이름(geometry)만 글자다.

    `closed` 는 서버가 모르는 칸을 **실제로 거를 때만** 켠다(재 본 것만 — panel · Ritz 하중 ·
    core · adhesive · 층간 fracture). 거르지 않는 객체에 닫혔다고 적으면 거짓이 된다.
    """
    shape = {"type": "object",
             "properties": {k: {"type": "string" if k in strings else "number"} for k in keys}}
    if required:
        shape["required"] = list(required)
    if closed:
        shape["additionalProperties"] = False
    return _object(shape)


_laminate_schema = _object(_LAMINATE_SHALLOW)


def _laminates_schema(schema: dict) -> None:
    """laminate 목록 인자 — 원소마다 같은 얕은 스키마다."""
    schema["items"] = dict(_LAMINATE_SHALLOW)


_NM = {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3}
_LOADS_NM = _object({"type": "object", "properties": {
    "N": {**_NM, "description": "[Nx, Ny, Nxy] 단위 폭당 힘/길이"},
    "M": {**_NM, "description": "[Mx, My, Mxy] 단위 폭당 모멘트"}}})
_PANEL_LXLY = _object({"type": "object", "required": list(PIPE.PANEL_KEYS),
                       "additionalProperties": False,
                       "properties": {k: {"type": "number", "exclusiveMinimum": 0}
                                      for k in PIPE.PANEL_KEYS}})
_K_IC = _keys(("K_Ic",))
_MATERIAL_MAP = _object({"type": "object", "additionalProperties":
                         _LAMINATE_SHALLOW["properties"]["laminae"]["items"]["properties"]["material"]})


# 경계조건으로 받는 값 — 이름 둘과 S·C 네 글자 16종(세 도구가 전부 받는 것을 쟀다. 자유변 F 는
# 서버가 까닭과 함께 E100 으로 거절한다)
_BOUNDARY_VALUES = (*NAV.BOUNDARIES, *("".join(c) for c in product("SC", repeat=4)))


# 인자 설명(inputSchema 의 description) — 클라이언트 LLM 과 포털 절차 화면이 도구 설명과 함께
# 인자마다 이 글을 읽는다(포털 B37 · 게이트웨이 /tools-map 의 arg_scores). 허용값·상한은 코드
# 상수에서 읽는다 — 손으로 적은 값은 낡는다. 긴 규칙은 복사하지 않고 도구 설명을 가리킨다.
_A_LAMINATE = (
    f'적층 정의 객체 {{"unit_system": {_alts(units.SUPPORTED_UNIT_SYSTEMS)}, '
    f'"laminae": [{{"thickness", "angle_deg", '
    f'"material"}}, ...]}}. laminae[0] 이 최하단 ply, angle_deg 는 +x→섬유1축 CCW 양수다. '
    f'단위는 unit_system 이 정한다(SI = Pa·m, SI_mm = MPa·mm). 완전한 예시는 '
    f'get_reference_cases, 칸의 뜻은 validate_laminate_input 으로 확인한다. 물성의 선택 칸 '
    f'전체(열 · 흡습 · 강도 · 피로 · 점탄성 등)의 스키마는 get_server_info 의 '
    f'input_schemas.laminate 에 있다.')
_A_INCLUDE = f"반환할 블록만 고른다 — {_alts(PIPE.VALID_INCLUDE)} 중 여럿. 생략하면 전부 낸다."
_A_NEUTRAL_AXIS_MODE = (f"중립면 정의 — {_alts(PIPE.NA_MODES)}. clt_weighted 는 ABD 기준 "
                        f"가중 중립면, beam_equivalent 는 단위 폭 보 등가다.")
_A_INCLUDE_ABD_6X6 = "참이면 A·B·D 를 6×6 한 덩어리로도 함께 낸다(3×3 블록은 그대로 낸다)."
_A_INCLUDE_DEBUG = "참이면 중간값·계산 시간을 debug 블록에 담는다. 결정론 계약에서 제외되는 유일한 블록이다."

_A_LOADS = ('단위 폭당 하중 {"N": [Nx, Ny, Nxy], "M": [Mx, My, Mxy]} — N 은 힘/길이, M 은 '
            '모멘트(=힘). 생략하면 0 이다. 압축은 음수다.')
_A_DELTA_T = "온도 변화 [K] — 주면 열하중을 중첩한다. 전 ply 에 CTE(alpha1·alpha2)가 필요하다."
_A_DETAIL = (f"반환 상세도 — {_alts(PIPE.DETAIL_MODES)}. auto 는 ply 가 "
             f"{config.SUMMARY_PLY_LIMIT} 개를 넘으면 임계 상위 {config.SUMMARY_TOP_N} 개만 "
             f"내고 truncation 을 붙인다.")
_A_PANEL = (f'판 크기 {{{", ".join(_alts([k]) for k in PIPE.PANEL_KEYS)}}} (양수, 길이 단위) — '
            f'**압축 하중이면 반드시 준다.** 주면 강도·좌굴 여유를 같은 척도로 정렬해 '
            f'governing_mode 를 낸다. 없으면 W130 으로 경고만 한다.')

_A_LOADS_MAX = ('사이클 한쪽 끝의 단위 폭당 하중 {"N": [...], "M": [...]} — loads 와 같은 꼴·단위다.')
_A_LOADS_MIN = ("사이클 다른 끝의 하중. 생략하면 0 이라 영-인장(R=0) 이고, 완전반복은 부호 반대 "
                "하중을 준다. 두 인자의 순서는 결과를 바꾸지 않는다.")
_A_FATIGUE_DETAIL = (f"반환 상세도 — {_alts(PIPE.DETAIL_MODES_AUTO_FULL)}. 이 도구는 summary 를 "
                     f"받지 않는다.")

_A_KAPPA = ("지정 곡률 [κx, κy, κxy] (1/길이) — 자유로 둘 성분은 null 이다. bend_radius 와 "
            "동시에 쓸 수 없다.")
_A_BEND_RADIUS = "굽힘 반경(길이 단위, 양수) — κ = 1/R 로 bend_axis 축에 건다. kappa 와 동시에 쓸 수 없다."
_A_BEND_AXIS = f"굽힘 축 — {_alts(PIPE.BEND_AXES)}. bend_radius 와 함께 쓴다."
_A_WIDTH = (f"폭 구속 — {_alts(PIPE.WIDTH_MODES)}. free 는 M_y=0(자유 폭), constrained 는 "
            f"κ_y=0(구속 폭)이고 **두 경우 답이 다르다** — 실제 지그가 어느 쪽인지 확인할 것.")
_A_EPSILON0 = "지정 중립면 변형률 [εx, εy, γxy] (무차원) — 자유로 둘 성분은 null 이다. 생략하면 전부 자유다."
_A_PRESC_LOADS = ('자유 자유도에 걸 단위 폭당 하중 {"N": [...], "M": [...]} — 지정된 자유도의 '
                  '힘은 반력으로 풀리므로 여기 적지 않는다. 생략하면 0 이다.')

# ── 나머지 34 도구 (앱 전체 확장) ─────────────────────────────────────────────
_A_MODE_NA = _A_NEUTRAL_AXIS_MODE
_A_CRITERIA = (f'합격 기준 객체 — 받는 키는 {{{", ".join(_alts([k]) for k in EVAL.CRITERIA_KEYS)}}} '
               f'이고 값은 그 지표의 한계(숫자)다. 지원하지 않는 키는 note 로 되돌려 준다.')
_A_LANGUAGE = f"리포트 언어 — {_alts(PIPE.REPORT_LANGUAGES)}. 숫자는 같고 글만 바뀐다."
_A_LOADS_REQ = ('단위 폭당 하중 {"N": [Nx, Ny, Nxy], "M": [Mx, My, Mxy]} (필수) — N 은 힘/길이, '
                'M 은 모멘트(=힘). 압축은 음수다.')
_A_SCAN_PRINCIPAL = ("참이면 면내 주방향을 훑어 최대·최소 유효 강성 방향을 함께 낸다. "
                     "거짓이면 x·y 축 값만 낸다.")
_A_ANGLE_DELTA = "적층각 섭동량 [deg] — 각 ply 를 ±이 값만큼 돌려 지표 민감도를 센다."
_A_THICKNESS_REL = "두께 상대 섭동량(무차원, 예 0.01 = 1%) — 각 ply 두께에 ±이 비율을 건다."
_A_MODULUS_REL = "탄성계수 상대 섭동량(무차원, 예 0.01 = 1%) — 각 ply 물성에 ±이 비율을 건다."
_A_LAMINATES = (f"적층 정의 객체의 목록 — 각 항목은 laminate 와 같은 꼴이다. "
                f"한 번에 최대 {config.MAX_BATCH} 개다.")
_A_DELTA_C = ("수분함량 변화 [%M](예 1.0 = 질량 1%) — 주면 흡습 변형 ε = β·Δc 를 중첩한다. 전 ply "
              "에 흡습팽창계수(beta 또는 beta1·beta2, [1/%M])가 필요하다. **Δc 와 β 는 같은 수분 "
              "단위여야 한다** — 서버는 곱하기만 하므로 질량비(0.01 = 1%)로 주면 β 도 1/질량비여야 "
              "한다. compute_moisture_uptake 의 delta_C_for_thermal_tool 을 그대로 넣을 수 있다"
              "(M_inf 와 같은 단위로 나온다).")
_A_COMPONENTS = ('구성상 목록 [{"material": {...}, "volume_fraction": 0~1}, ...] — '
                 'volume_fraction 의 합이 1 이어야 한다. 1축이 스트라이프(트레이스) 방향이다.')
_A_TARGET_PLY = "피보호층(취성 ply)의 0 기반 색인 — laminae 안의 자리다. 최하단이 0 이다."
_A_FRACTURE_CRACK = ('파괴 상수 객체 {"applied_strain"(무차원 스칼라), "gamma_target", '
                     '"gamma_interface", "gamma_next_layer"} — Γ 는 SI 면 J/m², SI_mm 면 N/mm 다. '
                     '생략하면 임계값 없이 경향만 낸다.')
_A_CONTIGUITY_LIMIT = "같은 각도가 연달아 몇 장까지 허용되는지 — 업계 관례는 4 다. 넘으면 규칙 위반으로 센다."
_A_PANEL_REQ = (f'판 크기 {{{", ".join(_alts([k]) for k in PIPE.PANEL_KEYS)}}} (필수, 양수, '
                f'길이 단위). 단변이 임계 모드를 지배한다.')
_A_LOAD_RATIO = ("2축 하중비 R = Ny/Nx (무차원, 압축 양수 규약). 0 이면 1축 압축이고 "
                 "1 이면 등2축이다. 음수면 횡방향 인장이다.")
_A_APPLIED_NX = ("작용 압축 하중 크기 Nx (양수, 단위 폭당 힘/길이) — 주면 여유율을 함께 낸다. "
                 "판정에는 margin.governing_factor(횡전단 보정 포함)를 쓸 것.")
_A_RITZ_LOADS = (f'전단을 포함한 하중 집합 {{{", ".join(_alts([k]) for k in PIPE.RITZ_LOAD_KEYS)}}} '
                 f'(단위 폭당 힘/길이, 압축 양수·인장 음수). **주면 다항 Ritz 전단 좌굴 경로**로 '
                 f'간다 — Nxy 는 사인 모드들을 커플링시켜 1항으로는 고유값이 아예 없다. '
                 f'응답의 critical.multiplier 는 이 집합의 배수이고 1 보다 작으면 이미 좌굴이다. '
                 f'load_ratio·applied_Nx 와 함께 줄 수 없다(E100). boundary 의 S·C 조합 '
                 f'16종을 모두 푼다 — 이 경로는 **변의 순서를 접지 않는다**(네 글자 = '
                 f'x=0·x=Lx·y=0·y=Ly). 순서가 값을 가르는 것은 두 방향 모두 한쪽만 고정인 '
                 f'코드다(CSCS 와 CSSC 는 다른 판, CSSS 와 SCSS 는 180° 돌린 같은 판).')
_A_BOUNDARY = (f"판 경계조건 — {_alts(NAV.BOUNDARIES)} 또는 S·C 네 글자 코드"
               f"(앞 두 글자 = x변, 뒤 두 글자 = y변, 예 \"CCSS\"). 변 쌍은 "
               f"{_alts(NAV.BEAM_PAIRS)} 다. 단순지지 외에는 1항 Ritz **상계**라 비보수다. "
               f"{NAV.FREE_EDGE_NOTE}")
_A_N_MODES = (f"낼 모드 수(낮은 진동수부터, 1 ~ {PIPE.MAX_FREQ_MODES}). 모드 스캔 범위는 이 값에 "
              f"맞춰 자동으로 넓힌다.")
_A_DISCOUNT = (f"파손된 ply 의 잔존 강성 비율(0 초과 {PIPE.DISCOUNT_MAX:g} 이하) — 0.1 은 90% 를 "
               f"깎는다는 뜻이다. "
               "ply-discount 법의 유일한 조정값이고 한계하중이 여기에 민감하다.")
_A_SHEAR_REQ = ('단위 폭당 횡전단력 {"Vx": , "Vy": } (필수, 힘/길이) — 층간 전단응력은 이것에 비례한다.')
_A_PRESSURE = "면압(압력 단위 — SI 면 Pa, SI_mm 면 MPa). 판 중앙 처짐이 이것의 비선형 함수다."
_A_EDGE_CONDITION = (f"면내 경계 — {_alts(PIPE.EDGE_CONDITIONS)}. movable 은 면내 자유(막힘 없음), "
                     f"immovable 은 면내 구속이라 막응력이 생겨 **훨씬 뻣뻣하다**.")
_A_FRACTURE_EDGE = ('층간 파괴인성 객체 {"G_c"} 또는 {"G_Ic", "G_IIc", "eta"?} — 단위는 SI 면 '
                    'J/m², SI_mm 면 N/mm 다. G_Ic·G_IIc 를 주면 Benzeggagh–Kenane 혼합모드로 '
                    '푼다. 생략하면 개시 변형률 없이 G 순위만 낸다.')
_A_FIBER = ('섬유 물성 객체 — 등방이면 {"E", "nu"}, 횡등방이면 {"E1", "E2", "G12", "nu12"} '
            '(+선택 alpha1·alpha2·rho). 단위는 SI 면 Pa, SI_mm 면 MPa 다.')
_A_MATRIX = '수지 물성 객체 — 보통 등방 {"E", "nu"} (+선택 alpha·rho). 단위는 fiber 와 같다.'
_A_VF = "섬유 체적분율(0 초과 1 이하) — 실제 프리프레그는 0.55~0.65 다."
_A_MICRO_MODEL = (f"환산 모델 — {_alts(PIPE.MICRO_MODELS)}. halpin_tsai 는 보정계수 ξ 를 쓰고 "
                  f"chamis 는 쓰지 않는다. Voigt·Reuss 경계를 함께 내 답을 감싼다.")
_A_XI_E2 = "Halpin–Tsai 의 E2 보정계수 ξ(양수) — 생략하면 모델 기본값이다. model=chamis 면 무시한다."
_A_XI_G12 = "Halpin–Tsai 의 G12 보정계수 ξ(양수) — 생략하면 모델 기본값이다. model=chamis 면 무시한다."
_A_DIFFUSION = ('확산 상수 객체 {"D", "M_inf"} 또는 {"D0", "Ed", "temperature_K", "M_inf"} — D 는 '
                '확산계수(SI 면 m²/s, SI_mm 면 mm²/s), M_inf 는 포화 흡습률 [%M] 이다. M_inf 는 재료 '
                'β 와 같은 수분 단위로 준다(결과의 delta_C_for_thermal_tool 이 그 단위로 나간다). '
                'D0 · Ed · temperature_K 는 아레니우스 D = D0·exp(−Ed/RT) 의 선지수(D 의 단위) · '
                '활성화 에너지 [J/mol] · 온도 [K] 다. 재료 · 환경 실측값이어야 한다.')
_A_TIME_S = "경과 시간 [s] — 생략하면 특성시간만 낸다. 무차원 시간 τ = D·t/h² 하나가 전부를 지배한다."
_A_MOISTURE_MODE = (f"방향 — {_alts(PIPE.MOISTURE_MODES)}. absorption 은 마른 판이 젖는 것, "
                    f"desorption 은 젖은 판을 말리는 것(베이크)이다. 두께방향 분포가 서로 여집합이다.")
_A_SPAN = ("굽힘 스팬(길이 단위, 양수) — **필수 입력이다.** 같은 스택이 스팬에 따라 CLT 과대비가 "
           "22배에서 1.03배까지 갈린다. 판이면 단변을 쓴다.")
_A_CORE_PLY = ("순응층(코어)의 0 기반 색인 — 생략하면 자동 탐지한다(적층 최대 횡전단강성의 1/10 "
               "미만인 내부 구간). 여러 ply 로 쪼갠 코어는 구간 전체로 넓혀 잡는다.")
_A_PLANE = (f"포락선을 그릴 하중 평면 — {_alts(tuple(PIPE.ENVELOPE_PLANES))}. "
            f"두 축의 조합마다 최약 방향이 다르다.")
_A_MAGNITUDE = ("방향 탐침 하중의 크기(단위 폭당) — 생략하면 자동으로 고른다. 결과는 크기에 "
                "무관하게 정규화되므로 보통 줄 필요가 없다.")
_A_TARGET_MARGIN = "목표 좌굴 여유(양수) — 1.0 이면 임계와 같아지는 두께다. 1.5 면 50% 여유다."
_A_CORE = ('코어 물성 객체 {"Ez", "Gc", "cell_size"?, "shear_strength"?} — Ez·Gc·shear_strength 는 '
           '응력 단위, cell_size 는 길이 단위다. cell_size 가 없으면 셀 내 딤플링을 보지 않는다.')
_A_APPLIED = ('면내 하중 {"N": [...], "M": [...]} (단위 폭당) — 면재 압축응력을 여기서 푼다. '
              '생략하면 국부 파손 응력만 내고 여유는 내지 않는다.')
_A_SHEAR_OPT = ('횡전단력 {"Vx"?, "Vy"?} (단위 폭당) — 코어 전단응력은 합력 √(Vx²+Vy²)/d 로 '
                '푼다. 생략하면 코어 전단을 보지 않는다.')
_A_BLOCKS = ('변진폭 블록 목록 [{"loads_max": {...}, "loads_min"?: {...}, "cycles": }, ...] — '
             'loads 와 같은 꼴이고 cycles 는 그 블록의 반복 횟수다. Miner 선형 누적으로 더한다.')
_A_ADHESIVE = ('접착층 객체 {"G", "thickness", "shear_strength"?} — G·shear_strength 는 응력 '
               '단위, thickness 는 길이 단위다. shear_strength 가 없으면 여유를 내지 않는다.')
_A_OVERLAP = ("겹침 길이(길이 단위, 양수) — **늘려도 피크 전단이 줄지 않는다.** ωL/2 가 커지면 "
              "피크가 겹침 길이에 사실상 무관해진다.")
_A_LOAD_LJ = "이음에 걸리는 단위 폭당 하중(힘/길이). 평균 전단은 이것을 겹침 길이로 나눈 값이다."
_A_LAMINATE_2 = ("상대 피착재의 적층 정의 — 생략하면 laminate 와 같다고 본다. 축강성이 다르면 "
                 "전단 분포가 **비대칭**이 되고 무른 쪽 끝에 피크가 몰린다.")
_A_JOINT_TYPE = (f"이음 꼴 — {_alts(PIPE.JOINT_TYPES)}. single_lap 은 하중선이 어긋나 peel 이 "
                 f"생기는데 Volkersen 이 그것을 모델링하지 않아 **비보수**다.")
_A_HOLE_DIAMETER = "원공 지름(길이 단위, 양수). K_T 는 지름에 무관하고 노치 강도는 지름에 민감하다."
_A_UNNOTCHED = "무노치 강도(응력 단위) — d0/a0 와 함께 주면 σ_OH 를 낸다. 없으면 비(ratio)만 낸다."
_A_D0 = ("점응력 특성거리(길이 단위) — **재료·적층별 시험 피팅 상수**다. 임의 기본값을 쓰면 "
         "그럴듯한 오답이 되므로 없으면 σ_OH 를 아예 내지 않는다.")
_A_A0 = ("평균응력 특성거리(길이 단위) — d0 와 같은 성격의 시험 피팅 상수다. 둘 다 줘서 "
         "두 기준을 맞대어 보는 쪽이 낫다.")
_A_TIMES_S = "평가 시각 목록 [s] — 오름차순으로 정렬해 쓴다. 0 을 넣으면 이완 전 상태다."
_A_SPAN_OPT = ("굽힘 스팬(길이 단위, 양수) — 주면 부분합성 경로로도 함께 푼다. 순응층의 진짜 "
               "역할은 굽힘강성 기여가 아니라 전단 결합이라 CLT ABD 로는 이완 효과가 보이지 않는다.")
_A_CASE_ID = ("참조 케이스 id — 생략하면 목록을 낸다. 지정하면 완전한 입력 payload 와 폐형해 "
              "기대값을 함께 낸다(get_reference_cases 로 먼저 목록을 보면 된다).")
# ── §20.1 균열선단 장·소성 ────────────────────────────────────────────────────
_A_CT_PLY = ("균열이 있는 ply 의 0 기반 색인 — **등방 ply 여야 한다.** 고전 LEFM 의 K 식은 "
             "등방·균질 가정이라 직교이방 ply 에 쓰면 틀린다(직교이방 선단은 Sih–Paris–Irwin, "
             "층간은 이종 계면 균열). 유리·구리·수지 같은 층을 지정한다.")
_A_CT_CRACK = (f'균열 기하 객체 {{{", ".join(_alts([k]) for k in PIPE.CRACK_KEYS)}}} — '
               f'a 는 균열 크기(길이 단위, 중앙균열이면 반길이·penny 면 반지름), '
               f'geometry 는 {_alts(sorted(__import__("app.solver.cracktip", fromlist=["x"]).GEOMETRIES))}, '
               f'width 는 유한폭 형상의 판 폭, thickness 는 판 두께 B(구속 판정에 쓴다), '
               f'Y·T 는 형상계수와 T-응력을 직접 줄 때만(핸드북 값).')
_A_CT_STRESS = ("균열면을 여는 원격 응력(응력 단위) — recover_ply_stresses 의 그 ply σ_yy 나 "
                "solve_prescribed_curvature 의 굽힘응력을 그대로 넣는다. **손으로 K 를 "
                "계산하지 말 것.** 압축이면 균열이 닫혀 K_I=0 이다.")
_A_CT_SHEAR = ("균열면을 미끄러뜨리는 원격 전단응력(응력 단위) — 주면 K_II 와 혼합모드 위상각 ψ "
               "를 함께 낸다. 생략하면 순수 Mode I 다.")
_A_CT_EVAL = ('응력장을 평가할 자리 {"r": 양수(길이 단위), "theta_deg"?: } — theta_deg 를 '
              '생략하면 고정 격자(0·30·45·60·90·135·180°)를 전부 낸다. r 이 소성역 안이면 '
              '탄성 K-장이 성립하지 않으므로 W130 으로 알린다.')
_A_CT_FRACTURE = ('파괴인성 객체 {"K_Ic": 양수} — 단위는 SI 면 Pa√m, SI_mm 면 MPa√mm 다. '
                  '주면 K_I/K_Ic 여유를 낸다. 생략하면 K·J 만 낸다.')
_A_CT_HARDENING = ('소성 경화 객체 {"n": 양수, "I_n"?, "alpha"?, "eps_0"?} — n 은 Ramberg–Osgood '
                   '경화지수다. HRR 의 반지름 의존 r^(−1/(n+1)) 은 n 만으로 정확하고, 절대 응력은 '
                   'I_n(수치로 구한 고유값, **문헌 표에서 와야 한다**)이 있어야 나온다.')
# ── §20.2 취성 파괴 ───────────────────────────────────────────────────────────
_A_BR_PLY = ("취성 층의 0 기반 색인 — **등방이어야 한다**(유리·세라믹·수지). 섬유 복합재 "
             "층내 파괴는 §20.3 이다.")
_A_BR_FRACTURE = ('파괴인성 객체 {"K_Ic": 양수} (필수) — SI 면 Pa√m, SI_mm 면 MPa√mm 다. '
                  'UTG·소다석회 유리는 0.7~0.8 MPa√m 규모다.')
_A_BR_STRESS = ("균열면을 여는 인장응력(응력 단위) — 주면 임계 결함크기 a_c 를 낸다. "
                "**굽힘반경에서 손으로 계산하지 말고** solve_prescribed_curvature 의 "
                "굽힘응력이나 recover_ply_stresses 의 그 ply σ 를 그대로 넣는다. "
                "applied_stress 와 flaw 중 적어도 하나는 있어야 한다.")
_A_BR_FLAW = (f'초기 결함 객체 {{{", ".join(_alts([k]) for k in PIPE.FLAW_KEYS)}}} — a 는 결함 '
              f'크기(길이 단위), geometry 는 형상(기본 "edge_crack_infinite" — 유리 '
              f'가장자리 결함), width·Y 는 유한폭·직접 지정용이다. 주면 임계 응력 σ_c 와 '
              f'여유를 낸다.')
_A_BR_WEIBULL = ('Weibull 산포 객체 {"m", "sigma_0", "volume"?, "volume_0"?} — m 은 형상모수'
                 '(유리 3~15), sigma_0 은 특성강도(응력 단위, P_f = 1−1/e 인 응력)다. '
                 'volume·volume_0 은 **비로만 쓰이므로 단위가 지워진다**. 취성 재료는 평균강도가 '
                 '아니라 허용 파괴확률로 설계하므로 이것을 주는 쪽이 낫다.')
_A_BR_SCG = ('느린 균열성장(응력부식) 객체 {"A", "n", "duration_s"?} — da/dt = A(K_I/K_Ic)^n 의 '
             'A(길이/s)와 n(유리 15~40)이고, duration_s 를 주면 그 시간을 버티는 허용응력을 '
             '역산한다. **A·n 은 습도·온도에 따라 자릿수가 달라지는 실측 피팅 상수다** — '
             '문헌 대표값으로 수명을 약속하지 말 것.')
# ── §20.3 복합재·계면 균열 ────────────────────────────────────────────────────
_A_IC_INTERFACE = ("계면의 0 기반 색인 — k 번 계면은 laminae[k] 와 laminae[k+1] 사이다. "
                   "ply 가 n 장이면 0..n−2 다. assess_free_edge_delamination 의 "
                   "governing_interface.interface 를 그대로 넣을 수 있다.")
_A_IC_ERR = (f'에너지방출률 객체 {{{", ".join(_alts([k]) for k in PIPE.ERR_KEYS)}}} — '
             f'SI 면 J/m², SI_mm 면 N/mm 다. assess_free_edge_delamination 이나 외부 해석의 '
             f'G 를 그대로 넘긴다. 주면 혼합모드 분배와 기준 판정을 낸다.')
_A_IC_TOUGH = (f'층간 인성 객체 {{{", ".join(_alts([k]) for k in PIPE.TOUGH_KEYS)}}} — '
               f'G_Ic·G_IIc 는 에너지/면적, eta 는 Benzeggagh–Kenane 지수(기본 1)다. '
               f'주면 멱법칙과 BK 두 기준을 함께 내고 서로 다른 답을 주면 경고한다.')
_A_IC_REFLEN = ("모드비를 적을 기준길이(길이 단위) — **이종 계면에서 모드비는 재료 상수가 "
                "아니다.** 진동 특이성 때문에 기준길이에 따라 바뀐다(CFRP/수지는 1000배에 "
                "28도). 생략하면 전체 두께의 1/100 을 쓴다.")
_A_IC_RCURVE = (f'R-곡선 객체 {{{", ".join(_alts([k]) for k in PIPE.RCURVE_KEYS)}}} — '
                f'delta_G_bridging 은 정상상태까지 오르는 몫(에너지/면적), bridging_length 는 '
                f'브리징 길이 척도, delta_a 는 자란 길이다. **시험 피팅 상수에 종속**이라 '
                f'confidence 로 표시해 분리 보고한다.')
_A_IC_POWERLAW = ('멱법칙 지수 객체 {"alpha", "beta"} — (G_I/G_Ic)^α + (G_II/G_IIc)^β 의 두 '
                  '지수다. 생략하면 둘 다 1(선형 상호작용)이다. 재료마다 다르니 시험에서 온 '
                  '값을 쓸 것.')
# ── §20.4 균열성장 (B등급 — 시험 피팅 상수 종속) ──────────────────────────────
_A_CG_PLY = ("균열이 있는 ply 의 0 기반 색인 — **등방이어야 한다.** Paris 의 ΔK 는 등방 "
             "가정이고, 섬유 복합재 박리 성장은 G 기반(dA/dN vs ΔG)이라 식이 다르다.")
_A_CG_DSTRESS = ("응력 범위 Δσ = σ_max − σ_min (응력 단위, 양수) — recover_ply_stresses 를 "
                 "두 하중 끝에서 불러 차를 넣는다. estimate_fatigue_life 가 쓰는 "
                 "loads_max·loads_min 과 같은 사이클이다.")
_A_CG_GROWTH = (f'Paris 상수 객체 {{{", ".join(_alts([k]) for k in PIPE.GROWTH_KEYS)}}} — '
                f'da/dN = C(ΔK)^m 의 C(길이/반복, ΔK 단위에 맞춘 값)와 m, 문턱 '
                f'delta_K_th(응력확대계수 단위), Walker 지수 gamma(0~1)다. '
                f'**전부 재료·환경·응력비 실측 피팅 상수다** — 문헌 대표값으로 수명을 '
                f'약속하지 말 것.')
_A_CG_CYCLE = (f'균열 구간 객체 {{{", ".join(_alts([k]) for k in PIPE.CYCLE_KEYS)}}} — '
               f'a_initial 에서 a_final 까지의 반복수를 적분한다. geometry·width·Y 는 '
               f'형상계수용이고 기본은 "edge_crack_infinite" 다. a_final 은 임계 결함크기 '
               f'아래로 잡아야 반복수가 뜻을 가진다(넘으면 경고한다).')
_A_CG_R = ("응력비 R = σ_min/σ_max (−1 < R < 1) — growth.gamma 와 함께 주면 Walker 보정 "
           "ΔK_eq = ΔK/(1−R)^(1−γ) 를 낸다. 기본 0(영-인장)이다.")
_A_CG_FRACTURE = ('파괴인성 객체 {"K_Ic": 양수} — 주면 불안정 파괴가 되는 임계 결함크기를 내고 '
                  'cycle.a_final 이 그것을 넘으면 경고한다.')
_A_CG_ROUGH = ('파면 러프니스 객체 {"hurst", "sigma_0"?, "length_ratio"?} — **예측이 아니라 '
               '되읽기용 지표다.** 파면 거칠기→인성의 확립된 폐형해가 없어 측정한 Hurst 지수가 '
               '가리키는 지배 기구만 가늠한다. sigma_0·length_ratio 를 주면 자기아핀 척도 '
               '거칠기 σ_h = σ₀(L/L₀)^H 도 낸다.')
# ── §21 StepForge 형상 연계 ───────────────────────────────────────────────────
_A_GI_STACKUP = ("StepForge `stackup_profile` 의 응답 전체(또는 그 `for_laminate_analysis` "
                 "블록)를 **그대로** 넣는다. `is_stack: false` 나 간섭이 있으면 그쪽 사유를 "
                 "전하고 멈춘다. `full=true` 로 불러야 블록이 온다.")
_A_GI_MATERIALS = ('재질 이름 → 물성 객체 지도 {"GLASS": {"type":"isotropic","E":71000,'
                   '"nu":0.22}, "OCA": {...}} — **형상에는 물성이 없다.** 에이전트가 '
                   'MaterialTwin 앱의 get_material_properties 에서 받아 넣는다. '
                   '이 서버는 다른 MCP 를 돌려 부르지 않는다.')
_A_GI_ANGLES = ("층 순서대로의 섬유 적층각 [deg] — **형상에는 적층각이 없다**(공정 스펙이다). "
                "등방 층만이면 생략해도 0 으로 채운다. 직교이방 층이 하나라도 있으면 "
                "반드시 줘야 하고 없으면 laminate 를 완성하지 않는다.")
_A_GI_PANEL = ('실제 외곽 치수 {"Lx", "Ly"}(또는 {"L1","L2"}) — 알면 직접 준다. StepForge 가 '
               '지금 내는 것은 {"L1": √외곽면적} 뿐이라 **종횡비가 없고**, 그러면 오차 '
               '방향이 도구마다 반대다(좌굴은 보수적·순응층 게이트는 비보수).')
_A_GI_LOADAXIS = ('압축 하중이 외곽의 어느 변을 따라 걸리나 — "L1"(긴 변) | "L2"(짧은 변). '
                  'StepForge 의 L1 ≥ L2 는 **기하 순서**이고 이 서버의 {Lx, Ly} 는 '
                  '**하중 순서**다(Nx 가 Lx 축을 따른다). 안 주면 긴 변을 Lx 로 두고 '
                  '경고하는데, 세장 판에서 뒤집으면 N_cr 이 실측 최대 4.0배 달라진다. '
                  '순응층 게이트는 min(a,b) 라 영향이 없다.')
_A_GI_BEND = ("StepForge `bend_profile` 의 응답 — 주면 굽힘반경을 읽어 "
              "solve_prescribed_curvature 로 이어지는 체인을 안내한다. 굽힘이 여럿이면 "
              "**가장 작은 반경**을 고른다(거기가 응력이 가장 크다).")

def _guarded(fn, payload, **kwargs) -> dict:
    """모든 Tool의 공통 방어선 — 예외를 E501 envelope로 표준화 (stack trace 비노출, §11)."""
    try:
        return fn(payload, **kwargs)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None,
                         errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload=payload if isinstance(payload, dict) else {},
                         unit_system=payload.get("unit_system") if isinstance(payload, dict) else None)


@mcp.tool(annotations=READ_ONLY)
def analyze_laminate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    include: Annotated[list[str] | None, Field(description=_A_INCLUDE,
                                                json_schema_extra=_enum(PIPE.VALID_INCLUDE))] = None,
    neutral_axis_mode: Annotated[str, Field(description=_A_NEUTRAL_AXIS_MODE,
                                             json_schema_extra=_enum(PIPE.NA_MODES))] = "clt_weighted",
    include_abd_6x6: Annotated[bool, Field(description=_A_INCLUDE_ABD_6X6)] = False,
    include_debug: Annotated[bool, Field(description=_A_INCLUDE_DEBUG)] = False,
) -> ENV.Envelope:
    """적층 정의를 받아 검증→ABD→중립면→지표를 한 번에 계산한다 (권장 진입점).

    laminate: {unit_system: "SI"|"SI_mm", laminae: [{thickness, angle_deg, material}, ...]}.
    laminae[0]이 최하단 ply. material은 {type:"isotropic", E, nu} 또는
    {type:"orthotropic_2d", E1, E2, G12, nu12} (+선택 rho, name, source).
    include로 부분 선택(["abd","neutral_axis","indices"]), 기본은 전부.
    단계별로 따로 보려면 compute_abd_matrix / compute_neutral_axis / evaluate_laminate 사용.
    """
    return _guarded(PIPE.run_analysis, laminate, include=include,
                    neutral_axis_mode=neutral_axis_mode,
                    include_abd_6x6=include_abd_6x6, include_debug=include_debug)


@mcp.tool(annotations=READ_ONLY)
def validate_laminate_input(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
) -> ENV.Envelope:
    """입력 검증만 수행한다(계산 없음). 대화형으로 입력을 구성하는 중간 단계에서 사용.

    오류는 {code, message, field, suggestion} 목록으로 반환되며 suggestion만 따라도
    재호출로 자가 복구가 가능하도록 작성되어 있다.
    """
    return _guarded(PIPE.run_validation, laminate)


@mcp.tool(annotations=READ_ONLY)
def compute_abd_matrix(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    include_abd_6x6: Annotated[bool, Field(description=_A_INCLUDE_ABD_6X6)] = False,
) -> ENV.Envelope:
    """ABD 강성 행렬만 계산한다. A[N/m|N/mm], B[N], D[N·m|N·mm] + 정규화 Â/B̂/D̂(Pa|MPa).

    정규화는 Â=A/h, B̂=√12·B/h², D̂=12D/h³ (합동변환 — 양정치성 보존, 두께 스케일 불변).
    """
    return _guarded(PIPE.run_analysis, laminate, include=("abd",), include_abd_6x6=include_abd_6x6)


@mcp.tool(annotations=READ_ONLY)
def compute_neutral_axis(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    mode: Annotated[str, Field(description=_A_MODE_NA,
                                json_schema_extra=_enum(PIPE.NA_MODES))] = "clt_weighted",
) -> ENV.Envelope:
    """중립면 위치를 계산한다. mode: clt_weighted(기본, x·y 각각 B11/A11·B22/A22) | beam_equivalent(E_x 가중 도심).

    출력은 midplane 기준·bottom 기준·무차원 ζ=(z-z_bot)/h 세 표기를 항상 병기한다.
    대칭 적층이면 모든 정의에서 0(midplane). 정의별 가정은 응답의 axis_definition 참조.
    """
    return _guarded(PIPE.run_analysis, laminate, include=("neutral_axis",), neutral_axis_mode=mode)


@mcp.tool(annotations=READ_ONLY)
def evaluate_laminate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS))] = None,
) -> ENV.Envelope:
    """평가 지표(커플링·이방성·준등방성·중립면 오프셋·조건수)와 등급, 권고를 반환한다.

    criteria(선택)로 기준 대비 pass/fail 판정: 지원 키 =
    max_coupling_ratio, min_quasi_isotropy_score, max_abs_ns_offset_ratio, max_condition_number.
    """
    return _guarded(PIPE.run_analysis, laminate, include=("indices",), criteria=criteria)


@mcp.tool(annotations=READ_ONLY)
def solve_load_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    scan_principal_direction: Annotated[bool, Field(description=_A_SCAN_PRINCIPAL)] = True,
) -> ENV.Envelope:
    """단위 폭당 하중 N/M에 대한 응답 ε0·κ와 유효 공학 상수, V1 지표를 계산한다.

    loads = {"N": [Nx, Ny, Nxy], "M": [Mx, My, Mxy]} — N은 SI: N/m | SI_mm: N/mm,
    M은 두 단위계 모두 N (단위 폭당 모멘트). 생략된 벡터는 0.
    반환: response(ε0, κ), effective_constants(막 Ex/Ey/Gxy/ν_xy, 굽힘 Ex_b/Ey_b),
    v1_indices(membrane_bending_leakage, twist_under_bending, 주강성 방향 스캔, 비강성).
    """
    return _guarded(PIPE.run_load_response, laminate, loads=loads,
                    scan_principal_direction=scan_principal_direction)


@mcp.tool(annotations=READ_ONLY)
def run_sensitivity_analysis(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    angle_delta_deg: Annotated[float, Field(description=_A_ANGLE_DELTA, json_schema_extra=_POSITIVE)] = 1.0,
    thickness_rel: Annotated[float, Field(description=_A_THICKNESS_REL, json_schema_extra=_POSITIVE)] = 0.01,
    modulus_rel: Annotated[float, Field(description=_A_MODULUS_REL, json_schema_extra=_POSITIVE)] = 0.01,
) -> ENV.Envelope:
    """ply별 각도/두께/탄성계수 섭동에 대한 D̂11·coupling_ratio·ζ_x의 민감도(중앙차분).

    제조 공차 강건성 판단용. 결정론적이며 에이전트가 2×3×n_plies회 반복 호출할 것을 1회로 줄인다.
    ply 수가 많으면 계산 시간 예산(10s) 초과 시 E500을 반환한다.
    """
    return _guarded(PIPE.run_sensitivity, laminate, angle_delta_deg=angle_delta_deg,
                    thickness_rel=thickness_rel, modulus_rel=modulus_rel)


@mcp.tool(annotations=READ_ONLY)
def batch_evaluate_laminates(
    laminates: Annotated[list[dict], Field(description=_A_LAMINATES, json_schema_extra=_laminates_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS))] = None,
) -> ENV.Envelope:
    """최대 32개 적층안을 일괄 평가해 케이스당 핵심 지표 요약을 반환한다.

    에이전트 주도 설계 탐색 루프(후보 생성 → 일괄 평가 → 선별)의 가속용.
    criteria를 주면 케이스별 pass_all이 함께 반환된다. 상세가 필요한 후보만
    analyze_laminate로 재조회할 것.
    """
    try:
        return PIPE.run_batch(laminates, criteria=criteria)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"laminates": laminates if isinstance(laminates, list) else []})


@mcp.tool(annotations=READ_ONLY)
def generate_design_report(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS))] = None,
    language: Annotated[str, Field(description=_A_LANGUAGE,
                                    json_schema_extra=_enum(PIPE.REPORT_LANGUAGES))] = "ko",
) -> ENV.Envelope:
    """사람용 Markdown 리포트(report_markdown)와 LLM용 요약(summary)을 생성한다.

    language: "ko"(기본) | "en". 리포트에는 입력·ABD·중립면·지표·권고·경고·가정이
    payload_hash와 함께 담겨 재현 가능한 보고 자료가 된다.
    """
    return _guarded(PIPE.run_report, laminate, criteria=criteria, language=language)


@mcp.tool(annotations=READ_ONLY)
def compute_thermal_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    panel: Annotated[dict | None, Field(description=_A_PANEL, json_schema_extra=_PANEL_LXLY)] = None,
    delta_C: Annotated[float | None, Field(description=_A_DELTA_C)] = None,
) -> ENV.Envelope:
    """온도(ΔT)·흡습(ΔC) 자유변형 — 유효 CTE/CME, 곡률, ply 잔류응력, (panel 주면) 판 휨.

    delta_T [K] 해석엔 ply별 alpha(또는 alpha1/2), delta_C [%M] 해석엔 beta(또는 beta1/2) 필요
    (없으면 E203). 둘 중 최소 하나. delta_T = T_현재 − T_무응력기준 (리플로우 +, 경화 냉각 −),
    delta_C = 수분함량 변화 [%M]. panel = {"Lx","Ly"} → warpage.range(coplanarity).
    동박층처럼 혼합층은 먼저 homogenize_layer로 등가 물성을 만들어 넣을 것.
    """
    return _guarded(PIPE.run_thermal, laminate, delta_t=delta_T, panel=panel, delta_c=delta_C)


@mcp.tool(annotations=READ_ONLY)
def homogenize_layer(
    components: Annotated[list[dict], Field(description=_A_COMPONENTS)],
) -> ENV.Envelope:
    """혼합층(예: 동박률 있는 PCB 동박층)의 면내 등가 물성 — Voigt 병렬 균질화.

    components = [{"material": {"type":"isotropic","E":..,"nu":..,"alpha":..,"rho":..},
                   "volume_fraction": f}, ...] (Σf = 1).
    동박률 70% 동박층 = [{Cu, f:0.7}, {수지, f:0.3}]. 반환 material을 laminae에 그대로 사용.
    단위계 무관 — 출력 단위는 입력과 동일. E=Σf·E, α=Σf·E·α/Σf·E (힘 평형 가중).
    """
    try:
        return PIPE.run_homogenize(components)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"components": components if isinstance(components, list) else []})


@mcp.tool(annotations=READ_ONLY)
def assess_crack_shielding(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    target_ply: Annotated[int, Field(description=_A_TARGET_PLY, json_schema_extra=_PLY_INDEX)],
    fracture: Annotated[dict | None, Field(description=_A_FRACTURE_CRACK, json_schema_extra=_keys(PIPE.FRACTURE_CRACK_KEYS))] = None,
) -> ENV.Envelope:
    """피보호층(취성 target ply)의 크랙 발생 문턱과 이웃 보호층의 개구 차폐를 평가한다.

    문헌 폐형해 기반: 터널크랙 G_ss=πσ²h/(4Ē), 임계 σ_c=√(4ĒΓ/πh)(박층 유리),
    Dundurs α(이웃 강성차 → 차폐/증폭 경향), He-Hutchinson 1/4 법칙(계면 편향 저지),
    shear-lag 전달길이, 보호층 점탄성 이완 시 차폐 저하(ℓ 성장 √(E0/E∞)).
    fracture(선택) = {"applied_strain":, "gamma_target":, "gamma_interface":, "gamma_next_layer":}
    (Γ 단위 SI: J/m², SI_mm: N/mm). 보호층 이완은 material.viscoelastic {E0,Einf,tau_s}로.
    """
    return _guarded(PIPE.run_crack_assessment, laminate, target_ply=target_ply, fracture=fracture)


@mcp.tool(annotations=READ_ONLY)
def recover_ply_stresses(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict | None, Field(description=_A_LOADS, json_schema_extra=_LOADS_NM)] = None,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    detail: Annotated[str, Field(description=_A_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES))] = "auto",
    panel: Annotated[dict | None, Field(description=_A_PANEL, json_schema_extra=_PANEL_LXLY)] = None,
) -> ENV.Envelope:
    """층별 응력 복원 + (강도 있으면) 파손 판정 — first-ply-failure와 여유율까지.

    loads = {"N":[Nx,Ny,Nxy], "M":[Mx,My,Mxy]} (단위 폭당), delta_T [K]를 주면 열하중 중첩
    (전 ply CTE 필요). 각 ply의 bottom/mid/top에서 적층판축 σ_xyz와 재료축 σ1/σ2/τ12 반환.
    material.strength {Xt,Xc,Yt,Yc,S}(압축 양수 관례)가 있는 ply는 Tsai-Wu 강도비 R
    (하중 R배에서 파손 — R>1 안전)과 Max Stress 지배 모드(섬유/횡/전단)를 함께 반환.
    first_ply_failure = 전 ply 최소 R. 강도는 materialtwin property registry에서 조달 가능.
    detail: "auto"(기본 — 32ply 초과 시 임계 상위 10개만+truncation note) | "full" | "summary".
    **압축 하중이면 panel={"Lx","Ly"} 를 함께 주라.** 얇은 판은 강도 여유가 충분해도 좌굴이
    먼저 온다 — 실측으로 [0/90]s 0.5mm 에 Nx=−60 N/mm 일 때 강도 R=7.07("7배 여유")인데
    같은 판의 좌굴 여유는 0.017 이었다(410배 모순). panel 을 주면 governing_mode 로
    강도·좌굴 여유를 같은 척도로 정렬해 지배 모드를 알려준다. 없으면 W130 으로 경고만 한다.
    """
    return _guarded(PIPE.run_ply_stresses, laminate, loads=loads, delta_t=delta_T,
                    detail=detail, panel=panel)


@mcp.tool(annotations=READ_ONLY)
def check_design_rules(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    contiguity_limit: Annotated[int, Field(description=_A_CONTIGUITY_LIMIT, json_schema_extra=_range(minimum=1))] = 4,
) -> ENV.Envelope:
    """적층 설계 규칙 검사 — 업계 관례(대칭/밸런스/10%/인접각/연속/외층 보호)를 판정한다.

    각 규칙은 {rule, severity(hard|guideline|info), pass, found, why_it_matters, fix_hint}로
    반환되어, 위반 사실뿐 아니라 물리적 이유와 수정 방향까지 설명 가능하다. 물성 데이터 불필요.
    적층안 아이디어를 낼 때 analyze_laminate와 함께 첫 검토 단계로 사용할 것.
    """
    return _guarded(PIPE.run_design_rules, laminate, contiguity_limit=contiguity_limit)


@mcp.tool(annotations=READ_ONLY)
def compute_buckling(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
    applied_Nx: Annotated[float | None, Field(description=_A_APPLIED_NX, json_schema_extra=_POSITIVE)] = None,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
    loads: Annotated[dict | None, Field(description=_A_RITZ_LOADS, json_schema_extra=_keys(PIPE.RITZ_LOAD_KEYS, closed=True))] = None,
) -> ENV.Envelope:
    """직교이방 판의 좌굴 임계하중 N_cr.

    panel = {"Lx","Ly"} (길이 단위 — 다른 키를 넣으면 E100). 2축 압축: load_ratio = Ny/Nx
    (압축 양수), Nxy 미지원. applied_Nx(압축 크기)를 주면 margin.factor = N_cr/Nx.
    **boundary**: "simply_supported"(기본, Navier 폐형해 m·n=1..10 스캔) | "clamped" |
    **S·C 4글자 코드** — 앞 두 글자가 x 방향 두 변, 뒤 두 글자가 y 방향 두 변이다
    (예: "CCSS" = x변 고정-고정, y변 단순-단순). SS/CC/CS(=SC) 조합 9종을 지원한다
    (1항 경로는 'SC' 를 'CS' 로 접는다 — 압축만이고 D16=D26=0 이면 거울상이 같은 값이다).
    실제 패널은 고정단에 가까운 경우가 많고 N_cr 이 2.5배 이상 달라진다 — 다만 1항 Ritz 는
    **상계**라 비보수다. 등방 정사각 실측 오차 CCCC +6.6%, CSCC +11.2%, SSCC +1.1% (W130).
    'SSSS' 값을 하한으로 함께 보면 참값을 감싼다 — **정확한 값은 `loads={"Nx":…}` 로 부르면
    나온다**(같은 경계를 다항 기저로 푼다, §24·§25).
    **자유변(F)은 거부한다** — 1항 Ritz 가 강체 모드를 놓쳐 6.4배 비보수가 된다(E100).
    비대칭 적층은 축소강성 D*로 근사(W130), D16/D26 유의 시 경고(W130).
    횡전단 유연성이 유의하면(R_s>0.02) corrected_N_cr(1차 FSDT 보정)을 함께 반환한다.
    **전단·조합하중은 `loads={"Nx","Ny","Nxy"}`** — 다항 이중사인 Ritz 로 푼다(§22).
    Nxy 는 m+p·n+q 가 둘 다 홀수인 모드들을 커플링시켜 **1항으로는 고유값이 아예 없다**.
    이 경로는 D16/D26 도 근사하지 않고 담는다. 검증: 등방 정사각 k_s=9.3248(문헌 9.34),
    순압축 k=4.000000(Navier 폐형해 일치), 상호작용 Nx/Nx_cr+(Nxy/Nxy_cr)²=1 을 0.07% 로 맞춤.
    **Ritz 는 상계라 비보수다** — convergence.gap(두 격자 차이)과 converged 를 함께 읽을 것.
    convergence 는 critical.multiplier 의 것이고 reversed_load_set·shear_sign_reversed 는 각자
    convergence_gap 을 싣는다(1.0 = 거친 격자가 그 모드를 담지 못해 잴 수 없었다).
    D16/D26 이 있으면 **전단 부호에 따라 임계값이 갈린다**(실측 최대 7.7배) — 부호를 모르면
    governing_multiplier 를 쓴다. **경계는 S·C 16종을 모두 푼다** — 단순지지는 이중사인,
    고정-고정은 cos 차(§24), 한쪽만 고정은 반홀수 조화(§25) 기저다. 이 경로는 네 글자를
    x=0·x=Lx·y=0·y=Ly 순서로 읽고 **접지 않는다** — 응답의 boundary_edges 로 확인할 것.
    순서가 값을 가르는 것은 **두 방향 모두 한쪽만 고정**인 코드다. CSCS(≡SCSC)와 CSSC(≡SCCS)는
    전단이나 D16/D26 이 있으면 다른 판이고, 이 넷은 D16/D26 없이도 전단 부호에 따라 값이
    갈린다. 한 방향만 한쪽 고정이면 뒤집어도 같은 판이다(CSSS≡SCSS, 180° 회전).
    횡전단(FSDT)은 SSSS 에서 삼각 기저로(§23), 고정단이 낀 경계에서 다항 기저로(§26) 풀어
    transverse_shear_fsdt 에 넣는다(exact: true — 보정이 1e-6 보다 작으면 강성비만 건다).
    """
    return _guarded(PIPE.run_buckling, laminate, panel=panel, load_ratio=load_ratio,
                    boundary=boundary, loads=loads,
                    applied_Nx=applied_Nx)


@mcp.tool(annotations=READ_ONLY)
def compute_natural_frequencies(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    n_modes: Annotated[int, Field(description=_A_N_MODES, json_schema_extra=_range(minimum=1, maximum=PIPE.MAX_FREQ_MODES))] = 5,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
) -> ENV.Envelope:
    """직교이방 판의 고유진동수 [Hz] (낮은 순 n_modes개).

    전 ply에 밀도(rho)가 필요하다. panel = {"Lx","Ly"}. NVH·공진 회피 1차 판단용.
    **boundary**: "simply_supported"(기본) | "clamped" | S·C 4글자 코드(예: "CCSS" —
    앞 두 글자가 x변, 뒤 두 글자가 y변). 진동수는 정확도가 좋다 — 1항 근사가 수렴값보다
    1~6차에서 +0.8% 안으로 높다(등방 정사각 CCCC 1차 비 1.8293 대 1.8230). 자유변(F)은 거부한다.
    전 ply에 loss_factor(η)가 있으면 모달 감쇠(MSE법)와 Q factor를 함께 반환한다.
    횡전단 유연성 R_s = π²D11/(A55a²)도 함께 계산 — 0.02 초과면 CLT가 비보수적이므로
    W130과 1차 보정값(corrected_f1_hz)을 병기한다(두꺼운 판·샌드위치 판단 근거).
    비대칭 D* 근사·D16/D26 유의성은 W130으로 경고.
    """
    return _guarded(PIPE.run_frequencies, laminate, panel=panel, n_modes=n_modes,
                    boundary=boundary)


@mcp.tool(annotations=READ_ONLY)
def run_progressive_failure(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    discount: Annotated[float, Field(description=_A_DISCOUNT, json_schema_extra=_range(exclusive_minimum=0, maximum=PIPE.DISCOUNT_MAX))] = 0.1,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """진행성 파손(ply discount) — FPF 이후 강성 저하를 반복해 한계하중까지 추적한다.

    loads = {"N":[...], "M":[...]} 하중 패턴. 반환: events(사건별 ply·모드·R),
    first_ply_failure_R, **ultimate_R(하중 제어 용량 = 최대 지지 배수)**, last_ply_R,
    사건별 유효 Ex 저하 곡선, 종료 사유. discount = 파손 ply 강성 잔존율 η (기본 0.1).
    strength 없는 ply는 탄성 유지. FPF 상세(위치·양기준)는 recover_ply_stresses 사용.
    """
    return _guarded(PIPE.run_progressive, laminate, loads=loads, discount=discount,
                    delta_t=delta_T)


@mcp.tool(annotations=READ_ONLY)
def compute_interlaminar_stresses(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    shear: Annotated[dict, Field(description=_A_SHEAR_REQ, json_schema_extra=_keys(("Vx", "Vy")))],
    detail: Annotated[str, Field(description=_A_FATIGUE_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES_AUTO_FULL))] = "auto",
) -> ENV.Envelope:
    """층간 전단응력 τxz·τyz 분포와 ILSS 여유 — 박리(delamination) 위험 판단.

    shear = {"Vx": , "Vy": } 단위 폭당 횡전단력(굽힘 모멘트의 공간 구배 = 전단력;
    SI: N/m, SI_mm: N/mm). CLT가 직접 주지 않는 τxz를 3D 평형식으로 사후 복원한다
    (등방 단일층이면 τmax = 1.5V/h 포물선, 상하 자유표면 0).
    material.ilss(층간 전단강도)가 있으면 계면별 margin = ILSS/|τ| (1 미만이면 박리 예상).
    자유단 박리는 정성 순위(free_edge_risk_ranking)로만 제공 — 정량은 3D 해석 필요(W130).
    detail: "auto"(기본 — 두꺼운 적층은 |τ| 상위 점만) | "full"(전 프로파일).
    """
    return _guarded(PIPE.run_interlaminar, laminate, shear=shear, detail=detail)


@mcp.tool(annotations=READ_ONLY)
def estimate_fatigue_life(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads_max: Annotated[dict, Field(description=_A_LOADS_MAX, json_schema_extra=_LOADS_NM)],
    loads_min: Annotated[dict | None, Field(description=_A_LOADS_MIN, json_schema_extra=_LOADS_NM)] = None,
    detail: Annotated[str, Field(description=_A_FATIGUE_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES_AUTO_FULL))] = "auto",
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """하중 사이클에 대한 ply별 피로 수명(반복 횟수) 추정.

    loads_max/loads_min = {"N":[...], "M":[...]} (단위 폭당). loads_min 생략 시 0 → 영-인장(R=0).
    완전반복은 loads_min에 부호 반대 하중을 준다(예: max N=[100,0,0], min N=[-100,0,0]).
    두 인자의 순서는 결과에 영향을 주지 않는다(성분별로 정렬).
    각 ply에 strength{Xt,Xc,Yt,Yc,S}와 fatigue{model_type:"log_linear"|"basquin", k|b} 필요.
    재료축 성분(σ1/σ2/τ12)별 부호 보존 진폭·평균에 표준 Goodman + S-N을 적용하고, 최소 수명
    성분이 governing_component로 보고된다. life_cycles = 임계 ply 수명(등진폭·비례하중 1차 근사).
    strength/fatigue 없는 ply는 제외되며 W120으로 알린다(임계 ply가 빠지면 과대평가).
    """
    return _guarded(PIPE.run_fatigue, laminate, loads_max=loads_max, loads_min=loads_min,
                    detail=detail, delta_t=delta_T)


@mcp.tool(annotations=READ_ONLY)
def compute_bistable_shapes(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    delta_C: Annotated[float | None, Field(description=_A_DELTA_C)] = None,
) -> ENV.Envelope:
    """비대칭 적층의 경화 후 실제 형상 — 쌍안정(원통 2개) 분기와 임계 판 크기.

    선형 CLT(compute_thermal_response)는 판 크기와 무관하게 안장 하나만 준다. 실제로는
    판이 임계 크기를 넘으면 안장이 불안정해지고 서로 거울상인 **원통 형상 두 개**로
    분기한다(Hyer). 원통은 전개 가능면이라 막 에너지 벌점이 없고 안장은 L⁴ 벌점을
    받는 것이 분기의 원인이다.
    panel = {"Lx","Ly"} 필수 — 분기 자체가 판 크기에 의존한다. delta_T [K] 또는
    delta_C [%M] 중 최소 하나(경화 냉각은 음수). ply별 alpha/beta 필요(없으면 E203).
    반환: equilibria(각 정지점의 곡률·형상·안정성·에너지), bistable, critical_panel,
    energy_barrier(스냅스루 장벽). 스냅 하중 자체는 계산하지 않는다.
    한계: γxy⁰=0·κxy=0 이라 [±θ] 반대칭의 비틀림 형상은 표현하지 못한다(W130).
    """
    return _guarded(PIPE.run_bistable_shapes, laminate, delta_t=delta_T, panel=panel,
                    delta_c=delta_C)


@mcp.tool(annotations=READ_ONLY)
def compute_large_deflection(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    pressure: Annotated[float, Field(description=_A_PRESSURE)],
    edge_condition: Annotated[str, Field(description=_A_EDGE_CONDITION,
                                          json_schema_extra=_enum(PIPE.EDGE_CONDITIONS))] = "movable",
) -> ENV.Envelope:
    """균일압력 하 판의 기하 비선형(von Karman) 대처짐 — 막 효과로 인한 강성 증가.

    선형 해는 w ∝ q 지만, w가 두께 수준을 넘으면 막 신장이 개입해 실제 처짐이 훨씬
    작아진다. αW + βW³ = 16q/π² (SS 4변, 1항 Galerkin).
    pressure 단위 = 탄성계수 단위(SI: Pa, SI_mm: MPa). 양수/음수 모두 가능.
    edge_condition: "movable"(가장자리 면내 이동 자유, 평균 막력 0 — 기본·보수적) |
    "immovable"(면내 구속, 평균 면내변형 0). 등방 정사각에서 β가 약 3.9배 차이나므로
    두 극단을 모두 확인할 것.
    반환: w_center(비선형), w_center_linear(비교), stiffening_ratio, membrane_dominant.
    w/h < 0.3 이면 선형으로 충분하다고 W130으로 알린다.
    """
    return _guarded(PIPE.run_large_deflection, laminate, panel=panel, pressure=pressure,
                    edge_condition=edge_condition)


@mcp.tool(annotations=READ_ONLY)
def compute_postbuckling(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    applied_Nx: Annotated[float, Field(description=_A_APPLIED_NX, json_schema_extra=_POSITIVE)],
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
) -> ENV.Envelope:
    """좌굴 후 거동 — N > N_cr 에서도 판은 즉시 무너지지 않는다.

    compute_buckling은 N_cr까지만 답한다. 실제 박판은 좌굴 후에도 하중을 더 받으며,
    면내 접선강성이 떨어지고 하중이 가장자리로 재분배된다.
    applied_Nx = 가해진 압축 크기(양수, 단위 폭당), load_ratio = Ny/Nx.
    반환: load_over_critical, amplitude(W)·amplitude_over_thickness, stiffness_ratio
    (좌굴 후 면내 접선강성/좌굴 전 — 등방 정사각에서 정확히 0.5), effective_width_ratio
    (b_eff/b = √(N_cr/N), von Karman 유효폭).
    비재하 가장자리 면내 이동 자유 가정. W/h > 3 이면 1항 근사 범위를 벗어나 W130.
    """
    return _guarded(PIPE.run_postbuckling, laminate, panel=panel, applied_Nx=applied_Nx,
                    load_ratio=load_ratio)


@mcp.tool(annotations=READ_ONLY)
def solve_nonlinear_shear_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
) -> ENV.Envelope:
    """재료 면내 전단 비선형(Hahn–Tsai) 응답 — 전단 지배 적층이 선형보다 훨씬 무른 이유.

    UD 복합재의 면내 전단은 기지 지배라 뚜렷이 비선형이다: γ12 = τ12/G12 + S6666·τ12³.
    τ가 커질수록 할선 G가 떨어져 [±45] 인장처럼 전단 지배 적층은 선형 CLT가 강성을
    크게 과대평가한다(예: [±45]s에 Nx=50 N/mm → Ex가 선형의 61%).
    각 ply의 material.shear_nonlinear = {"S6666": ...} 필요 (단위 1/응력³ — SI: 1/Pa³,
    SI_mm: 1/MPa³. CFRP는 1/MPa³ 기준 1e-8 자릿수). 없는 ply는 선형으로 두고 W120으로 알린다.
    loads = {"N":[Nx,Ny,Nxy], "M":[Mx,My,Mxy]} (단위 폭당) — solve_load_response와 동일.
    반환: response(비선형)와 linear_response(대조), softening(할선/선형 유효상수 비),
    ply별 τ12·γ12·G12_secant, convergence(구성식 잔차).
    주의: 3차식에는 강도 한계가 없어 파손 이후에도 답을 낸다. γ12 > 0.05 면 W130이 뜨며
    recover_ply_stresses로 파손 판정을 반드시 병행할 것.
    """
    return _guarded(PIPE.run_nonlinear_shear, laminate, loads=loads)


@mcp.tool(annotations=READ_ONLY)
def assess_free_edge_delamination(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    fracture: Annotated[dict | None, Field(description=_A_FRACTURE_EDGE, json_schema_extra=_keys(PIPE.FRACTURE_EDGE_KEYS, closed=True))] = None,
) -> ENV.Envelope:
    """자유 가장자리 박리 — 면내 강도로는 안전한데 가장자리에서 먼저 뜯기는 경우를 잡는다.

    recover_ply_stresses 가 "여유 있음"이라고 답해도 자유 가장자리에서는 각 ply 의
    σy·τxy 가 0이 되어야 해서 그 불균형이 층간 응력으로 넘어간다. 그 파손 모드를 보는
    유일한 도구다(compute_interlaminar_stresses 는 횡전단력 Vx/Vy 가 있어야 하고,
    순수 면내 인장에서는 0을 돌려준다).

    O'Brien 폐형해: G = (ε_x²·h/2)·(E_LAM − E*). **박리 길이에 무관**하므로 임계 변형률이
    닫힌 형태로 나온다 — ε_c = √(2·G_c/(h·ΔE)).
    loads = {"N":[Nx,Ny,Nxy], "M":[...]} (단위 폭당). 축인장이 전제라 M 이 있으면 W130.
    fracture(선택) = {"G_c": 층간 파괴인성} (SI: J/m², SI_mm: N/mm) — 주면 계면별 개시
    변형률과 여유율까지, 없으면 G 순위만.

    반환: 계면별 G·ΔE·개시변형률·여유율과 **dominant_driver**
    (peel=σz 개구 | transverse_shear=τyz | in_plane_shear=τxz | none).
    [±45] 계열은 σy 가 0이라 전단 지배, [0/90] 계열은 peel 지배로 갈린다.
    한계: 총 G 만 주고 G_I/G_II 혼합모드 분리를 하지 않는다(W130). 구동력은 경계층 평형에
    근거한 크기 규모 지표이지 응력장이 아니다 — 실제는 특이점을 갖는 3D 문제다.
    """
    return _guarded(PIPE.run_free_edge_delamination, laminate, loads=loads, fracture=fracture)


@mcp.tool(annotations=READ_ONLY)
def derive_lamina_from_constituents(
    fiber: Annotated[dict, Field(description=_A_FIBER)],
    matrix: Annotated[dict, Field(description=_A_MATRIX)],
    fiber_volume_fraction: Annotated[float, Field(description=_A_VF, json_schema_extra=_range(exclusive_minimum=0, maximum=1))],
    model: Annotated[str, Field(description=_A_MICRO_MODEL,
                                 json_schema_extra=_enum(PIPE.MICRO_MODELS))] = "halpin_tsai",
    xi_E2: Annotated[float | None, Field(description=_A_XI_E2, json_schema_extra=_POSITIVE)] = None,
    xi_G12: Annotated[float | None, Field(description=_A_XI_G12, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """섬유+수지 → lamina 직교이방 물성. ply 물성을 모를 때 체인의 시작점.

    homogenize_layer 는 등방 병렬 혼합이라 동박층 같은 혼합층 전용이다 — 이 도구가
    섬유/수지에서 E1·E2·G12·ν12(+α1·α2·ρ)를 만든다. materialtwin 에서 수지 실측을
    가져와 여기에 넣으면 적층 해석까지 체인이 이어진다.
    fiber = {E1, E2, G12, nu12, alpha1?, alpha2?, rho?} (횡등방 섬유),
    matrix = {E, nu, alpha?, rho?} (등방 수지), fiber_volume_fraction ∈ (0,1].
    model: "halpin_tsai"(기본) | "chamis". xi_E2(기본 2)·xi_G12(기본 1)로 보정 가능.
    **단위계 무관** — 출력 단위는 입력과 동일하다.
    반환 material 을 laminae[].material 에 그대로 넣어 쓴다(source=estimated 로 추적됨).
    주의: E1·ν12는 섬유 지배라 신뢰도가 높지만 **E2·G12는 기지 지배라 불확실성이 크다**
    (W120). 함께 반환되는 Reuss–Voigt bounds 가 추정의 폭이니 사용자에게 함께 전할 것.
    """
    try:
        return PIPE.run_micromechanics(fiber, matrix, fiber_volume_fraction, model=model,
                                       xi_E2=xi_E2, xi_G12=xi_G12)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"fiber": fiber if isinstance(fiber, dict) else {}})


@mcp.tool(annotations=READ_ONLY)
def compute_moisture_uptake(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    diffusion: Annotated[dict, Field(description=_A_DIFFUSION, json_schema_extra=_keys(PIPE.DIFFUSION_KEYS))],
    time_s: Annotated[float | None, Field(description=_A_TIME_S, json_schema_extra=_range(minimum=0))] = None,
    mode: Annotated[str, Field(description=_A_MOISTURE_MODE,
                                json_schema_extra=_enum(PIPE.MOISTURE_MODES))] = "absorption",
) -> ENV.Envelope:
    """흡습에 **시간 축**을 준다 — "며칠이면 포화하나", "베이크 몇 시간" 에 답한다.

    compute_thermal_response 는 흡습 변형(delta_C)만 다루고 시간이 없다. 이 도구가
    Fickian 확산으로 시간↔수분율을 이어 준다 — 결과의 delta_C 를 그대로 넘기면 된다.
    diffusion = {"D": 확산계수(길이²/s — SI: m²/s, SI_mm: mm²/s), "M_inf": 포화 수분율[%M]}
    또는 Arrhenius로 {"D0","Ed"(J/mol),"temperature_K","M_inf"}.
    time_s 를 주면 그 시점의 수분율과 두께방향 분포까지, 없으면 특성시간(t50/t90/t99)만.
    mode: "absorption"(기본) | "desorption"(베이크 — M_inf 를 초기 수분율로 보고 남은 양).
    **τ = D·t/h² 하나가 지배한다 — 두께가 2배면 시간이 4배다.**
    주의: Fickian 단순 확산 가정이고 D·M_inf 는 실측이어야 한다(W120/W130).
    """
    return _guarded(PIPE.run_moisture_uptake, laminate, diffusion=diffusion,
                    time_s=time_s, mode=mode)


@mcp.tool(annotations=READ_ONLY)
def assess_partial_composite_bending(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    span: Annotated[float, Field(description=_A_SPAN, json_schema_extra=_POSITIVE)],
    core_ply: Annotated[int | None, Field(description=_A_CORE_PLY, json_schema_extra=_CORE_INDEX)] = None,
) -> ENV.Envelope:
    """순응 중간층(OCA·PSA)이 끼면 CLT 굽힘강성이 과대평가된다 — 그 배수를 준다.

    CLT 는 모든 층이 **완전합성**으로 함께 굽는다고 가정한다(평면 유지). 폴더블 스택처럼
    무른 중간층이 있으면 두 면재가 서로 미끄러져 실제 굽힘강성이 훨씬 낮다.
    Newmark 부분상호작용 정해. 계면 하나면 α² = (G_c/t_c)(1/EA₁+1/EA₂+d²/EI₀),
    f = 1 − 2(1−sech(αL/2))/(αL/2)², **EI_eff = EI₀/(1 − r·f)** (조화형이지 선형결합이 아니다).
    순응층이 여러 개면 계면도 그만큼 두고 N층으로 함께 푼다.
    **span(굽힘 스팬)이 필수다** — 합성도가 스팬에 강하게 의존한다
    (실측 UTG/OCA/UTG, OCA G=0.3 MPa: L=1mm 에서 CLT 22.1배 과대, L=10mm 10.09배, L=200mm 1.03배).
    core_ply 생략 시 이웃보다 10배 이상 무른 중간층을 자동 탐지한다. 코어를 여러 ply 로
    쪼개 모델링해도(중앙 절점 배치 등) 하나로 묶어 같은 답을 낸다.
    반환: composite_action f(0=각자 굼, 1=CLT와 동일), EI_layered/EI_full_CLT/EI_effective,
    **clt_overprediction**(CLT ÷ 실제 — 1보다 크면 처짐·좌굴·진동수가 모두 낙관적).
    순응층의 G13 이 없으면 G12 로 대체하고 W120 으로 알린다(α ∝ √G_c 라 민감하다).
    """
    return _guarded(PIPE.run_partial_composite, laminate, span=span, core_ply=core_ply)


@mcp.tool(annotations=READ_ONLY)
def solve_prescribed_curvature(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    kappa: Annotated[list | None, Field(description=_A_KAPPA)] = None,
    bend_radius: Annotated[float | None, Field(description=_A_BEND_RADIUS, json_schema_extra=_POSITIVE)] = None,
    bend_axis: Annotated[str, Field(description=_A_BEND_AXIS,
                                     json_schema_extra=_enum(PIPE.BEND_AXES))] = "x",
    width: Annotated[str, Field(description=_A_WIDTH,
                                 json_schema_extra=_enum(PIPE.WIDTH_MODES))] = "free",
    epsilon0: Annotated[list | None, Field(description=_A_EPSILON0)] = None,
    loads: Annotated[dict | None, Field(description=_A_PRESC_LOADS, json_schema_extra=_LOADS_NM)] = None,
) -> ENV.Envelope:
    """**변위 제어** — 곡률·굽힘반경을 지정한다. 폴더블·롤투롤·맨드릴 굽힘의 실제 구속이다.

    다른 도구는 전부 힘 제어(N/M)라 에이전트가 M = D·κ 지름길을 쓰게 되는데, 비대칭
    스택에서 실측 **+244.8% 과대**다. 이 도구는 K[ε⁰;κ]=[N;M] 를 지정/미지 자유도로
    분할해 정확히 푼다.
    bend_radius(굽힘반경, 길이 단위) + bend_axis("x"|"y") 또는 kappa=[κx,κy,κxy]
    (자유 성분은 null). epsilon0 로 면내변형도 지정할 수 있다. loads 는 자유 자유도의 힘.
    **width 가 중요하다**: "free"(M_y=0, 자유 폭 — 기본) vs "constrained"(κ_y=0, 구속 폭).
    두 경우 답이 다르다(실측 9.6% 차이) — 실제 지그가 어느 쪽인지 확인할 것.
    반환: 완전한 ε⁰·κ, **equivalent_loads**(recover_ply_stresses 에 그대로 넘겨 파손 판정까지
    이어진다), surface_strain(assess_crack_shielding 의 applied_strain 에 넣을 값 — 손으로
    (z−z_ns)/R 을 계산하지 말 것), ply별 재료축 변형률, 그리고 지름길 M=D·κ 와의 대조.
    """
    return _guarded(PIPE.run_prescribed_curvature, laminate, kappa=kappa,
                    bend_radius=bend_radius, bend_axis=bend_axis, width=width,
                    epsilon0=epsilon0, loads=loads)


@mcp.tool(annotations=READ_ONLY)
def compute_failure_envelope(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    plane: Annotated[str, Field(description=_A_PLANE,
                                 json_schema_extra=_enum(PIPE.ENVELOPE_PLANES))] = "Nx-Ny",
    magnitude: Annotated[float | None, Field(description=_A_MAGNITUDE, json_schema_extra=_POSITIVE)] = None,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """하중 **방향**에 대한 파손 포락선 — 어느 방향이 가장 약한지 결정론적으로 준다.

    지금까지 최소점을 찾는 유일한 방법이 비결정론적 반복 호출이었다. 고정 **72방향**
    격자(5도 간격)에서 방향당 Tsai-Wu 강도비를 한 번씩 계산한다.
    plane: "Nx-Ny"(기본) | "Nx-Nxy" | "Mx-My". delta_T 를 주면 열잔류를 포함해
    R 을 2차식으로 푼다(§19.10 — 잔류는 하중 배수와 함께 커지지 않는다).
    반환: 방향별 failure_load·임계 ply·지배 모드, **weakest**(가장 약한 방향),
    strongest, anisotropy_ratio(최강/최약 비 — 방향 민감도).
    first-ply-failure 기준이다. 한계하중은 run_progressive_failure 로.
    """
    return _guarded(PIPE.run_failure_envelope, laminate, plane=plane, magnitude=magnitude,
                    delta_t=delta_T)


@mcp.tool(annotations=READ_ONLY)
def solve_required_thickness_scale(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    applied_Nx: Annotated[float, Field(description=_A_APPLIED_NX, json_schema_extra=_POSITIVE)],
    target_margin: Annotated[float, Field(description=_A_TARGET_MARGIN, json_schema_extra=_POSITIVE)] = 1.0,
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
) -> ENV.Envelope:
    """목표 좌굴 여유를 만족하는 **최소 두께 배율**을 폐형해로 역산한다.

    전 ply 를 균일 배율 s 로 키우면 D ∝ s³ 이므로 **N_cr ∝ s³** 이다(실측 전 자리 일치).
    따라서 s = (target/current)^(1/3) 가 닫힌 형태로 나온다 — 에이전트가 compute_buckling 을
    이분법으로 5~10회 부르던 것을 1회로 바꾼다.
    applied_Nx(압축 크기), target_margin(목표 N_cr/N, 기본 1.0), boundary 는 compute_buckling 과 동일.
    반환: required_scale, 배율 적용 후 총두께·ply 두께, N_cr 전후.
    **균일 배율만 유효하다** — 일부 ply 만 두껍게 하거나 적층 순서를 바꾸면 지수 법칙이 깨진다(W130).
    """
    return _guarded(PIPE.run_required_scale, laminate, panel=panel, applied_Nx=applied_Nx,
                    target_margin=target_margin, load_ratio=load_ratio, boundary=boundary)


@mcp.tool(annotations=READ_ONLY)
def assess_sandwich_local_failure(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    core: Annotated[dict, Field(description=_A_CORE, json_schema_extra=_keys(PIPE.CORE_KEYS, closed=True))],
    applied: Annotated[dict | None, Field(description=_A_APPLIED, json_schema_extra=_LOADS_NM)] = None,
    shear: Annotated[dict | None, Field(description=_A_SHEAR_OPT, json_schema_extra=_keys(("Vx", "Vy")))] = None,
    core_ply: Annotated[int | None, Field(description=_A_CORE_PLY, json_schema_extra=_CORE_INDEX)] = None,
) -> ENV.Envelope:
    """샌드위치 국부 파손 — 면재 강도가 통과해도 여기서 먼저 걸린다.

    compute_natural_frequencies·compute_buckling 이 R_s>0.02 로 "샌드위치는 CLT 밖"이라고
    경고해 왔지만 지목할 도구가 없었다. 세 모드를 대수식으로 판정한다:
    ① 면재 주름 Hoff–Mautner σ_wr = k(E_f·E_z·G_c)^(1/3) — **k 가 문헌마다 0.5~0.825 로
    갈려 1.65배 차이난다. 단일값을 내지 않고 범위로 준다**(보수값으로 판정할 것).
    ② 셀 내 딤플링 σ_d = 2E_f/(1−ν²)(t_f/s)² (cell_size 주면).
    ③ 코어 전단 τ_c = V/d (shear={"Vx"} 주면).
    core = {"Ez": 두께방향 압축탄성계수, "Gc": 코어 전단탄성계수, "cell_size"?, "shear_strength"?}.
    **허니콤은 면내 E 와 두께방향 E_z 가 크게 달라 ply 물성으로 대체할 수 없다** — 따로 받는다.
    applied = {"N","M"} 을 주면 면재 최대 압축응력 대비 여유와 **governing 모드**를 준다.
    실측: CFRP 1mm 면재 + 노멕스 코어에서 주름 376 MPa 가 재료 압축강도 600 MPa 보다 먼저 온다.
    """
    return _guarded(PIPE.run_sandwich_local, laminate, core=core, applied=applied,
                    shear=shear, core_ply=core_ply)


@mcp.tool(annotations=READ_ONLY)
def estimate_spectrum_life(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    blocks: Annotated[list, Field(description=_A_BLOCKS)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """변진폭 하중 스펙트럼 — Miner 누적손상. 손으로 Σn/N 을 합산하지 말 것.

    estimate_fatigue_life 는 등진폭 단일 블록만 받는다. 블록마다 지배 성분이 다르면
    (열사이클 σ2, 진동 τ12) 손합산은 ply·성분 정합을 놓쳐 틀린다.
    blocks = [{"loads_max": {"N":…,"M":…}, "loads_min"?: …, "cycles": >0, "name"?: …}, …].
    delta_T 를 주면 모든 블록에 경화 냉각 잔류를 반영한다(§19.10 — 평균응력 이동).
    반환: 블록별 손상·임계 ply·지배 성분, **total_damage**(D=Σn/N),
    **repeats_to_failure**(1/D — 이 스펙트럼을 몇 번 반복하면 파손하는가), ply별 손상 분해.
    한계: Miner 는 하중 **순서를 무시**한다 — 자릿수 판단용이다(W130).
    """
    return _guarded(PIPE.run_load_spectrum, laminate, blocks=blocks, delta_t=delta_T)


@mcp.tool(annotations=READ_ONLY)
def homogenize_patterned_layer(
    components: Annotated[list[dict], Field(description=_A_COMPONENTS)],
) -> ENV.Envelope:
    """방향성 패턴층(동박 트레이스 등) → **직교이방** 물성. 패턴 방향을 살린다.

    homogenize_layer 는 등방 Voigt 라 방향이 사라진다 — 동박 패턴 방향만 다른 스택업
    A/B 에 서버가 **바이트 동일한 답**을 주고 있었다(실측). PCB 의 실린더/새들 형상은
    바로 그 방향 비대칭이 만드는 것이라 원리적으로 나올 수 없었다.
    평행 스트라이프 가정: E1=Σf·E(스트라이프 방향, 등변형·정확), E2=1/Σ(f/E)(가로, 등응력),
    α1 은 강성 가중, α2 는 Schapery. 동박 60% 실측으로 E1/E2 = 8.5배, α2/α1 = 2.24배.
    components 형식은 homogenize_layer 와 같다: [{"material": isotropic, "volume_fraction": f}].
    **반환 material 을 laminae 에 넣고 angle_deg 를 트레이스 방향으로 설정**하라 —
    그것이 패턴 방향이 휨 형상에 반영되는 경로다.
    등방 극한(전 상 동일 물성)에서는 homogenize_layer 와 정확히 일치한다.
    단위계 무관 — 출력 단위는 입력과 동일.
    """
    try:
        return PIPE.run_patterned_layer(components)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"components": components if isinstance(components, list) else []})


@mcp.tool(annotations=READ_ONLY)
def assess_bonded_lap_joint(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    adhesive: Annotated[dict, Field(description=_A_ADHESIVE, json_schema_extra=_keys(PIPE.ADHESIVE_KEYS, closed=True))],
    overlap: Annotated[float, Field(description=_A_OVERLAP, json_schema_extra=_POSITIVE)],
    load: Annotated[float, Field(description=_A_LOAD_LJ, json_schema_extra=_POSITIVE)],
    laminate_2: Annotated[dict | None, Field(description=_A_LAMINATE_2, json_schema_extra=_laminate_schema)] = None,
    joint_type: Annotated[str, Field(description=_A_JOINT_TYPE,
                                      json_schema_extra=_enum(PIPE.JOINT_TYPES))] = "double_lap",
) -> ENV.Envelope:
    """접착 겹치기 이음 — "겹침을 늘리면 강해진다"는 직관을 반박한다.

    Volkersen 전단지연: ω²=(G_a/t_a)(1/EA₁+1/EA₂), τ_peak/τ_avg=(ωL/2)coth(ωL/2).
    **ωL/2 ≫ 1 이면 τ_peak 가 겹침 길이에 무관해진다** — 실측(Al 2mm, G_a=1 GPa, t_a=0.2mm)으로
    L=25→50 mm 에서 평균은 절반이 되는데 **피크는 1.003배만 준다**.
    adhesive = {"G", "thickness", "shear_strength"?}. overlap·load 는 단위 폭당.
    laminate_2 생략 시 같은 피착재로 본다.
    **joint_type**: "double_lap"(기본, 편심 없음 — Volkersen 유효) |
    "single_lap"(편심 있음 — 굽힘 peel 이 보통 먼저 파손시키는데 Volkersen 은 peel 을
    모델링하지 않아 **비보수**다. W130 으로 강하게 알린다).
    반환: τ 분포, peak_over_average, **overlap_efficiency**(겹침 중 실효 비율),
    **saturation_overlap**(이걸 넘으면 더 늘려도 소용없는 길이), 여유율.
    """
    return _guarded(PIPE.run_lap_joint, laminate, adhesive=adhesive, overlap=overlap,
                    load=load, laminate_2=laminate_2, joint_type=joint_type)


@mcp.tool(annotations=READ_ONLY)
def assess_notched_strength(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    hole_diameter: Annotated[float, Field(description=_A_HOLE_DIAMETER, json_schema_extra=_POSITIVE)],
    unnotched_strength: Annotated[float | None, Field(description=_A_UNNOTCHED, json_schema_extra=_POSITIVE)] = None,
    d0: Annotated[float | None, Field(description=_A_D0, json_schema_extra=_POSITIVE)] = None,
    a0: Annotated[float | None, Field(description=_A_A0, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """원공 노치 — **확정값 K_T** 와 **조건부값 σ_OH** 를 분리해서 준다.

    K_T∞ = 1 + √(2(√(Ex/Ey) − νxy) + Ex/Gxy) 는 **순수 폐형해**다(등방에서 정확히 3).
    적층에 따라 크게 갈린다 — 준등방 3.00, [0/90]s 4.92, UD 6.75.
    노치 강도는 Whitney–Nuismer 로 계산하는데 **d0(점응력)·a0(평균응력)는 재료·적층별
    시험 피팅 상수**이고 답이 여기에 강하게 민감하다 — 실측 [±45/0/90]s φ6.35 에서
    d0 = 0.5~2.0 mm 만 바꿔도 σ_OH 가 234~368 MPa 로 갈린다.
    **그래서 d0/a0 를 주지 않으면 σ_OH 를 아예 내지 않는다**(의도적 — 임의 기본값을 쓰면
    그럴듯한 오답이 된다). unnotched_strength 와 함께 주면 계산하되 W130 으로 종속을 명시한다.
    무한 판 가정이라 구멍이 판 폭의 1/5 를 넘으면 유한 폭 보정이 필요하다.
    """
    return _guarded(PIPE.run_notched_strength, laminate, hole_diameter=hole_diameter,
                    unnotched_strength=unnotched_strength, d0=d0, a0=a0)


@mcp.tool(annotations=READ_ONLY)
def solve_stress_relaxation(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    times_s: Annotated[list, Field(description=_A_TIMES_S)],
    bend_radius: Annotated[float | None, Field(description=_A_BEND_RADIUS, json_schema_extra=_POSITIVE)] = None,
    kappa: Annotated[list | None, Field(description=_A_KAPPA)] = None,
    bend_axis: Annotated[str, Field(description=_A_BEND_AXIS,
                                     json_schema_extra=_enum(PIPE.BEND_AXES))] = "x",
    width: Annotated[str, Field(description=_A_WIDTH,
                                 json_schema_extra=_enum(PIPE.WIDTH_MODES))] = "free",
    epsilon0: Annotated[list | None, Field(description=_A_EPSILON0)] = None,
    span: Annotated[float | None, Field(description=_A_SPAN_OPT, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """**곡률을 고정한 채** 점탄성층이 이완할 때 M(t)·ply 응력이 떨어지는 것을 본다.

    점탄성만 단독으로 보면 값이 작다 — 얇고 무른 층은 ABD 기여가 작아 자유 경계 곡률이
    몇 % 만 변한다. **진짜 질문은 변위를 고정했을 때다**: 폴더블을 접어 둔 채 시간이 지나면
    필요 모멘트와 ply 응력이 얼마나 떨어지는가 — 크리스(crease) 잔류의 실제 물리이고
    변위 제어(solve_prescribed_curvature)와 짝지어야만 물을 수 있다.
    준탄성: E(t) = E∞ + (E0 − E∞)exp(−t/τ). ply 에 material.viscoelastic {E0, Einf, tau_s} 필요.
    bend_radius(또는 kappa)로 곡률을 지정하고 times_s 에 시점들을 준다(최대 20개).
    width 는 §19.14 와 같은 규약("free"=M_y 0, "constrained"=κ_y 0).
    **span 을 주면 부분합성 이완도 함께 낸다 — 폴더블은 이쪽이 지배적이다.** 순응층의 진짜
    역할은 굽힘강성 기여가 아니라 **전단 결합**이라 CLT ABD 로는 이완 효과가 거의 안 보인다
    (실측 M 이완 0.0%). 같은 스택을 부분합성으로 보면 합성도가 62%→7%, 유효 굽힘강성이
    **0.66배**로 무너진다.
    반환: 시점별 M·N·최대 ply 응력·부분합성, **M_ratio·stress_ratio·EI_effective_ratio**.
    한계: 준탄성 근사(유전적분 없음)·단일 지수 완화 — 경향 판단용이다(W130).
    """
    return _guarded(PIPE.run_stress_relaxation, laminate, times_s=times_s, kappa=kappa,
                    bend_radius=bend_radius, bend_axis=bend_axis, width=width,
                    epsilon0=epsilon0, span=span)


@mcp.tool(annotations=READ_ONLY)
def get_reference_cases(
    case_id: Annotated[str | None, Field(description=_A_CASE_ID,
                                            json_schema_extra=_enum(sorted(REF.CASES)))] = None,
) -> ReferenceCases:
    """내장 기준 케이스를 반환한다. case_id 생략 시 목록.

    각 케이스는 완전한 입력 payload(input.laminate)와 폐형해 기대값(expected)을 포함하므로,
    입력 스키마의 실전 예시(few-shot)이자 서버 자가 검증 수단으로 쓸 수 있다.
    """
    return REF.get(case_id)



@mcp.tool(annotations=READ_ONLY)
def assess_crack_tip_field(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_CT_PLY, json_schema_extra=_PLY_INDEX)],
    crack: Annotated[dict, Field(description=_A_CT_CRACK, json_schema_extra=_keys(PIPE.CRACK_KEYS))],
    applied_stress: Annotated[float, Field(description=_A_CT_STRESS)],
    applied_shear: Annotated[float | None, Field(description=_A_CT_SHEAR)] = None,
    evaluate_at: Annotated[dict | None, Field(description=_A_CT_EVAL, json_schema_extra=_keys(("r", "theta_deg")))] = None,
    fracture: Annotated[dict | None, Field(description=_A_CT_FRACTURE, json_schema_extra=_K_IC)] = None,
    hardening: Annotated[dict | None, Field(description=_A_CT_HARDENING, json_schema_extra=_keys(PIPE.HARDENING_KEYS))] = None,
) -> ENV.Envelope:
    """**균열선단 장과 소성역** — 이 서버에 K(응력확대계수)가 없던 것을 메운다.

    지금까지 파괴 쪽은 에너지 기반 폐형해(터널크랙 G_ss·O'Brien ERR·BK 혼합모드)만 있어
    "선단 응력이 얼마냐", "소성역이 두께에 비해 큰가", "LEFM 을 써도 되는가" 를 답할 수
    없었다. 이 도구가 그 셋을 폐형해로 답한다.
    K = Y·σ·√(πa) 에서 시작해 **Williams 전개**(K-장 + T-응력), **소성역 셋**
    (Irwin r_p·Irwin 보정역·Dugdale strip-yield — 정의가 달라 셋을 함께 낸다),
    **CTOD**(Dugdale 과 그 SSY 극한 K²/Eσ_y), **J = K²/E′**, **HRR 반지름 의존**,
    **ASTM E399 크기 요건**, **r_p/B 구속**과 **r_p/a 영역**(취성 LEFM ↔ 탄소성)을 낸다.
    평면응력·평면변형을 **나란히** 낸다 — 전이가 점진적이라 한쪽으로 단정하지 않는다.
    **등방 ply 전용이다.** 직교이방·층간 계면은 막는다(E100) — 그쪽은 §20.3 이다.
    σ 는 손으로 계산하지 말고 recover_ply_stresses·solve_prescribed_curvature 에서 받는다.
    """
    return _guarded(PIPE.run_crack_tip, laminate, ply=ply, crack=crack,
                    applied_stress=applied_stress, applied_shear=applied_shear,
                    evaluate_at=evaluate_at, fracture=fracture, hardening=hardening)


@mcp.tool(annotations=READ_ONLY)
def assess_brittle_fracture(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_BR_PLY, json_schema_extra=_PLY_INDEX)],
    fracture: Annotated[dict, Field(description=_A_BR_FRACTURE, json_schema_extra=_K_IC)],
    applied_stress: Annotated[float | None, Field(description=_A_BR_STRESS)] = None,
    flaw: Annotated[dict | None, Field(description=_A_BR_FLAW, json_schema_extra=_keys(PIPE.FLAW_KEYS))] = None,
    weibull: Annotated[dict | None, Field(description=_A_BR_WEIBULL, json_schema_extra=_keys(PIPE.WEIBULL_KEYS))] = None,
    slow_crack_growth: Annotated[dict | None, Field(description=_A_BR_SCG, json_schema_extra=_keys(PIPE.SCG_KEYS))] = None,
) -> ENV.Envelope:
    """**취성 파괴** — 폴더블 UTG 의 실제 지배 파손이다. 강도는 하나의 값이 아니다.

    셋을 함께 답한다. ① **임계 결함크기** a_c = (1/π)(K_Ic/Yσ)² — 이보다 큰 결함은 그
    응력에서 즉시 자란다. 역으로 결함을 주면 임계 응력 σ_c 를 낸다(둘은 정확히 역함수다).
    ② **Weibull 산포** P_f = 1−exp[−(σ/σ₀)^m(V/V₀)] — 허용 파괴확률에 대응하는 강도와
    체적 효과(큰 것이 약하다)를 낸다. ③ **느린 균열성장** da/dt = A(K_I/K_Ic)^n 을 적분한
    파괴까지의 시간과, 정해진 수명을 버티는 허용응력.
    **a_c 는 응력의 제곱으로 변한다** — 굽힘반경을 절반으로 줄이면 허용 결함은 1/4 이 된다.
    실측 규모: UTG 30µm·K_Ic 0.75 MPa√m 에서 R=1mm 면 a_c = 114 nm, R=3mm 면 1.03 µm 다.
    응력부식은 10년 허용응력을 즉시강도의 1/2.9 로 깎는다(n=16 기준).
    등방 전용이다 — σ 는 solve_prescribed_curvature 에서 받는다.
    """
    return _guarded(PIPE.run_brittle_fracture, laminate, ply=ply, fracture=fracture,
                    applied_stress=applied_stress, flaw=flaw, weibull=weibull,
                    slow_crack_growth=slow_crack_growth)


@mcp.tool(annotations=READ_ONLY)
def assess_interface_crack(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    interface: Annotated[int, Field(description=_A_IC_INTERFACE, json_schema_extra=_INTERFACE_INDEX)],
    energy_release: Annotated[dict | None, Field(description=_A_IC_ERR, json_schema_extra=_keys(PIPE.ERR_KEYS))] = None,
    toughness: Annotated[dict | None, Field(description=_A_IC_TOUGH, json_schema_extra=_keys(PIPE.TOUGH_KEYS))] = None,
    reference_length: Annotated[float | None, Field(description=_A_IC_REFLEN, json_schema_extra=_POSITIVE)] = None,
    r_curve: Annotated[dict | None, Field(description=_A_IC_RCURVE, json_schema_extra=_keys(PIPE.RCURVE_KEYS))] = None,
    power_law: Annotated[dict | None, Field(description=_A_IC_POWERLAW, json_schema_extra=_keys(PIPE.POWER_LAW_KEYS))] = None,
) -> ENV.Envelope:
    """**복합재·계면 균열** — assess_crack_tip_field(등방)가 막아 둔 자리를 받는다.

    넷을 낸다. ① **직교이방 선단**(Sih–Paris–Irwin) G_I = K_I²·√(a₁₁a₂₂/2)·√(…) —
    등방을 넣으면 정확히 1/E 로 환원되고, T300/에폭시 섬유방향 균열은 같은 K 에서 G 가
    등방 대비 **4.66배**다. ratio_to_isotropic 이 1 에서 멀면 등방 K 식을 쓸 수 없다는 뜻이다.
    ② **진동 특이성** — Dundurs β≠0 이면 선단이 r^(−1/2+iε) 로 진동해 **모드비가 재료 상수가
    아니다.** ε = (1/2π)ln[(1−β)/(1+β)] 를 내고 기준길이를 1000배 바꿀 때의 모드비 이동을
    함께 적는다(CFRP/수지 28도). ③ **혼합모드 판정** — 멱법칙과 Benzeggagh–Kenane 을 함께
    내고 **두 기준이 다른 답을 주면 경고한다**(어느 쪽이 맞는지는 시험이 정한다).
    ④ **R-곡선**(섬유 브리징) — 두 극한은 정확하지만 중간은 시험 피팅이라 confidence 로
    분리 보고한다.
    G 는 assess_free_edge_delamination 에서 받아 넘기면 된다.
    """
    return _guarded(PIPE.run_interface_crack, laminate, interface=interface,
                    energy_release=energy_release, toughness=toughness,
                    reference_length=reference_length, r_curve=r_curve,
                    power_law=power_law)


@mcp.tool(annotations=READ_ONLY)
def assess_crack_growth_rate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_CG_PLY, json_schema_extra=_PLY_INDEX)],
    delta_stress: Annotated[float, Field(description=_A_CG_DSTRESS, json_schema_extra=_POSITIVE)],
    growth: Annotated[dict | None, Field(description=_A_CG_GROWTH, json_schema_extra=_keys(PIPE.GROWTH_KEYS))] = None,
    cycle: Annotated[dict | None, Field(description=_A_CG_CYCLE, json_schema_extra=_keys(PIPE.CYCLE_KEYS))] = None,
    stress_ratio: Annotated[float, Field(description=_A_CG_R, json_schema_extra=_range(exclusive_minimum=-1, exclusive_maximum=1))] = 0.0,
    fracture: Annotated[dict | None, Field(description=_A_CG_FRACTURE, json_schema_extra=_K_IC)] = None,
    roughness: Annotated[dict | None, Field(description=_A_CG_ROUGH, json_schema_extra=_keys(PIPE.ROUGHNESS_KEYS))] = None,
) -> ENV.Envelope:
    """**균열성장(손상허용)** — da/dN = C(ΔK)^m. 이 도구는 **전부 B등급이다.**

    식의 모양은 문헌 확립이지만 **값이 시험 피팅 상수에 종속된다**(C·m·ΔK_th·γ·Hurst).
    그래서 응답의 모든 블록에 `confidence: requires_fitted_constants` 를 달고 폐형해
    확정값과 갈라 보고한다 — assess_notched_strength 의 d0/a0 와 같은 대우다.
    내는 것: ΔK, da/dN(문턱 아래면 0), **문턱 결함크기** a_th = (1/π)(ΔK_th/YΔσ)²,
    Walker 응력비 보정, a₀→a_f 반복수(m=2 는 로그 가지 — §20.2 와 같은 0/0 함정),
    K_Ic 를 주면 **임계 결함크기 교차 게이트**(a_final 이 그걸 넘으면 경고).
    **러프니스는 예측식이 아니다** — 파면 거칠기→인성의 확립된 폐형해가 없어 측정한
    Hurst 지수를 되읽는 지표만 낸다.
    **응력-수명과 다른 질문이다.** estimate_fatigue_life·estimate_spectrum_life 는
    Goodman + S-N·Miner 이고 이쪽은 초기 결함을 가정한 균열성장이다 — 같은 부품에서 두
    답이 자릿수로 갈릴 수 있고 그때는 짧은 쪽이 지배한다.
    """
    return _guarded(PIPE.run_crack_growth, laminate, ply=ply, delta_stress=delta_stress,
                    growth=growth, cycle=cycle, stress_ratio=stress_ratio,
                    fracture=fracture, roughness=roughness)


@mcp.tool(annotations=READ_ONLY)
def build_laminate_from_geometry(
    stackup: Annotated[dict, Field(description=_A_GI_STACKUP)],
    materials: Annotated[dict | None, Field(description=_A_GI_MATERIALS, json_schema_extra=_MATERIAL_MAP)] = None,
    angles: Annotated[list | None, Field(description=_A_GI_ANGLES)] = None,
    panel: Annotated[dict | None, Field(description=_A_GI_PANEL, json_schema_extra=_keys(("Lx", "Ly", "L1", "L2")))] = None,
    bend: Annotated[dict | None, Field(description=_A_GI_BEND)] = None,
    load_axis: Annotated[str | None, Field(description=_A_GI_LOADAXIS,
                                              json_schema_extra=_enum(("L1", "L2")))] = None,
) -> ENV.Envelope:
    """**StepForge 형상 → 이 서버의 laminate 입력.** 형상이 아는 것과 모르는 것을 가른다.

    StepForge `stackup_profile` 은 이 서버의 `laminate` 모양을 보고 만들어졌고
    (그쪽 요청서가 우리 스키마를 인용한다) 포털 절차 R1 은 `bend_profile` 로 같은 길을
    2026-09-14 부터 돌리고 있다. 그런데 실호출로 네 군데가 끊어져 있다 —
    `angle_deg` 가 없고(형상이 알 수 없다), `material_name` 만 와서 물성이 없고,
    `panel` 이 `{"L1": √면적}` 이라 **우리 `{"Lx","Ly"}` 와 키도 값도 다르다**.
    이 도구가 그것을 메운다. 물성과 적층각은 **받거나 거절한다** — 지어내지 않고,
    반쯤 채운 laminate 를 내보내지 않는다(그것이 조용히 틀린 답의 출발이다).
    `ready: true` 면 `laminate` 와 `panel` 을 다른 도구에 그대로 넣는다. `false` 면
    `missing[].where` 가 무엇을 어디서 받는지 말한다.
    **종횡비를 잃으면 오차 방향이 도구마다 반대다** — 좌굴은 보수적이지만 순응층 게이트는
    비보수다(실측 5.82배 과대평가가 경고 없음으로 바뀐다). 실제 치수를 알면 `panel` 로 줄 것.
    """
    return _guarded(PIPE.run_geometry_intake, stackup, materials=materials,
                    angles=angles, panel=panel, bend=bend, load_axis=load_axis)

@mcp.tool(annotations=READ_ONLY)
def get_server_info() -> ServerInfo:
    """서버·엔진 버전, 지원 단위계, 한계값, Tool·오류코드 목록을 반환한다."""
    return {
        "server": config.SERVER_NAME,
        "server_version": config.SERVER_VERSION,
        "engine_version": config.ENGINE_VERSION,
        "unit_systems": {k: units.UNIT_LABELS[k] for k in units.SUPPORTED_UNIT_SYSTEMS},
        "limits": {"max_plies": config.MAX_PLIES, "max_payload_bytes": config.MAX_PAYLOAD_BYTES,
                   "max_batch": config.MAX_BATCH},
        "conventions": {
            "stacking": "laminae[0] = 최하단(bottom) ply",
            "angle": "deg, 적층판 +x → 섬유 1축, +z 기준 CCW 양수",
            "loads": "N·M은 단위 폭당 물리량",
            "internal_units": "SI로 정규화 후 계산, 응답은 입력 단위계로 표시",
        },
        "error_codes": {code: name for code, (name, _, _) in CATALOG.items()},
        # 인자 스키마는 얕게 싣는다(C5) — 칸 전체는 여기서 한 번 본다
        "input_schemas": {"laminate": SC.Laminate.model_json_schema()},
        "determinism": ("동일 payload → **같은 빌드 안에서** 바이트 동일 응답"
                        "(include_debug=true의 debug 블록 제외). 반복·난수·네트워크·시계가 "
                        "없고 항수·격자가 고정이다. **빌드가 다르면 마지막 자리가 갈릴 수 "
                        "있다** — 고유값 분해(eigh)를 쓰는 경로가 BLAS 구현에 따라 다르게 "
                        "반올림한다. 실측 numpy 2.5.1/OpenBLAS 0.3.33 vs 2.5.4/0.3.34 에서 "
                        "상대차 1e-16~7e-12(두 가까운 값의 차인 수렴 간격이 가장 크다). "
                        "payload_hash 는 **입력**을 해싱하므로 빌드와 무관하다"),
    }


@mcp.resource("laminate://guide")
def guide() -> str:
    """LaminateAnalyzer 사용 가이드 — 규약·워크플로·materialtwin 연계."""
    return """# LaminateAnalyzer MCP 가이드

적층 복합재의 중립면·ABD·평가 지표를 결정론적으로 계산한다. LLM은 계산하지 않고 이 서버를 호출한다.

## 규약 (동결)
- laminae[0] = 최하단(bottom) ply, z축은 두께 방향 위쪽.
- 적층각 deg: 적층판 +x축 → 섬유 1축, +z 기준 반시계(CCW) 양수. (-360,360) 입력은 자동 정규화.
- unit_system 필수: "SI"(Pa·m·kg/m³) 또는 "SI_mm"(MPa·mm·t/mm³). 생략하면 E101.
- A[N/m|N/mm], B[N], D[N·m|N·mm]. 정규화 Â=A/h, B̂=√12B/h², D̂=12D/h³ (Pa|MPa).

## 전형적 워크플로
1) 처음이면: get_reference_cases()로 입력 예시 확인 → 그대로 analyze_laminate에 넣어 자가 검증.
2) 분석: analyze_laminate(laminate) 원샷 — 요약·ABD·중립면·지표·권고 반환.
3) 기준 판정: evaluate_laminate(laminate, criteria={"max_coupling_ratio": 0.05, ...}).
4) 단계별: validate_laminate_input → compute_abd_matrix → compute_neutral_axis.
5) 하중 응답: solve_load_response(laminate, loads={"N":[Nx,Ny,Nxy],"M":[Mx,My,Mxy]})
   — ε0/κ, 유효 공학 상수, 누출/비틀림 지표, 주강성 방향.
6) 설계 탐색 가속: 후보 여러 개를 batch_evaluate_laminates로 일괄 평가 → 유망 후보만 상세 분석.
7) 공차 강건성: run_sensitivity_analysis. 최종 보고: generate_design_report(ko|en).
8) 열 휨(PCB 등): 동박층은 homogenize_layer(동박률)로 등가 물성 →
   compute_thermal_response(laminate, delta_T, panel={"Lx","Ly"}) — 유효 CTE·열곡률·휨·잔류응력.
9) 크랙 차폐: assess_crack_shielding(laminate, target_ply, fracture) — 발생 문턱(σ_c),
   Dundurs 차폐 경향, 계면 편향(1/4 법칙), 보호층 점탄성 이완의 차폐 저하.
10) 층별 응력·파손: recover_ply_stresses(laminate, loads, delta_T?) — ply별 σ1/σ2/τ12와
    (strength 있으면) Tsai-Wu 여유율 R·지배 모드·first_ply_failure. 강도는 materialtwin에서.
11) 설계규칙: check_design_rules — 대칭/밸런스/10%/인접각/연속/외층 관례 판정+이유+수정힌트.
12) 좌굴/진동: compute_buckling·compute_natural_frequencies(panel 필수, SS Navier 폐형해).
13) 한계하중: run_progressive_failure — FPF 이후 ply discount로 ultimate_R까지.
14) 흡습: compute_thermal_response에 delta_C [%M] (재료 beta 필요) — 열과 동일 기계.
15) 층간·박리: compute_interlaminar_stresses(laminate, shear={"Vx","Vy"}) — τxz 분포·ILSS 여유.
16) 감쇠·두께 한계: compute_natural_frequencies가 loss_factor 있으면 모달 η·Q,
    G13/G23로 횡전단 유연성 R_s를 계산해 CLT가 부정확해지는 지점을 알려준다.
17) 피로: estimate_fatigue_life(laminate, loads_max, loads_min?) — Goodman+S-N 반복 수명.
18) 기하 비선형(V3): 선형 CLT가 깨지는 영역을 다룬다.
    - compute_bistable_shapes(laminate, panel, delta_T) — 비대칭 적층의 실제 경화 형상.
      선형 해가 주는 안장은 판이 임계 크기를 넘으면 실현되지 않고 원통 두 개로 분기한다.
    - compute_large_deflection(laminate, panel, pressure, edge_condition) — w>h 영역의 처짐.
    - compute_postbuckling(laminate, panel, applied_Nx) — N>N_cr 이후 진폭·강성비·유효폭.
    판단 기준: compute_thermal_response의 warpage.w_over_thickness 또는 대처짐의 w/h가
    0.3을 넘으면 선형 결과를 그대로 쓰지 말고 위 도구로 재확인할 것(W130으로도 알린다).
    - solve_nonlinear_shear_response(laminate, loads) — 재료 자체의 전단 비선형(Hahn–Tsai).
19) 자유 가장자리 박리: assess_free_edge_delamination(laminate, loads, fracture?) —
    면내 강도가 통과해도 가장자리에서 먼저 뜯기는지 본다. O'Brien G 와 계면별 지배 구동력
    (peel/transverse_shear/in_plane_shear). recover_ply_stresses 로 여유가 나왔더라도
    각도 차가 큰 계면이 있으면 이 도구를 반드시 함께 볼 것.
      위 셋은 기하 비선형(형상이 커서 생기는 것)이고 이것은 재료 비선형이다. 전단 지배
      적층([±45] 계열)에서는 이쪽이 훨씬 크게 작용한다. ply에 shear_nonlinear가 있는데
      solve_load_response를 쓰면 W130으로 알린다.

## materialtwin 연계 (물성을 모를 때)
- materialtwin MCP의 list_materials/search_by_property → get_material에서 실측 E를 얻는다.
  materialtwin의 E_GPa는 GPa이므로 SI_mm(MPa)로 넘길 때 ×1000 변환할 것.
- 단축 인장은 E만 준다: nu는 가정값(금속 ~0.3)을 쓰고 material.source={"type":"assumed"}로
  표기하면 W120 경고와 assumptions로 추적된다.

## REST로도 같은 계산이 가능하다
MCP 클라이언트가 없는 소비자(스크립트·서비스)는 GET /api/v1/tools(목록+스키마),
POST /api/v1/tools/{name}(실행), GET /api/v1/guide(이 문서)를 쓰면 된다 — 결과는 동일하다.

## 주의
- 오류 응답의 suggestion은 그대로 따라 수정→재호출 가능하게 작성돼 있다.
- warnings(특히 W110 단위 의심)와 assumptions를 사용자 보고에 반드시 포함할 것.
- 대칭 적층이면 B≈0·중립면=midplane이 정상이다. coupling_ratio ≥ 0.2는 W200 경고.
"""
