# LaminateAnalyzer MCP 서버 — FastMCP tool 등록과 guide 리소스 (계획서 §6.2, §6.6)
from __future__ import annotations

import inspect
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
from app.solver import cracktip as CT
from app.solver import plate_navier as NAV

_INSTRUCTIONS = """적층 복합재의 강성 · 중립면 · 강도 · 좌굴 · 열변형 · 파괴를 결정론적으로 계산하는 서버.
- 진입점은 analyze_laminate (검증→ABD→중립면→지표 원샷). 완전한 입력 예시는 get_reference_cases로 확인.
- 대표 업무 다섯(목적 · 입구 도구 · 차례)은 리소스 laminate://guide 에 있다.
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
_FRACTION = _range(exclusive_minimum=0, exclusive_maximum=1)   # 상대 섭동 — 1 이면 아래쪽이 0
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
                        "properties": {"type": {"type": "string", "description": "재질 꼴", "enum": [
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


def _keys(keys, docs: dict, *, closed: bool = False, required=(), strings=("geometry",),
          positive=(), bounds=None):
    """칸 이름 · 형 · 한 줄 뜻을 아는 객체 — 값은 숫자, 형상 이름(geometry)만 글자(enum)다.

    `positive` · `bounds` 는 서버가 실제로 거르는 범위만 적는다(칸마다 −1 · 0 을 넣어 E100 이나
    W120 과 함께 건너뛰는 것을 잰 것 — 계약 시험이 지킨다). `docs` 는 칸마다의 뜻이다(게이트웨이 카드가 중첩 칸의 설명도 센다). 칸이 늘면 뜻도 함께
    적어야 하므로 둘이 어긋나면 불러올 때 멈춘다. `closed` 는 서버가 모르는 칸을 **실제로 E100
    으로 거를 때만** 켠다(재 본 것만 — panel · Ritz 하중 · core · adhesive · 층간 fracture ·
    crack · flaw · cycle · energy_release · shear · 크랙 차폐 fracture). 거르지 않는 객체에
    닫혔다고 적으면 거짓이 된다.
    """
    if set(docs) != set(keys):
        raise ValueError(f"칸과 뜻이 어긋난다: {sorted(set(keys) ^ set(docs))}")
    rng = {**{k: {"exclusiveMinimum": 0} for k in positive}, **(bounds or {})}
    shape = {"type": "object", "properties": {
        k: {**({"type": "string", "enum": sorted(CT.GEOMETRIES)} if k in strings
               else {"type": "number"}), **rng.get(k, {}), "description": docs[k]} for k in keys}}
    if required:
        shape["required"] = list(required)
    if closed:
        shape["additionalProperties"] = False
    return _object(shape)


def _array(shape: dict):
    """목록 인자의 원소 꼴 · 개수를 알린다(포털 계약 C4 · C5) — 받는 형은 list 그대로라 검증은
    서버가 한다(결정 11). 개수는 서버가 실제로 거르는 것만 적는다. 선택 인자면 null 이 아닌
    array 가지에 싣는다."""
    def extra(schema: dict) -> None:
        for branch in schema.get("anyOf", [schema]):
            if branch.get("type") == "array":
                branch.update(shape)
    return extra


_laminate_schema = _object(_LAMINATE_SHALLOW)


def _laminates_schema(schema: dict) -> None:
    """laminate 목록 인자 — 원소마다 같은 얕은 스키마고, 한 번에 1 ~ MAX_BATCH 개다."""
    schema["items"] = dict(_LAMINATE_SHALLOW)
    schema["minItems"], schema["maxItems"] = 1, config.MAX_BATCH


_NM = {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3}
_LOADS_SHAPE = {"type": "object", "properties": {
    "N": {**_NM, "description": "[Nx, Ny, Nxy] 단위 폭당 힘/길이"},
    "M": {**_NM, "description": "[Mx, My, Mxy] 단위 폭당 모멘트"}}}
_LOADS_NM = _object(_LOADS_SHAPE)
_PANEL_LXLY = _object({"type": "object", "required": list(PIPE.PANEL_KEYS),
                       "additionalProperties": False,
                       "properties": {k: {"type": "number", "exclusiveMinimum": 0, "description": d}
                                      for k, d in zip(PIPE.PANEL_KEYS, ("x 변 길이(Nx 방향)",
                                                                        "y 변 길이"))}})
_K_IC = _keys(("K_Ic",), {"K_Ic": "파괴인성 (Pa√m · MPa√mm)"}, positive=("K_Ic",))
_MATERIAL_MAP = _object({"type": "object", "additionalProperties":
                         _LAMINATE_SHALLOW["properties"]["laminae"]["items"]["properties"]["material"]})

# 목록 인자(C4 · C5) — 원소 꼴과 서버가 거르는 개수
_VEC3 = _array({"items": {"anyOf": [{"type": "number"}, {"type": "null"}]},
                "minItems": 3, "maxItems": 3})                          # 자유 성분은 null
_TIMES = _array({"items": {"type": "number", "minimum": 0},
                 "minItems": 1, "maxItems": PIPE.RELAX_TIME_LIMIT})
_ANGLES = _array({"items": {"type": "number"}})                          # 개수 = 층 수
_BLOCKS = _array({"minItems": 1, "items": {
    "type": "object", "required": ["loads_max", "cycles"], "additionalProperties": False,
    "properties": {"loads_max": {**_LOADS_SHAPE, "description": "사이클 한끝 하중"},
                   "loads_min": {**_LOADS_SHAPE, "description": "다른 끝 — 생략하면 0"},
                   "cycles": {"type": "number", "exclusiveMinimum": 0, "description": "반복 횟수"},
                   "name": {"type": "string", "description": "블록 이름"}}}})


def _components(nu: dict):
    """균질화 구성상 — 등방 재질과 체적분율(0, 1], 둘 이상. 패턴층만 nu 범위를 거른다."""
    return _array({"minItems": 2, "items": {
        "type": "object", "required": ["material", "volume_fraction"],
        "properties": {
            "material": {"type": "object", "required": ["type", "E", "nu"], "description": "등방 재질",
                         "properties": {
                "type": {"type": "string", "enum": ["isotropic"], "description": "재질 꼴"},
                "E": {"type": "number", "exclusiveMinimum": 0, "description": "탄성계수"},
                "nu": {"type": "number", **nu, "description": "포아송비"},
                "alpha": {"type": "number", "description": "CTE [1/K]"},
                "rho": {"type": "number", "description": "밀도"}}},
            "volume_fraction": {"type": "number", "exclusiveMinimum": 0, "maximum": 1,
                                "description": "체적분율 — 합이 1"}}}})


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
_A_INCLUDE_DEBUG = "참이면 계산 시간 · 시각을 debug 블록에 담는다. 결정론 계약에서 제외되는 유일한 블록이다."

_A_LOADS = ('단위 폭당 하중 {"N": [Nx, Ny, Nxy], "M": [Mx, My, Mxy]} — N 은 힘/길이, M 은 '
            '모멘트(=힘). 생략하면 0 이다. 압축은 음수다.')
_A_DELTA_T = "온도 변화 [K] — 주면 열하중을 중첩한다. 전 ply 에 CTE(alpha1·alpha2)가 필요하다."
_A_DETAIL = (f"반환 상세도 — {_alts(PIPE.DETAIL_MODES)}. auto 는 ply 가 "
             f"{config.SUMMARY_PLY_LIMIT} 개를 넘으면 임계 상위 {config.SUMMARY_TOP_N} 개만 "
             f"내고 truncation 을 붙인다.")
_A_PANEL = (f'판 크기 {{{", ".join(_alts([k]) for k in PIPE.PANEL_KEYS)}}} (양수, 길이 단위) — '
            f'**압축 하중이면 반드시 준다.** 주면 강도·좌굴 여유를 같은 척도로 정렬해 '
            f'governing_mode 를 낸다. 없으면 W130 으로 경고만 한다.')

_A_PANEL_THERMAL = (f'판 크기 {{{", ".join(_alts([k]) for k in PIPE.PANEL_KEYS)}}} (양수, 길이 단위) — '
                    f'주면 판 휨(warpage)과 면내가 구속될 때의 좌굴(restrained_buckling)을 함께 낸다. '
                    f'없으면 자유 변형 · 곡률 · 잔류응력만 낸다.')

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
            f"κ_y=0(구속 폭)이고 **두 경우 답이 다르다** — 실제 지그가 어느 쪽인지 확인할 것. "
            f"bend_radius 와 함께만 쓴다(kappa 로 줄 때는 κ_y 를 0 · null 로 직접 적는다).")
_A_EPSILON0 = "지정 중립면 변형률 [εx, εy, γxy] (무차원) — 자유로 둘 성분은 null 이다. 생략하면 전부 자유다."
_A_PRESC_LOADS = ('자유 자유도에 걸 단위 폭당 하중 {"N": [...], "M": [...]} — 지정된 자유도의 '
                  '힘은 반력으로 풀리므로 여기 적지 않는다. 생략하면 0 이다.')

# ── 나머지 34 도구 (앱 전체 확장) ─────────────────────────────────────────────
_A_MODE_NA = _A_NEUTRAL_AXIS_MODE
_A_CRITERIA = (f'합격 기준 객체 — 받는 키는 {{{", ".join(_alts([k]) for k in EVAL.CRITERIA_KEYS)}}} '
               f'이고 값은 그 지표의 한계(숫자)다. 지원하지 않는 키는 note 로 되돌려 준다.')
_A_LANGUAGE = (f"리포트 언어 — {_alts(PIPE.REPORT_LANGUAGES)}. 제목 · 요약 · 표 머리가 바뀌고 숫자는 같다. "
               f"권고 · 경고 · 가정 · 정의 글은 한국어 그대로다.")
_A_LOADS_REQ = ('단위 폭당 하중 {"N": [Nx, Ny, Nxy], "M": [Mx, My, Mxy]} (필수) — N 은 힘/길이, '
                'M 은 모멘트(=힘). 압축은 음수다.')
_A_SCAN_PRINCIPAL = ("참이면 면내 주방향을 훑어 최대·최소 유효 강성 방향을 함께 낸다. "
                     "거짓이면 x·y 축 값만 낸다.")
_A_ANGLE_DELTA = "적층각 섭동량 [deg] — 각 ply 를 ±이 값만큼 돌려 지표 민감도를 센다."
_A_THICKNESS_REL = "두께 상대 섭동량(무차원, 0 초과 1 미만, 예 0.01 = 1%) — 각 ply 두께에 ±이 비율을 건다."
_A_MODULUS_REL = "탄성계수 상대 섭동량(무차원, 0 초과 1 미만, 예 0.01 = 1%) — 각 ply 물성에 ±이 비율을 건다."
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
# 같은 이름이라도 두 도구에서는 필수이고 margin 을 내지 않는다 — 공유하면 거짓이 된다(인자 감사)
_A_APPLIED_NX_POST = ("작용 압축 하중 크기 Nx (필수, 양수, 단위 폭당 힘/길이) — N_cr 과 견주어 좌굴 후 "
                      "진폭 · 강성비 · 유효폭을 낸다. N_cr 이하면 좌굴 전이다(buckled: false).")
_A_APPLIED_NX_SCALE = ("작용 압축 하중 크기 Nx (필수, 양수, 단위 폭당 힘/길이) — target_margin 은 이 "
                       "하중에 대한 N_cr/N 이다.")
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
                    'J/m², SI_mm 면 N/mm 다. G_Ic·G_IIc 를 주면 두 부분적층이 거울상인 계면은 '
                    '순수 Mode I(G_Ic)로 판정하고, 나머지 계면은 모드 분할을 정할 수 없어 '
                    'G_Ic ~ G_IIc 범위(보수값이 대표)로 답한다. 생략하면 개시 변형률 없이 G 순위만 낸다.')
_A_FIBER = ('섬유 물성 객체 {"E1", "E2", "G12", "nu12"} (횡등방, +선택 alpha1·alpha2·rho). '
            '유리섬유처럼 등방이면 E1 = E2 = E, G12 = E/(2(1+ν)), nu12 = ν 로 넣는다({"E", "nu"} '
            '꼴은 받지 않는다). 단위는 SI 면 Pa, SI_mm 면 MPa 다.')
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
_A_MAGNITUDE = ("방향 탐침 하중의 크기(단위 폭당) — 생략하면 1.0 이다. 결과는 크기에 "
                "무관하게 정규화되므로 보통 줄 필요가 없다.")
_A_TARGET_MARGIN = "목표 좌굴 여유(양수) — 1.0 이면 임계와 같아지는 두께다. 1.5 면 50% 여유다."
_A_CORE = ('코어 물성 객체 {"Ez", "Gc", "cell_size"?, "shear_strength"?} — Ez·Gc·shear_strength 는 '
           '응력 단위, cell_size 는 길이 단위다. cell_size 가 없으면 셀 내 딤플링을 보지 않는다.')
_A_APPLIED = ('면내 하중 {"N": [...], "M": [...]} (단위 폭당) — 면재 압축응력을 여기서 푼다. '
              '생략하면 면재 모드(주름 · 딤플링)의 여유는 내지 않는다 — 코어 전단 여유는 shear 와 '
              'core.shear_strength 로 따로 낸다.')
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
             "층과 층간 균열은 assess_interface_crack 이 본다.")
_A_BR_FRACTURE = ('파괴인성 객체 {"K_Ic": 양수} (필수) — SI 면 Pa√m, SI_mm 면 MPa√mm 다. '
                  'UTG·소다석회 유리는 0.7~0.8 MPa√m 규모다.')
_A_BR_STRESS = ("균열면을 여는 인장응력(응력 단위) — 주면 임계 결함크기 a_c 를 낸다. "
                "**굽힘반경에서 손으로 계산하지 말고** solve_prescribed_curvature 의 "
                "굽힘응력이나 recover_ply_stresses 의 그 ply σ 를 그대로 넣는다. "
                "applied_stress 와 flaw 중 적어도 하나는 있어야 한다.")
_A_BR_FLAW = (f'초기 결함 객체 {{{", ".join(_alts([k]) for k in PIPE.FLAW_KEYS)}}} — a 는 결함 '
              f'크기(길이 단위, 필수), geometry 는 형상(기본 "edge_crack_infinite" — 유리 '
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
                   "ply 가 n 장이면 0..n−2 다. assess_free_edge_delamination 의 계면이면 그 "
                   "plies[0] 을 넣는다(그쪽 interface 는 z 경계 번호라 하나 크다).")
_A_IC_ERR = (f'에너지방출률 객체 {{{", ".join(_alts([k]) for k in PIPE.ERR_KEYS)}}} — '
             f'SI 면 J/m², SI_mm 면 N/mm 다. 주면 혼합모드 분배와 기준 판정을 낸다. '
             f'assess_free_edge_delamination 의 G 는 모드를 가르지 않은 총 G 다 — 그 계면의 '
             f'mode_mix.basis 가 mirror_symmetry 면 순수 Mode I 이라 {{"G_I": G, "G_II": 0}}, '
             f'아니면 분할을 모르므로 외부 해석의 G_I · G_II 를 넣는다.')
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
_A_CG_FRACTURE = ('파괴인성 객체 {"K_Ic": 양수} — cycle(a_initial)과 함께 주면 불안정 파괴가 되는 '
                  '임계 결함크기를 내고 cycle.a_final 이 그것을 넘으면 경고한다.')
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

# 객체 인자의 칸마다 한 줄 뜻 — 같은 이름도 객체마다 뜻이 다르다(weibull.m 은 형상모수, growth.m 은
# Paris 지수). 단위는 unit_system 을 따르고 "SI · SI_mm" 순서로 적는다. 긴 풀이는 인자 설명에 있다.
_D_CRITERIA = {"max_abs_ns_offset_ratio": "|중립면 오프셋/두께| 상한",
               "max_condition_number": "정규화 ABD 조건수 상한",
               "max_coupling_ratio": "커플링 비 상한",
               "min_quasi_isotropy_score": "준등방 점수 하한"}
_D_FRACTURE_CRACK = {"applied_strain": "적용 변형률(무차원)", "gamma_target": "피보호층 Γ (J/m² · N/mm)",
                     "gamma_interface": "계면 Γ", "gamma_next_layer": "이웃 보호층 Γ"}
_D_RITZ_LOADS = {"Nx": "x 막하중(압축 양수)", "Ny": "y 막하중(압축 양수)", "Nxy": "면내 전단 막하중"}
_D_SHEAR = {"Vx": "x 횡전단력(힘/길이)", "Vy": "y 횡전단력(힘/길이)"}
_D_FRACTURE_EDGE = {"G_c": "단일 층간 인성 (J/m² · N/mm)", "G_Ic": "Mode I 층간 인성",
                    "G_IIc": "Mode II 층간 인성",
                    "eta": "BK 지수 — 지금은 결과를 바꾸지 않는다(모드가 정해지는 계면이 순수 Mode I 뿐)"}
_D_DIFFUSION = {"D": "확산계수 (m²/s · mm²/s)", "M_inf": "포화 흡습률 [%M]",
                "D0": "아레니우스 선지수", "Ed": "활성화 에너지 [J/mol]", "temperature_K": "온도 [K]"}
_D_CORE = {"Ez": "두께방향 압축 탄성계수", "Gc": "코어 전단 탄성계수", "cell_size": "셀 크기(길이)",
           "shear_strength": "코어 전단강도"}
_D_ADHESIVE = {"G": "접착층 전단 탄성계수", "thickness": "접착층 두께", "shear_strength": "접착층 전단강도"}
_D_CRACK = {"a": "균열 크기(반길이 · 반지름)", "geometry": "형상", "width": "판 폭(유한폭 형상)",
            "thickness": "판 두께 B", "Y": "형상계수 직접 지정", "T": "T-응력 직접 지정"}
_D_EVAL = {"r": "선단 거리(길이)", "theta_deg": "각도 [deg]"}
_D_HARDENING = {"n": "경화지수", "I_n": "HRR 고유값(문헌 표)", "alpha": "Ramberg–Osgood α",
                "eps_0": "기준 변형률"}
_D_FLAW = {"a": "결함 크기(길이)", "geometry": "형상", "width": "판 폭(유한폭 형상)", "Y": "형상계수 직접 지정"}
_D_WEIBULL = {"m": "형상모수", "sigma_0": "특성강도", "volume": "체적(비로만 쓴다)", "volume_0": "기준 체적"}
_D_SCG = {"A": "성장 계수(길이/s)", "n": "응력부식 지수", "duration_s": "버틸 시간 [s]"}
_D_ERR = {"G_I": "Mode I 에너지방출률", "G_II": "Mode II 에너지방출률"}
_D_TOUGH = {"G_Ic": "Mode I 층간 인성", "G_IIc": "Mode II 층간 인성", "eta": "BK 지수(기본 1)"}
_D_RCURVE = {"delta_G_bridging": "브리징 정상상태 몫", "bridging_length": "브리징 길이 척도",
             "delta_a": "자란 길이"}
_D_POWER_LAW = {"alpha": "G_I 항 지수", "beta": "G_II 항 지수"}
_D_GROWTH = {"C": "Paris 계수", "m": "Paris 지수", "delta_K_th": "문턱 ΔK", "gamma": "Walker 지수"}
_D_CYCLE = {"a_initial": "초기 균열 크기", "a_final": "끝 균열 크기", "geometry": "형상",
            "width": "판 폭(유한폭 형상)", "Y": "형상계수 직접 지정"}
_D_ROUGHNESS = {"hurst": "Hurst 지수", "sigma_0": "기준 거칠기", "length_ratio": "길이 비 L/L₀"}
_D_GI_PANEL = {"Lx": "하중 방향 변", "Ly": "다른 변", "L1": "긴 변", "L2": "짧은 변"}

def _guarded(fn, payload, **kwargs) -> dict:
    """모든 Tool의 공통 방어선 — 예외를 E501 envelope로 표준화 (stack trace 비노출, §11)."""
    try:
        return fn(payload, **kwargs)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None,
                         errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload=payload if isinstance(payload, dict) else {},
                         unit_system=payload.get("unit_system") if isinstance(payload, dict) else None)


def _tool(fn):
    """도구 등록 — docstring 의 들여쓰기를 걷어 설명으로 싣는다(3.12 는 docstring 을 그대로 둔다)."""
    return mcp.tool(annotations=READ_ONLY, description=inspect.cleandoc(fn.__doc__))(fn)


@_tool
def analyze_laminate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    include: Annotated[list[str] | None, Field(description=_A_INCLUDE,
                                                json_schema_extra=_enum(PIPE.VALID_INCLUDE))] = None,
    neutral_axis_mode: Annotated[str, Field(description=_A_NEUTRAL_AXIS_MODE,
                                             json_schema_extra=_enum(PIPE.NA_MODES))] = "clt_weighted",
    include_abd_6x6: Annotated[bool, Field(description=_A_INCLUDE_ABD_6X6)] = False,
    include_debug: Annotated[bool, Field(description=_A_INCLUDE_DEBUG)] = False,
) -> ENV.Envelope:
    """적층 정의 하나를 검증하고 ABD 강성 · 중립면 · 평가 지표 · 권고를 한 번에 계산한다 — 이 서버의 권장 진입점이다.

    처음이면 get_reference_cases 의 입력 예시를 그대로 넣어 본다. 한 단계만 필요하면 compute_abd_matrix ·
    compute_neutral_axis · evaluate_laminate 를, 하중 응답은 solve_load_response, 층별 응력과 파손은
    recover_ply_stresses, 후보 여럿은 batch_evaluate_laminates 를 쓴다. laminae[0] 이 최하단 ply 이고 각도는 +x → 섬유
    1축 CCW 양수다.

    응답 data 는 laminate_summary(ply 수 · 총두께 · 면밀도 · 대칭 여부), abd(A · B · D 와 정규화 Â · B̂ · D̂),
    neutral_surface(x · y 방향), indices(커플링 · 이방성 · 준등방 점수 · 중립면 오프셋 · 조건수 등),
    evaluation.recommendations 를 담는다. include 로 블록을 골라 줄일 수 있다. 응답의 warnings 와 assumptions 는 사용자에게
    함께 전한다.
    """
    return _guarded(PIPE.run_analysis, laminate, include=include,
                    neutral_axis_mode=neutral_axis_mode,
                    include_abd_6x6=include_abd_6x6, include_debug=include_debug)


@_tool
def validate_laminate_input(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
) -> ENV.Envelope:
    """적층 정의를 계산 없이 검증만 한다 — 입력을 대화로 짜는 중간 단계에 쓴다.

    오류마다 code · name · message · field · suggestion 을 주고, suggestion 만 따라 고쳐 다시 불러도 통과하도록 쓰여 있다. 계산
    도구들도 같은 검증을 먼저 거치므로, 바로 계산할 거라면 따로 부르지 말고 analyze_laminate 등을 곧장 부른다.

    통과하면 응답 data 는 valid · n_plies · total_thickness_si_m(SI 로 환산한 총두께 [m]) · is_symmetric_stack 을
    담는다. 단위 자릿수 의심(W110) 같은 경고도 함께 온다.
    """
    return _guarded(PIPE.run_validation, laminate)


@_tool
def compute_abd_matrix(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    include_abd_6x6: Annotated[bool, Field(description=_A_INCLUDE_ABD_6X6)] = False,
) -> ENV.Envelope:
    """ABD 강성 행렬만 계산한다 — A [N/m | N/mm] · B [N] · D [N·m | N·mm] 와 두께로 정규화한 Â · B̂ · D̂ [Pa | MPa].

    단위는 앞쪽이 unit_system = SI, 뒤쪽이 SI_mm 일 때다. 정규화는 Â = A/h, B̂ = √12·B/h², D̂ = 12·D/h³ 라 두께가 다른
    적층끼리 비교할 수 있다. 중립면 · 지표까지 함께 필요하면 analyze_laminate 를 쓴다.

    응답 data 는 laminate_summary 와 abd{A, B, D, A_hat, B_hat, D_hat}(각 3×3)를 담는다. include_abd_6x6 이면
    6×6 한 덩어리도 함께 낸다.
    """
    return _guarded(PIPE.run_analysis, laminate, include=("abd",), include_abd_6x6=include_abd_6x6)


@_tool
def compute_neutral_axis(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    mode: Annotated[str, Field(description=_A_MODE_NA,
                                json_schema_extra=_enum(PIPE.NA_MODES))] = "clt_weighted",
) -> ENV.Envelope:
    """중립면 위치만 계산한다 — x · y 방향을 따로, midplane 기준 · 최하단 기준 · 무차원 ζ = (z − z_bot)/h 세 표기로 함께 낸다.

    mode 는 clt_weighted(기본 — x 는 B11/A11, y 는 B22/A22)와 beam_equivalent(E_x 가중 도심)다. 대칭 적층이면 어느 정의든
    midplane(0)이다. ABD · 지표까지 함께 필요하면 analyze_laminate 를 쓴다.

    응답 data 는 laminate_summary 와 neutral_surface{mode, x, y, axis_definition} 를 담는다. 정의별 가정은
    axis_definition 에 있다.
    """
    return _guarded(PIPE.run_analysis, laminate, include=("neutral_axis",), neutral_axis_mode=mode)


@_tool
def evaluate_laminate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS, _D_CRITERIA))] = None,
) -> ENV.Envelope:
    """적층의 평가 지표(커플링 · 이방성 · 준등방 점수 · 중립면 오프셋 · 조건수)와 권고를 내고, criteria 를 주면 기준별 합격 여부를 판정한다.

    설계 기준(예: 커플링 비 0.05 이하)이 정해져 있을 때 쓴다. 기준 없이 전부를 한 번에 보려면 analyze_laminate, 후보 여럿을 한꺼번에 거르려면
    batch_evaluate_laminates 를 쓴다.

    응답 data 는 laminate_summary, indices(coupling_ratio · quasi_isotropy_score · ns_offset_ratio ·
    abd_condition_number 등), evaluation{recommendations, pass_fail} 을 담는다. pass_fail 은 criteria 를 줄
    때만 온다.
    """
    return _guarded(PIPE.run_analysis, laminate, include=("indices",), criteria=criteria)


@_tool
def solve_load_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    scan_principal_direction: Annotated[bool, Field(description=_A_SCAN_PRINCIPAL)] = True,
) -> ENV.Envelope:
    """단위 폭당 하중 N · M 에 대한 중립면 변형률 ε⁰ · 곡률 κ 와 유효 공학 상수를 선형 CLT 로 계산한다.

    힘 제어의 선형 응답만 필요할 때 쓴다. 층별 응력 · 파손 판정은 recover_ply_stresses, 곡률이나 굽힘반경을 지정하는 변위 제어는
    solve_prescribed_curvature, 재료 전단 비선형이 큰 [±45] 계열은 solve_nonlinear_shear_response 를 쓴다. 압축은 음수다.

    응답 data 는 response{epsilon0, kappa}, effective_constants{membrane(Ex · Ey · Gxy · ν_xy),
    bending}, v1_indices{membrane_bending_leakage, twist_under_bending,
    in_plane_principal_direction} 를 담는다.
    """
    return _guarded(PIPE.run_load_response, laminate, loads=loads,
                    scan_principal_direction=scan_principal_direction)


@_tool
def run_sensitivity_analysis(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    angle_delta_deg: Annotated[float, Field(description=_A_ANGLE_DELTA, json_schema_extra=_POSITIVE)] = 1.0,
    thickness_rel: Annotated[float, Field(description=_A_THICKNESS_REL, json_schema_extra=_FRACTION)] = 0.01,
    modulus_rel: Annotated[float, Field(description=_A_MODULUS_REL, json_schema_extra=_FRACTION)] = 0.01,
) -> ENV.Envelope:
    """ply 마다 각도 · 두께 · 탄성계수를 ± 섭동해 D̂11 · coupling_ratio · ζ_x 의 민감도를 중앙차분으로 계산한다.

    제조 공차에 대한 강건성을 볼 때 쓴다 — 2 × 3 × ply 수 번의 반복 호출을 한 번으로 줄인다. 섭동 크기는 angle_delta_deg ·
    thickness_rel · modulus_rel 로 정한다. 후보 적층 여럿을 비교하는 것은 batch_evaluate_laminates 가 한다.

    응답 data 는 base(기준값), rows(ply × 섭동 종류별 민감도), note 를 담는다. 계산 시간 예산(10 s)을 넘으면 E500 이다 — ply 수를 줄여
    다시 부른다.
    """
    return _guarded(PIPE.run_sensitivity, laminate, angle_delta_deg=angle_delta_deg,
                    thickness_rel=thickness_rel, modulus_rel=modulus_rel)


@_tool
def batch_evaluate_laminates(
    laminates: Annotated[list[dict], Field(description=_A_LAMINATES, json_schema_extra=_laminates_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS, _D_CRITERIA))] = None,
) -> ENV.Envelope:
    """적층안 여러 개(한 번에 최대 32개)를 일괄 평가해 케이스마다 핵심 지표 요약을 낸다.

    설계 탐색 루프(후보 생성 → 일괄 평가 → 선별)에 쓴다. 한 케이스가 오류여도 나머지는 계산하고, 상세가 필요한 후보만 analyze_laminate 로 다시 부른다.
    32개를 넘기면 거절하니 나눠서 부른다.

    응답 data 는 results[](index · name · status · error_codes · warning_codes · coupling_ratio ·
    quasi_isotropy_score · ns_offset_ratio · is_symmetric_stack, criteria 를 주면 pass_all — 판정 못 한 기준이
    있으면 None 과 undetermined)와 n_total · n_ok · n_error, 모르는 기준 키는 criteria_notes 를 담는다.
    """
    try:
        return PIPE.run_batch(laminates, criteria=criteria)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"laminates": laminates if isinstance(laminates, list) else []})


@_tool
def generate_design_report(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    criteria: Annotated[dict | None, Field(description=_A_CRITERIA, json_schema_extra=_keys(EVAL.CRITERIA_KEYS, _D_CRITERIA))] = None,
    language: Annotated[str, Field(description=_A_LANGUAGE,
                                    json_schema_extra=_enum(PIPE.REPORT_LANGUAGES))] = "ko",
) -> ENV.Envelope:
    """사람이 읽을 Markdown 설계 리포트와 LLM 용 요약을 만든다.

    분석을 마치고 보고 자료가 필요할 때 쓴다 — analyze_laminate · evaluate_laminate 의 내용을 사람이 읽을 글로 묶는다. 리포트에는 입력 ·
    ABD · 중립면 · 지표 · 권고 · 경고 · 가정이 payload_hash 와 함께 담겨 같은 입력으로 다시 만들 수 있다. language 는 "ko"(기본) |
    "en" 이고 숫자는 같다.

    응답 data 는 report_markdown(문자열)과 summary{name, n_plies, is_symmetric_stack, coupling_ratio,
    quasi_isotropy_score, zeta_x, recommendations} 를 담는다.
    """
    return _guarded(PIPE.run_report, laminate, criteria=criteria, language=language)


@_tool
def compute_thermal_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    panel: Annotated[dict | None, Field(description=_A_PANEL_THERMAL, json_schema_extra=_PANEL_LXLY)] = None,
    delta_C: Annotated[float | None, Field(description=_A_DELTA_C)] = None,
) -> ENV.Envelope:
    """온도 변화 ΔT · 수분 변화 ΔC 에 의한 자유 변형을 계산한다 — 유효 CTE · 곡률 · ply 잔류응력, panel 을 주면 판 휨과 구속 좌굴까지.

    리플로우 · 경화 냉각 · 흡습 휨에 쓴다. ΔT = T_현재 − T_무응력기준(경화 냉각은 음수)이다. 동박층 같은 혼합층은 먼저 homogenize_layer(방향이
    있으면 homogenize_patterned_layer)로 등가 물성을 만들어 넣는다. 시간에 따른 흡습량은 compute_moisture_uptake 가 준다. 휨이
    두께의 30% 를 넘으면 선형 해를 그대로 쓰지 말고 compute_bistable_shapes · compute_large_deflection 으로 확인한다(W130
    으로도 알린다).

    응답 data 는 response(ε⁰ · κ · kappa_per_K), effective_cte, residual_stress(per_ply · max_abs),
    thermal_loads 를, panel 을 주면 warpage(range = 동일 평면도, w_over_thickness)와 restrained_buckling(면내 구속
    시 좌굴)도 담는다. delta_T 와 delta_C 중 적어도 하나가 필요하고, 해당 ply 에 alpha · beta 가 없으면 E203 이다.
    """
    return _guarded(PIPE.run_thermal, laminate, delta_t=delta_T, panel=panel, delta_c=delta_C)


@_tool
def homogenize_layer(
    components: Annotated[list[dict], Field(description=_A_COMPONENTS, json_schema_extra=_components({}))],
) -> ENV.Envelope:
    """방향 없는 혼합층(예: 동박률이 있는 PCB 동박층)의 면내 등가 물성을 등방 Voigt 병렬 혼합으로 만든다.

    트레이스처럼 방향이 있는 패턴층은 homogenize_patterned_layer(직교이방), 섬유와 수지로 된 lamina 는
    derive_lamina_from_constituents 를 쓴다. E = Σf·E, α = Σ(f·E·α)/Σ(f·E)(힘 평형 가중)다. 단위계에 무관하다 — 출력
    단위는 입력과 같다.

    응답 data 는 material(등방 {type, E, nu, alpha, rho} — laminae[].material 에 그대로 넣는다)과 model ·
    definition · note · scope 를 담는다.
    """
    try:
        return PIPE.run_homogenize(components)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"components": components if isinstance(components, list) else []})


@_tool
def assess_crack_shielding(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    target_ply: Annotated[int, Field(description=_A_TARGET_PLY, json_schema_extra=_PLY_INDEX)],
    fracture: Annotated[dict | None, Field(description=_A_FRACTURE_CRACK, json_schema_extra=_keys(PIPE.FRACTURE_CRACK_KEYS, _D_FRACTURE_CRACK, closed=True, positive=("gamma_target", "gamma_interface", "gamma_next_layer")))] = None,
) -> ENV.Envelope:
    """얇은 취성 피보호층(target_ply)의 터널 크랙 발생 문턱과 이웃 보호층의 차폐 · 계면 편향 경향을 폐형해로 평가한다.

    유리 같은 취성층이 굽힘 · 인장에서 갈라지는지 볼 때 쓴다. 적용 변형률은 손으로 계산하지 말고 solve_prescribed_curvature 의
    surface_strain 을 fracture.applied_strain 에 넣는다. 결함 크기 기준의 취성 파괴는 assess_brittle_fracture, 균열선단
    장은 assess_crack_tip_field 를 쓴다.

    쓰는 식은 터널크랙 G_ss = πσ²h/(4Ē), 임계 σ_c = √(4ĒΓ/(πh)), Dundurs α(이웃 강성차 → 차폐 · 증폭), He–Hutchinson
    1/4 법칙(계면 편향), shear-lag 전달길이, 보호층 점탄성 이완(material.viscoelastic)에 따른 차폐 저하다.

    응답 data 는 target, neighbors[](이웃별 Dundurs α · β, 차폐 경향, 전달길이), crack_driving(σ · G_ss · 개구)을
    담는다. fracture 의 Γ 값을 주면 임계값과 여유도 낸다.
    """
    return _guarded(PIPE.run_crack_assessment, laminate, target_ply=target_ply, fracture=fracture)


@_tool
def recover_ply_stresses(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict | None, Field(description=_A_LOADS, json_schema_extra=_LOADS_NM)] = None,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    detail: Annotated[str, Field(description=_A_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES))] = "auto",
    panel: Annotated[dict | None, Field(description=_A_PANEL, json_schema_extra=_PANEL_LXLY)] = None,
) -> ENV.Envelope:
    """ply 마다 응력을 복원하고, 강도가 있으면 Tsai-Wu 강도비로 first-ply-failure 를 판정한다.

    하중(N · M, 선택 ΔT) 아래 어느 ply 가 먼저 파손되는지 볼 때 쓴다. 각 ply 의 bottom · mid · top 에서 적층판축 σx · σy · τxy 와
    재료축 σ1 · σ2 · τ12 를 낸다. material.strength{Xt, Xc, Yt, Yc, S}(압축 양수 관례)가 있는 ply 는 강도비 R(하중 R 배에서
    파손 — R > 1 이면 안전)과 Max Stress 지배 모드(섬유 · 횡 · 전단)를 함께 낸다. 한계하중은 run_progressive_failure, 방향별 최약은
    compute_failure_envelope, 자유 가장자리 박리는 assess_free_edge_delamination 을 쓴다.

    **압축 하중이면 panel 을 함께 준다** — 얇은 판은 강도 여유가 커도 좌굴이 먼저 온다. panel 이 있으면 governing_mode 가 강도 R 과 좌굴
    N_cr/|Nx| 를 같은 배수 척도로 정렬해 지배 모드를 알려 주고, 없으면 W130 으로 경고만 한다.

    응답 data 는 load_state, plies[], first_ply_failure{ply, location, tsai_wu_R, governing_mode,
    fails_at_current_load}, (panel) governing_mode 를 담는다. ply 가 32 장을 넘으면 detail="auto" 가 임계 상위 10
    개만 내고 truncation 을 붙인다.
    """
    return _guarded(PIPE.run_ply_stresses, laminate, loads=loads, delta_t=delta_T,
                    detail=detail, panel=panel)


@_tool
def check_design_rules(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    contiguity_limit: Annotated[int, Field(description=_A_CONTIGUITY_LIMIT, json_schema_extra=_range(minimum=1))] = 4,
) -> ENV.Envelope:
    """업계 적층 설계 관례(대칭 · 밸런스 · 10% · 연속 · 인접각 · 외층 보호 등)를 판정한다 — 물성은 필요 없다.

    적층안을 처음 낼 때 analyze_laminate 와 함께 첫 검토로 쓴다. 규칙마다 위반 여부뿐 아니라 물리적 이유와 고치는 방향을 준다. contiguity_limit
    은 같은 각도가 연달아 허용되는 장수다.

    응답 data 는 rules[]{rule, severity(hard | guideline | info), pass, found, why_it_matters,
    fix_hint} 와 summary{n_pass, n_fail, hard_fails} 를 담는다. 규칙은 symmetry · balance · ten_percent ·
    contiguity · adjacent_angle · outer_protection · single_ply_angle_group 이다.
    """
    return _guarded(PIPE.run_design_rules, laminate, contiguity_limit=contiguity_limit)


@_tool
def compute_buckling(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
    applied_Nx: Annotated[float | None, Field(description=_A_APPLIED_NX, json_schema_extra=_POSITIVE)] = None,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
    loads: Annotated[dict | None, Field(description=_A_RITZ_LOADS, json_schema_extra=_keys(PIPE.RITZ_LOAD_KEYS, _D_RITZ_LOADS, closed=True))] = None,
) -> ENV.Envelope:
    """직교이방 판의 좌굴 임계하중을 계산한다 — 2축 압축은 폐형해 · 1항 Ritz 로, 전단이 낀 조합하중은 다항 Ritz 로 푼다.

    길이 둘이다. ① 기본 — load_ratio = Ny/Nx(압축 양수)의 2축 압축. 단순지지 4변은 Navier 폐형해(m · n 스캔)이고 고정단이 낀 경계는 1항
    Ritz 라 **상계 — 비보수**다. D16 · D26 무시와 비대칭 적층의 D* 근사는 W130 으로 알린다. applied_Nx 를 주면 margin 을 낸다(판정은
    governing_factor).

    ② loads={"Nx", "Ny", "Nxy"}(압축 양수) — 전단 · 조합하중과 D16 · D26 을 근사 없이 다항 Ritz 로 푼다. 고정단이 낀 경계는
    순압축이라도 이 길이 정확하다. 이 길도 상계라 convergence.gap · converged 를 함께 읽고, D16 · D26 이 있으면 전단 부호에 따라 값이 갈리니
    부호를 모르면 governing_multiplier 를 쓴다.

    boundary 는 "simply_supported" | "clamped" | S · C 네 글자 — ①은 변 쌍(앞 둘 x · 뒤 둘 y)으로, ②는 x=0 · x=Lx
    · y=0 · y=Ly 순서로 읽는다(boundary_edges 로 확인). **자유변(F)은 거부한다**(E100). 두꺼운 판 · 샌드위치는
    transverse_shear_fsdt(횡전단 반영)로 판정한다.

    응답 data 는 ①이면 N_cr · mode · transverse_shear · margin, ②면 critical{multiplier, loads, mode}(배수가
    1 보다 작으면 이미 좌굴) · reversed_load_set · shear_sign_reversed · governing_multiplier · convergence 를
    담는다. 좌굴 이후는 compute_postbuckling, 목표 여유의 두께는 solve_required_thickness_scale 을 쓴다.
    """
    return _guarded(PIPE.run_buckling, laminate, panel=panel, load_ratio=load_ratio,
                    boundary=boundary, loads=loads,
                    applied_Nx=applied_Nx)


@_tool
def compute_natural_frequencies(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    n_modes: Annotated[int, Field(description=_A_N_MODES, json_schema_extra=_range(minimum=1, maximum=PIPE.MAX_FREQ_MODES))] = 5,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
) -> ENV.Envelope:
    """직교이방 판의 고유진동수 [Hz] 를 낮은 순으로 n_modes 개 계산한다.

    NVH · 공진 회피의 1차 판단에 쓴다. 전 ply 에 밀도 rho 가 필요하다. boundary 는 compute_buckling 의 기본 길과 같은
    코드("simply_supported" | "clamped" | S · C 네 글자 — 앞 두 글자 x 변 쌍, 뒤 두 글자 y 변 쌍)이고 **자유변(F)은 거부한다**.
    고정단이 낀 경계는 보 고유함수 1항 Ritz 라 진동수를 약간 높게(상계) 준다.

    전 ply 에 loss_factor(η)가 있으면 모달 감쇠(MSE 법)와 Q 를 함께 낸다. 횡전단 유연성 R_s = π²D11/(A55·a²) 와 1차 보정값
    corrected_f1_hz 를 transverse_shear 에 내고, R_s 가 0.02 를 넘으면 CLT 가 비보수라 W130 으로 알린다. 비대칭 적층의 D* 근사와
    D16 · D26 유의성도 W130 으로 알린다.

    응답 data 는 modes[]{m, n, f_hz, …}, rho_areal, transverse_shear, applicability, scan_limit 을 담는다.
    """
    return _guarded(PIPE.run_frequencies, laminate, panel=panel, n_modes=n_modes,
                    boundary=boundary)


@_tool
def run_progressive_failure(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    discount: Annotated[float, Field(description=_A_DISCOUNT, json_schema_extra=_range(exclusive_minimum=0, maximum=PIPE.DISCOUNT_MAX))] = 0.1,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """진행성 파손(ply discount)을 추적한다 — first-ply-failure 뒤 파손 ply 의 강성을 깎아 가며 한계하중까지 반복한다.

    하중 패턴 하나에서 첫 파손과 최종 지지 배수의 차이를 볼 때 쓴다. 첫 파손의 위치 · 상세는 recover_ply_stresses, 방향별 최약은
    compute_failure_envelope 를 쓴다. strength 가 없는 ply 는 탄성으로 둔다. 한계하중은 discount(파손 ply 의 잔존 강성 비율)에
    민감하다.

    응답 data 는 events[](사건별 ply · 모드 · R), first_ply_failure_R, ultimate_R(하중 제어 용량 = 최대 지지 배수),
    last_ply_R, ex_eff_after_events(사건별 유효 Ex), termination(종료 사유)을 담는다.
    """
    return _guarded(PIPE.run_progressive, laminate, loads=loads, discount=discount,
                    delta_t=delta_T)


@_tool
def compute_interlaminar_stresses(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    shear: Annotated[dict, Field(description=_A_SHEAR_REQ, json_schema_extra=_keys(("Vx", "Vy"), _D_SHEAR, closed=True))],
    detail: Annotated[str, Field(description=_A_FATIGUE_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES_AUTO_FULL))] = "auto",
) -> ENV.Envelope:
    """횡전단력 Vx · Vy 에 의한 층간 전단응력 τxz · τyz 분포를 3D 평형식으로 복원하고 ILSS 대비 여유를 낸다.

    굽힘 모멘트가 위치에 따라 변하는(횡전단력이 있는) 부재의 박리 위험을 볼 때 쓴다. 등방 단일층이면 τmax = 1.5V/h 포물선이다. 순수 면내 하중의 자유 가장자리
    박리는 assess_free_edge_delamination 이 본다 — 여기서는 정성 순위(free_edge_risk_ranking)만 준다(W130).

    응답 data 는 tau_xz(Vy 가 있으면 tau_yz 도){applied_V, peak, profile, ilss_margins, critical_location} 와
    free_edge_risk_ranking[] 을 담는다. material.ilss 가 있으면 계면별 margin = ILSS/|τ|(1 미만이면 박리 예상)다.
    detail="auto" 는 두꺼운 적층에서 |τ| 상위 점만 낸다.
    """
    return _guarded(PIPE.run_interlaminar, laminate, shear=shear, detail=detail)


@_tool
def estimate_fatigue_life(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads_max: Annotated[dict, Field(description=_A_LOADS_MAX, json_schema_extra=_LOADS_NM)],
    loads_min: Annotated[dict | None, Field(description=_A_LOADS_MIN, json_schema_extra=_LOADS_NM)] = None,
    detail: Annotated[str, Field(description=_A_FATIGUE_DETAIL,
                                  json_schema_extra=_enum(PIPE.DETAIL_MODES_AUTO_FULL))] = "auto",
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """등진폭 하중 사이클 하나에 대한 ply 별 피로 수명(반복 횟수)을 추정한다.

    재료축 성분(σ1 · σ2 · τ12)마다 부호를 살린 진폭 · 평균에 표준 Goodman 과 S-N 을 적용하고, 수명이 가장 짧은 성분을 지배 성분으로 낸다. 각 ply
    에 strength 와 fatigue{model_type: "log_linear" | "basquin", k | b} 가 필요하고 없는 ply 는 빼고 W120 으로
    알린다(임계 ply 가 빠지면 수명을 과대평가한다). loads_min 을 생략하면 영-인장(R = 0)이고 완전반복은 부호 반대 하중이다.

    블록이 여럿인 변진폭은 estimate_spectrum_life, 초기 결함에서 자라는 균열은 assess_crack_growth_rate 를 쓴다.

    응답 data 는 life_cycles(임계 ply 수명 — 등진폭 · 비례하중 1차 근사), critical_ply{ply, governing_component,
    sigma_amplitude, sigma_mean, cycles_to_failure, …}, plies[], tied_plies, cycle 을 담는다.
    """
    return _guarded(PIPE.run_fatigue, laminate, loads_max=loads_max, loads_min=loads_min,
                    detail=detail, delta_t=delta_T)


@_tool
def compute_bistable_shapes(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
    delta_C: Annotated[float | None, Field(description=_A_DELTA_C)] = None,
) -> ENV.Envelope:
    """비대칭 적층이 경화 후 실제로 띠는 형상 — 안장 하나인지, 서로 거울상인 원통 둘(쌍안정)로 갈리는지 — 과 그 임계 판 크기를 계산한다.

    선형 CLT(compute_thermal_response)는 판 크기와 무관하게 안장 하나만 준다. 실제로는 판이 임계 크기를 넘으면 안장이 불안정해지고 원통 둘로
    분기한다(Hyer) — 분기가 판 크기에 달려 있어 panel 이 필수다. delta_T 나 delta_C 중 적어도 하나가 필요하고(경화 냉각은 음수) 해당 ply 에
    alpha · beta 가 없으면 E203 이다.

    응답 data 는 equilibria[](정지점별 곡률 · 형상 · 안정성 · 에너지), stable_count, bistable, critical_panel,
    energy_barrier(스냅스루 장벽), linear_reference(선형 해 대조)를 담는다. 스냅 하중은 계산하지 않는다. γxy⁰ = κxy = 0 가정이라
    [±θ] 반대칭의 비틀림 형상은 담지 못한다(W130).
    """
    return _guarded(PIPE.run_bistable_shapes, laminate, delta_t=delta_T, panel=panel,
                    delta_c=delta_C)


@_tool
def compute_large_deflection(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    pressure: Annotated[float, Field(description=_A_PRESSURE)],
    edge_condition: Annotated[str, Field(description=_A_EDGE_CONDITION,
                                          json_schema_extra=_enum(PIPE.EDGE_CONDITIONS))] = "movable",
) -> ENV.Envelope:
    """균일 압력을 받는 판의 기하 비선형(von Kármán) 대처짐을 계산한다 — 처짐이 두께 수준을 넘으면 막 신장 때문에 선형 해보다 훨씬 덜 처진다.

    처짐이 두께의 30% 를 넘을 때 쓴다(넘지 않으면 선형으로 충분하다고 W130 으로 알린다). 4변 단순지지 1항 Galerkin(αW + βW³ = 16q/π²)이다.
    edge_condition 은 "movable"(면내 이동 자유 — 기본 · 보수적)과 "immovable"(면내 구속) 두 극단이고 강성이 크게 다르니 둘 다 확인한다.
    압축 좌굴 이후는 compute_postbuckling 을 쓴다.

    응답 data 는 w_center(비선형), w_center_linear(대조), w_over_thickness, stiffening_ratio,
    membrane_dominant, applicability 를 담는다.
    """
    return _guarded(PIPE.run_large_deflection, laminate, panel=panel, pressure=pressure,
                    edge_condition=edge_condition)


@_tool
def compute_postbuckling(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    applied_Nx: Annotated[float, Field(description=_A_APPLIED_NX_POST, json_schema_extra=_POSITIVE)],
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
) -> ENV.Envelope:
    """좌굴 이후(N > N_cr) 거동을 계산한다 — 처짐 진폭 · 면내 접선강성 저하 · 유효폭.

    compute_buckling 은 N_cr 까지만 답한다. 박판은 좌굴 뒤에도 하중을 더 받으며 면내 강성이 떨어지고 하중이 가장자리로 재분배된다 — 그 크기를 볼 때
    쓴다. applied_Nx 는 압축 크기(양수), load_ratio = Ny/Nx 다. 하중을 받지 않는 가장자리가 면내로 자유롭게 움직인다고 가정한다.

    응답 data 는 N_cr, buckled, load_over_critical, amplitude · amplitude_over_thickness,
    stiffness_ratio(좌굴 후/전 면내 접선강성 — 등방 정사각에서 0.5), effective_width_ratio(b_eff/b = √(N_cr/N))를 담는다.
    W/h 가 3 을 넘으면 1항 근사 범위를 벗어나 W130 이다.
    """
    return _guarded(PIPE.run_postbuckling, laminate, panel=panel, applied_Nx=applied_Nx,
                    load_ratio=load_ratio)


@_tool
def solve_nonlinear_shear_response(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
) -> ENV.Envelope:
    """재료 면내 전단 비선형(Hahn–Tsai, γ12 = τ12/G12 + S6666·τ12³)을 반영해 하중 응답을 푼다.

    전단 지배 적층([±45] 계열)은 기지 지배 전단이 비선형으로 물러져 선형 CLT(solve_load_response)가 강성을 크게 과대평가한다 — 그 차이를 볼 때
    쓴다. 각 ply 에 material.shear_nonlinear{S6666}(1/응력³)이 필요하고 없는 ply 는 선형으로 두고 W120 으로 알린다. 형상이 커서
    생기는 기하 비선형은 compute_large_deflection · compute_postbuckling 이 본다.

    응답 data 는 response(비선형)와 linear_response(대조), softening(할선/선형 유효상수 비), per_ply(τ12 · γ12 ·
    G12_secant), convergence 를 담는다. 3차식에는 강도 한계가 없어 파손 이후에도 답을 낸다 — γ12 > 0.05 면 W130 이 뜨니
    recover_ply_stresses 로 파손 판정을 함께 한다.
    """
    return _guarded(PIPE.run_nonlinear_shear, laminate, loads=loads)


@_tool
def assess_free_edge_delamination(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    loads: Annotated[dict, Field(description=_A_LOADS_REQ, json_schema_extra=_LOADS_NM)],
    fracture: Annotated[dict | None, Field(description=_A_FRACTURE_EDGE, json_schema_extra=_keys(PIPE.FRACTURE_EDGE_KEYS, _D_FRACTURE_EDGE, closed=True, positive=PIPE.FRACTURE_EDGE_KEYS))] = None,
) -> ENV.Envelope:
    """면내 하중을 받는 적층의 자유 가장자리 박리 구동력을 계산한다 — 면내 강도로는 안전한데 가장자리에서 먼저 뜯기는 경우를 잡는다.

    recover_ply_stresses 가 여유 있다고 해도 각도 차가 큰 계면이 있으면 함께 본다. 가장자리에서 σy · τxy 가 0 이 되어야 해서 그 불균형이 층간
    응력으로 넘어가는 모드다(compute_interlaminar_stresses 는 횡전단력이 있어야 하고 순수 면내 인장에서는 0 을 준다). O'Brien 폐형해 G =
    (ε_x²·h/2)(E_LAM − E*) 는 박리 길이에 무관해 개시 변형률이 닫힌 꼴로 나온다. 축인장이 전제라 M 이 있으면 W130 이다.

    fracture 는 {G_c}(단일 인성) 또는 {G_Ic, G_IIc}(모드별)다. 모드별이면 두 부분적층이 거울상인 계면은 대칭 논증으로 순수 Mode
    I(G_Ic)이고, 나머지 계면은 모드 분할을 정할 수 없어 G_Ic ~ G_IIc 범위로 답한다(보수값이 대표). 생략하면 G 순위만 낸다.

    응답 data 는 interfaces[](계면별 G · delta_E · dominant_driver: peel | transverse_shear |
    in_plane_shear | none · mode_mix · 개시변형률 · 여유율), governing_interface, applied_strain_x,
    laminate_modulus_Ex 를 담는다. 구동력은 크기 규모 지표이지 응력장이 아니다 — 실제는 특이점이 있는 3D 문제다. 계면 균열로 이어 볼 때는
    assess_interface_crack 의 interface 에 그 계면의 plies[0] 을 넣는다.
    """
    return _guarded(PIPE.run_free_edge_delamination, laminate, loads=loads, fracture=fracture)


@_tool
def derive_lamina_from_constituents(
    fiber: Annotated[dict, Field(description=_A_FIBER)],
    matrix: Annotated[dict, Field(description=_A_MATRIX)],
    fiber_volume_fraction: Annotated[float, Field(description=_A_VF, json_schema_extra=_range(exclusive_minimum=0, maximum=1))],
    model: Annotated[str, Field(description=_A_MICRO_MODEL,
                                 json_schema_extra=_enum(PIPE.MICRO_MODELS))] = "halpin_tsai",
    xi_E2: Annotated[float | None, Field(description=_A_XI_E2, json_schema_extra=_POSITIVE)] = None,
    xi_G12: Annotated[float | None, Field(description=_A_XI_G12, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """섬유 · 수지 물성과 섬유 체적분율에서 lamina 직교이방 물성(E1 · E2 · G12 · ν12, 선택 α1 · α2 · ρ)을 추정한다.

    ply 물성을 모를 때 체인의 시작점이다 — 수지 측정값(예: MaterialTwin 앱)을 넣고 결과를 laminae[].material 에 그대로 넣는다(source =
    estimated 로 추적된다). 동박층 같은 혼합층은 homogenize_layer · homogenize_patterned_layer 를 쓴다. model 은
    "halpin_tsai"(기본) | "chamis" 다. 단위계에 무관하다 — 출력 단위는 입력과 같다.

    응답 data 는 material, bounds(E2 · G12 의 Reuss–Voigt 경계), model, xi, definition, usage 를 담는다. E1 ·
    ν12 는 섬유 지배라 믿을 만하지만 E2 · G12 는 기지 지배라 불확실성이 크다(W120) — bounds 를 사용자에게 함께 전한다.
    """
    try:
        return PIPE.run_micromechanics(fiber, matrix, fiber_volume_fraction, model=model,
                                       xi_E2=xi_E2, xi_G12=xi_G12)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"fiber": fiber if isinstance(fiber, dict) else {}})


@_tool
def compute_moisture_uptake(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    diffusion: Annotated[dict, Field(description=_A_DIFFUSION, json_schema_extra=_keys(PIPE.DIFFUSION_KEYS, _D_DIFFUSION, positive=PIPE.DIFFUSION_KEYS))],
    time_s: Annotated[float | None, Field(description=_A_TIME_S, json_schema_extra=_range(minimum=0))] = None,
    mode: Annotated[str, Field(description=_A_MOISTURE_MODE,
                                json_schema_extra=_enum(PIPE.MOISTURE_MODES))] = "absorption",
) -> ENV.Envelope:
    """Fickian 확산으로 흡습(또는 베이크 탈습)의 시간 ↔ 수분율을 계산한다 — "며칠이면 포화하나", "베이크 몇 시간이면 되나" 에 답한다.

    compute_thermal_response 는 흡습 변형(delta_C)만 다루고 시간이 없다 — 이 도구 결과의 state.delta_C_for_thermal_tool
    을 그대로 넘기면 휨까지 이어진다. 무차원 시간 τ = D·t/h² 하나가 지배한다(두께가 2 배면 시간이 4 배). D · M_inf 는 재료 · 환경 측정값이어야
    한다(W120 · W130).

    응답 data 는 characteristic_times{t50, t90, t99}, M_inf, diffusivity_SI_m2_per_s 를, time_s 를 주면
    state{tau, uptake_fraction, moisture_content, delta_C_for_thermal_tool, …} 와 두께방향 profile[] 도
    담는다.
    """
    return _guarded(PIPE.run_moisture_uptake, laminate, diffusion=diffusion,
                    time_s=time_s, mode=mode)


@_tool
def assess_partial_composite_bending(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    span: Annotated[float, Field(description=_A_SPAN, json_schema_extra=_POSITIVE)],
    core_ply: Annotated[int | None, Field(description=_A_CORE_PLY, json_schema_extra=_CORE_INDEX)] = None,
) -> ENV.Envelope:
    """순응 중간층(OCA · PSA 등)이 낀 스택의 실제 굽힘강성을 Newmark 부분상호작용 정해로 계산한다 — CLT 가 몇 배 과대평가하는지 준다.

    CLT 는 모든 층이 완전합성으로 함께 굽는다고 본다. 무른 중간층이 있으면 면재끼리 미끄러져 실제 굽힘강성이 훨씬 낮다 — 폴더블 · 접합 스택의 처짐 · 좌굴 ·
    진동수를 CLT 로 보기 전에 쓴다. 합성도가 스팬에 크게 달려 span 이 필수다. core_ply 를 생략하면 무른 중간층을 자동으로 찾고, 순응층이 여럿이면 계면도
    그만큼 두고 함께 푼다. 시간에 따른 이완은 solve_stress_relaxation(span 을 줄 때)이 본다.

    응답 data 는 composite_action f(0 = 각자 굽음, 1 = CLT 와 같음), EI_layered · EI_full_CLT · EI_effective,
    clt_overprediction(CLT ÷ 실제 — 1 보다 크면 처짐 · 좌굴 · 진동수가 모두 낙관적), core_ply, faces, shear_lag 를 담는다.
    순응층에 G13 이 없으면 G12 로 대신하고 W120 으로 알린다.
    """
    return _guarded(PIPE.run_partial_composite, laminate, span=span, core_ply=core_ply)


@_tool
def solve_prescribed_curvature(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    kappa: Annotated[list | None, Field(description=_A_KAPPA, json_schema_extra=_VEC3)] = None,
    bend_radius: Annotated[float | None, Field(description=_A_BEND_RADIUS, json_schema_extra=_POSITIVE)] = None,
    bend_axis: Annotated[str, Field(description=_A_BEND_AXIS,
                                     json_schema_extra=_enum(PIPE.BEND_AXES))] = "x",
    width: Annotated[str, Field(description=_A_WIDTH,
                                 json_schema_extra=_enum(PIPE.WIDTH_MODES))] = "free",
    epsilon0: Annotated[list | None, Field(description=_A_EPSILON0, json_schema_extra=_VEC3)] = None,
    loads: Annotated[dict | None, Field(description=_A_PRESC_LOADS, json_schema_extra=_LOADS_NM)] = None,
) -> ENV.Envelope:
    """곡률 · 굽힘반경을 지정하는 변위 제어로 적층 응답을 푼다 — 폴더블 · 롤투롤 · 맨드릴 굽힘의 실제 구속이다.

    다른 도구는 힘 제어(N · M)다. 곡률이 주어진 문제에 M = D·κ 지름길을 쓰면 비대칭 스택에서 크게 틀리므로, 이 도구는 K[ε⁰; κ] = [N; M] 를 지정
    · 미지 자유도로 나눠 정확히 푼다. bend_radius + bend_axis 또는 kappa(자유 성분은 null)로 곡률을 주고 epsilon0 로 면내 변형도 지정할
    수 있다. width 는 "free"(M_y = 0, 기본)와 "constrained"(κ_y = 0)의 답이 다르니 실제 지그를 확인한다.

    응답 data 는 response{epsilon0, kappa}(완전한 값), equivalent_loads(recover_ply_stresses 에 그대로 넘겨 파손
    판정까지 잇는다), surface_strain(assess_crack_shielding 의 applied_strain 에 넣을 값 — 손으로 (z − z_ns)/R 을
    계산하지 않는다), per_ply_strain, naive_D_kappa(지름길과의 대조)를 담는다. 곡률을 고정한 채 시간에 따른 이완은
    solve_stress_relaxation 을 쓴다.
    """
    return _guarded(PIPE.run_prescribed_curvature, laminate, kappa=kappa,
                    bend_radius=bend_radius, bend_axis=bend_axis, width=width,
                    epsilon0=epsilon0, loads=loads)


@_tool
def compute_failure_envelope(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    plane: Annotated[str, Field(description=_A_PLANE,
                                 json_schema_extra=_enum(PIPE.ENVELOPE_PLANES))] = "Nx-Ny",
    magnitude: Annotated[float | None, Field(description=_A_MAGNITUDE, json_schema_extra=_POSITIVE)] = None,
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """하중 방향별 first-ply-failure 포락선을 계산한다 — 고정 격자(72 방향, 5° 간격)로 어느 하중 방향이 가장 약한지 결정론적으로 준다.

    최약 방향을 반복 호출로 찾지 말고 이 도구를 쓴다. 방향마다 Tsai-Wu 강도비를 계산하고, delta_T 를 주면 열잔류를 넣어 R 을 2차식으로 푼다(잔류는 하중
    배수와 함께 커지지 않는다). plane 은 "Nx-Ny"(기본) | "Nx-Nxy" | "Mx-My" 다. 한계하중은 run_progressive_failure, 한
    하중의 ply 상세는 recover_ply_stresses 를 쓴다.

    응답 data 는 points[](방향별 failure_load · 임계 ply · 지배 모드), weakest{angle_deg, failure_load,
    critical_ply, mode}, strongest, anisotropy_ratio(최강/최약 — 방향 민감도)를 담는다.
    """
    return _guarded(PIPE.run_failure_envelope, laminate, plane=plane, magnitude=magnitude,
                    delta_t=delta_T)


@_tool
def solve_required_thickness_scale(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    panel: Annotated[dict, Field(description=_A_PANEL_REQ, json_schema_extra=_PANEL_LXLY)],
    applied_Nx: Annotated[float, Field(description=_A_APPLIED_NX_SCALE, json_schema_extra=_POSITIVE)],
    target_margin: Annotated[float, Field(description=_A_TARGET_MARGIN, json_schema_extra=_POSITIVE)] = 1.0,
    load_ratio: Annotated[float, Field(description=_A_LOAD_RATIO)] = 0.0,
    boundary: Annotated[str, Field(description=_A_BOUNDARY,
                                    json_schema_extra=_enum(_BOUNDARY_VALUES))] = "simply_supported",
) -> ENV.Envelope:
    """목표 좌굴 여유를 만족하는 최소 두께 배율 s 를 역산한다 — 전 ply 를 같은 배율로 키우면 D ∝ s³ 이라 N_cr ∝ s³ 이다.

    compute_buckling 을 이분법으로 거듭 부르지 말고 이 도구를 한 번 부른다. applied_Nx · load_ratio · boundary 는
    compute_buckling 의 기본 길과 같고 target_margin 은 목표 N_cr/N(기본 1.0)이다. 횡전단 유연성이 유의하면 배율을 키운 판의 FSDT
    보정까지 반영한다(CLT 만의 값은 required_scale_clt_only).

    응답 data 는 required_scale, required_total_thickness · scaled_ply_thicknesses, N_cr_current ·
    N_cr_scaled, current_margin, shear_flexibility, mode 를 담는다. 균일 배율만 유효하다 — 일부 ply 만 두껍게 하거나 순서를
    바꾸면 지수 법칙이 깨진다(W130).
    """
    return _guarded(PIPE.run_required_scale, laminate, panel=panel, applied_Nx=applied_Nx,
                    target_margin=target_margin, load_ratio=load_ratio, boundary=boundary)


@_tool
def assess_sandwich_local_failure(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    core: Annotated[dict, Field(description=_A_CORE, json_schema_extra=_keys(PIPE.CORE_KEYS, _D_CORE, closed=True, positive=PIPE.CORE_KEYS))],
    applied: Annotated[dict | None, Field(description=_A_APPLIED, json_schema_extra=_LOADS_NM)] = None,
    shear: Annotated[dict | None, Field(description=_A_SHEAR_OPT, json_schema_extra=_keys(("Vx", "Vy"), _D_SHEAR, closed=True))] = None,
    core_ply: Annotated[int | None, Field(description=_A_CORE_PLY, json_schema_extra=_CORE_INDEX)] = None,
) -> ENV.Envelope:
    """샌드위치 패널의 국부 파손 셋 — 면재 주름 · 셀 내 딤플링 · 코어 전단 — 을 대수식으로 판정한다.

    면재 강도가 통과해도 이 모드가 먼저 올 수 있다. compute_buckling · compute_natural_frequencies 가 R_s > 0.02 로 샌드위치를
    CLT 밖이라고 경고하면 이 도구로 넘어온다. 허니콤은 면내 E 와 두께방향 E_z 가 크게 달라 ply 물성으로 대신할 수 없어 core 로 따로 받는다. 주름은
    Hoff–Mautner σ_wr = k(E_f·E_z·G_c)^(1/3) 인데 k 가 문헌마다 0.5 ~ 0.825 로 갈려 한 값이 아니라 범위로 준다 — 보수값으로
    판정한다. 딤플링은 core.cell_size, 코어 전단은 shear 를 줘야 본다.

    응답 data 는 modes{face_wrinkling, intracell_dimpling, core_shear}, applied 를 주면 face_stress(면재 최대
    압축응력 · Tsai-Wu)와 governing{mode, margin, margins}, 그리고 core_ply · faces 를 담는다.
    """
    return _guarded(PIPE.run_sandwich_local, laminate, core=core, applied=applied,
                    shear=shear, core_ply=core_ply)


@_tool
def estimate_spectrum_life(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    blocks: Annotated[list, Field(description=_A_BLOCKS, json_schema_extra=_BLOCKS)],
    delta_T: Annotated[float | None, Field(description=_A_DELTA_T)] = None,
) -> ENV.Envelope:
    """변진폭 하중 스펙트럼(블록 여럿)의 피로 손상을 Miner 선형 누적으로 계산한다 — 손으로 Σn/N 을 더하지 않는다.

    estimate_fatigue_life 는 등진폭 블록 하나만 받는다. 블록마다 지배 성분이 다르면(열사이클은 σ2, 진동은 τ12) 손합산은 ply · 성분 정합을 놓쳐
    틀린다. delta_T 를 주면 모든 블록에 경화 냉각 잔류(평균응력 이동)를 반영한다. 재료 조건(strength · fatigue)은
    estimate_fatigue_life 와 같다.

    응답 data 는 blocks[](블록별 손상 · 임계 ply · 지배 성분), total_damage(D = Σn/N), repeats_to_failure(1/D — 이
    스펙트럼을 몇 번 반복하면 파손하나), damage_by_ply[], governing_components 를 담는다. Miner 는 하중 순서를 무시한다 — 자릿수
    판단용이다(W130).
    """
    return _guarded(PIPE.run_load_spectrum, laminate, blocks=blocks, delta_t=delta_T)


@_tool
def homogenize_patterned_layer(
    components: Annotated[list[dict], Field(description=_A_COMPONENTS, json_schema_extra=_components(
        {"exclusiveMinimum": -1, "exclusiveMaximum": 0.5}))],
) -> ENV.Envelope:
    """방향이 있는 패턴층(동박 트레이스 등)을 평행 스트라이프로 보고 직교이방 등가 물성을 만든다 — 패턴 방향을 살린다.

    homogenize_layer 는 등방 Voigt 라 방향이 사라져 패턴 방향만 다른 스택업을 구별하지 못한다. PCB 의 실린더 · 새들 휨처럼 방향 비대칭이 만드는
    형상을 보려면 이 도구를 쓴다. E1 = Σf·E(스트라이프 방향, 등변형), E2 = 1/Σ(f/E)(가로, 등응력), α1 은 강성 가중, α2 는 Schapery 다.
    전 상이 같은 물성이면 homogenize_layer 와 같다. 단위계에 무관하다.

    응답 data 는 material(직교이방 {type, E1, E2, G12, nu12, alpha1, alpha2, rho})과 anisotropy{E1_over_E2,
    alpha2_over_alpha1} 를 담는다. 결과를 laminae 에 넣고 angle_deg 를 트레이스 방향으로 둔다 — 그래야 패턴 방향이 휨 형상에 반영된다.
    """
    try:
        return PIPE.run_patterned_layer(components)
    except Exception as e:  # noqa: BLE001
        return ENV.build(data=None, errors=[item("E501", detail=type(e).__name__)],
                         warnings=[], payload={"components": components if isinstance(components, list) else []})


@_tool
def assess_bonded_lap_joint(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    adhesive: Annotated[dict, Field(description=_A_ADHESIVE, json_schema_extra=_keys(PIPE.ADHESIVE_KEYS, _D_ADHESIVE, closed=True, positive=PIPE.ADHESIVE_KEYS))],
    overlap: Annotated[float, Field(description=_A_OVERLAP, json_schema_extra=_POSITIVE)],
    load: Annotated[float, Field(description=_A_LOAD_LJ, json_schema_extra=_POSITIVE)],
    laminate_2: Annotated[dict | None, Field(description=_A_LAMINATE_2, json_schema_extra=_laminate_schema)] = None,
    joint_type: Annotated[str, Field(description=_A_JOINT_TYPE,
                                      json_schema_extra=_enum(PIPE.JOINT_TYPES))] = "double_lap",
) -> ENV.Envelope:
    """접착 겹치기 이음의 접착층 전단 분포를 Volkersen 전단지연으로 계산한다 — 겹침을 늘려도 피크 전단이 줄지 않는 포화를 짚는다.

    ω² = (G_a/t_a)(1/EA₁ + 1/EA₂), τ_peak/τ_avg = (ωL/2)·coth(ωL/2) 라 ωL/2 ≫ 1 이면 피크가 겹침 길이에 무관해진다.
    overlap · load 는 단위 폭당이고 laminate_2 를 생략하면 같은 피착재로 본다. joint_type 은 "double_lap"(기본, 편심 없음)과
    "single_lap" 이다 — single_lap 은 굽힘 peel 이 보통 먼저 파손시키는데 Volkersen 은 peel 을 담지 않아 **비보수**다(W130).
    피착재 적층 자체의 강도는 recover_ply_stresses, 접착층이 낀 스택의 굽힘강성은 assess_partial_composite_bending 이 본다.

    응답 data 는 tau_avg · tau_peak · peak_over_average, profile[](τ 분포), overlap_efficiency(겹침 중 실효
    비율), saturation_overlap(이걸 넘으면 늘려도 소용없는 길이), shear_lag, adherends 를, adhesive.shear_strength 를
    주면 margin(peak 기준으로 판정)도 담는다.
    """
    return _guarded(PIPE.run_lap_joint, laminate, adhesive=adhesive, overlap=overlap,
                    load=load, laminate_2=laminate_2, joint_type=joint_type)


@_tool
def assess_notched_strength(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    hole_diameter: Annotated[float, Field(description=_A_HOLE_DIAMETER, json_schema_extra=_POSITIVE)],
    unnotched_strength: Annotated[float | None, Field(description=_A_UNNOTCHED, json_schema_extra=_POSITIVE)] = None,
    d0: Annotated[float | None, Field(description=_A_D0, json_schema_extra=_POSITIVE)] = None,
    a0: Annotated[float | None, Field(description=_A_A0, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """원공이 있는 적층판의 응력집중계수 K_T(확정값)와 노치 강도 σ_OH(조건부값)를 나눠서 준다.

    K_T∞ = 1 + √(2(√(Ex/Ey) − νxy) + Ex/Gxy) 는 순수 폐형해다(등방이면 3). 노치 강도는 Whitney–Nuismer 인데 특성거리
    d0(점응력) · a0(평균응력)는 재료 · 적층별 시험 피팅 상수라 답이 크게 민감하다 — 그래서 d0 · a0 를 주지 않으면 노치 강도를 내지 않는다(임의 기본값은
    그럴듯한 오답이 된다). 주면 비(σ_OH/σ_un)를, unnotched_strength 도 주면 σ_OH 를 계산하되 W130 으로 그 종속을 적는다. 무한 판 가정이라
    구멍이 판 폭의 1/5 을 넘으면 유한 폭 보정이 필요하다. 구멍 없는 적층의 강도 판정은 recover_ply_stresses ·
    compute_failure_envelope, 날카로운 균열은 assess_crack_tip_field(등방) · assess_interface_crack(복합재)을 쓴다.

    응답 data 는 K_T, effective_constants{Ex, Ey, Gxy, nu_xy}, confidence{K_T, notched_strength} 를, d0
    · a0 를 주면 notched_strength(비 ratio, 강도까지 주면 sigma_OH)도 담는다.
    """
    return _guarded(PIPE.run_notched_strength, laminate, hole_diameter=hole_diameter,
                    unnotched_strength=unnotched_strength, d0=d0, a0=a0)


@_tool
def solve_stress_relaxation(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    times_s: Annotated[list, Field(description=_A_TIMES_S, json_schema_extra=_TIMES)],
    bend_radius: Annotated[float | None, Field(description=_A_BEND_RADIUS, json_schema_extra=_POSITIVE)] = None,
    kappa: Annotated[list | None, Field(description=_A_KAPPA, json_schema_extra=_VEC3)] = None,
    bend_axis: Annotated[str, Field(description=_A_BEND_AXIS,
                                     json_schema_extra=_enum(PIPE.BEND_AXES))] = "x",
    width: Annotated[str, Field(description=_A_WIDTH,
                                 json_schema_extra=_enum(PIPE.WIDTH_MODES))] = "free",
    epsilon0: Annotated[list | None, Field(description=_A_EPSILON0, json_schema_extra=_VEC3)] = None,
    span: Annotated[float | None, Field(description=_A_SPAN_OPT, json_schema_extra=_POSITIVE)] = None,
) -> ENV.Envelope:
    """곡률을 고정한 채 점탄성 층이 이완할 때 필요 모멘트 M(t) 와 ply 응력이 얼마나 떨어지는지 계산한다.

    폴더블을 접어 둔 채 시간이 지나는 상황(크리스 잔류)이다 — solve_prescribed_curvature 의 곡률 지정에 시간 축을 더한다. 준탄성 E(t) = E∞
    + (E0 − E∞)·exp(−t/τ) 이고 ply 에 material.viscoelastic{E0, Einf, tau_s} 가 필요하다. bend_radius(또는
    kappa)로 곡률을 주고 times_s 에 시점을 준다(1 ~ 20 개). span 을 주면 부분합성 이완도 함께 낸다 — 순응층이 낀 폴더블은 이쪽이 지배적이다(CLT
    ABD 로는 전단 결합의 이완이 거의 보이지 않는다).

    응답 data 는 times[](시점별 E · M · N · 최대 ply 응력 · 부분합성)와 relaxation{M_initial, M_final, M_ratio,
    stress_ratio, …, span 을 주면 EI_effective_ratio}를 담는다. 준탄성 근사(유전적분 없음) · 단일 지수 완화라 경향 판단용이다(W130).
    """
    return _guarded(PIPE.run_stress_relaxation, laminate, times_s=times_s, kappa=kappa,
                    bend_radius=bend_radius, bend_axis=bend_axis, width=width,
                    epsilon0=epsilon0, span=span)


@_tool
def get_reference_cases(
    case_id: Annotated[str | None, Field(description=_A_CASE_ID,
                                            json_schema_extra=_enum(sorted(REF.CASES)))] = None,
) -> ReferenceCases:
    """내장 기준 케이스를 돌려준다 — case_id 를 생략하면 목록, 주면 완전한 입력과 폐형해 기대값.

    이 서버를 처음 쓸 때 입력의 실전 예시(few-shot)로 쓴다. input.laminate(케이스에 따라 그 도구의 다른 인자도)를 그대로 해당 도구에 넣으면
    expected 와 맞대어 자가 검증할 수 있다. 입력 칸 전체의 스키마는 get_server_info 의 input_schemas 에 있다.

    목록이면 cases[]{case_id, description} 와 usage 를, 하나면 case_id · description · input · expected ·
    tolerance 를 돌려준다. 없는 id 면 error 에 쓸 수 있는 id 목록을 담는다.
    """
    return REF.get(case_id)



@_tool
def assess_crack_tip_field(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_CT_PLY, json_schema_extra=_PLY_INDEX)],
    crack: Annotated[dict, Field(description=_A_CT_CRACK, json_schema_extra=_keys(PIPE.CRACK_KEYS, _D_CRACK, closed=True, positive=("a", "width", "thickness", "Y")))],
    applied_stress: Annotated[float, Field(description=_A_CT_STRESS)],
    applied_shear: Annotated[float | None, Field(description=_A_CT_SHEAR)] = None,
    evaluate_at: Annotated[dict | None, Field(description=_A_CT_EVAL, json_schema_extra=_keys(("r", "theta_deg"), _D_EVAL, positive=("r",)))] = None,
    fracture: Annotated[dict | None, Field(description=_A_CT_FRACTURE, json_schema_extra=_K_IC)] = None,
    hardening: Annotated[dict | None, Field(description=_A_CT_HARDENING, json_schema_extra=_keys(PIPE.HARDENING_KEYS, _D_HARDENING, positive=PIPE.HARDENING_KEYS))] = None,
) -> ENV.Envelope:
    """등방 ply 의 균열선단 장을 폐형해로 계산한다 — 응력확대계수 K, T-응력, J, 소성역 · CTOD 와 LEFM 적용 가능성.

    "선단 응력이 얼마냐", "소성역이 두께에 비해 큰가", "LEFM 을 써도 되나" 에 답한다. K = Y·σ·√(πa) 에서 Williams 전개(K-장 + T-응력),
    소성역 셋(Irwin · Irwin 보정 · Dugdale — 정의가 달라 함께 낸다), CTOD, J = K²/E′, HRR 반지름 의존, ASTM E399 크기 요건,
    r_p/B 구속을 낸다. 평면응력 · 평면변형을 나란히 낸다 — 전이가 점진적이라 한쪽으로 단정하지 않는다. 소성역 · CTOD 는 그 ply 재료에 sigma_y 가
    있어야 나온다.

    **등방 ply 전용이다** — 직교이방 ply 와 층간 계면은 E100 으로 막으니 assess_interface_crack 을 쓴다. σ 는 손으로 계산하지 말고
    recover_ply_stresses · solve_prescribed_curvature 에서 받는다. 결함 크기 기준의 취성 파괴는
    assess_brittle_fracture, 반복 하중의 균열성장은 assess_crack_growth_rate 를 쓴다.

    응답 data 는 K{K_I, K_II, K_effective, phase_angle_deg, …}, T_stress, J_ssy, ply, crack 을, 주는 것에 따라
    소성역 · 크기 요건(sigma_y), margin(fracture.K_Ic), hrr(hardening)도 담는다.
    """
    return _guarded(PIPE.run_crack_tip, laminate, ply=ply, crack=crack,
                    applied_stress=applied_stress, applied_shear=applied_shear,
                    evaluate_at=evaluate_at, fracture=fracture, hardening=hardening)


@_tool
def assess_brittle_fracture(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_BR_PLY, json_schema_extra=_PLY_INDEX)],
    fracture: Annotated[dict, Field(description=_A_BR_FRACTURE, json_schema_extra=_K_IC)],
    applied_stress: Annotated[float | None, Field(description=_A_BR_STRESS)] = None,
    flaw: Annotated[dict | None, Field(description=_A_BR_FLAW, json_schema_extra=_keys(PIPE.FLAW_KEYS, _D_FLAW, closed=True, positive=("a", "width", "Y")))] = None,
    weibull: Annotated[dict | None, Field(description=_A_BR_WEIBULL, json_schema_extra=_keys(PIPE.WEIBULL_KEYS, _D_WEIBULL, positive=PIPE.WEIBULL_KEYS))] = None,
    slow_crack_growth: Annotated[dict | None, Field(description=_A_BR_SCG, json_schema_extra=_keys(PIPE.SCG_KEYS, _D_SCG, positive=PIPE.SCG_KEYS))] = None,
) -> ENV.Envelope:
    """취성 등방 층(유리 · 세라믹 · 수지)의 파괴를 셋으로 답한다 — 임계 결함크기, Weibull 산포, 느린 균열성장 수명.

    ① 임계 결함크기 a_c = (1/π)(K_Ic/(Yσ))² — 이보다 큰 결함은 그 응력에서 즉시 자란다. flaw 를 주면 거꾸로 임계 응력 σ_c 를 낸다. ②
    weibull 을 주면 P_f = 1 − exp[−(σ/σ₀)^m·(V/V₀)] 로 허용 파괴확률에 대응하는 강도와 체적 효과를 낸다. ③ slow_crack_growth
    를 주면 da/dt = A(K_I/K_Ic)^n 을 적분한 파괴까지 시간과, duration_s 를 버티는 허용응력을 낸다. a_c 는 응력의 제곱에 반비례한다 —
    굽힘반경을 절반으로 줄이면 허용 결함은 1/4 이 된다.

    σ 는 solve_prescribed_curvature 에서 받는다. applied_stress 와 flaw 중 적어도 하나가 있어야 한다. 섬유 복합재 층과 층간은
    assess_interface_crack, 선단 장은 assess_crack_tip_field 를 쓴다.

    응답 data 는 critical_flaw_size(applied_stress) 또는 critical_stress(flaw), flaw_geometry, K_Ic 를, 주는
    것에 따라 weibull · slow_crack_growth 도 담는다.
    """
    return _guarded(PIPE.run_brittle_fracture, laminate, ply=ply, fracture=fracture,
                    applied_stress=applied_stress, flaw=flaw, weibull=weibull,
                    slow_crack_growth=slow_crack_growth)


@_tool
def assess_interface_crack(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    interface: Annotated[int, Field(description=_A_IC_INTERFACE, json_schema_extra=_INTERFACE_INDEX)],
    energy_release: Annotated[dict | None, Field(description=_A_IC_ERR, json_schema_extra=_keys(PIPE.ERR_KEYS, _D_ERR, closed=True, bounds={k: {"minimum": 0} for k in PIPE.ERR_KEYS}))] = None,
    toughness: Annotated[dict | None, Field(description=_A_IC_TOUGH, json_schema_extra=_keys(PIPE.TOUGH_KEYS, _D_TOUGH, positive=PIPE.TOUGH_KEYS))] = None,
    reference_length: Annotated[float | None, Field(description=_A_IC_REFLEN, json_schema_extra=_POSITIVE)] = None,
    r_curve: Annotated[dict | None, Field(description=_A_IC_RCURVE, json_schema_extra=_keys(PIPE.RCURVE_KEYS, _D_RCURVE, positive=("delta_G_bridging", "bridging_length"), bounds={"delta_a": {"minimum": 0}}))] = None,
    power_law: Annotated[dict | None, Field(description=_A_IC_POWERLAW, json_schema_extra=_keys(PIPE.POWER_LAW_KEYS, _D_POWER_LAW, positive=PIPE.POWER_LAW_KEYS))] = None,
) -> ENV.Envelope:
    """복합재 · 이종 계면 균열을 계산한다 — 직교이방 선단의 G, 계면의 진동 특이성, 혼합모드 판정, R-곡선.

    assess_crack_tip_field 가 등방 전용이라 막아 둔 자리다. ① 직교이방 선단(Sih–Paris–Irwin): 같은 K 에서 G 가 등방과 얼마나 다른지
    ratio_to_isotropic 으로 준다 — 1 에서 멀면 등방 K 식을 쓰면 안 된다. ② 진동 특이성: Dundurs β ≠ 0 이면 모드비가 재료 상수가 아니라
    기준길이에 따라 바뀐다. ③ 혼합모드 판정: energy_release{G_I, G_II} 와 toughness 를 주면 멱법칙과 Benzeggagh–Kenane 을 함께
    내고 두 기준이 다른 답을 주면 경고한다. ④ R-곡선(섬유 브리징): 두 극한은 정확하지만 중간은 시험 피팅이라 confidence 로 갈라 낸다. 자유단 박리에서 이어
    오면 interface 는 그 계면의 plies[0] 이고, G 는 거울상 계면(순수 Mode I)일 때만 {G_I: G, G_II: 0} 으로 넘긴다.

    응답 data 는 interface{index, between, plies}, orthotropic_tip{lower, upper}(ply 별 G_over_K2 ·
    ratio_to_isotropic), dundurs{alpha, beta, oscillation_index, …} 를, 주는 것에 따라 mixed_mode(G_I ·
    G_II · 위상각 · criterion)와 r_curve 도 담는다.
    """
    return _guarded(PIPE.run_interface_crack, laminate, interface=interface,
                    energy_release=energy_release, toughness=toughness,
                    reference_length=reference_length, r_curve=r_curve,
                    power_law=power_law)


@_tool
def assess_crack_growth_rate(
    laminate: Annotated[dict, Field(description=_A_LAMINATE, json_schema_extra=_laminate_schema)],
    ply: Annotated[int, Field(description=_A_CG_PLY, json_schema_extra=_PLY_INDEX)],
    delta_stress: Annotated[float, Field(description=_A_CG_DSTRESS, json_schema_extra=_POSITIVE)],
    growth: Annotated[dict | None, Field(description=_A_CG_GROWTH, json_schema_extra=_keys(PIPE.GROWTH_KEYS, _D_GROWTH, positive=("C", "m"), bounds={"delta_K_th": {"minimum": 0}, "gamma": {"minimum": 0, "maximum": 1}}))] = None,
    cycle: Annotated[dict | None, Field(description=_A_CG_CYCLE, json_schema_extra=_keys(PIPE.CYCLE_KEYS, _D_CYCLE, closed=True, positive=("a_initial", "a_final", "width", "Y")))] = None,
    stress_ratio: Annotated[float, Field(description=_A_CG_R, json_schema_extra=_range(exclusive_minimum=-1, exclusive_maximum=1))] = 0.0,
    fracture: Annotated[dict | None, Field(description=_A_CG_FRACTURE, json_schema_extra=_K_IC)] = None,
    roughness: Annotated[dict | None, Field(description=_A_CG_ROUGH, json_schema_extra=_keys(PIPE.ROUGHNESS_KEYS, _D_ROUGHNESS, positive=("sigma_0", "length_ratio"), bounds={"hurst": {"exclusiveMinimum": 0, "maximum": 1}}))] = None,
) -> ENV.Envelope:
    """초기 결함에서 반복 하중으로 자라는 균열의 성장 속도와 반복수를 Paris 식 da/dN = C(ΔK)^m 으로 계산한다 — 결과는 전부 시험 피팅 상수에 종속이다.

    손상허용(초기 결함 가정) 질문에 쓴다. 응력-수명(estimate_fatigue_life · estimate_spectrum_life — Goodman + S-N ·
    Miner)과는 다른 질문이라 같은 부품에서 두 답이 자릿수로 갈릴 수 있고, 그때는 짧은 쪽이 지배한다. 식의 모양은 확립돼 있지만 값이 C · m · ΔK_th · γ
    에 달려 있어 모든 블록에 confidence: requires_fitted_constants 를 단다. 등방 ply 전용이다.

    ΔK, da/dN(문턱 아래면 0), 문턱 결함크기 a_th, Walker 응력비 보정, a_initial → a_final 반복수를 내고, fracture.K_Ic 를
    주면 임계 결함크기를 내고 a_final 이 그것을 넘으면 경고한다. roughness 는 예측식이 아니라 측정한 Hurst 지수를 되읽는 지표다.

    응답 data 는 delta_K, paris{C, m, threshold, rate, cycles, confidence}, loading, confidence 를, 주는
    것에 따라 critical_flaw_size · roughness 도 담는다.
    """
    return _guarded(PIPE.run_crack_growth, laminate, ply=ply, delta_stress=delta_stress,
                    growth=growth, cycle=cycle, stress_ratio=stress_ratio,
                    fracture=fracture, roughness=roughness)


@_tool
def build_laminate_from_geometry(
    stackup: Annotated[dict, Field(description=_A_GI_STACKUP)],
    materials: Annotated[dict | None, Field(description=_A_GI_MATERIALS, json_schema_extra=_MATERIAL_MAP)] = None,
    angles: Annotated[list | None, Field(description=_A_GI_ANGLES, json_schema_extra=_ANGLES)] = None,
    panel: Annotated[dict | None, Field(description=_A_GI_PANEL, json_schema_extra=_keys(("Lx", "Ly", "L1", "L2"), _D_GI_PANEL, positive=("Lx", "Ly", "L1", "L2")))] = None,
    bend: Annotated[dict | None, Field(description=_A_GI_BEND)] = None,
    load_axis: Annotated[str | None, Field(description=_A_GI_LOADAXIS,
                                              json_schema_extra=_enum(("L1", "L2")))] = None,
) -> ENV.Envelope:
    """StepForge 형상 응답(stackup_profile)을 이 서버의 laminate 입력과 panel 로 옮긴다 — 형상이 아는 것(층 순서 · 두께 · 외곽)과
    모르는 것(물성 · 적층각)을 가른다.

    StepForge 형상에서 좌굴 · 굽힘 · 순응층 판단으로 이어 갈 때 첫 단계로 쓴다. 물성은 materials(재질 이름 → 물성, 예: MaterialTwin 앱에서
    받은 값)로, 적층각은 angles 로 받거나 거절한다 — 지어내지 않고 반쯤 채운 laminate 를 내지 않는다. 이 서버는 다른 MCP 를 대신 부르지 않는다.
    bend_profile 응답을 bend 로 주면 solve_prescribed_curvature 로 잇는 길을 안내한다.

    응답 data 는 ready, laminate(ready 일 때만), panel{Lx, Ly}, panel_resolution, missing[](무엇을 어디서 받아 올지
    — where), geometry_notes, thickness_check, usage 를 담는다. ready: true 는 입력 검증까지 지난 것이라 laminate 와
    panel 을 다른 도구에 그대로 넣는다. 외곽 치수가 {"L1": √면적} 뿐이면 종횡비를 잃고 오차 방향이 도구마다 반대가 된다(좌굴은 보수적, 순응층 판정은 비보수)
    — 실제 치수를 알면 panel 로 준다.
    """
    return _guarded(PIPE.run_geometry_intake, stackup, materials=materials,
                    angles=angles, panel=panel, bend=bend, load_axis=load_axis)

@_tool
def get_server_info() -> ServerInfo:
    """서버 · 엔진 버전, 단위계, 한계값, 규약, 오류 코드 목록, laminate 입력의 전체 스키마를 돌려준다.

    처음 연결할 때나 입력 칸(열 · 흡습 · 강도 · 피로 · 점탄성 등 선택 칸)의 정확한 꼴이 필요할 때 부른다 — 도구 인자 스키마는 laminate 를 얕게만 싣고 칸
    전체는 여기 input_schemas.laminate 에 있다. 입력 예시는 get_reference_cases 가 준다.

    응답은 server · server_version · engine_version, unit_systems, limits{max_plies, max_payload_bytes,
    max_batch}, conventions(적층 순서 · 각도 · 하중 규약), error_codes{코드: 이름}, input_schemas{laminate},
    determinism(같은 빌드 안에서 같은 입력이면 바이트 동일한 응답)을 담는다.
    """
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

적층 복합재의 강성 · 중립면 · 강도 · 좌굴 · 열변형 · 파괴를 결정론적으로 계산한다. LLM은 계산하지 않고
이 서버를 호출한다.

## 규약 (동결)
- laminae[0] = 최하단(bottom) ply, z축은 두께 방향 위쪽.
- 적층각 deg: 적층판 +x축 → 섬유 1축, +z 기준 반시계(CCW) 양수. (-360,360) 입력은 자동 정규화.
- unit_system 필수: "SI"(Pa·m·kg/m³) 또는 "SI_mm"(MPa·mm·t/mm³). 생략하면 E101.
- A[N/m|N/mm], B[N], D[N·m|N·mm]. 정규화 Â=A/h, B̂=√12B/h², D̂=12D/h³ (Pa|MPa).

## 처음 부를 때
get_reference_cases() 로 입력 예시를 보고 그대로 analyze_laminate 에 넣는다. 입력 칸 전체(열 · 흡습 · 강도 ·
피로 · 점탄성 등 선택 칸)는 get_server_info 의 input_schemas.laminate 에 있다.

## 대표 업무 다섯
업무마다 목적 · 입구 도구 · 차례다. 확인할 쓰기는 없다 — 모든 도구가 읽기 전용이다.

1) 적층안 평가 — 강성 · 커플링 · 중립면 · 설계 관례를 본다.
   입구 analyze_laminate. 차례: analyze_laminate → check_design_rules → evaluate_laminate(criteria)
   → generate_design_report. 후보가 여럿이면 batch_evaluate_laminates 로 거른 뒤 상위만 analyze_laminate,
   제조 공차 강건성은 run_sensitivity_analysis.
2) 하중 아래 강도 · 파손 — 어느 ply 가 언제 깨지나.
   입구 recover_ply_stresses(압축 하중이면 panel 을 함께 — 좌굴이 먼저 올 수 있다). 차례:
   recover_ply_stresses → compute_failure_envelope(방향별 최약) → run_progressive_failure(한계하중)
   → assess_free_edge_delamination(각도 차가 큰 계면) → 반복 하중이면 estimate_fatigue_life ·
   estimate_spectrum_life.
3) 판 좌굴 · 진동 — 패널이 안정한가.
   입구 compute_buckling(panel 필수). 차례: compute_buckling(전단 · 조합하중이나 고정단의 정확한 값은
   loads 로) → 여유가 모자라면 solve_required_thickness_scale → N > N_cr 이면 compute_postbuckling.
   진동은 compute_natural_frequencies(rho 필요). R_s > 0.02 경고가 뜨면 assess_sandwich_local_failure.
4) 열 · 흡습 휨 — PCB · 경화 냉각 · 리플로우.
   입구 compute_thermal_response. 차례: 혼합층은 homogenize_layer(방향이 있으면
   homogenize_patterned_layer) → compute_thermal_response(delta_T, panel) → w/h > 0.3 이거나 비대칭이면
   compute_bistable_shapes · compute_large_deflection. 흡습 시간은 compute_moisture_uptake 의
   delta_C_for_thermal_tool 을 compute_thermal_response 의 delta_C 로 넘긴다.
5) 폴더블 · 형상 연계 — StepForge 형상에서 굽힘 · 깨짐 · 이완까지.
   입구 build_laminate_from_geometry(StepForge stackup_profile 응답 + 물성 + 적층각). 차례:
   build_laminate_from_geometry → assess_partial_composite_bending(span) → solve_prescribed_curvature
   (bend_radius) → equivalent_loads 를 recover_ply_stresses 에, surface_strain 을 assess_crack_shielding
   에 → 취성층은 assess_brittle_fracture → 접어 둔 시간은 solve_stress_relaxation.

## 그 밖의 도구 — 이런 것을 물을 때
- 단계별: validate_laminate_input · compute_abd_matrix · compute_neutral_axis · solve_load_response
  (ε⁰ · κ · 유효 공학 상수).
- 물성이 없을 때: derive_lamina_from_constituents(섬유 + 수지 → lamina).
- 재료 전단 비선형([±45] 계열): solve_nonlinear_shear_response.
- 층간 전단(횡전단력이 있을 때): compute_interlaminar_stresses.
- 이음 · 구멍: assess_bonded_lap_joint · assess_notched_strength.
- 균열: assess_crack_tip_field(등방 선단) · assess_interface_crack(복합재 · 계면) ·
  assess_crack_growth_rate(반복 하중의 균열성장).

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
