# MCP inputSchema 인자 설명 계약 — 앱 전체 (도구 38 · 인자 136)
"""게이트웨이 점수판(`/tools-map` 의 `arg_scores`)은 `inputSchema.properties` 의 **맨 위 키**만
세고, 그 키의 `description` 이 공백 아닌 글일 때만 '설명 있음'으로 센다(`title` 은 세지 않는다).

이 시험이 지키는 것 셋.
1. **모든** 도구의 최상위 인자에 공백 아닌 `description` 이 있다(포털 B37 §4-1 은 넷만
   청했고, 그 뒤 앱 전체 136 인자로 넓혔다).
2. **인자 계약이 그대로다** — 형 · 기본값 · 필수 · 순서를 `fixtures/mcp_arg_contract.json`
   (`_meta.captured_from` 판에서 뜬 것)과 맞춘다. 설명만 달고 서명은 건드리지 않는다는
   요청 §5 의 금지를 이 고정본이 지킨다. 고정본에는 `description` 을 담지 않는다 —
   설명은 늘어나도 계약은 그대로여야 하므로.
3. **허용값을 손으로 적지 않았다** — 설명에 실린 허용값이 코드 상수와 글자까지 같다.
   `detail` 은 도구마다 다르다(응력 복원은 summary 를 받고 피로는 받지 않는다) — 한 상수를
   둘에 쓰면 피로 쪽 설명이 거짓이 되므로 따로 맞춘다.
"""
from __future__ import annotations

import json
import pathlib

import anyio
import pytest

from app import config, units
from app.mcp_server import _alts, mcp
from app.services import evaluation as EVAL
from app.services import pipeline as PIPE
from app.solver import plate_navier as NAV

# 포털 B37 이 청한 넷 — 이 넷은 게이트웨이 worst 에 들면 안 된다는 별도 받아들임이 있었다
REQUESTED = ("analyze_laminate", "recover_ply_stresses",
             "estimate_fatigue_life", "solve_prescribed_curvature")

_FIXTURE = json.loads(
    (pathlib.Path(__file__).parent / "fixtures" / "mcp_arg_contract.json").read_text())
CONTRACT = _FIXTURE["tools"]
META = _FIXTURE["_meta"]
ALL_TOOLS = tuple(sorted(CONTRACT))


def _schemas() -> dict[str, dict]:
    """FastMCP 목록에서 본 inputSchema — 등록 경로를 그대로 지난 것이라야 의미가 있다."""
    async def main():
        return {t.name: t.input_schema for t in await mcp.list_tools()}
    return anyio.run(main)


@pytest.fixture(scope="module")
def schemas() -> dict[str, dict]:
    return _schemas()


# ── 1. 설명이 빠진 인자가 없다 ───────────────────────────────────────────────

def test_requested_tools_are_registered(schemas):
    missing = [n for n in REQUESTED if n not in schemas]
    assert missing == []


@pytest.mark.parametrize("tool", ALL_TOOLS)
def test_every_top_level_arg_has_a_description(schemas, tool):
    props = schemas[tool].get("properties", {})
    if not props:
        pytest.skip(f"{tool} 은 인자가 없다")
    blank = [k for k, v in props.items() if not (v.get("description") or "").strip()]
    assert blank == [], f"{tool} 의 설명 빠진 인자: {blank}"


def test_requested_arg_count_is_twenty_two(schemas):
    """포털이 센 22개와 같아야 한다 — B37 받아들임의 기준값이다."""
    total = sum(len(schemas[t].get("properties", {})) for t in REQUESTED)
    assert total == 22


def test_app_wide_arg_count_matches_contract(schemas):
    """살아 있는 스키마의 도구·인자 수가 고정본과 같아야 한다.

    수를 리터럴로 박지 않는다 — 도구를 더할 때 두 곳을 고치게 되고 한쪽이 낡는다.
    고정본이 유일한 기준이고, 고정본은 일부러 다시 뜰 때만 바뀐다.
    """
    total = sum(len(schemas[t].get("properties", {})) for t in ALL_TOOLS)
    assert total == META["arg_count"]
    assert len(ALL_TOOLS) == META["tool_count"]


def test_no_tool_is_missing_from_the_contract(schemas):
    """도구를 새로 만들면 고정본에도 올려야 한다 — 설명 없이 빠져나가는 길을 막는다."""
    assert sorted(schemas) == list(ALL_TOOLS)


def test_app_wide_described_count_is_complete(schemas):
    """게이트웨이 셈으로 described == args 다 — 설명 없는 인자가 하나도 없다."""
    described = sum(1 for t in ALL_TOOLS
                    for v in schemas[t].get("properties", {}).values()
                    if (v.get("description") or "").strip())
    assert described == META["arg_count"]


def test_description_not_hidden_in_title(schemas):
    """게이트웨이는 title 을 세지 않는다 — pydantic 이 이름으로 만든 title 에 설명을 넣으면 안 된다."""
    for tool in ALL_TOOLS:
        for name, spec in schemas[tool].get("properties", {}).items():
            title = spec.get("title") or ""
            assert len(title) < 40, f"{tool}.{name} 의 title 이 설명처럼 길다"


# ── 2. 인자 계약(형 · 기본값 · 필수 · 순서)이 그대로다 ──────────────────────

@pytest.mark.parametrize("tool", ALL_TOOLS)
def test_arg_order_unchanged(schemas, tool):
    assert list(schemas[tool].get("properties", {})) == CONTRACT[tool]["order"]


@pytest.mark.parametrize("tool", ALL_TOOLS)
def test_required_set_unchanged(schemas, tool):
    assert sorted(schemas[tool].get("required", [])) == CONTRACT[tool]["required"]


# 스키마로 **알리기만** 하는 제약(포털 계약 C3 enum · C4 경계 · C5 객체의 칸) — 받는 형은 그대로라
# 검증은 서버가 한다(context-notes 결정 11). 형이 바뀌었는지를 볼 때는 이 열쇠들을 **양쪽에서**
# 걷어 내고 견준다(pydantic 의 dict 가지도 additionalProperties 를 싣고 있었다).
_ADVERTISED = {"enum", "minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum",
               "properties", "required", "additionalProperties", "minItems", "maxItems"}


def _types_only(x):
    if isinstance(x, dict):
        return {k: _types_only(v) for k, v in x.items() if k not in _ADVERTISED}
    if isinstance(x, list):
        return [_types_only(v) for v in x]
    return x


def _untyped_items_dropped(x, ref):
    """고정본이 원소 꼴을 몰랐던(`items: {}`, 파이썬 `list`) 목록이면 원소 꼴도 알리기만 한 것이다.

    그 자리의 `items` 만 걷는다 — `list[str]` 처럼 형에서 온 원소 꼴은 그대로 견준다.
    """
    if isinstance(x, dict) and isinstance(ref, dict):
        out = {k: _untyped_items_dropped(v, ref.get(k)) for k, v in x.items()}
        if ref.get("items") == {}:
            out.pop("items", None)
        return out
    if isinstance(x, list) and isinstance(ref, list):
        return [_untyped_items_dropped(v, r) for v, r in zip(x, ref)] + x[len(ref):]
    return x


@pytest.mark.parametrize("tool", ALL_TOOLS)
def test_type_and_default_unchanged(schemas, tool):
    props = schemas[tool]["properties"]
    for name, ref in CONTRACT[tool]["args"].items():
        spec = props[name]
        assert spec.get("type") == ref["type"], f"{tool}.{name} 형(type) 변경"
        assert _types_only(_untyped_items_dropped(spec.get("anyOf"), ref["anyOf"])) == \
            _types_only(_untyped_items_dropped(ref["anyOf"], ref["anyOf"])), f"{tool}.{name} 형(anyOf) 변경"
        assert spec.get("default", "<<none>>") == ref["default"], f"{tool}.{name} 기본값 변경"


def test_contract_fixture_holds_no_descriptions():
    """고정본은 계약만 담는다 — description 을 담으면 '설명이 늘었다' 와 '계약이 바뀌었다' 가 섞인다."""
    for tool in CONTRACT.values():
        for arg in tool["args"].values():
            assert set(arg) == {"type", "anyOf", "default"}
    assert META["captured_from"]


# ── 3. 허용값 · 상한을 코드에서 읽었다 ──────────────────────────────────────

ALLOWED = [
    ("analyze_laminate", "laminate", units.SUPPORTED_UNIT_SYSTEMS),
    ("analyze_laminate", "include", PIPE.VALID_INCLUDE),
    ("analyze_laminate", "neutral_axis_mode", PIPE.NA_MODES),
    ("compute_neutral_axis", "mode", PIPE.NA_MODES),
    ("recover_ply_stresses", "detail", PIPE.DETAIL_MODES),
    ("estimate_fatigue_life", "detail", PIPE.DETAIL_MODES_AUTO_FULL),
    ("compute_interlaminar_stresses", "detail", PIPE.DETAIL_MODES_AUTO_FULL),
    ("solve_prescribed_curvature", "bend_axis", PIPE.BEND_AXES),
    ("solve_prescribed_curvature", "width", PIPE.WIDTH_MODES),
    ("solve_stress_relaxation", "bend_axis", PIPE.BEND_AXES),
    ("solve_stress_relaxation", "width", PIPE.WIDTH_MODES),
    ("generate_design_report", "language", PIPE.REPORT_LANGUAGES),
    ("compute_large_deflection", "edge_condition", PIPE.EDGE_CONDITIONS),
    ("derive_lamina_from_constituents", "model", PIPE.MICRO_MODELS),
    ("compute_moisture_uptake", "mode", PIPE.MOISTURE_MODES),
    ("assess_bonded_lap_joint", "joint_type", PIPE.JOINT_TYPES),
    ("compute_failure_envelope", "plane", tuple(PIPE.ENVELOPE_PLANES)),
    ("compute_buckling", "boundary", NAV.BOUNDARIES),
    ("compute_natural_frequencies", "boundary", NAV.BOUNDARIES),
    ("solve_required_thickness_scale", "boundary", NAV.BOUNDARIES),
]


@pytest.mark.parametrize("tool,arg,values", ALLOWED)
def test_allowed_values_match_code_constants(schemas, tool, arg, values):
    desc = schemas[tool]["properties"][arg]["description"]
    assert _alts(values) in desc, f"{tool}.{arg} 의 허용값이 상수와 다르다"


def test_fatigue_detail_does_not_claim_summary(schemas):
    """피로는 summary 를 받지 않는다 — 한 상수를 둘에 쓰면 이 설명이 거짓이 된다."""
    desc = schemas["estimate_fatigue_life"]["properties"]["detail"]["description"]
    assert _alts(PIPE.DETAIL_MODES) not in desc
    assert "summary" not in desc.split("—")[1].split(".")[0]


def test_detail_thresholds_come_from_config(schemas):
    desc = schemas["recover_ply_stresses"]["properties"]["detail"]["description"]
    assert str(config.SUMMARY_PLY_LIMIT) in desc
    assert str(config.SUMMARY_TOP_N) in desc


def test_panel_keys_come_from_code(schemas):
    desc = schemas["recover_ply_stresses"]["properties"]["panel"]["description"]
    for key in PIPE.PANEL_KEYS:
        assert _alts([key]) in desc


# ── 허용값 상수가 실제 검증부와 같은 값을 쓴다(상수화가 동작을 바꾸지 않았다) ──

@pytest.mark.parametrize("value", PIPE.DETAIL_MODES)
def test_ply_stress_detail_values_are_accepted(value):
    import app.mcp_server as srv
    lam = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 70000.0, "nu": 0.3},
         "angle_deg": 0.0, "thickness": 1.0}]}
    assert srv.recover_ply_stresses(lam, loads={"N": [10.0, 0.0, 0.0]},
                                    detail=value)["errors"] == []


def test_fatigue_rejects_summary():
    """상수를 나눈 근거 — 피로에 summary 를 주면 E100 이다."""
    import app.mcp_server as srv
    lam = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 70000.0, "nu": 0.3},
         "angle_deg": 0.0, "thickness": 1.0}]}
    env = srv.estimate_fatigue_life(lam, loads_max={"N": [10.0, 0.0, 0.0]}, detail="summary")
    assert env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == "detail"


# ── 앱 전체로 넓히며 더한 것 ────────────────────────────────────────────────

def test_criteria_keys_come_from_code(schemas):
    """criteria 가 받는 키를 손으로 적지 않았다 — evaluation 의 정의에서 읽는다."""
    for tool in ("evaluate_laminate", "batch_evaluate_laminates", "generate_design_report"):
        desc = schemas[tool]["properties"]["criteria"]["description"]
        for key in EVAL.CRITERIA_KEYS:
            assert _alts([key]) in desc, f"{tool}.criteria 에 {key} 가 없다"


def test_boundary_description_carries_the_free_edge_note(schemas):
    """자유변 미지원은 6.4배 비보수의 근거가 있는 금지다 — 설명이 그 주의를 실어야 한다."""
    for tool in ("compute_buckling", "compute_natural_frequencies",
                 "solve_required_thickness_scale"):
        desc = schemas[tool]["properties"]["boundary"]["description"]
        assert NAV.FREE_EDGE_NOTE in desc


def test_batch_limit_comes_from_config(schemas):
    desc = schemas["batch_evaluate_laminates"]["properties"]["laminates"]["description"]
    assert str(config.MAX_BATCH) in desc


def test_shared_descriptions_are_reused_not_retyped(schemas):
    """같은 뜻의 인자는 같은 글이어야 한다 — 따로 적으면 한쪽만 낡는다."""
    def d(tool, arg):
        return schemas[tool]["properties"][arg]["description"]
    lam = d("analyze_laminate", "laminate")
    for tool in ALL_TOOLS:
        if "laminate" in schemas[tool].get("properties", {}):
            assert d(tool, "laminate") == lam, f"{tool}.laminate 가 다른 글이다"
    assert d("compute_thermal_response", "delta_T") == d("recover_ply_stresses", "delta_T")
    assert d("compute_buckling", "load_ratio") == d("compute_postbuckling", "load_ratio")
