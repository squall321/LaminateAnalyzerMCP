# MCP inputSchema 인자 설명 계약 — 포털 B37 요청(절차 씨앗이 쓰는 도구 넷 · 인자 22개)
"""게이트웨이 점수판(`/tools-map` 의 `arg_scores`)은 `inputSchema.properties` 의 **맨 위 키**만
세고, 그 키의 `description` 이 공백 아닌 글일 때만 '설명 있음'으로 센다(`title` 은 세지 않는다).

이 시험이 지키는 것 셋.
1. 넷 도구의 최상위 인자 전부에 공백 아닌 `description` 이 있다(받아들임 §4-1).
2. **인자 계약이 그대로다** — 형 · 기본값 · 필수 · 순서를 `fixtures/mcp_arg_contract.json`
   (설명을 달기 전 main 2d35565 에서 뜬 것)과 맞춘다. 설명만 달고 서명은 건드리지 않는다는
   요청 §5 의 금지를 이 고정본이 지킨다.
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
from app.services import pipeline as PIPE

REQUESTED = ("analyze_laminate", "recover_ply_stresses",
             "estimate_fatigue_life", "solve_prescribed_curvature")

CONTRACT = json.loads(
    (pathlib.Path(__file__).parent / "fixtures" / "mcp_arg_contract.json").read_text())


def _schemas() -> dict[str, dict]:
    """FastMCP 목록에서 본 inputSchema — 등록 경로를 그대로 지난 것이라야 의미가 있다."""
    async def main():
        return {t.name: t.inputSchema for t in await mcp.list_tools()}
    return anyio.run(main)


@pytest.fixture(scope="module")
def schemas() -> dict[str, dict]:
    return _schemas()


# ── 1. 설명이 빠진 인자가 없다 ───────────────────────────────────────────────

def test_requested_tools_are_registered(schemas):
    missing = [n for n in REQUESTED if n not in schemas]
    assert missing == []


@pytest.mark.parametrize("tool", REQUESTED)
def test_every_top_level_arg_has_a_description(schemas, tool):
    props = schemas[tool].get("properties", {})
    assert props, f"{tool} 에 최상위 인자가 없다"
    blank = [k for k, v in props.items() if not (v.get("description") or "").strip()]
    assert blank == [], f"{tool} 의 설명 빠진 인자: {blank}"


def test_requested_arg_count_is_twenty_two(schemas):
    """요청이 센 22개와 같아야 한다 — 인자가 늘면 설명도 함께 늘려야 하므로 수를 못 박는다."""
    total = sum(len(schemas[t].get("properties", {})) for t in REQUESTED)
    assert total == 22


def test_description_not_hidden_in_title(schemas):
    """게이트웨이는 title 을 세지 않는다 — pydantic 이 이름으로 만든 title 에 설명을 넣으면 안 된다."""
    for tool in REQUESTED:
        for name, spec in schemas[tool].get("properties", {}).items():
            title = spec.get("title") or ""
            assert len(title) < 40, f"{tool}.{name} 의 title 이 설명처럼 길다"


# ── 2. 인자 계약(형 · 기본값 · 필수 · 순서)이 그대로다 ──────────────────────

@pytest.mark.parametrize("tool", REQUESTED)
def test_arg_order_unchanged(schemas, tool):
    assert list(schemas[tool].get("properties", {})) == CONTRACT[tool]["order"]


@pytest.mark.parametrize("tool", REQUESTED)
def test_required_set_unchanged(schemas, tool):
    assert sorted(schemas[tool].get("required", [])) == CONTRACT[tool]["required"]


@pytest.mark.parametrize("tool", REQUESTED)
def test_type_and_default_unchanged(schemas, tool):
    props = schemas[tool]["properties"]
    for name, ref in CONTRACT[tool]["args"].items():
        spec = props[name]
        assert spec.get("type") == ref["type"], f"{tool}.{name} 형(type) 변경"
        assert spec.get("anyOf") == ref["anyOf"], f"{tool}.{name} 형(anyOf) 변경"
        assert spec.get("default", "<<none>>") == ref["default"], f"{tool}.{name} 기본값 변경"


def test_contract_fixture_was_captured_before_descriptions():
    """고정본은 설명을 달기 전 판에서 떠야 한다 — 그래야 '그대로인지' 를 물을 수 있다."""
    assert all(not a["has_description"]
               for tool in CONTRACT.values() for a in tool["args"].values())


# ── 3. 허용값 · 상한을 코드에서 읽었다 ──────────────────────────────────────

ALLOWED = [
    ("analyze_laminate", "laminate", units.SUPPORTED_UNIT_SYSTEMS),
    ("analyze_laminate", "include", PIPE.VALID_INCLUDE),
    ("analyze_laminate", "neutral_axis_mode", PIPE.NA_MODES),
    ("recover_ply_stresses", "detail", PIPE.DETAIL_MODES),
    ("estimate_fatigue_life", "detail", PIPE.FATIGUE_DETAIL_MODES),
    ("solve_prescribed_curvature", "bend_axis", PIPE.BEND_AXES),
    ("solve_prescribed_curvature", "width", PIPE.WIDTH_MODES),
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
