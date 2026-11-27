# 포털 MCP 공통 계약(HWAXPortal docs/mcp-modernize/contract.md)을 도구 목록 스키마에서 재는 시험
"""게이트웨이에는 도구가 2,000개 가까이 모인다 — 모델은 이름 · 설명 · 인자 스키마만 보고 고른다.

여기 시험은 그 셋을 **우리가 내보내는 스키마 그대로**(`tools/list` 와 같은 `Tool.parameters`) 잰다.
스키마는 알리기만 하고 검증은 서버가 한다는 원칙(context-notes 결정 11)도 함께 지킨다 — 알린 값
밖의 입력이 SDK 에서 막히지 않고 우리 E 코드 envelope 로 돌아와야 한다.
"""
from __future__ import annotations

import json

import anyio
import pytest

import app.mcp_server as srv
from app.services import pipeline as PIPE
from app.services import reference_cases as REF

TOOLS = {t.name: t for t in srv.mcp._tool_manager.list_tools()}


def _args():
    for name, tool in TOOLS.items():
        for arg, schema in (tool.parameters.get("properties") or {}).items():
            yield name, arg, schema


def _branches(schema):
    return schema.get("anyOf", [schema])


def _call(name, arguments):
    """MCP 경로로 부른다 — SDK 의 인자 검증을 지난 뒤의 결과를 본다."""
    result = anyio.run(srv.mcp.call_tool, name, arguments)
    content = result[0] if isinstance(result, tuple) else result
    return json.loads(content[0].text)


# ── C3 닫힌 어휘는 enum ─────────────────────────────────────────────────────
def test_every_string_argument_advertises_its_closed_vocabulary():
    missing = [f"{n}.{a}" for n, a, s in _args()
               if any(b.get("type") == "string" or (b.get("items") or {}).get("type") == "string"
                      for b in _branches(s))
               and not any(b.get("enum") or (b.get("items") or {}).get("enum")
                           for b in _branches(s))]
    assert missing == []


def test_enums_come_from_the_code_constants():
    def enum(tool, arg):
        s = TOOLS[tool].parameters["properties"][arg]
        for b in _branches(s):
            if b.get("enum") or (b.get("items") or {}).get("enum"):
                return b.get("enum") or b["items"]["enum"]
    assert enum("compute_buckling", "boundary")[:2] == ["simply_supported", "clamped"]
    assert len(enum("compute_buckling", "boundary")) == 18          # 이름 둘 + S·C 네 글자 16
    assert enum("recover_ply_stresses", "detail") == list(PIPE.DETAIL_MODES)
    assert enum("analyze_laminate", "include") == list(PIPE.VALID_INCLUDE)
    assert enum("get_reference_cases", "case_id") == sorted(REF.CASES)


def test_values_outside_the_enum_still_reach_the_server_and_its_error_envelope():
    """자유변 'F' 는 enum 밖이지만 SDK 가 막지 않는다 — 서버가 까닭과 함께 E100 을 낸다."""
    case = srv.get_reference_cases("isotropic_square_buckling")["input"]
    env = _call("compute_buckling", {"laminate": case["laminate"], "panel": case["panel"],
                                     "boundary": "FSSS"})
    assert env["status"] == "error" and env["errors"][0]["code"] == "E100"
    assert "S·C" in env["errors"][0]["message"]


# ── C9 이름 ─────────────────────────────────────────────────────────────────
def test_descriptions_do_not_embed_gateway_prefixed_names():
    """`mcp__서버__도구` 는 한 클라이언트의 이름 짓기다 — 게이트웨이 · 다른 클라이언트에서는 틀린 이름이다."""
    assert [n for n, t in TOOLS.items() if "mcp__" in (t.description or "")] == []
    assert [f"{n}.{a}" for n, a, s in _args() if "mcp__" in (s.get("description") or "")] == []


def test_tool_names_are_verb_object_without_an_app_prefix():
    assert all(name.count("_") >= 1 and name == name.lower() for name in TOOLS)
    assert not [n for n in TOOLS if n.startswith(("laminate_", "lam_"))]


# ── C4 숫자 경계 ────────────────────────────────────────────────────────────
# 경계가 없는 것은 부호 있는 물리량과 부호 있는 비뿐이다 — 서버가 유한하기만 하면 받는다
_SIGNED = {"delta_T", "delta_C", "pressure", "applied_stress", "applied_shear", "load_ratio"}
_BOUND_KEYS = {"minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum"}


def _numeric(schema):
    return [b for b in _branches(schema) if b.get("type") in ("number", "integer")]


def test_numeric_arguments_advertise_bounds_except_signed_quantities():
    unbounded = sorted({a for n, a, s in _args()
                        if _numeric(s) and not any(_BOUND_KEYS & set(b) for b in _numeric(s))})
    assert set(unbounded) == _SIGNED


@pytest.mark.parametrize("tool,arg,inside,outside", [
    ("run_progressive_failure", "discount", PIPE.DISCOUNT_MAX, 0.6),
    ("compute_natural_frequencies", "n_modes", PIPE.MAX_FREQ_MODES, PIPE.MAX_FREQ_MODES + 1),
])
def test_advertised_bounds_are_the_servers_bounds(tool, arg, inside, outside):
    """알린 경계 안의 끝값은 받고 바로 밖은 서버가 E100 으로 거른다 — 스키마와 서버가 같은 말을 한다."""
    spec = TOOLS[tool].parameters["properties"][arg]
    hi = _numeric(spec)[0].get("maximum")
    assert hi == inside
    case = srv.get_reference_cases("cross_ply_symmetric")["input"]
    lam = case["laminate"]
    if tool == "compute_natural_frequencies":
        lam = {**lam, "laminae": [{**p, "material": {**p["material"], "rho": 1.6e-9}}
                                  for p in lam["laminae"]]}
        base = {"laminate": lam, "panel": {"Lx": 200.0, "Ly": 150.0}}
    else:
        base = {"laminate": srv.get_reference_cases("cross_ply_fpf")["input"]["laminate"],
                "loads": {"N": [100.0, 0.0, 0.0]}}
    ok = _call(tool, {**base, arg: inside})
    bad = _call(tool, {**base, arg: outside})
    assert ok["data"] is not None, ok["errors"]
    assert bad["data"] is None and bad["errors"][0]["code"] == "E100"


def test_corrected_descriptions_state_the_servers_range():
    """설명이 서버와 달랐다 — discount '0~1'(서버 0 < η ≤ 0.5), 섬유 체적분율 '1 미만'(서버 1 이하)."""
    props = TOOLS["run_progressive_failure"].parameters["properties"]
    assert f"{PIPE.DISCOUNT_MAX:g} 이하" in props["discount"]["description"]
    vf = TOOLS["derive_lamina_from_constituents"].parameters["properties"]["fiber_volume_fraction"]
    assert "1 이하" in vf["description"]
    n_modes = TOOLS["compute_natural_frequencies"].parameters["properties"]["n_modes"]
    assert str(PIPE.MAX_FREQ_MODES) in n_modes["description"]
