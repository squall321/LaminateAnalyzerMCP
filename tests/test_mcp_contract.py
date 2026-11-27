# 포털 MCP 공통 계약(HWAXPortal docs/mcp-modernize/contract.md)을 도구 목록 스키마에서 재는 시험
"""게이트웨이에는 도구가 2,000개 가까이 모인다 — 모델은 이름 · 설명 · 인자 스키마만 보고 고른다.

여기 시험은 그 셋을 **우리가 내보내는 스키마 그대로**(`tools/list` 와 같은 `Tool.parameters`) 잰다.
스키마는 알리기만 하고 검증은 서버가 한다는 원칙(context-notes 결정 11)도 함께 지킨다 — 알린 값
밖의 입력이 SDK 에서 막히지 않고 우리 E 코드 envelope 로 돌아와야 한다.
"""
from __future__ import annotations

import json
import re

import anyio
import pytest

import app.mcp_server as srv
from app import config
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



# ── C1 설명의 꼴 ────────────────────────────────────────────────────────────
# 결정 번호 · 실측 일화 · 날짜는 문서에 둔다 — 2,000개 속에서 고르는 모델에게는 읽을거리일 뿐이다
_HISTORY = re.compile(r"§|실측|20\d\d-\d\d|지금까지")


def test_descriptions_follow_the_contract_form():
    """한 문장(무엇을 하나) → 언제 쓰나 · 형제 도구(이름으로) → 돌려주는 꼴. 이력 없이 1,000자 안."""
    for name, tool in TOOLS.items():
        d = tool.description
        paras = d.split("\n\n")
        assert len(paras) >= 3, name
        assert paras[0].endswith(".") and "다. " not in paras[0], name        # 첫 단락은 한 문장
        assert any(other in d for other in TOOLS if other != name), name      # 형제 도구를 이름으로
        assert "응답" in paras[-1] or "돌려준다" in paras[-1], name              # 돌려주는 꼴
        assert not _HISTORY.search(d), (name, _HISTORY.search(d))
        assert len(d) <= 1000, (name, len(d))   # 게이트웨이 카드는 1,000자 넘는 설명을 넘친 것으로 센다


def test_descriptions_carry_no_source_indentation():
    """3.12 는 docstring 을 다듬지 않는다 — 들여쓰기 공백이 설명에 실려 나가지 않아야 한다."""
    assert [n for n, t in TOOLS.items()
            if any(line.startswith(" ") for line in t.description.splitlines())] == []


def test_limits_in_descriptions_are_the_servers_limits():
    """설명에 적은 상한은 코드 상수와 같아야 한다 — 손으로 적은 숫자는 낡는다."""
    d = {name: " ".join(tool.description.split()) for name, tool in TOOLS.items()}   # 줄바꿈을 편다
    assert f"최대 {config.MAX_BATCH}개" in d["batch_evaluate_laminates"]
    assert f"{config.MAX_BATCH}개를 넘기면" in d["batch_evaluate_laminates"]
    assert f"({config.COMPUTE_TIMEOUT_S:g} s)" in d["run_sensitivity_analysis"]
    assert f"ply 가 {config.SUMMARY_PLY_LIMIT} 장을 넘으면" in d["recover_ply_stresses"]
    assert f"상위 {config.SUMMARY_TOP_N} 개" in d["recover_ply_stresses"]
    assert f"{PIPE.ENVELOPE_DIRECTIONS} 방향" in d["compute_failure_envelope"]
    assert f"1 ~ {PIPE.RELAX_TIME_LIMIT} 개" in d["solve_stress_relaxation"]


# ── R2 길 안내 · R3 입구 — guide 리소스 ─────────────────────────────────────────
def test_guide_names_every_tool_and_only_real_ones():
    """대표 업무 다섯과 색인이 43종을 모두 가리키고, 없는 도구 이름은 적지 않는다."""
    text = srv.guide()
    assert [n for n in TOOLS if n not in text] == []
    ours = text.split("## materialtwin 연계")[0]        # 그 절은 다른 앱의 도구를 가리킨다
    named = set(re.findall(r"\b(?:analyze|validate|compute|evaluate|solve|run|batch|generate|homogenize|"
                           r"assess|recover|check|estimate|derive|get|build)_[a-z_0-9]+", ours))
    assert named <= set(TOOLS), sorted(named - set(TOOLS))
    assert "입구 analyze_laminate" in text and "대표 업무 다섯" in text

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


# ── C5 구조 있는 객체 — laminate 는 얕은 스키마, 칸 전체는 get_server_info ─────────
from app import schemas as SC  # noqa: E402


def test_laminate_arguments_advertise_a_shallow_structure():
    lam_args = [(n, s) for n, a, s in _args() if a == "laminate"]
    assert len(lam_args) == 36
    for name, schema in lam_args:
        assert schema["required"] == ["unit_system", "laminae"], name
        assert schema["additionalProperties"] is False            # 서버도 모르는 칸을 받지 않는다
        assert schema["properties"]["unit_system"]["enum"] == ["SI", "SI_mm"]
        ply = schema["properties"]["laminae"]["items"]
        assert ply["required"] == ["thickness", "angle_deg", "material"]
        assert ply["properties"]["material"]["properties"]["type"]["enum"] == [
            "isotropic", "orthotropic_2d"]
    batch = TOOLS["batch_evaluate_laminates"].parameters["properties"]["laminates"]
    assert batch["items"]["required"] == ["unit_system", "laminae"]


def test_shallow_schema_keeps_the_tool_list_small():
    """9 KB 모델을 36번 실으면 tools/list 가 약 394 KB 였다 — 얕은 꼴은 하나 1.6 KB 안이다."""
    sizes = [len(json.dumps(s, ensure_ascii=False)) for _, a, s in _args() if a == "laminate"]
    assert max(sizes) < 1600
    total = sum(len(json.dumps(t.parameters, ensure_ascii=False)) + len(t.description or "")
                for t in TOOLS.values())
    # 폭증(전체 모델이면 약 394 K)을 잡는 상한이다. 중첩 칸 설명(카드 nested_described 1.0)과
    # 체인을 정확히 적은 설명이 130 K 를 넘겼다 — 그 몫만큼 올렸다
    assert total < 140_000


def test_full_laminate_schema_is_one_call_away():
    info = srv.get_server_info()
    assert info["input_schemas"]["laminate"] == SC.Laminate.model_json_schema()
    assert all("input_schemas.laminate" in s["description"] for _, a, s in _args() if a == "laminate")


@pytest.mark.parametrize("laminate,code", [
    ({"unit_system": "SI_mm", "laminae": []}, "E102"),
    ({"unit_system": "SI_mm", "laminae": [{"thickness": 0.1, "angle_deg": 0.0,
                                           "material": {"type": "isotropic", "E": 70000.0,
                                                        "nu": 0.3}}],
      "colour": "red"}, "E100"),
])
def test_laminates_outside_the_shallow_schema_still_get_the_servers_error(laminate, code):
    env = _call("compute_abd_matrix", {"laminate": laminate})
    assert env["data"] is None and env["errors"][0]["code"] == code


# ── C5 — 나머지 객체 인자도 칸 이름 · 형을 싣는다 ─────────────────────────────
# 자유형으로 남는 것은 넷이다 — StepForge 응답을 그대로 받는 둘, 칸을 설명에 적은 구성재 물성 둘
_FREE_FORM = {("build_laminate_from_geometry", "stackup"), ("build_laminate_from_geometry", "bend"),
              ("derive_lamina_from_constituents", "fiber"),
              ("derive_lamina_from_constituents", "matrix")}


def _free_form(schema):
    return any(b.get("type") == "object" and not b.get("properties")
               and not isinstance(b.get("additionalProperties"), dict) for b in _branches(schema))


def test_only_pass_through_and_described_objects_remain_free_form():
    assert {(n, a) for n, a, s in _args() if _free_form(s)} == _FREE_FORM


def _sandwich():
    core = {"type": "orthotropic_2d", "E1": 80.0, "E2": 80.0, "G12": 30.0, "nu12": 0.3,
            "G13": 40.0, "G23": 16.0}
    face = {"type": "orthotropic_2d", "E1": 70000.0, "E2": 70000.0, "G12": 26000.0,
            "nu12": 0.33, "G13": 26000.0, "G23": 26000.0}
    return {"unit_system": "SI_mm", "laminae": [
        {"material": face, "angle_deg": 0.0, "thickness": 0.5},
        {"material": core, "angle_deg": 0.0, "thickness": 10.0},
        {"material": face, "angle_deg": 0.0, "thickness": 0.5}]}


def _closed_cases():
    iso = srv.get_reference_cases("isotropic_square_buckling")["input"]
    fe = srv.get_reference_cases("free_edge_cross_ply")["input"]
    return [
        ("compute_buckling", "panel",
         {"laminate": iso["laminate"], "panel": {**iso["panel"], "Lz": 1.0}}),
        ("compute_buckling", "loads",
         {"laminate": iso["laminate"], "panel": iso["panel"], "loads": {"Nx": 1.0, "Nz": 1.0}}),
        ("assess_sandwich_local_failure", "core",
         {"laminate": _sandwich(), "core": {"Ez": 100.0, "Gc": 30.0, "density": 1.0}}),
        ("assess_bonded_lap_joint", "adhesive",
         {"laminate": iso["laminate"], "adhesive": {"G": 1000.0, "thickness": 0.2, "colour": 1.0},
          "overlap": 25.0, "load": 100.0}),
        ("assess_free_edge_delamination", "fracture",
         {"laminate": fe["laminate"], "loads": {"N": [100.0, 0.0, 0.0]},
          "fracture": {"G_Ic": 0.2, "G_IIc": 0.6, "colour": 1.0}}),
        ("assess_crack_shielding", "fracture",
         {"laminate": _glass(3), "target_ply": 1, "fracture": {"gamma_c": 0.01}}),
        ("compute_interlaminar_stresses", "shear",
         {"laminate": fe["laminate"], "shear": {"Vx": 10.0, "vy": 5.0}}),
        ("assess_sandwich_local_failure", "shear",
         {"laminate": _sandwich(), "core": {"Ez": 100.0, "Gc": 30.0}, "shear": {"Vx": 1.0, "vy": 1.0}}),
        ("assess_crack_tip_field", "crack",
         {"laminate": _glass(1), "ply": 0, "applied_stress": 100.0, "crack": {"a": 0.01, "note": 1}}),
        ("assess_brittle_fracture", "flaw",
         {"laminate": _glass(1), "ply": 0, "fracture": {"K_Ic": 23.7}, "flaw": {"a": 0.01, "note": 1}}),
        ("assess_interface_crack", "energy_release",
         {"laminate": fe["laminate"], "interface": 0, "energy_release": {"G": 0.1}}),
        ("assess_crack_growth_rate", "cycle",
         {"laminate": _glass(1), "ply": 0, "delta_stress": 100.0,
          "cycle": {"a_initial": 0.5, "a_final": 2.0, "note": 1}}),
    ]


def _glass(n):
    return {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22}, "angle_deg": 0.0, "thickness": 0.1}
        for _ in range(n)]}


@pytest.mark.parametrize("tool,arg,arguments", _closed_cases(),
                         ids=lambda v: v if isinstance(v, str) else None)
def test_objects_advertised_as_closed_are_closed_on_the_server(tool, arg, arguments):
    """`additionalProperties: false` 는 서버가 모르는 칸을 실제로 거를 때만 적었다 — 그것을 잰다."""
    spec = TOOLS[tool].parameters["properties"][arg]
    assert any(b.get("additionalProperties") is False for b in _branches(spec))
    env = _call(tool, arguments)
    assert env["data"] is None and env["errors"][0]["code"] == "E100", env["errors"]
    assert arg in env["errors"][0]["field"]



# ── C4 · C5 목록 — 원소 꼴과 서버가 거르는 개수 ──────────────────────────────────
def test_no_list_argument_leaves_its_elements_untyped():
    """`items: {}` 는 모델에게 아무것도 알리지 않는다 — 파이썬 `list` 인자도 원소 꼴을 싣는다."""
    assert [(n, a) for n, a, s in _args() for b in _branches(s)
            if b.get("type") == "array" and not b.get("items")] == []


_VISCO = {"type": "isotropic", "E": 1.0, "nu": 0.49,
          "viscoelastic": {"E0": 1.0, "Einf": 0.05, "tau_s": 3600.0}}
_FOLD = {"unit_system": "SI_mm", "laminae": [
    {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22}, "angle_deg": 0.0, "thickness": 0.05},
    {"material": _VISCO, "angle_deg": 0.0, "thickness": 0.025},
    {"material": {"type": "isotropic", "E": 4000.0, "nu": 0.35}, "angle_deg": 0.0, "thickness": 0.05}]}
_CU = {"material": {"type": "isotropic", "E": 117000.0, "nu": 0.34}, "volume_fraction": 0.6}
_RESIN = {"material": {"type": "isotropic", "E": 3500.0, "nu": 0.35}, "volume_fraction": 0.4}


def _list_cases():
    fpf = srv.get_reference_cases("cross_ply_fpf")["input"]["laminate"]
    fat = srv.get_reference_cases("fatigue_reversed_cycle")["input"]
    block = {"loads_max": fat["loads_max"], "loads_min": fat["loads_min"], "cycles": 1000.0}
    relax = {"laminate": _FOLD, "bend_radius": 5.0}
    return [   # (도구, 인자, 끝값 안, 바로 밖, 그 밖의 인자)
        ("batch_evaluate_laminates", "laminates", [fpf] * config.MAX_BATCH,
         [fpf] * (config.MAX_BATCH + 1), {}),
        ("batch_evaluate_laminates", "laminates", [fpf], [], {}),
        ("solve_stress_relaxation", "times_s", [float(t) for t in range(PIPE.RELAX_TIME_LIMIT)],
         [float(t) for t in range(PIPE.RELAX_TIME_LIMIT + 1)], relax),
        ("solve_stress_relaxation", "times_s", [0.0], [-1.0], relax),
        ("solve_stress_relaxation", "epsilon0", [0.001, None, None], [0.001, 0.0],
         {**relax, "times_s": [0.0, 3600.0]}),
        ("solve_prescribed_curvature", "kappa", [0.2, None, None], [0.2, None], {"laminate": _FOLD}),
        ("homogenize_layer", "components", [_CU, _RESIN], [{**_CU, "volume_fraction": 1.0}], {}),
        ("homogenize_patterned_layer", "components", [_CU, _RESIN],
         [_CU, {**_RESIN, "material": {**_RESIN["material"], "nu": 0.5}}], {}),
        ("estimate_spectrum_life", "blocks", [block], [], {"laminate": fat["laminate"]}),
        ("estimate_spectrum_life", "blocks", [block], [{**block, "colour": 1.0}],
         {"laminate": fat["laminate"]}),
        ("estimate_spectrum_life", "blocks", [block], [{**block, "cycles": 0.0}],
         {"laminate": fat["laminate"]}),
    ]


@pytest.mark.parametrize("tool,arg,inside,outside,rest", _list_cases())
def test_advertised_list_shapes_are_the_servers_checks(tool, arg, inside, outside, rest):
    """알린 개수 · 원소 꼴의 끝값은 받고 바로 밖은 서버가 E 코드로 거른다 — SDK 는 막지 않는다."""
    ok = _call(tool, {**rest, arg: inside})
    bad = _call(tool, {**rest, arg: outside})
    assert ok["data"] is not None, ok["errors"]
    assert bad["data"] is None and bad["errors"][0]["code"] in ("E100", "E103"), bad["errors"]


# ── C2 중첩 칸 설명 · C3 중첩 enum ───────────────────────────────────────────────
def _nested(schema, path=""):
    """객체 칸 · 목록 원소 · anyOf 가지를 따라 내려간다 — 게이트웨이 카드가 세는 길과 같다."""
    for key, sub in (schema.get("properties") or {}).items():
        yield path + key, sub
        yield from _nested(sub, path + key + ".")
        for b in sub.get("anyOf") or []:
            yield from _nested(b, path + key + ".")
        if isinstance(sub.get("items"), dict):
            yield from _nested(sub["items"], path + key + "[].")


def test_every_nested_field_is_described():
    """카드의 nested_described_ratio 목표는 1.0 이다 — 칸이 늘면 뜻도 함께 적는다."""
    bare = [f"{n}.{p}" for n, t in TOOLS.items() for p, sub in _nested(t.parameters)
            if not str(sub.get("description") or "").strip()]
    assert bare == []


def test_nested_geometry_names_are_the_servers_vocabulary():
    from app.solver import cracktip as CT
    geo = [(n, p, sub) for n, t in TOOLS.items() for p, sub in _nested(t.parameters)
           if p.endswith(".geometry")]
    assert {p for _, p, _ in geo} == {"crack.geometry", "flaw.geometry", "cycle.geometry"}
    assert all(sub.get("enum") == sorted(CT.GEOMETRIES) for _, _, sub in geo)
    glass = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22}, "angle_deg": 0.0, "thickness": 0.1}]}
    env = _call("assess_crack_tip_field", {"laminate": glass, "ply": 0, "applied_stress": 100.0,
                                           "crack": {"a": 0.01, "geometry": "oval"}})
    assert env["errors"][0]["code"] == "E100" and env["errors"][0]["field"] == "crack.geometry"

# ── C2 단위 — 흡습은 β 와 같은 수분 단위다 ────────────────────────────────────
def test_moisture_units_agree_across_the_descriptions():
    """Δc 는 '무차원 질량비(0.01 = 1%)', β 는 '[1/%M] 에폭시 ~3e-3' 이라 적혀 있었다 — 둘을 따르면
    서버가 곱하기만 하므로 흡습 변형이 100배 작게 나온다. 이제 같은 수분 단위를 요구한다."""
    dc = TOOLS["compute_thermal_response"].parameters["properties"]["delta_C"]["description"]
    assert "%M" in dc and "같은 수분" in dc
    diff = TOOLS["compute_moisture_uptake"].parameters["properties"]["diffusion"]["description"]
    assert "[%M]" in diff and "D0" in diff and "J/mol" in diff
    assert "[1/%M]" in SC.IsotropicMaterial.model_fields["beta"].description



def test_argument_descriptions_name_tools_not_decision_numbers():
    """§ 번호는 계획서의 것이라 모델이 따라갈 수 없다 — 갈 곳은 도구 이름으로 적는다."""
    assert [f"{n}.{a}" for n, a, s in _args() if "§" in (s.get("description") or "")] == []


def test_free_edge_toughness_description_matches_the_mode_handling():
    """거울상 계면만 모드가 정해진다(순수 Mode I) — 나머지는 범위다. 'BK 로 푼다' 고 하면 과장이다."""
    d = TOOLS["assess_free_edge_delamination"].parameters["properties"]["fracture"]["description"]
    assert "거울상" in d and "범위" in d
    fe = srv.get_reference_cases("free_edge_cross_ply")["input"]
    env = srv.assess_free_edge_delamination(fe["laminate"], loads=fe["loads"],
                                            fracture={"G_Ic": 0.2, "G_IIc": 0.6})
    rows = env["data"]["interfaces"]
    assert {r["mode_mix"]["basis"] for r in rows} == {"mirror_symmetry", "unknown"}
    assert all("onset_strain_range" in r for r in rows if r["mode_mix"]["basis"] == "unknown")


def test_fiber_description_states_the_only_form_the_server_takes():
    """설명은 등방 섬유 {E, nu} 도 받는다고 했지만 서버는 {E1, E2, G12, nu12} 만 받는다."""
    d = TOOLS["derive_lamina_from_constituents"].parameters["properties"]["fiber"]["description"]
    assert "받지 않는다" in d
    matrix = {"E": 3500.0, "nu": 0.35}
    iso = _call("derive_lamina_from_constituents",
                {"fiber": {"E": 72000.0, "nu": 0.22}, "matrix": matrix, "fiber_volume_fraction": 0.6})
    assert iso["errors"][0]["code"] == "E100"
    e, nu = 72000.0, 0.22      # 설명이 적은 대로 옮기면 받는다
    ok = _call("derive_lamina_from_constituents",
               {"fiber": {"E1": e, "E2": e, "G12": e / (2 * (1 + nu)), "nu12": nu}, "matrix": matrix,
                "fiber_volume_fraction": 0.6})
    assert ok["errors"] == []


def test_shared_descriptions_do_not_lie_in_the_tools_that_share_them():
    """한 글을 여러 도구가 나눠 쓰면 한쪽에서 거짓이 된다 — 인자 감사가 찾은 자리들."""
    p = {n: t.parameters["properties"] for n, t in TOOLS.items()}
    iso = srv.get_reference_cases("isotropic_square_buckling")["input"]
    for tool in ("compute_postbuckling", "solve_required_thickness_scale"):     # 필수이고 margin 이 없다
        d = p[tool]["applied_Nx"]["description"]
        assert "margin.governing_factor" not in d and "여유율을 함께 낸다" not in d
        out = getattr(srv, tool)(iso["laminate"], panel=iso["panel"], applied_Nx=50.0)["data"]
        assert "margin" not in out
    assert "governing_mode" not in p["compute_thermal_response"]["panel"]["description"]
    env = srv.compute_failure_envelope(srv.get_reference_cases("cross_ply_fpf")["input"]["laminate"])
    assert "1.0" in p["compute_failure_envelope"]["magnitude"]["description"]
    assert env["data"]["probe_magnitude"] == 1.0
    dbg = srv.analyze_laminate(iso["laminate"], include_debug=True)["debug"]
    assert set(dbg) == {"elapsed_ms", "timestamp"} and "중간값" not in p["analyze_laminate"]["include_debug"]["description"]

# ── C7 결과 꼴 — outputSchema 와 구조 결과 ──────────────────────────────────────
def test_every_tool_publishes_an_output_schema_with_real_fields():
    for name, tool in TOOLS.items():
        out = tool.output_schema
        assert out and out.get("properties"), name
        assert out.get("additionalProperties") is True, name       # 앱이 칸을 더해도 깨지지 않는다
    env_tools = [t for n, t in TOOLS.items() if n not in ("get_server_info", "get_reference_cases")]
    for t in env_tools:
        assert t.output_schema["required"] == ["status", "data", "errors", "warnings",
                                               "assumptions", "metadata"]
        assert t.output_schema["properties"]["status"]["enum"] == ["ok", "warning", "error"]
        assert len(json.dumps(t.output_schema, ensure_ascii=False)) < 1300   # 도구마다 실린다


def _structured(name, arguments):
    content, structured = anyio.run(srv.mcp.call_tool, name, arguments)
    return json.loads(content[0].text), structured


@pytest.mark.parametrize("name,arguments", [
    ("compute_buckling", {"laminate": None, "panel": None, "loads": {"Nx": 1.0, "Nxy": 0.5}}),
    ("compute_buckling", {"laminate": None, "panel": None, "boundary": "FSSS"}),
    ("get_server_info", {}),
    ("get_reference_cases", {}),
    ("get_reference_cases", {"case_id": "cross_ply_fpf"}),
    ("get_reference_cases", {"case_id": "nope"}),
])
def test_structured_result_says_the_same_as_the_text(name, arguments):
    case = srv.get_reference_cases("isotropic_square_buckling")["input"]
    args = {k: (case[k] if v is None else v) for k, v in arguments.items()}
    text, structured = _structured(name, args)
    assert structured == text
