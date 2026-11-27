# 인자 감사가 찾은 "틀린 입력을 말없이 건너뛰거나 터지던" 자리의 회귀 시험 — 고친 뒤에는 까닭과 함께 거절 · 경고한다
from __future__ import annotations

import pytest

import app.mcp_server as srv

T300 = {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0, "G12": 7170.0, "nu12": 0.28}
ISO = {"type": "isotropic", "E": 70000.0, "nu": 0.33}
GLASS = {"type": "isotropic", "E": 71000.0, "nu": 0.22}


def _lam(mats, t=0.125):
    return {"unit_system": "SI_mm", "laminae": [
        {"material": dict(m), "angle_deg": a, "thickness": t} for m, a in mats]}


def _codes(env, kind):
    return [(i["code"], i.get("field")) for i in env[kind]]


# ── 계면 균열 — 인성 · 멱법칙 · R-곡선 ─────────────────────────────────────────
_IC = dict(interface=0, energy_release={"G_I": 0.1, "G_II": 0.1})


@pytest.mark.parametrize("toughness,power_law", [
    ({"G_Ic": 0.2, "G_IIc": 0.8, "eta": -2.0}, None),    # BK Gc 가 G_IIc 를 넘었다(여유 13)
    ({"G_Ic": 0.2, "G_IIc": 0.8, "eta": "x"}, None),     # E501 이었다
    ({"G_Ic": 0.2, "G_IIc": 0.8}, [1.0, 1.0]),            # 목록이면 E501 이었다
    ({"G_Ic": 0.2, "G_IIc": 0.8}, {"alpha": -1.0}),
])
def test_interface_crack_skips_the_criterion_with_a_reason(toughness, power_law):
    env = srv.assess_interface_crack(_lam([(T300, 0), (T300, 90)]), toughness=toughness,
                                     power_law=power_law, **_IC)
    assert env["errors"] == []
    assert "criterion" not in env["data"]["mixed_mode"]
    assert any(c == "W120" and f in ("toughness", "power_law") for c, f in _codes(env, "warnings"))


def test_interface_crack_r_curve_with_a_bad_length_is_skipped_not_crashed():
    env = srv.assess_interface_crack(_lam([(T300, 0), (T300, 90)]), toughness={"G_Ic": 0.2, "G_IIc": 0.8},
                                     r_curve={"delta_G_bridging": 0.1, "bridging_length": 1.0,
                                              "delta_a": "x"}, **_IC)
    assert env["errors"] == [] and "r_curve" not in env["data"]
    assert ("W120", "r_curve") in _codes(env, "warnings")


# ── 균열성장 — fracture ───────────────────────────────────────────────────────
_CG = dict(ply=0, delta_stress=100.0, growth={"C": 1e-11, "m": 3.0})


@pytest.mark.parametrize("fracture,cycle", [
    ({"KIc": 800.0}, {"a_initial": 0.5, "a_final": 5.0}),   # 오타 키
    ({"K_Ic": -800.0}, {"a_initial": 0.5, "a_final": 5.0}),
    ({"K_Ic": 800.0}, None),                                # cycle 이 없어 형상계수를 못 잰다
])
def test_crack_growth_says_why_there_is_no_critical_flaw(fracture, cycle):
    env = srv.assess_crack_growth_rate(_lam([(ISO, 0)], t=2.0), fracture=fracture, cycle=cycle, **_CG)
    assert env["errors"] == [] and "critical_flaw_size" not in env["data"]
    assert any(c == "W120" and f.startswith("fracture") for c, f in _codes(env, "warnings"))


# ── 취성 파괴 — flaw.a ────────────────────────────────────────────────────────
@pytest.mark.parametrize("flaw", [{"a": -0.01}, {"a": "x"}, {"geometry": "edge_crack_infinite"}])
def test_brittle_flaw_needs_a_positive_size(flaw):
    env = srv.assess_brittle_fracture(_lam([(GLASS, 0)], t=0.1), ply=0, fracture={"K_Ic": 23.7}, flaw=flaw)
    assert env["data"] is None and env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"].startswith("flaw")


def test_brittle_points_to_a_tool_not_a_plan_section():
    env = srv.assess_brittle_fracture(_lam([(T300, 0)]), ply=0, fracture={"K_Ic": 23.7}, applied_stress=10.0)
    msg = env["errors"][0]["message"]
    assert "assess_interface_crack" in msg and "§" not in msg


# ── 크랙 차폐 — fracture 의 모르는 키 ─────────────────────────────────────────
@pytest.mark.parametrize("fracture", [{"gamma_c": 0.01}, "x", [0.001]])
def test_crack_shielding_refuses_unknown_fracture_keys(fracture):
    stack = _lam([(ISO, 0), (GLASS, 0), (ISO, 0)], t=0.05)
    env = srv.assess_crack_shielding(stack, target_ply=1, fracture=fracture)
    assert env["data"] is None and env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"].startswith("fracture")


# ── 층간 전단 — shear 의 모르는 키(오타면 의도한 Vy 가 0 이 된다) ──────────────
def test_interlaminar_refuses_unknown_shear_keys():
    env = srv.compute_interlaminar_stresses(_lam([(T300, 0), (T300, 90), (T300, 90), (T300, 0)]),
                                            shear={"Vx": 10.0, "vy": 5.0})
    assert env["data"] is None and env["errors"][0]["code"] == "E100" and env["errors"][0]["field"] == "shear"


# ── 스펙트럼 — 블록의 loads_max ───────────────────────────────────────────────
def test_spectrum_block_needs_loads_max():
    fat = srv.get_reference_cases("fatigue_reversed_cycle")["input"]
    env = srv.estimate_spectrum_life(fat["laminate"], blocks=[{"loads_min": fat["loads_min"], "cycles": 1000.0}])
    assert env["data"] is None and env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == "blocks[0].loads_max"


# ── 물리적으로 양수인 중첩 칸 — 음수 · 0 을 말없이 받던 열넷(C4 탐침이 찾았다) ─────────
_CRACK_PLATE = _lam([(ISO, 0)], t=2.0)
_G1 = {"unit_system": "SI_mm", "laminae": [
    {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22, "sigma_y": 3000.0},
     "angle_deg": 0.0, "thickness": 0.1}]}
_CT = dict(laminate=_G1, ply=0, applied_stress=100.0)
_BR = dict(laminate=_G1, ply=0, fracture={"K_Ic": 23.7}, applied_stress=100.0)
_CGR = dict(laminate=_CRACK_PLATE, ply=0, delta_stress=100.0)
_CASES = [   # (도구, 인자, 고친 칸이 든 객체, 그 밖의 인자, 나와야 할 것)
    ("assess_crack_tip_field", "crack", {"a": 0.01, "thickness": -1.0}, _CT, "E100"),
    ("assess_crack_tip_field", "crack", {"a": 0.01, "Y": 0.0}, _CT, "E100"),
    ("assess_crack_tip_field", "hardening", {"n": 5.0, "I_n": 4.0, "alpha": -1.0}, {**_CT, "crack": {"a": 0.01}}, "W120"),
    ("assess_crack_tip_field", "hardening", {"n": 5.0, "I_n": 4.0, "eps_0": 0.0}, {**_CT, "crack": {"a": 0.01}}, "W120"),
    ("assess_brittle_fracture", "flaw", {"a": 0.001, "Y": -1.12}, {k: v for k, v in _BR.items() if k != "applied_stress"}, "E100"),
    ("assess_brittle_fracture", "weibull", {"m": 8.0, "sigma_0": 300.0, "volume": -1.0}, _BR, "W120"),   # E501 이었다
    ("assess_brittle_fracture", "weibull", {"m": 8.0, "sigma_0": 300.0, "volume_0": 0.0}, _BR, "W120"),
    ("assess_brittle_fracture", "slow_crack_growth", {"A": 1e-3, "n": 16.0, "duration_s": -1.0}, _BR, "W120"),
    ("assess_interface_crack", "energy_release", {"G_I": -0.1, "G_II": 0.1}, dict(laminate=_lam([(T300, 0), (T300, 90)]), interface=0), "E100"),
    ("assess_crack_growth_rate", "cycle", {"a_initial": -0.5, "a_final": 2.0}, _CGR, "E100"),
    ("assess_crack_growth_rate", "cycle", {"a_initial": 2.0, "a_final": 0.5}, _CGR, "E100"),   # 줄어드는 균열
    ("assess_crack_growth_rate", "cycle", {"a_initial": 0.5, "a_final": 2.0, "Y": 0.0}, _CGR, "E100"),
    ("assess_crack_growth_rate", "growth", {"C": 1e-11, "m": 3.0, "gamma": 1.5}, _CGR, "W120"),   # 설명은 0~1
    ("assess_crack_growth_rate", "growth", {"C": 1e-11, "m": 3.0, "delta_K_th": -1.0}, _CGR, "W120"),
    ("assess_crack_growth_rate", "roughness", {"hurst": 0.8, "sigma_0": -0.001}, _CGR, "W120"),
    ("assess_crack_growth_rate", "roughness", {"hurst": 1.5}, _CGR, "W120"),     # 안내문은 0~1 이라 했다
]


@pytest.mark.parametrize("tool,arg,obj,rest,expect", _CASES)
def test_non_positive_physical_values_are_refused_or_skipped(tool, arg, obj, rest, expect):
    env = getattr(srv, tool)(**{**rest, arg: obj})
    if expect == "E100":
        assert env["data"] is None and env["errors"][0]["code"] == "E100", env["errors"]
        assert env["errors"][0]["field"].startswith(arg)
    else:
        assert env["errors"] == [], env["errors"]
        assert any(c == "W120" and (f or "").startswith(arg) for c, f in _codes(env, "warnings"))


def test_hurst_above_one_is_skipped_not_computed():
    """Hurst 지수는 자기아핀 면에서 0~1 이다 — 1.5 를 '문헌 범위 밖' 경고와 함께 계산했었다."""
    over = srv.assess_crack_growth_rate(roughness={"hurst": 1.5}, **_CGR)["data"]
    at_one = srv.assess_crack_growth_rate(roughness={"hurst": 1.0}, **_CGR)["data"]
    assert "roughness" not in over and "roughness" in at_one


# ── 중첩 칸의 알린 경계 = 서버가 거르는 것 ────────────────────────────────────
from tests import test_crack_growth as _CGM, test_gate_hardening as _GH       # noqa: E402
from tests import test_joint_notch_relax as _JN, test_prescribed as _PR, test_sandwich as _SW  # noqa: E402

_FE = srv.get_reference_cases("free_edge_cross_ply")["input"]
_CPL = _lam([(T300, 0), (T300, 90), (T300, 90), (T300, 0)])
_WET = _GH._lam([0, 90, 90, 0], mat=_GH._WET)
_BASES = [   # (도구, 인자, 깨끗한 기본 객체, 그 밖의 인자)
    ("assess_crack_shielding", "fracture", {"applied_strain": 0.001, "gamma_target": 0.01, "gamma_interface": 0.005,
                                            "gamma_next_layer": 0.02}, dict(laminate=_PR.stack(), target_ply=2)),
    ("assess_free_edge_delamination", "fracture", {"G_Ic": 0.2, "G_IIc": 0.6, "eta": 2.0},
     dict(laminate=_FE["laminate"], loads=_FE["loads"])),
    ("assess_free_edge_delamination", "fracture", {"G_c": 0.2}, dict(laminate=_FE["laminate"], loads=_FE["loads"])),
    ("compute_moisture_uptake", "diffusion", {"D": 1e-6, "M_inf": 1.0}, dict(laminate=_WET, time_s=3600.0)),
    ("compute_moisture_uptake", "diffusion", {"D0": 1e-3, "Ed": 40000.0, "temperature_K": 350.0, "M_inf": 1.0},
     dict(laminate=_WET, time_s=3600.0)),
    ("assess_sandwich_local_failure", "core", {"Ez": 138.0, "Gc": 44.0, "cell_size": 5.0, "shear_strength": 1.5},
     dict(laminate=_SW.sw(), applied={"N": [-300.0, 0.0, 0.0]}, shear={"Vx": 10.0})),
    ("assess_bonded_lap_joint", "adhesive", {"G": 1000.0, "thickness": 0.2, "shear_strength": 30.0},
     dict(laminate=_JN.AL, overlap=25.0, load=1000.0)),
    ("assess_crack_tip_field", "crack", {"a": 0.01, "geometry": "center_crack_finite_width", "width": 10.0,
                                         "thickness": 1.0}, _CT),
    ("assess_crack_tip_field", "crack", {"a": 0.01, "Y": 1.12, "T": 5.0}, _CT),
    ("assess_crack_tip_field", "evaluate_at", {"r": 0.001, "theta_deg": 30.0}, {**_CT, "crack": {"a": 0.01}}),
    ("assess_crack_tip_field", "fracture", {"K_Ic": 24.0}, {**_CT, "crack": {"a": 0.01}}),
    ("assess_crack_tip_field", "hardening", {"n": 5.0, "I_n": 4.0, "alpha": 1.0, "eps_0": 0.002},
     {**_CT, "crack": {"a": 0.01}}),
    ("assess_brittle_fracture", "fracture", {"K_Ic": 23.7}, dict(laminate=_G1, ply=0, applied_stress=100.0)),
    ("assess_brittle_fracture", "flaw", {"a": 0.001, "geometry": "center_crack_finite_width", "width": 10.0},
     dict(laminate=_G1, ply=0, fracture={"K_Ic": 23.7})),
    ("assess_brittle_fracture", "flaw", {"a": 0.001, "Y": 1.12}, dict(laminate=_G1, ply=0, fracture={"K_Ic": 23.7})),
    ("assess_brittle_fracture", "weibull", {"m": 8.0, "sigma_0": 300.0, "volume": 2.0, "volume_0": 1.0}, _BR),
    ("assess_brittle_fracture", "slow_crack_growth", {"A": 1e-3, "n": 16.0, "duration_s": 3.15e8}, _BR),
    ("assess_interface_crack", "energy_release", {"G_I": 0.1, "G_II": 0.1}, dict(laminate=_CPL, interface=0)),
    ("assess_interface_crack", "toughness", {"G_Ic": 0.2, "G_IIc": 0.8, "eta": 1.5},
     dict(laminate=_CPL, interface=0, energy_release={"G_I": 0.1, "G_II": 0.1})),
    ("assess_interface_crack", "r_curve", {"delta_G_bridging": 0.1, "bridging_length": 1.0, "delta_a": 0.5},
     dict(laminate=_CPL, interface=0, toughness={"G_Ic": 0.2, "G_IIc": 0.8})),
    ("assess_interface_crack", "power_law", {"alpha": 1.0, "beta": 1.0},
     dict(laminate=_CPL, interface=0, energy_release={"G_I": 0.1, "G_II": 0.1}, toughness={"G_Ic": 0.2, "G_IIc": 0.8})),
    ("assess_crack_growth_rate", "growth", {"C": 1e-11, "m": 3.0, "delta_K_th": 60.0, "gamma": 0.5},
     dict(laminate=_CGM.PLATE, ply=0, delta_stress=100.0, stress_ratio=0.1, cycle={"a_initial": 0.5, "a_final": 2.0})),
    ("assess_crack_growth_rate", "cycle", {"a_initial": 0.5, "a_final": 2.0, "geometry": "center_crack_finite_width",
                                           "width": 50.0}, dict(laminate=_CGM.PLATE, ply=0, delta_stress=100.0)),
    ("assess_crack_growth_rate", "cycle", {"a_initial": 0.5, "a_final": 2.0, "Y": 1.12},
     dict(laminate=_CGM.PLATE, ply=0, delta_stress=100.0)),
    ("assess_crack_growth_rate", "fracture", {"K_Ic": 800.0},
     dict(laminate=_CGM.PLATE, ply=0, delta_stress=100.0, cycle={"a_initial": 0.5, "a_final": 2.0})),
    ("assess_crack_growth_rate", "roughness", {"hurst": 0.8, "sigma_0": 0.001, "length_ratio": 10.0},
     dict(laminate=_CGM.PLATE, ply=0, delta_stress=100.0)),
]


def _refused(env, base, arg, key):
    if env["errors"]:
        return True
    old = {(w["code"], w.get("field"), w["message"][:60]) for w in base["warnings"]}
    return any((w["code"], w.get("field"), w["message"][:60]) not in old
               and ((w.get("field") or "").split(".")[0] == arg or key in w["message"])
               and w["code"] == "W120" for w in env["warnings"])


def _bounded_keys():
    out = {}
    for t in srv.mcp._tool_manager.list_tools():
        for a, s in t.parameters["properties"].items():
            for br in s.get("anyOf", [s]):
                for k, sub in (br.get("properties") or {}).items():
                    b = {x: sub[x] for x in ("minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum") if x in sub}
                    if b and sub.get("type") == "number":
                        out[(t.name, a, k)] = b
    return out


def test_every_advertised_nested_bound_is_measured_here():
    """경계를 새로 알리면 이 표에도 넣어 서버가 그것을 거르는지 재야 한다 — 근거 없는 경계를 막는다."""
    measured = {(t, a, k) for t, a, obj, _ in _BASES for k in obj}
    skip = {"panel", "laminate", "laminates", "laminate_2"}      # 다른 시험이 잰다(panel E100 · 얕은 laminate)
    missing = {key for key in _bounded_keys() if key[1] not in skip and key not in measured}
    assert missing == set()


@pytest.mark.parametrize("tool,arg,obj,rest", _BASES)
def test_advertised_nested_bounds_are_the_servers_checks(tool, arg, obj, rest):
    bounds = _bounded_keys()
    base = getattr(srv, tool)(**{**rest, arg: obj})
    assert base["errors"] == [], base["errors"]
    for key in obj:
        b = bounds.get((tool, arg, key))
        if not b or not isinstance(obj[key], (int, float)):
            continue
        outside = []
        if "exclusiveMinimum" in b:
            outside += [b["exclusiveMinimum"], b["exclusiveMinimum"] - 1.0]
        if "minimum" in b:
            outside.append(b["minimum"] - 1.0)
        if "maximum" in b:
            outside.append(b["maximum"] + 0.5)
        for v in outside:
            env = getattr(srv, tool)(**{**rest, arg: {**obj, key: v}})
            assert _refused(env, base, arg, key), (tool, arg, key, v, env["warnings"])


# ── 균질화 구성상 — 두 도구가 같은 검사 ───────────────────────────────────────
def _comp(**kw):
    return {"material": {"type": "isotropic", "E": 117000.0, "nu": 0.34, **kw}, "volume_fraction": 0.6}


_RESIN = {"material": {"type": "isotropic", "E": 3500.0, "nu": 0.35, "rho": 1.2e-9}, "volume_fraction": 0.4}


@pytest.mark.parametrize("tool", ["homogenize_layer", "homogenize_patterned_layer"])
@pytest.mark.parametrize("bad", [{"rho": -8.9e-9}, {"rho": 0.0}, {"nu": 0.7}, {"alpha": float("inf")}])
def test_homogenization_refuses_impossible_components(tool, bad):
    """homogenize_layer 는 음수 밀도로 등가 밀도 −4.86e-9 를 ok 로 냈고 nu 0.7 · 무한 alpha 도
    받았다. 패턴층 도구는 nu 는 걸렀지만 0 이하 rho · 무한 alpha 를 말없이 버렸다."""
    env = getattr(srv, tool)([_comp(**bad), _RESIN])
    assert env["data"] is None and env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == "components[0]"
