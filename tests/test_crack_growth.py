# §20.4 균열성장 (B등급) — Paris·문턱·Walker·파면 러프니스 지표
"""**이 단계는 전부 B등급이다** — 식의 모양은 확립이지만 값이 시험 피팅 상수에 종속된다.
그래서 시험의 무게가 '숫자가 맞는가' 보다 **'피팅 종속임을 제대로 밝히는가'** 에 있다.

① **폐형해 vs 수치적분** — Paris 적분이 독립 수치적분과 맞는지.
② **m=2 분기** — §20.2 의 느린 균열성장과 **같은 0/0 함정**이다. 로그 가지가 이어지는지.
③ **내부 정합** — da/dN = 0(문턱 아래)인데 반복수가 유한하게 나오는 모순을 잡는지.
   적분식이 ΔK_th 를 모르기 때문에 생기는 자리다.
④ **신뢰도 표시** — 모든 블록이 requires_fitted_constants 를 달고, 러프니스는 예측이
   아니라 지표라고 분명히 말하는지.
"""
from __future__ import annotations

import math

import pytest

import app.mcp_server as srv
from app.solver import crack_growth as CG

AL = {"type": "isotropic", "E": 70000.0, "nu": 0.33, "sigma_y": 300.0}
T300 = {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0, "G12": 7170.0, "nu12": 0.28}
PLATE = {"unit_system": "SI_mm",
         "laminae": [{"material": AL, "angle_deg": 0.0, "thickness": 2.0}]}


def _cycles_numeric(c, m, y, dsig, a0, af, steps=20000):
    """da/dN = C(ΔK)^m 을 로그 격자 사다리꼴로 적분한 독립 경로."""
    k = c * (y * dsig * math.sqrt(math.pi)) ** m
    la0, laf = math.log(a0), math.log(af)
    tot, pa, pf = 0.0, a0, 1.0 / (k * a0 ** (m / 2.0))
    for i in range(1, steps + 1):
        a = math.exp(la0 + (laf - la0) * i / steps)
        fv = 1.0 / (k * a ** (m / 2.0))
        tot += 0.5 * (pf + fv) * (a - pa)
        pa, pf = a, fv
    return tot


# ── ① 폐형해 vs 수치적분 ───────────────────────────────────────────────────

@pytest.mark.parametrize("m", [2.5, 3.0, 4.0, 6.0])
def test_paris_cycles_matches_numeric_integration(m):
    args = (1e-12, m, 1.12, 100e6, 50e-6, 2e-3)
    r = CG.paris_cycles(*args)
    assert r["cycles"] == pytest.approx(_cycles_numeric(*args), rel=1e-5)
    assert r["branch"] == "power"


def test_paris_rate_is_power_law():
    for dk in (1e6, 2e6, 4e6):
        r = CG.paris_rate(1e-12, 3.0, dk)
        assert r["da_dN"] == pytest.approx(1e-12 * dk ** 3.0, rel=1e-15)
    a = CG.paris_rate(1e-12, 3.0, 1e6)["da_dN"]
    b = CG.paris_rate(1e-12, 3.0, 2e6)["da_dN"]
    assert b / a == pytest.approx(8.0, rel=1e-12)          # m=3 이면 2배에 8배


def test_cycles_fall_steeply_with_m():
    """반복수가 m 에 지수적으로 민감하다 — 피팅을 다시 보라는 경고의 근거다."""
    base = CG.paris_cycles(1e-12, 3.0, 1.12, 100e6, 50e-6, 2e-3)["cycles"]
    high = CG.paris_cycles(1e-12, 5.0, 1.12, 100e6, 50e-6, 2e-3)["cycles"]
    assert base / high > 1e3


# ── ② m=2 분기 (§20.2 와 같은 0/0) ──────────────────────────────────────────

def test_paris_m_equals_two_is_logarithmic_and_finite():
    r = CG.paris_cycles(1e-12, 2.0, 1.12, 100e6, 50e-6, 2e-3)
    assert r["branch"] == "logarithmic"
    assert math.isfinite(r["cycles"]) and r["cycles"] > 0
    ref = _cycles_numeric(1e-12, 2.0, 1.12, 100e6, 50e-6, 2e-3)
    assert r["cycles"] == pytest.approx(ref, rel=1e-5)


def test_paris_branches_are_continuous_across_m_two():
    f = lambda m: CG.paris_cycles(1e-12, m, 1.12, 100e6, 50e-6, 2e-3)["cycles"]
    lo, mid, hi = f(2.0 - 1e-6), f(2.0), f(2.0 + 1e-6)
    assert hi < mid < lo                                   # m 이 크면 반복수가 준다
    # 불연속이면 O(1) 로 벌어진다 — m 을 1e-6 움직인 데 대한 변화가 1e-4 이내면 이어진 것이다
    assert abs(mid - lo) / mid < 1e-4
    assert abs(hi - mid) / mid < 1e-4


def test_power_branch_would_divide_by_zero_at_exactly_two():
    """로그 가지가 왜 필요한지 — §20.2 에서 겪은 것과 같은 자리다."""
    k = 1e-12 * (1.12 * 100e6 * math.sqrt(math.pi)) ** 2.0
    with pytest.raises(ZeroDivisionError):
        _ = (50e-6 ** 0.0 - 2e-3 ** 0.0) / (k * (2.0 / 2.0 - 1.0))


def test_no_growth_interval_returns_zero():
    r = CG.paris_cycles(1e-12, 3.0, 1.12, 100e6, 2e-3, 2e-3)
    assert r["branch"] == "already_at_final"
    assert r["cycles"] == 0.0


# ── 문턱·Walker ─────────────────────────────────────────────────────────────

def test_threshold_flaw_size_is_the_inverse_of_delta_k():
    """a_th 에서 ΔK 가 정확히 ΔK_th 가 되는지 — 정의로 되돌린다."""
    dkth, y, dsig = 2e6, 1.12, 100e6
    a_th = CG.threshold_flaw_size(dkth, y, dsig)
    assert y * dsig * math.sqrt(math.pi * a_th) == pytest.approx(dkth, rel=1e-13)


def test_rate_is_zero_below_threshold():
    r = CG.paris_rate(1e-12, 3.0, 1.5e6, delta_k_th=2e6)
    assert r["da_dN"] == 0.0 and r["below_threshold"] is True
    r2 = CG.paris_rate(1e-12, 3.0, 2.5e6, delta_k_th=2e6)
    assert r2["da_dN"] > 0.0 and r2["below_threshold"] is False


def test_walker_is_identity_at_gamma_one_and_at_r_zero():
    assert CG.walker_equivalent(1e6, 0.5, 1.0) == pytest.approx(1e6, rel=1e-15)
    assert CG.walker_equivalent(1e6, 0.0, 0.5) == pytest.approx(1e6, rel=1e-15)


def test_walker_amplifies_with_stress_ratio():
    base = CG.walker_equivalent(1e6, 0.0, 0.5)
    for r in (0.1, 0.5, 0.8):
        assert CG.walker_equivalent(1e6, r, 0.5) > base
    assert CG.walker_equivalent(1e6, 0.5, 0.5) / 1e6 == pytest.approx(
        1.0 / math.sqrt(0.5), rel=1e-14)


def test_walker_rejects_out_of_range():
    assert CG.walker_equivalent(1e6, 1.0, 0.5) is None
    assert CG.walker_equivalent(1e6, 0.5, 0.0) is None
    assert CG.walker_equivalent(1e6, 0.5, 1.5) is None


# ── ③ 내부 정합 — 문턱과 반복수가 모순되는 자리 ─────────────────────────────

def test_threshold_conflict_is_detected():
    """da/dN = 0 인데 반복수가 유한하게 나오는 모순 — 적분식이 ΔK_th 를 모른다."""
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        growth={"C": 1e-11, "m": 3.0, "delta_K_th": 60.0},
        cycle={"a_initial": 0.05, "a_final": 2.0})
    p = env["data"]["paris"]
    assert p["rate"]["da_dN"] == 0.0
    assert p["cycles"]["threshold_conflict"] is True
    assert any("서로 모순이다" in w["message"] for w in env["warnings"])


def test_no_conflict_above_threshold():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        growth={"C": 1e-11, "m": 3.0, "delta_K_th": 60.0},
        cycle={"a_initial": 0.5, "a_final": 2.0})
    p = env["data"]["paris"]
    assert p["rate"]["da_dN"] > 0.0
    assert p["cycles"]["threshold_conflict"] is False
    assert not any("서로 모순이다" in w["message"] for w in env["warnings"])


def test_critical_flaw_size_gate_on_a_final():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0, stress_ratio=0.0,
        growth={"C": 1e-11, "m": 3.0},
        cycle={"a_initial": 0.5, "a_final": 60.0}, fracture={"K_Ic": 1000.0})
    assert env["data"]["critical_flaw_size"]["a_c"] < 60.0
    assert any("임계 결함크기" in w["message"] and "넘었다" in w["message"]
               for w in env["warnings"])


# ── ④ 신뢰도 표시 ───────────────────────────────────────────────────────────

def test_every_block_is_flagged_as_fitted():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        growth={"C": 1e-11, "m": 3.0}, cycle={"a_initial": 0.5, "a_final": 2.0},
        roughness={"hurst": 0.78})
    d = env["data"]
    assert d["confidence"]["all_blocks"] == CG.CONFIDENCE
    assert d["paris"]["confidence"] == CG.CONFIDENCE
    assert d["roughness"]["regime"]["confidence"] == CG.CONFIDENCE


def test_fitted_constant_warning_always_fires_for_paris():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0, growth={"C": 1e-11, "m": 3.0})
    assert any("실측 피팅 상수" in w["message"] for w in env["warnings"])


def test_model_split_against_stress_life_is_stated():
    """응력-수명과 다른 질문임을 응답이 말해야 한다 — 두 답이 갈리면 짧은 쪽이 지배한다."""
    d = srv.assess_crack_growth_rate(PLATE, ply=0, delta_stress=100.0)["data"]
    assert "estimate_fatigue_life" in d["model_split"]
    assert "짧은 쪽이 지배" in d["model_split"]


def test_roughness_is_an_indicator_not_a_prediction():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0, roughness={"hurst": 0.78,
                                                     "sigma_0": 0.1,
                                                     "length_ratio": 100.0})
    ro = env["data"]["roughness"]
    assert ro["regime"]["regime"] == "typical_self_affine"
    assert ro["scaling"]["sigma_h"] == pytest.approx(0.1 * 100.0 ** 0.78, rel=1e-12)
    assert any("러프니스로 인성·수명을 예측할 수 없다" in w["message"] for w in env["warnings"])


@pytest.mark.parametrize("h,expect", [(0.4, "smooth_or_brittle_cleavage"),
                                      (0.75, "typical_self_affine"),
                                      (0.95, "rough_or_highly_dissipative")])
def test_roughness_regime_classification(h, expect):
    assert CG.roughness_regime(h)["regime"] == expect


def test_roughness_outside_literature_range_warns():
    env = srv.assess_crack_growth_rate(PLATE, ply=0, delta_stress=100.0,
                                       roughness={"hurst": 0.3})
    assert any("문헌 보고 범위" in w["message"] for w in env["warnings"])


def test_paris_m_outside_typical_range_warns():
    env = srv.assess_crack_growth_rate(PLATE, ply=0, delta_stress=100.0,
                                       growth={"C": 1e-11, "m": 9.0})
    assert any("Paris 지수" in w["message"] and "통상 범위" in w["message"]
               for w in env["warnings"])


# ── 게이트·단위·결정론 ──────────────────────────────────────────────────────

def test_orthotropic_ply_is_refused():
    cf = {"unit_system": "SI_mm",
          "laminae": [{"material": T300, "angle_deg": 0.0, "thickness": 0.125}]}
    env = srv.assess_crack_growth_rate(cf, ply=0, delta_stress=100.0)
    assert env["errors"][0]["code"] == "E100"
    assert "직교이방" in env["errors"][0]["message"]


def test_bad_inputs_rejected():
    assert srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=-1.0)["errors"][0]["field"] == "delta_stress"
    assert srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        stress_ratio=1.0)["errors"][0]["field"] == "stress_ratio"
    assert srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        cycle={"a_initial": 0.1, "typo": 1})["errors"][0]["field"] == "cycle"
    assert srv.assess_crack_growth_rate(
        PLATE, ply=9, delta_stress=100.0)["errors"][0]["field"] == "ply"


def test_finite_width_needs_width():
    env = srv.assess_crack_growth_rate(
        PLATE, ply=0, delta_stress=100.0,
        cycle={"a_initial": 0.1, "geometry": "center_crack_finite_width"})
    assert env["errors"][0]["field"] == "cycle.width"


def test_unit_systems_agree_on_delta_k():
    si = {"unit_system": "SI", "laminae": [
        {"material": {"type": "isotropic", "E": 70.0e9, "nu": 0.33, "sigma_y": 300e6},
         "angle_deg": 0.0, "thickness": 2e-3}]}
    from app import units
    a = srv.assess_crack_growth_rate(PLATE, ply=0, delta_stress=100.0,
                                     cycle={"a_initial": 0.5})["data"]["delta_K"]["value"]
    b = srv.assess_crack_growth_rate(si, ply=0, delta_stress=100e6,
                                     cycle={"a_initial": 0.5e-3})["data"]["delta_K"]["value"]
    assert a * units.TO_SI["SI_mm"]["stress_intensity"] == pytest.approx(b, rel=1e-12)


def test_determinism():
    args = dict(ply=0, delta_stress=100.0, stress_ratio=0.1,
                growth={"C": 1e-11, "m": 3.0, "delta_K_th": 60.0, "gamma": 0.7},
                cycle={"a_initial": 0.5, "a_final": 2.0},
                fracture={"K_Ic": 1000.0}, roughness={"hurst": 0.78})
    a = srv.assess_crack_growth_rate(PLATE, **args)
    b = srv.assess_crack_growth_rate(PLATE, **args)
    assert a["metadata"]["payload_hash"] == b["metadata"]["payload_hash"]
    assert a["data"] == b["data"]
