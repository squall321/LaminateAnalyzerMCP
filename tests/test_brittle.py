# §20.2 취성 파괴 — 임계 결함크기·Weibull 산포·느린 균열성장(응력부식)
"""검증의 축은 넷이다(§20.1 과 같은 틀).

① **역함수 정합** — a_c(σ_c(a)) = a, P_f(σ(P_f)) = P_f 가 왕복으로 닫히는지.
② **폐형해 랜드마크** — Weibull 특성강도에서 P_f = 1−1/e 가 정확히 나오는지,
   체적 효과 지수가 1/m 인지, SCG 적분이 수치적분과 맞는지.
③ **분기 연속성** — SCG 의 n=2 는 거듭제곱식이 0/0 이다. 로그 가지로 넘어가며 값이
   이어지는지 본다(처음엔 '발산한다'고 잘못 적었던 자리다).
④ **교차 게이트** — 즉시 여유가 넉넉한데 응력부식으로 수명 안에 깨지는 경우를 잡는지.
   취성 재료에서 이것이 진짜 지배 모드다.
"""
from __future__ import annotations

import math

import pytest

import app.mcp_server as srv
from app.solver import brittle as BR

UTG = {"type": "isotropic", "E": 71000.0, "nu": 0.22}
T300 = {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0, "G12": 7170.0, "nu12": 0.28}
GLASS = {"unit_system": "SI_mm",
         "laminae": [{"material": UTG, "angle_deg": 0.0, "thickness": 0.03}]}
KIC_MM = 0.75 * 31.6227766018          # 0.75 MPa√m → MPa√mm


# ── ① 역함수 정합 ───────────────────────────────────────────────────────────

@pytest.mark.parametrize("a", [1e-8, 1e-7, 1e-6, 1e-5, 1e-4])
def test_critical_flaw_and_stress_are_exact_inverses(a):
    s = BR.critical_stress(0.75e6, 1.12, a)
    assert BR.critical_flaw_size(0.75e6, 1.12, s) == pytest.approx(a, rel=1e-13)


@pytest.mark.parametrize("p_f", [0.001, 0.01, 0.1, 0.5, 0.9, 0.99])
def test_weibull_round_trips(p_f):
    s0, m = 100e6, 8.0
    s = BR.weibull_strength_at_probability(p_f, s0, m)
    assert BR.weibull_failure_probability(s, s0, m) == pytest.approx(p_f, abs=1e-14)


# ── ② 폐형해 랜드마크 ───────────────────────────────────────────────────────

def test_characteristic_strength_gives_one_minus_one_over_e():
    """σ=σ₀·V=V₀ 에서 P_f = 1−1/e 인 것이 σ₀ 의 정의다."""
    assert BR.weibull_failure_probability(100e6, 100e6, 8.0) == pytest.approx(
        1.0 - 1.0 / math.e, rel=1e-14)


@pytest.mark.parametrize("m", [3.0, 8.0, 15.0])
@pytest.mark.parametrize("v2", [10.0, 100.0, 1000.0])
def test_volume_effect_exponent_is_one_over_m(m, v2):
    """큰 것이 약하다 — σ₁/σ₂ = (V₂/V₁)^(1/m)."""
    s0 = 100e6
    s1 = BR.weibull_strength_at_probability(0.5, s0, m, 1.0)
    s2 = BR.weibull_strength_at_probability(0.5, s0, m, v2)
    assert s1 / s2 == pytest.approx(BR.weibull_volume_scaling(m, 1.0, v2), rel=1e-12)
    assert s1 / s2 == pytest.approx(v2 ** (1.0 / m), rel=1e-12)


def _scg_numeric(a_coeff, n, y, sigma, kic, a0, steps=20000):
    """da/dt = A(K/K_Ic)^n 을 로그 격자 사다리꼴로 적분한 독립 경로."""
    c = a_coeff * (y * sigma * math.sqrt(math.pi) / kic) ** n
    acr = BR.critical_flaw_size(kic, y, sigma)
    la0, lac = math.log(a0), math.log(acr)
    tot, pa, pf = 0.0, a0, 1.0 / (c * a0 ** (n / 2.0))
    for i in range(1, steps + 1):
        a = math.exp(la0 + (lac - la0) * i / steps)
        fv = 1.0 / (c * a ** (n / 2.0))
        tot += 0.5 * (pf + fv) * (a - pa)
        pa, pf = a, fv
    return tot


@pytest.mark.parametrize("n", [4.0, 10.0, 16.0, 30.0])
def test_scg_closed_form_matches_numeric_integration(n):
    r = BR.scg_time_to_failure(1e-9, n, 1.0, 50e6, 0.75e6, 1e-6)
    ref = _scg_numeric(1e-9, n, 1.0, 50e6, 0.75e6, 1e-6)
    assert r["time_to_failure"] == pytest.approx(ref, rel=1e-5)
    assert r["branch"] == "power"


def test_scg_time_falls_steeply_with_stress():
    """t_f 가 σ 에 지수적으로 민감하다 — n=16 이면 σ 2배에 자릿수가 바뀐다."""
    args = dict(a_coeff=1e-9, n=16.0, y_factor=1.12, k_ic=0.75e6, a_initial=100e-9)
    t_lo = BR.scg_time_to_failure(sigma=200e6, **args)["time_to_failure"]
    t_hi = BR.scg_time_to_failure(sigma=400e6, **args)["time_to_failure"]
    assert t_lo / t_hi > 1e4


# ── ③ n=2 분기 연속성 ───────────────────────────────────────────────────────

def test_scg_n_equals_two_is_finite_not_divergent():
    """거듭제곱식은 n=2 에서 0/0 이다 — 극한은 발산이 아니라 ln(a_c/a₀)/C 로 유한하다."""
    r = BR.scg_time_to_failure(1e-9, 2.0, 1.0, 50e6, 0.75e6, 1e-6)
    assert r["branch"] == "logarithmic"
    assert math.isfinite(r["time_to_failure"]) and r["time_to_failure"] > 0
    ref = _scg_numeric(1e-9, 2.0, 1.0, 50e6, 0.75e6, 1e-6)
    assert r["time_to_failure"] == pytest.approx(ref, rel=1e-5)


def test_scg_branches_are_continuous_across_n_two():
    """양쪽 가지가 이어진다 — 불연속이면 n≈2 에서 답이 튄다."""
    f = lambda n: BR.scg_time_to_failure(1e-9, n, 1.0, 50e6, 0.75e6, 1e-6)["time_to_failure"]
    lo, mid, hi = f(2.0 - 1e-6), f(2.0), f(2.0 + 1e-6)
    assert lo < mid < hi                                  # 단조
    assert abs(mid - lo) / mid < 1e-5
    assert abs(hi - mid) / mid < 1e-5


def test_scg_power_branch_would_divide_by_zero_at_exactly_two():
    """로그 가지가 왜 필요한지 — 거듭제곱식을 그대로 쓰면 E501 로 샌다."""
    c = 1e-9 * (1.0 * 50e6 * math.sqrt(math.pi) / 0.75e6) ** 2.0
    with pytest.raises(ZeroDivisionError):
        _ = (1e-6 ** 0.0 - 1.0 ** 0.0) / (c * (2.0 / 2.0 - 1.0))


def test_already_critical_flaw_fails_immediately():
    r = BR.scg_time_to_failure(1e-9, 16.0, 1.12, 600e6, 0.75e6, 10e-6)
    assert r["branch"] == "already_critical"
    assert r["time_to_failure"] == 0.0


def test_allowable_stress_round_trips_through_the_bisection():
    """역산한 허용응력에서 정말 그 시간을 버티는가."""
    for days in (1.0, 30.0, 365.0, 3650.0):
        d = BR.scg_strength_degradation(1e-9, 16.0, 1.12, 0.75e6, 100e-9, days * 86400.0)
        back = BR.scg_time_to_failure(1e-9, 16.0, 1.12, d["allowable_stress"],
                                      0.75e6, 100e-9)
        assert back["time_to_failure"] / 86400.0 == pytest.approx(days, rel=1e-6)


# ── ④ 도구·게이트 ───────────────────────────────────────────────────────────

def test_orthotropic_ply_is_refused():
    cf = {"unit_system": "SI_mm",
          "laminae": [{"material": T300, "angle_deg": 0.0, "thickness": 0.125}]}
    env = srv.assess_brittle_fracture(cf, ply=0, fracture={"K_Ic": KIC_MM},
                                      applied_stress=100.0)
    assert env["errors"][0]["code"] == "E100"
    assert "직교이방" in env["errors"][0]["message"]


def test_needs_stress_or_flaw():
    env = srv.assess_brittle_fracture(GLASS, ply=0, fracture={"K_Ic": KIC_MM})
    assert env["errors"][0]["field"] == "applied_stress"


def test_missing_toughness_is_rejected():
    env = srv.assess_brittle_fracture(GLASS, ply=0, fracture={}, applied_stress=100.0)
    assert env["errors"][0]["field"] == "fracture.K_Ic"


def test_flaw_margin_scales_as_stress_squared():
    """a_c ∝ σ⁻² — 응력 2배면 허용 결함이 1/4 이다. 이 도구의 핵심 메시지다."""
    d1 = srv.assess_brittle_fracture(GLASS, ply=0, fracture={"K_Ic": KIC_MM},
                                     applied_stress=200.0)["data"]
    d2 = srv.assess_brittle_fracture(GLASS, ply=0, fracture={"K_Ic": KIC_MM},
                                     applied_stress=400.0)["data"]
    ratio = d1["critical_flaw_size"]["a_c"] / d2["critical_flaw_size"]["a_c"]
    assert ratio == pytest.approx(4.0, rel=1e-12)


def test_static_fatigue_gate_catches_the_safe_looking_case():
    """**즉시 여유는 넉넉한데 수명 안에 깨지는 경우** — 취성 재료의 진짜 지배 모드다."""
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=223.83,
        flaw={"a": 0.0005},
        slow_crack_growth={"A": 1e-6, "n": 16.0, "duration_s": 10 * 365 * 86400})
    d = env["data"]
    assert d["margin"]["stress_margin"] > 2.0                   # 즉시로는 2.4배 여유
    ad = d["slow_crack_growth"]["allowable_for_duration"]
    assert ad["governing"] == "static_fatigue"
    assert ad["allowable_stress"] < 223.83
    assert any("응력부식으로 수명 안에 깨진다" in w["message"] for w in env["warnings"])


def test_static_fatigue_gate_stays_quiet_when_safe():
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=55.96,
        flaw={"a": 0.0005},
        slow_crack_growth={"A": 1e-6, "n": 16.0, "duration_s": 10 * 365 * 86400})
    ad = env["data"]["slow_crack_growth"]["allowable_for_duration"]
    assert ad["governing"] == "instantaneous"
    assert not any("응력부식으로 수명 안에" in w["message"] for w in env["warnings"])


def test_weibull_block_and_probability_warning():
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=700.0,
        weibull={"m": 8.0, "sigma_0": 800.0})
    w = env["data"]["weibull"]
    assert 0.0 < w["failure_probability"] < 1.0
    assert set(w["strength_at_probability"]) == {"0.001", "0.01", "0.1", "0.5"}
    assert any("허용 파괴확률" in x["message"] for x in env["warnings"])


def test_weibull_m_outside_typical_range_warns():
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=100.0,
        weibull={"m": 60.0, "sigma_0": 800.0})
    assert any("통상 범위" in w["message"] for w in env["warnings"])


def test_scg_n_outside_typical_range_warns():
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=200.0,
        flaw={"a": 0.0005}, slow_crack_growth={"A": 1e-6, "n": 3.0})
    assert any("성장지수" in w["message"] and "통상 범위" in w["message"]
               for w in env["warnings"])


def test_scg_always_warns_about_fitted_constants():
    """A·n 은 습도·온도에 따라 자릿수가 달라지는 피팅 상수다 — 항상 알린다."""
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=200.0,
        flaw={"a": 0.0005}, slow_crack_growth={"A": 1e-6, "n": 16.0})
    assert any("실측 피팅 상수" in w["message"] for w in env["warnings"])


def test_scg_without_flaw_is_skipped_with_a_warning():
    env = srv.assess_brittle_fracture(
        GLASS, ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=200.0,
        slow_crack_growth={"A": 1e-6, "n": 16.0})
    assert "slow_crack_growth" not in env["data"]
    assert any("초기 결함크기 flaw.a" in w["message"] for w in env["warnings"])


def test_unit_systems_agree():
    g_si = {"unit_system": "SI", "laminae": [
        {"material": {"type": "isotropic", "E": 71.0e9, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 30e-6}]}
    a_mm = srv.assess_brittle_fracture(GLASS, ply=0, fracture={"K_Ic": KIC_MM},
                                       applied_stress=373.06)["data"]
    a_si = srv.assess_brittle_fracture(g_si, ply=0, fracture={"K_Ic": 0.75e6},
                                       applied_stress=373.06e6)["data"]
    assert a_mm["critical_flaw_size"]["a_c"] * 1e-3 == pytest.approx(
        a_si["critical_flaw_size"]["a_c"], rel=1e-10)


def test_determinism():
    args = dict(ply=0, fracture={"K_Ic": KIC_MM}, applied_stress=373.06,
                flaw={"a": 0.0005}, weibull={"m": 8.0, "sigma_0": 800.0},
                slow_crack_growth={"A": 1e-6, "n": 16.0, "duration_s": 3.15e8})
    a = srv.assess_brittle_fracture(GLASS, **args)
    b = srv.assess_brittle_fracture(GLASS, **args)
    assert a["metadata"]["payload_hash"] == b["metadata"]["payload_hash"]
    assert a["data"] == b["data"]


def test_chain_from_prescribed_curvature():
    """문서가 가리키는 체인이 실제로 통하는가 — 굽힘반경 → 응력 → 임계 결함."""
    pc = srv.solve_prescribed_curvature(GLASS, bend_radius=3.0)["data"]
    eps = pc["surface_strain"]["applied_strain_x"]["top"]
    sigma = eps * 71000.0 / (1.0 - 0.22 ** 2)
    env = srv.assess_brittle_fracture(GLASS, ply=0, fracture={"K_Ic": KIC_MM},
                                      applied_stress=sigma)
    assert env["errors"] == []
    # R=3mm·K_Ic 0.75 MPa√m·Y=1.1215 에서 a_c ≈ 1.02 µm
    assert env["data"]["critical_flaw_size"]["a_c"] == pytest.approx(0.00102, rel=0.02)
