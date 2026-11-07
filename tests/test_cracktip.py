# §20.1 균열선단 장·소성역 — Williams·Irwin/Dugdale·CTOD·J·HRR·SSY 타당성
"""검증의 축은 넷이다.

① **항등식 재도출** — Irwin r_p 는 'σ_yy(θ=0)=σ_y 가 되는 r' 이라는 정의로 되돌려 확인하고,
   T-응력은 β = T√(πa)/K 가 중앙균열 1축에서 정확히 −1 인지 본다.
② **극한 환원** — Dugdale 이 σ/σ_y→0 에서 ρ→(π/8)(K/σ_y)² · δ→K²/(Eσ_y) 로 가고,
   HRR 지수가 n=1 에서 LEFM 의 1/2 이 되는지 본다.
③ **단위 불변** — SI 와 SI_mm 로 같은 물리 문제를 풀어 K 가 일치하는지 본다.
④ **게이트** — 직교이방 ply 를 막는지, σ_y 가 없으면 소성을 지어내지 않는지,
   소성역 안의 r 을 경고하는지, I_n 없이 절대 진폭을 내지 않는지 본다.
"""
from __future__ import annotations

import math

import pytest

import app.mcp_server as srv
from app.solver import cracktip as CT

CU = {"type": "isotropic", "E": 110000.0, "nu": 0.34, "sigma_y": 200.0}
PI = {"type": "isotropic", "E": 4000.0, "nu": 0.35}
UTG = {"type": "isotropic", "E": 71000.0, "nu": 0.22}
T300 = {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0, "G12": 7170.0, "nu12": 0.28}

FLEX = {"unit_system": "SI_mm", "laminae": [
    {"material": PI, "angle_deg": 0.0, "thickness": 0.05},
    {"material": CU, "angle_deg": 0.0, "thickness": 0.018},
    {"material": PI, "angle_deg": 0.0, "thickness": 0.05}]}
GLASS = {"unit_system": "SI_mm",
         "laminae": [{"material": UTG, "angle_deg": 0.0, "thickness": 0.03}]}


# ── ① 항등식 재도출 ─────────────────────────────────────────────────────────

def test_k_is_y_sigma_root_pi_a():
    for y, sigma, a in ((1.0, 100e6, 1e-3), (1.1215, 50e6, 5e-4), (2 / math.pi, 10e6, 2e-3)):
        assert CT.stress_intensity(sigma, a, y) == pytest.approx(
            y * sigma * math.sqrt(math.pi * a), rel=1e-15)


def test_irwin_plastic_zone_is_where_syy_equals_yield():
    """정의로 되돌린다 — r_p 에서 σ_yy(θ=0) 가 정확히 σ_y 여야 한다."""
    k, sy = 5.6e6, 300e6
    rp = CT.plastic_zone(k, sy, plane_strain=False)["irwin"]
    syy = CT.williams_stresses(k, 0.0, 0.0, 0.0, rp, 0.0, 0.3, False)["sigma_yy"]
    assert syy == pytest.approx(sy, rel=1e-12)


def test_williams_theta_zero_is_mode_i_opening_only():
    k = 5.6e6
    w = CT.williams_stresses(k, 0.0, 0.0, 0.0, 1e-5, 0.0, 0.3, True)
    expect = k / math.sqrt(2 * math.pi * 1e-5)
    assert w["sigma_yy"] == pytest.approx(expect, rel=1e-14)
    assert w["sigma_xx"] == pytest.approx(expect, rel=1e-14)
    assert w["sigma_xy"] == pytest.approx(0.0, abs=1e-6)
    assert w["sigma_zz"] == pytest.approx(0.3 * 2 * expect, rel=1e-14)


def test_plane_stress_has_no_sigma_zz():
    w = CT.williams_stresses(5.6e6, 0.0, 0.0, 0.0, 1e-5, 30.0, 0.3, False)
    assert w["sigma_zz"] == 0.0


def test_t_stress_shifts_only_sigma_xx():
    k, t = 5.6e6, -100e6
    a = CT.williams_stresses(k, 0.0, 0.0, 0.0, 1e-5, 45.0, 0.3, False)
    b = CT.williams_stresses(k, 0.0, 0.0, t, 1e-5, 45.0, 0.3, False)
    assert b["sigma_xx"] - a["sigma_xx"] == pytest.approx(t, rel=1e-14)
    assert b["sigma_yy"] == pytest.approx(a["sigma_yy"], rel=1e-14)
    assert b["sigma_xy"] == pytest.approx(a["sigma_xy"], rel=1e-14)


def test_center_crack_biaxiality_is_exactly_minus_one():
    """1축 인장 중앙균열은 T = −σ 이라 β = −1 이 정확하다."""
    sigma, a = 100e6, 1e-3
    g = CT.geometry_factors("center_crack_infinite", a, None, sigma)
    k = CT.stress_intensity(sigma, a, g["Y"])
    assert g["T"] * math.sqrt(math.pi * a) / k == pytest.approx(-1.0, rel=1e-14)


def test_equibiaxial_center_crack_has_zero_t_stress():
    g = CT.geometry_factors("center_crack_biaxial", 1e-3, None, 100e6)
    assert g["T"] == 0.0


# ── ② 극한 환원 ─────────────────────────────────────────────────────────────

def _dugdale_errors(frac):
    """SSY 극한 대비 상대오차 (δ, ρ)."""
    sy, a, e = 300e6, 1e-3, 70e9
    s = frac * sy
    k = CT.stress_intensity(s, a, 1.0)
    d = CT.dugdale(s, sy, a, e)
    rho_ssy = CT.DUGDALE_SSY_COEFF * (k / sy) ** 2
    return (abs(d["ctod"] / CT.ctod_ssy(k, sy, e) - 1.0),
            abs(d["plastic_zone_length"] / rho_ssy - 1.0))


@pytest.mark.parametrize("frac,tol", [(0.1, 2e-2), (0.01, 2e-4), (0.001, 2e-6)])
def test_dugdale_reduces_to_ssy_limits(frac, tol):
    """ρ → (π/8)(K/σ_y)², δ → K²/(Eσ_y) — sympy 로 재유도해 잔차 0 을 확인한 극한이다."""
    e_ctod, e_rho = _dugdale_errors(frac)
    assert e_ctod < tol
    assert e_rho < tol


def test_dugdale_converges_at_second_order():
    """**허용오차보다 강한 주장** — 오차가 (σ/σ_y)² 에 비례한다(10배 줄이면 100배 준다)."""
    for a_frac, b_frac in ((0.1, 0.01), (0.01, 0.001)):
        ea = _dugdale_errors(a_frac)
        eb = _dugdale_errors(b_frac)
        for i in range(2):
            assert eb[i] / ea[i] == pytest.approx(0.01, rel=0.1)


def test_dugdale_refuses_full_yield():
    d = CT.dugdale(300e6, 300e6, 1e-3, 70e9)
    assert d["ctod"] is None and d["plastic_zone_length"] is None


def test_three_plastic_zone_definitions_are_distinct_and_ordered():
    """하나를 골라 '소성역' 이라 하지 않는 근거 — 계수가 다 다르다."""
    assert CT.IRWIN_COEFF < CT.IRWIN_CORRECTED_COEFF < CT.DUGDALE_SSY_COEFF
    assert CT.IRWIN_CORRECTED_COEFF == pytest.approx(2 * CT.IRWIN_COEFF, rel=1e-15)


def test_plane_strain_plastic_zone_is_one_third():
    k, sy = 5.6e6, 300e6
    ps = CT.plastic_zone(k, sy, False)["irwin"]
    pe = CT.plastic_zone(k, sy, True)["irwin"]
    assert ps / pe == pytest.approx(CT.PLANE_STRAIN_PLASTIC_REDUCTION, rel=1e-14)


def test_hrr_exponent_reduces_to_lefm_at_n_one():
    """n=1 이면 지수 1/2 — HRR 이 LEFM 의 1/√r 로 환원된다."""
    assert CT.hrr_scaling(1.0, 1e-6, 1e-5)["exponent"] == pytest.approx(0.5, rel=1e-15)


def test_hrr_exponent_goes_to_zero_for_perfect_plasticity():
    assert CT.hrr_scaling(1e6, 1e-6, 1e-5)["exponent"] < 1e-5


def test_j_is_k_squared_over_e_prime():
    k, e, nu = 5.6e6, 70e9, 0.3
    assert CT.j_integral_ssy(k, 0.0, e) == pytest.approx(k * k / e, rel=1e-15)
    e_pe = CT.plane_strain_modulus(e, nu)
    assert CT.j_integral_ssy(k, 0.0, e) / CT.j_integral_ssy(k, 0.0, e_pe) == pytest.approx(
        1.0 / (1.0 - nu * nu), rel=1e-14)


def test_mode_mixity_endpoints():
    assert CT.mode_mixity(1.0, 0.0, 0.0)["phase_angle_deg"] == pytest.approx(0.0)
    assert CT.mode_mixity(1.0, 1.0, 0.0)["phase_angle_deg"] == pytest.approx(45.0)
    assert CT.mode_mixity(0.0, 1.0, 0.0)["phase_angle_deg"] == pytest.approx(90.0)
    assert CT.mode_mixity(1.0, 1.0, 0.0)["mode_II_fraction"] == pytest.approx(0.5)


def test_finite_width_y_reduces_to_one():
    y_small = CT.geometry_factors("center_crack_finite_width", 1e-4, 1.0, 1.0)["Y"]
    assert y_small == pytest.approx(1.0, rel=1e-6)
    y_big = CT.geometry_factors("center_crack_finite_width", 0.45, 1.0, 1.0)["Y"]
    assert y_big > 2.0                                  # a/W→0.5 에서 발산한다


# ── ③ 단위 불변 ─────────────────────────────────────────────────────────────

def test_si_and_si_mm_agree_on_k():
    g_si = {"unit_system": "SI", "laminae": [
        {"material": {"type": "isotropic", "E": 71.0e9, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 30e-6}]}
    k_mm = srv.assess_crack_tip_field(GLASS, ply=0, crack={"a": 0.002},
                                      applied_stress=500.0)["data"]["K"]["K_I"]
    k_si = srv.assess_crack_tip_field(g_si, ply=0, crack={"a": 2e-6},
                                      applied_stress=500e6)["data"]["K"]["K_I"]
    from app import units
    assert k_mm * units.TO_SI["SI_mm"]["stress_intensity"] == pytest.approx(k_si, rel=1e-12)


def test_stress_intensity_unit_round_trip():
    from app import units
    for u in units.SUPPORTED_UNIT_SYSTEMS:
        a = units.TO_SI[u]["stress_intensity"] * units.FROM_SI[u]["stress_intensity"]
        assert a == pytest.approx(1.0, rel=1e-15)


# ── ④ 게이트 ────────────────────────────────────────────────────────────────

def test_orthotropic_ply_is_refused():
    """등방 전용이다 — 직교이방에 쓰면 틀리므로 조용히 답하지 않고 막는다."""
    cf = {"unit_system": "SI_mm",
          "laminae": [{"material": T300, "angle_deg": 0.0, "thickness": 0.125}]}
    env = srv.assess_crack_tip_field(cf, ply=0, crack={"a": 0.1}, applied_stress=100.0)
    assert env["errors"][0]["code"] == "E100"
    assert "직교이방" in env["errors"][0]["message"]
    assert env["data"] is None


def test_missing_yield_strength_does_not_invent_plasticity():
    env = srv.assess_crack_tip_field(GLASS, ply=0, crack={"a": 0.002}, applied_stress=500.0)
    d = env["data"]
    for key in ("plastic_zone", "dugdale", "ssy_validity", "constraint", "regime"):
        assert key not in d
    assert any("sigma_y 가 없어" in w["message"] for w in env["warnings"])


def test_elastic_plastic_regime_warns():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0}, applied_stress=150.0)
    assert env["data"]["regime"]["regime"] == "elastic_plastic"
    assert any("K 하나로 선단을 대표할 수 없다" in w["message"] for w in env["warnings"])


def test_ssy_size_requirement_is_checked():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0}, applied_stress=150.0)
    v = env["data"]["ssy_validity"]
    assert v["valid"] is False
    assert any("ASTM E399" in w["message"] for w in env["warnings"])


def test_field_point_inside_plastic_zone_warns():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0}, applied_stress=150.0,
        evaluate_at={"r": 1e-5, "theta_deg": 0.0})
    assert any("소성역" in w["message"] and "탄성 K-장이 성립하지 않는다" in w["message"]
               for w in env["warnings"])


def test_hrr_absolute_amplitude_needs_tabulated_in():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0}, applied_stress=150.0,
        hardening={"n": 10.0})
    assert "sigma_at_reference_r" not in env["data"]["hrr"]
    assert env["data"]["hrr"]["exponent"] == pytest.approx(1.0 / 11.0, rel=1e-15)
    assert any("지어내지 않는다" in w["message"] for w in env["warnings"])


def test_hrr_amplitude_appears_when_in_is_given():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0}, applied_stress=150.0,
        hardening={"n": 10.0, "I_n": 4.54})
    assert env["data"]["hrr"]["sigma_at_reference_r"] > 0


def test_toughness_exceedance_warns():
    env = srv.assess_crack_tip_field(GLASS, ply=0, crack={"a": 0.002},
                                     applied_stress=500.0, fracture={"K_Ic": 22.0})
    assert env["data"]["margin"]["margin"] < 1.0
    assert any("K_Ic 를 넘었다" in w["message"] for w in env["warnings"])


def test_unknown_geometry_and_bad_keys_are_rejected():
    assert srv.assess_crack_tip_field(GLASS, ply=0, crack={"a": 0.1, "geometry": "nope"},
                                      applied_stress=1.0)["errors"][0]["field"] == "crack.geometry"
    assert srv.assess_crack_tip_field(GLASS, ply=0, crack={"a": 0.1, "typo": 1},
                                      applied_stress=1.0)["errors"][0]["field"] == "crack"
    assert srv.assess_crack_tip_field(GLASS, ply=9, crack={"a": 0.1},
                                      applied_stress=1.0)["errors"][0]["field"] == "ply"


def test_finite_width_geometry_requires_width():
    env = srv.assess_crack_tip_field(GLASS, ply=0,
                                     crack={"a": 0.002, "geometry": "center_crack_finite_width"},
                                     applied_stress=100.0)
    assert env["errors"][0]["field"] == "crack.width"


def test_determinism():
    args = dict(ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                              "thickness": 0.018, "T": 0.0},
                applied_stress=150.0, applied_shear=40.0,
                evaluate_at={"r": 0.002}, fracture={"K_Ic": 1500.0},
                hardening={"n": 10.0, "I_n": 4.54})
    a = srv.assess_crack_tip_field(FLEX, **args)
    b = srv.assess_crack_tip_field(FLEX, **args)
    assert a["metadata"]["payload_hash"] == b["metadata"]["payload_hash"]
    assert a["data"] == b["data"]


def test_mixed_mode_adds_k_ii():
    env = srv.assess_crack_tip_field(
        FLEX, ply=1, crack={"a": 0.005, "geometry": "edge_crack_infinite",
                            "thickness": 0.018, "T": 0.0},
        applied_stress=150.0, applied_shear=150.0)
    k = env["data"]["K"]
    assert k["K_II"] == pytest.approx(k["K_I"], rel=1e-12)
    assert k["phase_angle_deg"] == pytest.approx(45.0, rel=1e-9)
