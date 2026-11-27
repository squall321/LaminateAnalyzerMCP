# §20.3 복합재·계면 균열 — 직교이방 G–K·진동 특이성·혼합모드·R-곡선
"""§20.1 의 등방 게이트가 막아 둔 자리를 받는 단계다. 검증 축은 같다.

① **등방 환원** — Sih–Paris–Irwin 계수가 등방을 넣으면 정확히 1/E 가 되는지. 이것이
   식을 옳게 옮겼다는 유일한 독립 확인이다(sympy 로도 0 잔차를 봤다).
② **항등식** — cosh²(πε) = 1/(1−β²), 계면 G 가 β=0 에서 균질 |K|²/Ē 로 환원되는지,
   G↔K 왕복이 닫히는지.
③ **규약 무관량** — 모드비는 계면 균열에서 재료 상수가 아니다. Δψ = ε·ln(ℓ₂/ℓ₁) 는
   K 정규화 규약과 무관하게 정확하므로 그것을 고정한다.
④ **게이트** — 등방대비 비가 1 에서 멀면 경고하는지, β 가 크면 기준길이를 함께 내는지,
   두 혼합모드 기준이 엇갈리면 알리는지, ±θ 계면의 α=β=0 을 '안전'으로 오독하지 않게
   하는지, R-곡선을 피팅 상수로 표시하는지.
"""
from __future__ import annotations

import math

import pytest

import app.mcp_server as srv
from app.solver import fracture as FR
from app.solver import interface_crack as IC

T300 = {"type": "orthotropic_2d", "E1": 138000.0, "E2": 8960.0, "G12": 7100.0, "nu12": 0.30}
UTG = {"type": "isotropic", "E": 71000.0, "nu": 0.22}
OCA = {"type": "isotropic", "E": 0.894, "nu": 0.49}

ANG = {"unit_system": "SI_mm", "laminae": [
    {"material": T300, "angle_deg": a, "thickness": 0.125}
    for a in (30.0, -30.0, -30.0, 30.0, 30.0, -30.0, -30.0, 30.0)]}
GLASS_OCA = {"unit_system": "SI_mm", "laminae": [
    {"material": UTG, "angle_deg": 0.0, "thickness": 0.03},
    {"material": OCA, "angle_deg": 0.0, "thickness": 0.05}]}


# ── ① 등방 환원 ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize("e,nu", [(70e9, 0.3), (210e9, 0.29), (4e9, 0.35), (71e9, 0.22)])
def test_spi_reduces_to_one_over_e_for_isotropic(e, nu):
    """등방이면 G_I = K²/E — SPI 를 옳게 옮겼다는 독립 확인이다."""
    c = IC.orthotropic_g_over_k2(e, e, e / (2 * (1 + nu)), nu)
    assert c == pytest.approx(1.0 / e, rel=1e-13)


def test_spi_is_much_larger_for_fibre_direction_crack():
    """T300/에폭시 섬유방향 균열은 같은 K 에서 G 가 등방 식의 몇 배다."""
    c = IC.orthotropic_g_over_k2(181e9, 10.3e9, 7.17e9, 0.28)
    assert c * 181e9 > 4.0                 # 등방 식을 쓰면 4배 이상 틀린다


@pytest.mark.parametrize("g", [100.0, 500.0, 2000.0])
def test_g_k_round_trip(g):
    args = (138e9, 8.96e9, 7.1e9, 0.30)
    k = IC.orthotropic_k_from_g(g, *args)
    assert IC.orthotropic_g_over_k2(*args) * k * k == pytest.approx(g, rel=1e-13)


# ── ② 항등식 ────────────────────────────────────────────────────────────────

def test_oscillation_index_is_zero_for_same_material():
    assert IC.oscillation_index(0.0) == 0.0


@pytest.mark.parametrize("beta", [0.0, 0.01, 0.05, 0.1, 0.2, 0.22, 0.3, 0.4, 0.49])
def test_cosh_sq_identity(beta):
    """cosh²(πε) = 1/(1−β²) — sympy 가 정리를 못 했지만 수치로 15자리다."""
    eps = IC.oscillation_index(beta)
    assert math.cosh(math.pi * eps) ** 2 == pytest.approx(
        IC.oscillation_cosh_sq(beta), rel=1e-14)


def test_oscillation_index_rejects_out_of_range_beta():
    assert IC.oscillation_index(1.0) is None
    assert IC.oscillation_index(-1.5) is None


def test_interface_g_reduces_to_homogeneous_at_beta_zero():
    """β=0 이면 계면 공식이 균질 |K|²/Ē 와 같아야 한다 — 규약을 고정하는 시험이다."""
    e_bar = 70e9 / (1 - 0.3 ** 2)
    r = IC.interface_g_from_k(1.0e6, 0.0, e_bar, e_bar)
    assert r["G"] == pytest.approx(1.0e12 / e_bar, rel=1e-14)
    assert r["E_star"] == pytest.approx(e_bar, rel=1e-14)
    assert r["cosh_sq_pi_eps"] == pytest.approx(1.0, rel=1e-15)


def test_interface_g_decreases_with_beta():
    """β 가 커지면 같은 |K| 에서 G 가 준다(cosh² 가 분모에 있다)."""
    e_bar = 70e9 / (1 - 0.3 ** 2)
    g0 = IC.interface_g_from_k(1.0e6, 0.0, e_bar, e_bar)["G"]
    g4 = IC.interface_g_from_k(1.0e6, 0.4, e_bar, e_bar)["G"]
    assert g4 < g0
    assert g0 / g4 == pytest.approx(1.0 / (1.0 - 0.4 ** 2), rel=1e-14)


# ── ③ 규약 무관량 — 모드비의 기준길이 의존 ──────────────────────────────────

def test_mixity_shift_is_epsilon_times_log_ratio():
    """Δψ = ε·ln(ℓ₂/ℓ₁) — K 정규화 규약과 무관하게 정확하다."""
    for eps in (0.01, 0.05, -0.0712):
        for ratio in (10.0, 100.0, 1000.0):
            assert IC.mixity_shift(eps, 1e-6, 1e-6 * ratio) == pytest.approx(
                eps * math.log(ratio), rel=1e-14)


def test_mixity_shift_is_zero_for_same_length():
    assert IC.mixity_shift(0.0712, 1e-3, 1e-3) == pytest.approx(0.0, abs=1e-18)


def test_real_interface_shifts_mixity_by_tens_of_degrees():
    """CFRP/수지 계면은 기준길이 1000배에 모드비가 수십 도 움직인다."""
    _a, beta = FR.dundurs_parameters(181e9, 0.28, 3.5e9, 0.35)
    eps = IC.oscillation_index(beta)
    shift = math.degrees(IC.mixity_shift(eps, 1e-6, 1e-3))
    assert abs(shift) > 20.0


# ── ④ 혼합모드·R-곡선 ───────────────────────────────────────────────────────

def test_power_law_is_one_at_pure_modes():
    assert IC.power_law_index(0.3, 0.0, 0.3, 1.0) == pytest.approx(1.0, rel=1e-15)
    assert IC.power_law_index(0.0, 1.0, 0.3, 1.0) == pytest.approx(1.0, rel=1e-15)


def test_mode_mixity_from_g_endpoints():
    assert IC.mode_mixity_from_g(1.0, 0.0)["phase_angle_deg"] == pytest.approx(0.0)
    assert IC.mode_mixity_from_g(1.0, 1.0)["phase_angle_deg"] == pytest.approx(45.0)
    assert IC.mode_mixity_from_g(0.0, 1.0)["phase_angle_deg"] == pytest.approx(90.0)
    assert IC.mode_mixity_from_g(3.0, 1.0)["mode_II_fraction"] == pytest.approx(0.25)


def test_r_curve_closes_both_limits():
    zero = IC.r_curve_bridging(0.3, 0.9, 5e-3, 0.0)
    far = IC.r_curve_bridging(0.3, 0.9, 5e-3, 1.0)
    assert zero["G_R"] == pytest.approx(0.3, rel=1e-15)
    assert far["G_R"] == pytest.approx(1.2, rel=1e-9)
    assert far["G_steady_state"] == pytest.approx(1.2, rel=1e-15)


def test_r_curve_is_monotone_and_flagged_as_fitted():
    prev = 0.0
    for da in (0.0, 1e-3, 5e-3, 1e-2, 2e-2):
        r = IC.r_curve_bridging(0.3, 0.9, 5e-3, da)
        assert r["G_R"] >= prev
        assert r["confidence"] == "requires_fitted_constants"
        prev = r["G_R"]


# ── 도구 ────────────────────────────────────────────────────────────────────

def test_tool_warns_when_isotropic_formula_would_be_wrong():
    env = srv.assess_interface_crack(ANG, interface=0)
    ot = env["data"]["orthotropic_tip"]
    assert ot["lower"]["ratio_to_isotropic"] > 2.0
    assert any("assess_crack_tip_field(등방)를 쓰면" in w["message"] for w in env["warnings"])


def test_tool_spi_is_exactly_one_for_isotropic_plies():
    d = srv.assess_interface_crack(GLASS_OCA, interface=0)["data"]
    for side in ("lower", "upper"):
        assert d["orthotropic_tip"][side]["ratio_to_isotropic"] == pytest.approx(1.0, rel=1e-12)


def test_plus_minus_theta_zero_dundurs_is_not_read_as_safe():
    """±θ 계면은 축방향 불일치가 정말 0 이다 — '안전' 으로 오독되면 안 된다."""
    env = srv.assess_interface_crack(ANG, interface=0)
    d = env["data"]["dundurs"]
    assert d["alpha"] == pytest.approx(0.0, abs=1e-15)
    assert d["beta"] == pytest.approx(0.0, abs=1e-15)
    assert any("'박리 위험이 없다' 는 뜻" in w["message"] for w in env["warnings"])


def test_same_angle_interface_stays_quiet_about_angles():
    lam = {"unit_system": "SI_mm",
           "laminae": [{"material": T300, "angle_deg": 0.0, "thickness": 0.125}] * 2}
    env = srv.assess_interface_crack(lam, interface=0)
    assert not any("각도만 다른 계면" in w["message"] for w in env["warnings"])


def test_oscillation_block_appears_only_for_large_beta():
    big = srv.assess_interface_crack(
        {"unit_system": "SI_mm", "laminae": [
            {"material": {"type": "isotropic", "E": 181000.0, "nu": 0.28},
             "angle_deg": 0.0, "thickness": 0.125},
            {"material": {"type": "isotropic", "E": 3500.0, "nu": 0.35},
             "angle_deg": 0.0, "thickness": 0.125}]}, interface=0)["data"]
    assert "mixity_shift_deg" in big["dundurs"]
    assert "reference_length" in big["dundurs"]
    small = srv.assess_interface_crack(GLASS_OCA, interface=0)["data"]
    assert "mixity_shift_deg" not in small["dundurs"]


def test_explicit_reference_length_is_used():
    lam = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 181000.0, "nu": 0.28},
         "angle_deg": 0.0, "thickness": 0.125},
        {"material": {"type": "isotropic", "E": 3500.0, "nu": 0.35},
         "angle_deg": 0.0, "thickness": 0.125}]}
    d = srv.assess_interface_crack(lam, interface=0, reference_length=0.01)["data"]
    assert d["dundurs"]["reference_length"] == pytest.approx(0.01, rel=1e-12)
    assert d["dundurs"]["reference_length_source"] == "explicit"


def test_mixed_mode_criteria_both_reported():
    env = srv.assess_interface_crack(
        ANG, interface=3, energy_release={"G_I": 0.08, "G_II": 0.18},
        toughness={"G_Ic": 0.2, "G_IIc": 0.8, "eta": 1.5})
    c = env["data"]["mixed_mode"]["criterion"]
    assert c["power_law_index"] is not None
    assert c["benzeggagh_kenane_Gc"] is not None
    assert c["bk_margin"] is not None


def test_criteria_disagreement_is_flagged():
    """멱법칙과 BK 가 엇갈리는 조합을 찾아 경고가 나오는지 본다."""
    found = False
    for g_i, g_ii in ((0.19, 0.05), (0.15, 0.3), (0.1, 0.6), (0.05, 0.75), (0.18, 0.1)):
        env = srv.assess_interface_crack(
            ANG, interface=3, energy_release={"G_I": g_i, "G_II": g_ii},
            toughness={"G_Ic": 0.2, "G_IIc": 0.8, "eta": 2.0})
        if any("서로 다른 답을" in w["message"] for w in env["warnings"]):
            found = True
            break
    assert found, "두 기준이 엇갈리는 경우를 하나도 못 찾았다 — 게이트가 죽었는지 확인"


def test_power_law_exponents_are_honoured():
    base = srv.assess_interface_crack(
        ANG, interface=3, energy_release={"G_I": 0.1, "G_II": 0.4},
        toughness={"G_Ic": 0.2, "G_IIc": 0.8})["data"]["mixed_mode"]["criterion"]
    sq = srv.assess_interface_crack(
        ANG, interface=3, energy_release={"G_I": 0.1, "G_II": 0.4},
        toughness={"G_Ic": 0.2, "G_IIc": 0.8},
        power_law={"alpha": 2.0, "beta": 2.0})["data"]["mixed_mode"]["criterion"]
    assert sq["power_law_exponents"] == {"alpha": 2.0, "beta": 2.0}
    assert sq["power_law_index"] < base["power_law_index"]


def test_r_curve_needs_initiation_toughness():
    env = srv.assess_interface_crack(
        ANG, interface=3, r_curve={"delta_G_bridging": 0.6, "bridging_length": 5.0,
                                   "delta_a": 2.0})
    assert "r_curve" not in env["data"]
    assert any("개시 인성 toughness.G_Ic" in w["message"] for w in env["warnings"])


def test_r_curve_is_separately_flagged_as_fitted():
    env = srv.assess_interface_crack(
        ANG, interface=3, toughness={"G_Ic": 0.2, "G_IIc": 0.8},
        r_curve={"delta_G_bridging": 0.6, "bridging_length": 5.0, "delta_a": 2.0})
    assert env["data"]["r_curve"]["confidence"] == "requires_fitted_constants"
    assert any("시험 피팅 상수" in w["message"] for w in env["warnings"])


def test_bad_interface_index_rejected():
    assert srv.assess_interface_crack(ANG, interface=7)["errors"][0]["field"] == "interface"
    assert srv.assess_interface_crack(ANG, interface=-1)["errors"][0]["field"] == "interface"
    single = {"unit_system": "SI_mm",
              "laminae": [{"material": T300, "angle_deg": 0.0, "thickness": 0.125}]}
    assert srv.assess_interface_crack(single, interface=0)["errors"][0]["field"] == "laminae"


def test_unit_systems_agree():
    si = {"unit_system": "SI", "laminae": [
        {"material": {"type": "orthotropic_2d", "E1": 138.0e9, "E2": 8.96e9,
                      "G12": 7.1e9, "nu12": 0.30}, "angle_deg": a, "thickness": 125e-6}
        for a in (30.0, -30.0)]}
    mm = srv.assess_interface_crack(ANG, interface=0)["data"]
    s = srv.assess_interface_crack(si, interface=0)["data"]
    # G/K² 는 1/응력 차원이라 단위계마다 수치가 다르다 — 등방대비 비는 무차원이라 같다
    assert mm["orthotropic_tip"]["lower"]["ratio_to_isotropic"] == pytest.approx(
        s["orthotropic_tip"]["lower"]["ratio_to_isotropic"], rel=1e-12)


def test_determinism():
    args = dict(interface=3, energy_release={"G_I": 0.08, "G_II": 0.18},
                toughness={"G_Ic": 0.2, "G_IIc": 0.8, "eta": 1.5},
                reference_length=0.01,
                r_curve={"delta_G_bridging": 0.6, "bridging_length": 5.0, "delta_a": 2.0})
    a = srv.assess_interface_crack(ANG, **args)
    b = srv.assess_interface_crack(ANG, **args)
    assert a["metadata"]["payload_hash"] == b["metadata"]["payload_hash"]
    assert a["data"] == b["data"]


def test_chain_from_free_edge_delamination():
    """문서가 가리키는 체인 — 자유단 박리의 G 를 그대로 넘길 수 있는가."""
    fe = srv.assess_free_edge_delamination(
        ANG, loads={"N": [400.0, 0.0, 0.0]},
        fracture={"G_Ic": 0.2, "G_IIc": 0.8})["data"]
    gi = fe["governing_interface"]
    env = srv.assess_interface_crack(
        ANG, interface=gi["interface"],
        energy_release={"G_I": gi["G"] * 0.3, "G_II": gi["G"] * 0.7},
        toughness={"G_Ic": 0.2, "G_IIc": 0.8})
    assert env["errors"] == []
    assert env["data"]["mixed_mode"]["mode_II_fraction"] == pytest.approx(0.7, rel=1e-9)


# ── 자유단 박리 → 계면 균열 체인 ──────────────────────────────────────────────

_T300 = {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0, "G12": 7170.0, "nu12": 0.28}


def _qi8():
    return {"unit_system": "SI_mm", "laminae": [
        {"thickness": 0.125, "angle_deg": a, "material": dict(_T300)}
        for a in (0, 45, -45, 90, 90, -45, 45, 0)]}


def test_free_edge_names_the_interface_the_way_this_tool_reads_it():
    """자유단 박리의 interface 는 z 경계 번호(laminae[k−1]/[k])고 이 도구는 laminae[k]/[k+1] 이다.
    설명은 "그대로 넣는다" 고 했지만 한 칸 다른 계면을 봤다 — plies[0] 이 넘길 값이다."""
    lam = _qi8()
    gi = srv.assess_free_edge_delamination(lam, loads={"N": [100.0, 0.0, 0.0]})["data"]["governing_interface"]
    assert gi["plies"] == [gi["interface"] - 1, gi["interface"]]
    ic = srv.assess_interface_crack(lam, interface=gi["plies"][0])["data"]["interface"]
    assert ic["between"] == gi["between"] and ic["plies"] == gi["plies"]
    d = srv.mcp._tool_manager.get_tool("assess_interface_crack").parameters["properties"]
    assert "plies[0]" in d["interface"]["description"]
    assert "governing_interface.interface 를 그대로" not in d["interface"]["description"]
    assert "mirror_symmetry" in d["energy_release"]["description"]      # 총 G 를 가르는 법
