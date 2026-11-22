# 전단·조합하중 좌굴(다항 Ritz, §22) — 문헌·에너지적분·기존 폐형해 세 경로로 맞댄다
"""**D16/D26 블록에는 문헌값이 없다.** 등방·직교이방 케이스에서는 그 블록이 아예 실행되지
않으므로 "통과하는 검증되지 않은 코드" 가 된다. 그래서 에너지를 **직접 수치적분**해 행렬과
맞대는 시험을 둔다 — 격자를 조밀화할 때 차이가 2차로 줄어드는 것까지 본다.

1항으로는 전단을 못 본다는 것(유보 이유)도 시험으로 고정한다 — 그 성질이 깨지면 누군가
기저를 잘못 건드린 것이다.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pytest

import app.mcp_server as srv
from app.services import pipeline as PIPE
from app.solver import plate_navier as NAV
from app.solver import plate_ritz as R
from tests.oracle import plate_buckling as ORA

ISO = np.array([[1.0, 0.3, 0.0], [0.3, 1.0, 0.0], [0.0, 0.0, 0.35]])
ORT = np.array([[10.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 1.2]])
ANI = np.array([[6.0, 2.0, 1.8], [2.0, 6.0, 1.8], [1.8, 1.8, 2.5]])

# 문헌 전단 좌굴계수 k_s = N_xy,cr·b²/(π²D) — 등방 단순지지
K_S_SQUARE = 9.325          # a/b = 1
K_S_INFINITE_STRIP = 5.34   # a/b → ∞


def _k_s(mult, b, d_ref):
    return mult * b * b / (np.pi ** 2 * d_ref)


# ── 커널: 문헌 ────────────────────────────────────────────────────────────────
def test_isotropic_square_shear_matches_literature():
    r = R.critical_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0, 20, 16)
    assert _k_s(r["positive"]["multiplier"], 1.0, 1.0) == pytest.approx(K_S_SQUARE, rel=5e-4)


def test_aspect_ratio_descends_toward_infinite_strip():
    ks = [_k_s(R.critical_multiplier(ISO, ar, 1.0, 0.0, 0.0, 1.0,
                                     *R.term_counts(ar, 1.0, 18))["positive"]["multiplier"],
               1.0, 1.0)
          for ar in (1.0, 2.0, 3.0, 5.0, 8.0, 20.0)]
    assert all(a > b for a, b in zip(ks, ks[1:])), ks      # 단조 감소
    assert ks[-1] == pytest.approx(K_S_INFINITE_STRIP, rel=2e-3)


def test_single_term_cannot_see_shear():
    """유보 이유 그 자체 — 1항이면 전단 고유값이 **하나도 없다**."""
    r = R.critical_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0, 1, 1)
    assert r["positive"] is None and r["negative"] is None
    # 압축은 1항으로도 보인다 — 못 보는 것이 전단뿐임을 가른다
    c = R.critical_multiplier(ISO, 1.0, 1.0, 1.0, 0.0, 0.0, 1, 1)
    assert c["positive"] is not None


def test_coupling_integral_vanishes_for_even_parity():
    cs = R._cos_sin(6, 6, 2.0)
    for i in range(6):
        for j in range(6):
            if (i + j) % 2 == 0:          # i,j 는 0 기반이라 i+j 짝수 = (i+1)+(j+1) 짝수
                assert cs[i, j] == 0.0
            else:
                assert cs[i, j] != 0.0


# ── 커널: 기존 폐형해와 교차 ────────────────────────────────────────────────
@pytest.mark.parametrize("Dm", [ISO, ORT])
@pytest.mark.parametrize("ab", [(1.0, 1.0), (2.0, 1.0), (1.0, 3.0)])
def test_pure_compression_matches_navier_closed_form(Dm, ab):
    """전단이 없으면 이 커널은 기존 Navier 폐형해와 **같은 값**이어야 한다."""
    a, b = ab
    m, n = R.term_counts(a, b, 24)
    ritz = R.critical_multiplier(Dm, a, b, 1.0, 0.0, 0.0, m, n)["positive"]["multiplier"]
    nav = NAV.buckling_ncr(Dm, a, b, 0.0)["N_cr"]
    assert ritz == pytest.approx(nav, rel=1e-12)


def test_classical_interaction_curve():
    """Nx/Nx_cr + (Nxy/Nxy_cr)² = 1 — 조합하중 경로의 독립 검증(등방 경험식)."""
    m, n = R.term_counts(1.0, 1.0, 24)
    nxcr = R.critical_multiplier(ISO, 1, 1, 1.0, 0, 0, m, n)["positive"]["multiplier"]
    nscr = R.critical_multiplier(ISO, 1, 1, 0, 0, 1.0, m, n)["positive"]["multiplier"]
    for ratio in (0.25, 0.5, 1.0, 2.0, 4.0):
        lam = R.critical_multiplier(ISO, 1, 1, 1.0, 0, ratio, m, n)["positive"]["multiplier"]
        assert lam / nxcr + (lam * ratio / nscr) ** 2 == pytest.approx(1.0, abs=5e-3)


def test_orientation_swap_is_invariant():
    """Lx↔Ly 를 바꾸고 D 를 전치하면 같은 판이다 — D16/D26 블록까지 성립해야 한다."""
    def transposed(D):
        return np.array([[D[1, 1], D[0, 1], D[1, 2]],
                         [D[0, 1], D[0, 0], D[0, 2]],
                         [D[1, 2], D[0, 2], D[2, 2]]])
    for Dm in (ORT, ANI):
        for a, b in ((2.5, 1.0), (1.0, 3.7)):
            one = R.buckling_multiplier(Dm, a, b, 0.0, 0.0, 1.0)["positive"]["multiplier"]
            two = R.buckling_multiplier(transposed(Dm), b, a, 0.0, 0.0, 1.0)["positive"]["multiplier"]
            assert one == pytest.approx(two, rel=1e-12)


# ── 커널: 에너지 적분 (D16/D26 의 유일한 검증 경로) ─────────────────────────
def _energy_by_quadrature(Dm, a, b, m_terms, n_terms, coeff, nx, ny, nxy, nq):
    """행렬과 **무관한** 경로로 에너지를 적분한다."""
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    x = np.linspace(0.0, a, nq)
    y = np.linspace(0.0, b, nq)
    X, Y = np.meshgrid(x, y, indexing="ij")
    wxx = np.zeros_like(X); wyy = np.zeros_like(X); wxy = np.zeros_like(X)
    wx = np.zeros_like(X); wy = np.zeros_like(X)
    k = 0
    for mi in range(1, m_terms + 1):
        for ni in range(1, n_terms + 1):
            c = coeff[k]; k += 1
            am = mi * np.pi / a; bn = ni * np.pi / b
            s1, c1 = np.sin(am * X), np.cos(am * X)
            s2, c2 = np.sin(bn * Y), np.cos(bn * Y)
            wxx += c * (-am * am) * s1 * s2
            wyy += c * (-bn * bn) * s1 * s2
            wxy += c * (am * bn) * c1 * c2
            wx += c * am * c1 * s2
            wy += c * bn * s1 * c2
    u = (d11 * wxx ** 2 + 2 * d12 * wxx * wyy + d22 * wyy ** 2
         + 4 * d16 * wxx * wxy + 4 * d26 * wyy * wxy + 4 * d66 * wxy ** 2)
    g = nx * wx ** 2 + ny * wy ** 2 + 2 * nxy * wx * wy
    def area(f):
        return np.trapezoid(np.trapezoid(f, y, axis=1), x)
    return 0.5 * area(u), 0.5 * area(g)


def _fsdt_energy_quad(Dm, a55, a44, a, b, m_terms, n_terms, coeff, nx, ny, nxy, nq):
    """w·φx·φy 세 장의 에너지를 **직접 적분**한다 — 행렬과 무관한 경로다."""
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    p = m_terms * n_terms
    w_c, x_c, y_c = coeff[:p], coeff[p:2 * p], coeff[2 * p:]
    x = np.linspace(0.0, a, nq)
    y = np.linspace(0.0, b, nq)
    X, Y = np.meshgrid(x, y, indexing="ij")
    fields = [np.zeros_like(X) for _ in range(8)]
    phx, phy, kx, ky, kxy, wx, wy, _ = fields
    k = 0
    for mi in range(1, m_terms + 1):
        for ni in range(1, n_terms + 1):
            am, bn = mi * np.pi / a, ni * np.pi / b
            s1, c1 = np.sin(am * X), np.cos(am * X)
            s2, c2 = np.sin(bn * Y), np.cos(bn * Y)
            phx += x_c[k] * c1 * s2
            phy += y_c[k] * s1 * c2
            kx += -x_c[k] * am * s1 * s2
            ky += -y_c[k] * bn * s1 * s2
            kxy += (x_c[k] * bn + y_c[k] * am) * c1 * c2
            wx += w_c[k] * am * c1 * s2
            wy += w_c[k] * bn * s1 * c2
            k += 1
    gxz, gyz = wx + phx, wy + phy
    u_b = (d11 * kx ** 2 + d22 * ky ** 2 + d66 * kxy ** 2 + 2 * d12 * kx * ky
           + 2 * d16 * kx * kxy + 2 * d26 * ky * kxy)
    u_s = a55 * gxz ** 2 + a44 * gyz ** 2
    g = nx * wx ** 2 + ny * wy ** 2 + 2 * nxy * wx * wy

    def area(f):
        return np.trapezoid(np.trapezoid(f, y, axis=1), x)
    return 0.5 * area(u_b + u_s), 0.5 * area(g)


@pytest.mark.parametrize("Dm", [ISO, ANI])
@pytest.mark.parametrize("ab", [(1.0, 1.0), (2.3, 0.7)])
def test_energy_matrices_match_direct_quadrature(Dm, ab):
    a, b = ab
    m = n = 5
    coeff = np.cos(np.arange(m * n) * 1.7) + 0.3      # 결정론적 비자명 계수
    k_mat = 0.5 * coeff @ R.stiffness(Dm, a, b, m, n) @ coeff
    g_mat = 0.5 * coeff @ R.geometric(a, b, m, n, 1.3, -0.4, 0.9) @ coeff
    u_q, g_q = _energy_by_quadrature(Dm, a, b, m, n, coeff, 1.3, -0.4, 0.9, 801)
    assert k_mat == pytest.approx(u_q, rel=1e-5)
    assert g_mat == pytest.approx(g_q, rel=1e-6)


def test_quadrature_gap_is_integration_error_not_formulation_error():
    """남은 차이가 **적분 오차**임을 수렴 차수로 보인다 — 격자 2배마다 4배 줄어야 한다."""
    m = n = 5
    coeff = np.cos(np.arange(m * n) * 1.7) + 0.3
    k_mat = 0.5 * coeff @ R.stiffness(ANI, 1.0, 1.0, m, n) @ coeff
    rels = []
    for nq in (201, 401, 801, 1601):
        u_q, _ = _energy_by_quadrature(ANI, 1.0, 1.0, m, n, coeff, 1.0, 0.0, 0.0, nq)
        rels.append(abs(k_mat - u_q) / abs(u_q))
    for coarse, fine in zip(rels, rels[1:]):
        assert coarse / fine == pytest.approx(4.0, rel=0.05)


# ── 커널: 부호 비대칭과 수렴 보고 ──────────────────────────────────────────
def test_balanced_laminate_has_symmetric_shear_directions():
    for Dm in (ISO, ORT):
        r = R.buckling_multiplier(Dm, 1.0, 1.0, 0.0, 0.0, 1.0)
        assert r["positive"]["multiplier"] == pytest.approx(
            abs(r["negative"]["multiplier"]), rel=1e-12)


def test_bend_twist_coupling_splits_the_two_shear_directions():
    r = R.buckling_multiplier(ANI, 1.0, 1.0, 0.0, 0.0, 1.0)
    hi, lo = r["positive"]["multiplier"], abs(r["negative"]["multiplier"])
    assert hi / lo > 2.0, (hi, lo)        # 실측 2.43배


def test_convergence_gap_separates_converged_from_not():
    """등방·직교이방은 수렴하고 비등방은 안 한다 — 문턱이 실측에서 나왔다."""
    assert R.buckling_multiplier(ISO, 1.0, 1.0, 0, 0, 1.0)["converged"] is True
    assert R.buckling_multiplier(ORT, 1.0, 1.0, 0, 0, 1.0)["converged"] is True
    assert R.buckling_multiplier(ANI, 1.0, 1.0, 0, 0, 1.0)["converged"] is False


def test_term_counts_follow_each_side_and_respect_the_cap():
    assert R.term_counts(1.0, 1.0) == (R.RITZ_TERMS_BASE, R.RITZ_TERMS_BASE)
    m, n = R.term_counts(20.0, 1.0)
    assert m == 28 and n == R.RITZ_TERMS_BASE
    assert R.term_counts(1.0, 20.0) == (n, m)            # 방향 대칭
    assert max(R.term_counts(1000.0, 1.0)) == R.RITZ_TERMS_CAP


def test_truncation_is_reported_as_an_upper_bound():
    r = R.buckling_multiplier(ISO, 1000.0, 1.0, 0.0, 0.0, 1.0)
    assert r["truncated"] is True
    assert r["bound"] == "upper"
    assert r["positive"]["mode_at_basis_edge"] is True


# ── 도구 경로 ───────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def iso_case():
    c = srv.get_reference_cases("isotropic_square_buckling")["input"]
    return c["laminate"], c["panel"]


def test_tool_shear_path_reproduces_literature(iso_case):
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0})
    assert env["status"] == "ok"
    d = env["data"]
    e, nu, h, b = 70000.0, 0.3, 2.0, 200.0
    d_ref = e * h ** 3 / (12 * (1 - nu ** 2))
    assert _k_s(d["critical"]["multiplier"], b, d_ref) == pytest.approx(K_S_SQUARE, rel=5e-4)
    assert d["method"] == "ritz_multi_term"
    assert d["convergence"]["converged"] is True


def test_tool_pure_compression_agrees_with_the_closed_form_path(iso_case):
    """같은 판을 두 경로로 물으면 같은 답이어야 한다 — 기준 케이스 값까지."""
    lam, panel = iso_case
    ritz = srv.compute_buckling(lam, panel, loads={"Nx": 1.0})["data"]["critical"]["multiplier"]
    navier = srv.compute_buckling(lam, panel)["data"]["N_cr"]
    expected = srv.get_reference_cases("isotropic_square_buckling")["expected"]["N_cr_N_per_mm"]
    assert ritz == pytest.approx(navier, rel=1e-12)
    assert ritz == pytest.approx(expected, rel=1e-9)


def test_tool_reports_both_shear_directions_and_the_weaker_one(iso_case):
    _, panel = iso_case
    pm45 = {"unit_system": "SI_mm", "laminae": [
        {"thickness": 0.2, "angle_deg": ang,
         "material": {"type": "orthotropic_2d", "E1": 135000.0, "E2": 10000.0,
                      "G12": 5000.0, "nu12": 0.3}} for ang in (45, -45, 45)]}
    env = srv.compute_buckling(pm45, panel, loads={"Nxy": 1.0})
    d = env["data"]
    hi = d["critical"]["multiplier"]
    lo = d["reversed_load_set"]["multiplier"]
    assert hi / lo > 2.0                                   # 실측 4.96배
    # **지배값은 부호 둘에 FSDT 까지 넣은 최소다**(§23) — 부호만 보면 비보수다
    cands = [hi, lo]
    fs = d.get("transverse_shear_fsdt")
    if fs:
        cands.append(fs["multiplier"])
        if fs.get("multiplier_shear_reversed") is not None:
            cands.append(fs["multiplier_shear_reversed"])
    assert d["governing_multiplier"]["value"] == pytest.approx(min(cands))
    assert d["governing_multiplier"]["value"] <= min(hi, lo)
    msgs = " ".join(w.get("message", "") for w in env["warnings"])
    assert "방향에 따라" in msgs and "비보수" in msgs
    assert d["convergence"]["converged"] is False


def test_tool_stays_quiet_about_sign_for_a_balanced_laminate(iso_case):
    """침묵 시험 — 등방 판에서는 부호 경고가 **뜨지 않아야** 한다."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0})
    msgs = " ".join(w.get("message", "") for w in env["warnings"])
    assert "방향에 따라" not in msgs
    assert "수렴하지 않았다" not in msgs


def test_basis_edge_warning_only_when_the_mode_presses_it(iso_case, monkeypatch):
    lam, panel = iso_case
    quiet = srv.compute_buckling(lam, {"Lx": 2000.0, "Ly": 200.0}, loads={"Nxy": 1.0})
    assert all("기저 끝" not in (w.get("message") or "") for w in quiet["warnings"])
    monkeypatch.setattr(R, "RITZ_TERMS_CAP", 12)
    loud = srv.compute_buckling(lam, {"Lx": 6000.0, "Ly": 200.0}, loads={"Nxy": 1.0})
    assert any("기저 끝" in (w.get("message") or "") for w in loud["warnings"])
    assert loud["data"]["convergence"]["truncated"] is True


def test_combined_load_interaction_through_the_tool(iso_case):
    lam, panel = iso_case
    nxcr = srv.compute_buckling(lam, panel, loads={"Nx": 1.0})["data"]["critical"]["multiplier"]
    nscr = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0})["data"]["critical"]["multiplier"]
    d = srv.compute_buckling(lam, panel, loads={"Nx": 1.0, "Nxy": 1.0})["data"]
    lam_c = d["critical"]["multiplier"]
    assert lam_c < nxcr                                     # 전단이 섞이면 더 일찍 좌굴
    assert lam_c / nxcr + (lam_c / nscr) ** 2 == pytest.approx(1.0, abs=5e-3)
    assert d["critical"]["loads"]["Nxy"] == pytest.approx(lam_c)


def test_tool_determinism(iso_case):
    lam, panel = iso_case
    one, two = (json.dumps(srv.compute_buckling(lam, panel, loads={"Nx": 0.3, "Nxy": 1.0}),
                           sort_keys=True, ensure_ascii=False) for _ in range(2))
    assert one == two


# ── 거부 ───────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("kwargs,field", [
    ({"loads": {"Nxy": 1.0, "typo_Nx": 9.0}}, "loads"),
    ({"loads": {"Nx": 0.0, "Ny": 0.0}}, "loads"),
    ({"loads": {}}, "loads"),
    ({"loads": {"Nxy": "1"}}, "loads.Nxy"),
    ({"loads": {"Nxy": float("inf")}}, "loads.Nxy"),
    ({"loads": {"Nxy": 1.0}, "load_ratio": 0.5}, "loads"),
    ({"loads": {"Nxy": 1.0}, "applied_Nx": 10.0}, "loads"),
    ({"loads": {"Nxy": 1.0}, "boundary": "SFSS"}, "boundary"),   # 자유변 — S·C 16종은 푼다(§24·§25)
    ({"loads": {"Nx": -1.0}}, "loads"),
])
def test_refusals_are_explicit(iso_case, kwargs, field):
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, **kwargs)
    assert env["status"] == "error"
    assert env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == field


def test_load_keys_are_declared_once(iso_case):
    """허용 키가 상수에서 온다 — 도구 설명과 검증이 어긋나지 않게."""
    assert PIPE.RITZ_LOAD_KEYS == ("Nx", "Ny", "Nxy")
    desc = srv.compute_buckling.__doc__ or ""
    for k in PIPE.RITZ_LOAD_KEYS:
        assert k in desc


def test_existing_closed_form_path_is_untouched(iso_case):
    """loads 를 안 주면 예전 응답 그대로여야 한다 — 회귀 방지."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, load_ratio=0.0, applied_Nx=40.0)
    assert env["status"] in ("ok", "warning")
    d = env["data"]
    assert "N_cr" in d and "margin" in d and "method" not in d


# ── §23 FSDT — 모드별 정확해와 전단 좌굴 ─────────────────────────────────────
def _k_cpt(Dm, alpha, beta):
    return (Dm[0, 0] * alpha ** 4
            + 2.0 * (Dm[0, 1] + 2.0 * Dm[2, 2]) * alpha ** 2 * beta ** 2
            + Dm[1, 1] * beta ** 4)


@pytest.mark.parametrize("Dm", [ISO, ORT])
@pytest.mark.parametrize("mn", [(1, 1), (2, 1), (3, 2), (5, 4)])
def test_fsdt_mode_stiffness_reduces_to_cpt(Dm, mn):
    """A55·A44 → ∞ 이면 CPT 강성이다. **큰 값에서도 자리를 잃지 않아야 한다** —
    교과서 꼴 축약은 A55=1e18 에서 100% 틀렸고 이 재배열은 1e-16 이다."""
    m, n = mn
    alpha, beta = m * np.pi, n * np.pi
    cpt = _k_cpt(Dm, alpha, beta)
    # **수렴은 1/A55 차수다**(물리). 그래서 값 하나를 고정하지 않고 차수를 본다 —
    # A55 를 1000배 하면 차이가 1000배 줄어야 한다. 고차 모드는 R_s 가 커서 더 느리다.
    errs = [abs(R.fsdt_mode_stiffness(Dm, s, s, alpha, beta) - cpt) / cpt
            for s in (1e12, 1e15, 1e18)]
    # 차수는 **기계 정밀도 바닥 위에서만** 성립한다 — 1e-15 아래로 가면 더 줄 자리가 없다
    for coarse, fine in zip(errs, errs[1:]):
        if fine > 1e-15:
            assert coarse / fine > 300.0, errs
    assert errs[-1] < 1e-12                      # 끝에서는 기계 정밀도
    # 그리고 **항상 CPT 보다 작다**(횡전단은 무르게만 만든다)
    for s in (1e12, 1e15, 1e18):
        assert R.fsdt_mode_stiffness(Dm, s, s, alpha, beta) <= cpt * (1.0 + 1e-15)


def test_fsdt_mode_stiffness_matches_the_3x3_condensation():
    """정적 축약을 **직접** 풀어 맞댄다 — 재배열이 대수적으로 같은지 본다."""
    for Dm in (ISO, ORT, ANI):
        d11, d12, d22, d66 = Dm[0, 0], Dm[0, 1], Dm[1, 1], Dm[2, 2]
        for a55, a44 in ((100.0, 100.0), (60.0, 24.0), (20.0, 300.0), (5.0, 7.0)):
            for m, n in ((1, 1), (2, 1), (1, 3), (5, 4)):
                al, be = m * np.pi, n * np.pi
                k3 = np.array([
                    [a55 * al ** 2 + a44 * be ** 2, a55 * al, a44 * be],
                    [a55 * al, a55 + d11 * al ** 2 + d66 * be ** 2,
                     (d12 + d66) * al * be],
                    [a44 * be, (d12 + d66) * al * be,
                     a44 + d22 * be ** 2 + d66 * al ** 2]])
                direct = k3[0, 0] - k3[0, 1:] @ np.linalg.solve(k3[1:, 1:], k3[0, 1:])
                assert R.fsdt_mode_stiffness(Dm, a55, a44, al, be) == pytest.approx(
                    direct, rel=1e-10)


def test_fsdt_is_softer_than_cpt_and_monotone_in_shear_stiffness():
    """전단이 무를수록 강성이 낮아져야 한다 — 방향이 뒤집히면 부호를 틀린 것이다."""
    al, be = 2.0 * np.pi, np.pi
    vals = [R.fsdt_mode_stiffness(ORT, s, 0.4 * s, al, be)
            for s in (1e12, 1e4, 1e3, 300.0, 100.0, 30.0)]
    assert all(a > b for a, b in zip(vals, vals[1:])), vals
    assert vals[0] == pytest.approx(_k_cpt(ORT, al, be), rel=1e-8)   # 1/A55 수렴


def test_the_old_first_order_formula_was_non_conservative():
    """**고친 이유를 숫자로 고정한다**(§23).

    옛 `k_cpt/(1+R_s)` 는 원통 극한·등방 A55=A44 에서는 정확하지만 A55≠A44 거나 D 가
    직교이방이면 갈리고, 측정 전 구간에서 반올림 밖으로 **보수인 적이 없다**.
    """
    from app.solver.interlaminar import shear_flexibility_ratio

    def old(Dm, a55, a44, a, b, m, n):
        rs = shear_flexibility_ratio(Dm, a55, a44, a, b, m, n)
        return _k_cpt(Dm, m * np.pi / a, n * np.pi / b) / (1.0 + rs)

    # ① 원통 극한(β→0)에서는 옛 꼴도 정확하다
    exact = R.fsdt_mode_stiffness(ORT, 50.0, 50.0, 3.0 * np.pi, 1e-9)
    assert old(ORT, 50.0, 50.0, 1.0, 1e9, 3, 1) == pytest.approx(exact, rel=1e-6)
    # ② A55≠A44 + 직교이방이면 비보수다
    strong = np.array([[50.0, 0.8, 0.0], [0.8, 1.0, 0.0], [0.0, 0.0, 0.9]])
    ex = R.fsdt_mode_stiffness(strong, 20.0, 300.0, np.pi, np.pi)
    ap = old(strong, 20.0, 300.0, 1.0, 1.0, 1, 1)
    assert ap / ex > 4.0                       # 실측 5.4배
    # ③ 반올림 밖에서 보수인 적이 없다
    worst_cons = 1.0
    for Dm in (ISO, ORT, strong):
        for a55, a44 in ((1.0, 1.0), (10.0, 1.0), (1.0, 10.0), (100.0, 100.0)):
            for m in (1, 2, 5):
                for n in (1, 2, 5):
                    ex = R.fsdt_mode_stiffness(Dm, a55, a44, m * np.pi, n * np.pi)
                    ap = old(Dm, a55, a44, 1.0, 1.0, m, n)
                    worst_cons = min(worst_cons, ap / ex)
    assert worst_cons > 1.0 - 1e-9, worst_cons


def test_fsdt_ritz_matches_the_closed_form_all_mode_minimum():
    """**두 독립 경로의 교차 확인** — Ritz 고유값 풀이 vs Navier 모드 스캔.

    전단이 없으면 둘이 같은 문제를 푼다. 부호나 대각 교체가 틀리면 여기서 갈린다.
    """
    a, b = 300.0, 200.0
    big = np.array([[1000.0, 300.0, 0.0], [300.0, 1000.0, 0.0], [0.0, 0.0, 350.0]])
    for a55, a44 in ((1e9, 1e9), (200.0, 80.0), (40.0, 40.0)):
        m, n = R.term_counts(a, b, 24)
        ritz = R.critical_multiplier(big, a, b, 1.0, 0.0, 0.0, m, n,
                                     transverse_shear=(a55, a44))["positive"]["multiplier"]
        nav = NAV.buckling_ncr_fsdt(big, a, b, 0.0, a55, a44)["N_cr"]
        assert ritz == pytest.approx(nav, rel=1e-12)


def test_fsdt_lowers_shear_buckling_and_cpt_limit_is_recovered():
    big = np.array([[1000.0, 300.0, 0.0], [300.0, 1000.0, 0.0], [0.0, 0.0, 350.0]])
    a, b = 300.0, 200.0
    cpt = R.buckling_multiplier(big, a, b, 0.0, 0.0, 1.0)["positive"]["multiplier"]
    stiff = R.buckling_multiplier(big, a, b, 0.0, 0.0, 1.0,
                                  transverse_shear=(1e12, 1e12))["positive"]["multiplier"]
    soft = R.buckling_multiplier(big, a, b, 0.0, 0.0, 1.0,
                                 transverse_shear=(100.0, 40.0))["positive"]["multiplier"]
    assert stiff == pytest.approx(cpt, rel=1e-9)       # 뻣뻣하면 CPT
    assert soft < cpt                                   # 무르면 낮다


@pytest.fixture(scope="module")
def sandwich():
    core = {"type": "orthotropic_2d", "E1": 80.0, "E2": 80.0, "G12": 30.0, "nu12": 0.3,
            "G13": 40.0, "G23": 16.0}
    face = {"type": "orthotropic_2d", "E1": 70000.0, "E2": 70000.0, "G12": 26000.0,
            "nu12": 0.33, "G13": 26000.0, "G23": 26000.0}
    return {"unit_system": "SI_mm", "laminae": [
        {"material": face, "angle_deg": 0.0, "thickness": 0.5},
        {"material": core, "angle_deg": 0.0, "thickness": 10.0},
        {"material": face, "angle_deg": 0.0, "thickness": 0.5}]}


def test_tool_sandwich_shear_buckling_is_far_below_cpt(sandwich):
    """샌드위치 전단 좌굴 — CPT 만 보면 실측 13배 비보수다(코어 전단 크림핑)."""
    env = srv.compute_buckling(sandwich, {"Lx": 300.0, "Ly": 200.0}, loads={"Nxy": 1.0})
    d = env["data"]
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is True
    assert d["critical"]["multiplier"] / fs["multiplier"] > 5.0
    assert d["governing_multiplier"]["value"] == pytest.approx(fs["multiplier"])
    # 임계 모드가 고차로 옮겨간다 — 크림핑의 표식이다
    assert fs["mode"][0] > d["critical"]["mode"][0]
    msgs = " ".join(w.get("message", "") for w in env["warnings"])
    assert "횡전단 유연성을 넣으면" in msgs


def test_tool_fsdt_paths_agree_when_there_is_no_shear(sandwich):
    """같은 판을 전단 경로와 폐형해 경로로 물으면 FSDT 값이 같아야 한다."""
    panel = {"Lx": 300.0, "Ly": 200.0}
    ritz = srv.compute_buckling(sandwich, panel,
                                loads={"Nx": 1.0})["data"]["transverse_shear_fsdt"]["multiplier"]
    closed = srv.compute_buckling(sandwich, panel)["data"]["transverse_shear_fsdt"]["N_cr"]
    assert ritz == pytest.approx(closed, rel=1e-12)


_PM45 = {"unit_system": "SI_mm", "laminae": [
    {"thickness": 0.6, "angle_deg": ang,
     "material": {"type": "orthotropic_2d", "E1": 135000.0, "E2": 10000.0,
                  "G12": 5000.0, "nu12": 0.3, "G13": 400.0, "G23": 160.0}}
    for ang in (45, -45, 45)]}


def test_tool_uses_the_coupled_solve_for_angle_ply():
    """D16/D26 이 있으면 **3MN 결합 풀이**로 푼다(§23.4) — 모드별 축약이 안 된다."""
    d = srv.compute_buckling(_PM45, {"Lx": 300.0, "Ly": 200.0},
                             loads={"Nxy": 1.0})["data"]
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is True and fs["coupled"] is True
    assert fs["dof"] == 3 * fs["terms"][0] * fs["terms"][1]
    assert fs["multiplier"] < d["critical"]["multiplier"]      # 실측 1.15배
    assert "결합 풀이" in d["transverse_shear"]["note"]


def test_both_shear_signs_get_the_fsdt_correction():
    """약한 부호가 지배하는데 그쪽에 보정을 안 걸면 거꾸로다."""
    d = srv.compute_buckling(_PM45, {"Lx": 300.0, "Ly": 200.0},
                             loads={"Nxy": 1.0})["data"]
    fs = d["transverse_shear_fsdt"]
    rev_cpt = d["reversed_load_set"]["multiplier"]
    rev_fsdt = fs["multiplier_shear_reversed"]
    assert rev_fsdt < rev_cpt                                   # 보정이 걸렸다
    assert fs["multiplier_shear_reversed"] != fs["multiplier"]   # 부호가 갈린다
    # 지배값은 **네 값 중 가장 작은 것**이다
    assert d["governing_multiplier"]["value"] == pytest.approx(
        min(d["critical"]["multiplier"], rev_cpt, fs["multiplier"], rev_fsdt))


def test_coupled_assembly_matches_direct_energy_integration():
    """**D16/D26 블록의 유일한 검증 경로다** — 문헌값이 없다.

    처음에 교차 블록에 2배를 넣어 비등방 에너지가 3.5% 틀렸고 이 시험이 잡았다.
    남은 차이가 적분 오차임을 수렴 차수(격자 2배마다 4배)로 보인다.
    """
    m = n = 3
    coeff = np.cos(np.arange(3 * m * n) * 1.37) + 0.21
    k, g = R.fsdt_full_matrices(ANI, 55.0, 23.0, 1.0, 1.0, m, n, 1.3, -0.4, 0.9)
    u_mat = 0.5 * coeff @ k @ coeff
    rels = []
    for nq in (301, 601, 1201, 2401):
        u_q, _ = _fsdt_energy_quad(ANI, 55.0, 23.0, 1.0, 1.0, m, n, coeff,
                                   1.3, -0.4, 0.9, nq)
        rels.append(abs(u_mat - u_q) / abs(u_q))
    assert rels[-1] < 1e-7
    for coarse, fine in zip(rels, rels[1:]):
        assert coarse / fine == pytest.approx(4.0, rel=0.05)


@pytest.mark.parametrize("loads", [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.5, 0.2, 1.0)])
def test_coupled_solve_agrees_with_the_diagonal_method_without_twist(loads):
    """D16=D26=0 이면 두 방식이 같은 문제다 — 3MN 결합과 대각 교체가 같아야 한다."""
    nx, ny, nxy = loads
    for a55, a44 in ((200.0, 80.0), (40.0, 40.0)):
        k, g = R.fsdt_full_matrices(ORT, a55, a44, 300.0, 200.0, 10, 10, nx, ny, nxy)
        mu, _ = R._solve_pencil(k, g)
        pos = mu[R._signed_modes(mu)[0]]
        three = 1.0 / pos.max()
        diag = R.critical_multiplier(ORT, 300.0, 200.0, nx, ny, nxy, 10, 10,
                                     transverse_shear=(a55, a44))["positive"]["multiplier"]
        assert three == pytest.approx(diag, rel=1e-9)


def test_coupled_term_counts_respect_the_dof_cap():
    for a, b in ((300.0, 200.0), (5000.0, 100.0), (20000.0, 50.0)):
        coarse, fine, limited = R.fsdt_term_counts(ANI, a, b)
        assert 3 * fine[0] * fine[1] <= R.RITZ_FSDT_DOF_CAP
        assert min(fine) >= R.RITZ_FSDT_TERMS_FLOOR
        # 거친 격자는 조밀 격자에 **품긴다** — 그래야 두 값의 차이가 수렴 간격이다
        assert coarse[0] <= fine[0] and coarse[1] <= fine[1]
        assert limited is (a / b > 2.0)


# ── §24 고정단 기저 (CCCC) ───────────────────────────────────────────────────
# 문헌 좌굴계수 — 등방 4변 고정단
K_CC_UNIAXIAL = 10.07        # 정사각 1축 압축
K_CC_SHEAR_BAND = (14.5, 14.75)   # 정사각 순수 전단 (문헌 보고가 14.58~14.71 로 갈린다)
K_CC_SHEAR_STRIP = 8.98      # 무한띠 전단


def _basis_energy_quad(Dm, a, b, m_terms, n_terms, coeff, nx, ny, nxy, nq, basis):
    """일반 기저의 에너지를 직접 적분한다 — 조립과 무관한 경로.

    basis 를 (x축 기저, y축 기저) 로 주면 축마다 다른 기저다(§25).
    """
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    x = np.linspace(0.0, a, nq)
    y = np.linspace(0.0, b, nq)
    X, Y = np.meshgrid(x, y, indexing="ij")
    basis_x, basis_y = (basis, basis) if isinstance(basis, str) else basis

    def shape(m, order, length, var):
        out = np.zeros_like(var)
        for c, i, kind in R._harmonics(m, basis_x if var is X else basis_y):
            k = i * np.pi / length
            amp, got = R._derive(c, k, kind, order)
            out = out + amp * (np.cos(k * var) if got == "cos" else np.sin(k * var))
        return out

    wxx = np.zeros_like(X); wyy = np.zeros_like(X); wxy = np.zeros_like(X)
    wx = np.zeros_like(X); wy = np.zeros_like(X)
    k = 0
    for m in range(1, m_terms + 1):
        for n in range(1, n_terms + 1):
            c = coeff[k]; k += 1
            wxx += c * shape(m, 2, a, X) * shape(n, 0, b, Y)
            wyy += c * shape(m, 0, a, X) * shape(n, 2, b, Y)
            wxy += c * shape(m, 1, a, X) * shape(n, 1, b, Y)
            wx += c * shape(m, 1, a, X) * shape(n, 0, b, Y)
            wy += c * shape(m, 0, a, X) * shape(n, 1, b, Y)
    u = (d11 * wxx ** 2 + 2 * d12 * wxx * wyy + d22 * wyy ** 2
         + 4 * d16 * wxx * wxy + 4 * d26 * wyy * wxy + 4 * d66 * wxy ** 2)
    g = nx * wx ** 2 + ny * wy ** 2 + 2 * nxy * wx * wy

    def area(f):
        return np.trapezoid(np.trapezoid(f, y, axis=1), x)
    return 0.5 * area(u), 0.5 * area(g)


def test_clamped_basis_satisfies_the_boundary_conditions():
    """X_m = cos((m−1)πx/L) − cos((m+1)πx/L) 는 양단에서 w=0·w′=0 이다."""
    length = 2.3
    for m in range(1, 7):
        hs = R._harmonics(m, R.BASIS_CLAMPED)
        for x in (0.0, length):
            val = sum(c * np.cos(i * np.pi * x / length) for c, i, _ in hs)
            slope = sum(-c * (i * np.pi / length) * np.sin(i * np.pi * x / length)
                        for c, i, _ in hs)
            assert abs(val) < 1e-12, (m, x, val)
            assert abs(slope) < 1e-12, (m, x, slope)


def test_clamped_basis_alternates_symmetry():
    """**전단은 반대칭 모드가 없으면 보이지 않는다.** m 이 짝수면 반대칭이어야 한다."""
    length = 1.0
    xs = np.linspace(0.0, length, 51)

    def shape(m, x):
        return sum(c * np.cos(i * np.pi * x / length)
                   for c, i, _ in R._harmonics(m, R.BASIS_CLAMPED))
    for m in (1, 3, 5):
        assert np.allclose(shape(m, xs), shape(m, length - xs), atol=1e-12)     # 대칭
    for m in (2, 4, 6):
        assert np.allclose(shape(m, xs), -shape(m, length - xs), atol=1e-12)    # 반대칭


def test_clamped_basis_has_nonzero_shear_coupling():
    """대칭만 모은 기저(1 − cos(2mπx/L))는 ∫X′X = 0 이라 전단에 눈이 먼다 — 이 기저는 아니다."""
    ax = R._axis_matrices(6, 1.0, R.BASIS_CLAMPED)
    assert np.abs(ax[(1, 0)]).max() > 1e-6
    # 대칭만 쓰면 전단 결합이 사라진다는 것도 직접 확인한다
    sym_only = np.array([[R._pair(((1.0, 0, "cos"), (-1.0, 2 * m, "cos")),
                                  ((1.0, 0, "cos"), (-1.0, 2 * p, "cos")), 1.0, 1, 0)
                          for p in range(1, 5)] for m in range(1, 5)])
    assert np.abs(sym_only).max() < 1e-12


def test_generic_assembler_reproduces_the_sine_kernel():
    """**거울 시험** — 일반 조립을 단순지지 기저로 부르면 §22 커널과 같아야 한다.

    같은 물리를 두 곳에서 계산하므로 갈리면 여기서 걸린다.
    """
    for Dm in (ISO, ORT, ANI):
        for a, b in ((1.0, 1.0), (2.5, 1.0)):
            for loads in ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.4, 0.2, 1.0)):
                k, g = R.basis_matrices(Dm, a, b, 12, 12, *loads, R.BASIS_SIMPLE)
                mu, _ = R._solve_pencil(k, g)
                pos = mu[R._signed_modes(mu)[0]]
                ref = R.critical_multiplier(Dm, a, b, *loads, 12, 12)["positive"]
                assert 1.0 / pos.max() == pytest.approx(ref["multiplier"], rel=1e-9)


@pytest.mark.parametrize("basis", [
    R.BASIS_SIMPLE, R.BASIS_CLAMPED, R.BASIS_CLAMPED_SIMPLE, R.BASIS_SIMPLE_CLAMPED,
    (R.BASIS_CLAMPED_SIMPLE, R.BASIS_SIMPLE), (R.BASIS_SIMPLE_CLAMPED, R.BASIS_CLAMPED),
])
@pytest.mark.parametrize("Dm", [ISO, ANI])
def test_generic_assembly_matches_direct_energy_integration(basis, Dm):
    """새 기저의 에너지 블록은 문헌값이 없다 — 직접 적분이 유일한 검증이다."""
    a, b, m, n = 1.7, 0.9, 4, 4
    coeff = np.cos(np.arange(m * n) * 1.31) + 0.17
    k, g = R.basis_matrices(Dm, a, b, m, n, 1.3, -0.4, 0.9, basis)
    u_mat = 0.5 * coeff @ k @ coeff
    g_mat = 0.5 * coeff @ g @ coeff
    u_q, g_q = _basis_energy_quad(Dm, a, b, m, n, coeff, 1.3, -0.4, 0.9, 1601, basis)
    assert u_mat == pytest.approx(u_q, rel=1e-6)
    assert g_mat == pytest.approx(g_q, rel=1e-9)


def test_clamped_literature_coefficients():
    r_ax = R.clamped_multiplier(ISO, 1.0, 1.0, 1.0, 0.0, 0.0)
    assert _k_s(r_ax["positive"]["multiplier"], 1.0, 1.0) == pytest.approx(
        K_CC_UNIAXIAL, rel=2e-3)
    r_sh = R.clamped_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0)
    k_s = _k_s(r_sh["positive"]["multiplier"], 1.0, 1.0)
    assert K_CC_SHEAR_BAND[0] < k_s < K_CC_SHEAR_BAND[1], k_s
    # 등방이면 전단 두 방향이 같다
    assert abs(r_sh["negative"]["multiplier"]) == pytest.approx(
        r_sh["positive"]["multiplier"], rel=1e-10)


def test_clamped_shear_descends_toward_the_strip_limit():
    ks = [_k_s(R.clamped_multiplier(ISO, ar, 1.0, 0.0, 0.0, 1.0)["positive"]["multiplier"],
               1.0, 1.0) for ar in (1.0, 2.0, 3.0, 5.0, 8.0)]
    assert all(x > y for x, y in zip(ks, ks[1:])), ks
    assert ks[-1] == pytest.approx(K_CC_SHEAR_STRIP, rel=0.02)


def test_clamped_is_stiffer_than_simply_supported():
    for loads in ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0)):
        ss = R.buckling_multiplier(ISO, 1.0, 1.0, *loads)["positive"]["multiplier"]
        cc = R.clamped_multiplier(ISO, 1.0, 1.0, *loads)["positive"]["multiplier"]
        assert cc > ss * 1.5


# ── 도구 경로 ───────────────────────────────────────────────────────────────
def test_tool_clamped_shear_used_to_be_refused(iso_case):
    """§24 이전에는 E100 으로 거절했다 — 고정보 함수 기저가 없었기 때문이다."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="clamped")
    assert env["status"] in ("ok", "warning")
    d = env["data"]
    assert d["basis"] == "clamped_cos_difference"
    e, nu, h, b = 70000.0, 0.3, 2.0, 200.0
    d_ref = e * h ** 3 / (12 * (1 - nu ** 2))
    k_s = _k_s(d["critical"]["multiplier"], b, d_ref)
    assert K_CC_SHEAR_BAND[0] < k_s < K_CC_SHEAR_BAND[1]


def test_tool_multi_term_clamped_beats_the_single_term_path(iso_case):
    """1항 Ritz 는 상계라 비보수다 — 실측 1.066배."""
    lam, panel = iso_case
    multi = srv.compute_buckling(lam, panel, loads={"Nx": 1.0},
                                 boundary="clamped")["data"]["critical"]["multiplier"]
    one = srv.compute_buckling(lam, panel, boundary="clamped")["data"]["N_cr"]
    assert one > multi
    assert one / multi == pytest.approx(1.066, rel=0.01)
    # 1항 경고가 정확한 경로를 가리킨다
    msgs = " ".join(w.get("message", "")
                    for w in srv.compute_buckling(lam, panel, boundary="clamped")["warnings"])
    assert "다항 고정단 기저로 정확히" in msgs


@pytest.mark.parametrize("boundary", ["CS", "SFSS", "CFCF", "SSSSS", "XXXX"])
def test_tool_still_refuses_boundaries_it_cannot_solve(iso_case, boundary):
    """자유변과 형식이 틀린 코드는 여전히 거절한다 — 없는 답을 만들지 않는다.

    §25 이전에는 혼합 경계(CCSS·SSCC·CSCS)도 여기서 거절했다. 지금은 푼다.
    """
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary=boundary)
    assert env["status"] == "error"
    assert env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == "boundary"


def test_tool_clamped_fsdt_is_solved(iso_case, sandwich):
    """고정단의 FSDT 를 이제 **푼다**(§26) — 전에는 강성비를 건 지시값(exact: false)이었다.

    무른 코어 샌드위치 전단은 코어 크림핑이 지배해 경계가 거의 상관없다. 옛 지시값(CPT × 단순지지
    모드의 강성비)은 그 사실을 몰라 CCCC 에서 1.81배 비보수였다.
    """
    _, panel = iso_case
    ss = srv.compute_buckling(sandwich, panel, loads={"Nxy": 1.0})["data"]
    d = srv.compute_buckling(sandwich, panel, loads={"Nxy": 1.0}, boundary="clamped")["data"]
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is True and fs["basis"] == "integrated_legendre" and fs["mode"] is None
    assert "다항 기저" in fs["definition"]
    # 고정단은 단순지지보다 약할 수 없다 — 단순지지 정확해가 하한이다
    assert ss["transverse_shear_fsdt"]["multiplier"] <= fs["multiplier"] < d["critical"]["multiplier"]
    assert d["governing_multiplier"]["value"] == pytest.approx(fs["multiplier"])
    old = d["critical"]["multiplier"] * d["transverse_shear"]["buckling_factor"]
    assert old / fs["multiplier"] > 1.8                          # 옛 지시값의 비보수(실측 1.81배)


def test_tool_clamped_determinism(iso_case):
    lam, panel = iso_case
    one, two = (json.dumps(srv.compute_buckling(lam, panel, loads={"Nx": 0.3, "Nxy": 1.0},
                                                boundary="clamped"),
                           sort_keys=True, ensure_ascii=False) for _ in range(2))
    assert one == two


# ── §25 혼합 경계 기저 (CS·SC) ───────────────────────────────────────────────
# 등방 정사각 1축(Nx) 압축 좌굴계수 k = N_cr·b²/(π²D). 한 축이 단순지지면 그 방향이 sin 으로
# 분리되어(Lévy) **정해**가 있다 — 아래 여섯 자리는 Chebyshev 선점법으로 얻은 값이고, 문헌
# (Timoshenko & Gere)은 세 자리로 6.74·7.69·5.74 를 싣는다.
K_LEVY_SQUARE = {
    ("CC", "SS"): 6.74319,   # 하중변 둘 다 고정
    ("SS", "CC"): 7.69128,   # 비하중변 둘 다 고정
    ("CS", "SS"): 4.84715,   # 하중변 하나만 고정
    ("SS", "CS"): 5.74021,   # 비하중변 하나만 고정
}
# 종횡비에 대한 최솟값(문헌) — 비하중변 둘 다 고정 6.97(a/b=0.661), 하나만 고정 5.41(a/b=0.79)
K_UNLOADED_CLAMPED_MIN = (0.661, 6.97)
K_UNLOADED_ONE_CLAMPED_MIN = (0.79, 5.41)
_MIXED_AXES = [("CC", "SS"), ("CS", "SS"), ("SC", "SS"), ("SS", "CC"), ("SS", "CS"), ("SS", "SC")]


def _bases(pairs):
    return R.PAIR_BASIS[pairs[0]], R.PAIR_BASIS[pairs[1]]


def _levy(Dm, a, b, pairs, nx, ny):
    """단순지지인 축을 분리해 정해를 낸다 — 어느 축이 단순지지인지에 맞춰 오라클의 축을 돌린다."""
    if pairs[1] == "SS":
        return ORA.levy_min(Dm, a, b, pairs[0], nx, ny)[0]
    swapped = np.array([[Dm[1, 1], Dm[0, 1], 0.0], [Dm[0, 1], Dm[0, 0], 0.0],
                        [0.0, 0.0, Dm[2, 2]]])
    return ORA.levy_min(swapped, b, a, pairs[1], ny, nx)[0]


def _mixed_shape(basis, m, x, length, order=0):
    """기저 함수를 **식 그대로** 쓴다 — 커널의 _harmonics·_derive 를 거치지 않는 길이다."""
    lo, hi = (m - 0.5) * np.pi / length, (m + 0.5) * np.pi / length
    if basis == R.BASIS_CLAMPED_SIMPLE:      # cos(lo·x) − cos(hi·x)
        return (np.cos(lo * x) - np.cos(hi * x), -lo * np.sin(lo * x) + hi * np.sin(hi * x),
                -lo ** 2 * np.cos(lo * x) + hi ** 2 * np.cos(hi * x))[order]
    return (np.sin(lo * x) + np.sin(hi * x), lo * np.cos(lo * x) + hi * np.cos(hi * x),
            -lo ** 2 * np.sin(lo * x) - hi ** 2 * np.sin(hi * x))[order]   # sin(lo·x) + sin(hi·x)


def test_mixed_bases_satisfy_the_boundary_conditions():
    """고정 끝에서 w=0·w′=0, 단순지지 끝에서 w=0·w″=0 — **항마다** 성립한다."""
    length = 2.3
    for basis, clamped_end, simple_end in ((R.BASIS_CLAMPED_SIMPLE, 0.0, length),
                                           (R.BASIS_SIMPLE_CLAMPED, length, 0.0)):
        for m in range(1, 8):
            scale = ((m + 0.5) * np.pi / length) ** 2
            assert abs(_mixed_shape(basis, m, clamped_end, length, 0)) < 1e-12
            assert abs(_mixed_shape(basis, m, clamped_end, length, 1)) < 1e-12 * scale
            assert abs(_mixed_shape(basis, m, simple_end, length, 0)) < 1e-12
            assert abs(_mixed_shape(basis, m, simple_end, length, 2)) < 1e-12 * scale
            # 고정 끝의 곡률과 단순지지 끝의 기울기는 살아 있어야 한다 — 과구속이 아니다
            assert abs(_mixed_shape(basis, m, clamped_end, length, 2)) > 1e-3 * scale
            assert abs(_mixed_shape(basis, m, simple_end, length, 1)) > 1e-3


def test_mixed_bases_are_mirror_images_of_each_other():
    """SC_m(x) = (−1)^(m−1)·CS_m(L−x) — 두 기저는 같은 함수를 뒤집은 것이다."""
    length = 1.7
    xs = np.linspace(0.0, length, 41)
    for m in range(1, 7):
        cs = _mixed_shape(R.BASIS_CLAMPED_SIMPLE, m, length - xs, length)
        sc = _mixed_shape(R.BASIS_SIMPLE_CLAMPED, m, xs, length)
        assert np.allclose(sc, (-1.0) ** (m - 1) * cs, atol=1e-12)


@pytest.mark.parametrize("basis", [R.BASIS_CLAMPED_SIMPLE, R.BASIS_SIMPLE_CLAMPED])
def test_half_odd_integrals_match_gauss_quadrature(basis):
    """반홀수 조화의 닫힌 꼴 적분을 구적과 맞댄다 — 식을 직접 쓴 함수로, 커널 코드 없이."""
    length, terms = 1.9, 7
    xi, wq = np.polynomial.legendre.leggauss(80)
    x = 0.5 * length * (xi + 1.0)
    vals = {d: np.array([_mixed_shape(basis, m, x, length, d) for m in range(1, terms + 1)])
            for d in (0, 1, 2)}
    ax = R._axis_matrices(terms, length, basis)
    for (dl, dr), mat in ax.items():
        quad = (vals[dl] * wq) @ vals[dr].T * (0.5 * length)
        assert np.allclose(mat, quad, rtol=1e-11, atol=1e-11 * np.abs(quad).max()), (dl, dr)


def test_levy_oracle_reproduces_the_literature():
    """오라클부터 문헌에 건다 — 커널을 맞대기 전에 기준이 맞는지 본다."""
    for pairs, k_ref in K_LEVY_SQUARE.items():
        assert _levy(ISO, 1.0, 1.0, pairs, 1.0, 0.0) / np.pi ** 2 == pytest.approx(k_ref, rel=2e-6)
    for pair, (ar, k_min) in (("CC", K_UNLOADED_CLAMPED_MIN), ("CS", K_UNLOADED_ONE_CLAMPED_MIN)):
        ks = [_levy(ISO, r, 1.0, ("SS", pair), 1.0, 0.0) / np.pi ** 2
              for r in (ar - 0.08, ar, ar + 0.08)]
        assert ks[1] == pytest.approx(k_min, rel=2e-3)
        assert ks[1] < ks[0] and ks[1] < ks[2]          # 그 종횡비가 정말 골짜기다
    # 단순지지로 부르면 Navier 정해 4 가 나온다 — 선점법 자체의 정밀도다
    assert ORA.levy_min(ISO, 1.0, 1.0, "SS", 1.0, 0.0)[0] / np.pi ** 2 == pytest.approx(4.0, rel=1e-7)


def test_mixed_literature_coefficients():
    """등방 정사각 압축 — Ritz 는 상계라 정해 **위**에 있고, 그 차가 5e-4 안이다(실측 최대 2.4e-4)."""
    for pairs, k_ref in K_LEVY_SQUARE.items():
        r = R.basis_multiplier(ISO, 1.0, 1.0, 1.0, 0.0, 0.0, _bases(pairs))
        k = _k_s(r["positive"]["multiplier"], 1.0, 1.0)
        assert 0.0 <= k / k_ref - 1.0 < 5e-4, (pairs, k)
        assert r["converged"] and r["negative"] is None      # 압축만이면 뒤집은 쪽은 인장이다
    for pair, (ar, k_min) in (("CC", K_UNLOADED_CLAMPED_MIN), ("CS", K_UNLOADED_ONE_CLAMPED_MIN)):
        r = R.basis_multiplier(ISO, ar, 1.0, 1.0, 0.0, 0.0, _bases(("SS", pair)))
        assert _k_s(r["positive"]["multiplier"], 1.0, 1.0) == pytest.approx(k_min, rel=2e-3)


@pytest.mark.parametrize("pairs", _MIXED_AXES)
@pytest.mark.parametrize("Dm", [ISO, ORT])
def test_one_simply_supported_axis_matches_the_levy_solution(pairs, Dm):
    """한 축이 단순지지인 여섯 경계 × 종횡비 × 2축 하중 — 정해와 5e-4 안, 언제나 위쪽이다."""
    for a, b in ((1.0, 1.0), (1.7, 1.0), (1.0, 2.2)):
        for nx, ny in ((1.0, 0.0), (0.0, 1.0), (1.0, 0.5)):
            r = R.basis_multiplier(Dm, a, b, nx, ny, 0.0, _bases(pairs))
            err = r["positive"]["multiplier"] / _levy(Dm, a, b, pairs, nx, ny) - 1.0
            # 아래쪽 여유 1e-7 은 선점법 오라클 자신의 정밀도다
            assert -1e-7 < err < 5e-4, (pairs, a, b, nx, ny, err)


def test_half_turn_leaves_the_plate_unchanged():
    """판을 180° 돌리면 두 방향의 변 쌍이 **함께** 뒤집히고 D16·D26·Nxy 는 그대로다 — 같은 판이다.

    그래서 'CSSS' 와 'SCSS' 는 어떤 강성·하중에서도 같은 값이고, S·C 16종은 서로 다른 판
    **10개**다. 처음에는 "전단과 D16/D26 이 있으면 CSSS 와 SCSS 가 다른 문제" 라고 적었는데
    틀렸다 — 한 축 거울상(부호가 뒤집힌다)만 보고 두 축 거울상(회전)을 놓쳤다. 이 시험의
    전신이 그 말을 반증했다.
    """
    flip = {"CS": "SC", "SC": "CS", "SS": "SS", "CC": "CC"}
    vals = {}
    for px in flip:
        for py in flip:
            r = R.basis_multiplier(ANI, 1.3, 1.0, 0.4, 0.2, 1.0, _bases((px, py)))
            vals[(px, py)] = (r["positive"]["multiplier"], r["negative"]["multiplier"])
    for (px, py), v in vals.items():
        assert vals[(flip[px], flip[py])] == pytest.approx(v, rel=1e-10), (px, py)
    assert len({round(v[0], 6) for v in vals.values()}) == 10
    # 축마다 따로 접으면(1항 경로의 normalize_boundary) 9개가 된다 — 갈라야 할 둘을 합친다
    assert vals[("CS", "CS")][0] != pytest.approx(vals[("CS", "SC")][0], rel=1e-2)


@pytest.mark.parametrize("pairs", [("CS", "SS"), ("CS", "CC"), ("SS", "CS"), ("CS", "CS")])
def test_mirror_image_flips_shear_and_twist(pairs):
    """**변의 순서를 접으면 안 되는 까닭** — 한 축 거울상은 Nxy·D16·D26 의 부호를 뒤집는다.

    x → a−x 로 뒤집으면 w,x 와 w,xy 의 부호가 바뀐다. 그래서 x변 쌍을 뒤집은 문제는
    D16·D26·Nxy 의 부호를 함께 뒤집은 문제와 **같은 값**이다. 부호를 뒤집지 않았을 때 다른
    값이 되는 것은 **두 방향 모두 한쪽만 고정**일 때뿐이다 — 한 방향이 대칭이면 그 축을
    마저 뒤집어도 경계가 그대로라 180° 회전(같은 판)이 된다.
    """
    flip = {"CS": "SC", "SC": "CS", "SS": "SS", "CC": "CC"}
    mirrored = (flip[pairs[0]], pairs[1])
    d_flip = ANI * np.array([[1.0, 1.0, -1.0], [1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]])
    here = R.basis_multiplier(ANI, 1.3, 1.0, 0.4, 0.2, 1.0, _bases(pairs))
    there = R.basis_multiplier(d_flip, 1.3, 1.0, 0.4, 0.2, -1.0, _bases(mirrored))
    for key in ("positive", "negative"):
        assert there[key]["multiplier"] == pytest.approx(here[key]["multiplier"], rel=1e-10)
    plain = R.basis_multiplier(ANI, 1.3, 1.0, 0.4, 0.2, 1.0, _bases(mirrored))
    ratio = plain["positive"]["multiplier"] / here["positive"]["multiplier"]
    if all(p in ("CS", "SC") for p in pairs):
        # 부호를 함께 뒤집지 않으면 다른 판이다 — 접었다면 이 차이가 사라졌을 것이다
        assert abs(ratio - 1.0) > 1e-2
    else:
        assert ratio == pytest.approx(1.0, rel=1e-10)


def test_skew_boundary_splits_the_shear_sign_without_twist():
    """두 방향 모두 한쪽만 고정이면 D16/D26 없이도 전단 방향에 따라 값이 갈린다.

    한 방향이라도 대칭(SS·CC)이면 그 축 거울상이 경계를 그대로 두고 Nxy 만 뒤집으므로 두
    방향이 같다. 둘 다 비대칭이면 그런 거울상이 없다 — 등방 정사각 실측 11.72 와 11.90.
    """
    for pairs in (("CS", "SS"), ("CC", "CS"), ("SC", "CC")):
        r = R.basis_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0, _bases(pairs))
        assert abs(r["negative"]["multiplier"]) == pytest.approx(r["positive"]["multiplier"],
                                                                 rel=1e-10)
    skew = R.basis_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0, _bases(("CS", "CS")))
    k_pos = _k_s(skew["positive"]["multiplier"], 1.0, 1.0)
    k_neg = _k_s(abs(skew["negative"]["multiplier"]), 1.0, 1.0)
    assert k_pos == pytest.approx(11.72, rel=1e-3) and k_neg == pytest.approx(11.90, rel=1e-3)
    # 한 축만 뒤집은 경계는 두 값이 자리를 바꾼다
    other = R.basis_multiplier(ISO, 1.0, 1.0, 0.0, 0.0, 1.0, _bases(("CS", "SC")))
    assert other["positive"]["multiplier"] == pytest.approx(abs(skew["negative"]["multiplier"]),
                                                            rel=1e-10)
    assert abs(other["negative"]["multiplier"]) == pytest.approx(skew["positive"]["multiplier"],
                                                                 rel=1e-10)


@pytest.mark.parametrize("pairs", [("CS", "SS"), ("SS", "SC"), ("CC", "CS"), ("CS", "CS"),
                                   ("CS", "SC"), ("SC", "CC"), ("CC", "SS")])
@pytest.mark.parametrize("name,Dm,tol", [("iso", ISO, 1e-3), ("ort", ORT, 1e-3),
                                         ("ani", ANI, 1e-2)])
def test_shear_and_twist_match_an_independent_polynomial_basis(pairs, name, Dm, tol):
    """전단·비등방에는 정해가 없다 — **다른 기저**(다항식)의 Ritz 와 맞댄다.

    둘 다 상계인데 다항식 쪽이 훨씬 빨리 수렴하므로 커널은 언제나 그 위에 있어야 한다.
    실측 — 등방·직교이방은 6.5e-4 안이다. **D16/D26 이 크고 단순지지 변이 있으면 0.3~0.8%
    남는다**: 삼각 기저가 단순지지 변에서 w″=0 까지 강제해 자연 경계조건(M_n=0)과 어긋나고
    1/N 로만 수렴하기 때문이다. 그 경우 커널이 '수렴하지 않았다' 고 스스로 말하는지도 본다.
    """
    for a, b in ((1.0, 1.0), (1.5, 1.0)):
        for loads in ((0.0, 0.0, 1.0), (0.5, 0.2, 1.0)):
            r = R.basis_multiplier(Dm, a, b, *loads, _bases(pairs))
            ref = ORA.poly_ritz(Dm, a, b, pairs, *loads, n=16)
            signs = [("positive", ref[0])] + ([("negative", ref[1])] if loads[:2] == (0.0, 0.0)
                                              else [])
            for key, ref_value in signs:
                err = r[key]["multiplier"] / ref_value - 1.0
                assert 0.0 < err < tol, (name, pairs, a, loads, key, err)
                # 큰 오차는 조용히 지나가지 않는다
                assert err < 2e-3 or not r["converged"], (name, pairs, a, loads, key, err)


def test_ordered_boundary_keeps_the_edge_order():
    """다항 경로는 변의 순서를 지킨다 — 1항 경로의 normalize_boundary 는 축마다 'SC' 를 'CS' 로 접는다.

    축마다 따로 접으면 CSCS 와 CSSC 가 한 판이 된다. 전단이나 D16/D26 이 있으면 둘은 다른 판이다.
    """
    assert NAV.normalize_boundary("CSSC") == NAV.normalize_boundary("CSCS")
    assert NAV.ordered_boundary("CSSC") != NAV.ordered_boundary("CSCS")
    assert NAV.ordered_boundary("SCSS") == ("SC", "SS")
    assert NAV.normalize_boundary("SCSS") == ("CS", "SS")
    assert NAV.ordered_boundary("cssc") == ("CS", "SC")
    assert NAV.ordered_boundary("simply_supported") == ("SS", "SS")
    assert NAV.ordered_boundary("clamped") == ("CC", "CC")
    # 받아들이는 문자열 집합은 두 함수가 같다
    for code in ("SSSS", "CCCC", "CSSC", "SCCS", "XX", "CS", "SSSSS", "SSSF", "CFCF", 5, None):
        assert (NAV.ordered_boundary(code) is None) == (NAV.normalize_boundary(code) is None)
    assert set(R.PAIR_BASIS) == set(NAV.EDGE_PAIRS)


# ── §25 도구 경로 ────────────────────────────────────────────────────────────
ALL_SC_BOUNDARIES = ["".join(p) for p in __import__("itertools").product("SC", repeat=4)]


@pytest.mark.parametrize("boundary,edges", [
    ("CCSS", ("clamped", "clamped", "simply_supported", "simply_supported")),
    ("SSCC", ("simply_supported", "simply_supported", "clamped", "clamped")),
    ("CSCS", ("clamped", "simply_supported", "clamped", "simply_supported")),
    ("SCSS", ("simply_supported", "clamped", "simply_supported", "simply_supported")),
])
def test_tool_mixed_boundaries_used_to_be_refused(iso_case, boundary, edges):
    """§25 이전에는 E100 으로 거절했다 — 한쪽만 고정인 변의 기저가 없었기 때문이다."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary=boundary)
    assert env["status"] in ("ok", "warning")
    d = env["data"]
    assert d["method"] == "ritz_multi_term" and d["basis"] == "mixed_per_axis"
    assert d["boundary"] == boundary
    assert tuple(d["boundary_edges"][e] for e in ("x=0", "x=Lx", "y=0", "y=Ly")) == edges
    names = {"SS": "sine", "CC": "cos_difference",
             "CS": "half_odd_cos_difference", "SC": "half_odd_sin_sum"}
    assert d["basis_axes"] == {"x": names[boundary[:2]], "y": names[boundary[2:]]}
    assert any(boundary in a for a in env["assumptions"])
    # 단순지지보다 강하고 4변 고정보다 약하다
    ss = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0})["data"]["critical"]["multiplier"]
    cc = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0},
                              boundary="CCCC")["data"]["critical"]["multiplier"]
    assert ss < d["critical"]["multiplier"] < cc


def test_tool_every_s_c_boundary_is_solved(iso_case):
    """S·C 16종이 모두 풀리고, 구속을 한 변 더할 때마다 값이 내려가지 않는다."""
    lam, panel = iso_case
    mult = {}
    for boundary in ALL_SC_BOUNDARIES:
        env = srv.compute_buckling(lam, panel, loads={"Nx": 0.5, "Nxy": 1.0}, boundary=boundary)
        assert env["status"] in ("ok", "warning"), boundary
        mult[boundary] = env["data"]["governing_multiplier"]["value"]
    for boundary, value in mult.items():
        for i, edge in enumerate(boundary):
            if edge == "S":
                stiffer = boundary[:i] + "C" + boundary[i + 1:]
                assert mult[stiffer] > value * (1.0 - 2e-3), (boundary, stiffer)


def test_tool_mixed_matches_the_levy_solution(iso_case):
    """도구 경로까지 단위를 지나서도 정해가 나온다 — 비하중변 고정 k=7.6913."""
    lam, panel = iso_case
    e, nu, h, b = 70000.0, 0.3, 2.0, 200.0
    d_ref = e * h ** 3 / (12 * (1 - nu ** 2))
    for boundary, pairs in (("SSCC", ("SS", "CC")), ("CCSS", ("CC", "SS")),
                            ("CSSS", ("CS", "SS")), ("SSSC", ("SS", "CS"))):
        d = srv.compute_buckling(lam, panel, loads={"Nx": 1.0}, boundary=boundary)["data"]
        k = _k_s(d["critical"]["multiplier"], b, d_ref)
        assert 0.0 <= k / K_LEVY_SQUARE[pairs] - 1.0 < 5e-4, (boundary, k)


def test_tool_reads_the_four_letters_in_edge_order(iso_case):
    """'CSCS' 와 'CSSC' 는 다른 판이다 — y 방향 고정 변이 반대쪽이라 전단 두 방향이 자리를 바꾼다."""
    lam, panel = iso_case
    one = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="CSCS")["data"]
    two = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="CSSC")["data"]
    assert one["boundary_edges"]["y=0"] == "clamped" and two["boundary_edges"]["y=0"] != "clamped"
    assert one["critical"]["multiplier"] != pytest.approx(two["critical"]["multiplier"], rel=5e-3)
    assert one["critical"]["multiplier"] == pytest.approx(
        two["reversed_load_set"]["multiplier"], rel=1e-9)
    assert two["critical"]["multiplier"] == pytest.approx(
        one["reversed_load_set"]["multiplier"], rel=1e-9)
    # 한 방향만 한쪽 고정이면 뒤집어도 같은 판이다(180° 회전) — 전단이 있어도 값이 같다
    c, s = (srv.compute_buckling(lam, panel, loads={"Nx": 0.3, "Nxy": 1.0},
                                 boundary=code)["data"] for code in ("CSSS", "SCSS"))
    assert c["critical"]["multiplier"] == pytest.approx(s["critical"]["multiplier"], rel=1e-12)
    assert c["boundary_edges"] != s["boundary_edges"]
    # 1항 경로는 접는다 — 압축만이고 D16=D26=0 이라 거울상이 같은 값이기 때문이다
    a = srv.compute_buckling(lam, panel, boundary="CSCS")["data"]
    b = srv.compute_buckling(lam, panel, boundary="SCSC")["data"]
    assert a["N_cr"] == b["N_cr"] and a["boundary_pairs"] == b["boundary_pairs"]


def test_tool_skew_boundary_names_itself_in_the_sign_warning(iso_case, monkeypatch):
    """전단 방향 경고의 까닭이 맞는지 — 등방에는 D16/D26 이 없으니 그 탓으로 돌리면 틀린 말이다.

    비대칭 경계만으로 갈리는 폭은 실측 최대 1.03배(등방 정사각 1.0155)라 경고 문턱 1.05 를
    넘지 않는다. 문턱을 낮춰 경고를 끌어내고 문장을 본다.
    """
    lam, panel = iso_case
    quiet = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="CSCS")
    assert not any("갈린다" in w.get("message", "") for w in quiet["warnings"])
    d = quiet["data"]
    spread = d["reversed_load_set"]["multiplier"] / d["critical"]["multiplier"]
    assert spread == pytest.approx(1.0155, abs=5e-4)
    assert d["governing_multiplier"]["value"] <= d["critical"]["multiplier"]
    monkeypatch.setattr(PIPE, "RITZ_SIGN_SPREAD_WARN", 1.01)
    loud = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="CSCS")
    msg = next(w["message"] for w in loud["warnings"] if "갈린다" in w.get("message", ""))
    assert "한쪽 변만 고정인 비대칭 경계" in msg and "D16/D26" not in msg


def test_single_term_errors_quoted_in_the_warning(iso_case):
    """1항 경로 W130 이 싣는 숫자를 실측에 묶는다 — 문장만 고치고 값이 낡는 일을 막는다.

    이전 문장은 "SSCC +11.6%(7.78 vs 6.97)" 였다. 6.97 은 **종횡비에 대한 최솟값**(a/b=0.661)
    이고 7.78 은 정사각 값이라 서로 다른 판을 견준 것이다. 정사각 정해는 7.6913 이고 오차는
    +1.1% 다. "혼합 경계일수록 오차가 크다" 도 규칙이 아니다 — 가장 큰 것은 CSCC 다.
    """
    lam, panel = iso_case
    e, nu, h, b = 70000.0, 0.3, 2.0, 200.0
    d_ref = e * h ** 3 / (12 * (1 - nu ** 2))
    over = {}
    for boundary in ALL_SC_BOUNDARIES:
        one = srv.compute_buckling(lam, panel, boundary=boundary)["data"]["N_cr"]
        truth = ORA.poly_ritz(ISO, 1.0, 1.0, (boundary[:2], boundary[2:]), 1.0, 0.0, 0.0)[0]
        over[boundary] = _k_s(one, b, d_ref) / (truth / np.pi ** 2) - 1.0
    assert over["SSSS"] == pytest.approx(0.0, abs=1e-9)
    assert over["CCCC"] == pytest.approx(0.066, abs=5e-4)
    assert over["CSCC"] == pytest.approx(0.112, abs=5e-4)
    assert over["SSCC"] == pytest.approx(0.011, abs=5e-4)
    mixed = {k: v for k, v in over.items() if k != "SSSS"}
    assert min(mixed.values()) == pytest.approx(0.006, abs=5e-4)
    assert max(mixed, key=mixed.get) in ("CSCC", "SCCC")
    assert all(v > 0.0 for v in mixed.values())                # 1항은 언제나 상계다
    msg = " ".join(w.get("message", "")
                   for w in srv.compute_buckling(lam, panel, boundary="SSCC")["warnings"])
    for quoted in ("CCCC +6.6%", "CSCC +11.2%", "SSCC +1.1%", "+0.6%~+11.2%"):
        assert quoted in msg, quoted


def test_tool_mixed_determinism(iso_case):
    lam, panel = iso_case
    one, two = (json.dumps(srv.compute_buckling(lam, panel, loads={"Nx": 0.3, "Nxy": 1.0},
                                                boundary="CSSC"),
                           sort_keys=True, ensure_ascii=False) for _ in range(2))
    assert one == two


# ── 하중 크기 불변 — 고유값 0 판정은 스펙트럼에 상대적이다 (§22.11) ────────────
_SCALES = (1e-15, 1e-6, 1.0, 1e6, 1e15)
_SCALED = {
    "sine": lambda Dm, loads: R.buckling_multiplier(Dm, 1.5, 1.0, *loads),
    "mixed": lambda Dm, loads: R.basis_multiplier(
        Dm, 1.5, 1.0, *loads, (R.BASIS_CLAMPED_SIMPLE, R.BASIS_CLAMPED)),
}


def test_zero_threshold_is_relative_to_the_spectrum():
    mu = np.array([-3.0, -2.0e-11, -1.0e-12, 0.0, 2.0e-12, 4.0e-9, 5.0])
    for s in (1e-20, 1.0, 1e20):
        pos, neg = R._signed_modes(s * mu)
        assert pos.tolist() == [False, False, False, False, False, True, True]
        assert neg.tolist() == [True, False, False, False, False, False, False]
    pos, neg = R._signed_modes(np.zeros(5))
    assert not pos.any() and not neg.any()


@pytest.mark.parametrize("kind", sorted(_SCALED))
@pytest.mark.parametrize("Dm,loads", [(ISO, (0.0, 0.0, 1.0)), (ORT, (1.0, 0.5, 0.0)),
                                      (ANI, (0.4, 0.2, 1.0)), (ANI, (-1.0, 0.0, 0.6))])
def test_multiplier_scales_inversely_with_the_load(kind, Dm, loads):
    """하중을 s 배 하면 배수는 1/s 배다 — λ·s 도, 모드도, 가지가 있고 없음도 그대로다.

    바닥이 절대값(|μ| > 1e-13)이던 때에는 그렇지 않았다. μ 가 하중에 비례하므로 하중이 작으면
    참 고유값이 바닥 아래로 내려가 가지가 통째로 사라졌다.
    """
    solve = _SCALED[kind]
    ref = solve(Dm, loads)
    assert ref["positive"] is not None
    for s in _SCALES:
        got = solve(Dm, tuple(s * v for v in loads))
        assert got["converged"] == ref["converged"]
        for key in ("positive", "negative"):
            assert (got[key] is None) == (ref[key] is None), (s, key)
            if ref[key] is None:
                continue
            assert got[key]["multiplier"] * s == pytest.approx(ref[key]["multiplier"], rel=1e-9)
            assert got[key]["mode"] == ref[key]["mode"], (s, key)


@pytest.mark.parametrize("s", _SCALES)
def test_one_sided_loads_keep_one_branch_at_any_scale(s):
    """전부 압축이면 뒤집은 가지가 없고 전부 인장이면 주어진 가지가 없다 — 크기와 무관하다."""
    comp = R.buckling_multiplier(ORT, 1.5, 1.0, s, 0.5 * s, 0.0)
    tens = R.buckling_multiplier(ORT, 1.5, 1.0, -s, -0.5 * s, 0.0)
    assert comp["positive"] is not None and comp["negative"] is None
    assert tens["positive"] is None and tens["negative"] is not None
    assert -tens["negative"]["multiplier"] == pytest.approx(comp["positive"]["multiplier"],
                                                            rel=1e-12)


def test_coupled_fsdt_ignores_its_null_space_at_any_load_scale():
    """3MN 결합 풀이에는 **구조적 영공간**이 있다 — 하중은 처짐에만 일을 하므로 회전 2MN 개의
    고유값은 0 이고, 수치로는 max|μ| 의 1e-16 배쯤 되는 잡음이다(실측 최대 8.0e-16).

    절대 바닥은 하중이 크면 그 잡음을 고유값으로 받았다 — 좌굴할 수 없는 **순수 인장** 1e6 에서
    배수 3.0e12 를 "수렴 간격 24%" 와 함께 냈다. 어느 크기에서도 None 이어야 한다.
    """
    a55, a44 = 1.0e3 * ANI[0, 0], 0.8e3 * ANI[0, 0]
    ref = R.fsdt_coupled_multiplier(ANI, a55, a44, 4.0, 1.0, 1.0, 0.0, 0.3)
    for s in _SCALES:
        got = R.fsdt_coupled_multiplier(ANI, a55, a44, 4.0, 1.0, s, 0.0, 0.3 * s)
        assert got["multiplier"] * s == pytest.approx(ref["multiplier"], rel=1e-9)
        assert got["mode"] == ref["mode"]
        assert got["convergence_gap"] == pytest.approx(ref["convergence_gap"], rel=1e-6)
        assert R.fsdt_coupled_multiplier(ANI, a55, a44, 4.0, 1.0, -s, 0.0, 0.0) is None, s


@pytest.mark.parametrize("s", [1e-15, 1e-12, 1e12])
def test_tool_shear_buckling_does_not_depend_on_the_load_magnitude(iso_case, s):
    """`Nxy = 1e-12` 에서 "이 하중 집합에서는 좌굴 고유값이 없습니다"(E100) 가 나왔다 — 거짓이다.

    배수는 하중에 반비례할 뿐이고, 판은 전단을 얼마로 적든 같은 판이다.
    """
    lam, panel = iso_case
    ref = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0})["data"]
    env = srv.compute_buckling(lam, panel, loads={"Nxy": s})
    assert env["status"] == "ok", env["errors"]
    d = env["data"]
    assert d["critical"]["multiplier"] * s == pytest.approx(ref["critical"]["multiplier"],
                                                            rel=1e-9)
    assert d["reversed_load_set"]["multiplier"] * s == pytest.approx(
        ref["reversed_load_set"]["multiplier"], rel=1e-9)
    assert d["critical"]["mode"] == ref["critical"]["mode"]
    assert d["convergence"]["converged"] is True


@pytest.mark.parametrize("s", [1e-12, 1e9])
def test_tool_coupled_fsdt_does_not_depend_on_the_load_magnitude(s):
    """3MN 결합 풀이도 같은 바닥을 쓴다 — `Nxy = 1e-12` 에서는 이 호출이 통째로 E100 이었다."""
    panel = {"Lx": 300.0, "Ly": 200.0}
    ref = srv.compute_buckling(_PM45, panel, loads={"Nxy": 1.0})["data"]["transverse_shear_fsdt"]
    fs = srv.compute_buckling(_PM45, panel, loads={"Nxy": s})["data"]["transverse_shear_fsdt"]
    assert fs["exact"] is True and fs["coupled"] is True
    assert fs["multiplier"] * s == pytest.approx(ref["multiplier"], rel=1e-9)
    assert fs["multiplier_shear_reversed"] * s == pytest.approx(
        ref["multiplier_shear_reversed"], rel=1e-9)
    assert fs["convergence_gap"] == pytest.approx(ref["convergence_gap"], rel=1e-6)



# ── 인장이 섞인 하중 — 거친 격자가 한 부호를 담지 못한다 (§22.10) ─────────────────
# 압축에 전단을 조금 섞으면 **뒤집은 가지는 인장이 지배하는 다른 하중 경우**다. 인장은 주름을
# 짧게 만들어, 조밀 격자[18,18]에는 그 고유값이 있는데 거친 격자[12,12]에는 없는 띠가 생긴다
# (정사각 판에서 전단이 압축의 6~9%). 두 격자의 차를 재던 자리가 `None["multiplier"]` 로 죽었다.
_UD = {"type": "orthotropic_2d", "E1": 150000.0, "E2": 5000.0, "G12": 2500.0, "nu12": 0.3,
       "G13": 2500.0, "G23": 1700.0, "alpha1": -0.5e-6, "alpha2": 30e-6,
       "strength": {"Xt": 2000.0, "Xc": 1200.0, "Yt": 50.0, "Yc": 200.0, "S": 80.0}}


def _ud(angle):
    return {"unit_system": "SI_mm",
            "laminae": [{"thickness": 2.0, "angle_deg": angle, "material": _UD}]}


def _w130(env, field, mark):
    return [w for w in env["warnings"]
            if w["code"] == "W130" and w["field"] == field and mark in w["message"]]


_LOST_KERNELS = {
    "sine": (lambda *loads: R.buckling_multiplier(ISO, 1.0, 1.0, *loads), 0.07),
    "clamped": (lambda *loads: R.basis_multiplier(ISO, 1.0, 1.0, *loads, R.BASIS_CLAMPED), 0.08),
    "mixed": (lambda *loads: R.basis_multiplier(
        ISO, 1.0, 1.0, *loads, (R.BASIS_CLAMPED_SIMPLE, R.BASIS_SIMPLE_CLAMPED)), 0.08),
}


@pytest.mark.parametrize("kind", sorted(_LOST_KERNELS))
def test_a_branch_only_the_fine_grid_holds_is_reported_not_crashed(kind):
    solve, s = _LOST_KERNELS[kind]
    r = solve(1.0, 0.0, s)
    pos, neg = r["positive"], r["negative"]
    # 주어진 가지(압축 지배)는 두 격자가 다 담고 수렴했다
    assert pos["multiplier_coarse"] is not None and pos["convergence_gap"] < 1e-3
    # 뒤집은 가지(인장 지배)는 조밀 격자만 담는다 — 잴 수 없는 간격을 0 으로 두지 않는다
    assert neg["multiplier"] < 0.0 and neg["multiplier_coarse"] is None
    assert neg["convergence_gap"] == 1.0
    # 꼭대기는 두 가지 중 나쁜 쪽이다
    assert r["convergence_gap"] == 1.0 and r["converged"] is False
    # 하중을 통째로 뒤집으면 두 가지가 자리만 바꾼다 — 주어진 부호가 못 담긴 쪽이 된다
    t = solve(-1.0, 0.0, -s)
    assert t["positive"]["multiplier"] == pytest.approx(-neg["multiplier"], rel=1e-9)
    assert t["positive"]["multiplier_coarse"] is None
    assert t["positive"]["convergence_gap"] == 1.0
    assert t["negative"]["convergence_gap"] == pytest.approx(pos["convergence_gap"], rel=1e-6)


def test_a_branch_no_grid_holds_is_still_absent():
    """전단이 더 작으면 조밀 격자에도 없다 — 그 가지는 전과 같이 None 이다."""
    r = R.buckling_multiplier(ISO, 1.0, 1.0, 1.0, 0.0, 0.05)
    assert r["negative"] is None
    assert r["converged"] is True and r["convergence_gap"] == r["positive"]["convergence_gap"]


def test_measured_gap_may_exceed_the_unmeasurable_mark():
    """1.0 은 "못 쟀다" 는 표지이지 상한이 아니다 — 거친 격자가 겨우 담으면 간격은 더 크다.

    그래서 구별은 `multiplier_coarse is None` 으로 한다.
    """
    neg = R.buckling_multiplier(ISO, 1.0, 1.0, 1.0, 0.0, 0.10)["negative"]
    assert neg["multiplier_coarse"] is not None
    assert neg["convergence_gap"] == pytest.approx(3.274, rel=1e-3)


def test_coupled_fsdt_follows_the_same_convention():
    a55, a44 = 1.0e3 * ANI[0, 0], 0.8e3 * ANI[0, 0]
    assert R.fsdt_coupled_multiplier(ANI, a55, a44, 1.0, 1.0, -1.0, 0.0, 0.05) is None
    lost = R.fsdt_coupled_multiplier(ANI, a55, a44, 1.0, 1.0, -1.0, 0.0, 0.07)
    assert lost["multiplier_coarse"] is None
    assert lost["convergence_gap"] == 1.0 and lost["converged"] is False
    # 같은 w 격자의 고전 판이론 값보다 클 수 없다 — 전단 유연성은 강성을 낮출 뿐이다
    cpt = R.buckling_multiplier(ANI, 1.0, 1.0, -1.0, 0.0, 0.07)["positive"]
    assert cpt["multiplier_coarse"] is None
    assert 0.0 < lost["multiplier"] < cpt["multiplier"]
    held = R.fsdt_coupled_multiplier(ANI, a55, a44, 1.0, 1.0, -1.0, 0.0, 0.12)
    assert held["multiplier_coarse"] is not None and held["convergence_gap"] != 1.0


@pytest.mark.parametrize("boundary,panel,pct", [
    ("SSSS", {"Lx": 200.0, "Ly": 200.0}, 7.0), ("SSSS", {"Lx": 200.0, "Ly": 200.0}, 9.0),
    ("CCCC", {"Lx": 200.0, "Ly": 200.0}, 6.0), ("CSCS", {"Lx": 200.0, "Ly": 200.0}, 8.0),
    # 띠는 판 모양을 따라 옮겨 간다 — 하중 방향으로 길면 3%, 가로로 길면 20%
    ("SSSS", {"Lx": 500.0, "Ly": 200.0}, 3.0), ("SSSS", {"Lx": 200.0, "Ly": 500.0}, 20.0)])
def test_tool_answers_compression_with_a_little_shear(iso_case, boundary, panel, pct):
    """이 물음들은 전부 E501 "내부 오류" 였다 — 압축에 전단을 조금 섞은, 가장 흔한 조합이다."""
    lam, _ = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nx": 100.0, "Nxy": pct}, boundary=boundary)
    assert env["data"] is not None, env["errors"]
    d = env["data"]
    # 물은 값은 수렴했다 — 뒤집은 가지의 사정이 그것을 가리지 않는다
    assert d["convergence"]["converged"] is True and d["convergence"]["gap"] < 1e-3
    assert not [w for w in env["warnings"] if w["field"] == "convergence.gap"]
    # 못 잰 것은 못 쟀다고, 그 값의 자리에 적는다
    assert d["reversed_load_set"]["convergence_gap"] == 1.0
    assert len(_w130(env, "reversed_load_set.convergence_gap", "담지 못했다")) == 1
    json.dumps(env, allow_nan=False)


def test_tool_convergence_speaks_for_the_reported_branch(iso_case):
    """압축 + 전단 10% — 1e-7 로 수렴한 값에 "327% 움직인다, 수렴하지 않았다" 가 붙었다.

    그 327% 는 묻지도 않은 반대 가지(인장 + 반전 전단)의 것이었다.
    """
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nx": 100.0, "Nxy": 10.0})
    d = env["data"]
    assert d["convergence"]["converged"] is True and d["convergence"]["gap"] < 1e-6
    assert not [w for w in env["warnings"] if w["field"] == "convergence.gap"]
    assert d["reversed_load_set"]["convergence_gap"] == pytest.approx(3.274, rel=1e-3)
    (w,) = _w130(env, "reversed_load_set.convergence_gap", "움직인다")
    assert "327.42%" in w["message"]
    # 전단이 더 작아 반대 가지가 아예 없으면 경고도 없다
    quiet = srv.compute_buckling(lam, panel, loads={"Nx": 100.0, "Nxy": 5.0})
    assert quiet["status"] == "ok" and quiet["data"]["reversed_load_set"] is None


def test_tool_says_so_when_the_asked_branch_is_the_unverified_one(iso_case):
    """인장 + 전단 7% — 이번에는 **물은 값**이 조밀 격자에만 있다. 같은 수를 두 방향에서 본다."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nx": -100.0, "Nxy": 7.0})
    assert env["data"] is not None, env["errors"]              # E501 이었다
    d = env["data"]
    assert d["convergence"]["gap"] == 1.0 and d["convergence"]["converged"] is False
    assert len(_w130(env, "convergence.gap", "담지 못했다")) == 1
    assert len(_w130(env, "shear_sign_reversed.convergence_gap", "담지 못했다")) == 1
    mirror = srv.compute_buckling(lam, panel, loads={"Nx": 100.0, "Nxy": -7.0})["data"]
    assert d["critical"]["multiplier"] == pytest.approx(
        mirror["reversed_load_set"]["multiplier"], rel=1e-9)
    assert d["reversed_load_set"]["convergence_gap"] == pytest.approx(
        mirror["convergence"]["gap"], rel=1e-6)


def test_tool_coupled_fsdt_block_reports_its_own_branch():
    """비등방(D16≠0) — 결합 FSDT 블록도 주어진 부호의 간격을 싣고, 못 쟀으면 1.0 이다."""
    panel = {"Lx": 2000.0, "Ly": 2000.0}
    lost = srv.compute_buckling(_ud(30.0), panel, loads={"Nx": -300.0, "Nxy": 21.0})
    assert lost["data"] is not None, lost["errors"]            # E501 이었다
    fs = lost["data"]["transverse_shear_fsdt"]
    assert fs["coupled"] is True and fs["converged"] is False and fs["convergence_gap"] == 1.0
    assert len(_w130(lost, "convergence.gap", "담지 못했다")) == 1
    json.dumps(lost, allow_nan=False)
    held = srv.compute_buckling(_ud(30.0), panel, loads={"Nx": -300.0, "Nxy": 30.0})
    d = held["data"]
    assert d["transverse_shear_fsdt"]["convergence_gap"] > 1.0     # 잰 값이다(실측 3.39)
    assert len(_w130(held, "convergence.gap", "움직인다")) == 1
    # 뒤집은 전단 부호의 값도 제 간격으로 말한다 — 전에는 이 값의 비수렴을 알리지 않았다
    assert d["shear_sign_reversed"]["convergence_gap"] > 1.0
    assert len(_w130(held, "shear_sign_reversed.convergence_gap", "움직인다")) == 1


@pytest.mark.parametrize("pct", [7.0, 10.0])
def test_strength_gate_answers_compression_with_a_little_shear(pct):
    """강도 도구의 좌굴 관문도 같은 커널을 쓴다 — 7% 는 E501 이었고 10% 는 수렴한 값에
    "330.83% 움직인다" 를 붙였다."""
    env = srv.recover_ply_stresses(_ud(0.0), loads={"N": [-100.0, 0.0, pct]},
                                   panel={"Lx": 200.0, "Ly": 200.0})
    assert env["data"] is not None, env["errors"]
    blk = env["data"]["governing_mode"]["buckling"]
    assert blk["converged"] is True and blk["convergence_gap"] < 1e-5
    assert blk["transverse_shear_fsdt"]["converged"] is True
    assert not _w130(env, "governing_mode.buckling", "움직인다")
    assert not _w130(env, "governing_mode.buckling", "담지 못했다")


def test_strength_gate_flags_both_signs_when_the_coarse_grid_misses_them():
    env = srv.recover_ply_stresses(_ud(30.0), loads={"N": [300.0, 0.0, 21.0]},
                                   panel={"Lx": 2000.0, "Ly": 2000.0})
    assert env["data"] is not None, env["errors"]              # E501 이었다
    blk = env["data"]["governing_mode"]["buckling"]
    assert blk["converged"] is False and blk["convergence_gap"] == 1.0
    lost = [w["message"] for w in _w130(env, "governing_mode.buckling", "담지 못했다")]
    # 주어진 부호 · 뒤집은 부호 · 여유로 쓰는 FSDT 값(§23.6) — 셋 다 거친 격자가 못 담았다
    assert len(lost) == 3
    assert any("]가 multiplier 의" in m for m in lost)
    assert any("]가 multiplier_shear_reversed 의" in m for m in lost)
    assert any("]가 transverse_shear_fsdt.multiplier 의" in m for m in lost)
    moving = srv.recover_ply_stresses(_ud(30.0), loads={"N": [300.0, 0.0, 30.0]},
                                      panel={"Lx": 2000.0, "Ly": 2000.0})
    marks = [w["message"] for w in _w130(moving, "governing_mode.buckling", "움직인다")]
    assert len(marks) == 3
    assert any("multiplier_shear_reversed 는" in m for m in marks)
    assert any("transverse_shear_fsdt.multiplier 은" in m for m in marks)


def test_thermal_restrained_buckling_answers_when_the_reversed_branch_is_lost():
    """열 구속 반력 좌굴 — 이 호출은 E501 이었다. 블록은 주어진 부호의 간격을 싣는다."""
    env = srv.compute_thermal_response(_ud(30.0), delta_T=50.0,
                                       panel={"Lx": 1600.0, "Ly": 200.0})
    assert env["data"] is not None, env["errors"]
    ws = env["data"]["restrained_buckling"]["with_shear"]
    assert 0.0 < ws["multiplier"] < 1.0
    assert 0.0 < ws["convergence_gap"] < 1.0e-2


# ── 기저가 담지 못한 것을 "좌굴 없음" 으로 읽지 않는다 (§22.10 둘째) ──────────────────
def _compression_only(cx, cy, cxy):
    """압축 양수 하중에서 인장 주방향을 걷어 낸다 — 고유분해로 따로 구한다(코드의 닫힌 꼴과 독립)."""
    w, v = np.linalg.eigh(np.array([[cx, cxy], [cxy, cy]]))
    e = v[:, 1]
    return tuple(w[1] * np.array([e[0] * e[0], e[1] * e[1], e[0] * e[1]]))


@pytest.mark.parametrize("Dm", [ISO, ANI], ids=["iso", "ani"])
@pytest.mark.parametrize("loads", [(-1.0, 0.0, 0.1), (-1.0, 0.0, 0.3), (-1.0, -0.2, 0.5),
                                   (0.3, -1.0, 0.4)])
def test_compression_only_part_bounds_the_multiplier_from_below(Dm, loads):
    """인장은 기하 강성 `∫∇wᵀN∇w` 를 깎을 뿐이다 — 같은 기저에서 주압축만 건 배수가 하한이다.

    관문이 "좌굴은 지배할 수 없다" 고 조용히 있는 근거가 이 부등식 하나다.
    """
    comp = _compression_only(*loads)
    for solve in (lambda *ld: R.buckling_multiplier(Dm, 1.5, 1.0, *ld),
                  lambda *ld: R.basis_multiplier(Dm, 1.5, 1.0, *ld, R.BASIS_CLAMPED)):
        full, low = solve(*loads)["positive"], solve(*comp)["positive"]
        assert full is not None and low is not None
        assert low["multiplier"] <= full["multiplier"] * (1.0 + 1e-12)


def test_tension_dominated_load_is_not_called_unbuckleable():
    """인장 300 + 전단 15 — "전부 인장이면 좌굴하지 않습니다" 라고 답했지만 판은 좌굴한다.

    기저[18,18]가 짧은 주름을 담지 못했을 뿐이다 — [36,36] 격자에는 고유값이 있다.
    """
    panel = {"Lx": 2000.0, "Ly": 2000.0}
    env = srv.compute_buckling(_ud(30.0), panel, loads={"Nx": -300.0, "Nxy": 15.0})
    (err,) = env["errors"]
    assert err["code"] == "E100"
    assert "압축 주방향이 있지만" in err["message"] and "[18, 18]" in err["message"]
    assert "좌굴하지 않는다는 뜻이 아니다" in err["message"]
    assert "402배" in err["message"] and "1/28" in err["message"]
    assert "전부 인장이면" not in err["message"]
    d = np.array(srv.compute_abd_matrix(_ud(30.0))["data"]["abd"]["D"]) * 1e-3
    big = R.critical_multiplier(d, 2.0, 2.0, -300e3, 0.0, 15e3, 36, 36)["positive"]
    assert big["multiplier"] == pytest.approx(65.13, rel=1e-3)
    # 주압축이 없으면 전처럼 — 2축 인장, 그리고 주값이 정확히 0 인 인장 + 전단
    for loads in ({"Nx": -300.0, "Ny": -10.0}, {"Nx": -1.0, "Ny": -1.0, "Nxy": 1.0}):
        (err,) = srv.compute_buckling(_ud(30.0), panel, loads=loads)["errors"]
        assert "전부 인장이면 좌굴하지 않습니다" in err["message"], loads


_THIN_QI = {"unit_system": "SI_mm", "laminae": [
    {"thickness": 0.02, "angle_deg": float(a), "material": _UD}
    for a in (45, -45, 0, 90, 90, 0, -45, 45)]}


def test_strength_gate_no_longer_drops_buckling_in_silence():
    """막처럼 얇은 판(0.16 mm, 2000×2000)에 인장 300 + 전단 18 — 관문이 **말없이** 좌굴을 뺐다.

    큰 격자의 참 배수는 0.0335 라 강도 여유 0.239 보다 7배 작다. 좌굴이 지배하는 판이었다.
    """
    env = srv.recover_ply_stresses(_THIN_QI, loads={"N": [300.0, 0.0, 18.0]},
                                   panel={"Lx": 2000.0, "Ly": 2000.0})
    assert env["data"].get("governing_mode") is None
    (w,) = _w130(env, "governing_mode", "좌굴 판정에서 빠져 있다")
    floor = float(re.search(r"주압축만 걸면 ([0-9.e+-]+) 배", w["message"]).group(1))
    margin = float(re.search(r"강도 여유 ([0-9.e+-]+) 배", w["message"]).group(1))
    # 하한의 값 — 고유분해로 따로 구한 주압축만의 고전 판 배수와 같다(얇은 판이라 FSDT 차이는 작다)
    d = np.array(srv.compute_abd_matrix(_THIN_QI)["data"]["abd"]["D"]) * 1e-3
    comp = _compression_only(-300e3, 0.0, -18e3)
    assert floor == pytest.approx(
        R.buckling_multiplier(d, 2.0, 2.0, *comp)["positive"]["multiplier"], rel=1e-2)
    truth = R.critical_multiplier(d, 2.0, 2.0, -300e3, 0.0, -18e3, 36, 36)["positive"]
    assert floor <= truth["multiplier"] < margin              # 하한이 맞고, 좌굴이 지배한다
    assert truth["multiplier"] == pytest.approx(0.03347, rel=1e-3)


def test_strength_gate_stays_quiet_when_the_bound_clears_strength():
    """침묵 시험 — 흔한 무해한 하중(인장 100 + 전단 5)은 하한만으로 강도가 지배함이 증명된다."""
    env = srv.recover_ply_stresses(_ud(0.0), loads={"N": [100.0, 0.0, 5.0]},
                                   panel={"Lx": 200.0, "Ly": 200.0})
    assert env["status"] == "ok" and not env["warnings"]
    assert env["data"].get("governing_mode") is None


def test_full_reversal_is_a_sign_candidate_only_for_pure_shear(iso_case, monkeypatch):
    """축 하중이 섞이면 하중 전체를 뒤집은 것은 압축↔인장이 바뀐 **다른 하중 경우**다.

    뒤집은 전단 부호의 고유값을 기저가 담지 못한 경우를 꾸민다(실제로는 두 부호의 문턱이
    1e-8 안에서 같아 거의 닿지 않는다). 전에는 그때 전체 반전을 부호 후보로 넣어 **등방 판에**
    "전단 방향에 따라 임계값이 756배 갈린다(D16/D26 굽힘-비틀림 커플링)" 고 했다.
    """
    lam, panel = iso_case
    real = R.buckling_multiplier

    def flip_unheld(Dm, a, b, nx, ny, nxy, transverse_shear=None):
        r = real(Dm, a, b, nx, ny, nxy, transverse_shear=transverse_shear)
        if nxy < 0.0 and transverse_shear is None:
            r = {**r, "positive": None}
        return r

    monkeypatch.setattr(R, "buckling_multiplier", flip_unheld)
    env = srv.compute_buckling(lam, panel, loads={"Nx": 100.0, "Nxy": 20.0})
    d = env["data"]
    assert d["reversed_load_set"] is not None and "shear_sign_reversed" not in d
    assert not [w for w in env["warnings"] if "방향에 따라" in w["message"]]
    assert d["governing_multiplier"]["value"] <= d["critical"]["multiplier"]


# ── 반올림 크기의 D16 은 결합 FSDT 를 고르지 않는다 (§23.4) ──────────────────────
_CROSS = {"unit_system": "SI_mm", "laminae": [
    {"thickness": 0.5, "angle_deg": a, "material": _UD} for a in (0.0, 90.0, 90.0, 0.0)]}


def test_ninety_degree_plies_leave_roundoff_coupling():
    """90° 층은 cos·sin 반올림으로 D16·D26 이 **정확히 0 이 아니다** — 문턱이 필요한 까닭 그 자체다."""
    for lam in (_ud(90.0), _CROSS):
        d = np.array(srv.compute_abd_matrix(lam)["data"]["abd"]["D"])
        assert d[1, 2] != 0.0
        assert NAV.bend_twist_significance(d) < 1e-15 < PIPE.RITZ_TWIST_REL_FLOOR


@pytest.mark.parametrize("lam", [_ud(90.0), _CROSS], ids=["ud90", "0/90/90/0"])
def test_roundoff_coupling_takes_the_exact_diagonal_fsdt_path(lam):
    d = srv.compute_buckling(lam, {"Lx": 200.0, "Ly": 500.0}, loads={"Nx": 1.0, "Nxy": 0.5})["data"]
    assert d["transverse_shear_fsdt"]["coupled"] is False
    assert "정확히" in d["transverse_shear"]["note"] and "3MN" not in d["transverse_shear"]["note"]
    gate = srv.recover_ply_stresses(lam, loads={"N": [-1.0, 0.0, 0.5]},
                                    panel={"Lx": 200.0, "Ly": 500.0})["data"]["governing_mode"]
    assert gate["buckling"]["transverse_shear_fsdt"]["coupled"] is False


def test_a_real_small_coupling_still_takes_the_coupled_path():
    """문턱은 반올림만 걸러야 한다 — 0.1° 어긋난 층은 그 비가 9.1e-3 으로 진짜 커플링이다."""
    d = srv.compute_buckling(_ud(89.9), {"Lx": 200.0, "Ly": 500.0}, loads={"Nxy": 1.0})["data"]
    assert d["transverse_shear_fsdt"]["coupled"] is True


@pytest.mark.parametrize("loads", [{"Nx": 1.0}, {"Nxy": 1.0}])
def test_long_ninety_degree_plate_matches_its_mirror(loads):
    """90° 판 7200×200 은 0° 판 200×7200 의 거울상이다 — 같은 답이어야 한다.

    반올림 D16 이 결합 경로를 고르던 때에는 그 풀이의 자유도 상한(2400)에 걸려 FSDT 배수가
    12%(압축)·6%(전단) 높았고, 고전 값보다도 커서 지배값이 고전 값으로 올라갔다(비보수).
    """
    a = srv.compute_buckling(_ud(90.0), {"Lx": 7200.0, "Ly": 200.0}, loads=loads)["data"]
    mirror = {"Ny": loads.get("Nx", 0.0), "Nxy": loads.get("Nxy", 0.0)}
    b = srv.compute_buckling(_ud(0.0), {"Lx": 200.0, "Ly": 7200.0}, loads=mirror)["data"]
    fa, fb = a["transverse_shear_fsdt"], b["transverse_shear_fsdt"]
    assert fa["multiplier"] == pytest.approx(fb["multiplier"], rel=1e-12)
    assert fa["converged"] is True and fa["multiplier"] <= a["critical"]["multiplier"]
    assert a["governing_multiplier"]["value"] == pytest.approx(
        b["governing_multiplier"]["value"], rel=1e-12)


# ── 항수 규칙 — 유효 종횡비 × 긴 변 구속 (§22.9) ─────────────────────────────────
# 기하 종횡비만 보던 규칙은 반파가 촘촘한 긴 판에서 지배 모드를 놓쳤다. 놓친 Ritz 값은 상계라
# 높게(비보수) 나오고, 두 격자가 긴 방향 항수를 같이 쓰면 수렴 간격도 그것을 보지 못했다.
ORT3 = np.array([[1.0, 0.3, 0.0], [0.3, 30.0, 0.0], [0.0, 0.0, 0.5]])     # D22/D11 = 30


def _navier_ss_nx(Dm, a, b, mmax=400):
    """직교이방 4변 단순지지 1축 압축의 닫힌 해 — 반파 m 에 대한 최소(n = 1)."""
    al = np.arange(1, mmax + 1) * np.pi / a
    be = np.pi / b
    return float(np.min((Dm[0, 0] * al ** 4 + 2 * (Dm[0, 1] + 2 * Dm[2, 2]) * al ** 2 * be ** 2
                         + Dm[1, 1] * be ** 4) / al ** 2))


def test_long_orthotropic_plate_finds_the_closed_form():
    """D22/D11 = 30 · a/b = 16 — 반파가 37개다. 옛 규칙의 23항으로는 189.34(+41.5%)였다."""
    r = R.buckling_multiplier(ORT3, 16.0, 1.0, 1.0, 0.0, 0.0)
    assert r["positive"]["multiplier"] == pytest.approx(_navier_ss_nx(ORT3, 16.0, 1.0), rel=1e-9)
    assert r["positive"]["multiplier"] == pytest.approx(133.808055, rel=1e-8)
    assert r["terms"] == [79, 18] and r["terms_coarse"] == [53, 12]


@pytest.mark.parametrize("a", [16.0, 24.0])
def test_long_plate_with_clamped_long_edges_finds_the_levy_solution(a):
    """긴 변이 고정이면 반파가 1.5배 더 들어간다 — 옛 규칙은 +185% · +193% 였다(비보수)."""
    swapped = np.array([[ORT3[1, 1], ORT3[0, 1], 0.0], [ORT3[0, 1], ORT3[0, 0], 0.0],
                        [0.0, 0.0, ORT3[2, 2]]])
    exact, n_waves = ORA.levy_min(swapped, 1.0, a, "CC", 0.0, 1.0, nmax=100)
    assert n_waves > 50                                       # 정말로 촘촘한 판이다
    r = R.basis_multiplier(ORT3, a, 1.0, 1.0, 0.0, 0.0, (R.BASIS_SIMPLE, R.BASIS_CLAMPED))
    got = r["positive"]["multiplier"]
    assert exact <= got <= exact * (1.0 + 2.0e-4)             # Ritz 는 상계다
    assert r["positive"]["mode_at_basis_edge"] is False


def test_term_counts_follow_the_effective_aspect_ratio_and_edge_restraint():
    assert R.term_counts(16.0, 1.0, R.RITZ_TERMS_BASE, ORT3) == (53, 12)
    assert R.term_counts(16.0, 1.0, R.RITZ_PROBE_BASE, ORT3) == (79, 18)
    clamped = (R.BASIS_SIMPLE, R.BASIS_CLAMPED)               # 긴 변(y 쌍)이 고정
    assert R.term_counts(24.0, 1.0, R.RITZ_TERMS_BASE, ISO, clamped) == (51, 12)
    assert R.term_counts(24.0, 1.0, R.RITZ_PROBE_BASE, ISO, clamped) == (76, 18)
    # 짧은 변의 구속은 긴 방향 반파장을 바꾸지 않는다
    assert R.term_counts(24.0, 1.0, R.RITZ_TERMS_BASE, ISO, (R.BASIS_CLAMPED, R.BASIS_SIMPLE)) \
        == R.term_counts(24.0, 1.0, R.RITZ_TERMS_BASE, ISO)


@pytest.mark.parametrize("Dm", [ISO, ORT, ORT3, ANI], ids=["iso", "ort", "ort3", "ani"])
def test_term_counts_never_drop_below_the_geometric_rule(Dm):
    """고친 기저가 고치기 전 기저를 품는다 — 그래서 값은 내려가기만 한다(Ritz 상계)."""
    for a, b in ((1.0, 1.0), (3.0, 1.0), (1.0, 7.0), (16.0, 1.0), (1.0, 40.0), (500.0, 1.0)):
        for base in (R.RITZ_TERMS_BASE, R.RITZ_PROBE_BASE):
            old = R.term_counts(a, b, base)
            for basis in (None, (R.BASIS_CLAMPED, R.BASIS_CLAMPED_SIMPLE)):
                new = R.term_counts(a, b, base, Dm, basis)
                assert new[0] >= old[0] and new[1] >= old[1], (a, b, base, basis)


def test_fine_grid_is_finer_in_the_long_direction_too():
    """두 격자가 긴 방향 항수를 같이 쓰면 그 방향의 비수렴이 간격에 보이지 않는다."""
    m_c, n_c = R.term_counts(20.0, 1.0, R.RITZ_TERMS_BASE)
    m_f, n_f = R.term_counts(20.0, 1.0, R.RITZ_PROBE_BASE)
    assert (m_c, n_c) == (28, 12) and (m_f, n_f) == (42, 18)


def test_coupled_grid_keeps_the_long_direction_when_the_cap_bites():
    """자유도 상한이 걸리면 긴 방향은 지배 모드를 담을 만큼 남긴다 — 두 변을 같은 비율로 줄이던
    규칙은 [75/−75/75] a/b = 36 압축에서 +18% 였다."""
    for a in (24.0, 36.0, 64.0, 100.0):
        coarse, fine, limited = R.fsdt_term_counts(ANI, a, 1.0)
        assert limited is True and 3 * fine[0] * fine[1] <= R.RITZ_FSDT_DOF_CAP
        need = min(R.RITZ_TERMS_CAP, int(np.ceil(R.RITZ_FSDT_TERMS_PER_AR * a
                                                   * (ANI[1, 1] / ANI[0, 0]) ** 0.25)))
        assert fine[0] >= min(need, R.term_counts(a, 1.0, R.RITZ_PROBE_BASE, ANI)[0])
        assert coarse[0] <= fine[0] and coarse[1] < fine[1]


# ── FSDT 블록의 표지를 경고로 올린다 (§23) ───────────────────────────────────────
# 지배값은 대개 FSDT 값인데 그 비수렴 · 기저 끝 · 자유도 상한이 값 옆에만 있었다.
def test_fsdt_non_convergence_is_warned_even_when_the_classical_value_converged(sandwich):
    """무른 코어 — 고전 값은 수렴했는데 지배값인 FSDT 가 1.9% 움직였다. 말이 없었다."""
    env = srv.compute_buckling(sandwich, {"Lx": 1600.0, "Ly": 200.0}, loads={"Nxy": 1.0})
    d = env["data"]
    fs = d["transverse_shear_fsdt"]
    assert d["convergence"]["converged"] is True and fs["converged"] is False
    assert d["governing_multiplier"]["value"] == pytest.approx(fs["multiplier"])
    assert not [w for w in env["warnings"] if w["field"] == "convergence.gap"]
    given = _w130(env, "transverse_shear_fsdt", "transverse_shear_fsdt.multiplier 은")
    assert len(given) == 1 and f"{100 * fs['convergence_gap']:.2f}%" in given[0]["message"]
    # 뒤집은 부호의 FSDT 값도 제 간격을 싣고 말한다 — 전에는 값만 있었다
    assert fs["convergence_gap_shear_reversed"] > 1e-3
    assert len(_w130(env, "transverse_shear_fsdt",
                     "transverse_shear_fsdt.multiplier_shear_reversed 은")) == 1


def test_fsdt_mode_at_the_basis_edge_is_warned(sandwich):
    """무른 코어는 반파가 고전 판보다 짧다 — 항수 규칙은 고전 판의 반파만 본다."""
    env = srv.compute_buckling(sandwich, {"Lx": 200.0, "Ly": 1600.0}, loads={"Ny": 1.0})
    assert len(_w130(env, "transverse_shear_fsdt", "기저 끝")) == 1
    assert not _w130(env, "critical.mode", "기저 끝")             # 고전 값은 끝에 닿지 않았다


def test_coupled_fsdt_truncation_is_warned():
    env = srv.compute_buckling(_PM45, {"Lx": 200.0, "Ly": 4800.0}, loads={"Ny": 1.0})
    fs = env["data"]["transverse_shear_fsdt"]
    assert fs["coupled"] is True and fs["truncated"] is True
    assert 3 * fs["terms"][0] * fs["terms"][1] <= R.RITZ_FSDT_DOF_CAP
    assert len(_w130(env, "transverse_shear_fsdt", "자유도 상한")) == 1


def test_diagonal_fsdt_block_says_it_was_not_truncated(sandwich):
    fs = srv.compute_buckling(sandwich, {"Lx": 300.0, "Ly": 200.0},
                              loads={"Nx": 1.0})["data"]["transverse_shear_fsdt"]
    assert fs["truncated"] is False and "convergence_gap_shear_reversed" not in fs


def test_gate_and_thermal_blocks_warn_about_their_fsdt_value():
    """관문과 열 구속은 FSDT 값을 그대로 여유로 쓴다 — 그 값의 비수렴도 말한다."""
    panel = {"Lx": 500.0, "Ly": 200.0}
    gate = srv.recover_ply_stresses(_ud(30.0), loads={"N": [-1.0, 0.0, 0.5]}, panel=panel)
    assert gate["data"]["governing_mode"]["buckling"]["transverse_shear_fsdt"]["converged"] is False
    assert len(_w130(gate, "governing_mode.buckling", "transverse_shear_fsdt.multiplier 은")) == 1
    therm = srv.compute_thermal_response(_ud(30.0), delta_T=50.0, panel=panel)
    assert len(_w130(therm, "restrained_buckling.buckling",
                     "transverse_shear_fsdt.multiplier 은")) == 1


# ── 고정·혼합 경계의 FSDT — 다항(적분 Legendre) Mindlin p-Ritz (§26) ───────────────
from app.solver import plate_mindlin as MIND  # noqa: E402
from numpy.polynomial import legendre as _LG  # noqa: E402


def _mindlin_energy_by_quadrature(Dm, a55, a44, a, b, pairs, p, q, coeff, loads, nq=24):
    """커널의 Gram 닫힌 식 · 크로네커 순서 · 블록 배치를 거치지 않는 길 — 기저를 구적점에서
    직접 계산해 에너지 밀도를 적분한다. 교차 블록의 미분 차수를 한 번 틀린 적이 있다(D16 항)."""
    xi, wq = _LG.leggauss(nq)

    def axis(rows, length):
        val = np.array([_LG.legval(xi, r) for r in rows])
        der = np.array([_LG.legval(xi, _LG.legder(r)) for r in rows]) * (2.0 / length)
        return val, der

    spaces = {"w": (MIND._axis_space(p, pairs[0], False), MIND._axis_space(q, pairs[1], False)),
              "fx": (MIND._axis_space(p, pairs[0], True), MIND._axis_space(q, pairs[1], False)),
              "fy": (MIND._axis_space(p, pairs[0], False), MIND._axis_space(q, pairs[1], True))}
    fields, start = {}, 0
    for name in ("w", "fx", "fy"):
        (vx, dx), (vy, dy) = axis(spaces[name][0], a), axis(spaces[name][1], b)
        c = coeff[start:start + vx.shape[0] * vy.shape[0]].reshape(vx.shape[0], vy.shape[0])
        start += c.size
        fields[name] = (vx.T @ c @ vy, dx.T @ c @ vy, vx.T @ c @ dy)    # 값 · ∂x · ∂y
    w, fx, fy = fields["w"], fields["fx"], fields["fy"]
    kap = np.stack([fx[1], fy[2], fx[2] + fy[1]])
    dens = (np.einsum("i...,ij,j...->...", kap, Dm, kap)
            + a55 * (w[1] + fx[0]) ** 2 + a44 * (w[2] + fy[0]) ** 2)
    nx, ny, nxy = loads
    geo = nx * w[1] ** 2 + ny * w[2] ** 2 + 2.0 * nxy * w[1] * w[2]
    jac = np.outer(wq, wq) * (a / 2.0) * (b / 2.0)
    return float(np.sum(dens * jac)), float(np.sum(geo * jac))


@pytest.mark.parametrize("pairs", [("CS", "SC"), ("CC", "SS"), ("SS", "CC")])
def test_mindlin_matrices_match_energy_integration(pairs):
    k, g = MIND.matrices(ANI, 30.0, 20.0, 1.3, 0.8, pairs, 1.0, 0.4, 0.7, 6, 5)
    rng = np.random.default_rng(7)
    for _ in range(3):
        c = rng.standard_normal(k.shape[0])
        u, v = _mindlin_energy_by_quadrature(ANI, 30.0, 20.0, 1.3, 0.8, pairs, 6, 5, c,
                                             (1.0, 0.4, 0.7))
        assert c @ k @ c == pytest.approx(u, rel=1e-11)
        assert c @ g @ c == pytest.approx(v, rel=1e-11)


def _levy_mindlin(Dm, a55, a44, a, b, pairs, nx, ny, nmax=8):
    if pairs[1] == "SS":
        return min(ORA.levy_mindlin(Dm, a55, a44, a, b, pairs[0], n, nx, ny)
                   for n in range(1, nmax + 1))
    swapped = np.array([[Dm[1, 1], Dm[0, 1], 0.0], [Dm[0, 1], Dm[0, 0], 0.0],
                        [0.0, 0.0, Dm[2, 2]]])
    return min(ORA.levy_mindlin(swapped, a44, a55, b, a, pairs[1], n, ny, nx)
               for n in range(1, nmax + 1))


@pytest.mark.parametrize("pairs", [("CC", "SS"), ("CS", "SS"), ("SS", "CC"), ("SS", "SC")])
@pytest.mark.parametrize("Dm,S", [(ISO, 50.0), (ORT, 20.0)], ids=["iso", "ort"])
@pytest.mark.parametrize("loads", [(1.0, 0.0), (0.0, 1.0), (1.0, 0.5)])
def test_mindlin_finds_the_strong_form_levy_solution(Dm, S, pairs, loads):
    """한 축이 단순지지면 회전 두 장까지 강형 상미분 방정식으로 풀린다(독립 오라클)."""
    a55, a44 = S * Dm[0, 0], 0.6 * S * Dm[0, 0]
    exact = _levy_mindlin(Dm, a55, a44, 1.5, 1.0, pairs, *loads)
    got = MIND.fsdt_multiplier(Dm, a55, a44, 1.5, 1.0, *loads, 0.0, pairs)["positive"]
    assert exact * (1.0 - 1e-9) <= got["multiplier"] <= exact * (1.0 + 1e-5)   # 상계
    assert got["convergence_gap"] < 1e-3


def test_levy_mindlin_oracle_reproduces_the_exact_simply_supported_fsdt():
    """오라클부터 묶는다 — 단순지지는 §23 의 모드별 정확해가 있다."""
    a55, a44 = 50.0 * ORT[0, 0], 30.0 * ORT[0, 0]
    exact = R.buckling_multiplier(ORT, 1.5, 1.0, 1.0, 0.3, 0.0,
                                  transverse_shear=(a55, a44))["positive"]["multiplier"]
    assert _levy_mindlin(ORT, a55, a44, 1.5, 1.0, ("SS", "SS"), 1.0, 0.3) == pytest.approx(
        exact, rel=1e-9)


@pytest.mark.parametrize("pairs", [("CC", "CC"), ("CS", "SC"), ("SC", "SS")])
@pytest.mark.parametrize("loads", [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.3, 0.5)])
def test_mindlin_thin_limit_is_the_classical_plate(pairs, loads):
    """전단 강성이 아주 크면 다항 CPT 오라클로 간다 — D16·D26 이 있는 판으로 본다.

    남는 차이는 기저 크기다(커널 차수 14 대 오라클 16 — 실측 최대 1.7e-4).
    """
    got = MIND.fsdt_multiplier(ANI, 1e8 * ANI[0, 0], 0.8e8 * ANI[0, 0], 1.5, 1.0, *loads,
                               pairs)["positive"]["multiplier"]
    assert got == pytest.approx(ORA.poly_ritz(ANI, 1.5, 1.0, pairs, *loads, n=16)[0], rel=2e-4)


def test_mindlin_reproduces_the_simply_supported_exact_fsdt():
    for S in (10.0, 1e3):
        got = MIND.fsdt_multiplier(ISO, S, 0.8 * S, 1.5, 1.0, 1.0, 0.0, 0.0, ("SS", "SS"))
        exact = R.buckling_multiplier(ISO, 1.5, 1.0, 1.0, 0.0, 0.0, transverse_shear=(S, 0.8 * S))
        assert got["positive"]["multiplier"] == pytest.approx(
            exact["positive"]["multiplier"], rel=1e-8)


@pytest.mark.parametrize("pairs,symmetric", [(("SS", "CC"), True), (("CC", "CS"), True),
                                             (("CS", "CS"), False)])
def test_mindlin_shear_sign_matters_only_when_both_pairs_are_one_sided(pairs, symmetric):
    """변 쌍 하나라도 대칭이면 그 축 거울상이 같은 판이라 Nxy 부호가 답을 바꾸지 않는다 —
    도구는 그때 뒤집은 부호를 다시 풀지 않는다."""
    p = MIND.fsdt_multiplier(ISO, 50.0, 40.0, 1.5, 1.0, 1.0, 0.2, 0.6, pairs)["positive"]
    m = MIND.fsdt_multiplier(ISO, 50.0, 40.0, 1.5, 1.0, 1.0, 0.2, -0.6, pairs)["positive"]
    if symmetric:
        assert m["multiplier"] == pytest.approx(p["multiplier"], rel=1e-12)
    else:
        assert abs(m["multiplier"] / p["multiplier"] - 1.0) > 1e-2


def test_mindlin_degrees_respect_the_dof_cap_and_nest():
    for a, pairs in ((1.0, ("CC", "CC")), (8.0, ("CS", "CS")), (36.0, ("SS", "CC"))):
        coarse, fine, limited = MIND.degrees(ISO, a, 1.0, pairs)
        sx, sy = pairs[0].count("S"), pairs[1].count("S")
        assert fine[0] * fine[1] + (fine[0] + sx) * fine[1] + fine[0] * (fine[1] + sy) \
            <= MIND.MINDLIN_DOF_CAP
        assert coarse[0] < fine[0] and coarse[1] < fine[1]       # 거친 공간이 조밀 공간에 품긴다
        assert limited is (a > 20.0)


def test_tool_mixed_boundary_fsdt_solves_both_shear_signs(sandwich):
    """두 방향 모두 한쪽 변만 고정이면 Nxy 부호가 답을 바꾼다 — 뒤집은 부호를 따로 푼다."""
    d = srv.compute_buckling(sandwich, {"Lx": 300.0, "Ly": 200.0}, loads={"Nxy": 1.0},
                             boundary="CSCS")["data"]
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is True and fs["basis"] == "integrated_legendre"
    assert "convergence_gap_shear_reversed" in fs
    cands = [d["critical"]["multiplier"], fs["multiplier"], fs["multiplier_shear_reversed"]]
    if d.get("reversed_load_set"):
        cands.append(d["reversed_load_set"]["multiplier"])
    assert d["governing_multiplier"]["value"] == pytest.approx(min(cands))


def test_tool_thin_plate_keeps_the_stiffness_ratio(iso_case):
    """보정이 1e-6 보다 작으면 풀지 않는다 — 반올림이 보정을 덮을 수 있는 크기다."""
    lam, _ = iso_case
    thin = {"unit_system": "SI_mm", "laminae": [dict(lam["laminae"][0], thickness=0.2)]}
    d = srv.compute_buckling(thin, {"Lx": 2000.0, "Ly": 2000.0}, loads={"Nx": 1.0},
                             boundary="CCCC")["data"]
    assert d["transverse_shear"]["R_s"] < MIND.MINDLIN_RS_FLOOR
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is False and "보정이 아주 작아" in fs["definition"]
    assert fs["multiplier"] == pytest.approx(d["critical"]["multiplier"], rel=1e-6)


def test_tool_mindlin_determinism(sandwich):
    one, two = (json.dumps(srv.compute_buckling(sandwich, {"Lx": 300.0, "Ly": 200.0},
                                                loads={"Nx": 1.0, "Nxy": 0.4}, boundary="CSSC"),
                           sort_keys=True, ensure_ascii=False) for _ in range(2))
    assert one == two
