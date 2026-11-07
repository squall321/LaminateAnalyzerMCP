# 전단·조합하중 좌굴(다항 Ritz, §22) — 문헌·에너지적분·기존 폐형해 세 경로로 맞댄다
"""**D16/D26 블록에는 문헌값이 없다.** 등방·직교이방 케이스에서는 그 블록이 아예 실행되지
않으므로 "통과하는 검증되지 않은 코드" 가 된다. 그래서 에너지를 **직접 수치적분**해 행렬과
맞대는 시험을 둔다 — 격자를 조밀화할 때 차이가 2차로 줄어드는 것까지 본다.

1항으로는 전단을 못 본다는 것(유보 이유)도 시험으로 고정한다 — 그 성질이 깨지면 누군가
기저를 잘못 건드린 것이다.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

import app.mcp_server as srv
from app.services import pipeline as PIPE
from app.solver import plate_navier as NAV
from app.solver import plate_ritz as R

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
    ({"loads": {"Nxy": 1.0}, "boundary": "CCSS"}, "boundary"),   # §24 로 CCCC 는 풀린다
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
        pos = mu[mu > R.RITZ_EIG_FLOOR]
        three = 1.0 / pos.max()
        diag = R.critical_multiplier(ORT, 300.0, 200.0, nx, ny, nxy, 10, 10,
                                     transverse_shear=(a55, a44))["positive"]["multiplier"]
        assert three == pytest.approx(diag, rel=1e-9)


def test_coupled_term_counts_respect_the_dof_cap():
    for a, b in ((300.0, 200.0), (5000.0, 100.0), (20000.0, 50.0)):
        m, n = R.fsdt_term_counts(a, b, R.RITZ_PROBE_BASE)
        assert 3 * m * n <= R.RITZ_FSDT_DOF_CAP
        assert m >= R.RITZ_FSDT_TERMS_FLOOR and n >= R.RITZ_FSDT_TERMS_FLOOR


# ── §24 고정단 기저 (CCCC) ───────────────────────────────────────────────────
# 문헌 좌굴계수 — 등방 4변 고정단
K_CC_UNIAXIAL = 10.07        # 정사각 1축 압축
K_CC_SHEAR_BAND = (14.5, 14.75)   # 정사각 순수 전단 (문헌 보고가 14.58~14.71 로 갈린다)
K_CC_SHEAR_STRIP = 8.98      # 무한띠 전단


def _basis_energy_quad(Dm, a, b, m_terms, n_terms, coeff, nx, ny, nxy, nq, basis):
    """일반 기저의 에너지를 직접 적분한다 — 조립과 무관한 경로."""
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    x = np.linspace(0.0, a, nq)
    y = np.linspace(0.0, b, nq)
    X, Y = np.meshgrid(x, y, indexing="ij")

    def shape(m, order, length, var):
        out = np.zeros_like(var)
        for c, i, kind in R._harmonics(m, basis):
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
                pos = mu[mu > R.RITZ_EIG_FLOOR]
                ref = R.critical_multiplier(Dm, a, b, *loads, 12, 12)["positive"]
                assert 1.0 / pos.max() == pytest.approx(ref["multiplier"], rel=1e-9)


@pytest.mark.parametrize("basis", [R.BASIS_SIMPLE, R.BASIS_CLAMPED])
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


@pytest.mark.parametrize("boundary", ["CCSS", "CS", "SSCC", "CSCS"])
def test_tool_refuses_mixed_boundaries_for_shear(iso_case, boundary):
    """혼합 경계 기저는 없다 — 없는 답을 만들지 않는다."""
    lam, panel = iso_case
    env = srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary=boundary)
    assert env["status"] == "error"
    assert env["errors"][0]["code"] == "E100"
    assert env["errors"][0]["field"] == "boundary"


def test_tool_clamped_fsdt_is_marked_indicative(iso_case):
    """고정단 기저의 FSDT 는 담지 않았다 — 정확하다고 말하지 않는다."""
    _, panel = iso_case
    core = {"type": "orthotropic_2d", "E1": 80.0, "E2": 80.0, "G12": 30.0, "nu12": 0.3,
            "G13": 40.0, "G23": 16.0}
    face = {"type": "orthotropic_2d", "E1": 70000.0, "E2": 70000.0, "G12": 26000.0,
            "nu12": 0.33, "G13": 26000.0, "G23": 26000.0}
    sw = {"unit_system": "SI_mm", "laminae": [
        {"material": face, "angle_deg": 0.0, "thickness": 0.5},
        {"material": core, "angle_deg": 0.0, "thickness": 10.0},
        {"material": face, "angle_deg": 0.0, "thickness": 0.5}]}
    d = srv.compute_buckling(sw, panel, loads={"Nxy": 1.0}, boundary="clamped")["data"]
    fs = d["transverse_shear_fsdt"]
    assert fs["exact"] is False
    assert "고정단 기저의 FSDT 는 넣지 않았다" in fs["definition"]
    assert fs["multiplier"] < d["critical"]["multiplier"]


def test_tool_clamped_determinism(iso_case):
    lam, panel = iso_case
    one, two = (json.dumps(srv.compute_buckling(lam, panel, loads={"Nx": 0.3, "Nxy": 1.0},
                                                boundary="clamped"),
                           sort_keys=True, ensure_ascii=False) for _ in range(2))
    assert one == two
