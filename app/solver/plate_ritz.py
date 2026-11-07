# 다항 이중사인 Ritz — 전단(Nxy)·조합하중 좌굴, 모드가 서로 커플링되는 자리 (계획서 §22)
"""**1항 Ritz 로는 전단 좌굴을 풀 수 없다.** 그래서 §19.18 에서 유보했던 자리다.

전단 하중이 하는 일은 `∫∫ w,x w,y dx dy` 인데 이중사인 기저에서 이 적분은

    ∫₀^a cos(mπx/a) sin(pπx/a) dx = (a/π)·2p/(p²−m²)      (m+p 홀수에서만)
    ∫₀^b sin(nπy/b) cos(qπy/b) dy = (b/π)·2n/(n²−q²)      (n+q 홀수에서만)

이라 **m+p 와 n+q 가 둘 다 홀수**일 때만 살아난다. 단일 모드는 m=p·n=q 이므로 짝수이고
적분이 0 이다 — 1항으로 풀면 고유값이 **하나도 없다**(좌굴하지 않는다고 답한다).
두 적분은 서로 전치 꼴이다. 같은 모양으로 쓰면 틀린다(정사각 k_s 가 9.32 대신 7.47 이 된다).

**따라서 전단은 일반화 고유값 문제다.** w = ΣΣ A_mn sin(mπx/a)sin(nπy/b) 로 두고

    U = ½∫∫[D11 w,xx² + 2D12 w,xx w,yy + D22 w,yy² + 4D16 w,xx w,xy
            + 4D26 w,yy w,xy + 4D66 w,xy²]          → K
    W = ½∫∫[Nx w,x² + Ny w,y² + 2Nxy w,x w,y]       → G
    K A = λ G A,   λ_cr = 최소 양의 λ

K 는 양정이라 Cholesky 로 표준 대칭 문제로 바꿔 `eigvalsh` 하나로 끝낸다(결정론·고정 반복).
커플링 항은 모두 `Ix[m,p]·Iy[n,q]` 로 분리되므로 Kronecker 곱으로 조립한다.

**검증은 문헌과 에너지 적분 둘 다로 했다.** 등방 정사각 순수압축 k=4.000000(기존 Navier
폐형해와 일치), 순수전단 k_s=9.3248(문헌 9.34), a/b=20 → 5.3497(점근 5.34). D16/D26 블록은
**문헌값이 없어서** 계수 벡터를 고정해 에너지를 직접 수치적분해 ½AᵀKA 와 맞댔다 — 격자를
2배로 할 때마다 차이가 4.00배 줄어(2차 수렴) 남은 차이가 적분 오차임을 보였다.

**Ritz 는 상계다 — 오차가 비보수 쪽이다.** 모드를 못 담으면 판이 실제보다 강해 보인다.
항수를 종횡비에 비례해 주고(M=12 는 a/b=40 에서 **+80.6%**), 그래도 남는 비수렴을
**두 격자의 차이로 보고**한다. 비등방(D16≠0)은 사인 기저가 비틀림 커플링을 잘 못 담아
M=N=64 에서도 값이 움직인다 — 이때 한 값만 내면 거짓이 된다.
"""
from __future__ import annotations

import numpy as np

# 각 방향 최소 항수 — 정사각 전단에서 0.003% (N=6 은 0.075%)
RITZ_TERMS_BASE = 12
# 변 길이에 비례해 늘린다 — a/b=20 에서 M=12 는 +12.5%, a/b=40 에서 +80.6% (전부 비보수)
RITZ_TERMS_PER_AR = 1.4
# 상한 (결정론·유한 시간). 이 상한이 걸리면 절단 경고를 낸다.
# **실측으로 골랐다** — 전단 좌굴의 지배 모드 지수는 대체로 0.8·(a/b) 다(a/b=60→48,
# 100→80, 200→160). 96 이면 a/b≈120 까지 참 모드를 담는다. 그 밖에서는 과대평가가 남고
# 실측으로 a/b=200 에서 +17.4% 다(상한 64 였을 때는 +55.8%). 비용은 작다 —
# 최대 격자 1728 DOF 에서 eigh 349ms(단일 스레드 실측).
RITZ_TERMS_CAP = 96
# 수렴 확인용 조밀 격자의 최소 항수 (기본 격자의 1.5배)
RITZ_PROBE_BASE = 18
# 두 격자 차이가 이 비율을 넘으면 수렴하지 않은 것으로 보고한다.
# **실측으로 골랐다** — 등방·직교이방 간격 5e-5~3.6e-4, 비등방(D16≠0) 2.5e-3~4.6e-3 이다.
# 1% 로 두면 M=N=64 에서도 값이 움직이는 비등방을 "수렴했다" 고 말하게 된다(거짓).
RITZ_CONVERGENCE_WARN = 1.0e-3
# 고유값 0 판정 — 이보다 작은 |μ| 는 하중이 일을 하지 않는 모드다
RITZ_EIG_FLOOR = 1.0e-13
# 지배 모드가 항수의 이 비율을 넘으면 기저를 거의 다 쓴 것이다 — 더 담을 자리가 없다.
# a/b=100 에서 64칸 중 62번이 지배였다(0.97) — `== 항수` 로 보면 이것을 놓친다.
RITZ_EDGE_FRACTION = 0.9


def term_counts(a: float, b: float, base: int = RITZ_TERMS_BASE) -> tuple[int, int]:
    """각 변에 쓸 항수. 긴 변일수록 반파장이 여러 개 들어가므로 길이에 비례해 준다."""
    s = min(a, b)
    m = min(RITZ_TERMS_CAP, max(base, int(np.ceil(RITZ_TERMS_PER_AR * a / s))))
    n = min(RITZ_TERMS_CAP, max(base, int(np.ceil(RITZ_TERMS_PER_AR * b / s))))
    return m, n


def _cos_sin(rows: int, cols: int, length: float) -> np.ndarray:
    """CS[i,j] = ∫₀^L cos(iπx/L) sin(jπx/L) dx = (L/π)·2j/(j²−i²), i+j 홀수에서만 0 아님.

    `∫sin·cos` 는 이 행렬의 **전치**다 — 같은 것으로 쓰면 틀린다.
    """
    i = np.arange(1, rows + 1)[:, None]
    j = np.arange(1, cols + 1)[None, :]
    odd = ((i + j) % 2 == 1)
    den = (j * j - i * i).astype(float)
    den[~odd] = 1.0                      # 짝수 자리는 어차피 버린다(0/0 회피)
    return np.where(odd, (length / np.pi) * 2.0 * j / den, 0.0)


def stiffness(Dm: np.ndarray, a: float, b: float, m_terms: int, n_terms: int) -> np.ndarray:
    """변형에너지 행렬 K. D16/D26 이 모드를 커플링한다(m+p·n+q 둘 다 홀수)."""
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    am = np.arange(1, m_terms + 1) * np.pi / a
    bn = np.arange(1, n_terms + 1) * np.pi / b
    AM, BN = np.meshgrid(am, bn, indexing="ij")
    k = np.diag(((a * b / 4.0) * (d11 * AM ** 4
                                  + 2.0 * (d12 + 2.0 * d66) * AM ** 2 * BN ** 2
                                  + d22 * BN ** 4)).ravel())
    if abs(d16) + abs(d26) > 0.0:
        sc_x = _cos_sin(m_terms, m_terms, a).T      # ∫sin(m)cos(p) dx
        sc_y = _cos_sin(n_terms, n_terms, b).T      # ∫sin(n)cos(q) dy
        ones_m = np.ones((m_terms, m_terms))
        ones_n = np.ones((n_terms, n_terms))
        # 4·D16·∫w,xx w,xy — w,xx = −am²·SS, w,xy = +(ap)(bq)·CC
        x16 = -(am[:, None] ** 2) * am[None, :] * sc_x
        y16 = ones_n * bn[None, :] * sc_y
        # 4·D26·∫w,yy w,xy — w,yy = −bn²·SS
        x26 = -ones_m * am[None, :] * sc_x
        y26 = (bn[:, None] ** 2) * bn[None, :] * sc_y
        k = k + 4.0 * d16 * np.kron(x16, y16) + 4.0 * d26 * np.kron(x26, y26)
        k = 0.5 * (k + k.T)
    return k


def geometric(a: float, b: float, m_terms: int, n_terms: int,
              nx: float, ny: float, nxy: float) -> np.ndarray:
    """하중의 기하 행렬 G (압축 양수). Nxy 만 비대각이다."""
    am = np.arange(1, m_terms + 1) * np.pi / a
    bn = np.arange(1, n_terms + 1) * np.pi / b
    AM, BN = np.meshgrid(am, bn, indexing="ij")
    g = np.diag(((a * b / 4.0) * (nx * AM ** 2 + ny * BN ** 2)).ravel())
    if nxy != 0.0:
        cs_x = _cos_sin(m_terms, m_terms, a)        # ∫cos(m)sin(p) dx
        sc_y = _cos_sin(n_terms, n_terms, b).T      # ∫sin(n)cos(q) dy
        xg = am[:, None] * np.ones((m_terms, m_terms)) * cs_x
        yg = np.ones((n_terms, n_terms)) * bn[None, :] * sc_y
        shear = 2.0 * nxy * np.kron(xg, yg)
        g = g + 0.5 * (shear + shear.T)
    return g


def _solve_pencil(k: np.ndarray, g: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """K A = λ G A 를 표준 대칭 문제로 바꿔 푼다. K 가 양정이 아니면 None."""
    try:
        chol = np.linalg.cholesky(k)
    except np.linalg.LinAlgError:
        return None
    # W = L⁻¹ G L⁻ᵀ (대칭) — λ = 1/μ
    tmp = np.linalg.solve(chol, g)
    w = np.linalg.solve(chol, tmp.T).T
    w = 0.5 * (w + w.T)
    return np.linalg.eigh(w)


def _dominant_mode(vec: np.ndarray, m_terms: int, n_terms: int) -> tuple[int, int]:
    flat = int(np.argmax(np.abs(vec)))
    return flat // n_terms + 1, flat % n_terms + 1


def critical_multiplier(Dm: np.ndarray, a: float, b: float,
                        nx: float, ny: float, nxy: float,
                        m_terms: int, n_terms: int) -> dict | None:
    """주어진 하중 집합을 λ 배 하면 좌굴한다 — 양·음 두 방향의 최소 λ.

    전단은 방향이 있어 D16/D26 이 있으면 +Nxy 와 −Nxy 의 임계값이 다르다(실측 최대 7.7배).
    """
    k = stiffness(Dm, a, b, m_terms, n_terms)
    g = geometric(a, b, m_terms, n_terms, nx, ny, nxy)
    out = _solve_pencil(k, g)
    if out is None:
        return None
    mu, vecs = out
    res: dict = {"dof": int(m_terms * n_terms), "terms": [int(m_terms), int(n_terms)]}
    for key, mask, pick in (("positive", mu > RITZ_EIG_FLOOR, np.argmax),
                            ("negative", mu < -RITZ_EIG_FLOOR, np.argmin)):
        if not mask.any():
            res[key] = None
            continue
        sel = np.flatnonzero(mask)
        j = sel[pick(mu[sel])]
        res[key] = {
            "multiplier": float(1.0 / mu[j]),
            "mode": list(_dominant_mode(vecs[:, j], m_terms, n_terms)),
        }
    return res


def buckling_multiplier(Dm: np.ndarray, a: float, b: float,
                        nx: float, ny: float, nxy: float) -> dict | None:
    """두 격자로 풀어 값과 **수렴 간격**을 함께 낸다.

    Ritz 는 상계다 — 참값은 보고값 **아래**다. 비등방(D16≠0)은 사인 기저가 비틀림 커플링을
    잘 못 담아 M=N=64 에서도 값이 움직인다. 한 격자만 쓰면 그 사실이 응답에서 사라진다.
    """
    m_c, n_c = term_counts(a, b, RITZ_TERMS_BASE)
    m_f, n_f = term_counts(a, b, RITZ_PROBE_BASE)
    coarse = critical_multiplier(Dm, a, b, nx, ny, nxy, m_c, n_c)
    fine = critical_multiplier(Dm, a, b, nx, ny, nxy, m_f, n_f)
    if coarse is None or fine is None:
        return None
    res: dict = {
        "terms": fine["terms"],
        "terms_coarse": coarse["terms"],
        "dof": fine["dof"],
        "truncated": bool(max(fine["terms"]) >= RITZ_TERMS_CAP),
    }
    worst = 0.0
    for key in ("positive", "negative"):
        f, c = fine.get(key), coarse.get(key)
        if f is None:
            res[key] = None
            continue
        gap = abs(f["multiplier"] - c["multiplier"]) / abs(f["multiplier"])
        worst = max(worst, gap)
        res[key] = {
            "multiplier": f["multiplier"],
            "mode": f["mode"],
            "multiplier_coarse": c["multiplier"],
            "convergence_gap": gap,
            "mode_at_basis_edge": bool(
                f["mode"][0] >= RITZ_EDGE_FRACTION * fine["terms"][0]
                or f["mode"][1] >= RITZ_EDGE_FRACTION * fine["terms"][1]),
        }
    res["convergence_gap"] = worst
    res["converged"] = bool(worst <= RITZ_CONVERGENCE_WARN)
    res["bound"] = "upper"
    return res
