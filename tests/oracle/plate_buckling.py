# 독립 오라클 — 판 좌굴을 운영 커널과 다른 길 둘(Chebyshev 선점 Lévy 정해 · 다항식 기저 Ritz)로 푼다. app/* 를 import 하지 않는다 (계획서 §8.3·§25)
"""운영 커널(`app/solver/plate_ritz.py`)은 **삼각 기저**의 Ritz 다. 같은 기저로 다시 풀면 같은
버그를 나눠 갖는다. 그래서 여기서는 두 길을 쓴다.

- `levy_cpt` — 한 축이 단순지지면 그 방향이 sin 으로 분리된다(Lévy). 남은 축의 4계 상미분
  방정식을 **강형 그대로** Chebyshev 선점법으로 푼다. 변분도 기저도 아니라 Ritz 와 겹치는
  코드가 없다. 전단과 D16/D26 은 분리가 깨져 다루지 못한다.
- `poly_ritz` — 전단·비등방용. 경계를 만족하는 **다항식** 기저 `(1+ξ)^p(1−ξ)^q·P_i(ξ)` 의
  Ritz 다. 적분은 Gauss 구적(다항식이라 정확)이다. 삼각 기저보다 훨씬 빨리 수렴해서
  (등방 CCCC 압축: 10항이 1e-6) 같은 상계끼리 비교해도 기준이 된다.
- `levy_mindlin` — `levy_cpt` 의 FSDT 판. 회전 두 장까지 강형 상미분 방정식으로 푼다.
- `poly_freq` — 같은 기저의 자유 진동. 운영의 진동수는 보 고유함수 **1항** Ritz 라 이 기저와
  겹치는 코드가 없다(등방 정사각 CCCC 1차 비 1.82303 — 문헌 35.985/19.739).
"""
from __future__ import annotations

import numpy as np
from numpy.polynomial import Legendre as Leg
from numpy.polynomial.legendre import leggauss


def cheb(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Chebyshev–Gauss–Lobatto 미분 행렬과 절점 (x_0 = +1 … x_n = −1)."""
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.hstack([2.0, np.ones(n - 1), 2.0]) * (-1.0) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(n + 1))
    D = D - np.diag(D.sum(axis=1))
    return D, x


def levy_cpt(Dm, L_free, L_ss, pair, n_wave, n_free_load, n_ss_load, N=48) -> float:
    """단순지지 축(길이 L_ss, 반파 n_wave)을 분리하고 남은 축(길이 L_free, 양끝 pair)을 선점법으로 푼다.

    Dm 은 **(남은 축, 단순지지 축)** 순서의 3×3 이다 — D11 이 남은 축 방향.
    하중은 압축 양수: 남은 축 방향 n_free_load, 단순지지 축 방향 n_ss_load. 가장 작은 양의 배수를 돌려준다.
    pair 의 앞 글자가 좌표 0 쪽 끝이다 ('S' 단순지지 w=w″=0, 'C' 고정 w=w′=0).
    """
    d11, d12, d22, d66 = Dm[0, 0], Dm[0, 1], Dm[1, 1], Dm[2, 2]
    D, _x = cheb(N)
    D1 = (2.0 / L_free) * D
    D2 = D1 @ D1
    D4 = D2 @ D2
    be = n_wave * np.pi / L_ss
    I = np.eye(N + 1)
    A = d11 * D4 - 2.0 * (d12 + 2.0 * d66) * be ** 2 * D2 + d22 * be ** 4 * I
    B = -n_free_load * D2 + n_ss_load * be ** 2 * I
    # 좌표 0 ↔ ξ=−1 ↔ 절점 N ; 좌표 L ↔ ξ=+1 ↔ 절점 0. 끝마다 두 행을 경계조건으로 바꾼다
    for kind, (r0, r1) in zip(pair, ((N, N - 1), (0, 1))):
        A[r0, :] = I[r0, :]
        B[r0, :] = 0.0
        A[r1, :] = (D1 if kind == "C" else D2)[r0, :]
        B[r1, :] = 0.0
    mu = np.linalg.eigvals(np.linalg.solve(A, B))
    mu = mu[np.abs(mu.imag) < 1e-9 * np.abs(mu.real).max()].real
    return float(1.0 / mu[mu > 0].max())


def levy_mindlin(Dm, a55, a44, L_free, L_ss, pair, n_wave, n_free_load, n_ss_load,
                 N=48) -> float:
    """`levy_cpt` 의 FSDT(Mindlin) 판 — 평형 방정식 셋을 **강형 그대로** 선점법으로 푼다.

    단순지지 축을 w = W sin βy · φ자유 = X sin βy · φ단순 = Y cos βy 로 분리한다(hard 단순지지 —
    단순지지 변에서 접선 회전이 0). 남은 축의 상미분 방정식은
        A55(W″+X′) − βA44(βW+Y)          = λ(n자유·W″ − β²·n단순·W)
        D11 X″ − (β²D66+A55)X − A55 W′ − β(D12+D66)Y′ = 0
        D66 Y″ − (β²D22+A44)Y + β(D12+D66)X′ − βA44 W = 0
    이다. 끝단은 고정 W=X=Y=0, 단순지지 W=Y=0·X′=0(모멘트 0). Dm·a55(남은 축의 횡전단)·
    a44(단순지지 축의 횡전단)는 **(남은 축, 단순지지 축)** 순서다. D16·D26 · 전단 하중은 다루지 않는다.
    """
    d11, d12, d22, d66 = Dm[0, 0], Dm[0, 1], Dm[1, 1], Dm[2, 2]
    D, _x = cheb(N)
    D1 = (2.0 / L_free) * D
    D2 = D1 @ D1
    be = n_wave * np.pi / L_ss
    I = np.eye(N + 1)
    Z = np.zeros_like(I)
    A = np.block([[a55 * D2 - be ** 2 * a44 * I, a55 * D1, -be * a44 * I],
                  [-a55 * D1, d11 * D2 - (be ** 2 * d66 + a55) * I, -be * (d12 + d66) * D1],
                  [-be * a44 * I, be * (d12 + d66) * D1, d66 * D2 - (be ** 2 * d22 + a44) * I]])
    B = np.block([[n_free_load * D2 - be ** 2 * n_ss_load * I, Z, Z], [Z, Z, Z], [Z, Z, Z]])
    n1 = N + 1
    # 좌표 0 ↔ 절점 N ; 좌표 L ↔ 절점 0. 블록마다 끝 행을 경계조건으로 바꾼다
    for kind, r in zip(pair, (N, 0)):
        for blk, row in ((0, I[r]), (1, I[r] if kind == "C" else D1[r]), (2, I[r])):
            A[blk * n1 + r, :] = 0.0
            A[blk * n1 + r, blk * n1:(blk + 1) * n1] = row
            B[blk * n1 + r, :] = 0.0
    mu = np.linalg.eigvals(np.linalg.solve(A, B))
    mu = mu[np.abs(mu.imag) < 1e-9 * np.abs(mu.real).max()].real
    return float(1.0 / mu[mu > 0].max())


def levy_min(Dm, L_free, L_ss, pair, n_free_load, n_ss_load, nmax=12, N=48) -> tuple[float, int]:
    """단순지지 축의 반파 수 1…nmax 가운데 최소 — (배수, 반파 수)."""
    vals = [levy_cpt(Dm, L_free, L_ss, pair, n, n_free_load, n_ss_load, N)
            for n in range(1, nmax + 1)]
    j = int(np.argmin(vals))
    return vals[j], j + 1


def _poly_axis(n: int, L: float, pair: str) -> dict[tuple[int, int], np.ndarray]:
    """f_i = (1+ξ)^p0 (1−ξ)^p1 P_i(ξ), p = 1(단순지지)·2(고정). 미분차수 쌍별 1차원 적분 행렬."""
    p0 = 1 if pair[0] == "S" else 2
    p1 = 1 if pair[1] == "S" else 2
    w0 = Leg([1.0, 1.0]) ** p0 * Leg([1.0, -1.0]) ** p1
    fs = [w0 * Leg.basis(i) for i in range(n)]
    xi, wq = leggauss(n + 6)
    s = 2.0 / L
    vals = {d: np.array([(f.deriv(d)(xi) if d else f(xi)) * s ** d for f in fs])
            for d in (0, 1, 2)}
    return {(dl, dr): (vals[dl] * wq) @ vals[dr].T * (L / 2.0)
            for dl, dr in ((0, 0), (1, 1), (2, 2), (2, 0), (1, 0), (2, 1))}


def _poly_stiffness(Dm, ax, by) -> np.ndarray:
    """굽힘 강성 행렬 — `poly_ritz` 와 `poly_freq` 가 함께 쓴다."""
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26, d66 = Dm[1, 1], Dm[1, 2], Dm[2, 2]
    return (d11 * np.kron(ax[(2, 2)], by[(0, 0)]) + d22 * np.kron(ax[(0, 0)], by[(2, 2)])
            + d12 * (np.kron(ax[(2, 0)], by[(2, 0)].T) + np.kron(ax[(2, 0)].T, by[(2, 0)]))
            + 4.0 * d66 * np.kron(ax[(1, 1)], by[(1, 1)])
            + 4.0 * d16 * np.kron(ax[(2, 1)], by[(1, 0)].T)
            + 4.0 * d26 * np.kron(ax[(1, 0)].T, by[(2, 1)]))


def poly_freq(Dm, rho, a, b, pairs, n=14, k=1) -> np.ndarray:
    """다항식 기저 CPT 자유 진동 — 낮은 쪽 k 개의 ω [rad/s]. rho 는 면밀도다."""
    ax = _poly_axis(n, a, pairs[0])
    by = _poly_axis(n, b, pairs[1])
    kk = _poly_stiffness(Dm, ax, by)
    mm = rho * np.kron(ax[(0, 0)], by[(0, 0)])
    kk, mm = 0.5 * (kk + kk.T), 0.5 * (mm + mm.T)
    sc = 1.0 / np.sqrt(np.diag(kk))
    kk, mm = kk * sc[:, None] * sc[None, :], mm * sc[:, None] * sc[None, :]
    ch = np.linalg.cholesky(kk)
    w = np.linalg.solve(ch, np.linalg.solve(ch, mm).T).T
    mu = np.sort(np.linalg.eigvalsh(0.5 * (w + w.T)))[::-1][:k]
    return np.sqrt(1.0 / mu)


def poly_ritz(Dm, a, b, pairs, nx, ny, nxy, n=14) -> tuple[float | None, float | None]:
    """다항식 기저 CPT Ritz — (가장 작은 양의 배수, 0 에 가장 가까운 음의 배수).

    pairs = (x축 변 쌍, y축 변 쌍), 앞 글자가 좌표 0 쪽 변이다. 하중은 압축 양수다.
    """
    ax = _poly_axis(n, a, pairs[0])
    by = _poly_axis(n, b, pairs[1])
    k = _poly_stiffness(Dm, ax, by)
    g = nx * np.kron(ax[(1, 1)], by[(0, 0)]) + ny * np.kron(ax[(0, 0)], by[(1, 1)])
    sh = 2.0 * nxy * np.kron(ax[(1, 0)], by[(1, 0)].T)
    g = g + 0.5 * (sh + sh.T)
    k, g = 0.5 * (k + k.T), 0.5 * (g + g.T)
    # 다항식 기저는 조건수가 나쁘다 — 대각 스케일링으로 낮춘다
    sc = 1.0 / np.sqrt(np.diag(k))
    k, g = k * sc[:, None] * sc[None, :], g * sc[:, None] * sc[None, :]
    ch = np.linalg.cholesky(k)
    w = np.linalg.solve(ch, np.linalg.solve(ch, g).T).T
    mu = np.linalg.eigvalsh(0.5 * (w + w.T))
    pos = float(1.0 / mu.max()) if mu.max() > 1e-13 else None
    neg = float(1.0 / mu.min()) if mu.min() < -1e-13 else None
    return pos, neg
