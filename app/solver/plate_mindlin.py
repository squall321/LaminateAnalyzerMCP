# 고정·혼합 경계 판의 FSDT(Mindlin) 좌굴 — 적분 Legendre 다항 p-Ritz, 두 격자로 수렴까지 (§26)
"""단순지지(SSSS) 밖에서 횡전단 유연성을 **풀어서** 넣는다.

SSSS 는 삼각 기저가 w·φx·φy 를 정확히 분리하므로 모드별 정확해·3MN 결합 풀이를 쓴다(§23).
고정단이 끼면 회전 φ 도 같은 경계의 기저로 펴야 하는데, 삼각 기저로는 둘 다 탈이 난다
(context-notes 결정 3) — 셋 다 사인이면 얇은 극한에서 잠기고, Kirchhoff 짝 기저는 고정단의
전단변형률을 0 으로 묶어 FSDT 가 중요한 무른 판에서 가장 느리다. 그래서 다항 기저다.

    B_i = (P_{i+1} − P_{i−1})/(2i+1),  B_i′ = P_i,  B_i(±1) = 0      (거품)
    N_L = (P_0 − P_1)/2,  N_R = (P_0 + P_1)/2                        (끝값 1)

- w 는 두 방향 모두 거품이다(모든 변에서 w = 0).
- φx 는 x 방향에 거품 + **단순지지 끝의 절점 함수**(법선 회전이 자유), y 방향에 거품만
  (y 변에서 접선 회전 φx = 0 — hard 단순지지, §23 의 삼각 기저와 같은 조건).
  φy 는 그 거울이다. 고정단은 절점 함수가 없어 φ = 0 이다.
- w 와 φ 의 차수를 같게 두면 Kirchhoff 짝 (w, −∇w) 가 공간 안에 들어 있어 잠기지 않는다.
  얇은 극한이 다항 CPT Ritz 다.

FSDT 는 1차 도함수만 쓰므로 Gram 행렬이 Legendre 계수의 직교성으로 **닫힌 식**이다(구적
없음). 거품 기저는 계층형이라 거친 격자가 조밀 격자에 품긴다 — 두 값의 차가 정직한 수렴
간격이다. 고유값 판정은 §22 커널의 것(`_solve_pencil`·`_signed_modes`)을 그대로 쓴다.

**알고 쓰는 약점.** 변위형 조립은 전단 강성이 아주 크면 반올림이 보정보다 커진다(실측 — 등방
CCCC 압축에서 전단 파라미터 1e12 에 +2e-6, 1e14 에 +1e-4). 그 구간의 보정은 1e-9 아래라
부르는 쪽이 이 풀이를 쓰지 않는다(`MINDLIN_RS_FLOOR`).
"""
from __future__ import annotations

import numpy as np
from numpy.polynomial import legendre as LG

from app.solver import plate_ritz as RITZ

# 조밀 격자의 차수 — 반파 하나에 2차씩, 끝단 경계층에 8차를 더 준다. **실측으로 골랐다** —
# 단순지지 긴 판에서 차수가 반파의 2배 + 6 이면 삼각 정확해와 1e-10 안이다(a/b = 10 · 20).
MINDLIN_DEG_PER_WAVE = 2.0
MINDLIN_DEG_PAD = 8
MINDLIN_DEG_FLOOR = 14
# 거친 격자는 조밀 격자보다 방향마다 이만큼 낮다 — 거품 기저라 거친 공간이 조밀 공간에 품긴다
MINDLIN_DEG_STEP = 4
MINDLIN_DEG_MIN = 8
# 자유도 상한 — 결합 FSDT(§23.4)와 같다. 넘으면 짧은 방향부터 줄이고 `truncated` 로 알린다
MINDLIN_DOF_CAP = RITZ.RITZ_FSDT_DOF_CAP
# 이 풀이를 쓰는 하한 — 횡전단 보정(R_s)이 이보다 작으면 반올림이 보정을 덮을 수 있다
MINDLIN_RS_FLOOR = 1.0e-6


def _axis_space(p: int, pair: str, nodal: bool) -> np.ndarray:
    """한 축의 기저를 Legendre 계수 행렬(행 = 함수)로 — 거품 B_1…B_p 와 단순지지 끝의 절점 함수."""
    deg = p + 2
    rows = []
    for i in range(1, p + 1):
        c = np.zeros(deg)
        c[i + 1], c[i - 1] = 1.0, -1.0
        rows.append(c / (2 * i + 1))
    if nodal:
        for k, sign in ((0, -1.0), (1, 1.0)):          # 왼끝(좌표 0) · 오른끝
            if pair[k] == "S":
                c = np.zeros(deg)
                c[0], c[1] = 0.5, 0.5 * sign
                rows.append(c)
    return np.array(rows)


def _gram(A: np.ndarray, B: np.ndarray, length: float) -> dict[str, np.ndarray]:
    """∫f·g · ∫f′·g · ∫f·g′ · ∫f′·g′ (물리 좌표) — 키의 두 글자가 f 와 g 의 미분 차수다."""
    wk = 2.0 / (2 * np.arange(A.shape[1]) + 1)
    dA = np.array([np.pad(LG.legder(r), (0, 1)) for r in A])
    dB = np.array([np.pad(LG.legder(r), (0, 1)) for r in B])
    return {"00": (A * wk) @ B.T * (length / 2.0), "10": (dA * wk) @ B.T,
            "01": (A * wk) @ dB.T, "11": (dA * wk) @ dB.T * (2.0 / length)}


def matrices(Dm: np.ndarray, a55: float, a44: float, a: float, b: float,
             pairs: tuple[str, str], nx: float, ny: float, nxy: float,
             p: int, q: int) -> tuple[np.ndarray, np.ndarray]:
    """(K, G) — 미지수 순서는 w · φx · φy, 각각 x 함수 × y 함수의 크로네커 순서다.

    K 는 ∫κᵀDκ + A55(w,x+φx)² + A44(w,y+φy)² (κ = φx,x · φy,y · φx,y+φy,x), G 는 w 블록의
    ∫ Nx w,x² + Ny w,y² + 2Nxy w,x w,y 다. 하중은 압축 양수다.
    """
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26, d66 = Dm[1, 1], Dm[1, 2], Dm[2, 2]
    sp = {"w": (_axis_space(p, pairs[0], False), _axis_space(q, pairs[1], False)),
          "fx": (_axis_space(p, pairs[0], True), _axis_space(q, pairs[1], False)),
          "fy": (_axis_space(p, pairs[0], False), _axis_space(q, pairs[1], True))}

    def blk(u, v, dx, dy):
        # ⟨u 를 x 로 dx[0]·y 로 dy[0] 번, v 를 x 로 dx[1]·y 로 dy[1] 번 미분한 것⟩
        return np.kron(_gram(sp[u][0], sp[v][0], a)[dx], _gram(sp[u][1], sp[v][1], b)[dy])

    k = {("w", "w"): a55 * blk("w", "w", "11", "00") + a44 * blk("w", "w", "00", "11"),
         ("w", "fx"): a55 * blk("w", "fx", "10", "00"),
         ("w", "fy"): a44 * blk("w", "fy", "00", "10"),
         ("fx", "fx"): (d11 * blk("fx", "fx", "11", "00") + d66 * blk("fx", "fx", "00", "11")
                        + d16 * (blk("fx", "fx", "10", "01") + blk("fx", "fx", "01", "10"))
                        + a55 * blk("fx", "fx", "00", "00")),
         ("fy", "fy"): (d22 * blk("fy", "fy", "00", "11") + d66 * blk("fy", "fy", "11", "00")
                        + d26 * (blk("fy", "fy", "01", "10") + blk("fy", "fy", "10", "01"))
                        + a44 * blk("fy", "fy", "00", "00")),
         # κ(φx)ᵀDκ(φy) = D12 u,x v,y + D16 u,x v,x + D26 u,y v,y + D66 u,y v,x
         ("fx", "fy"): (d12 * blk("fx", "fy", "10", "01") + d16 * blk("fx", "fy", "11", "00")
                        + d26 * blk("fx", "fy", "00", "11") + d66 * blk("fx", "fy", "01", "10"))}
    order = ("w", "fx", "fy")
    size = [sp[s][0].shape[0] * sp[s][1].shape[0] for s in order]
    off = np.concatenate([[0], np.cumsum(size)])
    kk = np.zeros((off[-1], off[-1]))
    for (u, v), m in k.items():
        i, j = order.index(u), order.index(v)
        kk[off[i]:off[i + 1], off[j]:off[j + 1]] += m
        if i != j:
            kk[off[j]:off[j + 1], off[i]:off[i + 1]] += m.T
    gg = np.zeros_like(kk)
    gg[:size[0], :size[0]] = (nx * blk("w", "w", "11", "00") + ny * blk("w", "w", "00", "11")
                              + nxy * (blk("w", "w", "10", "01") + blk("w", "w", "01", "10")))
    return 0.5 * (kk + kk.T), 0.5 * (gg + gg.T)


def degrees(Dm: np.ndarray, a: float, b: float, pairs: tuple[str, str]
            ) -> tuple[tuple[int, int], tuple[int, int], bool]:
    """(거친 차수, 조밀 차수, 자유도 상한이 걸렸는가) — 결정론.

    차수는 그 방향의 반파 수(`half_waves` — 유효 종횡비 × 긴 변 구속)를 따른다. 상한이 걸리면
    짧은 방향을 먼저 줄이고(반파가 하나라 덜 든다) 그래도 넘으면 긴 방향을 줄인다.
    """
    hx, hy = RITZ.half_waves(a, b, Dm, (RITZ.PAIR_BASIS[pairs[0]], RITZ.PAIR_BASIS[pairs[1]]))
    fine = [max(MINDLIN_DEG_FLOOR, int(np.ceil(MINDLIN_DEG_PER_WAVE * h)) + MINDLIN_DEG_PAD)
            for h in (hx, hy)]

    sx, sy = pairs[0].count("S"), pairs[1].count("S")     # 절점 함수의 개수

    def dof(p, q):
        return p * q + (p + sx) * q + p * (q + sy)

    limited = dof(*fine) > MINDLIN_DOF_CAP
    if limited:
        i = 0 if fine[0] >= fine[1] else 1        # 긴 방향
        j = 1 - i
        while fine[j] > MINDLIN_DEG_MIN + MINDLIN_DEG_STEP and dof(*fine) > MINDLIN_DOF_CAP:
            fine[j] -= 1
        while dof(*fine) > MINDLIN_DOF_CAP:
            fine[i] -= 1
    coarse = tuple(max(MINDLIN_DEG_MIN, f - MINDLIN_DEG_STEP) for f in fine)
    return coarse, (fine[0], fine[1]), limited


def fsdt_multiplier(Dm: np.ndarray, a55: float, a44: float, a: float, b: float,
                    nx: float, ny: float, nxy: float, pairs: tuple[str, str]) -> dict | None:
    """고정·혼합 경계의 FSDT 좌굴 배수 — 두 격자로 풀어 부호마다 값과 수렴 간격을 낸다.

    응답 꼴은 `buckling_multiplier` 와 같다(`positive`·`negative` 마다 `multiplier`·
    `multiplier_coarse`·`convergence_gap`). 거친 격자가 한 부호를 담지 못하면 §22.10 의 약속대로
    `multiplier_coarse` 를 비우고 간격을 1.0 으로 적는다. 다항 기저에는 반파 번호가 없어
    `mode` 는 None 이다.
    """
    coarse_deg, fine_deg, limited = degrees(Dm, a, b, pairs)
    got = {}
    for tag, (p, q) in (("coarse", coarse_deg), ("fine", fine_deg)):
        kk, gg = matrices(Dm, a55, a44, a, b, pairs, nx, ny, nxy, p, q)
        # 다항 기저는 조건수가 나쁘다 — 대각 스케일링으로 낮춘다(고유값은 그대로다)
        sc = 1.0 / np.sqrt(np.diag(kk))
        kk, gg = kk * sc[:, None] * sc[None, :], gg * sc[:, None] * sc[None, :]
        # **회전 두 장을 정적 축약한다.** 하중은 처짐에만 일을 하므로(G 는 w 블록뿐) 회전을
        # 지운 w 만의 문제가 같은 고유값을 준다 — 크기가 1/3 이라 고유값 풀이가 수십 배 싸다.
        # 긴 판 한 번에 2 ~ 3 s 이던 것이다
        nw = p * q
        try:
            kc = kk[:nw, :nw] - kk[:nw, nw:] @ np.linalg.solve(kk[nw:, nw:], kk[nw:, :nw])
        except np.linalg.LinAlgError:
            return None
        sol = RITZ._solve_pencil(0.5 * (kc + kc.T), gg[:nw, :nw])
        if sol is None:
            return None
        mu, _ = sol
        pos, neg = RITZ._signed_modes(mu)
        got[tag] = {"positive": float(1.0 / mu[pos].max()) if pos.any() else None,
                    "negative": float(1.0 / mu[neg].min()) if neg.any() else None,
                    "dof": int(kk.shape[0])}
    res: dict = {"terms": list(fine_deg), "terms_coarse": list(coarse_deg),
                 "dof": got["fine"]["dof"], "truncated": limited, "bound": "upper",
                 "basis": "integrated_legendre"}
    for key in ("positive", "negative"):
        f, c = got["fine"][key], got["coarse"][key]
        if f is None:
            res[key] = None
            continue
        gap = 1.0 if c is None else abs(f - c) / abs(f)
        res[key] = {"multiplier": f, "mode": None, "multiplier_coarse": c,
                    "convergence_gap": gap}
    return res
