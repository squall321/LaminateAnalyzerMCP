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
# 변 길이에 비례해 늘린다 — a/b=20 에서 M=12 는 +12.5%, a/b=40 에서 +80.6% (전부 비보수).
# 길이는 기하 종횡비가 아니라 **유효 종횡비 × 변 쌍 계수**로 잰다(`term_counts`, §22.9).
RITZ_TERMS_PER_AR = 1.4
# 상한 (결정론·유한 시간). 이 상한이 걸리면 절단 경고를 낸다.
# **실측으로 골랐다** — 전단 좌굴의 지배 모드 지수는 대체로 0.8·(a/b) 다(a/b=60→48,
# 100→80, 200→160). 96 이면 a/b≈120 까지 참 모드를 담는다. 그 밖에서는 과대평가가 남고
# 실측으로 a/b=200 에서 +17.4% 다(상한 64 였을 때는 +55.8%). 비용은 작다 —
# 최대 격자 1728 DOF 에서 eigh 349ms(단일 스레드 실측).
# 위 숫자는 **등방·4변 단순지지** 것이다. 일반으로는 a/b 자리에 유효 종횡비 × 변 쌍 계수가
# 들어가고(§22.9), 압축의 지배 지수는 그 곱의 1배쯤이라 상한이 더 일찍 걸린다.
RITZ_TERMS_CAP = 96
# 수렴 확인용 조밀 격자의 최소 항수 (기본 격자의 1.5배). 조밀 격자는 **어느 방향이든**
# 1.5배다 — 긴 방향 항수가 두 격자에서 같으면 간격이 그 방향의 비수렴을 보지 못한다(§22.9).
RITZ_PROBE_BASE = 18
# 두 격자 차이가 이 비율을 넘으면 수렴하지 않은 것으로 보고한다.
# **실측으로 골랐다** — 등방·직교이방 간격 5e-5~3.6e-4, 비등방(D16≠0) 2.5e-3~4.6e-3 이다.
# 1% 로 두면 M=N=64 에서도 값이 움직이는 비등방을 "수렴했다" 고 말하게 된다(거짓).
RITZ_CONVERGENCE_WARN = 1.0e-3
# 고유값 0 판정 — |μ| 가 **max|μ| 의 이 비율**보다 작으면 하중이 일을 하지 않는 모드다
# (`_signed_modes`). **절대값이면 안 된다**(처음에는 |μ| > 1e-13 이었다) — μ 는 하중에
# 비례하므로 하중의 크기가 답을 바꾼다. 작은 하중에서는 참 고유값이 바닥 아래로 내려가
# "좌굴하지 않는다" 가 되고(Nxy = 1e-12 N/mm 에서 실측), 큰 하중에서는 영공간의 잡음이 바닥을
# 넘어 고유값 행세를 한다(좌굴할 수 없는 순수 인장 1e6 에서 배수 3.0e12 가 나왔다).
# **실측으로 골랐다**(§22.11) — 영공간 잡음은 max|μ| 의 8.0e-16 이하다(결합 FSDT 96건, 전단
# 벌점 A55·b²/D11 = 10 ~ 1e9. 1e16 까지 올려도 같다). 기저가 담은 반대 부호 가지는 가장
# 작은 것이 1.9e-6 이다(인장 + 전단 0.07, 고전 58건 가운데 가지가 있던 36건). 그 사이다.
RITZ_EIG_REL_FLOOR = 1.0e-10
# 지배 모드가 항수의 이 비율을 넘으면 기저를 거의 다 쓴 것이다 — 더 담을 자리가 없다.
# a/b=100 에서 64칸 중 62번이 지배였다(0.97) — `== 항수` 로 보면 이것을 놓친다.
RITZ_EDGE_FRACTION = 0.9


def fsdt_mode_stiffness(Dm: np.ndarray, a55: float, a44: float,
                        alpha: float, beta: float) -> float:
    """모드 (α, β) 의 **정확한** FSDT 유효 굽힘강성 (계획서 §23).

    Mindlin 기저 w·φx·φy 로 세운 3×3 에서 회전 둘을 정적 축약한 닫힌 형태다.

        p = A55 + D11α² + D66β²,   q = (D12+D66)αβ,   r = A44 + D22β² + D66α²
        num = r·A55·α²(D11α²+D66β²) + p·A44·β²(D22β²+D66α²)
              − q²(A55α² + A44β²) + 2q·A55·A44·αβ
        k_eff = num / (p·r − q²)

    **뺄셈을 남기지 않게 재배열했다.** 교과서 꼴 `K00 − k_wφᵀK_φφ⁻¹k_wφ` 를 그대로 쓰면
    A55 가 클 때(얇은 판) 큰 수에서 큰 수를 빼서 자리를 잃는다 — 실측으로 A55=1e12 에서
    1e-5, 1e18 에서 **100%** 틀렸다. 이 꼴은 A55·A44 가 곱으로만 남아 1e18 에서도 CPT
    극한과 2.9e-16 이다. 서버가 경로를 고르므로 얇은 판에 들어와도 안전해야 한다.

    **기존 `k_cpt/(1+R_s)` 는 근사다.** 원통 극한(β=0)과 등방 A55=A44 에서는 정확하지만
    A55≠A44 거나 D 가 직교이방이면 갈리고 측정 전 구간에서 **항상 비보수**다 —
    허니컴(A55/A44=2.5) 7.6%, D11/D22=50 에서 12%, 극단 조합 5.4배.

    **D16/D26 은 들어가지 않는다.** 한 모드 안에서는 `∫sin·cos = 0` 으로 사라지고 모드
    **사이**만 묶기 때문이다(CPT 와 같은 규칙).
    """
    d11, d12 = float(Dm[0, 0]), float(Dm[0, 1])
    d22, d66 = float(Dm[1, 1]), float(Dm[2, 2])
    a2, b2 = alpha * alpha, beta * beta
    p = a55 + d11 * a2 + d66 * b2
    q = (d12 + d66) * alpha * beta
    r = a44 + d22 * b2 + d66 * a2
    den = p * r - q * q
    if den <= 0.0:
        return float("nan")
    num = (r * a55 * a2 * (d11 * a2 + d66 * b2)
           + p * a44 * b2 * (d22 * b2 + d66 * a2)
           - q * q * (a55 * a2 + a44 * b2)
           + 2.0 * q * a55 * a44 * alpha * beta)
    return num / den


def half_waves(a: float, b: float, Dm: np.ndarray | None = None,
               basis: tuple[str, str] | None = None) -> tuple[float, float]:
    """두 방향에 들어가는 반파 수의 어림 — 짧은 변 방향이 1 이다 (§22.9).

    기하 종횡비와 유효 종횡비 중 큰 쪽에 그 방향에 나란한 변 쌍의 계수(`BASIS_WAVES`)를
    곱한다. 삼각 기저의 항수(`term_counts`)와 다항 기저의 차수(§26)가 함께 쓴다.
    """
    s = min(a, b)
    rx, ry = a / s, b / s
    if Dm is not None:
        ae, be = a / float(Dm[0, 0]) ** 0.25, b / float(Dm[1, 1]) ** 0.25
        se = min(ae, be)
        rx, ry = max(rx, ae / se), max(ry, be / se)
    if basis is not None:
        # 한 방향의 반파장은 **그 방향에 나란한 변**(다른 축의 변 쌍)의 구속이 정한다
        rx, ry = rx * BASIS_WAVES[basis[1]], ry * BASIS_WAVES[basis[0]]
    return rx, ry


def term_counts(a: float, b: float, base: int = RITZ_TERMS_BASE,
                Dm: np.ndarray | None = None,
                basis: tuple[str, str] | None = None) -> tuple[int, int]:
    """각 변에 쓸 항수 — 그 방향에 들어가는 **반파 수**에 비례해 준다 (§22.9).

    반파 수는 기하 종횡비가 아니라 **유효 종횡비** (a/b)·(D22/D11)^¼ 을 따르고, 긴 변이
    고정이면 반파장이 더 짧다(`BASIS_WAVES`). 기하 종횡비만 보던 규칙은 D22≫D11 인 긴 판과
    긴 변이 고정인 긴 판에서 지배 모드를 놓쳤다 — D22/D11=30 인 a/b=16 압축이 +41.5%,
    같은 재료 긴 변 고정 a/b=24 가 +193% 였다(비보수). `Dm`·`basis` 를 주지 않으면 등방·
    단순지지로 본다. 항수는 기하 규칙보다 **줄지 않는다** — 유효 종횡비가 더 작으면 기하
    종횡비를 쓴다. 그래서 고친 뒤의 기저가 고치기 전 기저를 품고, 값은 내려가기만 한다.
    """
    rx, ry = half_waves(a, b, Dm, basis)
    per = RITZ_TERMS_PER_AR * base / RITZ_TERMS_BASE
    m = min(RITZ_TERMS_CAP, max(base, int(np.ceil(per * rx))))
    n = min(RITZ_TERMS_CAP, max(base, int(np.ceil(per * ry))))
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


def stiffness(Dm: np.ndarray, a: float, b: float, m_terms: int, n_terms: int,
              transverse_shear: tuple[float, float] | None = None) -> np.ndarray:
    """변형에너지 행렬 K. D16/D26 이 모드를 커플링한다(m+p·n+q 둘 다 홀수).

    `transverse_shear=(A55, A44)` 를 주면 대각을 **정확한 FSDT 유효강성**으로 바꾼다(§23).
    A55/A44 블록은 전부 대각이고 D16/D26 은 모드 사이만 묶으므로, D16=D26=0 인 적층에서는
    대각 교체만으로 정확하다 — 비용이 CPT 와 같다. **D16/D26 이 있으면 정확하지 않다**
    (커플링이 φ 블록에 들어가 3MN 조립이 필요하다) — 부르는 쪽이 막는다.
    """
    d11, d12, d16 = Dm[0, 0], Dm[0, 1], Dm[0, 2]
    d22, d26 = Dm[1, 1], Dm[1, 2]
    d66 = Dm[2, 2]
    am = np.arange(1, m_terms + 1) * np.pi / a
    bn = np.arange(1, n_terms + 1) * np.pi / b
    AM, BN = np.meshgrid(am, bn, indexing="ij")
    if transverse_shear is None:
        diag = (d11 * AM ** 4 + 2.0 * (d12 + 2.0 * d66) * AM ** 2 * BN ** 2
                + d22 * BN ** 4)
    else:
        a55, a44 = transverse_shear
        diag = np.vectorize(lambda al, be: fsdt_mode_stiffness(Dm, a55, a44, al, be))(AM, BN)
    k = np.diag(((a * b / 4.0) * diag).ravel())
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


# 3장(w·φx·φy) 결합 풀이의 자유도 상한 — 비용이 (3MN)³ 으로 자란다.
# 2400 이면 한 번 푸는 데 단일 스레드 1.5~2.3초다(실측, §22.9 — 처음 적은 "0.3초쯤" 은
# 틀린 숫자였다). 넘으면 기저를 줄이고 `truncated` 와 수렴 간격으로 알린다.
RITZ_FSDT_DOF_CAP = 2400
RITZ_FSDT_TERMS_FLOOR = 6
# 상한이 걸렸을 때 긴 방향에 남기는 항수 — 유효 종횡비 1 마다. **실측으로 골랐다**(§22.9).
# 비틀림은 반파장을 줄인다 — [45/−45/45] 압축의 지배 지수가 유효 종횡비의 1.12~1.17배였다.
# 1.1 이면 그 모드를 놓쳐 +0.7%, 1.4 면 짧은 방향이 굶어 +1.4% 다(각적층 6종 × 종횡비
# 24~100, 같은 예산에서 가장 낮은 값 대비). 1.15~1.25 는 모두 +0.52% 안이다.
RITZ_FSDT_TERMS_PER_AR = 1.25


def fsdt_term_counts(Dm: np.ndarray, a: float, b: float
                     ) -> tuple[tuple[int, int], tuple[int, int], bool]:
    """3장 결합 풀이의 (거친 격자, 조밀 격자, 상한이 걸렸는가) — 결정론 (§22.9).

    상한이 걸리면 **긴 방향은 지배 모드를 담을 만큼만** 남기고 나머지를 짧은 방향에 준다.
    비틀림 적층의 오차는 짧은 방향 항수가 지배하는데(1/N 꼴로 느리게 준다), 긴 방향은
    모드를 담고 나면 더 줘도 값이 거의 안 움직인다. 두 변을 같은 비율로 줄이던 규칙은
    긴 방향이 먼저 모자라 모드를 놓쳤다 — [60/−60/60] a/b=36 압축 +3.6%, [75/−75/75] +18%.
    거친 격자는 조밀 격자에 **품기게** 잡는다 — 그래야 두 값의 차이가 수렴 간격이다.
    """
    coarse = term_counts(a, b, RITZ_TERMS_BASE, Dm)
    fine = term_counts(a, b, RITZ_PROBE_BASE, Dm)
    budget = RITZ_FSDT_DOF_CAP // 3
    if fine[0] * fine[1] <= budget:
        return coarse, fine, False
    i = 0 if fine[0] >= fine[1] else 1          # 긴 방향
    j = 1 - i
    eff = (a / float(Dm[0, 0]) ** 0.25, b / float(Dm[1, 1]) ** 0.25)
    need = min(RITZ_TERMS_CAP, int(np.ceil(RITZ_FSDT_TERMS_PER_AR * eff[i] / eff[j])))
    f, c = [0, 0], [0, 0]
    f[j] = max(RITZ_FSDT_TERMS_FLOOR, min(fine[j], budget // need))
    f[i] = min(fine[i], budget // f[j])
    c[i] = min(coarse[i], f[i])
    c[j] = min(coarse[j], -(-2 * f[j] // 3))    # 짧은 방향은 조밀 격자의 2/3 (올림)
    return (c[0], c[1]), (f[0], f[1]), True


def fsdt_full_matrices(Dm: np.ndarray, a55: float, a44: float, a: float, b: float,
                       m_terms: int, n_terms: int,
                       nx: float, ny: float, nxy: float) -> tuple[np.ndarray, np.ndarray]:
    """w·φx·φy 세 장을 모두 미지수로 둔 3MN 계 (계획서 §23.4).

    **D16/D26 이 있을 때만 필요하다.** 굽힘-비틀림 커플링은 회전(φ)의 비틀림 곡률을 통해
    **모드 사이**를 묶으므로 모드별 축약이 성립하지 않는다. A55/A44 블록과 w-φ 결합은 전부
    대각이고, Nxy 는 기하 행렬의 w 블록만 묶는다.

        κx = φx,x,  κy = φy,y,  κxy = φx,y + φy,x
        γxz = w,x + φx,  γyz = w,y + φy
        J[i,j] = ∫∫Φ_i Ψ_j = SCx[m_i,m_j]·SCy[n_i,n_j]      (Φ=sin·sin, Ψ=cos·cos)

    `Kxy` 는 [X,Y] 와 [Y,X] 두 자리에 모두 들어가므로 **목표 계수의 절반**을 담는다 —
    처음에 두 배를 넣어 비등방 에너지가 3.5% 틀렸고, 에너지 직접 적분으로 잡았다.
    """
    d11, d12, d16 = float(Dm[0, 0]), float(Dm[0, 1]), float(Dm[0, 2])
    d22, d26 = float(Dm[1, 1]), float(Dm[1, 2])
    d66 = float(Dm[2, 2])
    am = np.arange(1, m_terms + 1) * np.pi / a
    bn = np.arange(1, n_terms + 1) * np.pi / b
    AL, BE = np.meshgrid(am, bn, indexing="ij")
    al, be = AL.ravel(), BE.ravel()
    c = a * b / 4.0
    p = m_terms * n_terms
    zero = np.zeros((p, p))
    k_ww = np.diag(c * (a55 * al ** 2 + a44 * be ** 2))
    k_wx = np.diag(c * (a55 * al))
    k_wy = np.diag(c * (a44 * be))
    k_xx = np.diag(c * (a55 + d11 * al ** 2 + d66 * be ** 2))
    k_xy = np.diag(c * ((d12 + d66) * al * be))
    k_yy = np.diag(c * (a44 + d22 * be ** 2 + d66 * al ** 2))
    if abs(d16) + abs(d26) > 0.0:
        sc_x = _cos_sin(m_terms, m_terms, a).T
        sc_y = _cos_sin(n_terms, n_terms, b).T
        ones_m = np.ones((m_terms, m_terms))
        ones_n = np.ones((n_terms, n_terms))
        ai_bj = np.kron((am[:, None] * ones_m) * sc_x, (ones_n * bn[None, :]) * sc_y)
        ai_aj = np.kron((am[:, None] * am[None, :]) * sc_x, ones_n * sc_y)
        bi_bj = np.kron(ones_m * sc_x, (bn[:, None] * bn[None, :]) * sc_y)
        bi_aj = np.kron((ones_m * am[None, :]) * sc_x, (bn[:, None] * ones_n) * sc_y)
        k_xx = k_xx - 2.0 * d16 * ai_bj
        k_yy = k_yy - 2.0 * d26 * bi_aj
        k_xy = k_xy - d16 * ai_aj - d26 * bi_bj.T
    k = np.block([[k_ww, k_wx, k_wy],
                  [k_wx.T, k_xx, k_xy],
                  [k_wy.T, k_xy.T, k_yy]])
    g_ww = geometric(a, b, m_terms, n_terms, nx, ny, nxy)
    g = np.block([[g_ww, zero, zero], [zero, zero, zero], [zero, zero, zero]])
    return 0.5 * (k + k.T), 0.5 * (g + g.T)


def fsdt_coupled_multiplier(Dm: np.ndarray, a55: float, a44: float, a: float, b: float,
                            nx: float, ny: float, nxy: float) -> dict | None:
    """D16/D26 이 있는 적층의 **정확한** FSDT 좌굴 배수 — 두 격자로 수렴까지 낸다.

    조밀 격자에 좌굴 고유값이 없으면 None 이다. 거친 격자만 없으면 `buckling_multiplier` 와
    같은 약속으로 `multiplier_coarse` 를 비우고 간격을 1.0 으로 적는다(§22.10).
    """
    (m_c, n_c), (m_f, n_f), limited = fsdt_term_counts(Dm, a, b)
    out: dict = {"terms": [int(m_f), int(n_f)], "terms_coarse": [int(m_c), int(n_c)],
                 "dof": int(3 * m_f * n_f), "bound": "upper"}
    vals = {}
    for key, (mt, nt) in (("coarse", (m_c, n_c)), ("fine", (m_f, n_f))):
        k, g = fsdt_full_matrices(Dm, a55, a44, a, b, mt, nt, nx, ny, nxy)
        sol = _solve_pencil(k, g)
        if sol is None:
            return None
        mu, vecs = sol
        mask, _ = _signed_modes(mu)
        if not mask.any():
            if key == "fine":
                return None
            vals[key] = None
            continue
        sel = np.flatnonzero(mask)
        j = sel[np.argmax(mu[sel])]
        # 지배 모드는 **w 성분**에서 읽는다 (앞 MN 개)
        vals[key] = (float(1.0 / mu[j]),
                     _dominant_mode(vecs[: mt * nt, j], mt, nt), (mt, nt))
    (lam_f, mode_f, (mt_f, nt_f)) = vals["fine"]
    lam_c = None if vals["coarse"] is None else vals["coarse"][0]
    gap = 1.0 if lam_c is None else abs(lam_f - lam_c) / abs(lam_f)
    out.update({
        "multiplier": lam_f, "mode": mode_f,
        "multiplier_coarse": lam_c, "convergence_gap": gap,
        "converged": bool(gap <= RITZ_CONVERGENCE_WARN),
        "mode_at_basis_edge": bool(mode_f[0] >= RITZ_EDGE_FRACTION * mt_f
                                   or mode_f[1] >= RITZ_EDGE_FRACTION * nt_f),
        # 자유도 상한이 조밀 격자를 줄였는가 — 줄였으면 값은 수렴한 것이 아니다
        "truncated": limited,
    })
    return out


# ── 고정단 기저 (계획서 §24) ─────────────────────────────────────────────────
# X_m = cos((m−1)πx/L) − cos((m+1)πx/L) 는 양단에서 w=0·w′=0 을 만족하고 **대칭과 반대칭이
# 번갈아** 나온다(m=1 대칭, m=2 반대칭, …). 전단 좌굴은 대각 주름이라 반대칭 모드가 없으면
# 보이지 않는다 — `1 − cos(2mπx/L)` 처럼 대칭만 모은 기저는 `∫X′X = 0` 이라 **전단에 눈이
# 먼다**(1항 Ritz 와 같은 실패다).
BASIS_SIMPLE = "simply_supported"
BASIS_CLAMPED = "clamped"
# ── 혼합 경계 기저 (계획서 §25) ─────────────────────────────────────────────
# 한끝 고정·한끝 단순지지는 **반홀수 조화**다. 고정 끝에서 w=0·w′=0, 단순지지 끝에서
# w=0·w″=0 을 항마다 만족한다.
#     고정(0)–단순(L):  cos((2m−1)πx/2L) − cos((2m+1)πx/2L)
#     단순(0)–고정(L):  sin((2m−1)πx/2L) + sin((2m+1)πx/2L)
# 둘은 x → L−x 로 서로 겹친다((−1)^(m−1) 배). **한 축 거울상은 Nxy·D16·D26 의 부호를
# 뒤집는다** — 그래서 두 방향 모두 한쪽만 고정이면 어느 끝이 고정인지가 답을 바꾸고
# (CSCS ≠ CSSC), 둘을 한 기저로 접지 않는다. 두 축을 함께 뒤집는 것은 180° 회전이라 같은
# 판이다(CSSS ≡ SCSS) — S·C 16종은 서로 다른 판 10개다.
# 보 고유함수(cosh·sinh)를 쓰지 않은 까닭 — 고차에서 cosh 가 자리를 잃고 적분에 구적이
# 필요하다. 반홀수 조화는 적분이 전부 닫힌 꼴이다.
BASIS_CLAMPED_SIMPLE = "clamped_simple"
BASIS_SIMPLE_CLAMPED = "simple_clamped"
# 변 쌍(앞 글자 = 좌표 0 쪽 변) → 그 축의 기저
PAIR_BASIS = {"SS": BASIS_SIMPLE, "CC": BASIS_CLAMPED,
              "CS": BASIS_CLAMPED_SIMPLE, "SC": BASIS_SIMPLE_CLAMPED}
# 긴 변의 구속이 줄이는 반파장 — 그만큼 반파가 더 들어간다(`term_counts`, §22.9).
# 등방 긴 띠 압축의 반파장이 양변 단순 b, 한 변 고정 0.79b, 양변 고정 0.66b 다
# (좌굴 계수 4.00·5.41·6.97 의 자리). 역수 1.27·1.51 을 내림해 쓴다 — 조밀 격자가 1.5배라
# 모자라지 않는다(실측 — 곱이 96 까지일 때 Lévy 정해 대비 최대 +3.4e-4).
BASIS_WAVES = {BASIS_SIMPLE: 1.0, BASIS_CLAMPED_SIMPLE: 1.25,
               BASIS_SIMPLE_CLAMPED: 1.25, BASIS_CLAMPED: 1.5}


def _harmonics(m: int, basis: str) -> tuple[tuple[float, float, str], ...]:
    """기저 함수를 (계수, 조화수, sin|cos) 합으로 돌려준다. 조화수 h 의 파수는 hπ/L 이다."""
    if basis == BASIS_CLAMPED:
        return ((1.0, m - 1, "cos"), (-1.0, m + 1, "cos"))
    if basis == BASIS_CLAMPED_SIMPLE:
        return ((1.0, m - 0.5, "cos"), (-1.0, m + 0.5, "cos"))
    if basis == BASIS_SIMPLE_CLAMPED:
        return ((1.0, m - 0.5, "sin"), (1.0, m + 0.5, "sin"))
    return ((1.0, m, "sin"),)


def _derive(coeff: float, k: float, kind: str, order: int) -> tuple[float, str]:
    """cos → −k·sin → −k²·cos ; sin → k·cos → −k²·sin"""
    for _ in range(order):
        if kind == "cos":
            coeff, kind = -coeff * k, "sin"
        else:
            coeff, kind = coeff * k, "cos"
    return coeff, kind


def _int_cc(i: float, j: float, length: float) -> float:
    if i == j == 0:
        return length
    return length / 2.0 if i == j else 0.0


def _int_ss(i: float, j: float, length: float) -> float:
    return length / 2.0 if (i == j and i > 0) else 0.0


def _int_sc(i: float, j: float, length: float) -> float:
    """∫₀^L sin(iπx/L)cos(jπx/L)dx = (L/2π)·[(1−cos sπ)/s + (1−cos dπ)/d],  s=i+j, d=i−j.

    한 축의 조화수는 전부 정수이거나 전부 반홀수라 s·d 는 언제나 정수다.
    **정수 조화**(SS·CC)는 s·d 의 홀짝이 같다 — 둘 다 살거나 둘 다 죽는다 → (L/π)·2i/(i²−j²).
    **반홀수 조화**(CS·SC)는 홀짝이 다르다 — 언제나 **하나만** 산다 → (L/π)/s 또는 (L/π)/d.
    정수 쪽은 §24 의 식을 글자 그대로 남겼다 — 기존 행렬이 비트까지 같아야 하기 때문이다.
    """
    if i == 0:
        return 0.0
    s, d = int(round(i + j)), int(round(i - j))
    if s % 2 and d % 2:
        return (length / np.pi) * 2.0 * i / (i * i - j * j)
    if s % 2:
        return (length / np.pi) / s
    if d % 2:
        return (length / np.pi) / d
    return 0.0


def _pair(hm, hp, length: float, d_m: int, d_p: int) -> float:
    total = 0.0
    for c_m, i_m, t_m in hm:
        for c_p, i_p, t_p in hp:
            k_m, k_p = i_m * np.pi / length, i_p * np.pi / length
            a_m, s_m = _derive(c_m, k_m, t_m, d_m)
            a_p, s_p = _derive(c_p, k_p, t_p, d_p)
            if s_m == "cos" and s_p == "cos":
                val = _int_cc(i_m, i_p, length)
            elif s_m == "sin" and s_p == "sin":
                val = _int_ss(i_m, i_p, length)
            elif s_m == "sin":
                val = _int_sc(i_m, i_p, length)
            else:
                val = _int_sc(i_p, i_m, length)
            total += a_m * a_p * val
    return total


def _axis_matrices(terms: int, length: float, basis: str) -> dict[tuple[int, int], np.ndarray]:
    """한 방향의 1차원 적분 행렬들 — (미분차수_좌, 미분차수_우) 로 꺼낸다."""
    hs = [_harmonics(m, basis) for m in range(1, terms + 1)]
    out: dict[tuple[int, int], np.ndarray] = {}
    for dl, dr in ((0, 0), (1, 1), (2, 2), (2, 0), (1, 0), (2, 1)):
        out[(dl, dr)] = np.array(
            [[_pair(hs[i], hs[j], length, dl, dr) for j in range(terms)]
             for i in range(terms)])
    return out


def basis_matrices(Dm: np.ndarray, a: float, b: float, m_terms: int, n_terms: int,
                   nx: float, ny: float, nxy: float,
                   basis: str | tuple[str, str]) -> tuple[np.ndarray, np.ndarray]:
    """일반 기저(단순지지·고정단·혼합)의 CPT 강성·기하 행렬.

    기저를 바꿔도 조립은 같다 — 1차원 적분 행렬의 Kronecker 곱이다. 단순지지 기저로 부르면
    §22 의 `stiffness`/`geometric` 과 **같은 값**이 나온다(시험이 그것을 본다). 그래서 고정단을
    위해 물리를 다시 쓰지 않는다.

    `basis` 를 `(x축 기저, y축 기저)` 로 주면 **축마다 다른 기저**를 쓴다(§25) — 조립이 기저를
    모르므로 혼합 경계가 따로 물리를 갖지 않는다. 문자열 하나면 두 축에 같은 기저다.
    """
    d11, d12, d16 = float(Dm[0, 0]), float(Dm[0, 1]), float(Dm[0, 2])
    d22, d26 = float(Dm[1, 1]), float(Dm[1, 2])
    d66 = float(Dm[2, 2])
    basis_x, basis_y = (basis, basis) if isinstance(basis, str) else basis
    ax = _axis_matrices(m_terms, a, basis_x)
    by = _axis_matrices(n_terms, b, basis_y)
    k = (d11 * np.kron(ax[(2, 2)], by[(0, 0)])
         + d22 * np.kron(ax[(0, 0)], by[(2, 2)])
         + d12 * (np.kron(ax[(2, 0)], by[(2, 0)].T)
                  + np.kron(ax[(2, 0)].T, by[(2, 0)]))
         + 4.0 * d66 * np.kron(ax[(1, 1)], by[(1, 1)])
         + 4.0 * d16 * np.kron(ax[(2, 1)], by[(1, 0)].T)
         + 4.0 * d26 * np.kron(ax[(1, 0)].T, by[(2, 1)]))
    g = nx * np.kron(ax[(1, 1)], by[(0, 0)]) + ny * np.kron(ax[(0, 0)], by[(1, 1)])
    if nxy != 0.0:
        shear = 2.0 * nxy * np.kron(ax[(1, 0)], by[(1, 0)].T)
        g = g + 0.5 * (shear + shear.T)
    return 0.5 * (k + k.T), 0.5 * (g + g.T)


def clamped_multiplier(Dm: np.ndarray, a: float, b: float,
                       nx: float, ny: float, nxy: float) -> dict | None:
    """4변 고정단(CCCC) 다항 Ritz 좌굴 배수 — 두 격자로 수렴까지 낸다 (§24).

    검증 — 등방 정사각 압축 k → **10.07**(문헌), 전단 k_s → 14.65(문헌 14.6~14.71 범위,
    Ritz 상계라 참값은 이 아래), 고정단 무한띠 전단 k_s → 9.06(문헌 8.98).
    현재 1항 Ritz 경로는 압축 k=10.74 로 **+6.6% 비보수**였다.
    """
    return basis_multiplier(Dm, a, b, nx, ny, nxy, BASIS_CLAMPED)


def basis_multiplier(Dm: np.ndarray, a: float, b: float,
                     nx: float, ny: float, nxy: float,
                     basis: str | tuple[str, str]) -> dict | None:
    """일반 기저의 다항 Ritz 좌굴 배수 — 두 격자로 수렴까지 낸다 (§24·§25).

    `basis` 는 `(x축 기저, y축 기저)` 다 — `PAIR_BASIS` 가 변 쌍(SS·CC·CS·SC)을 기저로 옮긴다.
    검증(§25) — 한 축이 단순지지면 Lévy 분리가 되어 **정해**가 있다: 등방 정사각에서 하중변
    고정 k=6.7432, 비하중변 고정 7.6913, 한 변만 고정 4.8471·5.7402 를 선점법 정해와 맞댔다.
    전단과 비등방은 정해가 없어 **다른 기저**(다항식)의 Ritz 와 맞댔다 — 두 기저가 같은
    버그를 나눠 갖지 않는다.
    """
    axes = (basis, basis) if isinstance(basis, str) else tuple(basis)
    m_c, n_c = term_counts(a, b, RITZ_TERMS_BASE, Dm, axes)
    m_f, n_f = term_counts(a, b, RITZ_PROBE_BASE, Dm, axes)
    res: dict = {"terms": [int(m_f), int(n_f)], "terms_coarse": [int(m_c), int(n_c)],
                 "dof": int(m_f * n_f), "bound": "upper",
                 "basis": basis if isinstance(basis, str) else list(basis),
                 "truncated": bool(max(m_f, n_f) >= RITZ_TERMS_CAP)}
    got: dict = {}
    for tag, (mt, nt) in (("coarse", (m_c, n_c)), ("fine", (m_f, n_f))):
        k, g = basis_matrices(Dm, a, b, mt, nt, nx, ny, nxy, basis)
        sol = _solve_pencil(k, g)
        if sol is None:
            return None
        mu, vecs = sol
        entry = {}
        pos, neg = _signed_modes(mu)
        for key, mask, pick in (("positive", pos, np.argmax), ("negative", neg, np.argmin)):
            if not mask.any():
                entry[key] = None
                continue
            sel = np.flatnonzero(mask)
            j = sel[pick(mu[sel])]
            entry[key] = {"multiplier": float(1.0 / mu[j]),
                          "mode": list(_dominant_mode(vecs[:, j], mt, nt))}
        got[tag] = (entry, (mt, nt))
    fine, (mt_f, nt_f) = got["fine"]
    coarse, _ = got["coarse"]
    worst = 0.0
    for key in ("positive", "negative"):
        f, c = fine.get(key), coarse.get(key)
        if f is None:
            res[key] = None
            continue
        # 거친 격자가 이 부호의 좌굴을 **아예 담지 못할** 수 있다 — 인장이 섞이면 주름 파장이
        # 짧아진다(§22.10). 그때 거친 배수는 ∞ 라 간격을 잴 수 없다. 잴 수 없는 것을 0 으로
        # 두면 수렴했다는 말이 되므로 **1.0(100%)** 으로 적고 `multiplier_coarse` 를 비운다
        gap = (1.0 if c is None else
               abs(f["multiplier"] - c["multiplier"]) / abs(f["multiplier"]))
        worst = max(worst, gap)
        res[key] = {**f, "multiplier_coarse": None if c is None else c["multiplier"],
                    "convergence_gap": gap,
                    "mode_at_basis_edge": bool(
                        f["mode"][0] >= RITZ_EDGE_FRACTION * mt_f
                        or f["mode"][1] >= RITZ_EDGE_FRACTION * nt_f)}
    res["convergence_gap"] = worst
    res["converged"] = bool(worst <= RITZ_CONVERGENCE_WARN)
    return res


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


def _signed_modes(mu: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """고유값 μ 에서 (양의 가지, 음의 가지) 를 고른다 — 0 판정은 max|μ| 에 견준다.

    λ = 1/μ 이고 μ 는 하중에 비례한다. 하중을 s 배 하면 스펙트럼 전체가 s 배가 되므로 바닥도
    함께 움직여야 λ·s 가 변하지 않는다(`RITZ_EIG_REL_FLOOR`). 하중이 전부 0 이면 μ 도 전부
    0 이라 어느 가지도 없다.
    """
    floor = RITZ_EIG_REL_FLOOR * float(np.max(np.abs(mu)))
    return mu > floor, mu < -floor


def _dominant_mode(vec: np.ndarray, m_terms: int, n_terms: int) -> tuple[int, int]:
    flat = int(np.argmax(np.abs(vec)))
    return flat // n_terms + 1, flat % n_terms + 1


def critical_multiplier(Dm: np.ndarray, a: float, b: float,
                        nx: float, ny: float, nxy: float,
                        m_terms: int, n_terms: int,
                        transverse_shear: tuple[float, float] | None = None) -> dict | None:
    """주어진 하중 집합을 λ 배 하면 좌굴한다 — 양·음 두 방향의 최소 λ.

    전단은 방향이 있어 D16/D26 이 있으면 +Nxy 와 −Nxy 의 임계값이 다르다(실측 최대 7.7배).
    """
    k = stiffness(Dm, a, b, m_terms, n_terms, transverse_shear=transverse_shear)
    g = geometric(a, b, m_terms, n_terms, nx, ny, nxy)
    out = _solve_pencil(k, g)
    if out is None:
        return None
    mu, vecs = out
    res: dict = {"dof": int(m_terms * n_terms), "terms": [int(m_terms), int(n_terms)]}
    pos, neg = _signed_modes(mu)
    for key, mask, pick in (("positive", pos, np.argmax), ("negative", neg, np.argmin)):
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
                        nx: float, ny: float, nxy: float,
                        transverse_shear: tuple[float, float] | None = None) -> dict | None:
    """두 격자로 풀어 값과 **수렴 간격**을 함께 낸다.

    Ritz 는 상계다 — 참값은 보고값 **아래**다. 비등방(D16≠0)은 사인 기저가 비틀림 커플링을
    잘 못 담아 M=N=64 에서도 값이 움직인다. 한 격자만 쓰면 그 사실이 응답에서 사라진다.

    꼭대기의 `convergence_gap`·`converged` 는 **두 가지 중 나쁜 쪽**이다. 한 가지만 보고하는
    자리는 그 가지의 `convergence_gap` 을 읽어야 한다 — 압축에 전단을 조금 섞으면 반대 가지는
    인장이 지배하는 다른 하중 경우라, 그쪽 사정이 주어진 가지의 답을 가린다(§22.10).
    """
    m_c, n_c = term_counts(a, b, RITZ_TERMS_BASE, Dm)
    m_f, n_f = term_counts(a, b, RITZ_PROBE_BASE, Dm)
    coarse = critical_multiplier(Dm, a, b, nx, ny, nxy, m_c, n_c,
                                 transverse_shear=transverse_shear)
    fine = critical_multiplier(Dm, a, b, nx, ny, nxy, m_f, n_f,
                               transverse_shear=transverse_shear)
    if coarse is None or fine is None:
        return None
    res: dict = {
        "transverse_shear": transverse_shear is not None,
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
        # 거친 격자가 이 부호를 담지 못하면 간격을 잴 수 없다 — `basis_multiplier` 와 같은
        # 약속으로 1.0 을 적고 `multiplier_coarse` 를 비운다(§22.10)
        gap = (1.0 if c is None else
               abs(f["multiplier"] - c["multiplier"]) / abs(f["multiplier"]))
        worst = max(worst, gap)
        res[key] = {
            "multiplier": f["multiplier"],
            "mode": f["mode"],
            "multiplier_coarse": None if c is None else c["multiplier"],
            "convergence_gap": gap,
            "mode_at_basis_edge": bool(
                f["mode"][0] >= RITZ_EDGE_FRACTION * fine["terms"][0]
                or f["mode"][1] >= RITZ_EDGE_FRACTION * fine["terms"][1]),
        }
    res["convergence_gap"] = worst
    res["converged"] = bool(worst <= RITZ_CONVERGENCE_WARN)
    res["bound"] = "upper"
    return res
