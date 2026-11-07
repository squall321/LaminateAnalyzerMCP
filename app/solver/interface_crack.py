# 복합재·계면 균열 — 직교이방 G–K·혼합모드 분배·진동 특이성·R-곡선 (계획서 §20.3)
"""§20.1 이 막아 둔 자리다. 고전 LEFM 의 K 식은 등방 가정이라 섬유 복합재와 이종 계면에는
쓸 수 없는데, 그 둘에 쓸 수 있는 폐형해가 따로 있다.

**① 직교이방 선단 (Sih–Paris–Irwin).** 같은 K 라도 G 는 적층각에 따라 크게 다르다.

    G_I = K_I² · √(a₁₁a₂₂/2) · √( √(a₂₂/a₁₁) + (2a₁₂ + a₆₆)/(2a₁₁) )

등방을 넣으면 **정확히 K²/E 로 환원된다**(sympy 로 확인). T300/에폭시에 섬유방향 균열이면
같은 K 에서 G 가 등방 대비 4.66배다 — 등방 식을 쓰면 그만큼 틀린다.

**② 혼합모드 분배.** ψ = atan(K_II/K_I) 와 멱법칙 (G_I/G_Ic)^α + (G_II/G_IIc)^β = 1.
Benzeggagh–Kenane 은 free_edge.py 에 이미 있어 그것을 쓴다.

**③ 이종 계면의 진동 특이성.** Dundurs β ≠ 0 이면 선단 특이성이 r^(−1/2+iε) 로 **진동**한다.

    ε = (1/2π)·ln[(1−β)/(1+β)],   cosh²(πε) = 1/(1−β²)   (수치 15자리 확인)

그 결과 **모드비가 재료 상수가 아니다** — 기준길이 ℓ 에 따라 바뀐다.

    ψ(ℓ₂) − ψ(ℓ₁) = ε·ln(ℓ₂/ℓ₁)        (규약과 무관하게 정확하다)

CFRP/수지 계면은 β=0.220·ε=−0.0712 라 기준길이를 1000배 바꾸면 모드비가 **28도** 움직인다.
그래서 이 모듈은 모드비를 낼 때 **기준길이를 반드시 함께 낸다.**

**④ R-곡선(섬유 브리징).** 박리 선단 뒤에서 섬유가 두 면을 잇고 있으면 자라는 동안 저항이
오른다. 정상상태 브리징 ERR 은 브리징 법칙의 면적이다.

    G_R(Δa) = G_c + ΔG_b·(1 − exp(−Δa/ℓ_b))      접근형(시험 피팅 ℓ_b·ΔG_b)

브리징 법칙은 시험에서 오는 것이라 **B등급**이다 — 분리 보고하고 피팅 상수임을 알린다.
"""
from __future__ import annotations

import math

# Dundurs β 가 이보다 크면 진동 특이성 때문에 모드비가 기준길이에 민감해진다
BETA_OSCILLATION_WARN = 0.02
# 모드비 보고의 기준길이 기본값 비율 — 균열 길이의 이 배수를 쓴다(고정, 결정론)
DEFAULT_REFERENCE_FRACTION = 0.01


def plane_stress_compliance(e1: float, e2: float, g12: float,
                            nu12: float) -> tuple[float, float, float, float]:
    """평면응력 컴플라이언스 (a11, a22, a12, a66)."""
    return 1.0 / e1, 1.0 / e2, -nu12 / e1, 1.0 / g12


def orthotropic_g_over_k2(e1: float, e2: float, g12: float, nu12: float) -> float | None:
    """Sih–Paris–Irwin 계수 — G_I = (이 값)·K_I². 등방이면 정확히 1/E 다.

    균열이 1축(섬유방향)을 따라 있고 하중이 2축 방향인 표준 배치다. 축을 바꿔 보려면
    e1·e2 를 바꿔 넣고 nu12 를 ν21 = ν12·E2/E1 로 바꾼다.
    """
    if min(e1, e2, g12) <= 0.0:
        return None
    a11, a22, a12, a66 = plane_stress_compliance(e1, e2, g12, nu12)
    inner = math.sqrt(a22 / a11) + (2.0 * a12 + a66) / (2.0 * a11)
    if inner <= 0.0:
        return None
    return math.sqrt(a11 * a22 / 2.0) * math.sqrt(inner)


def orthotropic_k_from_g(g: float, e1: float, e2: float, g12: float,
                         nu12: float) -> float | None:
    """G 에서 K 를 거꾸로 — 박리 도구들이 내는 G 를 K 로 옮길 때 쓴다."""
    coeff = orthotropic_g_over_k2(e1, e2, g12, nu12)
    if coeff is None or coeff <= 0.0 or g < 0.0:
        return None
    return math.sqrt(g / coeff)


def oscillation_index(beta: float) -> float | None:
    """ε = (1/2π)·ln[(1−β)/(1+β)]. β=0(동일 재료)이면 정확히 0 이다."""
    if not (-1.0 < beta < 1.0):
        return None
    return math.log((1.0 - beta) / (1.0 + beta)) / (2.0 * math.pi)


def oscillation_cosh_sq(beta: float) -> float | None:
    """cosh²(πε) = 1/(1−β²) — 계면 균열 G–K 관계에 들어가는 인자다."""
    if not (-1.0 < beta < 1.0):
        return None
    return 1.0 / (1.0 - beta * beta)


def mixity_shift(epsilon: float, length_1: float, length_2: float) -> float | None:
    """Δψ = ε·ln(ℓ₂/ℓ₁) [rad] — 기준길이를 바꾸면 모드비가 이만큼 움직인다.

    **K 의 정규화 규약과 무관하게 정확하다.** 그래서 계면 균열에서 이 서버가 자신 있게
    낼 수 있는 양이다 — 절대 모드비는 규약에 따라 달라지므로 기준길이와 함께만 뜻이 있다.
    """
    if length_1 <= 0.0 or length_2 <= 0.0:
        return None
    return epsilon * math.log(length_2 / length_1)


def interface_g_from_k(k_magnitude: float, beta: float, e_bar_1: float,
                       e_bar_2: float) -> dict | None:
    """계면 균열의 G = |K|²/(E*·cosh²(πε)), 1/E* = ½(1/Ē₁ + 1/Ē₂).

    **규약을 밝혀 둔다.** 문헌에는 cosh² 를 K 의 정의 안으로 넣는 쪽도 있어 같은 기호가
    다른 양을 뜻한다. 이 함수는 β=0 에서 균질 결과 |K|²/Ē 로 환원되는 규약을 쓴다
    (시험으로 고정). 외부에서 받은 K 는 어느 규약인지 확인해야 한다.
    """
    if min(e_bar_1, e_bar_2) <= 0.0 or not (-1.0 < beta < 1.0) or k_magnitude < 0.0:
        return None
    e_star = 2.0 / (1.0 / e_bar_1 + 1.0 / e_bar_2)
    cosh2 = oscillation_cosh_sq(beta)
    return {
        "G": k_magnitude * k_magnitude / (e_star * cosh2),
        "E_star": e_star,
        "cosh_sq_pi_eps": cosh2,
        "convention": ("G = |K|²/(E*·cosh²(πε)), 1/E* = ½(1/Ē₁+1/Ē₂). β=0 에서 균질 "
                       "|K|²/Ē 로 환원된다. 문헌에 cosh² 를 K 정의에 넣는 규약도 있으니 "
                       "외부 K 를 받을 때 어느 쪽인지 확인할 것"),
    }


def power_law_index(g_i: float, g_ii: float, g_ic: float, g_iic: float,
                    alpha: float = 1.0, beta_exp: float = 1.0) -> float | None:
    """혼합모드 멱법칙 지수 (G_I/G_Ic)^α + (G_II/G_IIc)^β — 1 이면 임계다."""
    if g_ic <= 0.0 or g_iic <= 0.0 or min(g_i, g_ii) < 0.0:
        return None
    if min(alpha, beta_exp) <= 0.0:
        return None
    return (g_i / g_ic) ** alpha + (g_ii / g_iic) ** beta_exp


def mode_mixity_from_g(g_i: float, g_ii: float) -> dict | None:
    """에너지 기준 모드비 — 박리 도구들이 내는 G_I·G_II 에서 바로 읽는다."""
    tot = g_i + g_ii
    if tot <= 0.0:
        return None
    return {
        "mode_II_fraction": g_ii / tot,
        "phase_angle_deg": math.degrees(math.atan2(math.sqrt(max(g_ii, 0.0)),
                                                   math.sqrt(max(g_i, 0.0)))),
        "definition": ("ψ_G = atan√(G_II/G_I) — 에너지 분율 기준이다. 응력확대계수 기준 "
                       "ψ_K = atan(K_II/K_I) 와 등방 균질에서 일치하지만 이종 계면에서는 "
                       "진동 특이성 때문에 기준길이에 의존한다"),
    }


def r_curve_bridging(g_c: float, delta_g_bridging: float, bridging_length: float,
                     delta_a: float) -> dict | None:
    """R-곡선 접근형 G_R(Δa) = G_c + ΔG_b(1 − exp(−Δa/ℓ_b)).

    **B등급이다.** ΔG_b·ℓ_b 는 브리징 법칙에서 오는 시험 피팅 상수다 — 형태는 물리적으로
    옳지만(단조 증가·정상상태 포화) 값은 실측에서만 온다.
    """
    if g_c <= 0.0 or delta_g_bridging < 0.0 or bridging_length <= 0.0 or delta_a < 0.0:
        return None
    frac = 1.0 - math.exp(-delta_a / bridging_length)
    return {
        "G_R": g_c + delta_g_bridging * frac,
        "G_steady_state": g_c + delta_g_bridging,
        "saturation_fraction": frac,
        "toughening_ratio": (g_c + delta_g_bridging * frac) / g_c,
        "definition": ("G_R(Δa) = G_c + ΔG_b(1 − exp(−Δa/ℓ_b)). Δa→0 이면 G_c(개시), "
                       "Δa ≫ ℓ_b 면 정상상태 G_c + ΔG_b 다. **ΔG_b·ℓ_b 는 시험 피팅 상수**이고 "
                       "지수 접근형은 모양을 맞춘 것이라 다른 법칙도 같은 두 극한을 준다"),
        "confidence": "requires_fitted_constants",
    }
