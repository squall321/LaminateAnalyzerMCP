# 균열성장 — Paris 법칙·문턱·응력비 효과·파면 러프니스 지표 (계획서 §20.4, B등급)
"""**이 모듈 전체가 B등급이다.** 식의 모양은 문헌 확립이지만 값이 **시험 피팅 상수**에
종속된다 — C·m·ΔK_th·γ·Hurst 지수가 모두 그렇다. 그래서 §19.23 의 d0/a0 와 같은 대우를
한다. 상수가 없으면 값을 아예 내지 않고, 있으면 `confidence:
requires_fitted_constants` 를 달아 폐형해값과 갈라 보고한다.

    da/dN = C(ΔK)^m                        Paris
    N = [a₀^(1−m/2) − a_f^(1−m/2)] / [C(YΔσ√π)^m(m/2 − 1)]      (m ≠ 2)
    a_th = (1/π)(ΔK_th/YΔσ)²               문턱 아래면 자라지 않는다
    ΔK_eq = ΔK/(1−R)^(1−γ)                 Walker 응력비 보정
    σ_h(L) = σ₀(L/L₀)^H                    자기아핀 파면 (H = Hurst)

**m = 2 는 0/0 이다.** §20.2 의 느린 균열성장과 **똑같은 함정**이다 — 분자와 분모가 함께
0 으로 가고 극한은 N = ln(a_f/a₀)/[C(YΔσ√π)²] 로 유한하다(수치적분과 9.3607047e-05 로
일치). 거듭제곱식을 그대로 두면 ZeroDivisionError 가 E501 로 샌다. 실제 금속은 m≈3~4 라
드문 자리지만, '드물다' 가 '안 나온다' 는 아니다.

**러프니스는 예측식이 아니다.** 파면 거칠기 → 인성을 예측하는 확립된 폐형해는 없다.
자기아핀 척도법칙 σ_h(L) = σ₀(L/L₀)^H 는 **측정한 파면을 되읽는 지표**다 — H 가 어느
범위냐로 지배 기구를 가늠한다. 그래서 이 모듈은 인성을 내지 않고 척도 거칠기와 그것이
가리키는 영역만 낸다. 사용자가 러프니스로 수명을 예측하려 하면 그것이 불가능하다고 말한다.

**응력-수명(S-N)과 다른 질문이다.** 이 서버의 estimate_fatigue_life·estimate_spectrum_life
는 응력-수명(Goodman + S-N, Miner)이고 이쪽은 손상허용(균열성장)이다. **같은 부품에서
두 답이 자릿수로 갈릴 수 있고**, 그때는 짧은 쪽이 지배한다 — 초기 결함이 있다고 보는지
없다고 보는지가 다르기 때문이다.
"""
from __future__ import annotations

import math

# |m − 2| 가 이보다 작으면 적분이 0/0 이라 로그 가지를 쓴다 (§20.2 와 같은 처분)
PARIS_LOG_BAND = 1.0e-8
# 금속의 Paris 지수는 보통 2~6 — 밖이면 피팅을 다시 보라고 알린다
PARIS_M_TYPICAL = (2.0, 6.0)
# 자기아핀 파면의 Hurst 지수 — 문헌 보고는 대체로 이 범위다
HURST_TYPICAL = (0.6, 0.9)
CONFIDENCE = "requires_fitted_constants"


def paris_rate(c_coeff: float, m: float, delta_k: float,
               delta_k_th: float | None = None) -> dict | None:
    """da/dN = C(ΔK)^m. 문턱을 주면 그 아래에서 0 을 낸다."""
    if c_coeff <= 0.0 or m <= 0.0 or delta_k < 0.0:
        return None
    if delta_k_th is not None and delta_k_th > 0.0 and delta_k <= delta_k_th:
        return {"da_dN": 0.0, "below_threshold": True, "confidence": CONFIDENCE,
                "definition": "ΔK ≤ ΔK_th — 문턱 아래라 자라지 않는다(공학적 0)"}
    return {"da_dN": c_coeff * delta_k ** m, "below_threshold": False,
            "confidence": CONFIDENCE,
            "definition": "da/dN = C(ΔK)^m. C·m 은 재료·환경·응력비 실측 피팅 상수다"}


def threshold_flaw_size(delta_k_th: float, y_factor: float,
                        delta_sigma: float) -> float | None:
    """a_th = (1/π)(ΔK_th/YΔσ)² — 이보다 작은 결함은 이 하중폭에서 자라지 않는다."""
    if delta_k_th <= 0.0 or y_factor <= 0.0 or delta_sigma <= 0.0:
        return None
    return (delta_k_th / (y_factor * delta_sigma)) ** 2 / math.pi


def walker_equivalent(delta_k: float, stress_ratio: float, gamma: float) -> float | None:
    """ΔK_eq = ΔK/(1−R)^(1−γ) — 응력비 R 효과의 Walker 보정. γ=1 이면 보정 없음."""
    if delta_k < 0.0 or not (-1.0 < stress_ratio < 1.0) or not (0.0 < gamma <= 1.0):
        return None
    return delta_k / (1.0 - stress_ratio) ** (1.0 - gamma)


def paris_cycles(c_coeff: float, m: float, y_factor: float, delta_sigma: float,
                 a_initial: float, a_final: float) -> dict | None:
    """a₀ → a_f 까지의 반복 수. m = 2 는 로그 가지다(§20.2 와 같은 0/0)."""
    if min(c_coeff, m, y_factor, delta_sigma, a_initial, a_final) <= 0.0:
        return None
    if a_final <= a_initial:
        return {"cycles": 0.0, "branch": "already_at_final",
                "reason": "a_f ≤ a₀ — 자랄 구간이 없다", "confidence": CONFIDENCE}
    k = c_coeff * (y_factor * delta_sigma * math.sqrt(math.pi)) ** m
    if k <= 0.0:
        return None
    if abs(m - 2.0) < PARIS_LOG_BAND:
        n_cyc = math.log(a_final / a_initial) / k
        branch = "logarithmic"
    else:
        p = 1.0 - m / 2.0
        n_cyc = (a_initial ** p - a_final ** p) / (k * (m / 2.0 - 1.0))
        branch = "power"
    return {
        "cycles": n_cyc,
        "branch": branch,
        "confidence": CONFIDENCE,
        "definition": ("da/dN = C(ΔK)^m 을 a₀ → a_f 로 적분한 폐형해. m=2 에서는 거듭제곱식이 "
                       "0/0 이라 N = ln(a_f/a₀)/[C(YΔσ√π)²] 로 간다(유한하다 — §20.2 의 "
                       "느린 균열성장과 같은 함정이다)"),
    }


def roughness_scaling(sigma_0: float, length_ratio: float, hurst: float) -> dict | None:
    """자기아핀 파면 거칠기 σ_h(L) = σ₀(L/L₀)^H.

    **예측식이 아니다.** 측정한 파면에서 H 를 읽어 지배 기구를 가늠하는 지표다 —
    이 값으로 인성이나 수명을 내지 않는다.
    """
    if sigma_0 <= 0.0 or length_ratio <= 0.0 or not (0.0 < hurst < 1.0):
        return None
    return {
        "sigma_h": sigma_0 * length_ratio ** hurst,
        "length_ratio": length_ratio,
        "hurst": hurst,
        "confidence": CONFIDENCE,
        "definition": ("σ_h(L) = σ₀(L/L₀)^H — 자기아핀 척도법칙. H 는 측정한 파면에서 읽는 "
                       "값이고 **이 식으로 인성·수명을 예측할 수 없다**. 파면을 되읽는 "
                       "지표로만 쓴다"),
    }


def roughness_regime(hurst: float) -> dict:
    """측정한 Hurst 지수가 가리키는 영역. 경계는 눈금이고 물리적 문턱이 아니다."""
    if not (0.0 < hurst < 1.0):
        return {"regime": None, "reason": "H 는 0 과 1 사이여야 한다"}
    lo, hi = HURST_TYPICAL
    if hurst < lo:
        regime = "smooth_or_brittle_cleavage"
        note = "매끄러운 파면 — 취성 쪼개짐·계면 박리처럼 에너지 소산이 작은 기구를 가리킨다"
    elif hurst > hi:
        regime = "rough_or_highly_dissipative"
        note = "거친 파면 — 섬유 브리징·큰 소성 소산처럼 에너지를 많이 쓰는 기구를 가리킨다"
    else:
        regime = "typical_self_affine"
        note = f"문헌 보고가 몰려 있는 범위({lo}~{hi})다 — 특별한 기구를 가리키지 않는다"
    return {
        "regime": regime, "hurst": hurst, "note": note,
        "confidence": CONFIDENCE,
        "definition": ("H 는 파면 프로파일의 자기아핀 지수다. 이 분류는 **되읽기용 눈금**이고 "
                       "경계가 물리적 문턱이 아니다 — H 하나로 기구를 단정하지 말 것"),
    }
