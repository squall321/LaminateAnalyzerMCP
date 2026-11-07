# 취성 파괴 — 임계 결함크기·Weibull 강도 산포·느린 균열성장 (계획서 §20.2)
"""폴더블 UTG 의 실제 지배 파손은 **결함에서 시작하는 취성 파괴**다. 강도가 하나의 값이
아니라 산포이고, 습도 속에서 하중을 견디는 동안 균열이 천천히 자란다.

    a_c = (1/π)(K_Ic/Yσ)²                   임계 결함크기 — 이보다 크면 즉시 깨진다
    σ_c = K_Ic/(Y√(πa))                     임계 응력 — a_c 의 역함수(정확히 서로 역이다)
    P_f = 1 − exp[−(σ/σ₀)^m·(V/V₀)]         Weibull 2모수 — σ=σ₀·V=V₀ 에서 1−1/e
    σ₁/σ₂ = (V₂/V₁)^(1/m)                   체적 효과 — 큰 것이 약하다
    da/dt = A(K_I/K_Ic)^n                   느린 균열성장(응력부식) — 유리는 n≈15~40

느린 균열성장을 a₀ → a_c 로 적분하면 파괴까지의 시간이 폐형해로 나온다.

    t_f = [a₀^(1−n/2) − a_c^(1−n/2)] / [C·(n/2 − 1)],  C = A(Yσ√π/K_Ic)^n

**n = 2 에서 이 식은 0/0 이다.** 분모 (n/2−1) 과 분자가 함께 0 으로 가는데 극한은
t_f = ln(a_c/a₀)/C 로 **유한하다**(수치적분과 305914.38 s 로 일치). 처음엔 '발산한다'고
적었는데 틀렸다 — 그대로 두면 n=2 에서 ZeroDivisionError 가 E501 로 샌다. |n−2| 가
SCG_LOG_BAND 보다 작으면 로그 가지를 쓴다(그 밖에서는 거듭제곱식이 8e-7 이내로 맞다).

폴더블 실측 규모: UTG 30µm, K_Ic = 0.75 MPa√m, Y=1.12(가장자리 결함) 기준으로
R=1mm 면 a_c = 114 nm, R=3mm 면 1.03 µm, R=10mm 면 11.4 µm 다. **굽힘반경을 줄이는 것은
허용 결함크기를 제곱으로 줄이는 것**이다 — 연마·에지 가공 규격이 여기서 나온다.
"""
from __future__ import annotations

import math

# |n − 2| 가 이보다 작으면 거듭제곱식이 0/0 이라 로그 가지를 쓴다 (실측 8e-7 이내 연속)
SCG_LOG_BAND = 1.0e-8
# 실제 유리·세라믹의 느린 균열성장 지수 범위 — 밖이면 경고한다
SCG_N_TYPICAL = (10.0, 50.0)
# Weibull 형상모수 — 유리는 보통 3~15, 밖이면 산포 해석이 의심스럽다
WEIBULL_M_TYPICAL = (2.0, 30.0)
BISECT_STEPS = 200      # 고정 반복수 (결정론 계약)


def critical_flaw_size(k_ic: float, y_factor: float, sigma: float) -> float | None:
    """a_c = (1/π)(K_Ic/Yσ)² — 이 크기를 넘는 결함은 그 응력에서 즉시 자란다."""
    if k_ic <= 0.0 or y_factor <= 0.0 or sigma <= 0.0:
        return None
    return (k_ic / (y_factor * sigma)) ** 2 / math.pi


def critical_stress(k_ic: float, y_factor: float, a: float) -> float | None:
    """σ_c = K_Ic/(Y√(πa)) — critical_flaw_size 의 정확한 역함수다."""
    if k_ic <= 0.0 or y_factor <= 0.0 or a <= 0.0:
        return None
    return k_ic / (y_factor * math.sqrt(math.pi * a))


def weibull_failure_probability(sigma: float, sigma_0: float, m: float,
                                volume: float = 1.0, volume_0: float = 1.0) -> float | None:
    """P_f = 1 − exp[−(σ/σ₀)^m·(V/V₀)]. σ=σ₀·V=V₀ 에서 정확히 1−1/e = 0.6321 이다."""
    if sigma_0 <= 0.0 or m <= 0.0 or volume <= 0.0 or volume_0 <= 0.0 or sigma < 0.0:
        return None
    x = (sigma / sigma_0) ** m * (volume / volume_0)
    if x > 700.0:                       # exp 언더플로 — 사실상 1
        return 1.0
    return 1.0 - math.exp(-x)


def weibull_strength_at_probability(p_f: float, sigma_0: float, m: float,
                                    volume: float = 1.0,
                                    volume_0: float = 1.0) -> float | None:
    """주어진 파괴확률에 대응하는 응력 — weibull_failure_probability 의 역함수다."""
    if not (0.0 < p_f < 1.0) or sigma_0 <= 0.0 or m <= 0.0:
        return None
    if volume <= 0.0 or volume_0 <= 0.0:
        return None
    return sigma_0 * (-math.log(1.0 - p_f) * volume_0 / volume) ** (1.0 / m)


def weibull_volume_scaling(m: float, volume_1: float, volume_2: float) -> float | None:
    """σ₁/σ₂ = (V₂/V₁)^(1/m) — 같은 파괴확률을 주는 두 체적의 강도비. 큰 것이 약하다."""
    if m <= 0.0 or volume_1 <= 0.0 or volume_2 <= 0.0:
        return None
    return (volume_2 / volume_1) ** (1.0 / m)


def scg_growth_rate(a_coeff: float, n: float, k_i: float, k_ic: float) -> float | None:
    """da/dt = A(K_I/K_Ic)^n. K_I ≥ K_Ic 면 느린 성장이 아니라 즉시 파괴다."""
    if a_coeff <= 0.0 or n <= 0.0 or k_ic <= 0.0 or k_i < 0.0:
        return None
    return a_coeff * (k_i / k_ic) ** n


def scg_time_to_failure(a_coeff: float, n: float, y_factor: float, sigma: float,
                        k_ic: float, a_initial: float) -> dict | None:
    """느린 균열성장으로 a₀ → a_c 가 되기까지의 시간 (일정 응력).

    n = 2 에서 거듭제곱식이 0/0 이므로 로그 가지로 간다 — 극한은 발산이 아니라
    t_f = ln(a_c/a₀)/C 로 유한하다(수치적분으로 확인).
    """
    if min(a_coeff, n, y_factor, sigma, k_ic, a_initial) <= 0.0:
        return None
    a_c = critical_flaw_size(k_ic, y_factor, sigma)
    if a_c is None:
        return None
    if a_initial >= a_c:
        return {"time_to_failure": 0.0, "critical_flaw_size": a_c, "branch": "already_critical",
                "reason": "초기 결함이 이미 임계 크기 이상 — 하중을 걸면 즉시 깨진다"}
    c = a_coeff * (y_factor * sigma * math.sqrt(math.pi) / k_ic) ** n
    if c <= 0.0:
        return None
    if abs(n - 2.0) < SCG_LOG_BAND:
        t_f = math.log(a_c / a_initial) / c
        branch = "logarithmic"
    else:
        p = 1.0 - n / 2.0
        t_f = (a_initial ** p - a_c ** p) / (c * (n / 2.0 - 1.0))
        branch = "power"
    return {
        "time_to_failure": t_f,
        "critical_flaw_size": a_c,
        "branch": branch,
        "definition": ("da/dt = A(K_I/K_Ic)^n 을 a₀ → a_c 로 적분한 폐형해. n=2 에서는 "
                       "거듭제곱식이 0/0 이라 t_f = ln(a_c/a₀)/C 로 간다(유한하다)"),
    }


def scg_strength_degradation(a_coeff: float, n: float, y_factor: float, k_ic: float,
                             a_initial: float, duration: float) -> dict | None:
    """정해진 시간을 버티려면 응력을 얼마 아래로 둬야 하는가 (고정 반복 이분법).

    t_f(σ) 는 σ 에 대해 단조 감소하므로 이분법이 유일한 답을 준다.
    """
    if min(a_coeff, n, y_factor, k_ic, a_initial, duration) <= 0.0:
        return None
    lo, hi = 1.0e-30, critical_stress(k_ic, y_factor, a_initial)
    if hi is None:
        return None
    for _ in range(BISECT_STEPS):
        mid = 0.5 * (lo + hi)
        res = scg_time_to_failure(a_coeff, n, y_factor, mid, k_ic, a_initial)
        if res is None or res["time_to_failure"] is None:
            hi = mid
            continue
        if res["time_to_failure"] > duration:
            lo = mid
        else:
            hi = mid
    return {
        "allowable_stress": 0.5 * (lo + hi),
        "instantaneous_strength": critical_stress(k_ic, y_factor, a_initial),
        "definition": ("이 시간을 버티는 최대 일정응력. 즉시강도(instantaneous_strength)와의 "
                       "비가 응력부식 때문에 깎이는 몫이다 — 고정 반복 이분법이라 결정론이다"),
    }
