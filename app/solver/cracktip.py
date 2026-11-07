# 균열선단 장과 소성역 — Williams 전개·Irwin/Dugdale·CTOD·J·HRR 비율 (계획서 §20.1)
"""**이 서버에 K(응력확대계수)가 없던 것을 메운다.** 지금까지 파괴 쪽은 터널크랙 G_ss·
O'Brien ERR·BK 혼합모드처럼 에너지 기반 폐형해만 있었고, 균열선단 응력장과 소성역은
하나도 없었다. 그래서 "크랙팁 응력이 얼마냐", "소성역이 두께에 비해 큰가", "LEFM 을
써도 되는가" 를 답할 수단이 없었다.

**전부 등방·균질 가정이다.** 고전 LEFM 의 K 식은 등방 재료의 것이라 CFRP ply 에 그대로
쓰면 틀리고, 층간 균열은 이종 계면 균열이라 진동 특이성(Dundurs β)까지 들어온다.
호출부가 ply 의 재료형을 보고 막는다 — 직교이방·계면은 §20.3 에서 따로 다룬다.

담은 것(전부 문헌 폐형해, sympy 로 극한을 재확인했다).

    K_I = Y·σ·√(πa)                                   형상계수 Y 는 GEOMETRIES 에서
    σ_ij = K/√(2πr)·f_ij(θ) + T·δ_1i δ_1j + …          Williams 전개 1·2항
    r_p  = (1/2π)(K/σ_y)²                             Irwin — σ_yy(θ=0)=σ_y 인 r
    2r_p = (1/π)(K/σ_y)²                              Irwin 보정역(재분배 포함)
    ρ    = a[sec(πσ/2σ_y) − 1]                        Dugdale strip-yield 전체 길이
    δ    = (8σ_y a/πE)·ln sec(πσ/2σ_y)                Dugdale CTOD
    J    = K²/E′                                      소규모항복(SSY)
    σ_HRR ∝ r^(−1/(n+1))                              HRR 반지름 의존(정확)

**세 소성역 계수가 서로 다른 것은 정의가 다르기 때문이다** — 1/2π = 0.1592,
1/π = 0.3183, π/8 = 0.3927. 하나를 골라 '소성역'이라 내지 않고 셋을 함께 낸다.
Dugdale 은 σ/σ_y→0 에서 ρ → (π/8)(K/σ_y)², δ → K²/(Eσ_y) 로 환원된다(잔차 0 확인).

**HRR 의 I_n 은 지어내지 않는다.** I_n 은 수치로 구한 고유값이라 문헌 표에서 온다.
반지름 의존 r^(−1/(n+1)) 과 두 반지름 사이의 비는 I_n 없이 정확하므로 그것을 내고,
절대 진폭이 필요하면 I_n 을 입력으로 받는다(없으면 비만 낸다).
"""
from __future__ import annotations

import math

# 형상계수 Y 와 T-응력 — Y(a, W) 와 T(sigma, a, W) 를 준다. T 가 None 이면 그 형상의
# T 를 이 서버가 모른다는 뜻이고(지어내지 않는다) 호출부가 명시로 줘야 한다.
GEOMETRIES: dict[str, dict] = {
    "center_crack_infinite": {
        "Y": lambda a, w: 1.0,
        "T": lambda s, a, w: -s,          # 1축 인장에서 정확히 −σ → 이축성 β = −1
        "note": "무한 판 중앙 관통균열, 1축 인장. Y=1 이고 T=−σ(β=−1)다. a 는 반길이다",
    },
    "center_crack_biaxial": {
        "Y": lambda a, w: 1.0,
        "T": lambda s, a, w: 0.0,         # 등2축이면 T=0
        "note": "무한 판 중앙 관통균열, 등2축 인장. Y=1·T=0(β=0)이라 구속이 중앙균열보다 세다",
    },
    "center_crack_finite_width": {
        "Y": lambda a, w: math.sqrt(1.0 / math.cos(math.pi * a / w)),
        "T": None,
        "note": "폭 W 판의 중앙 관통균열. Y=√sec(πa/W) (Feddersen). a/W < 0.5 에서만 쓴다",
    },
    "edge_crack_infinite": {
        "Y": lambda a, w: 1.1215,
        "T": None,
        "note": "반무한 판 한쪽 가장자리 균열. Y=1.1215 다. T 는 이 서버가 모르니 명시로 줄 것",
    },
    "embedded_penny": {
        "Y": lambda a, w: 2.0 / math.pi,
        "T": None,
        "note": "무한체 내부 원형(penny) 균열, Sneddon. Y=2/π 이고 a 는 반지름이다",
    },
}

# ASTM E399 소규모항복 타당성 — a·B 가 이 배수의 (K/σ_y)² 이상이어야 평면변형 K_Ic 다
SSY_SIZE_FACTOR = 2.5
# Irwin·Dugdale 소성역 계수 (정의가 서로 다르다 — 모듈 머리말 참조)
IRWIN_COEFF = 1.0 / (2.0 * math.pi)
IRWIN_CORRECTED_COEFF = 1.0 / math.pi
DUGDALE_SSY_COEFF = math.pi / 8.0
# 평면변형 소성역은 구속 때문에 평면응력의 약 1/3 이다(Irwin)
PLANE_STRAIN_PLASTIC_REDUCTION = 3.0


def plane_strain_modulus(e: float, nu: float) -> float:
    """E′ = E/(1−ν²) — 평면변형. 평면응력은 E 그대로다."""
    return e / (1.0 - nu * nu)


def stress_intensity(sigma: float, a: float, y_factor: float) -> float:
    """K = Y·σ·√(πa). σ 는 균열면을 여는 원격 응력이다."""
    return y_factor * sigma * math.sqrt(math.pi * a)


def geometry_factors(geometry: str, a: float, width: float | None,
                     sigma: float) -> dict | None:
    """형상에서 (Y, T) 를 읽는다. 알 수 없는 형상이면 None."""
    spec = GEOMETRIES.get(geometry)
    if spec is None:
        return None
    if spec["Y"].__code__.co_argcount == 2 and width is None and "finite_width" in geometry:
        return None
    y = float(spec["Y"](a, width if width else float("inf")))
    t = None if spec["T"] is None else float(spec["T"](sigma, a, width))
    return {"Y": y, "T": t, "note": spec["note"]}


def williams_stresses(k1: float, k2: float, k3: float, t_stress: float,
                      r: float, theta_deg: float, nu: float,
                      plane_strain: bool) -> dict:
    """Williams 전개 1·2항의 균열선단 응력 (r, θ) — θ 는 균열 전방 0°.

    σ_zz 는 평면변형이면 ν(σxx+σyy), 평면응력이면 0 이다. Mode III 는 면외 전단만 낸다.
    """
    th = math.radians(theta_deg)
    pref = 1.0 / math.sqrt(2.0 * math.pi * r)
    c, s = math.cos(th / 2.0), math.sin(th / 2.0)
    c32, s32 = math.cos(1.5 * th), math.sin(1.5 * th)
    # Mode I
    sxx = k1 * pref * c * (1.0 - s * s32)
    syy = k1 * pref * c * (1.0 + s * s32)
    sxy = k1 * pref * c * s * c32
    # Mode II
    sxx += -k2 * pref * s * (2.0 + c * c32)
    syy += k2 * pref * s * c * c32
    sxy += k2 * pref * c * (1.0 - s * s32)
    # 2항 T-응력은 균열 방향 성분에만 더해진다
    sxx += t_stress
    # Mode III (면외)
    sxz = -k3 * pref * s
    syz = k3 * pref * c
    szz = nu * (sxx + syy) if plane_strain else 0.0
    return {"sigma_xx": sxx, "sigma_yy": syy, "sigma_xy": sxy,
            "sigma_zz": szz, "sigma_xz": sxz, "sigma_yz": syz}


def plastic_zone(k1: float, sigma_y: float, plane_strain: bool) -> dict:
    """소성역 크기 — 정의가 다른 셋을 함께 낸다(하나를 골라 '소성역'이라 하지 않는다)."""
    if sigma_y <= 0.0 or k1 <= 0.0:
        return {"irwin": None, "irwin_corrected": None, "ratio_K_over_sy_sq": None}
    base = (k1 / sigma_y) ** 2
    red = PLANE_STRAIN_PLASTIC_REDUCTION if plane_strain else 1.0
    return {
        "irwin": IRWIN_COEFF * base / red,
        "irwin_corrected": IRWIN_CORRECTED_COEFF * base / red,
        "ratio_K_over_sy_sq": base,
        "definition": ("irwin = (1/2π)(K/σ_y)² 는 σ_yy(θ=0)=σ_y 가 되는 r 이고, "
                       "irwin_corrected = (1/π)(K/σ_y)² 는 응력 재분배를 넣은 전체 폭이다. "
                       "평면변형은 구속 때문에 1/3 로 줄여 쓴다(Irwin)"),
    }


def dugdale(sigma: float, sigma_y: float, a: float, e_mod: float) -> dict | None:
    """Dugdale strip-yield 소성역 길이 ρ 와 CTOD δ. σ ≥ σ_y 면 성립하지 않는다."""
    if sigma_y <= 0.0 or a <= 0.0 or e_mod <= 0.0:
        return None
    ratio = sigma / sigma_y
    if ratio >= 1.0:
        return {"plastic_zone_length": None, "ctod": None,
                "reason": "σ ≥ σ_y — 전면 항복이라 strip-yield 모델이 성립하지 않는다"}
    x = math.pi * ratio / 2.0
    sec = 1.0 / math.cos(x)
    return {
        "plastic_zone_length": a * (sec - 1.0),
        "ctod": (8.0 * sigma_y * a / (math.pi * e_mod)) * math.log(sec),
        "stress_over_yield": ratio,
        "definition": ("ρ = a[sec(πσ/2σ_y) − 1], δ = (8σ_y a/πE)·ln sec(πσ/2σ_y). "
                       "σ/σ_y→0 에서 ρ → (π/8)(K/σ_y)², δ → K²/(Eσ_y) 로 환원된다"),
    }


def ctod_ssy(k1: float, sigma_y: float, e_mod: float) -> float | None:
    """SSY 극한 CTOD δ = K²/(E·σ_y) — Dugdale 의 σ/σ_y→0 환원값이다."""
    if sigma_y <= 0.0 or e_mod <= 0.0:
        return None
    return k1 * k1 / (e_mod * sigma_y)


def j_integral_ssy(k1: float, k2: float, e_prime: float) -> float | None:
    """소규모항복 J = (K_I² + K_II²)/E′. 이것을 넘으면 J 를 K 로 환산할 수 없다."""
    if e_prime <= 0.0:
        return None
    return (k1 * k1 + k2 * k2) / e_prime


def hrr_scaling(n: float, r1: float, r2: float) -> dict | None:
    """HRR 반지름 의존 — σ(r1)/σ(r2) = (r2/r1)^(1/(n+1)). I_n 없이 정확하다."""
    if n <= 0.0 or r1 <= 0.0 or r2 <= 0.0:
        return None
    expo = 1.0 / (n + 1.0)
    return {
        "exponent": expo,
        "stress_ratio_r1_over_r2": (r2 / r1) ** expo,
        "definition": ("HRR: σ/σ₀ = (J/(α ε₀ σ₀ I_n r))^(1/(n+1))·σ̃(θ,n). 지수와 두 "
                       "반지름 사이의 비는 I_n 에 무관해 정확하고, 절대 진폭은 I_n 이 있어야 "
                       "나온다 — I_n 은 수치 고유값이라 문헌 표에서 와야 한다"),
    }


def hrr_amplitude(j: float, n: float, i_n: float, sigma_0: float,
                  eps_0: float, alpha: float, r: float) -> float | None:
    """HRR 절대 진폭 — I_n 을 받은 경우에만. σ̃(θ,n) 은 1 로 둔 무차원 진폭이다."""
    if min(j, n, i_n, sigma_0, eps_0, alpha, r) <= 0.0:
        return None
    return sigma_0 * (j / (alpha * eps_0 * sigma_0 * i_n * r)) ** (1.0 / (n + 1.0))


def ssy_validity(k1: float, sigma_y: float, a: float,
                 thickness: float | None) -> dict:
    """ASTM E399 — a·B ≥ 2.5(K/σ_y)² 여야 평면변형 LEFM 이 성립한다."""
    if sigma_y <= 0.0 or k1 <= 0.0:
        return {"required_size": None, "valid": None}
    need = SSY_SIZE_FACTOR * (k1 / sigma_y) ** 2
    checks = {"crack_length_a": a >= need}
    if thickness is not None:
        checks["thickness_B"] = thickness >= need
    return {
        "required_size": need,
        "checks": checks,
        "valid": all(checks.values()),
        "definition": (f"a, B ≥ {SSY_SIZE_FACTOR}(K/σ_y)² (ASTM E399). 못 넘으면 소성역이 "
                       f"시편 크기에 비해 커서 K 하나로 선단을 대표할 수 없다 — "
                       f"J·CTOD 로 가야 한다"),
    }


def mode_mixity(k1: float, k2: float, k3: float) -> dict:
    """혼합모드 위상각과 유효 K. ψ=0 이 순수 Mode I, π/2 가 순수 Mode II 다."""
    k_eff = math.sqrt(k1 * k1 + k2 * k2 + k3 * k3)
    psi = math.atan2(abs(k2), k1) if (k1 != 0.0 or k2 != 0.0) else 0.0
    return {
        "K_effective": k_eff,
        "phase_angle_deg": math.degrees(psi),
        "mode_II_fraction": (k2 * k2 / (k1 * k1 + k2 * k2)
                             if (k1 * k1 + k2 * k2) > 0 else 0.0),
        "definition": ("ψ = atan(|K_II|/K_I) — 0°는 순수 개구, 90°는 순수 면내 전단이다. "
                       "mode_II_fraction 은 K_II²/(K_I²+K_II²) 로 에너지 분율에 해당한다"),
    }


def constraint_state(plastic_zone_size: float | None,
                     thickness: float | None) -> dict:
    """r_p/B 로 본 구속 상태. 전이는 점진적이라 한 쪽으로 단정하지 않는다."""
    if plastic_zone_size is None or thickness is None or thickness <= 0.0:
        return {"rp_over_B": None, "state": None}
    ratio = plastic_zone_size / thickness
    if ratio < 0.02:
        state = "plane_strain_like"
    elif ratio > 0.5:
        state = "plane_stress_like"
    else:
        state = "transition"
    return {
        "rp_over_B": ratio,
        "state": state,
        "definition": ("r_p/B 가 작으면 두께 구속이 살아 평면변형에 가깝고, 크면 평면응력에 "
                       "가깝다. **전이는 점진적이라** 0.02·0.5 는 눈금일 뿐 물리적 문턱이 "
                       "아니다 — 두 극단을 모두 풀어 답을 감싸는 쪽이 낫다"),
    }


def lefm_applicability(plastic_zone_size: float | None, a: float) -> dict:
    """r_p/a — 소성역이 균열에 비해 작아야 LEFM(취성 거동)이다."""
    if plastic_zone_size is None or a <= 0.0:
        return {"rp_over_a": None, "regime": None}
    ratio = plastic_zone_size / a
    if ratio < 0.02:
        regime = "brittle_LEFM"
    elif ratio < 0.2:
        regime = "small_scale_yielding"
    else:
        regime = "elastic_plastic"
    return {
        "rp_over_a": ratio,
        "regime": regime,
        "definition": ("r_p/a ≪ 1 이면 K 하나로 선단이 결정되고(LEFM), 커지면 J·CTOD 가 "
                       "지배한다. brittle_LEFM < 0.02 < small_scale_yielding < 0.2 < "
                       "elastic_plastic 은 통용되는 눈금이고 날카로운 경계가 아니다"),
    }
