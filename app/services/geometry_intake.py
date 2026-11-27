# StepForge 형상 출력 → 이 서버의 laminate 입력 변환 (계획서 §21)
"""**형상이 아는 것과 모르는 것을 갈라 주는 자리다.**

StepForge(`heax-step_forge`)의 `stackup_profile` 은 이 서버의 `laminate` 인자 모양을
보고 만들어졌고(그쪽 `docs/REQUEST-stackup-profile.md` §3 이 우리 스키마를 그대로 인용한다),
`for_laminate_analysis` 블록으로 낸다. 포털 절차 R1 은 `bend_profile` 로 같은 길을 이미
2026-09-14 부터 돌리고 있다.

그런데 **실호출로 네 군데가 끊어져 있는 것을 확인했다**(2026-11-07, StepForge main 47cd7a1).

| 이 서버가 받는 것 | StepForge 실측 | 처분 |
|---|---|---|
| `laminae[].thickness` | `thickness` | 그대로 쓴다 |
| `laminae[].angle_deg` | **없음** | 형상이 알 수 없다(섬유각은 공정 스펙) — 받거나 거절 |
| `laminae[].material` | `material_name`(실측 null) | 받거나 거절 — 물성은 형상에 없다 |
| `panel {Lx, Ly}` | `{"L1": √area}` | 등가 정사각 — 종횡비를 잃었다고 **크게** 알린다 |

**등가 정사각의 오차 방향은 도구마다 반대다.** 면적 4830 mm² 를 고정해 실측했다.

- 좌굴: 등가정사각 N_cr 1445 vs 실제 300×16.1 판 26929 → **18.6배 낮게**(보수적)
- 순응층 게이트: 참 스팬 16.1 인데 69.5 로 4.3배 크게 보니 합성도가 높아 보여
  **CLT 과대비를 작게** 낸다 → 실제로 "5.82배 과대평가" 경고가 뜨는 판이
  등가정사각에서는 **경고가 아예 안 뜬다**(비보수)

그래서 '보수적이다' 라고 적을 수 없다. 한쪽은 과설계, 한쪽은 위험이라고 적는다.

**이 모듈은 순수하다.** 다른 MCP 를 돌려 부르지 않는다 — 물성은 인자로 받고, 에이전트가
MaterialTwin 에서 가져와 넣는다. 이 서버 전체가 그 모양이다(순수·결정론·네트워크 없음).
"""
from __future__ import annotations

import math

# ── StepForge 응답에서 **읽는 칸의 계약** (2026-11-07 합의) ───────────────────
# StepForge 가 이 목록을 그쪽 `core/chatfold.py` 의 `CONSUMERS` 표에 `stackup_profile`
# 줄로 적었다 — 그쪽 갈래가 이 칸을 말없이 빼면 그쪽 회귀가 깨진다.
# **이것이 그 거울이다.** 내가 목록 밖의 칸을 읽기 시작하면 내 시험
# (`test_stepforge_fields_read_matches_the_contract`)이 먼저 걸려 "그쪽에 알려라" 를
# 일깨운다. 계약을 한 쪽만 지키면 한 쪽만 안다.
STEPFORGE_FIELDS_READ: dict[str, tuple[str, ...]] = {
    # 맨 위의 laminae·unit_system 은 **맨몸 블록을 넘겼는지 가리는 데만** 쓴다(_as_block)
    "": ("is_stack", "reason", "interference", "for_laminate_analysis",
         "laminae", "unit_system", "gaps", "outline", "thickness_check", "notes"),
    "for_laminate_analysis": ("unit_system", "laminae", "panel"),
    "for_laminate_analysis.laminae[]": ("thickness", "material_name"),
    "for_laminate_analysis.panel": ("L1", "L2", "equivalent_square", "Lx", "Ly"),
    # L1_axis 는 값으로 쓰지 않고 응답에 올린다 — 그쪽이 "하중축은 이걸 보고 정하라" 고 했다
    "outline": ("fill", "L1_axis"),
    "thickness_check": ("sum_layers", "bbox_along_axis", "agree"),
    "gaps[]": ("gap",),
}
# `layers` 는 **읽지 않는다** — `for_laminate_analysis.laminae` 가 같은 값이다.
# `outline.L1`·`L2`·`L1_axis`·`area`·`c1`·`c2` 도 읽지 않는다 — panel 이 같은 값을 준다.
#
# **두 계약은 다른 집합이다.** 내 쪽은 '만지는 칸' 이고 StepForge 의 CONSUMERS 표는
# '유지해야 하는 칸' 이다. 아래는 만지지만 **값 출처가 아니라 진단용**이라, 그쪽이 내지
# 않는 칸이어도 되고 그쪽 표에 올라가서도 안 된다(유지할 것이 없다).
STEPFORGE_FIELDS_DIAGNOSTIC_ONLY: dict[str, tuple[str, ...]] = {
    # `material` 은 StepForge 응답에 없다. 사람이 `layers[]` 쪽 이름으로 잘못 적어 왔을 때
    # **무엇이 틀렸는지 말해 주기 위해서만** 본다 — 값으로 쓰지 않는다. 이 서버는 panel 의
    # 모르는 키도 조용히 무시하지 않고 실패시킨다(같은 태도다).
    "for_laminate_analysis.laminae[]": ("material",),
}

# 형상이 원리적으로 알 수 없는 것 — 받지 못하면 laminate 를 완성하지 않는다
GEOMETRY_CANNOT_KNOW = {
    "angle_deg": ("섬유 적층각 — 형상에 없다(공정 스펙이다). 등방 층은 0 으로 둬도 "
                  "무해하지만 직교이방 층은 반드시 받아야 한다"),
    "material_properties": ("E·ν·강도·피로 — 형상에 없다. MaterialTwin 앱의 "
                            "get_material_properties 에서 받아 materials 인자로 넣는다"),
    "load_axis": ("압축 하중이 외곽의 어느 변을 따라 걸리나 — 형상에 없다. StepForge 의 "
                  "L1 ≥ L2 는 **기하 순서**이고 이 서버의 {Lx, Ly} 는 **하중 순서**다"
                  "(Nx 가 Lx 축을 따른다). 세장 판에서 뒤집으면 N_cr 이 실측 최대 4.0배 "
                  "달라진다 — 순응층 게이트는 min(a,b) 라 영향이 없다"),
}
# 외곽 채움비(area ÷ L1·L2)가 이보다 낮으면 직사각 이상화가 약하다 — 이 서버의 판 해석은
# 전부 직사각 a×b 가정이다(Navier·Ritz). 구멍·둥근 모서리·기형 외곽이면 떨어진다.
FILL_WARN = 0.9
# 층 사이 간극이 이 비율(층 두께 대비)을 넘으면 '붙어 있다' 고 보기 어렵다
GAP_RATIO_WARN = 0.01


def _as_block(stackup: dict) -> dict | None:
    """전체 stackup_profile 응답이든 for_laminate_analysis 블록이든 받아 블록을 낸다."""
    if not isinstance(stackup, dict):
        return None
    if "laminae" in stackup and "unit_system" in stackup:
        return stackup                       # 이미 블록이다
    blk = stackup.get("for_laminate_analysis")
    return blk if isinstance(blk, dict) else None


# 판 종횡비 온전성 한계 — 이 서버의 판 해석이 다루는 범위 밖이면 치수를 잘못 받은 것이다.
# §22 의 Ritz 항수 규칙이 종횡비 120 까지를 정확히 담고 그 밖은 경고하므로, 1e4 는 그보다
# 두 자리 넉넉하다. **물리 문턱이 아니라 온전성 관문이다** — 넘으면 계산하지 않고 거절한다.
PANEL_ASPECT_SANITY = 1.0e4
# equivalent_square 는 √넓이이고 넓이 ≤ L1·L2 이므로 eq² ≤ L1·L2 가 그쪽 계약이다(테셀레이션
# 오차를 감안해 느슨하게 본다)
PANEL_AREA_TOL = 1.05


def check_panel_sanity(raw: dict, fill: float | None) -> str | None:
    """판 치수가 **그쪽이 선언한 계약과 이 서버의 범위** 안인가. 어긋나면 까닭 한 줄.

    여기서 쓰는 판정은 셋 다 근거가 있다 —
      ① 유한성·양수 (`_num`)
      ② StepForge 선언: `L1 ≥ L2` · `fill = 넓이/(L1·L2) ∈ (0, 1]` · `eq = √넓이 ≤ √(L1·L2)`
      ③ 이 서버의 범위: 종횡비가 `PANEL_ASPECT_SANITY` 를 넘으면 판 해석의 대상이 아니다
    **지어낸 물리 문턱은 쓰지 않는다.**
    """
    if fill is not None and not (0.0 < fill <= PANEL_AREA_TOL):
        return (f"외곽 채움비 fill = {fill:g} 가 (0, 1] 밖이다 — fill 은 넓이÷(L1×L2) 라 "
                f"1 을 넘을 수 없다. 치수나 넓이가 잘못 왔다")
    # **있는데 수가 아니면** 그 자체가 온전성 위반이다 — inf 가 `_num` 거짓이라 아래 분기를
    # 건너뛰고 하류에서 NaN 이 되어서야 E403 으로 걸렸다(늦고, 까닭도 판 치수를 가리키지 않았다).
    for key in ("L1", "L2", "equivalent_square", "Lx", "Ly"):
        if key in raw and not _num(raw[key]):
            return (f"panel.{key} = {raw[key]!r} 은 치수로 쓸 수 없다 — 양수이고 유한해야 한다"
                    f"(끝이 없는 면이면 ±inf·±1e100 이 섞여 온다)")
    l1, l2 = raw.get("L1"), raw.get("L2")
    if _num(l1) and _num(l2):
        lo, hi = (float(l2), float(l1)) if float(l1) >= float(l2) else (float(l1), float(l2))
        if float(l1) < float(l2):
            return (f"L1({l1:g}) < L2({l2:g}) 다 — StepForge 의 L1 ≥ L2 규약이 깨졌다. "
                    f"두 변의 뜻을 확인할 것")
        if hi / lo > PANEL_ASPECT_SANITY:
            return (f"종횡비 {hi / lo:.3g} 는 이 서버의 판 해석 범위 밖이다"
                    f"(온전성 한계 {PANEL_ASPECT_SANITY:g}) — 끝이 없는 면이나 단위 착오로 "
                    f"치수가 잘못 왔을 가능성이 크다. 계산하지 않는다")
        eq = raw.get("equivalent_square")
        if _num(eq) and float(eq) ** 2 > PANEL_AREA_TOL * hi * lo:
            return (f"equivalent_square({eq:g})² 가 L1×L2({hi * lo:g}) 보다 크다 — "
                    f"eq 는 √넓이이고 넓이는 넓이 최소 직사각을 넘을 수 없다. 계약이 깨졌다")
    return None


def _pair(long_side: float, short_side: float, load_axis: str | None) -> dict:
    """(L1, L2) → {Lx, Ly}. **하중 축이 어느 변인지는 형상이 모른다.**

    load_axis 가 "L2" 면 짧은 변을 Lx 로 둔다. 안 주면 L1 을 Lx 로 두고 경고한다 —
    조용히 고르면 세장 판에서 N_cr 이 실측 최대 4.0배 틀린다.
    """
    if load_axis == "L2":
        return {"panel": {"Lx": short_side, "Ly": long_side}, "load_axis": "L2"}
    return {"panel": {"Lx": long_side, "Ly": short_side},
            "load_axis": load_axis or "L1_assumed"}


def normalize_panel(block: dict, override: dict | None,
                    load_axis: str | None = None, outline: dict | None = None) -> dict:
    """panel 을 {Lx, Ly} 로 정규화한다. 무엇으로 정했는지와 무엇을 잃었는지 함께 낸다."""
    fill = None
    axis_vec = None
    if isinstance(outline, dict):
        if isinstance(outline.get("fill"), (int, float)):
            fill = float(outline["fill"])
        # **계산에는 쓰지 않는다.** StepForge 가 "하중축은 L1_axis 를 보고 정하라" 고 했으므로
        # (2026-11-07) 그 벡터를 응답에 올려 경고가 스스로 완결되게 한다 — 에이전트가
        # StepForge 응답을 따로 들고 있지 않아도 어느 월드 방향인지 알 수 있다.
        vec = outline.get("L1_axis")
        # `_num` 은 **치수**용이라 0 을 거른다 — 방향 벡터는 [1, 0, 0] 처럼 0 성분이 정상이다.
        if (isinstance(vec, (list, tuple)) and len(vec) == 3
                and all(isinstance(v, (int, float)) and not isinstance(v, bool)
                        and math.isfinite(v) for v in vec)):
            axis_vec = [float(v) for v in vec]
    if isinstance(override, dict) and len(override) == 2:
        keys = set(override)
        if keys == {"Lx", "Ly"}:
            return {"panel": {"Lx": float(override["Lx"]), "Ly": float(override["Ly"])},
                    "source": "explicit", "aspect_ratio_known": True,
                    "load_axis": "explicit", "fill": fill, "L1_axis": axis_vec}
        if keys == {"L1", "L2"}:
            p = _pair(float(override["L1"]), float(override["L2"]), load_axis)
            return {**p, "source": "explicit_L1_L2", "aspect_ratio_known": True,
                    "fill": fill, "L1_axis": axis_vec}
    raw = block.get("panel")
    if not isinstance(raw, dict):
        return {"panel": None, "source": "absent", "aspect_ratio_known": False,
                "reason": "StepForge 가 panel 을 내지 않았다(외곽을 못 쟀거나 적층이 아니다)"}
    bad = check_panel_sanity(raw, fill)
    if bad is not None:
        return {"panel": None, "source": "unsound", "aspect_ratio_known": False,
                "reason": bad, "fill": fill, "L1_axis": axis_vec}
    if {"L1", "L2"} <= set(raw):
        p = _pair(float(raw["L1"]), float(raw["L2"]), load_axis)
        return {**p, "source": "stepforge_L1_L2", "aspect_ratio_known": True,
                "fill": fill, "L1_axis": axis_vec}
    # **전환 구간을 가른다.** StepForge 가 `panel.L1` 의 뜻을 바꾸면서(등가 정사각 한 변 →
    # 넓이 최소 직사각의 긴 변) 옛 값을 `equivalent_square` 로 따로 남긴다. 그래서
    # `equivalent_square` 가 있으면 **새 판**이고 `L1` 은 긴 변이다 — 그것을 √area 로 읽으면
    # 세장 판에서 면적을 자릿수로 틀린다({"L1": 300, "equivalent_square": 69.5} → 300×300).
    if _num(raw.get("equivalent_square")):
        side = float(raw["equivalent_square"])
        return {"panel": {"Lx": side, "Ly": side}, "source": "equivalent_square",
                "aspect_ratio_known": False, "equivalent_side": side,
                "load_axis": "irrelevant_square", "fill": fill, "L1_axis": axis_vec,
                "long_side_seen": (float(raw["L1"]) if _num(raw.get("L1")) else None),
                "note": ("StepForge 가 넓이는 쟀지만 넓이 최소 직사각형을 못 재서 등가 "
                         "정사각으로 받았다(까닭은 notes 에 있다)"
                         + (" — 함께 온 L1 은 긴 변이지 √면적이 아니라 쓰지 않았다"
                            if _num(raw.get("L1")) else ""))}
    if "L1" in raw:
        side = float(raw["L1"])
        return {"panel": {"Lx": side, "Ly": side}, "source": "equivalent_square_legacy",
                "aspect_ratio_known": False, "equivalent_side": side,
                "load_axis": "irrelevant_square", "fill": fill, "L1_axis": axis_vec,
                "note": ("옛 판 모양이다 — panel.L1 하나만 와서 √면적으로 읽었다. "
                         "StepForge 새 판은 L1·L2 쌍과 equivalent_square 를 함께 낸다")}
    if {"Lx", "Ly"} <= set(raw):
        return {"panel": {"Lx": float(raw["Lx"]), "Ly": float(raw["Ly"])},
                "source": "stepforge_Lx_Ly", "aspect_ratio_known": True,
                "load_axis": "as_given", "fill": fill, "L1_axis": axis_vec}
    return {"panel": None, "source": "unrecognized", "aspect_ratio_known": False,
            "reason": f"panel 키 {sorted(raw)} 를 알지 못한다", "fill": fill,
            "L1_axis": axis_vec}


def build(stackup: dict, materials: dict | None = None,
          angles: list | None = None, panel: dict | None = None,
          load_axis: str | None = None) -> dict:
    """형상 출력 + 물성 + 적층각 → 검증된 laminate 페이로드.

    완성하지 못하면 `ready: false` 와 **무엇이 없고 어디서 받는지** 를 낸다 — 반쯤 채운
    laminate 를 내보내지 않는다(그것이 조용히 틀린 답의 출발이다).
    """
    out: dict = {"ready": False, "missing": [], "notes": [], "laminate": None}

    # **그쪽 까닭을 가장 먼저 올린다.** 전에는 이 올리기가 블록 조립 뒤에 있어서, 블록이
    # 없어 이른 반환을 타면 **까닭이 통째로 버려졌다** — 거절은 하는데 왜인지 말하지 않는
    # 꼴이었고, 가장 필요한 순간에 사라졌다(§21 에서 고친 유형이 다시 나왔다).
    # StepForge 는 까닭을 **응답 머리의 notes 한 자리에만** 싣는다(2026-11-07 합의) —
    # 파트를 건너뛰어 적층 환원을 못 냈다는 설명도 거기 온다.
    if isinstance(stackup, dict):
        for note in stackup.get("notes") or []:
            if isinstance(note, str) and note.strip():
                out["notes"].append(f"[StepForge] {note}")

    # ① 적층이 아니면 그쪽 사유를 그대로 전한다
    if isinstance(stackup, dict) and stackup.get("is_stack") is False:
        out["missing"].append({
            "what": "is_stack",
            "why": stackup.get("reason") or "StepForge 가 적층이 아니라고 판정했다",
            "where": "StepForge stackup_profile 의 reason 을 먼저 해결할 것",
        })
        return out
    if isinstance(stackup, dict) and stackup.get("interference"):
        out["missing"].append({
            "what": "interference",
            "why": ("층이 축 위에서 서로 겹친다(간섭) — 겹친 층은 두께를 더할 수 없어 "
                    "StepForge 도 for_laminate_analysis 를 내지 않는다"),
            "where": "StepForge 의 interference[] 와 penetration_thickness 를 먼저 볼 것",
        })
        return out

    block = _as_block(stackup)
    if block is None:
        out["missing"].append({
            "what": "for_laminate_analysis",
            "why": "stackup_profile 응답에 for_laminate_analysis 블록이 없다",
            "where": ("**먼저 geometry_notes 를 볼 것** — StepForge 는 블록을 내지 않은 까닭을 거기 "
                      "싣는다(파트를 건너뛰었거나 층이 겹쳤으면 다시 불러도 같다. 그때는 "
                      "형상 쪽을 고쳐야 한다). 까닭이 없으면 full=true 로 다시 부를 것"),
        })
        return out

    layers = block.get("laminae")
    if not isinstance(layers, list) or not layers:
        out["missing"].append({"what": "laminae", "why": "층 목록이 비어 있다",
                               "where": "StepForge stackup_profile"})
        return out

    unit = block.get("unit_system")
    mats = materials if isinstance(materials, dict) else {}
    ang = angles if isinstance(angles, list) else None
    if ang is not None and len(ang) != len(layers):
        out["missing"].append({
            "what": "angles",
            "why": f"적층각 {len(ang)}개가 층 {len(layers)}개와 수가 다르다",
            "where": "층 순서대로 층마다 하나씩 줄 것(등방 층은 0)",
        })
        return out

    laminae, need_mat, need_ang = [], [], []
    for i, lay in enumerate(layers):
        th = lay.get("thickness")
        name = lay.get("material_name")
        # `material` 로 잘못 적어 온 경우를 **조용히 받지 않는다.** 이 서버는 panel 의 모르는
        # 키도 실패시킨다 — 받아 주면 옳은 키를 영영 모르고, 둘 다 다른 값으로 오면 한쪽을
        # 조용히 버린다. 무엇이 틀렸는지 말해 주는 쪽이 낫다.
        stray = lay.get("material")
        wrong_key = (not name) and isinstance(stray, str) and stray
        # 둘 다 왔고 **값이 다르면** 한쪽을 버리는 것이다 — 조용히 버리지 않는다.
        if name and isinstance(stray, str) and stray and stray != name:
            out["notes"].append(
                f"laminae[{i}] 에 `material_name: \"{name}\"` 과 "
                f"`material: \"{stray}\"` 가 **다른 값으로** 왔다 — "
                f"`material_name` 을 썼고 `material` 은 버렸다. "
                f"for_laminate_analysis 는 `material_name` 만 쓴다")
        mat = mats.get(name) if name else None
        if th is None:
            out["missing"].append({"what": f"laminae[{i}].thickness",
                                   "why": "두께가 없다", "where": "StepForge"})
            continue
        if mat is None:
            row = {"index": i, "material_name": name}
            if wrong_key:
                row["wrong_key"] = (
                    f'이 층은 `material_name` 대신 `material: "{lay["material"]}"` 로 왔다 — '
                    f'for_laminate_analysis.laminae 는 `material_name` 을 쓴다'
                    f'(`material` 은 stackup_profile 의 layers[] 쪽 이름이다). 키를 고칠 것')
            need_mat.append(row)
            continue
        a = float(ang[i]) if ang is not None else (0.0 if mat.get("type") == "isotropic" else None)
        if a is None:
            need_ang.append({"index": i, "material_name": name, "type": mat.get("type")})
            continue
        laminae.append({"thickness": float(th), "angle_deg": a, "material": mat})

    if need_mat:
        wrong = [r for r in need_mat if r.get("wrong_key")]
        out["missing"].append({
            "what": "materials",
            "why": (GEOMETRY_CANNOT_KNOW["material_properties"]
                    + (f" / 그리고 층 {[r['index'] for r in wrong]} 은 키 이름이 틀렸다"
                       if wrong else "")),
            "layers": need_mat,
            "where": ("MaterialTwin 에서 이름으로 조회해 materials={이름: 물성} 으로 넣는다. "
                      "이름이 null 이면 StepForge 쪽에 재질이 안 적힌 것이라 "
                      "set_part_metadata 로 먼저 적어야 한다"),
        })
    if need_ang:
        out["missing"].append({
            "what": "angles",
            "why": GEOMETRY_CANNOT_KNOW["angle_deg"],
            "layers": need_ang,
            "where": "적층 스펙(도면·공정)에서 받아 angles=[...] 로 넣는다",
        })

    pan = normalize_panel(block, panel, load_axis,
                          stackup.get("outline") if isinstance(stackup, dict) else None)
    out["panel_resolution"] = pan
    out["panel"] = pan["panel"]

    tc = stackup.get("thickness_check") if isinstance(stackup, dict) else None
    if isinstance(tc, dict):
        out["thickness_check"] = tc
        if tc.get("agree") is False:
            out["notes"].append(
                f"층 두께 합({tc.get('sum_layers')})과 묶음 전체 두께"
                f"({tc.get('bbox_along_axis')})가 맞지 않는다 — 층이 빠졌거나 섞였다")

    gaps = stackup.get("gaps") if isinstance(stackup, dict) else None
    if isinstance(gaps, list):
        thin = min((float(l["thickness"]) for l in layers
                    if l.get("thickness")), default=None)
        big = [g for g in gaps
               if isinstance(g, dict) and g.get("gap")
               and thin and abs(float(g["gap"])) > GAP_RATIO_WARN * thin]
        if big:
            out["notes"].append(
                f"층 사이 간극이 최소 층 두께의 {GAP_RATIO_WARN:.0%} 를 넘는 쌍이 "
                f"{len(big)}개다 — 붙어 있다고 보기 어렵다(접착층이 빠졌을 수 있다)")

    if not out["missing"] and laminae and len(laminae) == len(layers):
        lam = {"unit_system": unit, "laminae": laminae}
        # 다 채웠어도 값이 틀리면(nu 0.6 · 단위계 없음 등) 다음 도구가 E 코드로 거절한다 —
        # ready 는 그 검증까지 지난 약속이다. 경고(W110 등)도 여기서 미리 보인다.
        from app.services import validation as VAL
        _si, errs, warns = VAL.validate_and_convert(lam)
        out["validation_warnings"] = warns
        if errs:
            out["missing"].append({
                "what": "valid_laminate",
                "why": "조립한 laminate 가 입력 검증을 통과하지 못했다 — " + "; ".join(
                    f"{e['code']} {e['message']}" for e in errs[:3]),
                "errors": errs,
                "where": "materials(또는 angles · 형상의 두께 · 단위계)의 그 값을 고쳐 다시 부른다",
            })
        else:
            out["laminate"] = lam
            out["ready"] = True
    return out


def bend_radius_from_profile(bend: dict) -> dict | None:
    """StepForge bend_profile 출력 → solve_prescribed_curvature 의 bend_radius.

    포털 절차 R1 이 쓰는 길이다(2026-09-14 부터 실주행 — R 6.0 · t 1.2 · w 40.0).
    """
    if not isinstance(bend, dict):
        return None
    rows = bend.get("bends") or bend.get("rows") or bend.get("profile")
    if isinstance(rows, list) and rows:
        best = min((r for r in rows if isinstance(r, dict) and r.get("radius")),
                   key=lambda r: float(r["radius"]), default=None)
        if best is not None:
            return {"bend_radius": float(best["radius"]),
                    "thickness": best.get("thickness"),
                    "width": best.get("width"),
                    "axis": best.get("axis"),
                    "angle_basis": best.get("angle_basis"),
                    "selected": "smallest_radius",
                    "note": ("굽힘이 여럿이면 **가장 작은 반경**을 골랐다 — 거기가 응력이 "
                             "가장 크다. 다른 자리를 보려면 bend_radius 를 직접 줄 것")}
    for key in ("radius", "bend_radius", "R"):
        if _num(bend.get(key)):
            return {"bend_radius": float(bend[key]), "selected": "explicit_field"}
    return None


def _num(v) -> bool:
    """치수로 쓸 수 있는 수인가 — 양수이고 **유한**해야 한다.

    유한성 검사가 없었다. `inf` 는 `> 0` 을 통과해 하류에서 NaN 이 되어서야 E403 으로
    걸렸고(늦다), `1e100` 은 IEEE 로 유한하므로 **끝까지 통과했다**. StepForge 가 끝이 없는
    면을 ±1e100 으로 내던 판이 있었다고 알려 와서(2026-11-15) 재 보니, 그 값이
    `status: ok` · `ready: true` · 경고 0 으로 지나가고 compute_buckling 이 N_cr 2.9e190 을
    정상 답처럼 냈다. **관문이 할 일을 안 했다.**
    """
    return (isinstance(v, (int, float)) and not isinstance(v, bool)
            and math.isfinite(v) and v > 0)
