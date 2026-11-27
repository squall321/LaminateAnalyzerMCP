# §21 StepForge 형상 연계 — 형상이 아는 것과 모르는 것을 가르는 intake
"""검증의 축은 셋이다.

① **거절이 먼저다** — 형상이 모르는 것(섬유각·물성)이 빠지면 `ready: false` 이고
   **반쯤 채운 laminate 를 내보내지 않는다**. 그것이 조용히 틀린 답의 출발이다.
② **끊어진 자리를 메운다** — 실측한 StepForge 출력 모양(`panel: {"L1": √면적}` ·
   `material_name` 만 · `angle_deg` 없음)을 그대로 넣어도 돌아야 한다.
③ **종횡비 상실을 '보수적' 이라 말하지 않는다** — 오차 방향이 도구마다 반대다.
   좌굴은 보수적이지만 순응층 게이트는 비보수다(실측으로 확인).

고정 입력은 **실제 StepForge main 47cd7a1 의 응답 모양**이다(2026-11-07 실호출로 뜬 것).
"""
from __future__ import annotations

import pytest

import app.mcp_server as srv
from app.services import geometry_intake as GI

# 실호출로 뜬 모양 (a_stack 픽스처 — PLATE 10×10×1 3장)
LIVE_STACKUP = {
    "project": "postdeploy-1794023325",
    "considered": 3,
    "is_stack": True,
    "axis": "z",
    "axis_vector": [0.0, 0.0, 1.0],
    "basis": "contact_normal_area_weighted",
    "axis_agreement": 1.0,
    "thickness_check": {"sum_layers": 3.0, "bbox_along_axis": 3.0, "agree": True},
    "outline": {"area": 100.0, "c1": 5.0, "c2": 5.0, "axes": ["x", "y"]},
    "notes": [],
    "layers": [
        {"part": "PLATE_1", "order": 0, "thickness": 1.0, "material": None,
         "range": [0.0, 1.0], "area": 100.0},
        {"part": "PLATE_2", "order": 1, "thickness": 1.0, "material": None,
         "range": [1.0, 2.0], "area": 100.0},
        {"part": "PLATE_3", "order": 2, "thickness": 1.0, "material": None,
         "range": [2.0, 3.0], "area": 100.0},
    ],
    "gaps": [
        {"between": ["PLATE_1", "PLATE_2"], "gap": 0.0, "contact_area": 100.0,
         "overlap_ratio": 1.0},
        {"between": ["PLATE_2", "PLATE_3"], "gap": 0.0, "contact_area": 100.0,
         "overlap_ratio": 1.0},
    ],
    "for_laminate_analysis": {
        "unit_system": "SI_mm",
        "laminae": [{"thickness": 1.0, "material_name": None}] * 3,
        "total_thickness_mm": 3.0,
        "panel": {"L1": 10.0},
    },
}
AL = {"type": "isotropic", "E": 68900.0, "nu": 0.33}
CF = {"type": "orthotropic_2d", "E1": 138000.0, "E2": 8960.0, "G12": 7100.0, "nu12": 0.30}


def _named(name="AL6061", n=3):
    """재질 이름이 적힌 판 — StepForge 가 재질을 아는 경우."""
    import copy
    s = copy.deepcopy(LIVE_STACKUP)
    for lay in s["layers"]:
        lay["material"] = name
    s["for_laminate_analysis"]["laminae"] = [
        {"thickness": 1.0, "material_name": name} for _ in range(n)]
    return s



def test_ready_is_a_promise_that_the_laminate_validates():
    """다 채웠어도 물성이 틀리면 다음 도구가 E 코드로 거절한다 — ready 는 검증까지 지난 약속이다."""
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": dict(AL, nu=0.6)})
    d = env["data"]
    assert d["ready"] is False and d["laminate"] is None        # 반쯤 맞는 laminate 를 내보내지 않는다
    m = next(x for x in d["missing"] if x["what"] == "valid_laminate")
    assert m["errors"][0]["code"] == "E201" and "materials" in m["where"]
    assert srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL})["data"]["ready"] is True


def test_validation_warnings_surface_at_intake():
    """SI_mm 에 밀도를 kg/m³ 로 넣으면 다음 도구에서야 보일 W110 을 여기서 낸다."""
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": dict(AL, rho=2700.0)})
    assert env["data"]["ready"] is True
    assert any(w["code"] == "W110" and w.get("field", "").endswith("material.rho")
               for w in env["warnings"])

# ── ① 거절이 먼저다 ─────────────────────────────────────────────────────────

def test_missing_material_properties_refuses():
    """형상에는 물성이 없다 — 반쯤 채운 laminate 를 내보내지 않는다."""
    d = srv.build_laminate_from_geometry(LIVE_STACKUP)["data"]
    assert d["ready"] is False
    assert d["laminate"] is None
    kinds = {m["what"] for m in d["missing"]}
    assert "materials" in kinds


def test_missing_block_tells_where_to_get_it():
    d = srv.build_laminate_from_geometry(LIVE_STACKUP)["data"]
    mat = next(m for m in d["missing"] if m["what"] == "materials")
    assert "MaterialTwin" in mat["where"]
    assert mat["layers"] and all("index" in l for l in mat["layers"])


def test_orthotropic_without_angle_refuses():
    """직교이방은 적층각이 반드시 있어야 한다 — 형상이 알 수 없다."""
    d = srv.build_laminate_from_geometry(_named("T300"),
                                         materials={"T300": CF})["data"]
    assert d["ready"] is False
    ang = next(m for m in d["missing"] if m["what"] == "angles")
    assert "공정 스펙" in ang["why"]


def test_isotropic_without_angle_is_fine():
    """등방 층은 적층각이 무의미하므로 0 으로 채운다."""
    d = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL})["data"]
    assert d["ready"] is True
    assert all(l["angle_deg"] == 0.0 for l in d["laminate"]["laminae"])


def test_angle_count_mismatch_refuses():
    d = srv.build_laminate_from_geometry(_named("T300"), materials={"T300": CF},
                                         angles=[0.0, 90.0])["data"]
    assert d["ready"] is False
    assert any("수가 다르다" in m["why"] for m in d["missing"])


def test_not_a_stack_relays_their_reason():
    """StepForge 가 적층이 아니라고 하면 그쪽 사유를 전하고 멈춘다."""
    d = srv.build_laminate_from_geometry(
        {"is_stack": False, "reason": "축이 한 방향으로 안 모임"})["data"]
    assert d["ready"] is False
    assert any("축이 한 방향으로 안 모임" in m["why"] for m in d["missing"])


def test_interference_refuses():
    """겹친 층은 두께를 더할 수 없다 — StepForge 도 블록을 안 낸다."""
    d = srv.build_laminate_from_geometry(
        {"is_stack": False, "interference": [{"penetration_thickness": 0.2}],
         "reason": "축 위에서 겹침"})["data"]
    assert d["ready"] is False
    assert any(m["what"] in ("interference", "is_stack") for m in d["missing"])


def test_missing_block_is_reported():
    d = srv.build_laminate_from_geometry({"is_stack": True, "layers": []})["data"]
    assert d["ready"] is False
    assert any(m["what"] == "for_laminate_analysis" for m in d["missing"])


# ── ② 끊어진 자리를 메운다 ──────────────────────────────────────────────────

def test_full_response_and_bare_block_both_accepted():
    """전체 응답이든 for_laminate_analysis 블록이든 받는다."""
    a = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL})["data"]
    b = srv.build_laminate_from_geometry(_named()["for_laminate_analysis"],
                                         materials={"AL6061": AL})["data"]
    assert a["ready"] and b["ready"]
    assert a["laminate"] == b["laminate"]


def test_produced_laminate_actually_works():
    """**체인이 실제로 통하는가** — 이 서버 역사의 결함 유형(GATE-07)을 막는 시험이다."""
    d = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL},
                                         panel={"Lx": 10.0, "Ly": 10.0})["data"]
    assert d["ready"] is True
    out = srv.compute_buckling(d["laminate"], panel=d["panel"], applied_Nx=1.0)
    assert out["errors"] == []
    assert out["data"]["N_cr"] > 0
    ply = srv.recover_ply_stresses(d["laminate"], loads={"N": [-10.0, 0.0, 0.0]},
                                   panel=d["panel"])
    assert ply["errors"] == []
    assert "governing_mode" in ply["data"]       # panel 이 유효해 게이트가 돈다


def test_thickness_and_order_are_carried_through():
    d = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL})["data"]
    lam = d["laminate"]["laminae"]
    assert len(lam) == 3
    assert [l["thickness"] for l in lam] == [1.0, 1.0, 1.0]
    assert d["laminate"]["unit_system"] == "SI_mm"


def test_explicit_angles_are_used_in_order():
    d = srv.build_laminate_from_geometry(_named("T300"), materials={"T300": CF},
                                         angles=[0.0, 90.0, 45.0])["data"]
    assert d["ready"] is True
    assert [l["angle_deg"] for l in d["laminate"]["laminae"]] == [0.0, 90.0, 45.0]


# ── ③ 종횡비 상실 — '보수적' 이라 말하지 않는다 ─────────────────────────────

def test_l1_only_becomes_equivalent_square_with_warning():
    """옛 판 모양(L1 하나)이라 legacy 로 갈린다 — 전환 구간 분기 뒤의 이름이다."""
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL})
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "equivalent_square_legacy"
    assert pr["aspect_ratio_known"] is False
    assert env["data"]["panel"] == {"Lx": 10.0, "Ly": 10.0}
    msg = next(w["message"] for w in env["warnings"] if "종횡비" in w["message"])
    assert "방향이 도구마다 반대" in msg
    assert "비보수" in msg                       # '보수적' 이라고만 말하면 안 된다


def test_explicit_panel_overrides_and_marks_known():
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL},
                                           panel={"Lx": 70.0, "Ly": 69.0})
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "explicit" and pr["aspect_ratio_known"] is True
    assert env["data"]["panel"] == {"Lx": 70.0, "Ly": 69.0}
    assert not any("종횡비" in w["message"] for w in env["warnings"])


def test_l1_l2_pair_is_used_when_stepforge_provides_it():
    """StepForge 가 치수를 내주면(요청 보냄) 그대로 쓴다 — 미리 받아 둔다."""
    import copy
    s = _named()
    s["for_laminate_analysis"]["panel"] = {"L1": 70.0, "L2": 69.0}
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL}, load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "stepforge_L1_L2" and pr["aspect_ratio_known"] is True
    assert env["data"]["panel"] == {"Lx": 70.0, "Ly": 69.0}
    assert not any("종횡비" in w["message"] for w in env["warnings"])


def test_aspect_ratio_loss_direction_really_flips():
    """경고가 주장하는 것을 시험이 직접 확인한다 — 방향이 도구마다 반대다."""
    import math
    fold = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 0.03},
        {"material": {"type": "isotropic", "E": 0.894, "nu": 0.49},
         "angle_deg": 0.0, "thickness": 0.05},
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 0.03}]}
    area = 4830.0
    eq = math.sqrt(area)
    slender = srv.compute_buckling(fold, panel={"Lx": 300.0, "Ly": area / 300.0})
    square = srv.compute_buckling(fold, panel={"Lx": eq, "Ly": eq})
    # 좌굴: 등가정사각이 낮게 → 보수적
    assert square["data"]["N_cr"] < slender["data"]["N_cr"]
    # 순응층 게이트: 세장 판은 경고가 뜨고 등가정사각은 안 뜬다 → 비보수
    assert any("과대평가" in w["message"] for w in slender["warnings"])
    assert not any("과대평가" in w["message"] for w in square["warnings"])


def test_absent_panel_is_reported():
    import copy
    s = _named()
    s["for_laminate_analysis"]["panel"] = None
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    assert env["data"]["panel"] is None
    assert env["data"]["panel_resolution"]["source"] == "absent"
    assert any("panel 을 정하지 못했다" in w["message"] for w in env["warnings"])


# ── 굽힘 연계 (포털 절차 R1 이 쓰는 길) ─────────────────────────────────────

def test_bend_profile_smallest_radius_is_selected():
    env = srv.build_laminate_from_geometry(
        _named(), materials={"AL6061": AL},
        bend={"bends": [{"radius": 6.0, "thickness": 1.2, "width": 40.0, "axis": "y"},
                        {"radius": 3.0, "thickness": 1.2, "width": 40.0, "axis": "y"}]})
    b = env["data"]["bend"]
    assert b["bend_radius"] == 3.0                 # 가장 작은 반경 = 응력이 가장 크다
    assert b["selected"] == "smallest_radius"
    assert "solve_prescribed_curvature" in b["chain"]


def test_bend_explicit_radius_field():
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL},
                                           bend={"radius": 6.0})
    assert env["data"]["bend"]["bend_radius"] == 6.0


def test_unreadable_bend_warns():
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL},
                                           bend={"nope": 1})
    assert "bend" not in env["data"]
    assert any("굽힘반경을 읽지 못했다" in w["message"] for w in env["warnings"])


def test_bend_chain_actually_runs():
    """R1 이 쓰는 길 — 굽힘반경 → 굽힘응력 → 임계 결함크기까지 통하는가."""
    env = srv.build_laminate_from_geometry(
        _named("UTG", n=1), materials={"UTG": {"type": "isotropic", "E": 71000.0,
                                               "nu": 0.22}},
        bend={"bends": [{"radius": 3.0}]})
    d = env["data"]
    assert d["ready"] is True
    r = d["bend"]["bend_radius"]
    pc = srv.solve_prescribed_curvature(d["laminate"], bend_radius=r)
    assert pc["errors"] == []
    eps = pc["data"]["surface_strain"]["applied_strain_x"]["top"]
    sigma = eps * 71000.0 / (1.0 - 0.22 ** 2)
    br = srv.assess_brittle_fracture(d["laminate"], ply=0,
                                     fracture={"K_Ic": 0.75 * 31.6227766},
                                     applied_stress=sigma)
    assert br["errors"] == []
    assert br["data"]["critical_flaw_size"]["a_c"] > 0


# ── 형상 경고 ───────────────────────────────────────────────────────────────

def test_thickness_disagreement_is_noted():
    import copy
    s = _named()
    s["thickness_check"] = {"sum_layers": 3.0, "bbox_along_axis": 4.0, "agree": False}
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    assert any("맞지 않는다" in n for n in env["data"]["geometry_notes"])


def test_large_gap_is_noted():
    import copy
    s = _named()
    s["gaps"] = [{"between": ["PLATE_1", "PLATE_2"], "gap": 0.5}]
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    assert any("간극" in n for n in env["data"]["geometry_notes"])


def test_bad_input_rejected():
    env = srv.build_laminate_from_geometry("not a dict")
    assert env["errors"][0]["field"] == "stackup"


def test_determinism():
    args = dict(materials={"AL6061": AL}, panel={"Lx": 70.0, "Ly": 69.0},
                bend={"bends": [{"radius": 3.0}]})
    a = srv.build_laminate_from_geometry(_named(), **args)
    b = srv.build_laminate_from_geometry(_named(), **args)
    assert a["metadata"]["payload_hash"] == b["metadata"]["payload_hash"]
    assert a["data"] == b["data"]


def test_geometry_cannot_know_is_documented():
    """무엇을 형상이 모르는지 모듈이 한 자리에 적어 둔다.

    셋이다 — 섬유각(공정 스펙) · 물성(MaterialTwin) · 하중 축(L1 ≥ L2 는 기하 순서일 뿐).
    """
    assert set(GI.GEOMETRY_CANNOT_KNOW) == {"angle_deg", "material_properties", "load_axis"}


# ── 하중 축 — L1 ≥ L2 는 기하 순서, {Lx, Ly} 는 하중 순서 ────────────────────

def _sized(l1=300.0, l2=16.1, fill=None):
    import copy
    s = _named()
    s["for_laminate_analysis"]["panel"] = {"L1": l1, "L2": l2}
    s["outline"] = {"area": l1 * l2 * (fill or 1.0), "c1": l1 / 2, "c2": l2 / 2,
                    "axes": ["x", "y"], "L1": l1, "L2": l2,
                    **({"fill": fill} if fill is not None else {})}
    return s


def test_load_axis_defaults_to_long_side_with_a_warning():
    """조용히 고르면 안 된다 — 뒤집으면 세장 판에서 N_cr 이 실측 최대 4.0배 달라진다."""
    env = srv.build_laminate_from_geometry(_sized(), materials={"AL6061": AL})
    assert env["data"]["panel"] == {"Lx": 300.0, "Ly": 16.1}
    assert env["data"]["load_axis"] == "L1_assumed"
    msg = next(w["message"] for w in env["warnings"] if "하중" in w["message"])
    assert "기하 순서" in msg and "하중 순서" in msg


def test_load_axis_l2_puts_short_side_on_x():
    env = srv.build_laminate_from_geometry(_sized(), materials={"AL6061": AL},
                                           load_axis="L2")
    assert env["data"]["panel"] == {"Lx": 16.1, "Ly": 300.0}
    assert env["data"]["load_axis"] == "L2"
    assert not any("하중" in w["message"] for w in env["warnings"])


def test_load_axis_l1_is_explicit_and_quiet():
    env = srv.build_laminate_from_geometry(_sized(), materials={"AL6061": AL},
                                           load_axis="L1")
    assert env["data"]["panel"] == {"Lx": 300.0, "Ly": 16.1}
    assert env["data"]["load_axis"] == "L1"
    assert not any("하중" in w["message"] for w in env["warnings"])


def test_load_axis_swap_really_changes_buckling():
    """경고가 주장하는 것을 시험이 직접 확인한다."""
    a = srv.build_laminate_from_geometry(_sized(), materials={"AL6061": AL},
                                         load_axis="L1")["data"]
    b = srv.build_laminate_from_geometry(_sized(), materials={"AL6061": AL},
                                         load_axis="L2")["data"]
    na = srv.compute_buckling(a["laminate"], panel=a["panel"])["data"]["N_cr"]
    nb = srv.compute_buckling(b["laminate"], panel=b["panel"])["data"]["N_cr"]
    assert max(na, nb) / min(na, nb) > 3.0            # 세장 판 — 실측 3.98배


def test_load_axis_is_irrelevant_for_the_compliant_core_gate():
    """순응층 게이트는 min(a,b) 라 뒤집어도 같다 — 경고가 그렇게 말한다."""
    import re
    fold = {"unit_system": "SI_mm", "laminae": [
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 0.03},
        {"material": {"type": "isotropic", "E": 0.894, "nu": 0.49},
         "angle_deg": 0.0, "thickness": 0.05},
        {"material": {"type": "isotropic", "E": 71000.0, "nu": 0.22},
         "angle_deg": 0.0, "thickness": 0.03}]}
    got = []
    for lx, ly in ((300.0, 16.1), (16.1, 300.0)):
        w = [x["message"] for x in srv.compute_buckling(fold, panel={"Lx": lx, "Ly": ly})
             ["warnings"] if "과대평가" in x["message"]]
        m = re.search(r"([\d.]+)배 과대평가", w[0]) if w else None
        got.append(m.group(1) if m else None)
    assert got[0] == got[1] is not None


def test_square_outline_makes_load_axis_moot():
    """정사각이면 뒤집어도 같아 경고가 의미를 잃는다 — 종횡비를 함께 보고한다."""
    env = srv.build_laminate_from_geometry(_sized(70.0, 69.0), materials={"AL6061": AL})
    msg = next(w["message"] for w in env["warnings"] if "하중" in w["message"])
    assert "1.01" in msg                               # 종횡비를 숫자로 적는다


def test_bad_load_axis_rejected():
    assert srv.build_laminate_from_geometry(
        _sized(), load_axis="x")["errors"][0]["field"] == "load_axis"
    assert srv.build_laminate_from_geometry(
        _sized(), load_axis="Lx")["errors"][0]["field"] == "load_axis"


# ── 외곽 채움비 — 직사각 이상화의 한계 ──────────────────────────────────────

def test_low_fill_warns_about_rectangular_idealization():
    env = srv.build_laminate_from_geometry(_sized(70.0, 69.0, fill=0.787),
                                           materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["panel_resolution"]["fill"] == pytest.approx(0.787)
    assert any("채움비" in w["message"] and "직사각 a×b 가정" in w["message"]
               for w in env["warnings"])


def test_full_fill_stays_quiet():
    env = srv.build_laminate_from_geometry(_sized(70.0, 69.0, fill=1.0),
                                           materials={"AL6061": AL}, load_axis="L1")
    assert not any("채움비" in w["message"] for w in env["warnings"])


def test_absent_fill_is_not_invented():
    env = srv.build_laminate_from_geometry(_sized(70.0, 69.0),
                                           materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["panel_resolution"]["fill"] is None
    assert not any("채움비" in w["message"] for w in env["warnings"])


# ── 전환 구간 — panel.L1 의 뜻이 바뀐다 (StepForge 가 equivalent_square 를 남긴다) ──

def _panel_raw(raw):
    import copy
    s = _named()
    s["for_laminate_analysis"]["panel"] = raw
    return s


def test_legacy_l1_alone_is_read_as_equivalent_square():
    """옛 판 — panel.L1 하나면 √면적이다."""
    env = srv.build_laminate_from_geometry(_panel_raw({"L1": 69.5}),
                                           materials={"AL6061": AL})
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "equivalent_square_legacy"
    assert env["data"]["panel"] == {"Lx": 69.5, "Ly": 69.5}
    assert any("옛 꼴" in w["message"] for w in env["warnings"])


def test_new_shape_pair_wins_over_equivalent_square():
    env = srv.build_laminate_from_geometry(
        _panel_raw({"L1": 70.0, "L2": 69.0, "equivalent_square": 69.5}),
        materials={"AL6061": AL}, load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "stepforge_L1_L2"
    assert env["data"]["panel"] == {"Lx": 70.0, "Ly": 69.0}


def test_new_shape_without_l2_must_not_read_l1_as_root_area():
    """**전환 구간의 조용한 오독** — L1 은 긴 변이지 √면적이 아니다.

    새 판에서 직사각을 못 재면 {"L1": 긴변, "equivalent_square": √면적} 이 올 수 있다.
    L1 을 √면적으로 읽으면 세장 판에서 면적을 자릿수로 틀린다(300×300 vs 69.5×69.5).
    """
    env = srv.build_laminate_from_geometry(
        _panel_raw({"L1": 300.0, "equivalent_square": 69.5}),
        materials={"AL6061": AL})
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "equivalent_square"
    assert env["data"]["panel"] == {"Lx": 69.5, "Ly": 69.5}     # 300 이 아니다
    assert pr["long_side_seen"] == 300.0
    assert any("긴 변 300.0 는 쓰지 않고" in w["message"] for w in env["warnings"])


def test_equivalent_square_paths_both_warn_about_aspect_ratio():
    for raw in ({"L1": 69.5}, {"L1": 300.0, "equivalent_square": 69.5}):
        env = srv.build_laminate_from_geometry(_panel_raw(raw),
                                               materials={"AL6061": AL})
        assert any("종횡비" in w["message"] for w in env["warnings"])


def test_misreading_l1_would_have_been_an_order_of_magnitude():
    """오독이 얼마나 나쁜지 — 면적으로 18배다(이 시험이 수정의 근거다)."""
    good = srv.build_laminate_from_geometry(
        _panel_raw({"L1": 300.0, "equivalent_square": 69.5}),
        materials={"AL6061": AL})["data"]["panel"]
    area_good = good["Lx"] * good["Ly"]
    area_bad = 300.0 * 300.0
    assert area_bad / area_good > 15.0


# ── StepForge 가 못 박은 세 꼴 (2026-11-07 합의) ────────────────────────────
# ① 외곽 없음 → panel: null
# ② 넓이는 쟀고 직사각은 못 쟀다 → {"equivalent_square"} 만 (L1·L2 를 아예 뺀다)
# ③ 다 쟀다 → {"L1","L2","equivalent_square"}
# 그래서 L1 이 있으면 늘 L2 도 있다 — 「L1 + eq」 는 그쪽에서 안 나온다(옛 꼴 방어로만 남는다)

def test_shape_1_null_panel():
    env = srv.build_laminate_from_geometry(_panel_raw(None), materials={"AL6061": AL})
    assert env["data"]["panel"] is None
    assert env["data"]["panel_resolution"]["source"] == "absent"


def test_shape_2_equivalent_square_only():
    """L1·L2 가 아예 없다 — 그래도 등가 정사각으로 돌고 까닭을 올린다."""
    s = _panel_raw({"equivalent_square": 69.5})
    s["notes"] = ["단면 면의 경계 점을 못 얻어 넓이 최소 직사각형을 재지 못했다"]
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "equivalent_square"
    assert pr["long_side_seen"] is None
    assert env["data"]["panel"] == {"Lx": 69.5, "Ly": 69.5}
    # 문구가 꼴에 맞는다 — L1 이 없는데 L1 을 말하면 안 된다
    msg = next(w["message"] for w in env["warnings"] if "종횡비" in w["message"])
    assert "equivalent_square 만" in msg
    assert '{"L1": √외곽면적}' not in msg


def test_shape_3_full_pair():
    env = srv.build_laminate_from_geometry(
        _panel_raw({"L1": 300.0, "L2": 16.1, "equivalent_square": 69.5}),
        materials={"AL6061": AL}, load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "stepforge_L1_L2"
    assert env["data"]["panel"] == {"Lx": 300.0, "Ly": 16.1}
    assert not any("종횡비" in w["message"] for w in env["warnings"])


def test_legacy_shape_says_it_is_legacy():
    env = srv.build_laminate_from_geometry(_panel_raw({"L1": 69.5}),
                                           materials={"AL6061": AL})
    msg = next(w["message"] for w in env["warnings"] if "종횡비" in w["message"])
    assert "옛 꼴" in msg


# ── StepForge 의 notes 를 실제로 올린다 (지난 메시지에서 내가 틀리게 말한 자리) ──

def test_stepforge_notes_are_surfaced():
    """꼴 ② 의 **까닭**이 notes 에 온다 — 그걸 올리지 않으면 왜 근사인지 알 수 없다."""
    s = _panel_raw({"equivalent_square": 69.5})
    s["notes"] = ["단면 경계 점을 못 얻었다"]
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    notes = env["data"]["geometry_notes"]
    assert any("[StepForge]" in n and "단면 경계 점" in n for n in notes)
    assert any("[StepForge]" in w["message"] for w in env["warnings"])


def test_reasons_come_from_the_top_level_notes_only():
    """2026-11-07 합의 — 까닭은 `stackup.notes` 한 자리에만 온다.

    `outline.notes` 라는 칸은 만들지 않기로 했으므로 읽지 않는다. 투기적으로 읽어 두면
    시험이 '처리된다' 는 거짓 안심을 준다 — 원천이 내지 않는 것은 시험할 것도 없다.
    """
    s = _panel_raw({"L1": 70.0, "L2": 69.0, "equivalent_square": 69.5})
    s["notes"] = ["층마다 외곽이 크게 다르다 — 가운데 단면으로 쟀다"]
    s["outline"] = {"area": 4830.0, "L1": 70.0, "L2": 69.0}
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL}, load_axis="L1")
    assert any("[StepForge]" in n and "층마다 외곽" in n
               for n in env["data"]["geometry_notes"])


def test_my_own_notes_are_distinguishable_from_theirs():
    """내 관찰과 그쪽 까닭이 섞이면 누가 말한 것인지 알 수 없다."""
    s = _panel_raw({"L1": 70.0, "L2": 69.0, "equivalent_square": 69.5})
    s["notes"] = ["그쪽 까닭"]
    s["thickness_check"] = {"sum_layers": 3.0, "bbox_along_axis": 4.0, "agree": False}
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL}, load_axis="L1")
    notes = env["data"]["geometry_notes"]
    theirs = [n for n in notes if n.startswith("[StepForge")]
    mine = [n for n in notes if not n.startswith("[StepForge")]
    assert theirs and mine
    assert any("맞지 않는다" in n for n in mine)


def test_empty_notes_add_nothing():
    s = _panel_raw({"L1": 70.0, "L2": 69.0, "equivalent_square": 69.5})
    s["notes"] = []
    env = srv.build_laminate_from_geometry(s, materials={"AL6061": AL}, load_axis="L1")
    assert not any(n.startswith("[StepForge") for n in env["data"]["geometry_notes"])


# ── 읽는 칸의 계약 — StepForge 의 CONSUMERS 표와 짝이다 ─────────────────────

class _Watched(dict):
    """읽힌 키를 기록하는 dict — 중첩된 dict·list 도 감싼다."""

    def __init__(self, src, seen, path=""):
        super().__init__()
        self._seen = seen
        self._path = path
        for k, v in src.items():
            super().__setitem__(k, self._wrap(k, v))

    def _wrap(self, k, v):
        child = f"{self._path}.{k}" if self._path else k
        if isinstance(v, dict):
            return _Watched(v, self._seen, child)
        if isinstance(v, list):
            return [_Watched(x, self._seen, f"{child}[]") if isinstance(x, dict) else x
                    for x in v]
        return v

    def _note(self, k):
        self._seen.setdefault(self._path, set()).add(k)

    def get(self, k, *a):
        self._note(k)
        return super().get(k, *a)

    def __getitem__(self, k):
        self._note(k)
        return super().__getitem__(k)

    def __contains__(self, k):
        self._note(k)
        return super().__contains__(k)


def _full_stackup():
    """모든 칸을 채운 응답 — 읽히는 칸을 다 드러내려면 비어 있으면 안 된다."""
    return {
        "project": "p", "considered": 3, "is_stack": True, "axis": "z",
        "axis_vector": [0.0, 0.0, 1.0], "basis": "contact_normal_area_weighted",
        "axis_agreement": 1.0, "job_call": None, "truncated": False, "omitted": 0,
        "thickness_check": {"sum_layers": 3.0, "bbox_along_axis": 4.0, "agree": False},
        "outline": {"area": 4830.0, "c1": 35.0, "c2": 34.5, "axes": ["x", "y"],
                    "L1": 70.0, "L2": 69.0, "L1_axis": [1.0, 0.0, 0.0], "fill": 0.8},
        "notes": ["그쪽 까닭"],
        "layers": [{"part": f"P{i}", "order": i, "thickness": 1.0, "material": "AL6061",
                    "range": [i, i + 1], "area": 100.0} for i in range(3)],
        "gaps": [{"between": ["P0", "P1"], "gap": 0.5, "contact_area": 100.0,
                  "overlap_ratio": 1.0}],
        "for_laminate_analysis": {
            "unit_system": "SI_mm",
            "laminae": [{"thickness": 1.0, "material_name": "AL6061"} for _ in range(3)],
            "total_thickness_mm": 3.0,
            "panel": {"L1": 70.0, "L2": 69.0, "equivalent_square": 69.5},
        },
    }


def test_stepforge_fields_read_matches_the_contract():
    """**읽는 칸이 선언과 같은가** — StepForge 의 CONSUMERS 표와 짝이다.

    내가 목록 밖의 칸을 읽기 시작하면 여기서 걸린다. 그때는 코드를 고치는 것이 아니라
    `STEPFORGE_FIELDS_READ` 에 더하고 **StepForge 에 알려야** 한다 — 그쪽 표에도
    올라가야 그쪽 갈래가 그 칸을 말없이 빼지 않는다.
    """
    seen: dict[str, set] = {}
    watched = _Watched(_full_stackup(), seen)
    env = srv.build_laminate_from_geometry(watched, materials={"AL6061": AL},
                                           load_axis="L1")
    assert env["data"]["ready"] is True          # 끝까지 돌아야 읽는 칸이 다 드러난다

    declared = {k: set(v) for k, v in GI.STEPFORGE_FIELDS_READ.items()}
    for k, v in GI.STEPFORGE_FIELDS_DIAGNOSTIC_ONLY.items():
        declared.setdefault(k, set()).update(v)
    extra = {}
    for path, keys in seen.items():
        allowed = declared.get(path)
        if allowed is None:
            extra[path] = sorted(keys)          # 선언에 없는 **경로**
        else:
            over = keys - allowed
            if over:
                extra[path] = sorted(over)      # 선언에 없는 **키**
    assert extra == {}, (
        f"선언하지 않은 칸을 읽었다: {extra}. STEPFORGE_FIELDS_READ 에 더하고 "
        f"StepForge 에 알릴 것(그쪽 CONSUMERS 표에도 올라가야 한다)")


def test_contract_has_no_unused_declarations():
    """선언만 하고 안 읽는 칸은 없어야 한다 — 그쪽 표를 쓸데없이 묶는다."""
    seen: dict[str, set] = {}
    watched = _Watched(_full_stackup(), seen)
    srv.build_laminate_from_geometry(watched, materials={"AL6061": AL}, load_axis="L1")
    # 꼴 ②·옛 꼴·거절 경로도 밟아야 panel 의 다른 키와 reason·interference 가 드러난다
    for raw in ({"equivalent_square": 69.5}, {"L1": 69.5}, {"Lx": 70.0, "Ly": 69.0}):
        s = _Watched({**_full_stackup(),
                      "for_laminate_analysis": {
                          **_full_stackup()["for_laminate_analysis"], "panel": raw}}, seen)
        srv.build_laminate_from_geometry(s, materials={"AL6061": AL})
    for s_raw in ({"is_stack": False, "reason": "r"},
                  {"is_stack": False, "interference": [{"x": 1}], "reason": "r"}):
        srv.build_laminate_from_geometry(_Watched(s_raw, seen))
    # `material` 진단 경로 — 값 출처가 아니라 "키가 틀렸다" 를 말해 주려고 본다
    s_alt = _full_stackup()
    s_alt["for_laminate_analysis"]["laminae"] = [
        {"thickness": 1.0, "material": "AL6061"} for _ in range(3)]
    srv.build_laminate_from_geometry(_Watched(s_alt, seen), materials={"AL6061": AL},
                                     load_axis="L1")
    # 맨 위의 laminae·unit_system 판별(맨몸 블록 가리기) — 전체 응답 꼴에서도 밟힌다
    srv.build_laminate_from_geometry(
        _Watched({"laminae": [{"thickness": 1.0, "material_name": "AL6061"}],
                  "unit_system": "SI_mm", "panel": {"L1": 70.0, "L2": 69.0}}, seen),
        materials={"AL6061": AL}, load_axis="L1")

    unread = {}
    for path, keys in GI.STEPFORGE_FIELDS_READ.items():
        got = seen.get(path, set())
        miss = set(keys) - got
        if miss:
            unread[path] = sorted(miss)
    assert unread == {}, f"선언했지만 읽지 않는 칸: {unread}"


def test_bare_block_form_still_works():
    """맨몸 `for_laminate_analysis` 블록을 넘겨도 돈다 — 내 편의 경로다.

    경로 루트가 달라 계약 시험과는 섞지 않는다(그쪽 CONSUMERS 표는 전체 응답 꼴이다).
    """
    blk = _full_stackup()["for_laminate_analysis"]
    env = srv.build_laminate_from_geometry(blk, materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["ready"] is True
    assert env["data"]["panel"] == {"Lx": 70.0, "Ly": 69.0}


def test_diagnostic_only_fields_are_not_value_sources():
    """진단용 칸은 **값으로 쓰이지 않는다** — 그래서 StepForge 표에 올라가지 않아도 된다.

    `material` 은 그쪽 응답에 없는 칸이다. 사람이 `layers[]` 쪽 이름으로 잘못 적어 왔을 때
    무엇이 틀렸는지 말해 주려고만 본다 — 그것으로 물성을 찾으면 조용히 받아 주는 것이 되고,
    이 서버는 panel 의 모르는 키도 실패시킨다(같은 태도여야 한다).
    """
    assert GI.STEPFORGE_FIELDS_DIAGNOSTIC_ONLY == {
        "for_laminate_analysis.laminae[]": ("material",)}
    env = srv.build_laminate_from_geometry(
        {"unit_system": "SI_mm", "panel": {"L1": 70.0, "L2": 69.0},
         "laminae": [{"thickness": 1.0, "material": "AL6061"}]},
        materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["ready"] is False            # 값으로 쓰지 않았다
    diag = [l["wrong_key"] for m in env["data"]["missing"]
            for l in m.get("layers", []) if l.get("wrong_key")]
    assert diag and "material_name" in diag[0]      # 무엇이 틀렸는지는 말해 준다


def test_disagreeing_material_keys_are_not_discarded_silently():
    """둘 다 다른 값으로 오면 한쪽을 버리는 것이다 — 조용히 버리지 않는다."""
    env = srv.build_laminate_from_geometry(
        {"unit_system": "SI_mm", "panel": {"L1": 70.0, "L2": 69.0},
         "laminae": [{"thickness": 1.0, "material_name": "AL6061",
                      "material": "STEEL"}]},
        materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["ready"] is True              # material_name 이 옳은 키다
    assert any("다른 값으로" in n and "STEEL" in n for n in env["data"]["geometry_notes"])


def test_agreeing_material_keys_stay_quiet():
    env = srv.build_laminate_from_geometry(
        {"unit_system": "SI_mm", "panel": {"L1": 70.0, "L2": 69.0},
         "laminae": [{"thickness": 1.0, "material_name": "AL6061",
                      "material": "AL6061"}]},
        materials={"AL6061": AL}, load_axis="L1")
    assert env["data"]["ready"] is True
    assert not any("다른 값으로" in n for n in env["data"]["geometry_notes"])


# ── StepForge 판 치수 착지 (D-679, main d2f3c30) ──────────────────────────────
# **값을 지어내지 않았다.** 아래 LIVE_* 는 2026-11-07 에 StepForge 가 라이브에서 불러
# 보고 알려 준 실제 값이다(300 × 16.1 판 셋, 시험 과제). 비정사각 네 갈래를 이 값과
# 그 변형으로 끝까지 돌린다.
LIVE_PANEL = {"L1": 300.0, "L2": 16.1, "equivalent_square": 69.498}
LIVE_OUTLINE = {"area": 4830.0, "c1": 150.0, "c2": 8.05,
                "L1": 300.0, "L2": 16.1, "L1_axis": [1.0, 0.0, 0.0], "fill": 1.0}
LIVE_MAT = {"AL6061": {"type": "isotropic", "E": 68900.0, "nu": 0.33}}


_KEEP = object()        # panel=None 은 "판 치수를 못 쟀다" 라는 **값**이다 — 기본값과 구분한다


def _live_block(panel=_KEEP, outline=_KEEP, layers=2):
    return {"is_stack": True,
            "outline": dict(LIVE_OUTLINE if outline is _KEEP else outline),
            "for_laminate_analysis": {
                "unit_system": "SI_mm",
                "panel": LIVE_PANEL if panel is _KEEP else panel,
                "laminae": [{"thickness": 0.5, "material_name": "AL6061"}] * layers}}


def test_live_slender_panel_keeps_the_aspect_ratio():
    """세장 판(300 × 16.1) — 등가 정사각으로 읽으면 면적이 18.6배 틀린다."""
    env = srv.build_laminate_from_geometry(_live_block(), materials=LIVE_MAT,
                                           angles=[0.0, 0.0], load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "stepforge_L1_L2"
    assert pr["panel"] == {"Lx": 300.0, "Ly": 16.1}
    assert pr["panel"]["Lx"] * pr["panel"]["Ly"] == pytest.approx(LIVE_OUTLINE["area"])
    # 등가 정사각으로 읽었다면 69.498² = 4830 이라 면적은 같지만 종횡비를 잃는다
    assert pr["aspect_ratio_known"] is True


@pytest.mark.parametrize("panel,source", [
    (None, "absent"),                                        # 꼴 ① 판 치수를 못 쟀다
    ({"equivalent_square": 69.498}, "equivalent_square"),    # 꼴 ② 직사각을 못 세웠다
    (LIVE_PANEL, "stepforge_L1_L2"),                         # 꼴 ③ 보통
])
def test_three_declared_panel_shapes(panel, source):
    """StepForge 가 선언한 세 꼴을 모두 갈라 읽는다 (2026-11-07 계약)."""
    env = srv.build_laminate_from_geometry(_live_block(panel=panel), materials=LIVE_MAT,
                                           angles=[0.0, 0.0], load_axis="L1")
    assert env["data"]["panel_resolution"]["source"] == source


def test_live_chain_runs_to_shear_buckling():
    """만든 laminate 가 §22 전단 좌굴까지 실제로 통한다."""
    d = srv.build_laminate_from_geometry(_live_block(), materials=LIVE_MAT,
                                         angles=[0.0, 0.0], load_axis="L1")["data"]
    assert d["ready"] is True
    axial = srv.compute_buckling(d["laminate"], d["panel"])
    assert axial["data"]["N_cr"] > 0
    shear = srv.compute_buckling(d["laminate"], d["panel"], loads={"Nxy": 1.0})
    conv = shear["data"]["convergence"]
    # 종횡비 18.6 이면 항수 규칙이 거친 격자에 ceil(1.4 × 18.6) = 27, 조밀 격자에 그 1.5배인
    # ceil(2.1 × 18.6) = 40 을 준다 — 조밀 격자는 긴 방향도 1.5배다(§22.9)
    assert conv["terms_coarse"][0] == 27 and conv["terms"][0] == 40
    assert conv["converged"] is True and conv["truncated"] is False


# StepForge 가 라이브(main d2f3c30)에서 불러 적어 준 **실제** 비직사각 외곽.
# 지어낸 값이 아니다 — 2026-11-07 에 요청해서 받았다.
LIVE_NONRECT = {
    # ㄱ자 (100×20 + 20×60, 모서리 20×20 을 공유해 넓이 2800 — 3200 이 아니다)
    "el": {"area": 2800.0, "L1": 100.0, "L2": 60.0, "L1_axis": [1.0, 0.0, 0.0],
           "fill": 0.466666667, "equivalent_square": 52.915026221},
    # 타원 (반지름 60·30) — 곡선이 방향을 정해 L1_axis 가 0.067° 어긋난다
    "ellipse": {"area": 5654.86677546, "L1": 119.999939469, "L2": 60.00012229,
                "L1_axis": [0.999999323, -0.001163273, 0.0],
                "fill": 0.785396959, "equivalent_square": 75.198848232},
    # 폰 디스플레이 (150×70, 세로 모서리 반경 8) — **거의 직사각이라 조용해야 한다**
    "phone": {"area": 10445.0619298, "L1": 150.0, "L2": 70.0, "L1_axis": [1.0, 0.0, 0.0],
              "fill": 0.994767803, "equivalent_square": 102.201085756},
}


@pytest.mark.parametrize("key,warns", [("phone", False), ("ellipse", True), ("el", True)])
def test_fill_gate_on_real_nonrectangular_outlines(key, warns):
    """실제 외곽 셋으로 침묵·경고 경계를 박는다.

    폰 디스플레이(모서리 반경 8)는 fill 0.9948 로 **조용해야 한다** — 둥근 모서리까지
    경고하면 경고가 쓸모를 잃는다. 타원(π/4 = 0.785)과 ㄱ자(0.467)는 걸린다.
    """
    src = LIVE_NONRECT[key]
    outline = {"area": src["area"], "c1": src["L1"] / 2, "c2": src["L2"] / 2,
               "L1": src["L1"], "L2": src["L2"], "L1_axis": src["L1_axis"],
               "fill": src["fill"]}
    panel = {"L1": src["L1"], "L2": src["L2"], "equivalent_square": src["equivalent_square"]}
    env = srv.build_laminate_from_geometry(_live_block(panel=panel, outline=outline),
                                           materials=LIVE_MAT, angles=[0.0, 0.0],
                                           load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "stepforge_L1_L2"
    assert pr["fill"] == pytest.approx(src["fill"])
    assert pr["L1_axis"] == src["L1_axis"]
    assert any("채움비" in w["message"] for w in env["warnings"]) is warns


@pytest.mark.parametrize("key", sorted(LIVE_NONRECT))
def test_their_equivalent_square_is_the_root_of_the_area(key):
    """계약 성질 — `equivalent_square` 는 √넓이다(옛 `L1` 의 값).

    뜻이 또 바뀌면 여기서 걸린다. 실제 라이브 값으로 1e-9 안에서 성립한다.
    """
    src = LIVE_NONRECT[key]
    assert src["equivalent_square"] ** 2 == pytest.approx(src["area"], rel=1e-9)
    assert src["area"] / (src["L1"] * src["L2"]) == pytest.approx(src["fill"], rel=1e-8)


def test_their_ellipse_fill_is_pi_over_four():
    """타원이면 fill = π/4 다 — 그쪽 테셀레이션이 물리와 맞는지 보는 교차 확인."""
    import math as _m
    assert LIVE_NONRECT["ellipse"]["fill"] == pytest.approx(_m.pi / 4.0, rel=1e-5)
    # 넓이도 π·a·b 와 맞는다
    assert LIVE_NONRECT["ellipse"]["area"] == pytest.approx(_m.pi * 60.0 * 30.0, rel=1e-9)


def test_off_axis_direction_vector_is_read_not_dropped():
    """타원의 L1_axis 는 0.067° 어긋나 성분이 작다 — 치수 판정으로 걸러지면 안 된다."""
    src = LIVE_NONRECT["ellipse"]
    outline = {"area": src["area"], "L1": src["L1"], "L2": src["L2"],
               "L1_axis": src["L1_axis"], "fill": src["fill"]}
    panel = {"L1": src["L1"], "L2": src["L2"], "equivalent_square": src["equivalent_square"]}
    env = srv.build_laminate_from_geometry(_live_block(panel=panel, outline=outline),
                                           materials=LIVE_MAT, angles=[0.0, 0.0])
    assert env["data"]["panel_resolution"]["L1_axis"] == src["L1_axis"]
    assert GI._num(src["L1_axis"][1]) is False       # 음수라 치수 판정은 거른다


def test_pose_invariance_through_the_whole_chain():
    """30° 회전판 — 자세가 바뀌어도 **계산 결과는 같다**.

    L1 ≥ L2 가 자세 불변이고 load_axis 는 그 기하 틀에서 받으므로, 내 쪽은 월드 방향을
    값으로 쓰지 않는다. payload_hash 는 입력이 달라지니 달라지는 것이 맞다.
    """
    import math as _m

    def run(deg):
        rad = _m.radians(deg)
        outline = {**LIVE_OUTLINE,
                   "L1_axis": [_m.cos(rad), _m.sin(rad), 0.0]}
        env = srv.build_laminate_from_geometry(_live_block(outline=outline), materials=LIVE_MAT,
                                               angles=[0.0, 0.0], load_axis="L1")
        lam_panel = (env["data"]["laminate"], env["data"]["panel"])
        shear = srv.compute_buckling(*lam_panel, loads={"Nxy": 1.0})
        return env, shear["data"]["critical"]["multiplier"]

    base, lam0 = run(0.0)
    base_panel = dict(base["data"]["panel_resolution"])
    for deg in (30.0, 47.3, 90.0):
        env, lam = run(deg)
        pr = dict(env["data"]["panel_resolution"])
        assert pr.pop("L1_axis") != base_panel["L1_axis"]       # 자세는 달라졌다
        assert pr == {k: v for k, v in base_panel.items() if k != "L1_axis"}
        assert lam == pytest.approx(lam0, rel=1e-15)            # 결과는 같다
        assert env["metadata"]["payload_hash"] != base["metadata"]["payload_hash"]


def test_l1_axis_is_surfaced_for_choosing_the_load_axis():
    """StepForge 가 "하중축은 L1_axis 를 보고 정하라" 고 했으므로 응답에 올린다.

    값으로 쓰지는 않는다 — 올려 두면 load_axis 경고가 스스로 완결된다.
    """
    env = srv.build_laminate_from_geometry(_live_block(), materials=LIVE_MAT, angles=[0.0, 0.0])
    pr = env["data"]["panel_resolution"]
    assert pr["L1_axis"] == [1.0, 0.0, 0.0]
    msgs = " ".join(w["message"] for w in env["warnings"])
    assert "L1 변의 월드 방향" in msgs
    # 0 성분이 섞인 벡터를 치수 판정(_num, 양수만)으로 거르면 안 된다
    assert GI._num(0.0) is False


# ── 거절할 때 **왜** 인지도 말한다 (2026-11-14) ───────────────────────────────
# StepForge 는 까닭을 **응답 머리의 notes 한 자리에만** 싣는다. 그 올리기가 블록 조립 뒤에
# 있어서, 블록이 없어 이른 반환을 타면 까닭이 통째로 버려졌다 — 거절은 하는데 왜인지 말하지
# 않는 꼴이고, **가장 필요한 순간에** 사라졌다.
@pytest.mark.parametrize("stackup,what,reason", [
    ({"is_stack": True,
      "layers": [{"thickness": 0.5, "material": "AL6061"}],
      "skipped_parts": [{"path": "asm/part_7", "reason": "OCC 가 상자를 못 잰다"}],
      "skipped_parts_count": 1,
      "notes": ["파트 1 개를 건너뛰어 적층 환원(for_laminate_analysis)은 내지 않는다"]},
     "for_laminate_analysis", "건너뛰어"),
    ({"is_stack": False, "reason": "두께 축을 못 찾았다",
      "notes": ["면이 평행하지 않다"]}, "is_stack", "평행하지 않다"),
    ({"is_stack": True, "interference": [{"pair": "a-b"}],
      "notes": ["층 2·3 이 0.4mm 겹친다"]}, "interference", "겹친다"),
])
def test_refusal_carries_their_reason(stackup, what, reason):
    env = srv.build_laminate_from_geometry(stackup, materials=LIVE_MAT, angles=[0.0])
    d = env["data"]
    assert d["ready"] is False and d["laminate"] is None
    assert d["missing"][0]["what"] == what
    surfaced = " ".join(d["geometry_notes"])
    assert "[StepForge]" in surfaced and reason in surfaced


def test_missing_block_does_not_promise_a_retry_will_help():
    """**실행 불가능한 지시를 주지 않는다.**

    파트를 건너뛰거나 층이 겹쳐서 블록이 없는 것이면 `full=true` 로 다시 불러도 같다.
    PC2-03("y방향만 압축이다 — 축을 바꿔 호출할 것")과 같은 유형이라 그때처럼 고쳤다.
    """
    env = srv.build_laminate_from_geometry(
        {"is_stack": True, "layers": [{"thickness": 0.5}],
         "notes": ["파트를 건너뛰어 적층 환원은 내지 않는다"]},
        materials=LIVE_MAT, angles=[0.0])
    where = env["data"]["missing"][0]["where"]
    # 응답에 실제로 있는 칸 이름을 가리킨다 — `notes` 가 아니라 `geometry_notes` 다
    assert "geometry_notes" in where
    assert "geometry_notes" in env["data"]
    assert "다시 불러도 같다" in where


def test_quiet_path_still_has_no_phantom_notes():
    """침묵 시험 — 그쪽이 notes 를 안 주면 내가 지어내지 않는다."""
    env = srv.build_laminate_from_geometry(_live_block(), materials=LIVE_MAT,
                                           angles=[0.0, 0.0], load_axis="L1")
    assert [n for n in env["data"]["geometry_notes"] if n.startswith("[StepForge]")] == []


# ── 온전하지 않은 판 치수는 받지 않는다 (2026-11-15) ─────────────────────────
# StepForge 가 "끝이 없는 면이 든 판에서 외곽·상자에 ±1e100 이 섞일 수 있었다" 고 알려 와
# 재 보니, 그 값이 `status: ok` · `ready: true` · **경고 0** 으로 통과하고 compute_buckling 이
# N_cr 2.9e190 을 정상 답처럼 냈다. 관문이 할 일을 안 하고 있었다.
def test_num_rejects_non_finite():
    """`_num` 에 유한성 검사가 없었다 — inf 가 `> 0` 을 통과했다."""
    assert GI._num(float("inf")) is False
    assert GI._num(float("-inf")) is False
    assert GI._num(float("nan")) is False
    assert GI._num(0.0) is False and GI._num(-1.0) is False
    assert GI._num(1.0) is True


@pytest.mark.parametrize("panel,outline,hint", [
    ({"L1": 1e100, "L2": 60.0, "equivalent_square": 7.75e49}, None, "종횡비"),
    ({"L1": float("inf"), "L2": 60.0}, None, "유한"),
    ({"L1": float("nan"), "L2": 60.0}, None, "유한"),
    ({"L1": -100.0, "L2": 60.0}, None, "유한"),
    ({"L1": 60.0, "L2": 100.0, "equivalent_square": 77.5}, None, "L1 ≥ L2"),
    ({"L1": 100.0, "L2": 60.0, "equivalent_square": 300.0}, None, "equivalent_square"),
    ({"L1": 100.0, "L2": 60.0, "equivalent_square": 77.5},
     {"area": 9000.0, "L1": 100.0, "L2": 60.0, "fill": 1.5}, "채움비"),
])
def test_unsound_panel_is_refused_with_the_reason(panel, outline, hint):
    block = {"is_stack": True,
             "for_laminate_analysis": {
                 "unit_system": "SI_mm", "panel": panel,
                 "laminae": [{"thickness": 0.5, "material_name": "AL6061"}] * 2}}
    if outline:
        block["outline"] = outline
    env = srv.build_laminate_from_geometry(block, materials=LIVE_MAT,
                                           angles=[0.0, 0.0], load_axis="L1")
    pr = env["data"]["panel_resolution"]
    assert pr["source"] == "unsound"
    assert pr["panel"] is None
    assert hint in pr["reason"], pr["reason"]
    loud = [w for w in env["warnings"] if "온전하지 않다" in w["message"]]
    assert loud, "까닭이 응답에만 있고 아무것도 가리지 않으면 조용히 지나간다"


def test_unsound_panel_cannot_produce_a_buckling_answer():
    """**이것이 핵심이다.** 전에는 1e100 치수로 N_cr 2.9e190 이 정상 답처럼 나왔다."""
    block = {"is_stack": True,
             "for_laminate_analysis": {
                 "unit_system": "SI_mm",
                 "panel": {"L1": 1e100, "L2": 60.0, "equivalent_square": 7.75e49},
                 "laminae": [{"thickness": 0.5, "material_name": "AL6061"}] * 2}}
    d = srv.build_laminate_from_geometry(block, materials=LIVE_MAT,
                                         angles=[0.0, 0.0], load_axis="L1")["data"]
    assert d["panel"] is None
    env = srv.compute_buckling(d["laminate"], d["panel"])
    assert env["status"] == "error"          # panel 없이는 좌굴을 묻지 못한다
    assert env["errors"][0]["code"] == "E100"


def test_sound_panel_stays_quiet_about_soundness():
    """침묵 시험 — 그쪽 실측값에는 이 경고가 뜨지 않아야 한다."""
    env = srv.build_laminate_from_geometry(_live_block(), materials=LIVE_MAT,
                                           angles=[0.0, 0.0], load_axis="L1")
    assert env["data"]["panel_resolution"]["source"] == "stepforge_L1_L2"
    assert [w for w in env["warnings"] if "온전하지 않다" in w["message"]] == []


@pytest.mark.parametrize("panel", [{"lx": 300.0, "ly": 16.1},                  # 키 오타 — 말없이 버렸다
                                   {"Lx": 300.0, "Ly": 16.1, "unit": "mm"},    # 군더더기 키
                                   {"Lx": -300.0, "Ly": 0.0},                  # ready: true · panel {-300, 0}
                                   {"L1": 300.0}])
def test_panel_override_is_taken_or_refused_never_dropped(panel):
    """실제 치수를 준 사용자는 그 치수로 풀었다고 믿는다 — 받거나 까닭과 함께 거절한다."""
    env = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL}, panel=panel)
    assert env["data"] is None and env["errors"][0]["code"] == "E100" and env["errors"][0]["field"] == "panel"
    ok = srv.build_laminate_from_geometry(_named(), materials={"AL6061": AL}, panel={"Lx": 300.0, "Ly": 16.1})
    assert ok["data"]["panel"] == {"Lx": 300.0, "Ly": 16.1} and ok["data"]["panel_resolution"]["source"] == "explicit"
