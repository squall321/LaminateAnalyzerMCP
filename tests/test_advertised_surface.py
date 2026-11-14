# 광고한 표면과 실제 표면이 어긋나지 않는지 — 매니페스트·README·REST 를 살아 있는 도구와 맞댄다
"""**이 시험이 있는 이유.** §21 이 도구를 하나 늘렸을 때 `.portal/manifest.yaml` 이
"Tool 42종" 으로 남아 43종인 서버를 42종으로 광고했고, README 는 **21종**에 멈춰 있었다.
둘 다 사람과 포털이 읽는 자리인데 아무것도 보고 있지 않았다. 배포 직전에 손으로 세어서
잡았지만, 손으로 세는 것은 다음에 또 빠뜨린다.

같은 유형을 이미 두 번 겪었다 — 인자 설명 고정본(`test_mcp_arg_descriptions`)과 StepForge
읽는 칸 거울(`test_geometry_intake`). **선언과 실제를 맞대는 시험만이 드리프트를 잡는다.**

한 방향 포함만 본다(살아 있는 도구가 전부 적혀 있나). 문구는 자유롭게 쓰되 도구를 늘리면
광고도 늘려야 한다는 것만 강제한다.
"""
from __future__ import annotations

import asyncio
import json
import pathlib
import re

import pytest
from fastapi.testclient import TestClient

from app import config
from app.main import app
import app.mcp_server as srv

ROOT = pathlib.Path(__file__).resolve().parents[1]
MANIFEST = ROOT / ".portal" / "manifest.yaml"
README = ROOT / "README.md"


@pytest.fixture(scope="module")
def live_tools() -> set[str]:
    return {t.name for t in asyncio.run(srv.mcp.list_tools())}


def test_manifest_tool_count_matches_server(live_tools):
    text = MANIFEST.read_text()
    m = re.search(r"Tool (\d+)종", text)
    assert m, "매니페스트에 'Tool N종' 이 없다 — 포털이 읽는 자리다"
    assert int(m.group(1)) == len(live_tools)


def test_manifest_lists_every_tool(live_tools):
    text = MANIFEST.read_text()
    missing = sorted(n for n in live_tools if n not in text)
    assert not missing, f"매니페스트에 없는 도구: {missing}"


def test_readme_lists_every_tool(live_tools):
    text = README.read_text()
    missing = sorted(n for n in live_tools if f"`{n}`" not in text)
    assert not missing, f"README 에 없는 도구: {missing}"


def test_readme_tool_count_matches_server(live_tools):
    m = re.search(r"## Tool (\d+)종", README.read_text())
    assert m, "README 에 '## Tool N종' 이 없다"
    assert int(m.group(1)) == len(live_tools)


def test_no_phantom_tools_are_advertised(live_tools):
    """없는 도구를 광고하면 더 나쁘다 — 호출하면 실패한다."""
    for path in (MANIFEST, README):
        cited = set(re.findall(r"`([a-z][a-z0-9_]*)`", path.read_text()))
        # 도구 이름 꼴(동사_명사 둘 이상)만 본다 — 인자·키 이름과 섞이지 않게
        toolish = {c for c in cited if c.count("_") >= 1 and c.split("_")[0] in {
            "analyze", "validate", "compute", "evaluate", "solve", "run", "batch",
            "generate", "homogenize", "assess", "recover", "check", "estimate",
            "derive", "build", "get"}}
        phantom = sorted(c for c in toolish - live_tools)
        assert not phantom, f"{path.name} 이 없는 도구를 광고한다: {phantom}"


def test_manifest_version_matches_config():
    m = re.search(r"^version:\s*(\S+)$", MANIFEST.read_text(), re.M)
    assert m, "매니페스트에 version 이 없다"
    assert m.group(1) == config.SERVER_VERSION


def test_rest_surface_serves_the_same_tools(live_tools):
    """두 표면을 광고했으니 둘이 같은 집합이어야 한다."""
    client = TestClient(app)
    res = client.get("/api/v1/tools")
    assert res.status_code == 200
    rest = {t["name"] for t in res.json()["tools"]}
    assert rest == live_tools


def test_rest_surface_carries_the_same_annotations():
    """**표지도 같아야 한다.** REST 가 `annotations` 를 빼 두었더니 REST 소비자는 이 도구들이
    읽기인지 알 수 없었다(포털이 2026-11-11 에 짚었다). 이 모듈은 "MCP 와 동일한 레지스트리"
    라고 광고하므로 빼면 그 말이 실제보다 넓어진다.
    """
    async def main():
        return {t.name: t.annotations for t in await srv.mcp.list_tools()}
    mcp_ann = asyncio.run(main())
    rest = {t["name"]: t.get("annotations") for t in
            TestClient(app).get("/api/v1/tools").json()["tools"]}
    assert set(rest) == set(mcp_ann)
    for name, ann in mcp_ann.items():
        got = rest[name]
        assert got is not None, name
        assert got["readOnlyHint"] is ann.readOnlyHint, name
        assert got["destructiveHint"] is ann.destructiveHint, name
        assert got["idempotentHint"] is ann.idempotentHint, name
        assert got["openWorldHint"] is ann.openWorldHint, name
    # 한 도구 상세에도 실린다
    one = TestClient(app).get("/api/v1/tools/analyze_laminate").json()
    assert one["annotations"]["readOnlyHint"] is True


def test_health_reports_the_same_version():
    client = TestClient(app)
    res = client.get("/health")
    assert res.status_code == 200
    assert res.json()["version"] == config.SERVER_VERSION


def test_determinism_claim_states_its_scope():
    """**결정론 주장은 실제 범위를 넘지 않아야 한다.**

    배포본과 로컬을 같은 입력으로 맞대 보니 고유값 분해 경로의 마지막 자리가 갈렸다
    (numpy 2.5.1/OpenBLAS 0.3.33 vs 2.5.4/0.3.34, 상대차 1e-16~7e-12). 한 인스턴스 안에서는
    바이트 동일이 성립하지만 **빌드가 다르면 아니다** — 주장을 그만큼 좁혀 적었고, 누가
    무조건부로 되돌리면 이 시험이 걸린다.
    """
    import app.mcp_server as srv
    claim = srv.get_server_info()["determinism"]
    assert "같은 빌드" in claim
    assert "payload_hash" in claim and "입력" in claim
    for path in (MANIFEST, README):
        text = path.read_text()
        assert "같은 빌드" in text, path.name


# ── MCP 도구 표지 (readOnlyHint 등) ─────────────────────────────────────────
# 게이트웨이가 이름의 `run` 으로 run_progressive_failure·run_sensitivity_analysis 를 '쓰기' 로
# 판정해 운영자 확인 카드를 띄우고 있었다(포털 HP-53). 표지를 달아 고쳤고, **표지가 거짓이
# 되지 않게** 아래 둘이 받친다 — 원천에 쓰기 원시어가 없다 · 불러도 전역이 바뀌지 않는다.
WRITE_PRIMITIVES = (
    "open(", ".write(", "write_text", "write_bytes", "mkdir", "unlink", "rmtree",
    "tempfile", "subprocess", "socket", "requests.", "urllib", "httpx",
    "sqlite3", "psycopg", "redis", "threading", "multiprocessing", "os.environ[",
)


def test_every_tool_declares_the_four_hints(live_tools):
    """43종 전부 읽기다 — 하나라도 표지가 없으면 게이트웨이가 다시 쓰기로 본다."""
    async def main():
        return await srv.mcp.list_tools()
    tools = asyncio.run(main())
    assert {t.name for t in tools} == live_tools
    for t in tools:
        ann = t.annotations
        assert ann is not None, t.name
        assert ann.readOnlyHint is True, t.name
        assert ann.destructiveHint is False, t.name
        assert ann.idempotentHint is True, t.name
        assert ann.openWorldHint is False, t.name


def test_source_has_no_write_primitives():
    """**표지를 거짓으로 만드는 변경을 막는다.** 캐시 하나 때문에 `open(` 이 들어오면 걸린다."""
    offenders = []
    for path in sorted((ROOT / "app").rglob("*.py")):
        for num, line in enumerate(path.read_text().splitlines(), 1):
            code = line.split("#", 1)[0]
            for prim in WRITE_PRIMITIVES:
                if prim in code:
                    offenders.append(f"{path.relative_to(ROOT)}:{num} {prim}")
    assert offenders == [], offenders


# 도구를 불러도 바뀌어도 되는 모듈 상태 — **순수 메모만** 허용한다.
# `_PQ_CACHE` 는 보 고유값 적분을 (경계쌍, 모드)로 memo 한다. 답을 바꿀 수 없다(아래에서 확인).
ALLOWED_MEMO = {"app.solver.plate_navier._PQ_CACHE"}


def _module_state_snapshot():
    import copy
    import importlib
    import pkgutil
    import app as app_pkg
    out = {}
    for mod in pkgutil.walk_packages(app_pkg.__path__, "app."):
        try:
            m = importlib.import_module(mod.name)
        except Exception:
            continue
        for key, val in vars(m).items():
            if key.startswith("__"):
                continue
            if isinstance(val, (list, dict, set)):
                out[f"{mod.name}.{key}"] = copy.deepcopy(val)
    return out


def test_only_pure_memo_caches_change_when_tools_run():
    """**내가 처음 쓴 단정이 너무 넓었다.**

    "불러도 전역이 안 바뀐다" 로 적어 두고 도구 **둘만** 불렀는데, 그 둘이 보 고유함수
    경로를 타지 않아서 통과했다. 고정단·혼합 경계 1항 경로를 부르면 `_PQ_CACHE` 가 찬다
    (실측 0 → 40). 그래서 단정을 **"순수 메모만 바뀐다"** 로 좁히고, 메모가 답을 바꿀 수
    없다는 것을 아래 시험이 직접 본다. 새로운 종류의 상태가 생기면 여기서 걸린다.
    """
    case = srv.get_reference_cases("isotropic_square_buckling")["input"]
    lam, panel = case["laminate"], case["panel"]
    fpf = srv.get_reference_cases("cross_ply_fpf")["input"]["laminate"]
    calls = (
        lambda: srv.compute_buckling(lam, panel),
        lambda: srv.compute_buckling(lam, panel, boundary="clamped"),
        lambda: srv.compute_buckling(lam, panel, boundary="CCSS"),
        lambda: srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}),
        lambda: srv.compute_buckling(lam, panel, loads={"Nxy": 1.0}, boundary="clamped"),
        lambda: srv.compute_natural_frequencies(lam, panel, boundary="clamped"),
        lambda: srv.run_progressive_failure(fpf, loads={"N": [100.0, 0.0, 0.0]}),
        lambda: srv.run_sensitivity_analysis(fpf),
    )
    before = _module_state_snapshot()
    for fn in calls:
        fn()
    after = _module_state_snapshot()
    changed = {k for k in before if before[k] != after.get(k)}
    assert changed <= ALLOWED_MEMO, sorted(changed - ALLOWED_MEMO)


def test_memo_cannot_change_an_answer():
    """멱등 표지의 **실제** 근거 — 캐시가 비었든 차 있든 같은 답이다."""
    from app.solver import plate_navier as nav
    case = srv.get_reference_cases("isotropic_square_buckling")["input"]
    lam, panel = case["laminate"], case["panel"]
    nav._PQ_CACHE.clear()
    cold = json.dumps(srv.compute_buckling(lam, panel, boundary="clamped"), sort_keys=True)
    assert len(nav._PQ_CACHE) > 0            # 실제로 찼다
    warm = json.dumps(srv.compute_buckling(lam, panel, boundary="clamped"), sort_keys=True)
    nav._PQ_CACHE.clear()
    cold_again = json.dumps(srv.compute_buckling(lam, panel, boundary="clamped"),
                            sort_keys=True)
    assert cold == warm == cold_again
