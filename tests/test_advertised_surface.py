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


def test_health_reports_the_same_version():
    client = TestClient(app)
    res = client.get("/health")
    assert res.status_code == 200
    assert res.json()["version"] == config.SERVER_VERSION
