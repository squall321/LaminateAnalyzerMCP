# HTTP 모드 스모크 — /health와 streamable HTTP /mcp initialize (계획서 §16.6 HEAXHub 패키징)
# 주의: StreamableHTTPSessionManager는 프로세스당 1회만 run() 가능 → TestClient(lifespan)를 모듈 공유.
from __future__ import annotations

import json

import pytest
from fastapi.testclient import TestClient

from app import config
from app.main import app


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


def test_health_endpoint(client):
    r = client.get("/health")
    assert r.status_code == 200
    body = r.json()
    assert body["status"] == "ok" and body["mcp_endpoint"] == "/mcp"


_MCP_HEADERS = {"Content-Type": "application/json",
                "Accept": "application/json, text/event-stream"}


def _rpc(client, rid, method, params=None):
    """JSON-RPC 한 번 — 응답은 SSE(`data: {…}`) 한 줄이다."""
    r = client.post("/mcp", headers=_MCP_HEADERS,
                    json={"jsonrpc": "2.0", "id": rid, "method": method, "params": params or {}})
    assert r.status_code == 200, r.text
    data = [ln[5:].strip() for ln in r.text.splitlines() if ln.startswith("data:")]
    return r, json.loads(data[-1])


def test_mcp_streamable_http_initialize(client):
    r, body = _rpc(client, 1, "initialize",
                   {"protocolVersion": "2025-03-26", "capabilities": {},
                    "clientInfo": {"name": "smoke", "version": "0"}})
    assert body["result"]["serverInfo"]["name"] == "laminate-analyzer"
    assert body["result"]["serverInfo"]["version"] == config.SERVER_VERSION    # 게이트웨이가 판을 읽는다
    # **stateless** — 세션을 만들지 않으므로 세션 id 를 내주지 않는다(2026-11-27)
    assert "mcp-session-id" not in {k.lower() for k in r.headers.keys()}


def test_mcp_requests_stand_alone_without_a_session(client):
    """stateless 의 뜻 — initialize 도 세션 id 도 없이 요청 하나만으로 답한다.

    허브가 인스턴스를 바꾸거나 여럿 띄워도 진행 중인 대화가 끊기지 않는다.
    """
    _, listed = _rpc(client, 2, "tools/list")
    names = {t["name"] for t in listed["result"]["tools"]}
    assert "analyze_laminate" in names and len(names) == 43
    _, called = _rpc(client, 3, "tools/call", {"name": "get_server_info", "arguments": {}})
    info = json.loads(called["result"]["content"][0]["text"])
    assert info["server_version"] == config.SERVER_VERSION


def test_server_is_stateless_and_never_calls_the_client():
    """stateless 에서는 서버 → 클라이언트 채널이 버려진다 — 그 호출이 원천에 생기면 조용히
    안 먹히는 기능이 된다. 계산은 인자만으로 끝나야 한다."""
    import pathlib
    import re
    import app.main  # noqa: F401 — HTTP 앱을 만들 때 stateless 를 건다
    from app.mcp_server import mcp
    assert mcp.session_manager.stateless is True
    pat = re.compile(r"\.elicit\(|create_message|list_roots|list_changed|report_progress"
                     r"|send_log_message|\bctx\.|request_context")
    hits = [f"{p}:{i}" for p in pathlib.Path("app").rglob("*.py")
            for i, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1)
            if pat.search(line) and not line.lstrip().startswith("#")]
    assert hits == []


# ── REST 표면 (MCP와 동일 계산·envelope, 도구 레지스트리 단일 소스) ────────

def test_rest_tool_registry_mirrors_mcp(client):
    """REST 도구 목록이 MCP 레지스트리와 완전히 같다 (도구 추가 시 자동 반영)."""
    from app.mcp_server import mcp
    rest = client.get("/api/v1/tools").json()
    mcp_names = {t.name for t in mcp._tool_manager.list_tools()}
    assert rest["count"] == len(mcp_names)
    assert {t["name"] for t in rest["tools"]} == mcp_names
    # 자기설명: 각 도구에 설명과 입력 스키마가 있다
    for t in rest["tools"]:
        assert t["description"] and "properties" in t["input_schema"]


def test_rest_execution_matches_mcp(client):
    """같은 입력에 REST와 MCP(파이썬 직접 호출)가 동일 결과를 준다."""
    import app.mcp_server as srv
    lam = {"unit_system": "SI_mm",
           "laminae": [{"thickness": 0.125, "angle_deg": a,
                        "material": {"type": "orthotropic_2d", "E1": 181000.0, "E2": 10300.0,
                                     "G12": 7170.0, "nu12": 0.28}} for a in (0, 90, 90, 0)]}
    rest = client.post("/api/v1/tools/analyze_laminate", json={"laminate": lam}).json()
    direct = srv.analyze_laminate(lam)
    assert rest["status"] == direct["status"] == "ok"
    assert rest["data"]["abd"]["A"] == direct["data"]["abd"]["A"]
    assert rest["metadata"]["payload_hash"] == direct["metadata"]["payload_hash"]


def test_rest_error_envelope_and_http_codes(client):
    """계산 오류는 200+envelope, 없는 도구는 404, 스키마 위반은 422."""
    bad = client.post("/api/v1/tools/analyze_laminate", json={"laminate": {"laminae": []}})
    assert bad.status_code == 200 and bad.json()["errors"][0]["code"] == "E101"
    assert bad.json()["errors"][0]["suggestion"]
    assert client.get("/api/v1/tools/nope").status_code == 404
    assert client.post("/api/v1/tools/nope", json={}).status_code == 404
    assert client.post("/api/v1/tools/analyze_laminate", json={"wrong_arg": 1}).status_code == 422


def test_rest_guide_info_and_openapi(client):
    """가이드·서버정보·OpenAPI 문서가 REST로도 발견 가능하다."""
    g = client.get("/api/v1/guide")
    assert g.status_code == 200 and "unit_system" in g.text and "laminae[0]" in g.text
    info = client.get("/api/v1/info").json()
    assert info["server"] == "laminate-analyzer" and "error_codes" in info
    spec = client.get("/openapi.json").json()
    assert {"/api/v1/tools", "/api/v1/tools/{name}", "/api/v1/guide", "/api/v1/info",
            "/health"} <= set(spec["paths"])
    assert client.get("/health").json()["rest_base"] == "/api/v1"
