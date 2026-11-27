# HEAXHub fastapi 스택 진입점 — /health + MCP streamable HTTP(/mcp)를 한 앱에 마운트 (계획서 §16.6)
from __future__ import annotations

from contextlib import asynccontextmanager

from fastapi import FastAPI
from mcp.server.transport_security import TransportSecuritySettings

from app import config
from app.mcp_server import mcp
from app.rest import router as rest_router

# HTTP 모드는 loopback에만 바인드되고 신뢰 경계는 앞단 프록시(HEAXHub Caddy)다.
# 프록시 체인이 Host를 포털 도메인으로 전달하므로 Host 검증(DNS rebinding 보호)은
# 여기서 끄고, 외부 노출 차단은 127.0.0.1 바인드로 보장한다 (계획서 §16.6 검증 항목).
# **stateless HTTP**(2026-11-27 사용자 결정 — 포털 mcp-modernize 1단계): 요청마다 따로 서고
# 세션을 들고 있지 않는다. 그래서 서버 → 클라이언트 채널(elicitation · sampling ·
# list_changed 알림 · roots)은 쓸 수 없는데, 이 서버는 하나도 쓰지 않는다 — 계산은 인자만으로
# 끝난다. 시험이 원천에서 그 호출이 생기지 않는 것을 지킨다.
_mcp_app = mcp.streamable_http_app(
    stateless_http=True,
    transport_security=TransportSecuritySettings(enable_dns_rebinding_protection=False),
)


@asynccontextmanager
async def _lifespan(_app: FastAPI):
    # 마운트된 서브앱의 lifespan은 자동 실행되지 않으므로 세션 매니저를 직접 구동한다.
    async with mcp.session_manager.run():
        yield


app = FastAPI(
    title="Laminate Analyzer",
    version=config.SERVER_VERSION,
    lifespan=_lifespan,
    description=(
        "적층 복합재의 중립면·ABD·평가지표·파손·열/흡습 휨·좌굴·진동·층간·피로를 "
        "결정론적으로 계산하는 서버. 두 표면을 제공한다 — "
        "**MCP**(`POST /mcp`, streamable HTTP)와 **REST**(`/api/v1/tools`). "
        "두 표면은 같은 계산·검증·응답 envelope를 쓴다. "
        "도구 목록·스키마는 `GET /api/v1/tools`, 사용 규약은 `GET /api/v1/guide`."),
)


app.include_router(rest_router)


@app.get("/health")
def health() -> dict:
    """HEAXHub 스택 헬스체크(health_path: /health) + MCP 엔드포인트 안내."""
    return {"status": "ok", "service": "laminate-analyzer-mcp",
            "version": config.SERVER_VERSION,
            "mcp_endpoint": "/mcp",
            "rest_base": "/api/v1",
            "docs": "/docs"}


app.mount("/", _mcp_app)
