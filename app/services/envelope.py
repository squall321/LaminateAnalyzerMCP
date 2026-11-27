# 공통 응답 envelope — canonical JSON, payload_hash, 결정론 보장 (계획서 §6.4, §6.5)
from __future__ import annotations

import hashlib
import json
import math
import time
from datetime import datetime, timezone

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from app import config, units

BASE_ASSUMPTIONS = [
    "고전 적층판 이론(CLT, Kirchhoff-Love): 횡전단 변형 무시 — 두꺼운 판·샌드위치 코어에는 부정확",
    "평면응력 선형탄성, 완전 접착(층간 슬립 없음), 층 두께 균일",
    "열·흡습 잔류변형은 delta_T/delta_C를 준 해석에서만 반영됨 (미지정이면 기계 하중만)",
    "N·M은 단위 폭당 물리량 (SI: N/m, N·m/m)",
]


# ── 응답의 꼴(MCP outputSchema, 포털 계약 C7) ────────────────────────────────────
# `build()` 가 내는 dict 를 그대로 적는다 — 봉투를 바꾸지 않는다(소비처가 이 꼴을 읽는다, 계약
# P3). 앱이 칸을 더해도 깨지지 않게 추가 칸을 허용한다. 스키마는 도구마다 실리므로 짧게 둔다 —
# pydantic 이 칸마다 붙이는 title 을 걷어 내고 설명은 뜻이 있는 칸에만 단다(봉투 하나 약 1 KB).
def no_titles(schema: dict) -> None:
    """pydantic 이 붙이는 title 을 걷어 낸다 — 칸 이름과 같은 글이라 문맥만 늘린다."""
    schema.pop("title", None)
    for prop in schema.get("properties", {}).values():
        prop.pop("title", None)


class Issue(BaseModel):
    """오류 · 경고 한 건 — code 는 get_server_info 의 error_codes 에 있다."""
    model_config = ConfigDict(extra="allow", json_schema_extra=no_titles)
    code: str
    name: str
    message: str
    suggestion: str
    field: str | None = None


class Envelope(BaseModel):
    """모든 계산 도구의 응답 — status 가 error 면 data 는 null 이고 errors 에 까닭이 있다."""
    model_config = ConfigDict(extra="allow", json_schema_extra=no_titles)
    status: Literal["ok", "warning", "error"] = Field(
        description="warning 이면 답은 있고 warnings 를 사용자에게 전해야 한다")
    data: dict[str, Any] | None = Field(description="도구마다의 결과 — 칸은 도구 설명이 말한다")
    errors: list[Issue]
    warnings: list[Issue]
    assumptions: list[str]
    metadata: dict[str, Any] = Field(description="판 · 입력 단위계 · 계산 방법 · 입력 해시")


def canonical_json(obj) -> str:
    """정렬 키·고정 구분자·전정밀도 float repr의 결정론적 직렬화 (D8, D9)."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def payload_hash(payload) -> str:
    return "sha256:" + hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def contains_nan_inf(obj) -> bool:
    """응답 데이터에 NaN/Inf가 섞였는지 재귀 검사 (E403 방어선)."""
    if isinstance(obj, float):
        return math.isnan(obj) or math.isinf(obj)
    if isinstance(obj, dict):
        return any(contains_nan_inf(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(contains_nan_inf(v) for v in obj)
    return False


def build(*, data, errors, warnings, payload, unit_system=None, method="clt",
          assumptions_extra=(), include_debug=False, t0=None) -> dict:
    """공통 envelope 조립. include_debug=True일 때만 비결정 요소(debug)가 포함된다 (D8)."""
    status = "error" if errors else ("warning" if warnings else "ok")
    try:
        ph = payload_hash(payload)
    except (TypeError, ValueError):
        ph = None
    env = {
        "status": status,
        "data": None if errors else data,
        "errors": errors,
        "warnings": warnings,
        "assumptions": [*BASE_ASSUMPTIONS, *assumptions_extra],
        "metadata": {
            "server_version": config.SERVER_VERSION,
            "engine_version": config.ENGINE_VERSION,
            "unit_system_in": unit_system,
            "units": units.UNIT_LABELS.get(unit_system),
            "method": method,
            "payload_hash": ph,
        },
    }
    if include_debug:
        env["debug"] = {
            "elapsed_ms": None if t0 is None else round((time.perf_counter() - t0) * 1000.0, 3),
            "timestamp": datetime.now(timezone.utc).isoformat(),
        }
    return env
