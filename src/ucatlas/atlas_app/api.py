"""FastAPI service (`atlas serve`) exposing Ask the Atlas contracts, Plotly data, feedback, and web UI."""
from __future__ import annotations

import json
import os
import threading
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

from fastapi import FastAPI, HTTPException, Query
from fastapi.responses import HTMLResponse, JSONResponse
from pydantic import BaseModel, ConfigDict, Field

from .adapters import RemoteAPIAdapter, RemoteAccessDeniedError
from .contracts import AnswerResponse, FeedbackRequest, FeedbackResponse, QuestionRequest
from .graph_flow import ask_atlas
from .packages import PackageError, PackageManager, atlas_home

WEB_DIR = Path(__file__).resolve().parent / "web"


class AskAPIRequest(BaseModel):
    """Per-request isolated Q&A payload. BYOK credentials live strictly in request memory and are never persisted."""
    model_config = ConfigDict(extra="forbid")
    question: str = Field(min_length=1, max_length=2000)
    atlas_id: str = Field(default="demo", pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str | None = None
    max_evidence: int = Field(default=12, ge=1, le=50)
    provider: Literal["mock", "api"] = "mock"
    allow_remote: bool = False
    model: str | None = None
    mock_mode: Literal["normal", "fix_on_retry", "always_bad", "malformed", "provider_down"] = "normal"
    byok_api_key: str | None = Field(default=None, max_length=512)
    byok_api_url: str | None = Field(default=None, max_length=512)


class _ScopedRemoteAdapter(RemoteAPIAdapter):
    """Request-scoped BYOK adapter that never reads or writes global environment credentials."""

    def __init__(self, *, allow_remote: bool, api_key: str, api_url: str | None, model_id: str | None):
        if not allow_remote:
            raise RemoteAccessDeniedError(
                "Remote/BYOK provider blocked: set allow_remote=True to send evidence excerpts to the model endpoint."
            )
        if not api_key or not api_key.strip():
            raise RemoteAccessDeniedError("Missing BYOK API key.")
        self.api_key = api_key.strip()
        self.api_url = api_url.strip() if api_url else None
        self.use_anthropic = not bool(self.api_url)
        self.model_id = model_id or ("claude-sonnet-4-20250514" if self.use_anthropic else "gpt-4o-mini")
        self.timeout = 45


def create_app(
    home: Path | None = None,
    *,
    public_only: bool = False,
    max_concurrent: int = 8,
) -> FastAPI:
    """Build an isolated FastAPI application over installed read-only ATLAS_HOME packages."""
    resolved_home = atlas_home(home)
    semaphore = threading.BoundedSemaphore(max(1, max_concurrent))
    feedback_lock = threading.Lock()

    app = FastAPI(
        title="Ask the Atlas API",
        version="1.0.0",
        description=(
            "Read-only, deterministically verified multi-omics atlas Q&A service. "
            "No raw data writes, privacy-redacted traces by default, and strict cross-atlas isolation."
        ),
    )

    def _pm() -> PackageManager:
        return PackageManager(home=resolved_home)

    def _visible_packages() -> list[dict[str, Any]]:
        doc = _pm().doctor()
        pkgs = doc["packages"]
        if public_only:
            pkgs = [p for p in pkgs if p.get("redistributable") is True]
        return pkgs

    def _check_atlas_visible(atlas_id: str, version: str | None = None) -> None:
        try:
            with _pm().open_store(atlas_id, version) as st:
                if public_only and not st.manifest.redistributable:
                    raise HTTPException(
                        status_code=403,
                        detail=f"Atlas {atlas_id!r} is marked non-redistributable and hidden in public_only mode.",
                    )
        except PackageError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc

    @app.get("/", response_class=HTMLResponse, include_in_schema=False)
    def index() -> HTMLResponse:
        html_path = WEB_DIR / "index.html"
        if not html_path.exists():
            return HTMLResponse("<h1>Ask the Atlas</h1><p>UI bundle missing.</p>", status_code=500)
        return HTMLResponse(html_path.read_text(encoding="utf-8"))

    @app.get("/health")
    def health() -> dict[str, Any]:
        """Liveness probe (process running)."""
        return {"status": "ok", "service": "ask-the-atlas", "public_only": public_only}

    @app.get("/ready")
    def ready() -> JSONResponse:
        """Readiness probe (at least one verified read-only atlas package is available)."""
        pkgs = _visible_packages()
        ok_pkgs = [p for p in pkgs if p.get("integrity") == "ok"]
        if not ok_pkgs:
            return JSONResponse(
                status_code=503,
                content={"ready": False, "reason": "No verified atlas package installed", "atlas_home": str(resolved_home)},
            )
        return JSONResponse(
            status_code=200,
            content={
                "ready": True,
                "atlas_count": len(ok_pkgs),
                "atlases": [f"{p['atlas_id']}@{p['version']}" for p in ok_pkgs],
            },
        )

    @app.get("/v1/atlases")
    def list_atlases() -> dict[str, Any]:
        """List authorized installed atlas packages and versions."""
        pkgs = _visible_packages()
        return {"public_only": public_only, "count": len(pkgs), "atlases": pkgs}

    @app.post("/v1/ask", response_model=AnswerResponse)
    def post_ask(payload: AskAPIRequest) -> AnswerResponse:
        """Execute a verified conversational query through the LangGraph state machine."""
        _check_atlas_visible(payload.atlas_id, payload.version)
        if not semaphore.acquire(blocking=False):
            raise HTTPException(status_code=429, detail="Server busy: concurrent query limit reached. Retry shortly.")
        try:
            req = QuestionRequest(
                question=payload.question,
                atlas_id=payload.atlas_id,
                version=payload.version,
                max_evidence=payload.max_evidence,
                provider=payload.provider,
                allow_remote=payload.allow_remote,
                model=payload.model,
                mock_mode=payload.mock_mode,
            )
            adapter = None
            if payload.provider == "api" and payload.byok_api_key is not None:
                try:
                    adapter = _ScopedRemoteAdapter(
                        allow_remote=payload.allow_remote,
                        api_key=payload.byok_api_key,
                        api_url=payload.byok_api_url,
                        model_id=payload.model,
                    )
                except RemoteAccessDeniedError as exc:
                    raise HTTPException(status_code=403, detail=str(exc)) from exc
            return ask_atlas(req, home=resolved_home, adapter=adapter)
        finally:
            semaphore.release()

    @app.get("/v1/evidence/{atlas_id}/{evidence_id}")
    def get_evidence(
        atlas_id: str,
        evidence_id: str,
        version: str | None = Query(default=None),
    ) -> dict[str, Any]:
        """Inspect a single evidence record strictly inside the requested atlas and version."""
        _check_atlas_visible(atlas_id, version)
        with _pm().open_store(atlas_id, version) as st:
            rec = st.explore_id(evidence_id)
            if not rec:
                raise HTTPException(
                    status_code=404,
                    detail=f"Evidence ID {evidence_id!r} not found in {st.manifest.atlas_id}@{st.manifest.version}",
                )
            return rec.model_dump()

    @app.get("/v1/plot/{atlas_id}/{gene}")
    def get_plot_data(
        atlas_id: str,
        gene: str,
        version: str | None = Query(default=None),
    ) -> dict[str, Any]:
        """Return verified multi-omic, single-cell, and spatial plot series for a gene."""
        _check_atlas_visible(atlas_id, version)
        with _pm().open_store(atlas_id, version) as st:
            data = st.plot_data_for_gene(gene)
            if not data.get("found"):
                raise HTTPException(status_code=404, detail=data.get("error", f"Gene {gene!r} not found"))
            return data

    @app.post("/v1/feedback", response_model=FeedbackResponse)
    def post_feedback(payload: FeedbackRequest) -> FeedbackResponse:
        """Store voluntary structured rating linked to query_id (no free-text stored by default)."""
        fb_path = resolved_home / "traces" / "feedback.jsonl"
        entry = {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "query_id": payload.query_id,
            "rating": payload.rating,
            "category": payload.category,
        }
        with feedback_lock:
            fb_path.parent.mkdir(parents=True, exist_ok=True)
            with fb_path.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(entry) + "\n")
        return FeedbackResponse(
            recorded=True,
            query_id=payload.query_id,
            rating=payload.rating,
            category=payload.category,
        )

    return app
