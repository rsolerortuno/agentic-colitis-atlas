"""Privacy-first per-query tracing with retention policy and verifiable deletion."""
from __future__ import annotations

import os
import uuid
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

from .contracts import QueryTrace
from .packages import atlas_home

PRIVACY_NOTICE = (
    "Ask the Atlas traces record only anonymous operational metadata (random query_id, atlas/version, "
    "model/graph/prompt/verifier versions, per-stage latencies, counts, token counts when available, and error codes). "
    "Questions, answers, full evidence excerpts, personal paths, and credentials are NOT stored by default. "
    "Default retention: 30 days (override via ATLAS_TRACE_RETENTION_DAYS). "
    "Delete any trace verifiably with `atlas traces delete <query_id>` or `atlas traces purge`."
)

DEFAULT_RETENTION_DAYS = 30


class TraceStore:
    def __init__(self, home: Path | None = None, retention_days: int | None = None):
        self.home = atlas_home(home)
        self.traces_dir = self.home / "traces"
        self.log_path = self.traces_dir / "traces.jsonl"
        env_days = os.environ.get("ATLAS_TRACE_RETENTION_DAYS")
        self.retention_days = retention_days if retention_days is not None else int(env_days) if env_days else DEFAULT_RETENTION_DAYS

    def record(self, trace: QueryTrace) -> Path:
        self.traces_dir.mkdir(parents=True, exist_ok=True)
        # Strict validation via Pydantic extra="forbid" ensures raw question/answer/secrets cannot slip in
        validated = QueryTrace.model_validate(trace.model_dump())
        with self.log_path.open("a", encoding="utf-8") as fh:
            fh.write(validated.model_dump_json() + "\n")
        return self.log_path

    def list_traces(self, limit: int = 50) -> list[QueryTrace]:
        if not self.log_path.exists():
            return []
        rows: list[QueryTrace] = []
        for line in self.log_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rows.append(QueryTrace.model_validate_json(line))
        return rows[-limit:]

    def get(self, query_id: str) -> QueryTrace | None:
        for t in self.list_traces(limit=100_000):
            if t.query_id == query_id:
                return t
        return None

    def delete(self, query_id: str) -> dict[str, Any]:
        """Verifiably delete a trace by query_id and confirm it is no longer present."""
        if not self.log_path.exists():
            return {"query_id": query_id, "deleted": False, "verified_absent": True}
        all_traces = self.list_traces(limit=100_000)
        kept = [t for t in all_traces if t.query_id != query_id]
        deleted = len(kept) < len(all_traces)
        tmp = self.traces_dir / f".traces-{uuid.uuid4().hex}.tmp"
        tmp.write_text("".join(t.model_dump_json() + "\n" for t in kept), encoding="utf-8")
        tmp.replace(self.log_path)
        verified_absent = self.get(query_id) is None
        return {"query_id": query_id, "deleted": deleted, "verified_absent": verified_absent}

    def purge(self, older_than_days: int | None = None) -> dict[str, Any]:
        """Purge all traces (when older_than_days is None) or traces older than the retention cutoff."""
        if not self.log_path.exists():
            return {"removed": 0, "remaining": 0}
        all_traces = self.list_traces(limit=100_000)
        if older_than_days is None:
            kept: list[QueryTrace] = []
        else:
            cutoff = datetime.now(timezone.utc) - timedelta(days=older_than_days)
            kept = [t for t in all_traces if datetime.fromisoformat(t.timestamp_utc) >= cutoff]
        tmp = self.traces_dir / f".traces-{uuid.uuid4().hex}.tmp"
        tmp.write_text("".join(t.model_dump_json() + "\n" for t in kept), encoding="utf-8")
        tmp.replace(self.log_path)
        return {"removed": len(all_traces) - len(kept), "remaining": len(kept)}
