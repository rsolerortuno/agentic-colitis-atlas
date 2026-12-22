"""Read-only SQLite atlas store and offline BM25 explorer (zero writes, zero network calls)."""
from __future__ import annotations

import hashlib
import json
import re
import sqlite3
from pathlib import Path
from typing import Any

from rank_bm25 import BM25Okapi

from .contracts import AtlasManifest, AtlasRef, RetrievedEvidence, SUPPORTED_SCHEMA_VERSION

_TOKEN_RE = re.compile(r"[a-z0-9][a-z0-9_.:-]*", re.I)
_EVIDENCE_ID_RE = re.compile(r"\bEV:[a-z0-9_]+:[a-f0-9]{6,}\b", re.I)
_STOPWORDS = {
    "what", "which", "where", "when", "does", "show", "about", "from", "with", "that", "this",
    "have", "there", "their", "been", "into", "over", "under", "between", "against", "among",
    "que", "cual", "cuales", "como", "donde", "para", "sobre", "entre", "contra", "tiene", "tienen",
    "del", "las", "los", "una", "unos", "unas", "por", "con", "sin", "esta", "este", "son", "del",
    "atlas", "report", "informe", "gene", "genes", "evidence", "evidencia", "evidencias",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _tokenize(text: str) -> list[str]:
    return [t.lower() for t in _TOKEN_RE.findall(text or "") if len(t) >= 2]


def _format_excerpt(ev: dict[str, Any]) -> str:
    et = ev.get("type", "record")
    src = ev.get("source", "")
    gene = ev.get("gene")
    parts = [f"[{et}] {src}"]
    if gene:
        parts.append(f"gene={gene}")
    for key in ("cohort", "contrast", "layer", "name", "drug", "max_clinical_stage", "status"):
        if ev.get(key) not in (None, ""):
            parts.append(f"{key}={ev[key]}")
    for key in ("log2fc", "meta_log2fc", "padj", "odds_ratio_per_sd", "beta", "cohorts_up", "cohorts_down", "rank", "score"):
        val = ev.get(key)
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            parts.append(f"{key}={val:.4g}" if isinstance(val, float) else f"{key}={val}")
    for key in ("summary", "sentence", "verdict", "description", "text"):
        val = ev.get(key)
        if isinstance(val, str) and val.strip():
            parts.append(val.strip()[:200])
            break
    return " · ".join(parts)


class ReadOnlyAtlasStore:
    """Strictly read-only SQLite wrapper compatible with ucatlas.verify.Verifier."""

    def __init__(self, pkg_dir: Path):
        self.pkg_dir = Path(pkg_dir).resolve()
        manifest_path = self.pkg_dir / "manifest.json"
        if not manifest_path.exists():
            raise FileNotFoundError(f"Package manifest missing: {manifest_path}")
        self.manifest = AtlasManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))
        if self.manifest.schema_version != SUPPORTED_SCHEMA_VERSION:
            raise ValueError(
                f"Incompatible schema_version {self.manifest.schema_version!r} "
                f"(expected {SUPPORTED_SCHEMA_VERSION!r})"
            )
        self.manifest_sha256 = sha256_file(manifest_path)
        self.db_path = self.pkg_dir / "kg.sqlite"
        if not self.db_path.exists():
            raise FileNotFoundError(f"Package database missing: {self.db_path}")
        uri = f"file:{self.db_path.as_posix()}?mode=ro"
        self.conn = sqlite3.connect(uri, uri=True, check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        self.conn.execute("PRAGMA query_only = ON")
        self._chunks: list[dict[str, Any]] | None = None
        self._bm25: BM25Okapi | None = None

    def close(self) -> None:
        self.conn.close()

    def __enter__(self) -> ReadOnlyAtlasStore:
        return self

    def __exit__(self, *args) -> None:
        self.close()

    @property
    def ref(self) -> AtlasRef:
        return AtlasRef(
            atlas_id=self.manifest.atlas_id,
            version=self.manifest.version,
            schema_version=self.manifest.schema_version,
            is_synthetic=self.manifest.is_synthetic,
            manifest_sha256=self.manifest_sha256,
        )

    # ------------------------------------------------------------ GraphStore-compatible read API
    @staticmethod
    def _node(row) -> dict[str, Any]:
        return {"id": row["id"], "type": row["type"], "name": row["name"], **json.loads(row["props"])}

    @staticmethod
    def _evidence(row) -> dict[str, Any]:
        return {
            "evidence_id": row["id"],
            "type": row["type"],
            "source": row["source"],
            "date": row["date"],
            **json.loads(row["props"]),
        }

    def get_node(self, node_id: str) -> dict[str, Any] | None:
        r = self.conn.execute("SELECT * FROM nodes WHERE id = ?", (node_id,)).fetchone()
        return self._node(r) if r else None

    def resolve(self, entity: str) -> dict[str, Any] | None:
        n = self.get_node(entity)
        if n:
            return n
        rows = self.conn.execute(
            "SELECT * FROM nodes WHERE LOWER(name) = LOWER(?) ORDER BY CASE type WHEN 'Gene' THEN 0 ELSE 1 END LIMIT 1",
            (entity,),
        ).fetchall()
        return self._node(rows[0]) if rows else None

    def check_evidence_ids(self, ids: list[str]) -> dict[str, list[str]]:
        if not ids:
            return {"valid": [], "invalid": []}
        q = ",".join("?" * len(ids))
        found = {r[0] for r in self.conn.execute(f"SELECT id FROM evidence WHERE id IN ({q})", ids)}
        return {"valid": [i for i in ids if i in found], "invalid": [i for i in ids if i not in found]}

    def get_evidence(self, ids: list[str]) -> list[dict[str, Any]]:
        if not ids:
            return []
        q = ",".join("?" * len(ids))
        rows = {
            r["id"]: self._evidence(r)
            for r in self.conn.execute(f"SELECT * FROM evidence WHERE id IN ({q})", ids)
        }
        return [rows[i] for i in ids if i in rows]

    def evidence_for(self, node_id: str, limit: int = 50) -> list[dict[str, Any]]:
        rows = self.conn.execute(
            """
            SELECT DISTINCT e.*
            FROM claims c
            JOIN evidence e ON e.id = c.evidence_id
            WHERE c.subject = ? OR c.object = ?
            LIMIT ?
            """,
            (node_id, node_id, limit),
        ).fetchall()
        return [self._evidence(r) for r in rows]

    def stats(self) -> dict[str, Any]:
        nodes = self.conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
        ev = self.conn.execute("SELECT COUNT(*) FROM evidence").fetchone()[0]
        claims = self.conn.execute("SELECT COUNT(*) FROM claims").fetchone()[0]
        by_type = dict(self.conn.execute("SELECT type, COUNT(*) FROM evidence GROUP BY type ORDER BY COUNT(*) DESC").fetchall())
        return {"nodes": nodes, "evidence": ev, "claims": claims, "evidence_by_type": by_type}

    # ------------------------------------------------------------ Offline explorer & retrieval
    def to_retrieved(self, ev: dict[str, Any]) -> RetrievedEvidence:
        props = {k: v for k, v in ev.items() if k not in ("evidence_id", "type", "source", "date")}
        return RetrievedEvidence(
            evidence_id=ev["evidence_id"],
            atlas_id=self.manifest.atlas_id,
            atlas_version=self.manifest.version,
            type=ev["type"],
            source=ev["source"],
            gene=ev.get("gene"),
            date=ev.get("date"),
            excerpt=_format_excerpt(ev),
            props=props,
        )

    def explore_id(self, ev_id: str) -> RetrievedEvidence | None:
        recs = self.get_evidence([ev_id])
        return self.to_retrieved(recs[0]) if recs else None

    def explore_gene(self, symbol: str, limit: int = 20) -> list[RetrievedEvidence]:
        node = self.resolve(symbol)
        if not node:
            return []
        evs = self.evidence_for(node["id"], limit=limit)
        return [self.to_retrieved(e) for e in evs]

    def list_cohorts(self) -> list[RetrievedEvidence]:
        rows = self.conn.execute(
            "SELECT * FROM evidence WHERE type IN ('cohort_metadata', 'provenance', 'omics_de') ORDER BY id"
        ).fetchall()
        seen_sources: set[str] = set()
        out: list[RetrievedEvidence] = []
        for r in rows:
            ev = self._evidence(r)
            cohort_key = str(ev.get("cohort") or ev.get("source") or ev["evidence_id"])
            if ev["type"] == "cohort_metadata" or (
                ev["type"] == "omics_de" and cohort_key not in seen_sources
            ):
                seen_sources.add(cohort_key)
                out.append(self.to_retrieved(ev))
        return out

    def _load_bm25(self) -> tuple[list[dict[str, Any]], BM25Okapi | None]:
        if self._chunks is None:
            chunks_path = self.pkg_dir / "chunks.json"
            if chunks_path.exists():
                self._chunks = json.loads(chunks_path.read_text(encoding="utf-8"))
            else:
                self._chunks = []
            if self._chunks:
                corpus = [_tokenize(f"{c.get('title', '')} {c.get('gene', '')} {c.get('text', '')} {c.get('source', '')}")
                          for c in self._chunks]
                self._bm25 = BM25Okapi(corpus)
        return self._chunks, self._bm25

    def retrieve(self, query: str, limit: int = 12) -> list[RetrievedEvidence]:
        """Deterministic offline retrieval combining explicit EV IDs, entity resolution, cohorts, and BM25."""
        found: dict[str, RetrievedEvidence] = {}

        # 1. Explicit evidence IDs mentioned in the question
        explicit_ids = _EVIDENCE_ID_RE.findall(query)
        if explicit_ids:
            for ev in self.get_evidence(explicit_ids):
                found[ev["evidence_id"]] = self.to_retrieved(ev)
            # If the user asked specifically about an explicit nonexistent EV ID, do not fill with unrelated records
            if not found:
                return []

        # 2. Direct entity/gene/pathway/drug resolution from tokens (prioritize explicit entities over generic cohort metadata)
        raw_tokens = re.findall(r"[A-Za-z][A-Za-z0-9_-]{1,20}", query)
        candidates = []
        for tok in raw_tokens:
            low = tok.lower()
            if low in _STOPWORDS:
                continue
            # Prefer uppercase gene-like tokens or exact node matches
            if tok.isupper() or "_" in tok or any(ch.isdigit() for ch in tok) or len(tok) >= 4:
                candidates.append(tok)
        for tok in dict.fromkeys(candidates):
            node = self.resolve(tok)
            if node and node["type"] in ("Gene", "Drug", "Pathway", "Protein"):
                for ev in self.evidence_for(node["id"], limit=limit):
                    found.setdefault(ev["evidence_id"], self.to_retrieved(ev))
                    if len(found) >= limit:
                        break
            if len(found) >= limit:
                break

        # 3. Cohort/provenance questions
        if len(found) < limit and re.search(r"\b(cohorts?|cohortes?|datasets?|provenance|procedencia|version|versi[oó]n)\b", query, re.I):
            for rec in self.list_cohorts()[:limit]:
                found.setdefault(rec.evidence_id, rec)
                if len(found) >= limit:
                    break

        # 4. BM25 over package chunks (maps back to verified evidence_ids in kg.sqlite)
        if len(found) < limit:
            chunks, bm25 = self._load_bm25()
            q_toks = [t for t in _tokenize(query) if t not in _STOPWORDS]
            if chunks and bm25 and q_toks:
                scores = bm25.get_scores(q_toks)
                order = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)
                ev_ids = [chunks[i]["evidence_id"] for i in order[:limit * 2] if scores[i] > 0.0 and chunks[i].get("evidence_id")]
                if ev_ids:
                    for ev in self.get_evidence(ev_ids):
                        found.setdefault(ev["evidence_id"], self.to_retrieved(ev))
                        if len(found) >= limit:
                            break

        return list(found.values())[:limit]
