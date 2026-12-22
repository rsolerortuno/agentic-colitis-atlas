"""Atlas Builder assistant: `atlas init`, `atlas validate`, and `atlas preview` for multi-disease portability."""
from __future__ import annotations

import json
import re
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ..graph import SCHEMA
from .contracts import AtlasFileEntry, AtlasManifest, SUPPORTED_SCHEMA_VERSION
from .store import ReadOnlyAtlasStore, sha256_file

_EV_ID_PATTERN = re.compile(r"^EV:[a-z0-9_]+:[a-f0-9]{6,}$", re.I)


def init_atlas_project(
    dest_dir: Path,
    atlas_id: str,
    disease: str,
    *,
    title: str | None = None,
    version: str = "0.1.0",
    language: str = "en",
    maintainers: list[str] | None = None,
    license_str: str = "UNLICENSED (author must confirm licence before redistribution)",
    provenance: str | None = None,
    contrast_label: str = "in disease vs control",
    report_url: str | None = None,
    redistributable: bool = False,
) -> dict[str, Any]:
    """Scaffold a reproducible documentary atlas package workspace ready for review and validation."""
    if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,63}", atlas_id):
        raise ValueError(f"Invalid atlas_id {atlas_id!r}: must match ^[a-z0-9][a-z0-9_-]{{0,63}}$")

    dest = Path(dest_dir).resolve()
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "inputs").mkdir(exist_ok=True)

    db_path = dest / "kg.sqlite"
    if not db_path.exists():
        conn = sqlite3.connect(db_path)
        conn.executescript(SCHEMA)
        conn.close()

    chunks_path = dest / "chunks.json"
    if not chunks_path.exists():
        chunks_path.write_text("[]\n", encoding="utf-8")

    files: list[AtlasFileEntry] = []
    total_bytes = 0
    for fname in ("kg.sqlite", "chunks.json"):
        fp = dest / fname
        sz = fp.stat().st_size
        total_bytes += sz
        files.append(AtlasFileEntry(filename=fname, sha256=sha256_file(fp), bytes=sz))

    maint_list = maintainers if maintainers is not None else ["Author Name"]
    prov = provenance or f"Draft documentary atlas scaffold for {disease} (populate from reviewed kg.sqlite)"
    manifest = AtlasManifest(
        atlas_id=atlas_id,
        version=version,
        schema_version=SUPPORTED_SCHEMA_VERSION,
        title=title or f"{disease.title()} Documentary Atlas",
        disease=disease,
        contrast_label=contrast_label,
        provenance=prov,
        license=license_str,
        redistributable=redistributable,
        exclusions=[
            "Draft template: review third-party data licences and add exclusions before enabling redistributable=true.",
        ],
        maintainers=maint_list,
        language=language,
        report_url=report_url,
        created_utc=datetime.now(timezone.utc).isoformat(),
        is_synthetic=False,
        total_bytes=total_bytes,
        files=files,
    )
    (dest / "manifest.json").write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")

    project_meta = {
        "atlas_id": atlas_id,
        "disease": disease,
        "version": version,
        "language": language,
        "maintainers": maint_list,
        "license": license_str,
        "redistributable": redistributable,
        "provenance": prov,
        "contrast_label": contrast_label,
        "report_url": report_url,
        "reviewed_by_specialist": False,
        "notes": "Populate kg.sqlite + chunks.json, refresh SHA-256 hashes, run `atlas validate` and `atlas preview` before `atlas install`.",
    }
    (dest / "atlas_project.json").write_text(json.dumps(project_meta, indent=2) + "\n", encoding="utf-8")

    (dest / "inputs" / "README.md").write_text(
        f"# Inputs for {atlas_id} ({disease})\n\n"
        "Place reviewed report references, provenance checklists, and third-party permission records here.\n"
        "Do NOT commit raw copyrighted abstracts, credentials, or unapproved third-party images into a redistributable bundle.\n",
        encoding="utf-8",
    )

    (dest / "README.md").write_text(
        f"# {manifest.title}\n\n"
        f"- **Atlas ID:** `{atlas_id}`\n"
        f"- **Disease:** {disease}\n"
        f"- **Version:** `{version}`\n"
        f"- **Language:** `{language}`\n"
        f"- **Licence:** {license_str}\n"
        f"- **Redistributable:** `{redistributable}`\n\n"
        "## Workflow\n\n"
        "1. Populate `kg.sqlite` (3-table GraphStore schema: `nodes`, `evidence`, `claims`) and `chunks.json`.\n"
        "2. Update `manifest.json` file sizes, SHA-256 checksums, exclusions, and licence metadata.\n"
        "3. Validate strictly before activation:\n"
        "   ```bash\n"
        f"   atlas validate {dest}\n"
        f"   atlas preview {dest}\n"
        "   ```\n"
        "4. Install locally (atomic staging + integrity check):\n"
        "   ```bash\n"
        f"   atlas install {atlas_id} --source {dest}\n"
        "   atlas doctor\n"
        "   ```\n"
        "5. Restore the previous package version at any time if an issue is detected:\n"
        "   ```bash\n"
        f"   atlas rollback {atlas_id}\n"
        "   ```\n\n"
        "> Note: Automated validation checks structural integrity, IDs, citations, and duplicates. "
        "It does NOT certify scientific validity in a new disease; specialist review is required before activation.\n",
        encoding="utf-8",
    )
    return {
        "atlas_id": atlas_id,
        "version": version,
        "path": str(dest),
        "manifest_path": str(dest / "manifest.json"),
        "redistributable": redistributable,
    }


def validate_atlas_dir(pkg_dir: Path) -> dict[str, Any]:
    """Validate manifest, checksums, SQLite schema, IDs, broken links, duplicates, and source ambiguity.

    Returns `{valid, atlas_id, version, error_count, warning_count, issues, summary}`.
    Blocks activation whenever `error_count > 0`.
    """
    root = Path(pkg_dir).resolve()
    issues: list[dict[str, str]] = []

    def add_issue(severity: str, code: str, message: str) -> None:
        issues.append({"severity": severity, "code": code, "message": message})

    manifest_path = root / "manifest.json"
    if not manifest_path.exists():
        add_issue("error", "missing_manifest", f"manifest.json not found in {root}")
        return _validation_result(None, None, issues, {})

    try:
        manifest = AtlasManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        add_issue("error", "invalid_manifest", f"manifest.json failed schema validation: {exc}")
        return _validation_result(None, None, issues, {})

    if manifest.schema_version != SUPPORTED_SCHEMA_VERSION:
        add_issue(
            "error",
            "incompatible_schema",
            f"schema_version {manifest.schema_version!r} != supported {SUPPORTED_SCHEMA_VERSION!r}",
        )
    if not manifest.disease.strip():
        add_issue("error", "missing_disease", "manifest.disease must be non-empty")
    if not manifest.provenance.strip():
        add_issue("error", "missing_provenance", "manifest.provenance must be non-empty")
    if not manifest.license.strip():
        add_issue("error", "missing_license", "manifest.license must be non-empty")
    if not manifest.maintainers:
        add_issue("warning", "missing_maintainers", "manifest.maintainers is empty")
    if manifest.redistributable and "UNLICENSED" in manifest.license.upper():
        add_issue(
            "error",
            "unlicensed_redistributable",
            "Package cannot set redistributable=true while licence is UNLICENSED",
        )

    # Check manifest files and SHA-256 checksums
    listed_files = {e.filename for e in manifest.files}
    if "kg.sqlite" not in listed_files:
        add_issue("error", "missing_kg_entry", "manifest.files must include kg.sqlite")
    for entry in manifest.files:
        fp = root / entry.filename
        if not fp.exists():
            add_issue("error", "missing_file", f"Listed file missing: {entry.filename}")
            continue
        actual_bytes = fp.stat().st_size
        if actual_bytes != entry.bytes:
            add_issue("error", "size_mismatch", f"{entry.filename}: expected {entry.bytes} bytes, got {actual_bytes}")
        actual_sha = sha256_file(fp)
        if actual_sha != entry.sha256:
            add_issue("error", "sha256_mismatch", f"{entry.filename}: SHA-256 mismatch")

    db_path = root / "kg.sqlite"
    if not db_path.exists():
        return _validation_result(manifest.atlas_id, manifest.version, issues, {})

    # Inspect SQLite strictly read-only
    summary: dict[str, Any] = {}
    conn = sqlite3.connect(f"file:{db_path.as_posix()}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        missing_tables = {"nodes", "evidence", "claims"} - tables
        if missing_tables:
            add_issue("error", "missing_tables", f"kg.sqlite missing required tables: {sorted(missing_tables)}")
            return _validation_result(manifest.atlas_id, manifest.version, issues, summary)

        node_rows = conn.execute("SELECT id, type, name FROM nodes").fetchall()
        ev_rows = conn.execute("SELECT id, type, source, props FROM evidence").fetchall()
        claim_rows = conn.execute("SELECT subject, predicate, object, evidence_id FROM claims").fetchall()

        node_ids = {r["id"] for r in node_rows}
        ev_map = {r["id"]: r for r in ev_rows}

        # 1. Missing / malformed identifiers
        bad_node_ids = [r["id"] for r in node_rows if not r["id"] or not str(r["id"]).strip() or not str(r["name"]).strip()]
        if bad_node_ids:
            add_issue("error", "missing_node_id", f"{len(bad_node_ids)} node(s) have empty id or name")

        bad_ev_ids = [r["id"] for r in ev_rows if not r["id"] or not _EV_ID_PATTERN.match(str(r["id"]))]
        if bad_ev_ids:
            add_issue("error", "malformed_evidence_id", f"{len(bad_ev_ids)} evidence ID(s) do not match EV:<type>:<hex>: {bad_ev_ids[:5]}")

        missing_sources = [r["id"] for r in ev_rows if not r["source"] or not str(r["source"]).strip()]
        if missing_sources:
            add_issue("error", "missing_source", f"{len(missing_sources)} evidence record(s) have empty source: {missing_sources[:5]}")

        # 2. Broken links in claims table
        broken_claim_ev = [r["evidence_id"] for r in claim_rows if r["evidence_id"] not in ev_map]
        if broken_claim_ev:
            add_issue("error", "broken_claim_citation", f"{len(broken_claim_ev)} claim(s) reference nonexistent evidence_id: {broken_claim_ev[:5]}")

        broken_claim_nodes = [
            (r["subject"], r["object"])
            for r in claim_rows
            if r["subject"] not in node_ids or r["object"] not in node_ids
        ]
        if broken_claim_nodes:
            add_issue("error", "broken_claim_node", f"{len(broken_claim_nodes)} claim(s) reference missing node IDs")

        # 3. Ambiguous entities (same case-insensitive (type, name) mapped to multiple node IDs)
        by_type_name: dict[tuple[str, str], list[str]] = {}
        for r in node_rows:
            if r["type"] in ("Gene", "Disease", "Dataset"):
                key = (str(r["type"]), str(r["name"]).strip().upper())
                by_type_name.setdefault(key, []).append(r["id"])
        ambiguous_nodes = {f"{k[0]}:{k[1]}": v for k, v in by_type_name.items() if len(v) > 1}
        if ambiguous_nodes:
            add_issue(
                "error",
                "ambiguous_entity",
                f"{len(ambiguous_nodes)} ambiguous {list(ambiguous_nodes.keys())[:5]} node(s) share identical name across multiple IDs",
            )

        # 4. Duplicate semantic evidence records (identical type + source + normalized props under different IDs)
        seen_payloads: dict[tuple[str, str, str], str] = {}
        dup_ev_pairs: list[tuple[str, str]] = []
        for r in ev_rows:
            try:
                norm_props = json.dumps(json.loads(r["props"]), sort_keys=True)
            except Exception:
                add_issue("error", "invalid_evidence_props", f"Invalid JSON props in {r['id']}")
                continue
            sig = (str(r["type"]), str(r["source"]), norm_props)
            if sig in seen_payloads:
                dup_ev_pairs.append((seen_payloads[sig], r["id"]))
            else:
                seen_payloads[sig] = r["id"]
        if dup_ev_pairs:
            add_issue(
                "error",
                "duplicate_evidence",
                f"{len(dup_ev_pairs)} duplicate evidence payload(s) with distinct IDs: {dup_ev_pairs[:3]}",
            )

        # 5. Validate chunks.json (broken evidence_ids, duplicate entries, source ambiguity)
        chunks_path = root / "chunks.json"
        chunks_count = 0
        if chunks_path.exists():
            try:
                chunks = json.loads(chunks_path.read_text(encoding="utf-8"))
                if not isinstance(chunks, list):
                    add_issue("error", "invalid_chunks", "chunks.json must be a JSON list")
                else:
                    chunks_count = len(chunks)
                    seen_chunk_eids: set[str] = set()
                    dup_chunks: list[str] = []
                    broken_chunks: list[str] = []
                    source_conflicts: list[str] = []
                    for ch in chunks:
                        eid = ch.get("evidence_id") if isinstance(ch, dict) else None
                        if not eid or eid not in ev_map:
                            broken_chunks.append(str(eid))
                            continue
                        if eid in seen_chunk_eids:
                            dup_chunks.append(eid)
                        seen_chunk_eids.add(eid)
                        ch_src = ch.get("source")
                        if ch_src and str(ch_src) != str(ev_map[eid]["source"]):
                            source_conflicts.append(f"{eid} (chunk={ch_src!r} vs db={ev_map[eid]['source']!r})")
                    if broken_chunks:
                        add_issue("error", "broken_chunk_link", f"{len(broken_chunks)} chunk(s) point to nonexistent evidence_id: {broken_chunks[:5]}")
                    if dup_chunks:
                        add_issue("error", "duplicate_chunk", f"{len(dup_chunks)} duplicate evidence_id(s) in chunks.json: {dup_chunks[:5]}")
                    if source_conflicts:
                        add_issue("error", "ambiguous_source", f"{len(source_conflicts)} chunk(s) conflict with kg.sqlite source: {source_conflicts[:3]}")
            except Exception as exc:
                add_issue("error", "invalid_chunks_json", f"Failed to parse chunks.json: {exc}")

        if len(ev_rows) == 0:
            add_issue("warning", "empty_evidence", "kg.sqlite contains 0 evidence records (scaffold template)")

        summary = {
            "nodes": len(node_rows),
            "evidence": len(ev_rows),
            "claims": len(claim_rows),
            "chunks": chunks_count,
            "redistributable": manifest.redistributable,
            "disease": manifest.disease,
            "license": manifest.license,
            "total_bytes": manifest.total_bytes,
        }
    finally:
        conn.close()

    return _validation_result(manifest.atlas_id, manifest.version, issues, summary)


def _validation_result(
    atlas_id: str | None,
    version: str | None,
    issues: list[dict[str, str]],
    summary: dict[str, Any],
) -> dict[str, Any]:
    errors = [i for i in issues if i["severity"] == "error"]
    warnings = [i for i in issues if i["severity"] == "warning"]
    return {
        "valid": len(errors) == 0,
        "activation_allowed": len(errors) == 0,
        "atlas_id": atlas_id,
        "version": version,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "issues": issues,
        "summary": summary,
    }


def preview_atlas_dir(pkg_dir: Path, sample_limit: int = 5) -> dict[str, Any]:
    """Build a safe local read-only preview of a candidate atlas package with validation log and rollback guide."""
    root = Path(pkg_dir).resolve()
    validation = validate_atlas_dir(root)
    preview: dict[str, Any] = {
        "path": str(root),
        "validation": validation,
        "cohorts": [],
        "evidence_by_type": {},
        "sample_records": [],
        "rollback_guidance": [
            f"Install only after `atlas validate {root}` passes with 0 errors.",
            f"Activate with: atlas install {validation['atlas_id'] or '<atlas_id>'} --source {root}",
            f"Restore previous version if needed: atlas rollback {validation['atlas_id'] or '<atlas_id>'}",
        ],
    }

    if (root / "manifest.json").exists() and (root / "kg.sqlite").exists():
        try:
            with ReadOnlyAtlasStore(root) as st:
                stats = st.stats()
                preview["manifest"] = st.manifest.model_dump()
                preview["evidence_by_type"] = stats["evidence_by_type"]
                preview["cohorts"] = [c.model_dump() for c in st.list_cohorts()[:10]]
                # Sample top distinct evidence types
                rows = st.conn.execute(
                    "SELECT * FROM evidence GROUP BY type ORDER BY id LIMIT ?",
                    (max(1, sample_limit),),
                ).fetchall()
                preview["sample_records"] = [st.to_retrieved(st._evidence(r)).model_dump() for r in rows]
        except Exception as exc:
            preview["preview_error"] = str(exc)
    return preview
