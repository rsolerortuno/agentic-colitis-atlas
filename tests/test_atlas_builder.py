"""Tests for Atlas Builder (`atlas init`, `atlas validate`, `atlas preview`, and rollback safety)."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from ucatlas.atlas_app import (
    PackageManager,
    build_demo_package,
    init_atlas_project,
    preview_atlas_dir,
    validate_atlas_dir,
)
from ucatlas.atlas_app.cli import main as atlas_main
from ucatlas.atlas_app.store import sha256_file


def _refresh_manifest_hashes(pkg_dir: Path) -> None:
    mp = pkg_dir / "manifest.json"
    data = json.loads(mp.read_text(encoding="utf-8"))
    total = 0
    for entry in data["files"]:
        fp = pkg_dir / entry["filename"]
        entry["bytes"] = fp.stat().st_size
        entry["sha256"] = sha256_file(fp)
        total += entry["bytes"]
    data["total_bytes"] = total
    mp.write_text(json.dumps(data, indent=2), encoding="utf-8")


def test_atlas_init_validate_preview_and_install_lifecycle(tmp_path: Path):
    proj_dir = tmp_path / "renal_draft"
    init_res = init_atlas_project(
        proj_dir,
        atlas_id="renal_example",
        disease="clear cell renal cell carcinoma",
        version="0.1.0",
        maintainers=["Rafael Soler"],
        contrast_label="in ccRCC tumour vs normal kidney",
    )
    assert init_res["atlas_id"] == "renal_example"
    assert init_res["redistributable"] is False
    assert (proj_dir / "manifest.json").exists()
    assert (proj_dir / "atlas_project.json").exists()
    assert (proj_dir / "README.md").exists()
    assert (proj_dir / "inputs" / "README.md").exists()

    val = validate_atlas_dir(proj_dir)
    assert val["valid"] is True
    assert val["error_count"] == 0
    assert any(i["code"] == "empty_evidence" for i in val["issues"])

    prev = preview_atlas_dir(proj_dir)
    assert prev["validation"]["valid"] is True
    assert any("atlas rollback renal_example" in line for line in prev["rollback_guidance"])

    # CLI validate and preview exit 0 on valid draft; install works cleanly
    home = tmp_path / "atlas_home"
    assert atlas_main(["validate", str(proj_dir)]) == 0
    assert atlas_main(["preview", str(proj_dir)]) == 0
    assert atlas_main(["--home", str(home), "install", "renal_example", "--source", str(proj_dir)]) == 0
    assert atlas_main(["--home", str(home), "doctor"]) == 0


def test_validate_blocks_malformed_id_duplicates_broken_links_and_source_ambiguity(tmp_path: Path):
    # Start from a valid demo package copy
    base = tmp_path / "pkg"
    build_demo_package(base, version="1.0.0")
    assert validate_atlas_dir(base)["valid"] is True

    # 1. Malformed evidence ID -> error
    p1 = tmp_path / "bad_id"
    build_demo_package(p1, version="1.0.0")
    conn = sqlite3.connect(p1 / "kg.sqlite")
    conn.execute("INSERT INTO evidence(id, type, source, date, props) VALUES ('BAD_ID', 'omics_de', 'DATASET:X', '2026-01-01', '{}')")
    conn.commit()
    conn.close()
    _refresh_manifest_hashes(p1)
    v1 = validate_atlas_dir(p1)
    assert v1["valid"] is False
    assert any(i["code"] == "malformed_evidence_id" for i in v1["issues"])
    assert atlas_main(["validate", str(p1)]) == 1

    # 2. Broken claim citation -> error
    p2 = tmp_path / "broken_claim"
    build_demo_package(p2, version="1.0.0")
    conn = sqlite3.connect(p2 / "kg.sqlite")
    conn.execute("PRAGMA foreign_keys = OFF")
    conn.execute("INSERT INTO claims(subject, predicate, object, evidence_id) VALUES ('GENE:DEMO_LCN2', 'test', 'DISEASE:DEMO_UC', 'EV:omics_de:deadbeef0000')")
    conn.commit()
    conn.close()
    _refresh_manifest_hashes(p2)
    v2 = validate_atlas_dir(p2)
    assert v2["valid"] is False
    assert any(i["code"] == "broken_claim_citation" for i in v2["issues"])

    # 3. Duplicate evidence payload with different IDs -> error
    p3 = tmp_path / "dup_ev"
    build_demo_package(p3, version="1.0.0")
    conn = sqlite3.connect(p3 / "kg.sqlite")
    row = conn.execute("SELECT type, source, date, props FROM evidence LIMIT 1").fetchone()
    conn.execute(
        "INSERT INTO evidence(id, type, source, date, props) VALUES ('EV:dup_test:abcdef123456', ?, ?, ?, ?)",
        row,
    )
    conn.commit()
    conn.close()
    _refresh_manifest_hashes(p3)
    v3 = validate_atlas_dir(p3)
    assert v3["valid"] is False
    assert any(i["code"] == "duplicate_evidence" for i in v3["issues"])

    # 4. Broken chunk link + ambiguous source conflict -> errors
    p4 = tmp_path / "bad_chunks"
    build_demo_package(p4, version="1.0.0")
    chunks = json.loads((p4 / "chunks.json").read_text(encoding="utf-8"))
    chunks[0]["source"] = "DATASET:CONFLICTING_SOURCE"
    chunks.append({"evidence_id": "EV:omics_de:999999999999", "source": "DATASET:GHOST", "title": "ghost", "gene": "", "text": "ghost"})
    (p4 / "chunks.json").write_text(json.dumps(chunks), encoding="utf-8")
    _refresh_manifest_hashes(p4)
    v4 = validate_atlas_dir(p4)
    assert v4["valid"] is False
    codes4 = {i["code"] for i in v4["issues"]}
    assert "broken_chunk_link" in codes4
    assert "ambiguous_source" in codes4

    # 5. Ambiguous entity node (two Gene nodes with same symbol) -> error
    p5 = tmp_path / "ambig_entity"
    build_demo_package(p5, version="1.0.0")
    conn = sqlite3.connect(p5 / "kg.sqlite")
    conn.execute("INSERT INTO nodes(id, type, name, props) VALUES ('GENE:DUP_LCN2', 'Gene', 'DEMO_LCN2', '{}')")
    conn.commit()
    conn.close()
    _refresh_manifest_hashes(p5)
    v5 = validate_atlas_dir(p5)
    assert v5["valid"] is False
    assert any(i["code"] == "ambiguous_entity" for i in v5["issues"])

    # 6. Unlicensed package claiming redistributable=True -> error
    p6 = tmp_path / "unlicensed_redist"
    init_atlas_project(p6, atlas_id="bad_lic", disease="test disease")
    mp6 = json.loads((p6 / "manifest.json").read_text(encoding="utf-8"))
    mp6["redistributable"] = True
    (p6 / "manifest.json").write_text(json.dumps(mp6, indent=2), encoding="utf-8")
    v6 = validate_atlas_dir(p6)
    assert v6["valid"] is False
    assert any(i["code"] == "unlicensed_redistributable" for i in v6["issues"])
