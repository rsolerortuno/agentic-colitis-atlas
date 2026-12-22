"""Unit tests for M19 (schema v2 migration, source_date rules, non-mutating v1 open, and fingerprint invariance)."""
from __future__ import annotations

import hashlib
import json
import sqlite3
from pathlib import Path

import pytest

from ucatlas.graph import SCHEMA_VERSION, SOURCE_DATE_KINDS, GraphStore, evidence_id
from ucatlas.provenance import fingerprint
from ucatlas.source_dates import backfill_source_dates, resolve_evidence_source_date


def _make_v1_db(path: Path) -> Path:
    conn = sqlite3.connect(path)
    conn.executescript("""
        CREATE TABLE nodes (id TEXT PRIMARY KEY, type TEXT NOT NULL, name TEXT NOT NULL, props TEXT NOT NULL DEFAULT '{}');
        CREATE TABLE evidence (id TEXT PRIMARY KEY, type TEXT NOT NULL, source TEXT NOT NULL, date TEXT, props TEXT NOT NULL DEFAULT '{}');
        CREATE TABLE claims (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            subject TEXT NOT NULL REFERENCES nodes(id),
            predicate TEXT NOT NULL,
            object TEXT NOT NULL REFERENCES nodes(id),
            evidence_id TEXT NOT NULL REFERENCES evidence(id),
            UNIQUE(subject, predicate, object, evidence_id)
        );
    """)
    conn.execute("INSERT INTO nodes VALUES ('GENE:LCN2', 'Gene', 'LCN2', '{}')")
    conn.execute("INSERT INTO nodes VALUES ('DATASET:GSE16879', 'Dataset', 'GSE16879', '{}')")
    conn.execute("INSERT INTO nodes VALUES ('DATASET:GSE206285', 'Dataset', 'GSE206285', '{}')")
    conn.execute("INSERT INTO nodes VALUES ('PMID:19956723', 'Publication', 'PMID:19956723', '{\"year\": 2009}')")
    e1 = evidence_id("omics_de", "GSE16879", "uc_vs_control", "LCN2")
    e2 = evidence_id("omics_de", "GSE206285", "uc_vs_control", "LCN2")
    e3 = evidence_id("expression_meta", "LCN2")
    e4 = evidence_id("literature_relation", "r1")
    conn.execute("INSERT INTO evidence VALUES (?, 'omics_de', 'DATASET:GSE16879', '2026-11-14', ?)",
                 (e1, json.dumps({"gene": "LCN2", "cohort": "GSE16879", "log2fc": 2.5})))
    conn.execute("INSERT INTO evidence VALUES (?, 'omics_de', 'DATASET:GSE206285', '2026-11-14', ?)",
                 (e2, json.dumps({"gene": "LCN2", "cohort": "GSE206285", "log2fc": 2.8})))
    conn.execute("INSERT INTO evidence VALUES (?, 'expression_meta', 'DATASET:META', '2026-11-14', ?)",
                 (e3, json.dumps({"gene": "LCN2", "log2fc": 2.65})))
    conn.execute("INSERT INTO evidence VALUES (?, 'literature_relation', 'PMID:19956723', '2026-11-14', ?)",
                 (e4, json.dumps({"pmid": "19956723", "sentence": "LCN2 rises."})))
    conn.execute("INSERT INTO claims(subject, predicate, object, evidence_id) VALUES ('GENE:LCN2', 'de', 'DATASET:GSE16879', ?)", (e1,))
    conn.commit()
    conn.close()
    return path


def test_opening_existing_v1_db_does_not_mutate_bytes(tmp_path: Path):
    db = _make_v1_db(tmp_path / "v1.sqlite")
    before = hashlib.sha256(db.read_bytes()).hexdigest()
    st = GraphStore(db)
    assert st.schema_version() == 1
    assert st.stats()["claims_total"] == 1
    st.conn.close()
    after = hashlib.sha256(db.read_bytes()).hexdigest()
    assert before == after


def test_v1_to_v2_migration_backfill_and_fingerprint_invariance(tmp_path: Path):
    db = _make_v1_db(tmp_path / "migrate.sqlite")
    st_before = GraphStore(db)
    eids = [r["id"] for r in st_before.conn.execute("SELECT id FROM evidence")]
    fp_before = {e["evidence_id"]: fingerprint(e) for e in st_before.get_evidence(eids)}
    st_before.conn.close()

    audit = backfill_source_dates(db, raw_dir=tmp_path / "no_raw", pubtator_dir=tmp_path / "no_pubtator")
    assert audit["schema_version"] == SCHEMA_VERSION == 2
    assert audit["total_dated"] == 4
    assert audit["ranking_gate_95pct_pass"] is True

    st_after = GraphStore(db)
    evs = {e["evidence_id"]: e for e in st_after.get_evidence(eids)}
    # Fingerprint invariance across schema migration + source_date population
    for eid, fp0 in fp_before.items():
        assert fingerprint(evs[eid]) == fp0
        assert evs[eid]["date"] == "2026-11-14"
        assert evs[eid]["built_at"] == "2026-11-14"

    # Derived expression_meta MUST inherit the MOST RECENT cohort date (GSE206285 = 2022-06-16, NOT 2009-06-29)
    meta_ev = next(e for e in evs.values() if e["type"] == "expression_meta")
    assert meta_ev["source_date"] == "2022-06-16"
    assert meta_ev["source_date_kind"] == "geo_submission"

    # Publication year resolved from Publication node
    lit_ev = next(e for e in evs.values() if e["type"] == "literature_relation")
    assert lit_ev["source_date"] == "2009-01-01"
    assert lit_ev["source_date_kind"] == "publication_year"
    st_after.conn.close()


def test_v2_add_evidence_rejects_invalid_source_date_kind(tmp_path: Path):
    st = GraphStore(tmp_path / "new_v2.sqlite")
    assert st.schema_version() == 2
    with pytest.raises(ValueError, match="unknown source_date_kind"):
        st.add_evidence("EV:test:1", "omics_de", "DATASET:GSE16879", date="2026-12-22", source_date="2009-06-29", source_date_kind="not_valid")
    st.add_evidence("EV:test:1", "omics_de", "DATASET:GSE16879", date="2026-12-22", source_date="2009-06-29", source_date_kind="geo_submission")
    ev = st.get_evidence(["EV:test:1"])[0]
    assert ev["built_at"] == "2026-12-22" and ev["date"] == "2026-12-22"
    assert ev["source_date"] == "2009-06-29" and ev["source_date_kind"] == "geo_submission"
    assert set(SOURCE_DATE_KINDS) == {
        "publication_year", "geo_submission", "geo_last_update", "gwas_year",
        "release_version", "trial_start", "trial_first_posted", "unknown",
    }
    st.conn.close()


def test_unknown_evidence_resolves_to_null_and_unknown_kind():
    sd, kind = resolve_evidence_source_date(
        "totally_custom_undated",
        "UNKNOWN_SRC",
        {},
        geo_dates={},
        pub_years={},
        gene_cohort_max_date={},
    )
    assert sd is None and kind == "unknown"
