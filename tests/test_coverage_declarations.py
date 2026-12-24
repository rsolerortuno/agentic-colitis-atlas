"""M47: Verify coverage_declaration provenance records resolve read-only without mutating kg.sqlite."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from ucatlas.graph import GraphStore, evidence_id, load_coverage_declarations
from ucatlas.paths import GRAPH_DB, ROOT
from ucatlas.render import evidence_view
from ucatlas.verify import Verifier


FROZEN_KG_SHA256 = "CA7806311DDD8E418463764BF3653A694F008D698E26E3BDFF402ED4F2164EB6"


def test_coverage_declarations_have_deterministic_ids_and_pass_verifier(tmp_path: Path):
    decls = load_coverage_declarations()
    assert len(decls) == 4      # B13-M69 adds somatic_tumour_layers; 2026-12-24 adds adc_cytotoxic_payload (both not_applicable_construct)

    expected_slots = {
        "primary_human_immune_crispr_screens": evidence_id(
            "coverage_declaration", "colitis", "primary_human_immune_crispr_screens"
        ),
        "host_associated_microbiome": evidence_id(
            "coverage_declaration", "colitis", "host_associated_microbiome"
        ),
    }
    store = GraphStore(tmp_path / "toy.sqlite")
    verifier = Verifier(store)

    for slot, expected_id in expected_slots.items():
        assert expected_id in decls
        rec = decls[expected_id]
        assert rec["type"] == "coverage_declaration"
        assert rec["slot"] == slot
        assert rec["classification"] == "not_implemented"
        assert rec["statement"]

        chk = store.check_evidence_ids([expected_id])
        assert chk == {"valid": [expected_id], "invalid": []}

        ev_list = store.get_evidence([expected_id])
        assert len(ev_list) == 1
        assert ev_list[0]["evidence_id"] == expected_id

        view = evidence_view(ev_list[0])
        assert view["id"] == expected_id
        assert rec["classification"] in view["detail"]

        kept_stmt, report = verifier.check_statement({"text": rec["statement"], "evidence_ids": [expected_id]})
        assert kept_stmt is not None and report["kept"] is True, f"Verifier failed on {expected_id}: {report}"
        assert report["nonexistent"] == [] and report["unmatched_numbers"] == [] and report["direction_contradiction"] is None


def test_coverage_declarations_do_not_mutate_the_graph():
    """B13-M70 rebuilt kg.sqlite on purpose (v4). The invariant that stays: the declarations are read from the registry and never written into a graph, and the v3 graph that is kept
    beside the v4 one (data/graph/kg_v3_frozen.sqlite) still has the pinned hash."""
    import sqlite3
    frozen = GRAPH_DB.with_name("kg_v3_frozen.sqlite")
    for path in (GRAPH_DB, frozen):
        if not path.exists() or path.stat().st_size == 0:
            continue
        con = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True)
        assert con.execute("select count(*) from evidence where type = 'coverage_declaration'").fetchone()[0] == 0
        con.close()
    if frozen.exists():
        assert hashlib.sha256(frozen.read_bytes()).hexdigest().upper() == FROZEN_KG_SHA256
    manifest = json.loads((ROOT / "reproducibility" / "coverage_declarations.json").read_text(encoding="utf-8"))
    assert manifest["atlas"] == "colitis"
    assert len(manifest["declarations"]) == 4      # B13-M69: + somatic_tumour_layers; 2026-12-24: + adc_cytotoxic_payload


def test_somatic_tumour_layers_is_declared_not_applicable_for_colitis():
    decls = load_coverage_declarations()
    rec = decls[evidence_id("coverage_declaration", "colitis", "somatic_tumour_layers")]
    assert rec["classification"] == "not_applicable_construct" and "not a neoplasm" in rec["statement"]


def test_cytotoxic_payload_adc_is_declared_not_applicable_for_colitis_with_biologics_as_its_counterpart():
    decls = load_coverage_declarations()
    rec = decls[evidence_id("coverage_declaration", "colitis", "adc_cytotoxic_payload")]
    assert rec["classification"] == "not_applicable_construct" and "not a neoplasm" in rec["statement"] and "`biologics`" in rec["statement"]
