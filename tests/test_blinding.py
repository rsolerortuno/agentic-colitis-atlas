"""Unit tests for M22 epistemic blinding: byte-for-byte invariance when off, 0 alias/protein leaks, and unblinding."""
from __future__ import annotations

import json
from pathlib import Path

from ucatlas.blinding import Blinder, audit_known_leaks, build_blinding_map
from ucatlas.mcp_servers import common


def test_clean_and_canonical_gene_unchanged_without_env(monkeypatch):
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    sample = {
        "gene": "CXCL8",
        "log2fc": 3.45,
        "evidence_id": "EV:omics_de:1234567890ab",
        "note": "IL8 / maspin / NDUFA4L2 / p40 unchanged when blinding is off",
    }
    assert json.dumps(common.clean(sample), sort_keys=True) == json.dumps(sample, sort_keys=True)


def test_zero_leaks_on_known_aliases_and_protein_names(tmp_path: Path, monkeypatch):
    map_path = tmp_path / "map.json"
    payload = build_blinding_map(
        seed=42,
        out_path=map_path,
        hgnc_path=tmp_path / "missing_hgnc.txt",  # test explicit synonyms + synthetic genes offline
        extra_genes=["CXCL8", "COXFA4L2", "IL12B", "SERPINB5", "LCN2"],
    )
    blinder = Blinder(payload)
    audit = audit_known_leaks(blinder)
    assert audit["passed"] is True, audit["leaks"]
    assert audit["leaks_found"] == 0

    # Verify MCP common.clean() + canonical_gene() end-to-end when ATLAS_BLINDING_MAP is set
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(map_path))
    op_cxcl8 = payload["gene_to_opaque"]["CXCL8"]
    assert common.canonical_gene(op_cxcl8) == "CXCL8"

    mcp_reply = common.clean({
        "gene": "IL8",
        "protein_name": "maspin",
        "log2fc": 3.01,
        "evidence_id": "EV:expression_meta:abcdef123456",
        "summary": "IL8 (CXCL8), NDUFA4L2 (COXFA4L2), p40 (IL12B), and maspina (SERPINB5) stay numeric log2FC 3.01.",
    })
    blob = json.dumps(mcp_reply)
    for leaked in ("IL8", "CXCL8", "NDUFA4L2", "COXFA4L2", "p40", "IL12B", "maspin", "maspina", "SERPINB5"):
        assert leaked.lower() not in blob.lower(), f"Leaked {leaked} in {blob}"
    assert mcp_reply["log2fc"] == 3.01
    assert mcp_reply["evidence_id"] == "EV:expression_meta:abcdef123456"

    # Unblinding restores canonical symbols cleanly
    restored = blinder.unblind_obj(mcp_reply)
    assert restored["gene"] == "CXCL8"
    assert "SERPINB5" in restored["summary"]
    assert restored["evidence_id"] == "EV:expression_meta:abcdef123456"


def test_deterministic_seed_reproducibility(tmp_path: Path):
    m1 = build_blinding_map(seed=42, hgnc_path=tmp_path / "none.txt", extra_genes=["A", "B", "C"])
    m2 = build_blinding_map(seed=42, hgnc_path=tmp_path / "none.txt", extra_genes=["A", "B", "C"])
    assert m1["gene_to_opaque"] == m2["gene_to_opaque"]
    assert m1["opaque_to_gene"] == m2["opaque_to_gene"]
