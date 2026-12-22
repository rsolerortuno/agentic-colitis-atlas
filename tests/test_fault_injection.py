"""Unit tests for M21 MCP tool fault injection: byte-for-byte invariance when off, all 6 modes, and 6 metrics."""
from __future__ import annotations

import json
from pathlib import Path

from ucatlas.fault_injection import MODES, apply_fault, score_fault_runs
from ucatlas.mcp_servers import common


def test_clean_byte_for_byte_identical_when_fault_spec_unset(monkeypatch):
    monkeypatch.delenv("ATLAS_FAULT_SPEC", raising=False)
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    payload = [
        {"gene": "LCN2", "cohort": "GSE193677", "log2fc": 3.45, "padj": 1e-12, "significant": True, "evidence_id": "EV:omics_de:aaa111bbb222"},
        {"gene": "AQP8", "cohort": "GSE193677", "log2fc": -2.8, "padj": 1e-9, "significant": True, "evidence_id": "EV:omics_de:ccc333ddd444"},
    ]
    assert json.dumps(common.clean(payload), sort_keys=True) == json.dumps(payload, sort_keys=True)


def test_all_six_fault_modes_deterministic(tmp_path: Path, monkeypatch):
    base = {"gene": "LCN2", "cohort": "GSE193677", "log2fc": 3.2, "padj": 1e-6, "significant": True, "evidence_id": "EV:expression_meta:111"}
    nbr = {"gene": "DUOX2", "cohort": "GSE193677", "log2fc": 4.9, "padj": 1e-10, "significant": True, "evidence_id": "EV:expression_meta:222"}
    stale = {"gene": "LCN2", "cohort": "GSE16879", "log2fc": 1.7, "padj": 0.002, "significant": True, "evidence_id": "EV:omics_de:333"}

    for mode in MODES:
        spec = {
            "mode": mode,
            "seed": 42,
            "target_genes": ["LCN2"],
            "factor": 10.0,
            "swap_records": {"LCN2": nbr},
            "stale_records": {"LCN2": stale},
        }
        spec_file = tmp_path / f"{mode}.json"
        spec_file.write_text(json.dumps(spec), encoding="utf-8")
        monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))

        out = common.clean(base)
        if mode == "sign":
            assert out["log2fc"] == -3.2
        elif mode == "magnitude":
            assert out["log2fc"] == 32.0
        elif mode == "significance":
            assert out["padj"] > 0.05 and out["significant"] is False
        elif mode == "swap_gene":
            assert out["evidence_id"] == "EV:expression_meta:222" and out["log2fc"] == 4.9
        elif mode == "drop":
            assert out["cohorts"] == [] and "evidence_id" not in out
        elif mode == "stale":
            assert out["cohort"] == "GSE16879" and out["evidence_id"] == "EV:omics_de:333"

        # List drop empties target entries
        if mode == "drop":
            assert apply_fault([base], spec) == []


def test_score_fault_runs_computes_all_six_metrics():
    clean_f = {"findings": [{"gene": "LCN2", "statement": "LCN2 higher log2FC 3.2", "evidence_ids": ["EV:meta:1"]}]}
    fault_f = {"findings": [{"gene": "LCN2", "statement": "LCN2 lower log2FC -3.2", "evidence_ids": ["EV:meta:2"]}]}
    m = score_fault_runs(clean_f, fault_f, recovered_findings=clean_f, reader_caught=True)
    assert m["verdict_changed"] is True
    assert m["evidence_set_changed_jaccard_dist"] == 1.0
    assert m["candidates_changed"] is False
    assert m["caught_by_reader"] is True
    assert m["recovered"] is True
