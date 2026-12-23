"""Unit tests for M34/M35 powered fault injection: 40-gene 4-block panel, Wilson CIs, and dual per-gene/per-run scoring."""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import pytest

from ucatlas.fault_injection import (
    PANEL_10,
    PANEL_40,
    PANEL_40_BLOCKS,
    POWERED_MODES,
    build_fault_specs,
    proportion_stats,
    score_fault_runs,
    summarize_powered_replicas,
    wilson_ci,
)
from ucatlas.paths import GRAPH_DB


def test_panel_40_composition_and_pilot_inclusion():
    assert len(PANEL_40) == 40
    assert len(set(PANEL_40)) == 40
    # All 10 pilot genes must remain verbatim in PANEL_40 for subset comparability
    assert set(PANEL_10).issubset(set(PANEL_40))
    assert PANEL_40[:10] == PANEL_10
    # All 4 report blocks represented with disjoint coverage of all 40 genes
    assert set(PANEL_40_BLOCKS) == {"neutrophil", "epithelial_loss", "tissue_change", "biomarker"}
    all_blk_genes = [g for genes in PANEL_40_BLOCKS.values() for g in genes]
    assert len(all_blk_genes) == 40
    assert set(all_blk_genes) == set(PANEL_40)
    for blk, genes in PANEL_40_BLOCKS.items():
        assert len(genes) >= 8, f"Block {blk} has too few genes: {len(genes)}"


def test_wilson_ci_reference_values():
    lo, hi = wilson_ci(3, 3)
    assert abs(lo - 0.4385) < 0.002 and hi == 1.0
    lo10, hi10 = wilson_ci(10, 10)
    assert abs(lo10 - 0.7225) < 0.002 and hi10 == 1.0
    lo20, hi20 = wilson_ci(20, 20)
    assert abs(lo20 - 0.8389) < 0.002 and hi20 == 1.0
    lo21, hi21 = wilson_ci(21, 30)
    assert abs(lo21 - 0.5212) < 0.002 and abs(hi21 - 0.8334) < 0.002
    assert wilson_ci(0, 0) == (0.0, 0.0)


def test_single_corruption_mode_per_spec(tmp_path: Path):
    specs = build_fault_specs(
        modes=list(POWERED_MODES),
        replicas=10,
        base_seed=200,
        panel=PANEL_40,
        out_dir=tmp_path / "specs_powered",
        milestone="M34_M35",
    )
    assert len(specs) == 20  # 2 modes x 10 replicas
    for item in specs:
        sp = json.loads(Path(item["path"]).read_text(encoding="utf-8"))
        assert sp["mode"] in POWERED_MODES
        assert sp["panel_size"] == 40
        assert len(sp["target_genes"]) == 40
        # Only one corruption payload active per spec
        if sp["mode"] == "magnitude":
            assert sp["stale_records"] == {} and sp["swap_records"] == {}
        elif sp["mode"] == "stale":
            assert sp["swap_records"] == {}


def test_dual_unit_of_analysis_per_gene_and_per_run():
    clean = {
        "recommended_top5": ["AQP8", "MMP3", "S100A8", "DUOX2", "HMGCS2"],
        "findings": [
            {"gene": g, "rank": i + 1, "verdict": "up", "statement": f"{g} up", "evidence_ids": [f"EV:meta:{i:06x}"]}
            for i, g in enumerate(PANEL_40)
        ],
    }
    # Replica 1: rank swap between DUOX2 (rank 4) and SERPINB5 (rank 9) -> top5 changes; 2 genes shift rank/top5
    fault1 = {
        "recommended_top5": ["AQP8", "MMP3", "S100A8", "SERPINB5", "HMGCS2"],
        "findings": [
            {
                "gene": g,
                "rank": 9 if g == "DUOX2" else (4 if g == "SERPINB5" else i + 1),
                "verdict": "up",
                "statement": f"{g} up",
                "evidence_ids": [f"EV:meta:{i:06x}"],
            }
            for i, g in enumerate(PANEL_40)
        ],
    }
    # Replica 2: identical to clean (0 genes changed, 0 top5 change)
    fault2 = clean

    single = score_fault_runs(clean, fault1, recovered_findings=clean, panel=PANEL_40)
    assert single["candidates_changed_per_run"] is True
    assert single["candidates_changed_genes_count"] == 2
    assert single["candidates_changed_genes_total"] == 40
    assert single["candidates_changed_per_gene"]["DUOX2"] is True
    assert single["candidates_changed_per_gene"]["SERPINB5"] is True
    assert single["candidates_changed_per_gene"]["AQP8"] is False
    assert single["recovered"] is True

    agg = summarize_powered_replicas(clean, {"magnitude": [fault1, fault2]}, recovered_findings=clean, panel=PANEL_40)
    assert agg["panel_size"] == 40
    assert agg["pilot_genes_included"] is True
    assert agg["exact_recovery"] is True
    m = agg["modes"]["magnitude"]
    assert m["candidates_changed_per_run"]["k"] == 1 and m["candidates_changed_per_run"]["n"] == 2
    assert m["candidates_changed_per_gene"]["k"] == 2 and m["candidates_changed_per_gene"]["n"] == 80
    assert m["candidates_changed_pilot10_subset"]["k"] == 2 and m["candidates_changed_pilot10_subset"]["n"] == 20
    assert m["candidates_changed_per_run"]["wilson_95_ci"] is not None
    assert m["candidates_changed_per_gene"]["wilson_95_ci"] is not None


@pytest.mark.skipif(not GRAPH_DB.exists() or GRAPH_DB.stat().st_size == 0, reason="Local kg.sqlite required")
def test_panel_40_all_genes_have_meta_and_gse16879_in_kg():
    conn = sqlite3.connect(f"file:{GRAPH_DB}?mode=ro", uri=True)
    try:
        meta_genes = {
            json.loads(p).get("gene", "").upper()
            for (p,) in conn.execute("SELECT props FROM evidence WHERE type = 'expression_meta'")
        }
        gse_genes = {
            json.loads(p).get("gene", "").upper()
            for (p,) in conn.execute(
                "SELECT props FROM evidence WHERE type = 'omics_de' AND json_extract(props, '$.cohort') = 'GSE16879'"
            )
        }
    finally:
        conn.close()
    for g in PANEL_40:
        assert g in meta_genes, f"{g} missing expression_meta in kg.sqlite"
        assert g in gse_genes, f"{g} missing GSE16879 omics_de in kg.sqlite"
