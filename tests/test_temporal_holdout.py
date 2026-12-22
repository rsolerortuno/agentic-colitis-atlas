"""Unit tests for M20 dated temporal holdout: zero post-cutoff leakage, unknown exclusion, and seed reproducibility."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from ucatlas.graph import GraphStore, evidence_id
from ucatlas.temporal_holdout import build_dated_score_table


def _build_toy_dated_db(path: Path, *, include_post_cutoff: bool = False, include_unknown: bool = False) -> Path:
    st = GraphStore(path)
    st.add_node("DATASET:GSE16879", "Dataset", "GSE16879")
    st.add_node("DATASET:GSE73661", "Dataset", "GSE73661")
    st.add_node("DATASET:GSE193677", "Dataset", "GSE193677")
    for g, lfc1, lfc2 in [("LCN2", 3.0, 2.8), ("MMP3", 2.2, 2.5), ("AQP8", -2.5, -2.1), ("CALM1", 0.1, 0.05)]:
        st.add_node(f"GENE:{g}", "Gene", g)
        st.add_evidence(
            evidence_id("omics_de", "GSE16879", "uc_vs_control", g),
            "omics_de", "DATASET:GSE16879", date="2026-11-14",
            source_date="2009-06-29", source_date_kind="geo_submission",
            gene=g, cohort="GSE16879", contrast="uc_vs_control", log2fc=lfc1, pvalue=1e-4 if abs(lfc1) > 1 else 0.7, padj=1e-3 if abs(lfc1) > 1 else 0.9,
        )
        st.add_evidence(
            evidence_id("omics_de", "GSE73661", "uc_vs_control", g),
            "omics_de", "DATASET:GSE73661", date="2026-11-14",
            source_date="2015-10-01", source_date_kind="geo_submission",
            gene=g, cohort="GSE73661", contrast="uc_vs_control", log2fc=lfc2, pvalue=1e-4 if abs(lfc2) > 1 else 0.7, padj=1e-3 if abs(lfc2) > 1 else 0.9,
        )
    if include_post_cutoff:
        st.add_node("GENE:LEAKGENE", "Gene", "LEAKGENE")
        st.add_evidence(
            evidence_id("omics_de", "GSE193677", "inflamed_vs_control", "LEAKGENE"),
            "omics_de", "DATASET:GSE193677", date="2026-11-14",
            source_date="2022-01-13", source_date_kind="geo_submission",
            gene="LEAKGENE", cohort="GSE193677", contrast="inflamed_vs_control", log2fc=9.9, pvalue=1e-20, padj=1e-18,
        )
        # Also inject a post-cutoff record for an existing gene (CALM1) with extreme log2FC
        st.add_evidence(
            evidence_id("omics_de", "GSE193677", "inflamed_vs_control", "CALM1"),
            "omics_de", "DATASET:GSE193677", date="2026-11-14",
            source_date="2022-01-13", source_date_kind="geo_submission",
            gene="CALM1", cohort="GSE193677", contrast="inflamed_vs_control", log2fc=8.5, pvalue=1e-20, padj=1e-18,
        )
    if include_unknown:
        st.add_node("GENE:UNKNOWNGENE", "Gene", "UNKNOWNGENE")
        st.add_evidence(
            evidence_id("omics_de", "DATASET:UNKNOWN", "uc_vs_control", "UNKNOWNGENE"),
            "omics_de", "DATASET:UNKNOWN", date="2026-11-14",
            source_date=None, source_date_kind="unknown",
            gene="UNKNOWNGENE", cohort="UNKNOWN", contrast="uc_vs_control", log2fc=7.7, pvalue=1e-10, padj=1e-9,
        )
    st.conn.commit()
    st.conn.close()
    return path


def test_zero_leakage_from_post_cutoff_and_unknown_records(tmp_path: Path):
    db_clean = _build_toy_dated_db(tmp_path / "clean.sqlite")
    db_dirty = _build_toy_dated_db(tmp_path / "dirty.sqlite", include_post_cutoff=True, include_unknown=True)

    t_clean, scores, m_clean = build_dated_score_table(db_clean, cutoff_year=2016)
    t_dirty, _, m_dirty = build_dated_score_table(db_dirty, cutoff_year=2016)

    assert m_clean["max_source_date_used"] < "2016-01-01"
    assert m_dirty["max_source_date_used"] < "2016-01-01"
    assert "LEAKGENE" not in set(t_dirty["gene"])
    assert "UNKNOWNGENE" not in set(t_dirty["gene"])
    assert m_dirty["unknown_evidence_excluded_globally"] == 1

    # Scores for all pre-cutoff genes MUST be bit-for-bit identical despite post-cutoff extreme perturbation on CALM1
    assert list(t_clean["gene"]) == list(t_dirty["gene"])
    for col in scores.values():
        assert np.allclose(t_clean[col].to_numpy(float), t_dirty[col].to_numpy(float), atol=1e-12, rtol=0.0)


def test_cutoff_2023_includes_2022_cohort_while_still_excluding_unknown(tmp_path: Path):
    db_dirty = _build_toy_dated_db(tmp_path / "dirty2.sqlite", include_post_cutoff=True, include_unknown=True)
    t_2023, _, m_2023 = build_dated_score_table(db_dirty, cutoff_year=2023)
    assert "LEAKGENE" in set(t_2023["gene"])
    assert "UNKNOWNGENE" not in set(t_2023["gene"])
    assert m_2023["max_source_date_used"] == "2022-01-13"
