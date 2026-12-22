"""Offline tests for P1.1 HGNC gene universe resolution and P1.2 Dirichlet weight sensitivity."""
from __future__ import annotations

import pytest

from ucatlas.factory.hgnc import HGNCReference
from ucatlas.factory.stability import run_dirichlet_sensitivity, score_and_check_reconciliation


def _fixture_hgnc() -> HGNCReference:
    return HGNCReference.from_records([
        {
            "hgnc_id": "HGNC:7173", "symbol": "MMP3", "name": "matrix metallopeptidase 3",
            "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
            "status": "Approved", "prev_symbol": "STMY1", "alias_symbol": "SL-1",
            "ensembl_gene_id": "ENSG00000149968", "uniprot_ids": "P08254",
        },
        {
            "hgnc_id": "HGNC:6018", "symbol": "IL6", "name": "interleukin 6",
            "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
            "status": "Approved", "prev_symbol": "IFNB2", "alias_symbol": "SHARED_ALIAS",
            "ensembl_gene_id": "ENSG00000136244", "uniprot_ids": "P05231",
        },
        {
            "hgnc_id": "HGNC:5992", "symbol": "IL1B", "name": "interleukin 1 beta",
            "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
            "status": "Approved", "prev_symbol": "AMBIG_PREV", "alias_symbol": "SHARED_ALIAS",
            "ensembl_gene_id": "ENSG00000125538", "uniprot_ids": "P01584",
        },
        {
            "hgnc_id": "HGNC:11892", "symbol": "TNF", "name": "tumor necrosis factor",
            "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
            "status": "Approved", "prev_symbol": "AMBIG_PREV", "alias_symbol": "DIF",
            "ensembl_gene_id": "ENSG00000232810", "uniprot_ids": "P01375",
        },
        {
            "hgnc_id": "HGNC:5894", "symbol": "IGLV1-44", "name": "immunoglobulin lambda variable 1-44",
            "locus_group": "other", "locus_type": "immunoglobulin gene",
            "status": "Approved", "prev_symbol": "", "alias_symbol": "",
            "ensembl_gene_id": "ENSG00000211666", "uniprot_ids": "",
        },
        {
            "hgnc_id": "HGNC:31538", "symbol": "MIR21", "name": "microRNA 21",
            "locus_group": "non-coding RNA", "locus_type": "RNA, micro",
            "status": "Approved", "prev_symbol": "", "alias_symbol": "",
            "ensembl_gene_id": "ENSG00000199004", "uniprot_ids": "",
        },
        {
            "hgnc_id": "HGNC:26133", "symbol": "GUSBP11", "name": "GUSB pseudogene 11",
            "locus_group": "pseudogene", "locus_type": "pseudogene",
            "status": "Approved", "prev_symbol": "", "alias_symbol": "",
            "ensembl_gene_id": "ENSG00000228315", "uniprot_ids": "",
        },
        {
            "hgnc_id": "HGNC:99999", "symbol": "OLDGENE", "name": "withdrawn entry",
            "locus_group": "other", "locus_type": "unknown",
            "status": "Entry Withdrawn", "prev_symbol": "", "alias_symbol": "",
            "ensembl_gene_id": "", "uniprot_ids": "",
        },
        {
            "hgnc_id": "HGNC:54321", "symbol": "HLA-DRA", "name": "major histocompatibility complex, class II, DR alpha",
            "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
            "status": "Approved", "prev_symbol": "", "alias_symbol": "",
            "ensembl_gene_id": "ENSG00000204287", "uniprot_ids": "P01903",
        },
    ])


def test_hgnc_resolution_handles_aliases_hyphens_withdrawn_duplicates_and_noncoding():
    ref = _fixture_hgnc()
    inputs = [
        "MMP3", "MMP3",          # duplicate approved
        "STMY1",                 # previous symbol -> collides with MMP3
        "HLA-DRA",               # hyphenated protein-coding
        "IGLV1-44",              # hyphenated IG gene (excluded as non protein-coding)
        "MIR21",                 # miRNA (non-coding RNA)
        "GUSBP11",               # pseudogene
        "OLDGENE",               # withdrawn
        "AMBIG_PREV",            # ambiguous previous symbol -> MUST NOT silently reassign
        "SHARED_ALIAS",          # ambiguous alias
        "LOC102725526",          # unmatched (not inferred by prefix alone)
    ]
    resolved, audit = ref.audit_gene_universe(inputs, allow_previous_symbols=True, allow_alias_symbols=True)

    assert audit["denominators"]["measured_raw_entries"] == 11
    assert audit["denominators"]["measured_unique_inputs"] == 10
    assert audit["input_duplicates"] == 1
    assert resolved["HLA-DRA"]["is_protein_coding"] is True
    assert resolved["STMY1"]["approved_symbol"] == "MMP3"
    assert resolved["STMY1"]["match_type"] == "previous_symbol"
    assert audit["mapped_symbol_collisions"] == 1  # MMP3 + STMY1
    assert resolved["IGLV1-44"]["is_protein_coding"] is False
    assert resolved["MIR21"]["is_protein_coding"] is False
    assert resolved["GUSBP11"]["is_protein_coding"] is False
    assert resolved["OLDGENE"]["match_type"] == "withdrawn"
    assert resolved["AMBIG_PREV"]["match_type"] == "ambiguous_previous"
    assert resolved["AMBIG_PREV"]["approved_symbol"] is None
    assert resolved["SHARED_ALIAS"]["match_type"] == "ambiguous_alias"
    assert resolved["LOC102725526"]["match_type"] == "unmatched"
    assert audit["denominators"]["protein_coding_target_universe"] == 2  # MMP3, HLA-DRA
    assert audit["non_coding_excluded_total"] == 3  # IGLV1-44, MIR21, GUSBP11


def test_dirichlet_stability_reproducibility_zero_weights_missing_and_reconciliation():
    rows = [
        {"gene": "G1", "meta_padj": 1e-10, "components": {"expression": 0.9, "replication": 1.0, "genetics": 0.8, "unused": 1.0}},
        {"gene": "G2", "meta_padj": 1e-8, "components": {"expression": 0.8, "replication": 1.0, "genetics": None, "unused": 0.0}},
        {"gene": "G3", "meta_padj": 1e-6, "components": {"expression": 0.7, "replication": 0.66, "genetics": 0.9, "unused": 0.5}},
        {"gene": "G4", "meta_padj": 1e-4, "components": {"expression": 0.7, "replication": 0.66, "genetics": 0.9, "unused": 0.5}},
        {"gene": "G5", "meta_padj": 0.02, "components": {"expression": 0.2, "replication": 0.33, "genetics": 0.1, "unused": 0.9}},
    ]
    weights = {"expression": 0.5, "replication": 0.3, "genetics": 0.2, "unused": 0.0}

    scored, meta = score_and_check_reconciliation(rows, weights)
    assert meta["reconciliation_passed"] is True
    assert meta["zero_weight_streams"] == ["unused"]
    assert meta["genes_with_incomplete_coverage"] == 1
    g2 = next(r for r in scored if r["gene"] == "G2")
    assert g2["incomplete_coverage"] is True
    assert g2["missing_streams"] == ["genetics"]
    assert g2["effective_weight_sum"] == pytest.approx(0.8)  # NO silent redistribution

    s1 = run_dirichlet_sensitivity(scored, weights, n_replicates=1000, seed=42, concentration=20.0, tie_policy="average")
    s2 = run_dirichlet_sensitivity(scored, weights, n_replicates=1000, seed=42, concentration=20.0, tie_policy="average")
    assert s1 == s2  # 100% reproducible with same seed
    assert s1["zero_weight_streams"] == ["unused"]
    assert s1["genes"]["G1"]["reference_rank"] == 1.0
    assert s1["genes"]["G3"]["tie_group_size_at_ref"] == 2
    assert s1["genes"]["G3"]["reference_rank"] == s1["genes"]["G4"]["reference_rank"]
    assert "NOT a biological confidence interval" in s1["interpretation_note"]
