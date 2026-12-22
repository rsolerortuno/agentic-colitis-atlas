"""Offline tests for P1.5 STRING/Cytoscape network and P1.6 UniProt/AlphaFold 3Dmol packaging."""
from __future__ import annotations

import base64
import gzip
import json
from pathlib import Path

from ucatlas.factory.network_core import build_cytoscape_network
from ucatlas.factory.proteins3d_core import (
    _parse_pdb_atoms_and_plddt,
    fetch_alphafold_structures,
    package_proteins_payload,
)


def test_cytoscape_network_distinguishes_physical_functional_internal_and_omission_caps():
    cands = [
        {"gene": "IL6", "score": 0.9, "meta_log2fc": 2.4, "meta_padj": 1e-8, "evidence_id": "EV:expression_meta:1"},
        {"gene": "MMP3", "score": 0.85, "meta_log2fc": 2.1, "meta_padj": 1e-7, "evidence_id": "EV:expression_meta:2"},
        {"gene": "PPARG", "score": 0.7, "meta_log2fc": -1.5, "meta_padj": 1e-4, "evidence_id": "EV:expression_meta:3"},
    ]
    drugs = [
        {"gene": "IL6", "drug": "TOCILIZUMAB", "max_clinical_stage": "APPROVAL", "indication_scope": "index_disease", "evidence_id": "EV:open_targets_drug:1"},
        {"gene": "MMP3", "drug": "OTHER_DRUG", "max_clinical_stage": "PHASE_2", "indication_scope": "other_indications", "evidence_id": "EV:open_targets_drug:2"},
    ]
    str_edges = [
        {"source_gene": "IL6", "target_gene": "MMP3", "combined_score": 0.92, "experimental_score": 0.55, "database_score": 0.8, "relation_kind": "string_physical_experimental", "source_db": "STRING v12.0"},
        {"source_gene": "IL6", "target_gene": "PPARG", "combined_score": 0.78, "experimental_score": 0.0, "database_score": 0.6, "relation_kind": "string_functional_association", "source_db": "STRING v12.0"},
    ]

    net = build_cytoscape_network(
        disease_name="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        top_candidates=cands,
        drugs=drugs,
        string_edges=str_edges,
        max_genes=2,
        max_edges=10,
    )
    assert net["network_mode"] == "string_plus_atlas"
    assert net["string_available"] is True
    assert net["limits"]["omitted_genes"] == 1
    assert net["counts"]["physical_edges"] == 1
    assert net["counts"]["functional_edges"] == 0  # PPARG was omitted by max_genes=2
    assert len(net["edges_table"]) == net["counts"]["edges"]

    # Fallback when STRING is absent explicitly labels atlas_internal_only
    net_int = build_cytoscape_network(
        disease_name="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        top_candidates=cands,
        drugs=drugs,
        string_edges=[],
    )
    assert net_int["network_mode"] == "atlas_internal_only"
    assert net_int["string_available"] is False


def test_alphafold_pdb_parsing_offline_packaging_and_no_isoform_substitution(tmp_path: Path):
    sample_pdb = "\n".join([
        "ATOM      1  N   ALA A   1      10.000  10.000  10.000  1.00 92.50           N",
        "ATOM      2  CA  ALA A   1      11.000  10.500  10.000  1.00 92.50           C",
        "ATOM      3  CA  GLY A   2      14.000  11.000  10.000  1.00 81.50           C",
        "END",
    ])
    pdb_clean, chain, n_res, mean_plddt = _parse_pdb_atoms_and_plddt(sample_pdb)
    assert chain == "A"
    assert n_res == 2
    assert mean_plddt == 87.0

    # Pre-populate cache for offline test + include a non-canonical isoform that MUST NOT be substituted
    af_dir = tmp_path / "alphafold"
    af_dir.mkdir(parents=True)
    (af_dir / "P05231_meta.json").write_text(
        json.dumps([{"uniprotAccession": "P05231", "entryId": "AF-P05231-F1", "latestVersion": 4, "pdbUrl": "https://example.org/P05231.pdb"}]),
        encoding="utf-8",
    )
    (af_dir / "P05231.pdb").write_text(sample_pdb, encoding="utf-8")

    payload, cks = fetch_alphafold_structures(
        [
            {"gene": "IL6", "accession": "P05231", "protein_name": "Interleukin-6"},
            {"gene": "ISO1", "accession": "P05231-2", "protein_name": "Isoform 2"},
            {"gene": "NOACC", "accession": "", "protein_name": "Missing"},
        ],
        cache_dir=tmp_path,
        max_models=4,
    )
    assert payload["available_count"] == 1
    assert payload["unavailable_count"] == 2
    reasons = {u["gene"]: u["reason"] for u in payload["unavailable"]}
    assert reasons["ISO1"] == "non_canonical_isoform_not_substituted"
    assert reasons["NOACC"] == "no_uniprot_accession"
    assert len(cks) == 1

    # Verify gzip+b64 round-trip matches browser DecompressionStream format
    raw_json = gzip.decompress(base64.b64decode(payload["packed_b64"])).decode("utf-8")
    unpacked = json.loads(raw_json)
    assert unpacked["proteins"][0]["gene"] == "IL6"
    assert unpacked["proteins"][0]["mean_plddt"] == 87.0
