"""Unit tests for M37 drug-name pseudonymization (DRUG_XXXX), M36 multi-run scoring, and M38 no-literature ablation."""
from __future__ import annotations

import json
import re
from pathlib import Path

from ucatlas.blinding import (
    PILOT_LEAKED_DRUGS,
    Blinder,
    _load_drug_literature_names,
    audit_drug_leaks,
    audit_known_leaks,
    build_blinding_map,
    evaluate_no_literature_ablation,
    score_multi_blinded_runs,
)
from ucatlas.mcp_servers import common


def test_zero_drug_leaks_on_pilot_drugs_and_drug_literature_json(tmp_path: Path, monkeypatch):
    """M37 gate: 0 leaks across all 14 pilot leaked drugs + every drug in data/drug_literature.json via common.clean()."""
    map_path = tmp_path / "map_drugs.json"
    payload = build_blinding_map(
        seed=42,
        out_path=map_path,
        hgnc_path=tmp_path / "missing_hgnc.txt",
        extra_genes=["CXCR2", "CXCR1", "JAK2", "CD274", "IL12B", "CXCL8", "IL1B", "SERPINB5", "COXFA4L2"],
        blind_drugs=True,
    )
    blinder = Blinder(payload)
    assert payload["blind_drugs"] is True
    assert payload["schema_version"] == "1.1"
    assert payload["n_drugs"] >= len(PILOT_LEAKED_DRUGS)

    gene_audit = audit_known_leaks(blinder)
    assert gene_audit["passed"] is True and gene_audit["leaks_found"] == 0

    drug_audit = audit_drug_leaks(blinder)
    assert drug_audit["passed"] is True, drug_audit["leaks"]
    assert drug_audit["leaks_found"] == 0
    lit_drugs = _load_drug_literature_names()
    assert drug_audit["drugs_checked"] >= len(set(PILOT_LEAKED_DRUGS) | lit_drugs)

    # End-to-end MCP common.clean() check when ATLAS_BLINDING_MAP points to the drug-blinded map
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(map_path))
    mcp_payload = {
        "gene": "JAK2",
        "drug": "fedratinib",
        "other_drugs": ["XL-019", "AT-9283", "reparixin", "atezolizumab", "canakinumab", "SX-682"],
        "url": "https://platform.opentargets.org/drug/CHEMBL279785",
        "evidence_id": "EV:open_targets_drug:112233445566",
        "arms": {"ustekinumab": {"diff_nr_minus_r": 0.61, "padj": 0.025}},
        "summary": "JAK2 inhibitors fedratinib, XL-019, and AT-9283; CXCR2 inhibitor reparixin; PD-L1 atezolizumab; IL1B canakinumab.",
    }
    cleaned = common.clean(mcp_payload)
    blob = json.dumps(cleaned)
    for forbidden in ("JAK2", "fedratinib", "XL-019", "AT-9283", "reparixin", "atezolizumab", "canakinumab", "SX-682", "ustekinumab", "CHEMBL279785"):
        assert not re.search(rf"(?<![A-Za-z0-9]){re.escape(forbidden)}(?![A-Za-z0-9])", blob, re.I), f"Leaked {forbidden} in {blob}"
    assert cleaned["evidence_id"] == "EV:open_targets_drug:112233445566"
    assert cleaned["drug"].startswith("DRUG_")
    assert all(x.startswith("DRUG_") for x in cleaned["other_drugs"])

    # Unblinding restores both gene and drug names cleanly
    restored = blinder.unblind_obj(cleaned)
    assert restored["gene"] == "JAK2"
    assert restored["drug"].lower() == "fedratinib"
    assert restored["evidence_id"] == "EV:open_targets_drug:112233445566"


def test_gene_mapping_identical_with_or_without_blind_drugs(tmp_path: Path):
    m_gene = build_blinding_map(seed=42, hgnc_path=tmp_path / "none.txt", extra_genes=["CXCR2", "JAK2", "LCN2"], blind_drugs=False)
    m_both = build_blinding_map(seed=42, hgnc_path=tmp_path / "none.txt", extra_genes=["CXCR2", "JAK2", "LCN2"], blind_drugs=True)
    assert m_gene["gene_to_opaque"] == m_both["gene_to_opaque"]
    assert m_gene["n_drugs"] == 0 and m_both["n_drugs"] > 0


def test_multi_run_blinded_scorer_and_m38_no_literature_ablation(tmp_path: Path):
    genes = [f"G{i}" for i in range(1, 21)]
    map_path = tmp_path / "map.json"
    payload = build_blinding_map(seed=42, out_path=map_path, hgnc_path=tmp_path / "none.txt", extra_genes=genes, blind_drugs=False)
    blinder = Blinder(payload)

    # 3 synthetic blinded runs sharing core G1..G10 (10/14) and differing in 4 slots
    r_lists = [
        genes[:10] + ["G11", "G12", "G13", "G14"],
        genes[:10] + ["G11", "G12", "G15", "G16"],
        genes[:10] + ["G11", "G17", "G18", "G19"],
    ]
    rdirs = []
    for idx, gl in enumerate(r_lists, start=1):
        rd = tmp_path / f"run_{idx}"
        rd.mkdir()
        (rd / "findings.json").write_text(
            json.dumps({"targets": [{"gene": blinder.encode_gene(g)} for g in gl]}),
            encoding="utf-8",
        )
        rdirs.append(rd)

    summary = score_multi_blinded_runs(
        rdirs,
        map_path,
        normal_team_lists=[genes[:14]],
        clinical_genes={"G1", "G2", "G3"},
        data_only_top500=set(genes),
    )
    assert summary["n_blinded_runs"] == 3
    assert summary["pairwise_jaccard_among_blinded_runs"]["n_pairs"] == 3
    assert summary["common_core_all_runs"] == sorted(genes[:10] + ["G11"])
    assert summary["data_only_top500_rate_range"] == [1.0, 1.0]

    # M38 pre-registered threshold check (>= 0.70 -> literature_layer_dependent; < 0.70 -> falsified)
    m38_pass = evaluate_no_literature_ablation(r_lists, no_lit_reference=genes[:14], threshold=0.70)
    assert m38_pass["m38_verdict"]["label"] == "literature_layer_dependent"
    assert m38_pass["m38_verdict"]["hypothesis_supported"] is True
    assert m38_pass["pilot_verdict_preserved"]["label"] == "prior_knowledge_dependent"

    m38_fail = evaluate_no_literature_ablation(r_lists, no_lit_reference=genes[6:20], threshold=0.70)
    assert m38_fail["m38_verdict"]["label"] == "prior_knowledge_dependent"
    assert m38_fail["m38_verdict"]["hypothesis_supported"] is False
    assert m38_fail["pilot_verdict_preserved"]["label"] == "prior_knowledge_dependent"
