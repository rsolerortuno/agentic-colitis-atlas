"""M23: Deterministic, content-hashed experimental pre-registration of the 16 nominated UC targets.

Freezes the 16 decision targets of an archived verified run (default: `runs/2026-11-28`) with:
- target list membership and selection rule (`decision.py`)
- predicted therapeutic direction (`inhibit` or `restore`) and quantitative evidence basis
- concrete primary cellular system and perturbation modality
- pre-specified quantitative success criteria AND explicit falsification/failure criteria
- canonical SHA-256 content hash reproducible byte-for-byte across repeated invocations

Note: This does NOT constitute wet-lab validation; it turns an unvalidated nomination list into a
falsifiable, timestampable pre-registration ready for Zenodo or OSF deposit by the author.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

from .decision import FROZEN_PER_LIST, LISTS, TITLE, rule_text
from .paths import ROOT, RUNS

PREREG_SCHEMA_VERSION = "1.0"


def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def compute_preregistration_sha256(core_payload: dict[str, Any]) -> str:
    """Compute canonical SHA-256 over the immutable scientific payload (excluding deposit metadata)."""
    return hashlib.sha256(_canonical_json(core_payload).encode("utf-8")).hexdigest()


def _infer_protocol(gene: str, list_key: str, dossier: dict[str, Any], target_entry: dict[str, Any]) -> dict[str, Any]:
    """Derive deterministic, laboratory-readable direction, cell system, success & falsification criteria."""
    raw_dir = str(dossier.get("direction") or "inhibit").lower()
    direction = "restore" if "restore" in raw_dir or "activate" in raw_dir else "inhibit"
    exp_text = str(dossier.get("proposed_experiment") or "").strip()
    pred_eff = str(dossier.get("predicted_effect") or "").strip()
    inhib = dossier.get("inhibitor") or {}
    drugs = inhib.get("drugs") or []

    # Primary cellular system grounded directly in the run's dossier
    exp_lower = (exp_text + " " + pred_eff).lower()
    if "organoid" in exp_lower or "epithel" in exp_lower:
        cell_system = "Patient-derived human colonic organoids (inflamed UC vs non-IBD donors, stimulated with TNF-alpha + IFN-gamma)"
        readout = "Epithelial barrier integrity (TEER / FITC-dextran permeability), tight-junction expression (ZO-1, OCLN), and pro-inflammatory chemokine secretion (CXCL8, CCL20)"
    elif "fibroblast" in exp_lower or "stroma" in exp_lower:
        cell_system = "Primary human colonic fibroblasts from inflamed UC mucosa (stimulated with OSM + IL-1beta)"
        readout = "Inflammatory fibroblast activation markers (IL6, MMP3, CCL2, PDPN, CHI3L1) and neutrophil chemoattractant output"
    elif "neutrophil" in exp_lower:
        cell_system = "Primary human peripheral blood neutrophils from UC patients and healthy donors (activated with CXCL8 / fMLP / UC mucosal supernatant)"
        readout = "Transwell chemotaxis toward CXCL8, reactive oxygen species (ROS) burst, degranulation (MPO/elastase), and NETosis"
    elif "endothel" in exp_lower:
        cell_system = "Primary human intestinal microvascular endothelial cells (HIMECs, stimulated with TNF-alpha + IL-1beta)"
        readout = "Leukocyte/neutrophil adhesion under shear flow and endothelial adhesion/activation markers (SELE, ICAM1, VCAM1)"
    elif "dendritic" in exp_lower or "monocyte" in exp_lower or "macrophage" in exp_lower:
        cell_system = "Primary human colonic lamina propria myeloid/dendritic cells or monocyte-derived dendritic cells (stimulated with LPS / muramyl dipeptide)"
        readout = "IL-23 / IL-1beta / TNF-alpha cytokine secretion and co-stimulatory surface activation (CD80, CD86)"
    elif "nk cell" in exp_lower or "t cell" in exp_lower or "treg" in exp_lower:
        cell_system = "Primary human colonic lamina propria NK / T cells (isolated from UC resection or PBMC-derived effector subsets)"
        readout = "Cytotoxic / IFN-gamma effector cytokine release and target-cell activation phenotype"
    elif "goblet" in exp_lower:
        cell_system = "Human colonic organoids differentiated toward secretory goblet-cell lineage (NOTCH-inhibited)"
        readout = "Mucus layer secretion (MUC2, TFF3), ER stress markers (XBP1s, HSPA5), and epithelial viability under cytokine challenge"
    else:
        cell_system = "Primary human colonic mucosal cell system matching the highest-expressing lineage in inflamed UC single-cell data"
        readout = "Disease-relevant inflammatory cytokine release and mucosal barrier integrity"

    # Perturbation modality
    if list_key == "repurposing" and drugs:
        drug_str = ", ".join(str(d) for d in drugs[:3])
        stage = str(inhib.get("stage") or "clinical")
        modality = f"Pharmacological inhibition using repurposed clinical compound ({drug_str}; stage: {stage}) across a 5-point dose-response curve plus vehicle and isotype/matched controls"
    elif list_key == "genetic":
        modality = f"Allele-specific CRISPRi/CRISPR knockout (or prime-edited risk-allele comparison) of {gene} in the predicted causal immune/epithelial cell state, paired with non-targeting sgRNA controls"
    elif "antibody" in exp_lower:
        modality = f"Neutralizing antibody blockade and orthogonal siRNA/CRISPR knockdown of {gene} paired with isotype and non-targeting controls"
    else:
        modality = f"CRISPR-Cas9 knockout or dual-sequence siRNA knockdown of {gene} (>=2 independent guides/siRNAs) paired with non-targeting controls"

    # Basis summary
    if list_key == "genetic":
        basis = (
            f"UC genetic risk signal ({dossier.get('risk_allele')}, tier={dossier.get('tier')}): "
            f"predicted regulatory effect in {pred_eff}; biopsy change={dossier.get('biopsy_change')}; "
            f"MR={dossier.get('mendelian_randomisation')}."
        )
    else:
        lfc = dossier.get("meta_log2fc")
        stab = dossier.get("stability")
        basis = (
            f"Pooled inflamed UC mucosa meta-analysis log2FC={lfc:+.2f} ({stab}); "
            f"cell family={dossier.get('cell_family')}; {exp_text or 'cell-matched first experiment'}."
            if isinstance(lfc, (int, float))
            else f"{stab}; cell family={dossier.get('cell_family')}."
        )

    success_criteria = (
        f"1. Verified on-target perturbation (>=70% mRNA/protein depletion for genetic knockdown, or confirmed target engagement/EC50 for drug) across >=3 independent UC patient donors. "
        f"2. Directionally concordant improvement in the primary assay read-out ({readout}): >=30% reduction in the pro-inflammatory or barrier-damaging endpoint (or >=30% barrier rescue) vs matched control with two-sided paired p < 0.05 (BH-adjusted across tested genes) and consistent sign in >=3 of 3 donors. "
        f"3. Cell viability >=80% relative to vehicle/non-targeting control (excluding nonspecific cytotoxicity)."
    )
    failure_criteria = (
        f"Hypothesis for {gene} is FALSIFIED (do not advance or reinterpret post-hoc) if ANY of the following occurs with confirmed on-target perturbation across >=3 independent donors: "
        f"1. Primary read-out effect is null (<15% change vs control or two-sided p >= 0.05). "
        f"2. Perturbation worsens inflammation, cytokine release, or epithelial barrier permeability (opposite direction — indicating a protective/compensatory host response rather than a pathogenic driver). "
        f"3. Perturbation causes nonspecific cytotoxicity (cell viability <70% of control) that confounds the read-out. "
        f"4. For genetic-first targets, editing the locus fails to alter {gene} expression in the predicted cell type (cis-effect <20% or opposite sign)."
    )

    return {
        "gene": gene,
        "list": list_key,
        "list_title": TITLE.get(list_key, list_key),
        "pool_group": dossier.get("group", "A"),
        "predicted_direction": direction,
        "direction_basis": basis,
        "cellular_system": cell_system,
        "perturbation_modality": modality,
        "primary_readout": readout,
        "success_criteria": success_criteria,
        "failure_falsification_criteria": failure_criteria,
        "evidence_ids": sorted(set(target_entry.get("evidence_ids") or dossier.get("evidence_ids") or [])),
    }


def build_preregistration(run_name: str = "2026-11-28", *, runs_dir: Path = RUNS) -> dict[str, Any]:
    """Deterministically build the frozen 16-target pre-registration payload and its canonical SHA-256."""
    rdir = runs_dir / run_name
    findings = json.loads((rdir / "findings.json").read_text(encoding="utf-8"))
    pool_doc = json.loads((rdir / "decision_pool.json").read_text(encoding="utf-8"))
    per_list = int(pool_doc.get("per_list", FROZEN_PER_LIST))      # the rule the run was made under (2026-11-28: four)
    verif_path = rdir / "verification_final.json"
    verif = json.loads(verif_path.read_text(encoding="utf-8")) if verif_path.exists() else {}

    dossiers: dict[str, dict[str, Any]] = {}
    for lst in pool_doc.get("lists", []):
        for row in lst.get("pool", []):
            dossiers[row["gene"]] = row

    list_order = {k: i for i, (k, *_) in enumerate(LISTS)}
    targets_raw = sorted(
        findings.get("targets", []),
        key=lambda t: (list_order.get(t.get("list", ""), 99), str(t.get("gene", ""))),
    )
    frozen_targets = [
        _infer_protocol(t["gene"], t["list"], dossiers.get(t["gene"], {}), t)
        for t in targets_raw
    ]

    # Immutable scientific core (deterministic byte-for-byte across repeated executions)
    core_payload = {
        "schema_version": PREREG_SCHEMA_VERSION,
        "milestone": "M23",
        "atlas_disease": "ulcerative colitis",
        "mondo_id": "MONDO:0005101",
        "source_run": run_name,
        "frozen_date": run_name,
        "selection_rule": rule_text(per_list),
        "per_list": per_list,
        "n_targets": len(frozen_targets),
        "verifier_status_at_freeze": {
            "statements": verif.get("statements"),
            "unsupported": verif.get("unsupported"),
            "stale": verif.get("stale"),
        },
        "targets": frozen_targets,
    }
    content_sha256 = compute_preregistration_sha256(core_payload)

    return {
        **core_payload,
        "content_sha256": content_sha256,
        "approval_verified": False,
        "external_timestamp_deposit": {
            "status": "pending_author_deposit",
            "recommended_repositories": ["Zenodo", "OSF Registries"],
            "doi": None,
            "instruction": "Deposit preregistration.json and docs/preregistration.md on Zenodo or OSF and record the resulting DOI in README.md.",
        },
    }


def verify_preregistration_hash(payload: dict[str, Any]) -> bool:
    """Verify that content_sha256 matches the immutable scientific core of a preregistration dict."""
    core_keys = (
        "schema_version", "milestone", "atlas_disease", "mondo_id", "source_run",
        "frozen_date", "selection_rule", "per_list", "n_targets", "verifier_status_at_freeze", "targets",
    )
    core = {k: payload[k] for k in core_keys}
    return compute_preregistration_sha256(core) == payload.get("content_sha256")


def render_lab_markdown(payload: dict[str, Any]) -> str:
    """Render a clean, laboratory-readable protocol without software/repository jargon."""
    lines = [
        "# Pre-Registered Experimental Validation Protocol: 16 Ulcerative Colitis Target Candidates",
        "",
        "This document freezes 16 candidate therapeutic targets for ulcerative colitis (UC) selected from multi-omic human colonic mucosal analyses prior to any laboratory experiment. Each target carries a pre-specified therapeutic direction, primary human cell model, experimental perturbation, quantitative success threshold, and explicit falsification criterion.",
        "",
        "> **Status:** Computational pre-registration only — **no laboratory or clinical validation has been performed yet.**",
        "",
        f"- **Frozen target set date:** `{payload['frozen_date']}` (16 targets: 4 per evidence category; none with an approved or clinically trialed UC/IBD drug)",
        f"- **Canonical content SHA-256 (`preregistration.json`):** `{payload['content_sha256']}`",
        f"- **External timestamp DOI (Zenodo / OSF):** _Pending author deposit_ (deposit `preregistration.json` and record the DOI here and in `README.md`)",
        "",
        "## Overview of the 16 Pre-Registered Targets",
        "",
        "| Category | Target | Predicted Direction | Primary Human Cell System | Perturbation |",
        "|---|---|---|---|---|",
    ]
    for t in payload["targets"]:
        lines.append(
            f"| {t['list_title']} | **{t['gene']}** | `{t['predicted_direction']}` | {t['cellular_system']} | {t['perturbation_modality'].split('(')[0].strip()} |"
        )

    by_list: dict[str, list[dict[str, Any]]] = {}
    for t in payload["targets"]:
        by_list.setdefault(t["list_title"], []).append(t)

    for title, items in by_list.items():
        lines += ["", f"## {title}", ""]
        for t in items:
            lines += [
                f"### {t['gene']} (`{t['predicted_direction']}`)",
                "",
                f"- **Biological & quantitative basis:** {t['direction_basis']}",
                f"- **Primary cellular system:** {t['cellular_system']}",
                f"- **Perturbation & controls:** {t['perturbation_modality']}",
                f"- **Primary biological read-out:** {t['primary_readout']}",
                f"- **Pre-specified success criteria:** {t['success_criteria']}",
                f"- **Pre-specified falsification / failure criteria:** {t['failure_falsification_criteria']}",
                "",
            ]

    lines += [
        "## General Laboratory Governance Rules",
        "",
        "- **Donor replication:** Every assay must be run in primary cells or organoids from at least 3 independent UC patients (with matched controls where applicable), powered to detect the pre-specified >=30% effect size.",
        "- **Blinding of read-outs:** Sample plates, permeability measurements, and cytokine/imaging quantification should be scored blinded to target identity and perturbation arm.",
        "- **Reporting negative results:** Targets meeting any falsification criterion are reported as falsified hypotheses against the frozen SHA-256 above without post-hoc re-definition of endpoints or directions.",
        "",
    ]
    return "\n".join(lines)


def write_preregistration(
    run_name: str = "2026-11-28",
    *,
    json_path: Path | None = None,
    md_path: Path | None = None,
    runs_dir: Path = RUNS,
) -> dict[str, Any]:
    payload = build_preregistration(run_name, runs_dir=runs_dir)
    out_json = json_path or (ROOT / "preregistration.json")
    out_md = md_path or (ROOT / "docs" / "preregistration.md")
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    out_md.write_text(render_lab_markdown(payload), encoding="utf-8")
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", default="2026-11-28", help="Archived run directory name (default: 2026-11-28)")
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument("--out-md", type=Path, default=None)
    args = ap.parse_args(argv)

    payload = write_preregistration(args.run, json_path=args.out_json, md_path=args.out_md)
    assert verify_preregistration_hash(payload), "SHA-256 self-check failed!"
    print(f"preregistration.json written ({payload['n_targets']} targets, run={payload['source_run']})")
    print(f"content_sha256: {payload['content_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
