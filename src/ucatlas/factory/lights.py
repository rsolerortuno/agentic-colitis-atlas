"""Accessible traffic lights (icon + text + color + explanation + source) and editorial target categories.

States strictly follow Universal Atlas Core semantics:
- green  (✓ Meets)          : meets predefined quantitative threshold
- amber  (◐ Partial)        : partially meets threshold or mixed/single-cohort evidence
- red    (✕ Flag)           : fails criterion, contradicting cohorts, or >=2 safety flags
- grey   (○ Not measured)   : data layer unavailable or gene not covered (never coerced to 0)
- blue   (◎ Pending review) : automated output awaiting human specialist review
- na     (— N/A)            : criterion not applicable to this gene/category
- error  (! Error)          : validation or technical failure
"""
from __future__ import annotations

from typing import Any

from .contracts import TrafficLight

LIGHT_META: dict[str, tuple[str, str]] = {
    "green": ("✓", "Meets"),
    "amber": ("◐", "Partial"),
    "red": ("✕", "Flag"),
    "grey": ("○", "Not measured"),
    "blue": ("◎", "Pending review"),
    "na": ("—", "N/A"),
    "error": ("!", "Error"),
}

CATEGORY_DEFINITIONS: dict[str, dict[str, str]] = {
    "first_in_class": {
        "title": "First-in-class candidates",
        "question": "Which strongly dysregulated protein-coding genes have no clinical drug recorded in Open Targets (any indication) as of the query date?",
        "scope_note": "Absence of a drug in Open Targets reflects the queried snapshot only; it is not proof of global patent or preclinical novelty.",
    },
    "known": {
        "title": "Known disease biology (no index-disease drug)",
        "question": "Which genes have established Open Targets disease association (score >= 0.30) and strong transcriptional change, yet no recorded clinical drug for this disease?",
        "scope_note": "Reflects Open Targets association and drug records as of query date.",
    },
    "repurposing": {
        "title": "Repurposing leads (other-indication clinical precedent)",
        "question": "Which dysregulated genes have selective clinical compounds recorded for OTHER diseases in Open Targets, never recorded for the index disease?",
        "scope_note": "Documentary context only; clinical trials in other indications do NOT demonstrate efficacy or support off-label treatment in this disease.",
    },
    "clinical": {
        "title": "Clinical precedence in index disease",
        "question": "Which genes already have approved or trialed drugs in the index disease (positive-control benchmark)?",
        "scope_note": "Reference benchmark from Open Targets clinical precedence; not new target discoveries.",
    },
    "biomarkers": {
        "title": "Biomarker consistency candidates",
        "question": "Which protein-coding genes show the largest, most consistent cross-cohort expression shifts regardless of druggability?",
        "scope_note": "Tissue transcriptional consistency only; does not establish blood detectability or clinical diagnostic performance.",
    },
}


def build_candidate_lights(
    row: dict[str, Any],
    *,
    n_cohorts_total: int,
    ot_profile: dict[str, Any] | None,
    optional_records: dict[str, dict[str, Any]],
    has_contradiction: bool = False,
    reviewed: bool = False,
) -> list[dict[str, Any]]:
    """Build deterministic, accessible TrafficLight list for one candidate gene."""
    g = str(row["gene"]).upper()
    lfc = float(row.get("meta_log2fc", 0.0))
    padj = float(row.get("meta_padj", 1.0))
    n_sig = int(row.get("n_cohorts_sig", 0))
    eids = [x for x in [row.get("evidence_id")] if x]

    lights: list[TrafficLight] = []

    # 1. Cross-cohort replication (never claims replication on 1 cohort!)
    if n_cohorts_total <= 1:
        lights.append(TrafficLight(
            criterion="Replication",
            state="amber",
            label="Single cohort",
            explanation="Only 1 cohort is configured; cross-cohort replication cannot be established.",
            source="expression_meta",
            evidence_ids=eids,
        ))
    elif has_contradiction:
        lights.append(TrafficLight(
            criterion="Replication",
            state="red",
            label="Contradictory",
            explanation="Significant opposite-direction differential expression observed across cohorts.",
            source="omics_de",
            evidence_ids=eids,
        ))
    elif n_sig >= max(2, int(round(0.67 * n_cohorts_total))) and padj < 0.05:
        lights.append(TrafficLight(
            criterion="Replication",
            state="green",
            label=f"{n_sig}/{n_cohorts_total} cohorts",
            explanation=f"Significant same-direction shift in {n_sig} of {n_cohorts_total} cohorts (meta padj {padj:.2e}).",
            source="expression_meta",
            evidence_ids=eids,
        ))
    elif n_sig >= 1 and padj < 0.05:
        lights.append(TrafficLight(
            criterion="Replication",
            state="amber",
            label=f"{n_sig}/{n_cohorts_total} cohorts",
            explanation=f"Pooled shift significant (padj {padj:.2e}) but only {n_sig}/{n_cohorts_total} individual cohorts met padj < 0.05.",
            source="expression_meta",
            evidence_ids=eids,
        ))
    else:
        lights.append(TrafficLight(
            criterion="Replication",
            state="red",
            label="Not replicated",
            explanation=f"Meta-analysis not significant (padj {padj:.2e}) or 0 cohorts significant.",
            source="expression_meta",
            evidence_ids=eids,
        ))

    # 2. Effect magnitude
    if padj < 0.05 and abs(lfc) >= 1.5:
        lights.append(TrafficLight(
            criterion="Effect size",
            state="green",
            label=f"{lfc:+.2f} log2FC",
            explanation=f"Large pooled transcriptional change ({lfc:+.2f} log2FC, padj {padj:.2e}).",
            source="expression_meta",
            evidence_ids=eids,
        ))
    elif padj < 0.05 and abs(lfc) >= 0.5:
        lights.append(TrafficLight(
            criterion="Effect size",
            state="amber",
            label=f"{lfc:+.2f} log2FC",
            explanation=f"Moderate pooled transcriptional change ({lfc:+.2f} log2FC, padj {padj:.2e}).",
            source="expression_meta",
            evidence_ids=eids,
        ))
    else:
        lights.append(TrafficLight(
            criterion="Effect size",
            state="red",
            label=f"{lfc:+.2f} log2FC",
            explanation=f"Small or non-significant pooled change ({lfc:+.2f} log2FC, padj {padj:.2e}).",
            source="expression_meta",
            evidence_ids=eids,
        ))

    # 3. Germline genetics (Open Targets or optional MR)
    mr_rec = (optional_records.get("mr_results") or {}).get(g)
    ot_gen = row.get("ot_genetic")
    if mr_rec:
        mr_p = float(mr_rec.get("padj", 1.0))
        lights.append(TrafficLight(
            criterion="Genetics / MR",
            state="green" if mr_p < 0.05 else "amber",
            label=f"MR q={mr_p:.2g}",
            explanation=f"Reviewed MR connector ({mr_rec.get('study')}): effect={mr_rec.get('effect_value')}, q={mr_p:.2g}.",
            source="mr_results",
        ))
    elif ot_gen is not None and float(ot_gen) >= 0.30:
        lights.append(TrafficLight(
            criterion="Genetics (OT)",
            state="green",
            label=f"OT {float(ot_gen):.2f}",
            explanation=f"Open Targets germline genetic association score {float(ot_gen):.3f} (not causal MR).",
            source="open_targets_association",
        ))
    elif ot_gen is not None and float(ot_gen) > 0.0:
        lights.append(TrafficLight(
            criterion="Genetics (OT)",
            state="amber",
            label=f"OT {float(ot_gen):.2f}",
            explanation=f"Modest Open Targets genetic association score {float(ot_gen):.3f} (not causal MR).",
            source="open_targets_association",
        ))
    else:
        lights.append(TrafficLight(
            criterion="Genetics / MR",
            state="grey",
            label="Not measured",
            explanation="No germline genetic association score in Open Targets and no MR connector configured.",
            source="Data Coverage",
        ))

    # 4. Tractability (SM / AB / PROTAC)
    if ot_profile and ot_profile.get("tractability"):
        tr = ot_profile["tractability"]
        sm_s = tr["small_molecule"]["status"]
        ab_s = tr["antibody"]["status"]
        pr_s = tr["protac"]["status"]
        if tr.get("has_any_clinical_precedence"):
            lights.append(TrafficLight(
                criterion="Tractability",
                state="green",
                label="Clinical precedent",
                explanation=f"Clinical precedence recorded in Open Targets (SM={sm_s}, AB={ab_s}, PROTAC={pr_s}).",
                source="open_targets_tract",
            ))
        elif tr.get("has_predicted_without_ligand_history"):
            lights.append(TrafficLight(
                criterion="Tractability",
                state="green",
                label="Predicted SM/AB",
                explanation=f"Structural/localization tractability predicted (SM={sm_s}, AB={ab_s}, PROTAC={pr_s}).",
                source="open_targets_tract",
            ))
        elif tr.get("has_ligand_history"):
            lights.append(TrafficLight(
                criterion="Tractability",
                state="amber",
                label="Ligand history",
                explanation=f"Small-molecule ligand history only (SM={sm_s}, AB={ab_s}, PROTAC={pr_s}).",
                source="open_targets_tract",
            ))
        else:
            lights.append(TrafficLight(
                criterion="Tractability",
                state="grey",
                label="Not reported",
                explanation="No positive SM, AB, or PROTAC tractability bucket reported in Open Targets.",
                source="open_targets_tract",
            ))
    else:
        lights.append(TrafficLight(
            criterion="Tractability",
            state="grey",
            label="Not measured",
            explanation="Target-level Open Targets tractability was not fetched for this gene.",
            source="Data Coverage",
        ))

    # 5. Public safety annotations (LOEUF + safety liabilities)
    if ot_profile and ot_profile.get("safety"):
        sf = ot_profile["safety"]
        loeuf = sf.get("gnomad_loeuf")
        n_liab = int(sf.get("safety_liabilities_count") or 0)
        if loeuf is None and n_liab == 0:
            lights.append(TrafficLight(
                criterion="Safety",
                state="grey",
                label="No records",
                explanation="No gnomAD LOEUF or Open Targets safety liabilities recorded (absence of records is NOT proof of safety).",
                source="target_safety",
            ))
        else:
            flags = int(bool(sf.get("strongly_constrained"))) + int(n_liab > 0)
            if flags >= 2:
                st, lbl = "red", f"2 flags (LOEUF {loeuf}, {n_liab} ev)"
            elif flags == 1:
                st = "amber"
                lbl = f"LOEUF {loeuf}" if sf.get("strongly_constrained") else f"{n_liab} safety event(s)"
            else:
                st, lbl = "green", f"LOEUF {loeuf}, 0 events"
            lights.append(TrafficLight(
                criterion="Safety",
                state=st,  # type: ignore[arg-type]
                label=lbl,
                explanation=(
                    f"gnomAD LOEUF={loeuf}, Open Targets safety events={n_liab}. "
                    "Constraint reflects germline LoF intolerance, not direct clinical toxicity."
                ),
                source="target_safety",
            ))
    else:
        lights.append(TrafficLight(
            criterion="Safety",
            state="grey",
            label="Not measured",
            explanation="Public safety annotations not queried for this gene.",
            source="Data Coverage",
        ))

    # 6. Single-cell specificity (2-of-2 green, 1-atlas/1-of-2 amber; grey when unavailable)
    sc_rec = (optional_records.get("sc_summary") or {}).get(g)
    if sc_rec:
        sh = float(sc_rec.get("dominant_share", 0.0))
        lin = str(sc_rec.get("dominant_lineage", "unknown"))
        n_tested = int(sc_rec.get("atlases_tested") or 1)
        n_agree = int(sc_rec.get("atlases_agree") or 1)
        rep_tag = f"{n_agree}/{n_tested} atlases" if n_tested >= 2 else "1 atlas"
        if n_tested >= 2 and n_agree >= 2 and sh >= 0.40:
            sc_state = "green"
        else:
            sc_state = "amber"
        lights.append(TrafficLight(
            criterion="Single-cell",
            state=sc_state,  # type: ignore[arg-type]
            label=f"{lin} ({sh:.0%}, {rep_tag})",
            explanation=(
                f"Reviewed sc_summary ({sc_rec.get('study')}): {lin} accounts for {sh:.0%} share "
                f"({rep_tag}; green requires 2/2 atlas replication and >=40% share, single-atlas capped at amber)."
            ),
            source="sc_summary",
        ))
        # 6b. Bulk composition adjustment verdict (intrinsic vs partly_composition vs composition)
        comp_v = str(sc_rec.get("composition_verdict") or "").strip().lower()
        if comp_v:
            ret = sc_rec.get("composition_retained")
            ret_str = f" ({float(ret):.0%} retained)" if ret is not None else ""
            if comp_v == "intrinsic":
                c_state, c_lbl = "green", f"Intrinsic{ret_str}"
            elif comp_v == "partly_composition":
                c_state, c_lbl = "amber", f"Partly composition{ret_str}"
            else:
                c_state, c_lbl = "red", f"Composition influx{ret_str}"
            lights.append(TrafficLight(
                criterion="Composition",
                state=c_state,  # type: ignore[arg-type]
                label=c_lbl,
                explanation=(
                    f"Bulk composition adjustment ({sc_rec.get('study')} markers): verdict={comp_v}{ret_str}. "
                    "Separates intrinsic tissue expression shifts from immune-infiltrate abundance."
                ),
                source="composition_effect",
            ))
    else:
        lights.append(TrafficLight(
            criterion="Single-cell",
            state="grey",
            label="Not measured",
            explanation="No open reviewed sc_summary.parquet connector active for this atlas.",
            source="Data Coverage",
        ))

    # 7. Proteomics (explicit grey unless proteomics_de connector loaded; OA/disease control capped at amber)
    pr_rec = (optional_records.get("proteomics_de") or {}).get(g)
    if pr_rec:
        peff = float(pr_rec.get("effect_value", 0.0))
        same_dir = (peff * lfc) > 0
        contrast_str = str(pr_rec.get("contrast") or "").lower()
        ctrl_type = str(pr_rec.get("control_type") or "").lower()
        is_disease_ctrl = (
            ctrl_type == "disease_control"
            or "vs_oa" in contrast_str
            or "osteoarthritis" in contrast_str
        )
        if not same_dir:
            pr_state = "red"
        elif is_disease_ctrl:
            pr_state = "amber"
        else:
            pr_state = "green"
        caveat_note = (
            " Capped at amber because comparator is a disease control (OA), not healthy synovium."
            if is_disease_ctrl else ""
        )
        lights.append(TrafficLight(
            criterion="Proteomics",
            state=pr_state,  # type: ignore[arg-type]
            label=f"{peff:+.2f} {pr_rec.get('effect_unit', '')}" + (" [OA ctrl]" if is_disease_ctrl else ""),
            explanation=(
                f"Reviewed proteomics_de ({pr_rec.get('study')}, {pr_rec.get('contrast')}): "
                f"{peff:+.2f} ({'agrees' if same_dir else 'contradicts'} RNA).{caveat_note}"
            ),
            source="proteomics_de",
        ))
    else:
        lights.append(TrafficLight(
            criterion="Proteomics",
            state="grey",
            label="Not measured",
            explanation="No reviewed proteomics_de.parquet connector active for this atlas.",
            source="Data Coverage",
        ))

    # 8. Human specialist review status (explicit blue when pending)
    lights.append(TrafficLight(
        criterion="Human review",
        state="green" if reviewed else "blue",
        label="Reviewed" if reviewed else "Pending review",
        explanation=(
            "Reviewed by a domain specialist."
            if reviewed else "Automated synthesis; independent specialist review is pending."
        ),
        source="Editorial status",
    ))

    return [l.model_dump() for l in lights]
