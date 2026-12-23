"""Phase C.2: DART-inspired cell-type-resolved perturbation directionality and compartment fidelity (deterministic, no LLM).

Inspired by LungChat's DART module (Rajdeo et al. 2026) and Medea's cell-context evaluation (Sui et al. 2026):
1. Combines disease expression direction (`expression_meta`, `composition_effect`), dominant cell compartment
   (`sc_summary`, `sc_replication_4atlas`), expected therapeutic direction (antagonist/inhibitor for disease-up;
   agonist/stabilizer for disease-down), and off-target safety signals (`target_safety`, `mendelian_disease`,
   non-target compartment breadth).
2. Retrospectively anchors directional concordance against approved UC therapies with known drug mechanisms.
3. Audits compartment fidelity of statements in `runs/2026-11-28/findings.json` against `sc_summary`.
"""
from __future__ import annotations

import json
import re
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .evaluate import clinical_targets
from .paths import GRAPH_DB, ROOT, RUNS

EVALS = ROOT / "evals"

# Known pharmacological mechanisms of action for approved UC drug targets (for retrospective DART anchoring).
APPROVED_UC_MOA: dict[str, str] = {
    "TNF": "inhibitor",
    "IL12B": "inhibitor",
    "IL23A": "inhibitor",
    "ITGA4": "inhibitor",
    "ITGB7": "inhibitor",
    "JAK1": "inhibitor",
    "JAK2": "inhibitor",
    "JAK3": "inhibitor",
    "TYK2": "inhibitor",
    "S1PR1": "modulator_inhibitor",
    "S1PR4": "modulator_inhibitor",
    "S1PR5": "modulator_inhibitor",
    "PTGS1": "inhibitor",
    "PTGS2": "inhibitor",
    "ALOX5": "inhibitor",
    "PPAT": "inhibitor",
    "NR3C1": "agonist",
    "PPARG": "agonist",
    "MC2R": "agonist",
}

COMPARTMENT_PATTERNS: dict[str, re.Pattern] = {
    "epithelial": re.compile(r"\b(epithelial|epithelium|colonocyte|goblet|enterocyte|crypt)\b", re.I),
    "stromal": re.compile(r"\b(fibroblast|stromal|myofibroblast|mesenchymal|pericyte)\b", re.I),
    "myeloid": re.compile(r"\b(myeloid|macrophage|monocyte|neutrophil|dendritic|granulocyte|mast)\b", re.I),
    "lymphoid": re.compile(r"\b(lymphoid|t[\s-]?cell|b[\s-]?cell|plasma\s+cell|th17|treg|nk\s+cell)\b", re.I),
    "endothelial": re.compile(r"\b(endothelial|vascular|capillary)\b", re.I),
}


def normalize_compartment(raw: str | None) -> str:
    if not raw:
        return "unknown"
    s = raw.strip().lower()
    if any(k in s for k in ("epi", "colonocyte", "goblet")):
        return "epithelial"
    if any(k in s for k in ("fibro", "strom", "mesench", "glial", "smooth")):
        return "stromal"
    if any(k in s for k in ("myel", "macro", "mono", "neutro", "mast", "dc", "dendrit")):
        return "myeloid"
    if any(k in s for k in ("lymph", "plasma", "t_cell", "b_cell", "t/nk", "immune")):
        return "lymphoid"
    if "endoth" in s:
        return "endothelial"
    return s


def score_gene_dart(
    *,
    gene: str,
    meta_log2fc: float | None,
    meta_padj: float | None,
    retained_fraction: float | None,
    composition_verdict: str | None,
    dominant_lineage: str | None,
    dominant_lineage_share: float | None,
    n_atlases_agree: int | None,
    strongly_constrained: bool = False,
    has_mendelian_lof: bool = False,
    n_safety_events: int = 0,
) -> dict[str, Any]:
    """Compute transparent DART-inspired cell-type directionality and off-target safety score for one gene."""
    sig = isinstance(meta_padj, (int, float)) and meta_padj < 0.05
    if isinstance(meta_log2fc, (int, float)) and meta_log2fc != 0:
        disease_dir = "up" if meta_log2fc > 0 else "down"
        expected_moa = "inhibitor" if meta_log2fc > 0 else "agonist"
    else:
        disease_dir = "neutral"
        expected_moa = "unclear"

    comp = normalize_compartment(dominant_lineage)
    share = float(dominant_lineage_share) if isinstance(dominant_lineage_share, (int, float)) else 0.0
    non_target_share = round(max(0.0, 1.0 - share), 4) if share > 0 else None

    # Transparent, bounded [0, 1] components (hypothesis score only, not experimental pharmacology)
    dir_strength = min(1.0, abs(float(meta_log2fc or 0.0)) / 3.0) if sig else 0.0
    specificity = max(0.0, min(1.0, share))
    intrinsic = max(0.0, min(1.0, float(retained_fraction))) if isinstance(retained_fraction, (int, float)) else 0.5
    off_target_alerts: list[str] = []
    penalty = 0.0
    if strongly_constrained:
        off_target_alerts.append("genetic_constraint_loeuf")
        penalty += 0.25
    if has_mendelian_lof:
        off_target_alerts.append("mendelian_lof_phenotype")
        penalty += 0.25
    if n_safety_events > 0:
        off_target_alerts.append(f"known_safety_events({n_safety_events})")
        penalty += 0.20
    if non_target_share is not None and non_target_share >= 0.50:
        off_target_alerts.append(f"broad_non_target_expression({non_target_share:.0%})")
        penalty += 0.15

    raw_score = 0.40 * dir_strength + 0.35 * specificity + 0.25 * intrinsic - penalty
    dart_score = round(max(0.0, min(1.0, raw_score)), 4)

    return {
        "gene": gene,
        "disease_direction": disease_dir,
        "significant_de": sig,
        "meta_log2fc": round(float(meta_log2fc), 4) if isinstance(meta_log2fc, (int, float)) else None,
        "meta_padj": meta_padj,
        "expected_therapeutic_moa": expected_moa,
        "dominant_compartment": comp,
        "dominant_lineage_raw": dominant_lineage,
        "dominant_lineage_share": round(share, 4) if share > 0 else None,
        "non_target_share": non_target_share,
        "sc_atlases_agree": n_atlases_agree,
        "composition_verdict": composition_verdict,
        "retained_fraction": round(float(retained_fraction), 4) if isinstance(retained_fraction, (int, float)) else None,
        "off_target_alerts": off_target_alerts,
        "dart_score": dart_score,
    }


def evaluate_moa_concordance(gene_scores: dict[str, dict[str, Any]], moa_map: dict[str, str]) -> dict[str, Any]:
    """Check retrospective directional concordance against approved therapies with known MoA."""
    rows: list[dict[str, Any]] = []
    concordant = 0
    evaluated = 0
    for gene, known_moa in sorted(moa_map.items()):
        rec = gene_scores.get(gene)
        if not rec or rec["meta_log2fc"] is None:
            rows.append({"gene": gene, "known_moa": known_moa, "status": "missing_expression_meta"})
            continue
        evaluated += 1
        expected = rec["expected_therapeutic_moa"]
        is_inhib = known_moa in ("inhibitor", "modulator_inhibitor")
        match = (is_inhib and expected == "inhibitor") or (known_moa == "agonist" and expected == "agonist")
        if match:
            concordant += 1
        rows.append({
            "gene": gene,
            "known_moa": known_moa,
            "disease_direction": rec["disease_direction"],
            "meta_log2fc": rec["meta_log2fc"],
            "significant_de": rec["significant_de"],
            "dominant_compartment": rec["dominant_compartment"],
            "dominant_lineage_share": rec["dominant_lineage_share"],
            "off_target_alerts": rec["off_target_alerts"],
            "dart_score": rec["dart_score"],
            "directionally_concordant": match,
        })
    return {
        "n_approved_with_moa": len(moa_map),
        "n_evaluated": evaluated,
        "n_concordant": concordant,
        "concordance_rate": round(concordant / evaluated, 4) if evaluated else None,
        "targets": rows,
    }


def audit_compartment_fidelity(findings_path: Path, gene_scores: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Audit whether compartment mentions for nominated targets match sc_summary dominant compartment."""
    if not findings_path.exists():
        return {"error": f"Findings file not found: {findings_path}"}
    data = json.loads(findings_path.read_text(encoding="utf-8"))
    checked: list[dict[str, Any]] = []
    concordant = 0

    for t in data.get("targets") or []:
        gene = str(t.get("gene") or "").upper()
        text = str(t.get("rationale") or "")
        if not gene or gene not in gene_scores:
            continue
        mentioned = [comp for comp, pat in COMPARTMENT_PATTERNS.items() if pat.search(text)]
        if not mentioned:
            continue
        dom = gene_scores[gene]["dominant_compartment"]
        match = dom in mentioned
        if match:
            concordant += 1
        checked.append({
            "gene": gene,
            "list": t.get("list"),
            "mentioned_compartments": mentioned,
            "atlas_dominant_compartment": dom,
            "atlas_dominant_share": gene_scores[gene]["dominant_lineage_share"],
            "compartment_concordant": match,
        })
    return {
        "findings_file": str(findings_path.name),
        "targets_with_compartment_mention": len(checked),
        "concordant_count": concordant,
        "compartment_fidelity_rate": round(concordant / len(checked), 4) if checked else None,
        "details": checked,
    }


def run_dart_analysis(*, kg_path: Path = GRAPH_DB, write: bool = False) -> dict[str, Any]:
    """Run DART-inspired cell-type directionality & compartment fidelity analysis strictly read-only."""
    conn = sqlite3.connect(f"file:{Path(kg_path).as_posix()}?mode=ro", uri=True)
    conn.execute("PRAGMA query_only = ON")

    def load_by_gene(ev_type: str) -> dict[str, dict[str, Any]]:
        out: dict[str, dict[str, Any]] = {}
        for (raw,) in conn.execute("SELECT props FROM evidence WHERE type = ?", (ev_type,)):
            p = json.loads(raw)
            g = str(p.get("gene") or "").upper()
            if g:
                out[g] = p
        return out

    meta_map = load_by_gene("expression_meta")
    comp_map = load_by_gene("composition_effect")
    sc_map = load_by_gene("sc_summary")
    sc4_map = load_by_gene("sc_replication_4atlas")
    safety_map = load_by_gene("target_safety")
    mend_map = load_by_gene("mendelian_disease")
    conn.close()

    all_genes = sorted(set(meta_map) & set(sc_map))
    gene_scores: dict[str, dict[str, Any]] = {}
    compartment_counts: dict[str, int] = {}

    for g in all_genes:
        m = meta_map[g]
        c = comp_map.get(g, {})
        s = sc_map[g]
        s4 = sc4_map.get(g, {})
        saf = safety_map.get(g, {})
        mend = mend_map.get(g, {})

        # Count how many of the 4 single-cell atlases agree on dominant compartment
        dom_norm = normalize_compartment(s.get("dominant_lineage"))
        agree = None
        if s4:
            vals = [s4.get(k) for k in ("lineage_smillie", "lineage_garrido", "lineage_gubatan", "lineage_gse282122") if s4.get(k)]
            if vals:
                agree = sum(normalize_compartment(str(v)) == dom_norm for v in vals)

        saf_events = saf.get("known_safety_events")
        n_saf = len(saf_events) if isinstance(saf_events, list) else (1 if saf_events else 0)

        rec = score_gene_dart(
            gene=g,
            meta_log2fc=m.get("log2fc"),
            meta_padj=m.get("padj"),
            retained_fraction=c.get("retained_fraction"),
            composition_verdict=c.get("verdict"),
            dominant_lineage=s.get("dominant_lineage"),
            dominant_lineage_share=s.get("dominant_lineage_share"),
            n_atlases_agree=agree,
            strongly_constrained=bool(saf.get("strongly_constrained")),
            has_mendelian_lof=bool(mend.get("loss_of_function_disease")),
            n_safety_events=n_saf,
        )
        gene_scores[g] = rec
        compartment_counts[rec["dominant_compartment"]] = compartment_counts.get(rec["dominant_compartment"], 0) + 1

    approved_anchor = evaluate_moa_concordance(gene_scores, APPROVED_UC_MOA)

    # Evaluate final 2026-11-28 16 nominated targets
    f28_path = RUNS / "2026-11-28" / "findings.json"
    fidelity = audit_compartment_fidelity(f28_path, gene_scores)
    nominated_dart = []
    if f28_path.exists():
        f28 = json.loads(f28_path.read_text(encoding="utf-8"))
        for t in f28.get("targets") or []:
            g = str(t.get("gene") or "").upper()
            if g in gene_scores:
                nominated_dart.append({"list": t.get("list"), **gene_scores[g]})

    top_dart = sorted(gene_scores.values(), key=lambda x: (-x["dart_score"], x["gene"]))[:20]

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "method": "dart_celltype_directionality_v1 (retrospective computational score; no wet-lab pharmacology)",
        "genes_scored": len(gene_scores),
        "compartment_distribution": dict(sorted(compartment_counts.items(), key=lambda kv: -kv[1])),
        "approved_uc_anchor": approved_anchor,
        "compartment_fidelity_2026_11_28": fidelity,
        "nominated_2026_11_28_dart": nominated_dart,
        "top_20_dart_genes": top_dart,
    }

    if write:
        EVALS.mkdir(parents=True, exist_ok=True)
        (EVALS / "dart_celltype.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        (ROOT / "docs" / "dart-celltype-analysis.md").write_text(render_dart_markdown(payload), encoding="utf-8")
    return payload


def render_dart_markdown(payload: dict[str, Any]) -> str:
    anc = payload["approved_uc_anchor"]
    fid = payload["compartment_fidelity_2026_11_28"]
    lines = [
        "# DART-Inspired Cell-Type Directionality & Compartment Fidelity Analysis",
        "",
        f"- **Generated (UTC):** `{payload['generated_utc']}`",
        f"- **Genes scored (`expression_meta` ∩ `sc_summary`):** `{payload['genes_scored']:,}`",
        f"- **Retrospective approved-UC MoA directional concordance:** `{anc['n_concordant']}/{anc['n_evaluated']}` ({(anc['concordance_rate'] or 0):.1%})",
        f"- **2026-11-28 target rationale compartment fidelity:** `{fid.get('concordant_count')}/{fid.get('targets_with_compartment_mention')}` ({(fid.get('compartment_fidelity_rate') or 0):.1%})",
        "- **Scope limit:** Retrospective computational hypothesis score combining bulk meta-DE, composition adjustment, single-cell attribution, and human safety annotations. Does not measure pharmacological perturbation in vitro or in patients.",
        "",
        "## 1. Retrospective Anchor on Approved UC Therapies",
        "",
        "| Gene | Known MoA | Disease dir | Meta log2FC | Dominant compartment | Share | Off-target alerts | DART score | Concordant |",
        "|---|---|---|---:|---|---:|---|---:|---|",
    ]
    for r in anc["targets"]:
        if r.get("status") == "missing_expression_meta":
            lines.append(f"| `{r['gene']}` | {r['known_moa']} | missing | — | — | — | — | — | n/a |")
            continue
        sh = f"{r['dominant_lineage_share']:.0%}" if r.get("dominant_lineage_share") is not None else "n/a"
        alerts = ", ".join(r.get("off_target_alerts") or []) or "none"
        lines.append(
            f"| `{r['gene']}` | {r['known_moa']} | {r['disease_direction']} | {r['meta_log2fc']:+.2f} | "
            f"{r['dominant_compartment']} | {sh} | {alerts} | {r['dart_score']:.3f} | "
            f"{'YES' if r['directionally_concordant'] else 'NO'} |"
        )

    lines += [
        "",
        "## 2. 2026-11-28 Nominated Targets — DART Directionality & Off-Target Profile",
        "",
        "| List | Gene | Disease dir | Expected MoA | Dominant compartment | Share | Retained frac | Off-target alerts | DART score |",
        "|---|---|---|---|---|---:|---:|---|---:|",
    ]
    for r in payload["nominated_2026_11_28_dart"]:
        sh = f"{r['dominant_lineage_share']:.0%}" if r.get("dominant_lineage_share") is not None else "n/a"
        rf = f"{r['retained_fraction']:.0%}" if r.get("retained_fraction") is not None else "n/a"
        alerts = ", ".join(r.get("off_target_alerts") or []) or "none"
        lines.append(
            f"| `{r['list']}` | `{r['gene']}` | {r['disease_direction']} | {r['expected_therapeutic_moa']} | "
            f"{r['dominant_compartment']} | {sh} | {rf} | {alerts} | {r['dart_score']:.3f} |"
        )

    lines += [
        "",
        "## 3. Compartment Fidelity Audit (`runs/2026-11-28/findings.json`)",
        "",
        "| Gene | List | Mentioned compartments | Atlas dominant compartment | Share | Match |",
        "|---|---|---|---|---:|---|",
    ]
    for d in fid.get("details") or []:
        sh = f"{d['atlas_dominant_share']:.0%}" if d.get("atlas_dominant_share") is not None else "n/a"
        lines.append(
            f"| `{d['gene']}` | `{d['list']}` | {', '.join(d['mentioned_compartments'])} | "
            f"{d['atlas_dominant_compartment']} | {sh} | {'YES' if d['compartment_concordant'] else 'NO'} |"
        )
    lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    out = run_dart_analysis(write=True)
    print(json.dumps({
        "genes_scored": out["genes_scored"],
        "approved_concordance": out["approved_uc_anchor"]["concordance_rate"],
        "compartment_fidelity": out["compartment_fidelity_2026_11_28"].get("compartment_fidelity_rate"),
    }, indent=2))
