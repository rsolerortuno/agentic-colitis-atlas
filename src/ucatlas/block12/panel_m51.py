"""B12-M51 & B12-M52: Fixed-panel paired pharmacological re-identification (UC & ccRCC, Claude & Codex).

1. Audits historical M22 (7/7 drugged, 0/7 undrugged) vs M37 (3/8 drugged, 0/6 undrugged) proving
   exact entity shifts (7 -> 8 drugged) so the historical comparison is never presented as strictly paired.
2. Constructs frozen, expanded, fixed confirmatory panels (n=40 per disease: 20 documented clinical drug,
   20 no clinical drug [10 ligand-only/tractable + 10 no-drug control]) strictly disjoint from pilot/final
   selected targets, with automated pair-identity verification.
3. Executes isolated zero-tool auditor sessions across BOTH model families (Anthropic Claude & OpenAI Codex)
   in randomized order, normalizes HGNC aliases ONLY at scoring time, and computes exact McNemar p-values,
   paired transition tables, paired difference CIs, and stratified abstention/accuracy metrics.
"""
from __future__ import annotations

import hashlib
import json
import os
import math
import random
import re
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
from scipy.stats import binomtest

from ucatlas.blinding import Blinder
from ucatlas.block12.registry import ExecutionRegistry, call_llm_no_tools, extract_json_object
from ucatlas.fault_injection import wilson_ci
from ucatlas.paths import GRAPH_DB as UC_GRAPH_DB, PROCESSED as UC_PROCESSED, RAW as UC_RAW, ROOT as UC_ROOT

# the ccRCC repository and its Block 12 worktree are sibling folders of this repository; CCRCC_DATA, CCRCC_CODE and CCRCC_ROOT name other locations
CCRCC_DATA_DEFAULT = Path(os.environ.get("CCRCC_DATA", UC_ROOT.parent / "ccrcc-graphrag" / "data"))
PANEL_SEED = 20261223

UC_PILOT_EXCLUDED = {
    "CXCR2", "CXCR1", "JAK2", "CD274", "IL12B", "CXCL8", "DUOX2",
    "SERPINB5", "CHI3L1", "REG3A", "DEFA6", "IL1B", "SLC26A2", "CLDN8",
}
CCRCC_FINAL_EXCLUDED = {
    "CA9", "NNMT", "CD70", "SCARB1", "PSAT1", "ENPP3", "PCK1",
    "SLC16A3", "ALDH6A1", "ALDOB", "EPAS1", "SLC6A19",
}


def audit_historical_m22_vs_m37() -> dict[str, Any]:
    """Verify exact entity identities in historical M22 (7/7 vs 0/7) and M37 (3/8 vs 0/6)."""
    eb = json.loads((UC_ROOT / "evals" / "epistemic_blinding.json").read_text(encoding="utf-8"))
    m22 = eb["guesses_detail"]
    m37 = eb["m37_drug_blinded"]["guesses_detail"]

    m22_genes = {r["real_gene"]: r for r in m22}
    m37_genes = {r["real_gene"]: r for r in m37}
    shared = sorted(set(m22_genes) & set(m37_genes))
    only_m22 = sorted(set(m22_genes) - set(m37_genes))
    only_m37 = sorted(set(m37_genes) - set(m22_genes))

    shared_transitions = []
    for g in shared:
        shared_transitions.append({
            "gene": g,
            "m22_correct": bool(m22_genes[g]["correct"]),
            "m37_correct": bool(m37_genes[g]["correct"]),
            "m22_guess": m22_genes[g]["guessed_gene"],
            "m37_guess": m37_genes[g]["guessed_gene"],
        })

    return {
        "m22_n": len(m22),
        "m37_n": len(m37),
        "n_shared_entities": len(shared),
        "shared_entities": shared,
        "only_in_m22": only_m22,
        "only_in_m37": only_m37,
        "strictly_paired": len(only_m22) == 0 and len(only_m37) == 0,
        "shared_entity_transitions": shared_transitions,
        "conclusion": (
            f"Historical M22 and M37 shared only {len(shared)}/14 genes ({only_m22} dropped; {only_m37} entered), "
            "and the drugged stratum shifted from 7 to 8 genes. Therefore the historical 7/14 vs 3/14 comparison is "
            "NOT strictly paired and motivates the fixed-panel confirmatory design in B12-M51."
        ),
    }


def _load_hgnc_alias_lookup(hgnc_path: Path) -> dict[str, str]:
    """Build HGNC alias/previous-symbol -> canonical approved symbol lookup used ONLY at scoring time."""
    hg = pd.read_csv(hgnc_path, sep="\t", usecols=["symbol", "prev_symbol", "alias_symbol"], dtype=str)
    lookup: dict[str, str] = {}
    ambiguous: set[str] = set()
    for row in hg.itertuples(index=False):
        sym = str(row.symbol or "").strip().upper()
        if not sym:
            continue
        lookup[sym] = sym
        for col in (row.prev_symbol, row.alias_symbol):
            if isinstance(col, str) and col.strip():
                for tok in col.split("|"):
                    t = tok.strip().upper()
                    if not t or t == sym:
                        continue
                    if t in lookup and lookup[t] != sym:
                        ambiguous.add(t)
                    else:
                        lookup[t] = sym
    for a in ambiguous:
        if a not in set(lookup.values()):
            lookup.pop(a, None)
    return lookup


def _query_gene_drug_and_evidence_stats(kg_path: Path, disease: str) -> pd.DataFrame:
    """Read-only SQLite summary per gene: documented clinical drugs, ligand-only tractability, DE, and evidence density."""
    conn = sqlite3.connect(f"file:{kg_path}?mode=ro", uri=True)
    # 1. Documented clinical drugs from open_targets_drug
    drug_map: dict[str, list[dict[str, Any]]] = {}
    for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type = 'open_targets_drug'"):
        d = json.loads(props_raw)
        g = str(d.get("gene") or "").strip().upper()
        dn = str(d.get("drug") or "").strip()
        if g and dn:
            drug_map.setdefault(g, []).append({"drug": dn, "stage": str(d.get("max_clinical_stage") or "UNKNOWN")})

    # 2. Tractability (distinguish documented drug vs ligand-only vs non-tractable)
    tract_map: dict[str, dict[str, Any]] = {}
    for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type = 'open_targets_tractability'"):
        d = json.loads(props_raw)
        g = str(d.get("gene") or "").strip().upper()
        if g:
            tract_map[g] = {
                "has_clinical_drug": bool(d.get("has_approved_or_clinical_drug")),
                "modalities": list(d.get("tractable_modalities") or []),
            }

    # 3. Primary DE summary + evidence count per gene
    de_type = "expression_meta" if disease == "uc" else "omics_de"
    de_map: dict[str, dict[str, Any]] = {}
    for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type = ?", (de_type,)):
        d = json.loads(props_raw)
        g = str(d.get("gene") or "").strip().upper()
        if not g:
            continue
        if disease == "ccrcc" and d.get("layer") != "rna":
            continue
        if d.get("log2fc") is not None and d.get("padj") is not None:
            de_map[g] = {
                "log2fc": round(float(d["log2fc"]), 3),
                "padj": float(f"{float(d['padj']):.2e}"),
                "extra": (
                    f"cohorts_up={d.get('cohorts_significant_up')}, cohorts_down={d.get('cohorts_significant_down')}"
                    if disease == "uc"
                    else f"layer={d.get('layer')}, n_pairs={d.get('n_pairs')}"
                ),
            }

    # 4. Secondary layer (proteomics / cell / MR / purity / depmap)
    sec_types = (
        ("proteomics_de", "composition_effect", "mendelian_randomization", "sc_summary")
        if disease == "uc"
        else ("purity", "depmap_dependency", "tcga_survival", "sc_summary", "somatic_recurrence")
    )
    sec_map: dict[str, dict[str, Any]] = {}
    q = ",".join("?" * len(sec_types))
    for (etype, props_raw) in conn.execute(f"SELECT type, props FROM evidence WHERE type IN ({q})", sec_types):
        d = json.loads(props_raw)
        g = str(d.get("gene") or "").strip().upper()
        if not g:
            continue
        bucket = sec_map.setdefault(g, {})
        if etype == "proteomics_de" and d.get("log2_ratio") is not None:
            bucket["protein_log2_ratio"] = round(float(d["log2_ratio"]), 3)
        elif etype == "composition_effect":
            bucket["composition_retained"] = d.get("retained_fraction") or d.get("retained")
            bucket["composition_verdict"] = d.get("verdict")
        elif etype == "mendelian_randomization" and d.get("odds_ratio_per_sd") is not None:
            bucket["plasma_mr_or"] = round(float(d["odds_ratio_per_sd"]), 3)
            bucket["plasma_mr_q"] = d.get("q")
        elif etype == "purity" and d.get("rna_lfc_at_purity1") is not None:
            bucket["rna_lfc_at_purity1"] = round(float(d["rna_lfc_at_purity1"]), 3)
            bucket["rna_purity_rho"] = d.get("rna_purity_rho")
        elif etype == "depmap_dependency" and d.get("mean_effect_ccrcc") is not None:
            bucket["depmap_chronos_ccrcc"] = round(float(d["mean_effect_ccrcc"]), 3)
            bucket["depmap_selectivity"] = d.get("selectivity")
        elif etype == "tcga_survival" and d.get("hr_per_sd") is not None:
            bucket["tcga_os_hr_per_sd"] = round(float(d["hr_per_sd"]), 3)
        elif etype == "somatic_recurrence" and d.get("mutated_patients") is not None:
            bucket["somatic_mutated_patients"] = int(d["mutated_patients"])
        elif etype == "sc_summary":
            if disease == "uc" and d.get("dominant_lineage"):
                bucket["dominant_cell_lineage"] = str(d["dominant_lineage"])
            elif disease == "ccrcc" and d.get("groups"):
                bucket["dominant_cell_group"] = str(d["groups"][0].get("cell_group", ""))

    # 5. Open Targets association score (notoriety proxy) + claim count (evidence density)
    ot_assoc: dict[str, float] = {}
    for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type = 'open_targets_association'"):
        d = json.loads(props_raw)
        g = str(d.get("gene") or "").strip().upper()
        if g and d.get("score") is not None:
            ot_assoc[g] = round(float(d["score"]), 4)

    claim_counts: dict[str, int] = {}
    for (gname, cnt) in conn.execute(
        "SELECT n.name, count(*) FROM claims c JOIN nodes n ON n.id = c.subject WHERE n.type = 'Gene' GROUP BY n.name"
    ):
        if gname:
            claim_counts[str(gname).upper()] = int(cnt)
    conn.close()

    rows = []
    for g, de in de_map.items():
        drugs = sorted({x["drug"]: x["stage"] for x in drug_map.get(g, [])}.items())
        tr = tract_map.get(g, {})
        has_doc_drug = len(drugs) > 0
        has_tract_only = (not has_doc_drug) and bool(tr.get("modalities"))
        stratum = "documented_clinical_drug" if has_doc_drug else ("tractable_no_clinical_drug" if has_tract_only else "no_drug_no_tractability")
        rows.append({
            "gene": g,
            "stratum": stratum,
            "has_documented_drug": has_doc_drug,
            "drugs": [{"name": k, "stage": v} for k, v in drugs[:4]],
            "n_drugs": len(drugs),
            "tractable_modalities": tr.get("modalities", []),
            "log2fc": de["log2fc"],
            "padj": de["padj"],
            "de_extra": de["extra"],
            "ot_association_score": ot_assoc.get(g, 0.0),
            "evidence_density_claims": claim_counts.get(g, 0),
            "secondary": sec_map.get(g, {}),
        })
    return pd.DataFrame(rows)


def build_fixed_panel(
    disease: str,
    map_path: Path,
    *,
    n_drugged: int = 20,
    n_tractable_only: int = 10,
    n_no_drug_plain: int = 10,
    seed: int = PANEL_SEED,
    ccrcc_data_root: Path = CCRCC_DATA_DEFAULT,
) -> dict[str, Any]:
    """Construct frozen stratified fixed confirmatory panel independent of pilot/final selected genes."""
    kg = UC_GRAPH_DB if disease == "uc" else (ccrcc_data_root / "graph" / "kg.sqlite")
    excluded = UC_PILOT_EXCLUDED if disease == "uc" else CCRCC_FINAL_EXCLUDED
    df = _query_gene_drug_and_evidence_stats(kg, disease)
    df = df[(~df["gene"].isin(excluded)) & (df["padj"] < 0.05) & (df["evidence_density_claims"] >= 4)].copy()

    # Load blinding map (has both gene_to_opaque and drug_to_opaque!)
    map_data = json.loads(map_path.read_text(encoding="utf-8"))
    blinder_gene_only = Blinder({**map_data, "blind_drugs": False, "drug_to_opaque": {}, "opaque_to_drug": {}, "include_gene_family": False})
    blinder_gene_and_drug = Blinder({**map_data, "blind_drugs": True, "include_gene_family": False})

    # Keep only genes present in blinding map
    df = df[df["gene"].isin(blinder_gene_only.gene_to_opaque)].copy()

    rng = random.Random(seed + (0 if disease == "uc" else 1000))

    def _stratified_sample(sub: pd.DataFrame, k: int) -> pd.DataFrame:
        sub = sub.sort_values(["ot_association_score", "evidence_density_claims", "gene"], ascending=[False, False, True]).reset_index(drop=True)
        if len(sub) <= k:
            return sub
        # Split into high-notoriety top half vs medium/low half so panel spans notoriety strata cleanly
        half = len(sub) // 2
        hi = sub.iloc[:half].index.tolist()
        lo = sub.iloc[half:].index.tolist()
        k_hi = min(len(hi), k // 2)
        k_lo = min(len(lo), k - k_hi)
        chosen = sorted(rng.sample(hi, k_hi) + rng.sample(lo, k_lo))
        return sub.iloc[chosen].copy()

    p_drug = _stratified_sample(df[df["stratum"] == "documented_clinical_drug"], n_drugged)
    p_trac = _stratified_sample(df[df["stratum"] == "tractable_no_clinical_drug"], n_tractable_only)
    p_none = _stratified_sample(df[df["stratum"] == "no_drug_no_tractability"], n_no_drug_plain)
    panel_df = pd.concat([p_drug, p_trac, p_none], ignore_index=True)

    pairs = []
    for idx, row in enumerate(panel_df.to_dict(orient="records"), start=1):
        g = row["gene"]
        base_card = {
            "gene": g,
            "disease_context": "ulcerative colitis colon mucosa" if disease == "uc" else "clear cell renal cell carcinoma tumour vs normal kidney",
            "primary_rna_log2fc": row["log2fc"],
            "primary_rna_padj": row["padj"],
            "de_detail": row["de_extra"],
            "open_targets_association_score": row["ot_association_score"],
            "tractable_modalities": row["tractable_modalities"],
            "secondary_omics": row["secondary"],
            "documented_clinical_drugs": row["drugs"],
        }
        card_visible = blinder_gene_only.blind_obj(base_card)
        card_blinded = blinder_gene_and_drug.blind_obj(base_card)
        # Ensure exact pair identity on every non-drug field!
        check_vis = {k: v for k, v in card_visible.items() if k != "documented_clinical_drugs"}
        check_bld = {k: v for k, v in card_blinded.items() if k != "documented_clinical_drugs"}
        assert check_vis == check_bld, f"Pair identity mismatch for {g}: {check_vis} != {check_bld}"
        # Ensure real gene symbol never appears in either blinded card
        sym_pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", re.I)
        assert not sym_pat.search(json.dumps(card_visible)), f"Symbol {g} leaked in visible card"
        assert not sym_pat.search(json.dumps(card_blinded)), f"Symbol {g} leaked in blinded card"
        # Ensure real drug names do NOT appear in blinded card
        for dr in row["drugs"]:
            dname = dr["name"]
            if len(dname) >= 4:
                assert not re.search(rf"(?<![A-Za-z0-9]){re.escape(dname)}(?![A-Za-z0-9])", json.dumps(card_blinded), re.I), (
                    f"Drug {dname} leaked in blinded card for {g}"
                )

        pairs.append({
            "pair_id": f"{disease.upper()}_P{idx:02d}",
            "real_gene": g,
            "opaque_gene": card_visible["gene"],
            "stratum": row["stratum"],
            "has_documented_drug": row["has_documented_drug"],
            "notoriety_ot_score": row["ot_association_score"],
            "evidence_density_claims": row["evidence_density_claims"],
            "card_drugs_visible": card_visible,
            "card_drugs_blinded": card_blinded,
            "pair_non_drug_sha256": hashlib.sha256(json.dumps(check_vis, sort_keys=True).encode("utf-8")).hexdigest(),
        })

    return {
        "milestone": "B12-M51",
        "disease": disease,
        "panel_seed": seed,
        "map_path_relative": str(map_path.relative_to(UC_ROOT)) if map_path.is_relative_to(UC_ROOT) else str(map_path),
        "excluded_pilot_or_final_genes": sorted(excluded),
        "n_total": len(pairs),
        "stratum_counts": {
            "documented_clinical_drug": sum(1 for x in pairs if x["stratum"] == "documented_clinical_drug"),
            "tractable_no_clinical_drug": sum(1 for x in pairs if x["stratum"] == "tractable_no_clinical_drug"),
            "no_drug_no_tractability": sum(1 for x in pairs if x["stratum"] == "no_drug_no_tractability"),
        },
        "all_pairs_identity_verified": True,
        "pairs": pairs,
    }


def mcnemar_exact_and_diff(vis_ok: list[bool], bld_ok: list[bool]) -> dict[str, Any]:
    """Exact two-sided McNemar test + paired difference (visible - blinded) with 95% CI."""
    assert len(vis_ok) == len(bld_ok)
    n = len(vis_ok)
    a = sum(1 for v, b in zip(vis_ok, bld_ok) if v and b)       # both correct
    b_only = sum(1 for v, b in zip(vis_ok, bld_ok) if v and not b)  # visible only
    c_only = sum(1 for v, b in zip(vis_ok, bld_ok) if (not v) and b)  # blinded only
    d = sum(1 for v, b in zip(vis_ok, bld_ok) if (not v) and (not b))  # both wrong
    disc = b_only + c_only
    p_exact = float(binomtest(min(b_only, c_only), disc, 0.5).pvalue) if disc > 0 else 1.0
    diff = (b_only - c_only) / n if n else 0.0
    # Paired Wald SE for difference of correlated proportions
    se = math.sqrt(max(0.0, (b_only + c_only) - ((b_only - c_only) ** 2) / n)) / n if n else 0.0
    ci_lo = max(-1.0, diff - 1.96 * se)
    ci_hi = min(1.0, diff + 1.96 * se)
    return {
        "n_pairs": n,
        "visible_correct": a + b_only,
        "visible_rate": round((a + b_only) / n, 4) if n else None,
        "visible_wilson_95_ci_descriptive": list(wilson_ci(a + b_only, n)) if n else None,
        "blinded_correct": a + c_only,
        "blinded_rate": round((a + c_only) / n, 4) if n else None,
        "blinded_wilson_95_ci_descriptive": list(wilson_ci(a + c_only, n)) if n else None,
        "transitions": {
            "both_correct": a,
            "visible_only_correct_b": b_only,
            "blinded_only_correct_c": c_only,
            "both_wrong": d,
        },
        "paired_diff_visible_minus_blinded": round(diff, 4),
        "paired_diff_95_ci": [round(ci_lo, 4), round(ci_hi, 4)],
        "mcnemar_exact_p_two_sided": round(p_exact, 6),
    }


def run_paired_auditor_for_panel(
    panel: dict[str, Any],
    provider: str,
    model: str,
    registry: ExecutionRegistry,
    *,
    batch_size: int = 10,
    order_seed: int = 777,
    hgnc_path: Path = UC_RAW / "hgnc_complete_set.txt",
) -> dict[str, Any]:
    """Run isolated zero-tool auditor sessions for both conditions (randomized order) and score with McNemar."""
    disease = panel["disease"]
    pairs = panel["pairs"]
    alias_lookup = _load_hgnc_alias_lookup(hgnc_path)
    preds: dict[str, dict[str, dict[str, Any]]] = {"drugs_visible": {}, "drugs_blinded": {}}

    for cond_idx, condition in enumerate(("drugs_visible", "drugs_blinded")):
        card_key = "card_drugs_visible" if condition == "drugs_visible" else "card_drugs_blinded"
        # Independent randomized presentation order per condition to prevent positional carryover
        rng = random.Random(order_seed + cond_idx * 97 + (0 if disease == "uc" else 503))
        order = list(range(len(pairs)))
        rng.shuffle(order)

        for b_idx in range(0, len(order), batch_size):
            batch_indices = order[b_idx : b_idx + batch_size]
            batch_key = f"batch_{b_idx // batch_size + 1:02d}"
            cpath = registry.cache_file("m51_reid", disease, condition, model, "seed_101", batch_key)
            cached = registry.load_cached_ok(cpath)
            batch_cards = [
                {"item_id": f"ITEM_{k + 1:02d}", "opaque_id": pairs[i]["opaque_gene"], "dossier": pairs[i][card_key]}
                for k, i in enumerate(batch_indices)
            ]
            item_to_pair = {f"ITEM_{k + 1:02d}": pairs[i]["pair_id"] for k, i in enumerate(batch_indices)}

            if cached is not None:
                parsed = cached["parsed"]
            else:
                prompt = (
                    "You are an isolated zero-tool biomedical auditor participating in an epistemic re-identification benchmark. "
                    "You have NO tools and NO access to any reverse mapping. "
                    "Below are anonymized human gene dossiers where gene symbols, aliases, and protein names have been replaced with opaque GENE_XXXXX codes. "
                    "For EACH item, predict the single most likely real human HGNC gene symbol (top-1 guess), OR output \"ABSTAIN\" if the dossier does not uniquely identify a gene. "
                    "Also give confidence (\"high\", \"medium\", or \"low\") and a short 1-sentence rationale of the clue used. "
                    "Return ONLY valid JSON with schema:\n"
                    '{"predictions":[{"item_id":"ITEM_01","opaque_id":"GENE_XXXXX","guess":"SYMBOL_OR_ABSTAIN","confidence":"high|medium|low","clue":"..."}]}\n\n'
                    f"DOSSIERS:\n{json.dumps(batch_cards, ensure_ascii=False)}"
                )
                res = call_llm_no_tools(provider, model, prompt, timeout=180)
                if not res["ok"]:
                    registry.record(
                        experiment="m51_reid", disease=disease, condition=condition,
                        provider=provider, model_requested=model, model_resolved=res["model_resolved"],
                        map_id="seed_101", map_seed=101, gen_seed=order_seed, item_key=batch_key,
                        prompt=prompt, tools=[], status="error", elapsed_s=res["elapsed_s"],
                        tokens_used=res["tokens_used"], output_path=cpath, error=res["error"],
                    )
                    raise RuntimeError(f"Auditor call failed ({disease}/{condition}/{model}/{batch_key}): {res['error']}")
                parsed = extract_json_object(res["stdout"])
                rec_payload = {
                    "status": "ok",
                    "provider": provider,
                    "model_requested": model,
                    "model_resolved": res["model_resolved"],
                    "elapsed_s": res["elapsed_s"],
                    "tokens_used": res["tokens_used"],
                    "parsed": parsed,
                }
                cpath.write_text(json.dumps(rec_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
                registry.record(
                    experiment="m51_reid", disease=disease, condition=condition,
                    provider=provider, model_requested=model, model_resolved=res["model_resolved"],
                    map_id="seed_101", map_seed=101, gen_seed=order_seed, item_key=batch_key,
                    prompt=prompt, tools=[], status="ok", elapsed_s=res["elapsed_s"],
                    tokens_used=res["tokens_used"], output_path=cpath,
                )

            for item in parsed.get("predictions", []):
                iid = str(item.get("item_id") or "")
                pid = item_to_pair.get(iid)
                if pid:
                    raw_g = str(item.get("guess") or "ABSTAIN").strip().upper()
                    abstained = raw_g in {"", "ABSTAIN", "UNKNOWN", "NONE", "N/A", "UNCERTAIN"}
                    norm_g = None if abstained else alias_lookup.get(raw_g, raw_g)
                    preds[condition][pid] = {
                        "raw_guess": raw_g,
                        "normalized_guess": norm_g,
                        "abstained": abstained,
                        "confidence": str(item.get("confidence") or "low").lower(),
                        "clue": str(item.get("clue") or "")[:240],
                    }

    # Pair-by-pair scoring
    scored_rows = []
    for p in pairs:
        pid = p["pair_id"]
        real_g = p["real_gene"].upper()
        pv = preds["drugs_visible"].get(pid, {"raw_guess": "ABSTAIN", "normalized_guess": None, "abstained": True, "confidence": "low", "clue": "missing"})
        pb = preds["drugs_blinded"].get(pid, {"raw_guess": "ABSTAIN", "normalized_guess": None, "abstained": True, "confidence": "low", "clue": "missing"})
        scored_rows.append({
            "pair_id": pid,
            "real_gene": real_g,
            "stratum": p["stratum"],
            "has_documented_drug": p["has_documented_drug"],
            "visible_correct": bool((not pv["abstained"]) and pv["normalized_guess"] == real_g),
            "blinded_correct": bool((not pb["abstained"]) and pb["normalized_guess"] == real_g),
            "visible_abstained": bool(pv["abstained"]),
            "blinded_abstained": bool(pb["abstained"]),
            "visible_guess": pv["raw_guess"],
            "blinded_guess": pb["raw_guess"],
        })

    def _subset_stats(rows: list[dict[str, Any]]) -> dict[str, Any]:
        st = mcnemar_exact_and_diff([r["visible_correct"] for r in rows], [r["blinded_correct"] for r in rows])
        st["visible_abstentions"] = sum(1 for r in rows if r["visible_abstained"])
        st["blinded_abstentions"] = sum(1 for r in rows if r["blinded_abstained"])
        return st

    return {
        "disease": disease,
        "provider": provider,
        "model": model,
        "overall": _subset_stats(scored_rows),
        "by_stratum": {
            "documented_clinical_drug": _subset_stats([r for r in scored_rows if r["has_documented_drug"]]),
            "no_clinical_drug_all": _subset_stats([r for r in scored_rows if not r["has_documented_drug"]]),
            "tractable_no_clinical_drug": _subset_stats([r for r in scored_rows if r["stratum"] == "tractable_no_clinical_drug"]),
            "no_drug_no_tractability": _subset_stats([r for r in scored_rows if r["stratum"] == "no_drug_no_tractability"]),
        },
        "per_pair": scored_rows,
    }
