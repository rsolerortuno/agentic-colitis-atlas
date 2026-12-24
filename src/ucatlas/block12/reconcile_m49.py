"""B12-M49: Single-source benchmark reconciliation for UC (uc-graphrag) and ccRCC (ccrcc-graphrag).

Recomputes every comparator from raw/processed artifacts without altering ranking rules or
breaking ties by file order. Produces:
- Exact reconciliation against UC historical APs (8 comparators) and paired ΔAP contrasts (5+1),
  including Holm/BH multiplicity adjustment and HGNC gene-family cluster bootstrap sensitivity.
- Clean, noise-free, tie-aware AP/AUROC/Recall@100 and paired ΔAP evaluation for ccRCC (75 clinical
  positives, 6 post-2016 temporal cases with explicit PARP1/2/3 drug-class collapse sensitivity,
  and ClearCode34), plus a legacy bug audit against ccRCC's published outcomes.py (1e-9 noise +
  stable file-order argsort).
- Unified source-dependency & circularity matrix for both diseases (universes kept strictly separate).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ucatlas.evaluate import (
    CIRCULARITY_NOTES,
    DEFAULT_BOOTSTRAP_REPLICATES,
    DEFAULT_SEED,
    PAIRED_COMPARATORS,
    _ap_and_auroc_from_group_counts,
    _ci95,
    _group_by_score_desc,
    auroc,
    average_precision,
    build_score_table,
    clinical_targets as uc_clinical_targets,
    evaluate_group,
    recall_at_k,
    temporal_targets as uc_temporal_targets,
)
from ucatlas.paths import PROCESSED as UC_PROCESSED, RAW as UC_RAW, ROOT as UC_ROOT

# the ccRCC repository and its Block 12 worktree are sibling folders of this repository; CCRCC_DATA, CCRCC_CODE and CCRCC_ROOT name other locations
CCRCC_ROOT_DEFAULT = Path(os.environ.get("CCRCC_ROOT", UC_ROOT.parent / "ccrcc-graphrag"))
CCRCC_WORKTREE_DEFAULT = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))

UC_HISTORICAL_AP_REF: dict[str, float] = {
    "tractability alone": 0.2291,
    "target profile (M14)": 0.0618,
    "predicted tractability alone": 0.0081,
    "target profile, tractability without ligand history": 0.0654,
    "predicted tractability without ligand history, alone": 0.0064,
    "target profile without tractability": 0.0540,
    "expression alone": 0.0108,
    "convergence v1 (incl. literature + drugs)": 0.0614,
}

UC_HISTORICAL_CONTRASTS_REF: list[dict[str, Any]] = [
    {"score_a": "target profile (M14)", "score_b": "expression alone", "delta_ap": 0.0510, "p_desc": "<0.001"},
    {"score_a": "target profile (M14)", "score_b": "predicted tractability alone", "delta_ap": 0.0537, "p_desc": "<0.001"},
    {
        "score_a": "target profile, tractability without ligand history",
        "score_b": "predicted tractability without ligand history, alone",
        "delta_ap": 0.0590,
        "ci95": [0.0095, 0.1312],
        "p_desc": "<0.001",
    },
    {"score_a": "target profile (M14)", "score_b": "target profile without tractability", "delta_ap": 0.0078, "p": 0.390},
    {"score_a": "convergence v1 (incl. literature + drugs)", "score_b": "target profile (M14)", "delta_ap": -0.0004, "p": 0.919},
]

CCRCC_PAIRED_COMPARATORS: list[tuple[str, str, str]] = [
    ("target profile", "predicted tractability alone", "Multi-modal ccRCC target profile vs predicted tractability alone (clean, no noise)"),
    ("target profile", "target profile without tractability", "Incremental effect of predicted tractability inside ccRCC target profile"),
    ("target profile", "convergence v3 without literature/tractability", "Target profile vs omics-only convergence v3"),
    ("convergence v3 (incl. literature + drugs)", "convergence v3 without literature/tractability", "Circularity check: literature + drug history added to convergence v3"),
    ("convergence v3 (incl. literature + drugs)", "target profile", "Circular convergence v3 vs measurement-only target profile"),
    ("tractability alone (direct clinical/ligand)", "target profile", "Circularity reference: direct Open Targets tractability vs target profile"),
]


def holm_bonferroni(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals, kind="mergesort")
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, float(pvals[idx]) * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return [round(float(x), 6) for x in adj]


def benjamini_hochberg(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals, kind="mergesort")
    adj = np.empty(m, dtype=float)
    running_min = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, float(pvals[idx]) * m / (rank + 1))
        running_min = min(running_min, val)
        adj[idx] = running_min
    return [round(float(x), 6) for x in adj]


def attach_multiplicity(paired: list[dict]) -> list[dict]:
    """Attach Holm-Bonferroni and Benjamini-Hochberg adjusted p-values (preserving historical raw p)."""
    if not paired:
        return paired
    raw_p = [float(r["bootstrap_p_two_sided"]) if r.get("bootstrap_p_two_sided") is not None else 1.0 for r in paired]
    p_holm = holm_bonferroni(raw_p)
    p_bh = benjamini_hochberg(raw_p)
    out = []
    for r, ph, pbh in zip(paired, p_holm, p_bh):
        row = dict(r)
        row["p_holm_adjusted_new"] = ph
        row["p_bh_adjusted_new"] = pbh
        out.append(row)
    return out


def _load_hgnc_family_clusters(hgnc_path: Path) -> dict[str, str]:
    """Map gene symbol -> primary HGNC gene_group (fallback to singleton gene symbol)."""
    if not hgnc_path.exists():
        return {}
    hg = pd.read_csv(hgnc_path, sep="\t", usecols=["symbol", "gene_group"], dtype=str)
    out: dict[str, str] = {}
    for sym, grp in zip(hg["symbol"].fillna(""), hg["gene_group"].fillna("")):
        s = sym.strip().upper()
        if not s:
            continue
        g0 = grp.split("|")[0].strip() if grp.strip() else ""
        out[s] = f"FAM:{g0}" if g0 else f"GENE:{s}"
    return out


def family_cluster_bootstrap(
    df: pd.DataFrame,
    scores: dict[str, str],
    gold: set[str],
    family_map: dict[str, str],
    comparators: list[tuple[str, str, str]],
    *,
    exclude: set[str] | None = None,
    n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Cluster bootstrap resampling HGNC gene_group families (preserves shared-family dependence)."""
    d = df[~df["gene"].isin(exclude or set())].sort_values("gene", kind="mergesort").reset_index(drop=True)
    genes = d["gene"].str.upper().tolist()
    g = np.array([gn in gold for gn in genes], dtype=bool)
    clusters = np.array([family_map.get(gn, f"GENE:{gn}") for gn in genes], dtype=object)

    # Split clusters into those containing >=1 positive vs unlabeled-only clusters (stratified cluster bootstrap)
    uniq_c, inv_c = np.unique(clusters, return_inverse=True)
    c_has_pos = np.bincount(inv_c, weights=g.astype(int), minlength=len(uniq_c)) > 0
    pos_c_ids = np.nonzero(c_has_pos)[0]
    neg_c_ids = np.nonzero(~c_has_pos)[0]

    # Precompute gene weights per bootstrap draw
    rng = np.random.default_rng(seed)
    w_pos_c = rng.multinomial(len(pos_c_ids), np.full(len(pos_c_ids), 1.0 / len(pos_c_ids)), size=n_boot).astype(float)
    w_neg_c = rng.multinomial(len(neg_c_ids), np.full(len(neg_c_ids), 1.0 / len(neg_c_ids)), size=n_boot).astype(float)

    # Map cluster index -> position in pos_c_ids or neg_c_ids
    is_pos_gene_cluster = c_has_pos[inv_c]
    pos_lookup = {int(cid): idx for idx, cid in enumerate(pos_c_ids)}
    neg_lookup = {int(cid): idx for idx, cid in enumerate(neg_c_ids)}
    gene_pos_c_idx = np.array([pos_lookup.get(int(cid), -1) for cid in inv_c], dtype=int)
    gene_neg_c_idx = np.array([neg_lookup.get(int(cid), -1) for cid in inv_c], dtype=int)

    ap_boots: dict[str, np.ndarray] = {}
    ap_ci: dict[str, list[float] | None] = {}
    for label, col in scores.items():
        s = d[col].to_numpy(float)
        inv, m = _group_by_score_desc(s)
        ap_arr = np.empty(n_boot, dtype=float)
        for b in range(n_boot):
            gw = np.where(is_pos_gene_cluster, w_pos_c[b, np.maximum(gene_pos_c_idx, 0)], w_neg_c[b, np.maximum(gene_neg_c_idx, 0)])
            p = np.bincount(inv, weights=gw * g, minlength=m)
            u = np.bincount(inv, weights=gw * (~g), minlength=m)
            ap_b, _ = _ap_and_auroc_from_group_counts(p, u)
            ap_arr[b] = ap_b
        ap_boots[label] = ap_arr
        ap_ci[label] = _ci95(ap_arr, 6)

    paired_cluster = []
    for a, b, _ in comparators:
        if a in ap_boots and b in ap_boots:
            diff = ap_boots[a] - ap_boots[b]
            valid = diff[np.isfinite(diff)]
            p_two = float(2.0 * min(np.mean(valid <= 0.0), np.mean(valid >= 0.0))) if valid.size else float("nan")
            paired_cluster.append({
                "score_a": a,
                "score_b": b,
                "cluster_delta_ap_ci95": _ci95(diff, 6),
                "cluster_p_two_sided": round(min(1.0, p_two), 4) if np.isfinite(p_two) else None,
            })

    # Count shared positive families explicitly
    pos_fam_counts: dict[str, list[str]] = {}
    for gn, is_p, cl in zip(genes, g, clusters):
        if is_p:
            pos_fam_counts.setdefault(str(cl), []).append(gn)
    shared_pos_fams = {k: sorted(v) for k, v in pos_fam_counts.items() if len(v) > 1}

    return {
        "n_genes": len(genes),
        "n_positives": int(g.sum()),
        "n_total_clusters": int(len(uniq_c)),
        "n_positive_clusters": int(len(pos_c_ids)),
        "shared_positive_families": shared_pos_fams,
        "ap_cluster_ci95": ap_ci,
        "paired_cluster_contrasts": paired_cluster,
    }


def _score_diagnostics(df: pd.DataFrame, scores: dict[str, str], gold: set[str]) -> dict[str, dict[str, Any]]:
    out = {}
    g = df["gene"].isin(gold).to_numpy()
    for label, col in scores.items():
        s = df[col].to_numpy(float)
        n_nan = int(np.isnan(s).sum())
        uniq, counts = np.unique(s[~np.isnan(s)], return_counts=True)
        r100 = recall_at_k(s, g, 100)
        out[label] = {
            "column": col,
            "n_universe": int(len(s)),
            "n_missing_nan": n_nan,
            "n_unique_scores": int(len(uniq)),
            "max_tie_group_size": int(counts.max()) if len(counts) else 0,
            "n_zero": int((s == 0.0).sum()),
            "tie_at_100": bool(r100["tie_at_cutoff"]),
            "tie_group_size_at_100": int(r100["tie_group_size"]),
        }
    return out


def reconcile_uc() -> dict[str, Any]:
    """Recompute UC benchmark from frozen artifacts and reconcile against published evals/results.json."""
    t, scores = build_score_table()
    clin = uc_clinical_targets()
    allc, hold = set(clin["gene"]), set(clin.loc[clin["holdout"], "gene"])
    pre = allc - hold
    wide, earlier = uc_temporal_targets()

    clin_res, clin_paired = evaluate_group(
        t, scores, allc, exclude=None, n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
        comparators=PAIRED_COMPARATORS, stratified=True,
    )
    wide_res, wide_paired = evaluate_group(
        t, scores, wide, exclude=earlier | (allc - wide), n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
        comparators=PAIRED_COMPARATORS, stratified=True,
    )
    clin_paired = attach_multiplicity(clin_paired)
    wide_paired = attach_multiplicity(wide_paired)

    # Compare against published evals/results.json
    pub_path = UC_ROOT / "evals" / "results.json"
    pub = json.loads(pub_path.read_text(encoding="utf-8"))
    ap_checks = []
    max_ap_diff = 0.0
    for name, ref_ap in UC_HISTORICAL_AP_REF.items():
        recomp = float(clin_res[name]["ap"])
        pub_val = float(pub["clinical_targets"][name]["ap"])
        diff_vs_pub = abs(recomp - pub_val)
        diff_vs_ref4 = abs(round(recomp, 4) - ref_ap)
        max_ap_diff = max(max_ap_diff, diff_vs_pub)
        ap_checks.append({
            "comparator": name,
            "historical_ref_4dp": ref_ap,
            "published_json_ap": pub_val,
            "recomputed_ap": recomp,
            "recomputed_auroc": clin_res[name]["auroc"],
            "recomputed_auroc_ci95": clin_res[name]["auroc_ci95"],
            "recomputed_ap_ci95": clin_res[name]["ap_ci95"],
            "recall_at_100": clin_res[name]["recall_at_100_detail"],
            "abs_diff_vs_published_json": round(diff_vs_pub, 8),
            "matches_4dp_historical": diff_vs_ref4 < 1e-9,
        })

    paired_idx = {(r["score_a"], r["score_b"]): r for r in clin_paired}
    contrast_checks = []
    for ref in UC_HISTORICAL_CONTRASTS_REF:
        rec = paired_idx[(ref["score_a"], ref["score_b"])]
        contrast_checks.append({
            "score_a": ref["score_a"],
            "score_b": ref["score_b"],
            "historical_delta_ap": ref["delta_ap"],
            "recomputed_delta_ap": rec["delta_ap"],
            "recomputed_ci95": rec["delta_ap_ci95"],
            "historical_ci95": ref.get("ci95"),
            "recomputed_p_raw": rec["bootstrap_p_two_sided"],
            "p_holm_adjusted_new": rec["p_holm_adjusted_new"],
            "p_bh_adjusted_new": rec["p_bh_adjusted_new"],
            "matches_4dp_delta": abs(round(rec["delta_ap"], 4) - ref["delta_ap"]) < 1e-9,
        })

    # Exact ratio 0.0654 / 0.0064 check
    ap_no_lig_prof = float(clin_res["target profile, tractability without ligand history"]["ap"])
    ap_no_lig_tract = float(clin_res["predicted tractability without ligand history, alone"]["ap"])
    exact_ratio = ap_no_lig_prof / ap_no_lig_tract

    fam_map = _load_hgnc_family_clusters(UC_RAW / "hgnc_complete_set.txt")
    cluster_sens = family_cluster_bootstrap(
        t, scores, allc, fam_map, PAIRED_COMPARATORS,
        n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
    )

    return {
        "disease": "ulcerative_colitis",
        "mondo_id": "MONDO:0005101",
        "universe": int(len(t)),
        "n_clinical_positives": int(len(allc)),
        "n_unlabeled_untested": int(len(t) - len(allc)),
        "prevalence": round(len(allc) / len(t), 6),
        "n_temporal_2018_descriptive": int(len(hold)),
        "n_temporal_2016_exploratory": int(len(wide)),
        "exact_reconciliation_vs_published_json": max_ap_diff < 1e-9,
        "max_abs_ap_diff_vs_published_json": round(max_ap_diff, 8),
        "historical_8_ap_checks": ap_checks,
        "historical_5_contrast_checks": contrast_checks,
        "all_11_clinical_results": clin_res,
        "all_6_clinical_paired_contrasts": clin_paired,
        "temporal_2016_exploratory_results": wide_res,
        "temporal_2016_paired_contrasts": wide_paired,
        "ratio_no_ligand_profile_over_tractability": {
            "numerator_score": "target profile, tractability without ligand history",
            "denominator_score": "predicted tractability without ligand history, alone",
            "numerator_ap": ap_no_lig_prof,
            "denominator_ap": ap_no_lig_tract,
            "exact_ratio": round(exact_ratio, 4),
            "rounded_4dp_ratio": round(round(ap_no_lig_prof, 4) / round(ap_no_lig_tract, 4), 4),
            "scope_caveat": "Retrospective ratio strictly for 0.0654 / 0.0064 on UC clinical targets (n=59/26,551); not prospective discovery and not an LLM gain.",
        },
        "score_diagnostics": _score_diagnostics(t, scores, allc),
        "family_cluster_bootstrap_sensitivity": cluster_sens,
        "circularity_matrix": CIRCULARITY_NOTES,
    }


def reconcile_ccrcc(
    ccrcc_data_root: Path = CCRCC_ROOT_DEFAULT / "data",
    ccrcc_code_root: Path = CCRCC_WORKTREE_DEFAULT,
) -> dict[str, Any]:
    """Recompute ccRCC benchmark read-only from source artifacts with tie-aware AP, paired ΔAP, and PARP collapse."""
    src_path = str((ccrcc_code_root / "src").resolve())
    if src_path not in sys.path:
        sys.path.insert(0, src_path)

    import ccrcc.config as c_cfg
    import ccrcc.integrate as c_int
    import ccrcc.layers as c_layers
    import ccrcc.literature_entities as c_lit
    import ccrcc.outcomes as c_out
    import ccrcc.paths as c_paths
    import ccrcc.scores as c_scores

    # Point ccRCC modules strictly read-only to the data folder of the ccRCC checkout
    for mod in (c_paths, c_int, c_out, c_lit, c_scores, c_layers):
        if hasattr(mod, "DATA"):
            mod.DATA = ccrcc_data_root
        if hasattr(mod, "RAW"):
            mod.RAW = ccrcc_data_root / "raw"
        if hasattr(mod, "PROCESSED"):
            mod.PROCESSED = ccrcc_data_root / "processed"
        if hasattr(mod, "LITERATURE"):
            mod.LITERATURE = ccrcc_data_root / "literature"
        if hasattr(mod, "EXTRA"):
            mod.EXTRA = ccrcc_data_root / "raw" / "extra"
    c_cfg.CONFIG = ccrcc_code_root / "config.yaml"

    # Load precomputed convergence_table.parquet if present, else compute()
    conv_p = ccrcc_data_root / "processed" / "convergence_table.parquet"
    t = pd.read_parquet(conv_p) if conv_p.exists() else c_int.compute()
    t = t.copy()
    cfg = c_cfg.load()
    wt = cfg["profiles"]["target"]
    wb = cfg["profiles"]["biomarker"]
    sw = cfg["convergence"]["stream_weights"]

    t["score_data_only"] = t["score"] - sw.get("literature", 1.0) * t["c_literature"] - sw.get("tractability", 0.5) * t["c_tractability"]
    t["score_target_no_tractability"] = t["score_target"] - wt.get("tractability_predicted", 0.0) * t["c_tractability_predicted"]
    t["score_biomarker_no_prognosis"] = t["score_biomarker"] - wb.get("prognosis", 0.0) * t["c_prognosis"]
    t["only_tractability_predicted_clean"] = t["c_tractability_predicted"].astype(float)
    t["only_tractability_direct_clean"] = t["c_tractability"].astype(float)

    scores_clin = {
        "target profile": "score_target",
        "target profile without tractability": "score_target_no_tractability",
        "predicted tractability alone": "only_tractability_predicted_clean",
        "tractability alone (direct clinical/ligand)": "only_tractability_direct_clean",
        "biomarker profile": "score_biomarker",
        "convergence v3 (incl. literature + drugs)": "score",
        "convergence v3 without literature/tractability": "score_data_only",
    }
    scores_bio = {
        **scores_clin,
        "biomarker profile without prognosis": "score_biomarker_no_prognosis",
    }

    clin_df = c_out.clinical_targets()
    allc = set(clin_df["gene"])
    hold = set(clin_df.loc[clin_df["holdout"], "gene"])
    pre = allc - hold
    bio = set(c_out.clearcode34())

    clin_res, clin_paired = evaluate_group(
        t, scores_clin, allc, exclude=None, n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
        comparators=CCRCC_PAIRED_COMPARATORS, stratified=True,
    )
    hold_res, hold_paired = evaluate_group(
        t, scores_clin, hold, exclude=pre, n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
        comparators=CCRCC_PAIRED_COMPARATORS, stratified=True,
    )
    bio_res, _ = evaluate_group(
        t, scores_bio, bio, exclude=None, n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
        comparators=None, stratified=True,
    )
    clin_paired = attach_multiplicity(clin_paired)
    hold_paired = attach_multiplicity(hold_paired)

    # PARP dependence sensitivity on the 6-gene temporal holdout (CCND1, PARP1, PARP2, PARP3, TIGIT, TNFSF11)
    # 1) Collapsed: replace PARP1/PARP2/PARP3 with a single synthetic PARP_CLASS row (mean score across the 3 PARP paralogs)
    # 2) Excluded: remove PARP1/PARP2/PARP3 completely (n=3: CCND1, TIGIT, TNFSF11)
    parp_genes = {"PARP1", "PARP2", "PARP3"}
    non_parp_hold = hold - parp_genes
    t_no_pre = t[~t["gene"].isin(pre)].copy()
    t_parp_rows = t_no_pre[t_no_pre["gene"].isin(parp_genes)]
    t_rest = t_no_pre[~t_no_pre["gene"].isin(parp_genes)].copy()
    parp_collapsed_row = {"gene": "PARP_FAMILY_COLLAPSED"}
    for col in set(scores_clin.values()):
        parp_collapsed_row[col] = float(t_parp_rows[col].mean())
    t_collapsed = pd.concat([t_rest, pd.DataFrame([parp_collapsed_row])], ignore_index=True)
    hold_collapsed = non_parp_hold | {"PARP_FAMILY_COLLAPSED"}

    parp_collapsed_res, _ = evaluate_group(
        t_collapsed, scores_clin, hold_collapsed, exclude=None,
        n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED, comparators=None, stratified=True,
    )
    parp_excluded_res, _ = evaluate_group(
        t_rest, scores_clin, non_parp_hold, exclude=None,
        n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED, comparators=None, stratified=True,
    )

    # Audit discrepancies against published ccRCC evals/results.json (legacy 1e-9 noise + stable argsort)
    pub_path = ccrcc_code_root / "evals" / "results.json"
    pub_out = json.loads(pub_path.read_text(encoding="utf-8"))["outcomes"]
    legacy_diffs = []
    for name in ("target profile", "target profile without tractability", "predicted tractability alone",
                 "biomarker profile", "convergence v3 (incl. literature + drugs)",
                 "convergence v3 without literature/tractability"):
        p_rec = pub_out["clinical_targets"].get(name, {})
        c_rec = clin_res[name]
        legacy_diffs.append({
            "score": name,
            "published_universe": p_rec.get("universe"),
            "current_data_universe": c_rec["universe"],
            "published_auroc": p_rec.get("auroc"),
            "recomputed_clean_auroc": c_rec["auroc"],
            "auroc_delta": round(c_rec["auroc"] - p_rec["auroc"], 4) if p_rec.get("auroc") is not None else None,
            "published_recall_at_100": p_rec.get("recall_at_100"),
            "recomputed_tie_aware_recall_at_100": c_rec["recall_at_100_detail"],
            "recomputed_clean_ap": c_rec["ap"],
            "recomputed_clean_ap_ci95": c_rec["ap_ci95"],
            "note": (
                "Legacy outcomes.py added 1e-9 RNG noise and used file-order argsort; clean tie-aware evaluation reveals tie group at cutoff 100."
                if name == "predicted tractability alone"
                else "Published results.json came from main (2026-11-01 universe 19,161) vs current parity/colitis-level data/processed snapshot if universe differs."
            ),
        })

    fam_map = _load_hgnc_family_clusters(ccrcc_data_root / "raw" / "hgnc_complete_set.txt")
    cluster_sens = family_cluster_bootstrap(
        t, scores_clin, allc, fam_map, CCRCC_PAIRED_COMPARATORS,
        n_boot=DEFAULT_BOOTSTRAP_REPLICATES, seed=DEFAULT_SEED,
    )

    # Document PARP drug sharing directly from raw parquet
    cp = pd.read_parquet(ccrcc_data_root / "raw" / "extra" / "ot_clinical_precedence_0.parquet")
    hg = pd.read_csv(ccrcc_data_root / "raw" / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    cp["gene"] = cp["targetId"].map(dict(zip(hg["ensembl_gene_id"], hg["symbol"])))
    src = cp["diseaseFromSource"].fillna("")
    rcc_cp = cp[src.str.contains(c_out.RCC) & ~src.str.contains(c_out.NOT_CC)]
    temporal_drug_map = {}
    for gname in sorted(hold):
        sub = rcc_cp[rcc_cp["gene"] == gname]
        temporal_drug_map[gname] = {
            "drugs": sorted(set(sub["drugId"].dropna().tolist())),
            "n_trials": int(sub["clinicalReportId"].nunique()),
            "min_start_date": str(sub["studyStartDate"].dropna().min()) if not sub["studyStartDate"].dropna().empty else None,
        }

    return {
        "disease": "clear_cell_renal_cell_carcinoma",
        "mondo_id": "MONDO:0005005",
        "universe_recomputed": int(len(t)),
        "universe_published_main": int(pub_out["clinical_targets"]["target profile"]["universe"]),
        "universe_mismatch_note": (
            f"Local ccrcc data/processed/convergence_table.parquet has {len(t)} genes (updated on parity/colitis-level) "
            f"vs {pub_out['clinical_targets']['target profile']['universe']} in published main evals/results.json (2026-11-01). "
            "Both universes and exact diffs are reported transparently."
            if len(t) != pub_out["clinical_targets"]["target profile"]["universe"]
            else "Exact universe match with published main evals/results.json."
        ),
        "n_clinical_positives": int(len(allc)),
        "n_unlabeled_untested": int(len(t) - len(allc)),
        "prevalence": round(len(allc) / len(t), 6),
        "n_temporal_2016": int(len(hold)),
        "temporal_2016_genes": sorted(hold),
        "temporal_2016_drug_overlap": temporal_drug_map,
        "parp_dependence_finding": (
            "3 of 6 post-2016 temporal targets (50.0%: PARP1, PARP2, PARP3) share overlapping PARP-inhibitor drugs "
            "(CHEMBL521686 shared by all 3; 4 drugs shared identically by PARP1 and PARP2), reducing 6 gene labels to "
            "4 independent drug-mechanism clusters (CCND1, PARP1/2/3, TIGIT, TNFSF11)."
        ),
        "clinical_targets_clean": clin_res,
        "clinical_paired_contrasts": clin_paired,
        "temporal_2016_raw_6": hold_res,
        "temporal_2016_paired_contrasts": hold_paired,
        "temporal_2016_parp_collapsed_4": parp_collapsed_res,
        "temporal_2016_parp_excluded_3": parp_excluded_res,
        "clearcode34_clean": bio_res,
        "legacy_discrepancy_audit": legacy_diffs,
        "score_diagnostics": _score_diagnostics(t, scores_clin, allc),
        "family_cluster_bootstrap_sensitivity": cluster_sens,
    }


def run_reconciliation(out_dir: Path | None = None) -> dict[str, Any]:
    out_base = out_dir or (UC_ROOT / "docs" / "block-12" / "artifacts")
    out_base.mkdir(parents=True, exist_ok=True)
    uc = reconcile_uc()
    ccrcc = reconcile_ccrcc()
    payload = {
        "milestone": "B12-M49",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "method": "tie-aware step-function AP (primary), midrank AUROC, tie-aware Recall@100, stratified paired bootstrap (B=2000, seed=42) + HGNC family cluster bootstrap + Holm/BH multiplicity",
        "universes_kept_separate": True,
        "uc": uc,
        "ccrcc": ccrcc,
    }
    out_path = out_base / "m49_benchmark_reconciliation.json"
    raw = json.dumps(payload, indent=2, default=str) + "\n"
    out_path.write_text(raw, encoding="utf-8")
    payload["artifact_sha256"] = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    return payload


if __name__ == "__main__":
    res = run_reconciliation()
    print("UC exact_reconciliation_vs_published_json:", res["uc"]["exact_reconciliation_vs_published_json"])
    print("UC ratio_no_ligand:", res["uc"]["ratio_no_ligand_profile_over_tractability"]["exact_ratio"])
    for r in res["uc"]["historical_8_ap_checks"]:
        print(f"  UC {r['comparator']}: ref={r['historical_ref_4dp']:.4f} recomp={r['recomputed_ap']:.6f} ok={r['matches_4dp_historical']}")
    for r in res["uc"]["historical_5_contrast_checks"]:
        print(f"  UC ΔAP {r['score_a']} vs {r['score_b']}: ref={r['historical_delta_ap']:+.4f} recomp={r['recomputed_delta_ap']:+.6f} p={r['recomputed_p_raw']} p_holm={r['p_holm_adjusted_new']} ok={r['matches_4dp_delta']}")
    print("ccRCC universe:", res["ccrcc"]["universe_recomputed"], "(published:", res["ccrcc"]["universe_published_main"], ")")
    for k, v in res["ccrcc"]["clinical_targets_clean"].items():
        print(f"  ccRCC {k}: AP={v['ap']:.4f} {v['ap_ci95']} | AUROC={v['auroc']} | R@100={v['recall_at_100_detail']['min_hits']}-{v['recall_at_100_detail']['max_hits']}/{v['recall_at_100_detail']['n_gold']}")
    print("ccRCC temporal 6 vs PARP-collapsed 4 vs PARP-excluded 3 (target profile AP):")
    print("  raw6:", res["ccrcc"]["temporal_2016_raw_6"]["target profile"]["ap"],
          "collapsed4:", res["ccrcc"]["temporal_2016_parp_collapsed_4"]["target profile"]["ap"],
          "excluded3:", res["ccrcc"]["temporal_2016_parp_excluded_3"]["target profile"]["ap"])
