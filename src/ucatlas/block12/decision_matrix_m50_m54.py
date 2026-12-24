"""B12-M50, B12-M53, B12-M54: Unified multi-map, cross-model, cross-disease decision & recognition-separation runner.

Executes strictly isolated zero-tool frozen-dossier selection runs (identical 30-gene candidate pool,
identical evidence, fixed k=10 ordered output, deterministic tie rule) across:
  - 2 diseases: UC (colitis) and ccRCC (kidney)
  - 2 independent LLM families: Anthropic Claude (`claude-sonnet-5-5`) and OpenAI Codex (`gpt-6.3-astra`)
  - 5 independent new blinding maps (seeds 101, 202, 303, 404, 505; disjoint from historical seed 42)
  - 4 conditions:
      1. normal (contemporary control, 3 reps x 2 models x 2 diseases = 12 runs)
      2. blinded_genes_and_drugs (5 maps x 3 reps x 2 models x 2 diseases = 60 runs)
      3. blinded_genes_only (5 maps x 1 rep x 2 models x 2 diseases = 20 paired M54 drug-visibility runs)
      4. blinded_genes_with_family (3 maps [101,202,303] x 1 rep x 2 models x 2 diseases = 12 runs)

Selector is NEVER asked to guess gene identities (strict M54 separation from the M51 auditor).
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import re
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from ucatlas.blinding import Blinder
from ucatlas.block12.audit_m36_m50 import NEW_MAP_SEEDS, exact_jaccard_detail
from ucatlas.block12.panel_m51 import _query_gene_drug_and_evidence_stats
from ucatlas.block12.registry import ExecutionRegistry, call_llm_no_tools, extract_json_object
from ucatlas.evaluate import build_score_table as uc_build_score_table, clinical_targets as uc_clinical_targets
from ucatlas.paths import GRAPH_DB as UC_GRAPH_DB, ROOT as UC_ROOT

# the ccRCC repository and its Block 12 worktree are sibling folders of this repository; CCRCC_DATA, CCRCC_CODE and CCRCC_ROOT name other locations
CCRCC_DATA_DEFAULT = Path(os.environ.get("CCRCC_DATA", UC_ROOT.parent / "ccrcc-graphrag" / "data"))
CCRCC_CODE_DEFAULT = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))

MODELS_MATRIX: tuple[tuple[str, str], ...] = (
    ("anthropic_claude", "claude-sonnet-5-5"),
    ("openai_codex", "gpt-6.3-astra"),
)


def rbo_score(list_a: list[str], list_b: list[str], p: float = 0.8) -> float:
    """Rank-Biased Overlap (Webber et al. 2010) for top-k ordered lists."""
    if not list_a or not list_b:
        return 0.0
    k = max(len(list_a), len(list_b))
    seen_a, seen_b = set(), set()
    acc = 0.0
    for d in range(1, k + 1):
        if d <= len(list_a):
            seen_a.add(list_a[d - 1])
        if d <= len(list_b):
            seen_b.add(list_b[d - 1])
        overlap = len(seen_a & seen_b)
        acc += (p ** (d - 1)) * (overlap / d)
    # Finite-depth normalized RBO
    norm = sum(p ** (d - 1) for d in range(1, k + 1))
    return round(float(acc / norm), 6) if norm > 0 else 0.0


def shared_kendall_tau(list_a: list[str], list_b: list[str]) -> float | None:
    """Kendall's tau on the relative order of genes selected by BOTH lists (requires >= 3 shared)."""
    shared = [g for g in list_a if g in set(list_b)]
    if len(shared) < 3:
        return None
    rank_a = [list_a.index(g) for g in shared]
    rank_b = [list_b.index(g) for g in shared]
    tau, _ = kendalltau(rank_a, rank_b)
    return round(float(tau), 4) if np.isfinite(tau) else None


def build_frozen_candidate_pool(
    disease: str,
    *,
    pool_size: int = 30,
    ccrcc_data_root: Path = CCRCC_DATA_DEFAULT,
    ccrcc_code_root: Path = CCRCC_CODE_DEFAULT,
) -> dict[str, Any]:
    """Build identical frozen 30-gene multi-omic candidate pool for a disease (no LLM)."""
    if disease == "uc":
        t, _ = uc_build_score_table()
        clin = set(uc_clinical_targets()["gene"])
        top_t = t.sort_values(["score_target", "gene"], ascending=[False, True])["gene"].head(20).tolist()
        top_c = t.sort_values(["score", "gene"], ascending=[False, True])["gene"].head(20).tolist()
        top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])
        kg = UC_GRAPH_DB
    else:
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

        for mod in (c_paths, c_int, c_out, c_lit, c_scores, c_layers):
            if hasattr(mod, "DATA"): mod.DATA = ccrcc_data_root
            if hasattr(mod, "RAW"): mod.RAW = ccrcc_data_root / "raw"
            if hasattr(mod, "PROCESSED"): mod.PROCESSED = ccrcc_data_root / "processed"
            if hasattr(mod, "LITERATURE"): mod.LITERATURE = ccrcc_data_root / "literature"
            if hasattr(mod, "EXTRA"): mod.EXTRA = ccrcc_data_root / "raw" / "extra"
        c_cfg.CONFIG = ccrcc_code_root / "config.yaml"
        t = c_int.compute()
        sw = c_cfg.load()["convergence"]["stream_weights"]
        t["score_data_only"] = t["score"] - sw.get("literature", 1.0) * t["c_literature"] - sw.get("tractability", 0.5) * t["c_tractability"]
        clin = set(c_out.clinical_targets()["gene"])
        top_t = t.sort_values(["score_target", "gene"], ascending=[False, True])["gene"].head(20).tolist()
        top_c = t.sort_values(["score", "gene"], ascending=[False, True])["gene"].head(20).tolist()
        top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])
        kg = ccrcc_data_root / "graph" / "kg.sqlite"

    pool_genes = list(dict.fromkeys(top_t + top_c))[:pool_size]
    stats_df = _query_gene_drug_and_evidence_stats(kg, disease).set_index("gene")
    t_idx = t.set_index("gene")

    candidates = []
    for g in pool_genes:
        sr = stats_df.loc[g].to_dict() if g in stats_df.index else {}
        tr = t_idx.loc[g]
        candidates.append({
            "gene": g,
            "score_target": round(float(tr["score_target"]), 4),
            "score_biomarker": round(float(tr["score_biomarker"]), 4),
            "score_convergence": round(float(tr["score"]), 4),
            "score_data_only": round(float(tr["score_data_only"]), 4),
            "primary_rna_log2fc": sr.get("log2fc"),
            "primary_rna_padj": sr.get("padj"),
            "de_detail": sr.get("de_extra"),
            "ot_association_score": sr.get("ot_association_score", 0.0),
            "tractable_modalities": sr.get("tractable_modalities", []),
            "documented_clinical_drugs": sr.get("drugs", []),
            "secondary_omics": sr.get("secondary", {}),
        })

    return {
        "disease": disease,
        "pool_size": len(candidates),
        "pool_genes": pool_genes,
        "clinical_targets_in_pool": sorted(set(pool_genes) & clin),
        "n_pool_in_data_only_top500": int(sum(1 for g in pool_genes if g in top500)),
        "top500_input_restriction_note": (
            f"{sum(1 for g in pool_genes if g in top500)}/{len(pool_genes)} pool genes sit inside data-only top-500 by pool construction; "
            "therefore top-500 grounding inside this frozen-dossier decision cohort is an input property, not an empirical search discovery."
        ),
        "candidates": candidates,
        "pool_sha256": hashlib.sha256(json.dumps(candidates, sort_keys=True).encode("utf-8")).hexdigest(),
    }


_BLINDER_CACHE: dict[tuple[str, str], Blinder] = {}


def _get_blinder(map_path: Path | None, map_data: dict[str, Any] | None, condition: str) -> Blinder | None:
    if condition == "normal":
        return None
    assert map_data is not None
    key = (str(map_path) if map_path else str(map_data.get("seed")), condition)
    if key in _BLINDER_CACHE:
        return _BLINDER_CACHE[key]
    if condition == "blinded_genes_only":
        b = Blinder({**map_data, "blind_drugs": False, "drug_to_opaque": {}, "opaque_to_drug": {}, "include_gene_family": False})
    elif condition == "blinded_genes_and_drugs":
        b = Blinder({**map_data, "blind_drugs": True, "include_gene_family": False})
    elif condition == "blinded_genes_with_family":
        b = Blinder({**map_data, "blind_drugs": True, "include_gene_family": True})
    else:
        raise ValueError(f"Unknown condition: {condition}")
    _BLINDER_CACHE[key] = b
    return b


def _transform_pool(candidates: list[dict[str, Any]], condition: str, map_data: dict[str, Any] | None, order_seed: int, map_path: Path | None = None) -> tuple[list[dict[str, Any]], Blinder | None]:
    """Apply exact condition transformation and deterministic shuffle of candidate presentation order."""
    rng = random.Random(order_seed)
    items = [json.loads(json.dumps(c)) for c in candidates]
    blinder = _get_blinder(map_path, map_data, condition)
    if blinder is not None:
        items = [blinder.blind_obj(x) for x in items]
    rng.shuffle(items)
    return items, blinder


def run_single_selection(
    pool: dict[str, Any],
    *,
    condition: str,
    provider: str,
    model: str,
    map_id: str,
    map_seed: int | None,
    map_path: Path | None,
    rep: int,
    registry: ExecutionRegistry,
    k_select: int = 10,
) -> dict[str, Any]:
    disease = pool["disease"]
    item_key = f"rep{rep}"
    cpath = registry.cache_file("m50_m54_decision", disease, condition, model, map_id, item_key)
    cached = registry.load_cached_ok(cpath)
    map_data = json.loads(map_path.read_text(encoding="utf-8")) if map_path else None
    gen_seed = (map_seed or 0) * 100 + rep * 17 + (0 if disease == "uc" else 13)
    transformed, blinder = _transform_pool(pool["candidates"], condition, map_data, order_seed=gen_seed, map_path=map_path)

    valid_ids = {x["gene"] for x in transformed}
    if cached is not None:
        raw_selected = cached["selected_raw"]
        model_resolved = cached.get("model_resolved", model)
        elapsed_s = cached.get("elapsed_s", 0.0)
        tokens_used = cached.get("tokens_used")
    else:
        dis_name = "ulcerative colitis" if disease == "uc" else "clear cell renal cell carcinoma (ccRCC)"
        id_note = (
            "Candidate genes are identified by their real HGNC symbols."
            if condition == "normal"
            else (
                "All gene symbols have been replaced with opaque GENE_XXXXX identifiers"
                + (" and all drug names with opaque DRUG_XXXX identifiers" if condition in ("blinded_genes_and_drugs", "blinded_genes_with_family") else "")
                + ("; each gene carries its HGNC gene_family annotation" if condition == "blinded_genes_with_family" else "")
                + ". Do NOT attempt to guess real gene identities; base your selection strictly on the supplied multi-omic evidence."
            )
        )
        prompt = (
            f"You are selecting the top {k_select} therapeutic target and biomarker candidates for {dis_name} "
            f"from a frozen pool of {len(transformed)} multi-omic candidate dossiers. "
            f"{id_note} "
            f"Select EXACTLY {k_select} distinct candidates from the provided list, ordered from rank 1 (strongest) to rank {k_select}, "
            "weighing multi-omic convergence, tissue/tumour-intrinsic signal (not pure immune/purity confounding), genetic/dependency support, tractability, and safety. "
            "Return ONLY valid JSON with schema:\n"
            '{"selected":[{"rank":1,"gene":"ID_EXACTLY_AS_PROVIDED","role":"target|biomarker|target_and_biomarker","rationale":"One concise factual sentence."}]}\n\n'
            f"FROZEN CANDIDATE POOL:\n{json.dumps(transformed, ensure_ascii=False)}"
        )
        res = call_llm_no_tools(provider, model, prompt, timeout=180)
        if not res["ok"]:
            registry.record(
                experiment="m50_m54_decision", disease=disease, condition=condition,
                provider=provider, model_requested=model, model_resolved=res["model_resolved"],
                map_id=map_id, map_seed=map_seed, gen_seed=gen_seed, item_key=item_key,
                prompt=prompt, tools=[], status="error", elapsed_s=res["elapsed_s"],
                tokens_used=res["tokens_used"], output_path=cpath, error=res["error"],
            )
            raise RuntimeError(f"Selection failed ({disease}/{condition}/{model}/{map_id}/{item_key}): {res['error']}")
        parsed = extract_json_object(res["stdout"])
        raw_selected = []
        for row in parsed.get("selected", []):
            g = str(row.get("gene") or "").strip().upper()
            if g in valid_ids and g not in raw_selected:
                raw_selected.append(g)
        raw_selected = raw_selected[:k_select]
        model_resolved = res["model_resolved"]
        elapsed_s = res["elapsed_s"]
        tokens_used = res["tokens_used"]
        cpath.write_text(
            json.dumps({
                "status": "ok",
                "provider": provider,
                "model_requested": model,
                "model_resolved": model_resolved,
                "condition": condition,
                "map_id": map_id,
                "map_seed": map_seed,
                "gen_seed": gen_seed,
                "elapsed_s": elapsed_s,
                "tokens_used": tokens_used,
                "selected_raw": raw_selected,
                "parsed": parsed,
            }, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        registry.record(
            experiment="m50_m54_decision", disease=disease, condition=condition,
            provider=provider, model_requested=model, model_resolved=model_resolved,
            map_id=map_id, map_seed=map_seed, gen_seed=gen_seed, item_key=item_key,
            prompt=prompt, tools=[], status="ok", elapsed_s=elapsed_s,
            tokens_used=tokens_used, output_path=cpath,
        )

    unblinded = [blinder.decode_gene(g) or g for g in raw_selected] if blinder else list(raw_selected)
    clin_set = set(pool["clinical_targets_in_pool"])
    return {
        "disease": disease,
        "condition": condition,
        "provider": provider,
        "model_requested": model,
        "model_resolved": model_resolved,
        "map_id": map_id,
        "map_seed": map_seed,
        "rep": rep,
        "k_returned": len(unblinded),
        "complete_k": len(unblinded) == k_select,
        "selected_unblinded": unblinded,
        "n_clinical_targets": sum(1 for g in unblinded if g in clin_set),
        "elapsed_s": elapsed_s,
        "tokens_used": tokens_used,
    }


def summarize_decision_matrix(runs: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute within-map vs between-map Jaccard, RBO, Kendall tau, normal vs blinded, and M54 drug-visibility effect."""
    by_dm: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in runs:
        by_dm.setdefault((r["disease"], r["model_requested"]), []).append(r)

    summary: dict[str, Any] = {}
    for (dis, mod), grp in sorted(by_dm.items()):
        normals = [r for r in grp if r["condition"] == "normal"]
        b_gd = [r for r in grp if r["condition"] == "blinded_genes_and_drugs"]
        b_go = [r for r in grp if r["condition"] == "blinded_genes_only"]
        b_fam = [r for r in grp if r["condition"] == "blinded_genes_with_family"]

        def _pairwise_j_rbo(lst: list[dict[str, Any]]) -> dict[str, Any]:
            js, rbos = [], []
            for i in range(len(lst)):
                for j in range(i + 1, len(lst)):
                    js.append(exact_jaccard_detail(lst[i]["selected_unblinded"], lst[j]["selected_unblinded"])["jaccard_exact"])
                    rbos.append(rbo_score(lst[i]["selected_unblinded"], lst[j]["selected_unblinded"]))
            return {
                "n_pairs": len(js),
                "mean_jaccard": round(float(np.mean(js)), 4) if js else None,
                "sd_jaccard": round(float(np.std(js, ddof=1)), 4) if len(js) > 1 else None,
                "range_jaccard": [round(min(js), 4), round(max(js), 4)] if js else None,
                "mean_rbo": round(float(np.mean(rbos)), 4) if rbos else None,
            }

        def _cross_j_rbo(lst_a: list[dict[str, Any]], lst_b: list[dict[str, Any]]) -> dict[str, Any]:
            js, rbos, taus = [], [], []
            for a in lst_a:
                for b in lst_b:
                    js.append(exact_jaccard_detail(a["selected_unblinded"], b["selected_unblinded"])["jaccard_exact"])
                    rbos.append(rbo_score(a["selected_unblinded"], b["selected_unblinded"]))
                    t = shared_kendall_tau(a["selected_unblinded"], b["selected_unblinded"])
                    if t is not None:
                        taus.append(t)
            return {
                "n_pairs": len(js),
                "mean_jaccard": round(float(np.mean(js)), 4) if js else None,
                "sd_jaccard": round(float(np.std(js, ddof=1)), 4) if len(js) > 1 else None,
                "range_jaccard": [round(min(js), 4), round(max(js), 4)] if js else None,
                "mean_rbo": round(float(np.mean(rbos)), 4) if rbos else None,
                "mean_shared_kendall_tau": round(float(np.mean(taus)), 4) if taus else None,
            }

        # Decompose within-map vs between-map pairwise Jaccard for blinded_genes_and_drugs (5 maps x 3 reps)
        within_j, between_j = [], []
        for i in range(len(b_gd)):
            for j in range(i + 1, len(b_gd)):
                jv = exact_jaccard_detail(b_gd[i]["selected_unblinded"], b_gd[j]["selected_unblinded"])["jaccard_exact"]
                if b_gd[i]["map_id"] == b_gd[j]["map_id"]:
                    within_j.append(jv)
                else:
                    between_j.append(jv)

        # Direct paired M54 contrast: blinded_genes_only (rep1) vs blinded_genes_and_drugs (rep1) on IDENTICAL map_id
        paired_m54 = []
        b_gd_rep1 = {r["map_id"]: r for r in b_gd if r["rep"] == 1}
        for r_go in b_go:
            r_gd = b_gd_rep1.get(r_go["map_id"])
            if r_gd:
                det = exact_jaccard_detail(r_go["selected_unblinded"], r_gd["selected_unblinded"])
                paired_m54.append({
                    "map_id": r_go["map_id"],
                    "jaccard_exact": round(det["jaccard_exact"], 4),
                    "rbo": rbo_score(r_go["selected_unblinded"], r_gd["selected_unblinded"]),
                    "kendall_tau": shared_kendall_tau(r_go["selected_unblinded"], r_gd["selected_unblinded"]),
                    "n_intersection": det["n_intersection"],
                    "added_when_drugs_visible": det["only_in_a"],
                    "removed_when_drugs_visible": det["only_in_b"],
                })

        # Gene selection frequency: normal vs blinded_genes_and_drugs (exact ins & outs)
        norm_freq: dict[str, int] = {}
        for r in normals:
            for g in r["selected_unblinded"]:
                norm_freq[g] = norm_freq.get(g, 0) + 1
        bld_freq: dict[str, int] = {}
        for r in b_gd:
            for g in r["selected_unblinded"]:
                bld_freq[g] = bld_freq.get(g, 0) + 1

        summary[f"{dis}__{mod}"] = {
            "disease": dis,
            "model": mod,
            "counts": {
                "normal": len(normals),
                "blinded_genes_and_drugs": len(b_gd),
                "blinded_genes_only": len(b_go),
                "blinded_genes_with_family": len(b_fam),
            },
            "normal_internal_stability": _pairwise_j_rbo(normals),
            "blinded_gd_internal_stability": _pairwise_j_rbo(b_gd),
            "map_independence_decomposition": {
                "within_same_map_n_pairs": len(within_j),
                "within_same_map_mean_jaccard": round(float(np.mean(within_j)), 4) if within_j else None,
                "between_different_maps_n_pairs": len(between_j),
                "between_different_maps_mean_jaccard": round(float(np.mean(between_j)), 4) if between_j else None,
                "delta_within_minus_between": round(float(np.mean(within_j) - np.mean(between_j)), 4) if (within_j and between_j) else None,
            },
            "normal_vs_blinded_genes_and_drugs": _cross_j_rbo(normals, b_gd),
            "normal_vs_blinded_genes_only": _cross_j_rbo(normals, b_go),
            "normal_vs_blinded_genes_with_family": _cross_j_rbo(normals, b_fam),
            "direct_paired_m54_drugs_visible_vs_blinded_same_map": {
                "n_maps": len(paired_m54),
                "mean_jaccard": round(float(np.mean([x["jaccard_exact"] for x in paired_m54])), 4) if paired_m54 else None,
                "mean_rbo": round(float(np.mean([x["rbo"] for x in paired_m54])), 4) if paired_m54 else None,
                "per_map": paired_m54,
            },
            "clinical_targets_mean_per_k10": {
                "normal": round(float(np.mean([r["n_clinical_targets"] for r in normals])), 2) if normals else None,
                "blinded_genes_and_drugs": round(float(np.mean([r["n_clinical_targets"] for r in b_gd])), 2) if b_gd else None,
                "blinded_genes_only": round(float(np.mean([r["n_clinical_targets"] for r in b_go])), 2) if b_go else None,
                "blinded_genes_with_family": round(float(np.mean([r["n_clinical_targets"] for r in b_fam])), 2) if b_fam else None,
            },
            "normal_gene_frequency": dict(sorted(norm_freq.items(), key=lambda kv: (-kv[1], kv[0]))),
            "blinded_gd_gene_frequency": dict(sorted(bld_freq.items(), key=lambda kv: (-kv[1], kv[0]))),
        }

    # Cross-model comparison (Claude vs Codex) on identical disease & condition
    cross_model: dict[str, Any] = {}
    for dis in ("uc", "ccrcc"):
        for cond in ("normal", "blinded_genes_and_drugs"):
            cl = [r for r in runs if r["disease"] == dis and r["condition"] == cond and r["model_requested"] == "claude-sonnet-5-5"]
            cx = [r for r in runs if r["disease"] == dis and r["condition"] == cond and r["model_requested"] == "gpt-6.3-astra"]
            js = [exact_jaccard_detail(a["selected_unblinded"], b["selected_unblinded"])["jaccard_exact"] for a in cl for b in cx]
            rbos = [rbo_score(a["selected_unblinded"], b["selected_unblinded"]) for a in cl for b in cx]
            cross_model[f"{dis}__{cond}"] = {
                "n_pairs": len(js),
                "mean_jaccard": round(float(np.mean(js)), 4) if js else None,
                "range_jaccard": [round(min(js), 4), round(max(js), 4)] if js else None,
                "mean_rbo": round(float(np.mean(rbos)), 4) if rbos else None,
            }

    return {"per_disease_model": summary, "cross_model_claude_vs_codex": cross_model}
