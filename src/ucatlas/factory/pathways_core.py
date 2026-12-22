"""Reusable Pathways over-representation analysis (Reactome CC0) strictly separated from TF activity inference.

Downloads and caches official Reactome human GMT (CC0 1.0 Public Domain) with SHA-256 provenance,
runs exact one-sided Fisher tests with within-collection BH FDR correction on the fixed measured
universe, reports null results and limitations, and never labels ORA enrichment as causal activation.
"""
from __future__ import annotations

import hashlib
import io
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy import stats as sp_stats

REACTOME_GMT_ZIP_URL = "https://reactome.org/download/current/ReactomePathways.gmt.zip"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_gmt_text(text: str, *, collection: str = "Reactome") -> list[dict[str, Any]]:
    """Parse a standard GMT file into deterministic pathway records ({id, name, genes, collection})."""
    sets: list[dict[str, Any]] = []
    for line in text.splitlines():
        parts = line.rstrip("\r\n").split("\t")
        if len(parts) < 3:
            continue
        name = parts[0].strip()
        pid = parts[1].strip() or name
        genes = sorted({g.strip().upper() for g in parts[2:] if g.strip()})
        if name and genes:
            sets.append({"id": pid, "name": name, "genes": genes, "collection": collection})
    return sets


def load_or_fetch_reactome_gmt(
    cache_dir: Path,
    *,
    timeout: int = 60,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Download and cache ReactomePathways.gmt.zip (CC0 1.0) and parse human R-HSA pathways."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    zip_path = cache_dir / "ReactomePathways.gmt.zip"
    if zip_path.exists():
        raw = zip_path.read_bytes()
        source = f"cached:{zip_path.name} ({REACTOME_GMT_ZIP_URL})"
    else:
        resp = requests.get(REACTOME_GMT_ZIP_URL, timeout=timeout)
        resp.raise_for_status()
        raw = resp.content
        zip_path.write_bytes(raw)
        source = REACTOME_GMT_ZIP_URL

    digest = _sha256_bytes(raw)
    with zipfile.ZipFile(io.BytesIO(raw)) as zf:
        gmt_names = [n for n in zf.namelist() if n.lower().endswith(".gmt")]
        if not gmt_names:
            raise ValueError("ReactomePathways.gmt.zip contains no .gmt file")
        gmt_text = zf.read(gmt_names[0]).decode("utf-8", errors="replace")

    all_sets = parse_gmt_text(gmt_text, collection="Reactome")
    human_sets = [s for s in all_sets if str(s["id"]).startswith("R-HSA-") or not str(s["id"]).startswith("R-")]
    checksum = {
        "name": zip_path.name,
        "source": source,
        "bytes": len(raw),
        "sha256": digest,
        "license": "CC0 1.0 (Reactome)",
    }
    return human_sets, checksum


def run_pathway_ora(
    *,
    up_genes: list[str],
    down_genes: list[str],
    universe_genes: list[str],
    gene_sets: list[dict[str, Any]],
    collection_name: str = "Reactome",
    collection_version: str = "current",
    collection_license: str = "CC0 1.0 (Reactome)",
    min_set_size: int = 10,
    max_set_size: int = 500,
    top_n_per_direction: int = 20,
) -> dict[str, Any]:
    """Run exact Fisher ORA separately for upregulated and downregulated genes with within-family BH FDR."""
    univ = {g.strip().upper() for g in universe_genes if g and g.strip()}
    N = len(univ)
    up_set = {g.strip().upper() for g in up_genes if g} & univ
    down_set = {g.strip().upper() for g in down_genes if g} & univ

    eligible_sets: list[tuple[dict[str, Any], set[str]]] = []
    for gs in gene_sets:
        gs_in_u = set(gs["genes"]) & univ
        if min_set_size <= len(gs_in_u) <= max_set_size:
            eligible_sets.append((gs, gs_in_u))

    def _test_direction(query_set: set[str], direction: str) -> dict[str, Any]:
        n_q = len(query_set)
        if n_q == 0 or N == 0 or not eligible_sets:
            return {
                "direction": direction,
                "query_size": n_q,
                "universe_size": N,
                "sets_tested": len(eligible_sets),
                "significant_count": 0,
                "rows": [],
                "null_examples": [],
            }
        raw_rows: list[dict[str, Any]] = []
        pvals: list[float] = []
        for gs, gs_u in eligible_sets:
            M = len(gs_u)
            ov = sorted(query_set & gs_u)
            k = len(ov)
            # 2x2 contingency table: [[in_q_and_set, in_set_not_q], [in_q_not_set, neither]]
            a = k
            b = M - k
            c = n_q - k
            d = max(0, N - M - c)
            odds, pval = sp_stats.fisher_exact([[a, b], [c, d]], alternative="greater")
            expected = (n_q * M) / N if N else 0.0
            fold_enr = (k / expected) if expected > 0 else 0.0
            pvals.append(float(np.clip(pval, 1e-300, 1.0)))
            raw_rows.append({
                "pathway_id": gs["id"],
                "pathway_name": gs["name"],
                "collection": gs.get("collection", collection_name),
                "version": collection_version,
                "direction": direction,
                "set_size_total": len(gs["genes"]),
                "set_size_in_universe": M,
                "overlap_n": k,
                "coverage": round(k / M, 4) if M else 0.0,
                "expected": round(expected, 2),
                "fold_enrichment": round(fold_enr, 3),
                "odds_ratio": round(float(odds), 3) if np.isfinite(odds) else 999.0,
                "pvalue": float(np.clip(pval, 1e-300, 1.0)),
                "overlap_genes": ov[:20],
            })
        padj = sp_stats.false_discovery_control(np.array(pvals, dtype=float), method="bh")
        for r, q in zip(raw_rows, padj):
            r["padj"] = float(q)
            r["significant"] = bool(q < 0.05 and r["overlap_n"] >= 3)

        raw_rows.sort(key=lambda r: (r["padj"], r["pvalue"], -r["overlap_n"], r["pathway_id"]))
        sig_rows = [r for r in raw_rows if r["significant"]]
        null_rows = [r for r in raw_rows if not r["significant"] and r["overlap_n"] > 0][:5]
        return {
            "direction": direction,
            "query_size": n_q,
            "universe_size": N,
            "sets_tested": len(raw_rows),
            "significant_count": len(sig_rows),
            "rows": (sig_rows[:top_n_per_direction] if sig_rows else raw_rows[:min(10, top_n_per_direction)]),
            "null_examples": null_rows,
        }

    up_res = _test_direction(up_set, "upregulated")
    down_res = _test_direction(down_set, "downregulated")

    return {
        "method": "One-sided Fisher exact over-representation analysis (ORA) with within-direction Benjamini-Hochberg FDR",
        "collection": collection_name,
        "version": collection_version,
        "license": collection_license,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "universe_size": N,
        "size_filter": {"min_set_size": min_set_size, "max_set_size": max_set_size},
        "multiple_testing_policy": (
            "BH FDR applied independently within each (collection, direction) test family; collections are never mixed silently."
        ),
        "limitations": [
            "ORA detects statistical enrichment of differentially expressed genes in curated pathway memberships; it does NOT establish causal pathway activation.",
            "MSigDB Hallmark is not bundled by default due to separate redistribution terms; Reactome (CC0 1.0) is used as the default open collection.",
        ],
        "upregulated": up_res,
        "downregulated": down_res,
        "tf_activity": {
            "available": False,
            "method": None,
            "status_reason": (
                "No transcription-factor activity inference (e.g., CollecTRI/decoupler ULM) was executed in this build. "
                "Pathway enrichment above is strictly separated from TF activity."
            ),
        },
    }
