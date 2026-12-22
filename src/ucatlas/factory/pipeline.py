"""Universal Atlas Core deterministic pipeline (Block 8).

Separates:
  1. Config validation & content-bound approval / draft-preview gate
  2. Raw data ingestion with SHA-256 provenance & cross-cohort overlap audit
  3. HGNC versioned symbol resolution & explicit protein-coding target universe
  4. Multi-profile scoring (no silent missing-as-zero redistribution) + 1,000 Dirichlet sensitivity draws
  5. Optional enrichment layers (Reactome ORA, Open Targets tractability/safety/repurposing, STRING, AlphaFold 3D)
  6. Optional reviewed parquet connectors (sc_summary, spatial_summary, proteomics_de, mr_results, treatment_response)
  7. Thresholded 0..max_per_list editorial selection (`ucatlas.decision`) & deterministic verification (`Verifier`)
  8. Pure offline rendering (`report.html` + optional `site/` split static bundle)
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import yaml
from scipy import stats as sp_stats

from .. import decision as decision_mod
from .. import verify as verify_mod
from ..atlas_app.adapters import DraftClaim
from ..atlas_app.builder import validate_atlas_dir
from ..atlas_app.contracts import AtlasFileEntry, AtlasManifest, SUPPORTED_SCHEMA_VERSION
from ..atlas_app.packages import PackageManager
from ..atlas_app.store import ReadOnlyAtlasStore, sha256_file
from ..atlas_app.verification import verify_claims_against_store
from ..graph import GraphStore, evidence_id
from .config_schema import (
    CANONICAL_LAYER_NAMES,
    AtlasFactoryConfig,
    CohortSpec,
    RankingProfileSpec,
    compute_config_content_sha256,
    validate_atlas_config,
)
from .connectors import CONNECTOR_TO_LAYER, validate_and_load_connector
from .contracts import (
    IMPLEMENTED_CORE_LAYERS,
    CoverageSummary,
    LayerLifecycleRecord,
    LayerProvenance,
    PresentationModuleRecord,
)
from .discover import OT_GRAPHQL
from .hgnc import HGNCReference, load_or_fetch_hgnc
from .lights import CATEGORY_DEFINITIONS, build_candidate_lights
from .network_core import build_cytoscape_network, fetch_string_interactions
from .opentargets_core import fetch_ot_target_details, parse_target_profile
from .pathways_core import load_or_fetch_reactome_gmt, parse_gmt_text, run_pathway_ora
from .proteins3d_core import fetch_alphafold_structures, package_proteins_payload
from .render_modular import render_modular_report
from .stability import run_dirichlet_sensitivity, score_and_check_reconciliation


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _geo_series_prefix(acc: str) -> str:
    return re.sub(r"\d{1,3}$", "nnn", acc)


def _download_cached(url: str, cache_path: Path, timeout: int = 60) -> tuple[bytes, str, str]:
    """Download URL with persistent cache; returns (raw_bytes, sha256, origin_mode: 'cache'|'live')."""
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        raw = cache_path.read_bytes()
        mode = "cache"
    else:
        resp = requests.get(url, timeout=timeout)
        resp.raise_for_status()
        raw = resp.content
        cache_path.write_bytes(raw)
        mode = "live"
    return raw, _sha256_bytes(raw), mode


def _load_gpl_probe_map(gpl_id: str, cache_dir: Path) -> tuple[dict[str, str], dict[str, Any]]:
    prefix = _geo_series_prefix(gpl_id)
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    raw, digest, mode = _download_cached(url, cache_dir / f"{gpl_id}.annot.gz")
    text = gzip.decompress(raw).decode("utf-8", errors="replace")

    probe_map: dict[str, str] = {}
    in_table = False
    header: list[str] = []
    sym_idx = -1
    for line in text.splitlines():
        if line.startswith("!platform_table_begin"):
            in_table = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if not in_table:
            continue
        parts = line.split("\t")
        if not header:
            header = [h.strip() for h in parts]
            for i, col in enumerate(header):
                if col.lower() in ("gene symbol", "symbol", "gene_symbol"):
                    sym_idx = i
                    break
            continue
        if sym_idx < 0 or len(parts) <= sym_idx:
            continue
        pid = parts[0].strip()
        raw_sym = parts[sym_idx].strip()
        if not pid or not raw_sym or raw_sym in ("---", "NA"):
            continue
        sym = raw_sym.split("///")[0].strip().upper()
        if re.fullmatch(r"[A-Z][A-Z0-9-]{1,22}", sym):
            probe_map[pid] = sym
    return probe_map, {
        "name": f"{gpl_id}.annot.gz",
        "source": url,
        "fetch_mode": mode,
        "bytes": len(raw),
        "sha256": digest,
    }


def _normalize_rna_counts(df_counts: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """DESeq2-style median-of-ratios size-factor normalization + log2(norm + 1) on raw RNA-seq counts."""
    mat = df_counts.apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    # Filter low-count genes (count >= 5 in at least max(3, 10% of samples))
    min_samp = max(3, int(round(0.10 * mat.shape[1])))
    keep = (mat >= 5.0).sum(axis=1) >= min_samp
    mat = mat.loc[keep]
    arr = mat.to_numpy(dtype=float)
    # Geometric mean reference across positive-everywhere genes (fallback to library-size CPM if sparse)
    pos_mask = np.all(arr > 0, axis=1)
    if int(pos_mask.sum()) >= 500:
        log_arr = np.log(arr[pos_mask])
        log_geo = np.mean(log_arr, axis=1, keepdims=True)
        size_factors = np.exp(np.median(log_arr - log_geo, axis=0))
        size_factors = np.where((size_factors > 0) & np.isfinite(size_factors), size_factors, 1.0)
        norm = arr / size_factors[None, :]
        method = "median_of_ratios_log2p1"
    else:
        lib = arr.sum(axis=0)
        med_lib = float(np.median(lib[lib > 0])) if np.any(lib > 0) else 1e6
        size_factors = np.where(lib > 0, lib / med_lib, 1.0)
        norm = arr / size_factors[None, :]
        method = "library_size_log2p1"
    out = pd.DataFrame(np.log2(norm + 1.0), index=mat.index, columns=mat.columns)
    return out, {
        "method": method,
        "genes_raw": int(df_counts.shape[0]),
        "genes_after_filter": int(out.shape[0]),
        "n_samples": int(out.shape[1]),
        "size_factor_min": round(float(np.min(size_factors)), 4),
        "size_factor_max": round(float(np.max(size_factors)), 4),
    }


def _match_contrast_indices(
    sample_meta: list[str],
    case_pattern: str,
    control_pattern: str,
    min_samples_per_group: int,
    label: str,
) -> tuple[list[int], list[int], list[int]]:
    case_re = re.compile(case_pattern, re.I)
    ctrl_re = re.compile(control_pattern, re.I)
    case_idx: list[int] = []
    ctrl_idx: list[int] = []
    excluded_idx: list[int] = []
    for i, meta in enumerate(sample_meta):
        is_ctrl = bool(ctrl_re.search(meta))
        is_case = bool(case_re.search(meta))
        if is_ctrl and not is_case:
            ctrl_idx.append(i)
        elif is_case and not is_ctrl:
            case_idx.append(i)
        else:
            excluded_idx.append(i)
    if len(case_idx) < min_samples_per_group or len(ctrl_idx) < min_samples_per_group:
        raise ValueError(
            f"{label}: matched {len(case_idx)} case and {len(ctrl_idx)} control samples "
            f"(need >= {min_samples_per_group} per group). Check case_pattern/control_pattern."
        )
    return case_idx, ctrl_idx, excluded_idx


def _parse_geo_series_matrix(
    spec: CohortSpec,
    cache_dir: Path,
) -> tuple[pd.DataFrame, list[int], list[int], dict[str, Any], list[dict[str, Any]]]:
    """Download and parse GEO series_matrix.txt.gz (and optional supplementary RNA-seq count matrix)."""
    prefix = _geo_series_prefix(spec.gse_id)
    fname = f"{spec.gse_id}_series_matrix.txt.gz"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{spec.gse_id}/matrix/{fname}"
    raw, digest, mode = _download_cached(url, cache_dir / fname)
    checksums = [{
        "name": fname,
        "source": url,
        "fetch_mode": mode,
        "bytes": len(raw),
        "sha256": digest,
    }]

    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    sample_titles: list[str] = []
    sample_gsms: list[str] = []
    sample_chars: list[list[str]] = []
    gpl_id = spec.platform
    pubweds: list[str] = []
    institutes: list[str] = []
    relations: list[str] = []
    table_lines: list[str] = []
    in_table = False

    for line in text.splitlines():
        if line.startswith("!Series_platform_id") and not gpl_id:
            parts = [p.strip('"') for p in line.split("\t")[1:] if p.strip('"')]
            if parts:
                gpl_id = parts[0]
        elif line.startswith("!Series_pubmed_id"):
            pubweds.extend(p.strip('"') for p in line.split("\t")[1:] if p.strip('"'))
        elif line.startswith("!Series_contact_institute"):
            institutes.extend(p.strip('"') for p in line.split("\t")[1:] if p.strip('"'))
        elif line.startswith("!Series_relation"):
            relations.extend(p.strip('"') for p in line.split("\t")[1:] if p.strip('"'))
        elif line.startswith("!Sample_geo_accession"):
            sample_gsms = [p.strip('"') for p in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            sample_titles = [p.strip('"') for p in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            sample_chars.append([p.strip('"') for p in line.split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            in_table = True
            continue
        elif line.startswith("!series_matrix_table_end"):
            break
        elif in_table:
            table_lines.append(line)

    n_samples = len(sample_titles)
    sample_meta: list[str] = []
    for i in range(n_samples):
        bits = [sample_titles[i]] + [row[i] for row in sample_chars if i < len(row)]
        sample_meta.append(" | ".join(bits))

    case_idx, ctrl_idx, excluded_idx = _match_contrast_indices(
        sample_meta,
        spec.case_pattern,
        spec.control_pattern,
        spec.min_samples_per_group,
        spec.gse_id,
    )

    scale_note = "log2_input"
    norm_meta: dict[str, Any] | None = None
    if spec.count_matrix_url:
        cm_name = Path(spec.count_matrix_url.split("?")[0]).name or f"{spec.gse_id}_counts.txt.gz"
        cm_raw, cm_digest, cm_mode = _download_cached(spec.count_matrix_url, cache_dir / cm_name, timeout=120)
        cm_text = gzip.decompress(cm_raw).decode("utf-8", errors="replace") if cm_name.endswith(".gz") else cm_raw.decode("utf-8", errors="replace")
        df_raw = pd.read_csv(io.StringIO(cm_text), sep="\t", index_col=0)
        df_raw.index = df_raw.index.astype(str).str.strip().str.strip('"')
        if df_raw.shape[1] != n_samples:
            raise ValueError(
                f"{spec.gse_id}: supplementary count matrix has {df_raw.shape[1]} columns, "
                f"but GEO series matrix has {n_samples} samples."
            )
        checksums.append({
            "name": cm_name,
            "source": spec.count_matrix_url,
            "fetch_mode": cm_mode,
            "bytes": len(cm_raw),
            "sha256": cm_digest,
            "dimensions": {"rows": int(df_raw.shape[0]), "cols": int(df_raw.shape[1])},
        })
        # Deduplicate gene symbols keeping highest mean expression
        df_raw = df_raw.apply(pd.to_numeric, errors="coerce").dropna(how="all")
        df_raw.index = df_raw.index.astype(str).str.upper()
        if df_raw.index.duplicated().any():
            df_raw["__mean__"] = df_raw.mean(axis=1, skipna=True)
            df_raw = df_raw.sort_values("__mean__", ascending=False)
            df_raw = df_raw[~df_raw.index.duplicated(keep="first")].drop(columns=["__mean__"])
        if spec.count_matrix_format == "log2":
            df = df_raw
            scale_note = "log2_supplementary_matrix"
        else:
            df, norm_meta = _normalize_rna_counts(df_raw)
            scale_note = f"RNA-seq {norm_meta['method']}"
    else:
        df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0)
        df.index = df.index.astype(str).str.strip('"')
        df = df.apply(pd.to_numeric, errors="coerce").dropna(how="all")
        checksums[0]["dimensions"] = {"rows": int(df.shape[0]), "cols": int(df.shape[1])}

        if gpl_id and gpl_id.startswith("GPL"):
            probe_map, gpl_ck = _load_gpl_probe_map(gpl_id, cache_dir)
            checksums.append(gpl_ck)
            genes = df.index.map(probe_map)
            df = df[genes.notna()].copy()
            df["__gene__"] = genes[genes.notna()].values
            df["__var__"] = df.iloc[:, :n_samples].var(axis=1, skipna=True)
            df = df.sort_values("__var__", ascending=False).drop_duplicates("__gene__").set_index("__gene__")
            df = df.drop(columns=["__var__"])

        vals = df.to_numpy(dtype=float)
        finite = vals[np.isfinite(vals)]
        if finite.size and np.nanpercentile(finite, 99) > 50 and np.nanmin(finite) >= 0:
            df = np.log2(df.clip(lower=0.0) + 1.0)
            scale_note = "log2(intensity + 1) transformed"

    # Secondary contrasts (computed on the exact same matrix, never mixed into primary meta-analysis)
    secondary_results: list[dict[str, Any]] = []
    for sc in spec.secondary_contrasts:
        sc_case, sc_ctrl, _ = _match_contrast_indices(
            sample_meta,
            sc.case_pattern,
            sc.control_pattern,
            sc.min_samples_per_group,
            f"{spec.gse_id}:{sc.key}",
        )
        sc_de = _compute_cohort_de(df, sc_case, sc_ctrl)
        secondary_results.append({
            "key": sc.key,
            "label": sc.label,
            "control_type": sc.control_type,
            "notes": sc.notes,
            "n_case": len(sc_case),
            "n_control": len(sc_ctrl),
            "genes_tested": int(len(sc_de)),
            "genes_sig": int(sc_de["significant"].sum()),
            "de": sc_de,
        })

    included_gsms = [sample_gsms[i] for i in (case_idx + ctrl_idx) if i < len(sample_gsms)]
    series_meta = {
        "platform": gpl_id or "GEO",
        "role": spec.role,
        "total_series_samples": n_samples,
        "excluded_non_contrast_samples": len(excluded_idx),
        "patient_count_known": False,
        "patient_note": "GEO series matrix lists sample-level GSM records without separate donor IDs; 1 sample = 1 biopsy assumed unless donor overlap is documented.",
        "scale_unit": f"log2 expression ({scale_note})",
        "normalization": norm_meta,
        "pubmed_ids": sorted(set(pubweds)),
        "institutes": sorted(set(institutes)),
        "relations": sorted(set(relations)),
        "included_gsms": included_gsms,
        "secondary_contrasts": secondary_results,
    }
    return df, case_idx, ctrl_idx, series_meta, checksums


def _compute_cohort_de(df: pd.DataFrame, case_idx: list[int], ctrl_idx: list[int]) -> pd.DataFrame:
    """Deterministic Welch t-test + BH FDR on log2 expression matrix (rows=genes, cols=samples)."""
    mat = df.to_numpy(dtype=float)
    x_case = mat[:, case_idx]
    x_ctrl = mat[:, ctrl_idx]

    mean_case = np.nanmean(x_case, axis=1)
    mean_ctrl = np.nanmean(x_ctrl, axis=1)
    log2fc = mean_case - mean_ctrl
    var_case = np.nanvar(x_case, axis=1, ddof=1)
    var_ctrl = np.nanvar(x_ctrl, axis=1, ddof=1)
    n_case = np.sum(np.isfinite(x_case), axis=1)
    n_ctrl = np.sum(np.isfinite(x_ctrl), axis=1)
    se = np.sqrt(var_case / np.maximum(n_case, 1) + var_ctrl / np.maximum(n_ctrl, 1))

    res = sp_stats.ttest_ind(x_case, x_ctrl, axis=1, equal_var=False, nan_policy="omit")
    pvals = np.asarray(res.pvalue, dtype=float)

    valid = np.isfinite(log2fc) & np.isfinite(se) & (se > 0) & np.isfinite(pvals) & (n_case >= 2) & (n_ctrl >= 2)
    out = pd.DataFrame({
        "gene": df.index.astype(str)[valid],
        "log2fc": log2fc[valid],
        "se": se[valid],
        "pvalue": np.clip(pvals[valid], 1e-300, 1.0),
        "n_case": n_case[valid].astype(int),
        "n_control": n_ctrl[valid].astype(int),
    })
    out["padj"] = sp_stats.false_discovery_control(out["pvalue"].to_numpy(float), method="bh")
    out["significant"] = (out["padj"] < 0.05) & (out["log2fc"].abs() >= 0.5)
    return out.sort_values("padj").reset_index(drop=True)


def _meta_analyze(cohort_des: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """DerSimonian-Laird random-effects meta-analysis across cohorts."""
    by_gene: dict[str, list[tuple[str, float, float, float, bool]]] = {}
    for gse, df in cohort_des.items():
        for row in df.itertuples(index=False):
            by_gene.setdefault(str(row.gene), []).append(
                (gse, float(row.log2fc), float(row.se), float(row.padj), bool(row.significant))
            )

    rows: list[dict[str, Any]] = []
    for gene, items in by_gene.items():
        eff = np.array([x[1] for x in items], dtype=float)
        se = np.array([max(x[2], 1e-6) for x in items], dtype=float)
        k = len(items)
        if k == 1:
            mu, se_mu, i2 = float(eff[0]), float(se[0]), 0.0
        else:
            w = 1.0 / (se ** 2)
            mu_fe = float(np.sum(w * eff) / np.sum(w))
            q = float(np.sum(w * (eff - mu_fe) ** 2))
            c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
            tau2 = max(0.0, (q - (k - 1)) / c) if c > 0 else 0.0
            w_re = 1.0 / (se ** 2 + tau2)
            mu = float(np.sum(w_re * eff) / np.sum(w_re))
            se_mu = float(math.sqrt(1.0 / np.sum(w_re)))
            i2 = max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0
        z = mu / max(se_mu, 1e-9)
        pval = float(2.0 * sp_stats.norm.sf(abs(z)))
        n_up = sum(1 for x in items if x[4] and x[1] > 0)
        n_down = sum(1 for x in items if x[4] and x[1] < 0)
        rows.append({
            "gene": gene,
            "log2fc": mu,
            "se": se_mu,
            "pvalue": max(pval, 1e-300),
            "i2": round(i2, 4),
            "cohorts": k,
            "cohorts_significant_up": n_up,
            "cohorts_significant_down": n_down,
            "has_contradiction": bool(n_up > 0 and n_down > 0),
        })

    meta = pd.DataFrame(rows)
    if meta.empty:
        return meta
    meta["padj"] = sp_stats.false_discovery_control(meta["pvalue"].to_numpy(float), method="bh")
    meta["significant"] = (meta["padj"] < 0.05) & (meta["log2fc"].abs() >= 0.5)
    return meta.sort_values("padj").reset_index(drop=True)


def _fetch_open_targets_data(ot_id: str, cache_dir: Path, timeout: int = 30) -> tuple[dict[str, Any], dict[str, Any]]:
    cache_path = cache_dir / f"opentargets_{ot_id}.json"
    if cache_path.exists():
        raw = cache_path.read_bytes()
        mode = "cache"
    else:
        q = """
        query($id: String!) {
          disease(efoId: $id) {
            id
            name
            associatedTargets(page: {index: 0, size: 500}) {
              rows {
                score
                target { id approvedSymbol }
                datatypeScores { id score }
              }
            }
            drugAndClinicalCandidates {
              count
              rows {
                maxClinicalStage
                drug {
                  id
                  name
                  maximumClinicalStage
                  mechanismsOfAction {
                    rows {
                      targets { approvedSymbol }
                    }
                  }
                }
              }
            }
          }
        }
        """
        resp = requests.post(OT_GRAPHQL, json={"query": q, "variables": {"id": ot_id}}, timeout=timeout)
        resp.raise_for_status()
        raw = resp.content
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(raw)
        mode = "live"
    data = (json.loads(raw.decode("utf-8")).get("data") or {}).get("disease") or {}
    return data, {
        "name": cache_path.name,
        "source": f"{OT_GRAPHQL} ({ot_id})",
        "fetch_mode": mode,
        "bytes": len(raw),
        "sha256": _sha256_bytes(raw),
    }


def _fetch_uniprot_batch(genes: list[str], cache_dir: Path, timeout: int = 30) -> tuple[dict[str, dict[str, Any]], dict[str, Any] | None]:
    if not genes:
        return {}, None
    cache_path = cache_dir / "uniprot_top.json"
    if cache_path.exists():
        raw = cache_path.read_bytes()
        mode = "cache"
    else:
        query_terms = " OR ".join(f"gene_exact:{g}" for g in genes[:35])
        url = "https://rest.uniprot.org/uniprotkb/search"
        resp = requests.get(
            url,
            params={
                "query": f"({query_terms}) AND organism_id:9606 AND reviewed:true",
                "format": "json",
                "size": 50,
            },
            timeout=timeout,
        )
        resp.raise_for_status()
        raw = resp.content
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_bytes(raw)
        mode = "live"
    body = json.loads(raw.decode("utf-8"))
    out: dict[str, dict[str, Any]] = {}
    for entry in body.get("results") or []:
        acc = entry.get("primaryAccession")
        gnames = entry.get("genes") or []
        sym = ((gnames[0].get("geneName") or {}).get("value") or "").upper() if gnames else ""
        pname = (
            ((entry.get("proteinDescription") or {}).get("recommendedName") or {})
            .get("fullName", {})
            .get("value", "")
        )
        if sym and acc and sym not in out:
            out[sym] = {
                "gene": sym,
                "accession": acc,
                "protein_name": pname,
                "url": f"https://www.uniprot.org/uniprotkb/{acc}",
            }
    return out, {
        "name": cache_path.name,
        "source": "https://rest.uniprot.org/uniprotkb/search",
        "fetch_mode": mode,
        "bytes": len(raw),
        "sha256": _sha256_bytes(raw),
    }


def _audit_cohort_overlaps(cohort_summaries: list[dict[str, Any]]) -> dict[str, Any]:
    """Detect duplicate GSM sample accessions or shared publications / multicenter affiliations across cohorts."""
    gsm_to_cohorts: dict[str, list[str]] = {}
    pmid_to_cohorts: dict[str, list[str]] = {}
    affiliations: list[str] = []

    for co in cohort_summaries:
        gse = co["gse_id"]
        for gsm in (co.get("included_gsms") or []):
            gsm_to_cohorts.setdefault(gsm, []).append(gse)
        for pm in (co.get("pubmed_ids") or []):
            pmid_to_cohorts.setdefault(pm, []).append(gse)
        for rel in (co.get("relations") or []):
            if "affiliated" in rel.lower():
                affiliations.append(f"{gse}: {rel}")

    dup_gsms = {g: cs for g, cs in gsm_to_cohorts.items() if len(cs) > 1}
    shared_pmids = {pm: cs for pm, cs in pmid_to_cohorts.items() if len(cs) > 1}
    notes: list[str] = []
    if dup_gsms:
        notes.append(f"WARNING: {len(dup_gsms)} GSM accession(s) appear in multiple cohorts: {list(dup_gsms.items())[:5]}.")
    else:
        notes.append("No duplicate GEO sample (GSM) accessions detected across included cohorts.")
    if shared_pmids:
        for pm, cs in shared_pmids.items():
            notes.append(
                f"Multicenter/shared publication note: cohorts {', '.join(cs)} share PubMed ID {pm} "
                "(distinct recruitment centers and distinct GSM accessions; not completely independent publications)."
            )
    if affiliations:
        notes.extend(affiliations)

    return {
        "duplicate_gsm_count": len(dup_gsms),
        "duplicate_gsms": dup_gsms,
        "shared_pubweds": shared_pmids,
        "affiliations": affiliations,
        "notes": notes,
    }


def _is_eligible(
    row: dict[str, Any],
    profile: RankingProfileSpec,
    index_drugged: set[str],
    other_drugged: set[str],
    any_drugged: set[str],
) -> bool:
    if row["score"] < profile.min_score:
        return False
    if abs(row["meta_log2fc"]) < profile.min_abs_log2fc:
        return False
    if row["meta_padj"] > profile.max_padj:
        return False
    if row["n_cohorts_sig"] < profile.min_cohorts_sig:
        return False
    g = row["gene"]
    if profile.require_undrugged and g in any_drugged:
        return False
    if profile.require_clinical_drug and g not in index_drugged:
        return False
    if profile.require_other_disease_drug and (g not in other_drugged or g in index_drugged):
        return False
    if profile.require_genetic_support and (row.get("ot_genetic") is None or float(row["ot_genetic"]) <= 0.0):
        return False
    return True


def build_atlas_from_config(
    config_path: Path | str,
    *,
    output_dir: Path | None = None,
    install_home: Path | None = None,
    offline_inputs: dict[str, Any] | None = None,
    allow_draft_preview: bool = False,
    emit_split_site: bool = False,
    cache_dir_override: Path | None = None,
) -> dict[str, Any]:
    """Build a verified multi-omics atlas package, coverage.json, decisions.json, and 100%-offline report.html.

    Production gate (`allow_draft_preview=False`): refuses to run unless human approval is signed
    and matches the exact config content SHA-256.
    Draft preview mode (`allow_draft_preview=True`): builds an explicitly watermarked technical draft
    without faking or bypassing production approval.
    """
    cfg_path = Path(config_path).resolve()
    val = validate_atlas_config(cfg_path)
    if not val["ready_to_build"]:
        if allow_draft_preview and val.get("draft_preview_allowed"):
            build_mode = "draft_preview"
        else:
            raise PermissionError(
                f"Build blocked by Atlas Factory gate for {cfg_path}: {val['issues']}"
            )
    else:
        build_mode = "approved_production"

    cfg = AtlasFactoryConfig.model_validate(yaml.safe_load(cfg_path.read_text(encoding="utf-8")))
    content_hash = compute_config_content_sha256(cfg)
    out_dir = Path(output_dir).resolve() if output_dir else cfg_path.parent
    pkg_dir = out_dir / "package"
    cache_dir = Path(cache_dir_override).resolve() if cache_dir_override else (out_dir / "cache")
    pkg_dir.mkdir(parents=True, exist_ok=True)

    now_utc = datetime.now(timezone.utc).isoformat()
    today = now_utc[:10]
    checksums: list[dict[str, Any]] = []
    warnings: list[str] = []
    lifecycle_map: dict[str, LayerLifecycleRecord] = {}
    cohort_des: dict[str, pd.DataFrame] = {}
    cohort_summaries: list[dict[str, Any]] = []
    secondary_contrast_des: list[dict[str, Any]] = []

    # 1. Bulk expression cohorts ingestion
    if offline_inputs is not None:
        for spec in cfg.cohorts:
            entry = offline_inputs["cohorts"][spec.gse_id]
            df = entry["matrix"]
            de = _compute_cohort_de(df, entry["case_idx"], entry["control_idx"])
            cohort_des[spec.gse_id] = de
            cohort_summaries.append({
                "gse_id": spec.gse_id,
                "title": spec.title or spec.gse_id,
                "platform": spec.platform or "OFFLINE_FIXTURE",
                "role": spec.role,
                "n_case": len(entry["case_idx"]),
                "n_control": len(entry["control_idx"]),
                "total_series_samples": len(entry["case_idx"]) + len(entry["control_idx"]),
                "excluded_non_contrast_samples": 0,
                "scale_unit": "log2 expression (offline fixture)",
                "pubmed_ids": [],
                "institutes": ["Offline synthetic fixture"],
                "relations": [],
                "included_gsms": [],
                "genes_tested": len(de),
                "genes_sig": int(de["significant"].sum()),
                "secondary_contrasts": [],
            })
        ot_data = (offline_inputs.get("open_targets") or {}) if cfg.layers.open_targets.enabled else {}
        uniprot_data = (offline_inputs.get("uniprot") or {}) if cfg.layers.uniprot.enabled else {}
        checksums.append({"name": "offline_fixture", "source": "in-memory test fixture", "fetch_mode": "fixture", "bytes": 0, "sha256": _sha256_bytes(b"offline")})
    else:
        for spec in cfg.cohorts:
            df, case_idx, ctrl_idx, smeta, cks = _parse_geo_series_matrix(spec, cache_dir)
            checksums.extend(cks)
            de = _compute_cohort_de(df, case_idx, ctrl_idx)
            cohort_des[spec.gse_id] = de
            sec_summaries: list[dict[str, Any]] = []
            for sc in smeta.get("secondary_contrasts") or []:
                secondary_contrast_des.append({"gse_id": spec.gse_id, **sc})
                sec_summaries.append({
                    "key": sc["key"],
                    "label": sc["label"],
                    "control_type": sc["control_type"],
                    "n_case": sc["n_case"],
                    "n_control": sc["n_control"],
                    "genes_tested": sc["genes_tested"],
                    "genes_sig": sc["genes_sig"],
                    "notes": sc["notes"],
                })
            cohort_summaries.append({
                "gse_id": spec.gse_id,
                "title": spec.title or spec.gse_id,
                "platform": smeta["platform"],
                "role": smeta.get("role", spec.role),
                "n_case": len(case_idx),
                "n_control": len(ctrl_idx),
                "total_series_samples": smeta["total_series_samples"],
                "excluded_non_contrast_samples": smeta["excluded_non_contrast_samples"],
                "scale_unit": smeta["scale_unit"],
                "pubmed_ids": smeta["pubmed_ids"],
                "institutes": smeta["institutes"],
                "relations": smeta["relations"],
                "included_gsms": smeta["included_gsms"],
                "genes_tested": len(de),
                "genes_sig": int(de["significant"].sum()),
                "secondary_contrasts": sec_summaries,
            })
        if cfg.layers.open_targets.enabled:
            ot_id = cfg.open_targets_id or cfg.mondo_id.replace(":", "_")
            ot_data, ot_ck = _fetch_open_targets_data(ot_id, cache_dir)
            checksums.append(ot_ck)
        else:
            ot_data = {}
        uniprot_data = {}

    overlap_audit = _audit_cohort_overlaps(cohort_summaries)
    meta_df_raw = _meta_analyze(cohort_des)
    raw_measured_genes = meta_df_raw["gene"].astype(str).tolist() if not meta_df_raw.empty else []

    # 2. P1.1 Versioned HGNC resolution & explicit protein-coding filter
    if offline_inputs is not None:
        if isinstance(offline_inputs.get("hgnc"), HGNCReference):
            hgnc_ref = offline_inputs["hgnc"]
        elif isinstance(offline_inputs.get("hgnc"), list):
            hgnc_ref = HGNCReference.from_records(offline_inputs["hgnc"], source="offline_hgnc_fixture")
        else:
            # Default synthetic fixture treats input fixture symbols as approved protein-coding unless overridden
            hgnc_ref = HGNCReference.from_records(
                [
                    {
                        "hgnc_id": f"HGNC:SYN{i}",
                        "symbol": g.upper(),
                        "name": g.upper(),
                        "locus_group": "protein-coding gene",
                        "locus_type": "gene with protein product",
                        "status": "Approved",
                        "ensembl_gene_id": f"ENSG{10000000000 + i}",
                    }
                    for i, g in enumerate(sorted(set(raw_measured_genes)))
                ],
                source="auto_synthetic_hgnc_fixture",
            )
    else:
        local_fbs = [
            Path(__file__).resolve().parents[3] / "data" / "raw" / "hgnc_complete_set.txt",
        ]
        hgnc_ref, hgnc_ck = load_or_fetch_hgnc(cache_dir, local_fallbacks=local_fbs)
        checksums.append(hgnc_ck)

    resolved_by_input, hgnc_audit = hgnc_ref.audit_gene_universe(
        raw_measured_genes,
        allow_previous_symbols=cfg.gene_universe.allow_previous_symbols,
        allow_alias_symbols=cfg.gene_universe.allow_alias_symbols,
    )

    # Map meta_df rows to approved HGNC symbol (keeping highest-significance row if previous_symbol collides)
    meta_records_all: list[dict[str, Any]] = []
    seen_approved: set[str] = set()
    for row in meta_df_raw.itertuples(index=False):
        raw_g = str(row.gene).upper()
        info = resolved_by_input.get(raw_g, {})
        approved = info.get("approved_symbol")
        is_pc = bool(info.get("is_protein_coding", False))
        # Preserve full audit universe, tag HGNC status explicitly
        if approved:
            if approved in seen_approved:
                continue
            seen_approved.add(approved)
            gene_key = approved
        else:
            gene_key = raw_g
        meta_records_all.append({
            "gene": gene_key,
            "raw_input_symbol": raw_g,
            "hgnc_id": info.get("hgnc_id", ""),
            "ensembl_gene_id": info.get("ensembl_gene_id", ""),
            "locus_group": info.get("locus_group", "unmatched"),
            "locus_type": info.get("locus_type", ""),
            "hgnc_match_type": info.get("match_type", "unmatched"),
            "is_protein_coding": is_pc,
            "log2fc": float(row.log2fc),
            "se": float(row.se),
            "pvalue": float(row.pvalue),
            "padj": float(row.padj),
            "i2": float(row.i2),
            "cohorts": int(row.cohorts),
            "cohorts_significant_up": int(row.cohorts_significant_up),
            "cohorts_significant_down": int(row.cohorts_significant_down),
            "has_contradiction": bool(row.has_contradiction),
            "significant": bool(row.significant),
        })

    meta_df = pd.DataFrame(meta_records_all)
    if cfg.gene_universe.protein_coding_only_for_targets and not meta_df.empty:
        target_universe_df = meta_df[meta_df["is_protein_coding"]].reset_index(drop=True)
    else:
        target_universe_df = meta_df.copy()

    # Per-cohort replication fraction against pooled meta-significant protein-coding genes
    meta_sig_dir: dict[str, int] = {
        str(r.gene).upper(): (1 if float(r.log2fc) > 0 else -1)
        for r in target_universe_df.itertuples(index=False)
        if bool(r.significant)
    }
    for co in cohort_summaries:
        gse = co["gse_id"]
        de_df = cohort_des.get(gse)
        tested_sig = 0
        rep_fdr = 0
        rep_nom = 0
        if de_df is not None and meta_sig_dir:
            seen_g: set[str] = set()
            for r in de_df.itertuples(index=False):
                raw_g = str(r.gene).upper()
                g = (resolved_by_input.get(raw_g) or {}).get("approved_symbol") or raw_g
                if g in seen_g or g not in meta_sig_dir:
                    continue
                seen_g.add(g)
                tested_sig += 1
                same_dir = (float(r.log2fc) * meta_sig_dir[g]) > 0
                if same_dir and float(r.pvalue) < 0.05:
                    rep_nom += 1
                if same_dir and bool(r.significant):
                    rep_fdr += 1
        co["meta_sig_tested"] = tested_sig
        co["replicated_fdr"] = rep_fdr
        co["replicated_nominal"] = rep_nom
        co["replication_fraction_fdr"] = round(rep_fdr / tested_sig, 4) if tested_sig else None
        co["replication_fraction_nominal"] = round(rep_nom / tested_sig, 4) if tested_sig else None

    # Lifecycle: bulk_expression
    total_samples = sum(c["n_case"] + c["n_control"] for c in cohort_summaries)
    lifecycle_map["bulk_expression"] = LayerLifecycleRecord(
        key="bulk_expression",
        requested=True,
        implemented=True,
        available=bool(cohort_summaries),
        processed=not meta_df.empty,
        reviewed=cfg.layers.bulk_expression.reviewed,
        redistributable=cfg.layers.bulk_expression.redistributable,
        required=cfg.layers.bulk_expression.required,
        status_code="fixture_only" if offline_inputs is not None else "functional_real",
        status_reason=f"Processed {len(cohort_summaries)} cohorts ({total_samples} samples); {len(meta_df)} genes meta-analyzed ({len(target_universe_df)} HGNC protein-coding).",
        notes=cfg.layers.bulk_expression.notes,
        provenance=LayerProvenance(
            source="NCBI GEO Series Matrix + GPL platform annotations",
            version=f"{len(cohort_summaries)} cohorts",
            queried_utc=now_utc,
            stable_id=",".join(c["gse_id"] for c in cohort_summaries),
            unit="log2 expression fold change (case vs control)",
            population=f"Homo sapiens; {cfg.disease} ({total_samples} samples)",
            method="Per-cohort Welch t-test + BH FDR; DerSimonian-Laird random-effects meta-analysis",
            coverage_count=len(target_universe_df),
            coverage_universe=len(meta_df),
            limitations="; ".join(overlap_audit["notes"]),
            license="Public GEO metadata/matrices under provider terms",
        ),
    )

    # 3. Parse Open Targets disease associations & disease-level drugs
    ot_assoc: dict[str, dict[str, Any]] = {}
    ot_ensembl_by_gene: dict[str, str] = {}
    for row in ((ot_data.get("associatedTargets") or {}).get("rows") or []):
        t_obj = row.get("target") or {}
        sym = str(t_obj.get("approvedSymbol") or "").upper()
        ens = str(t_obj.get("id") or "")
        if not sym:
            continue
        if ens:
            ot_ensembl_by_gene[sym] = ens
        dt_scores = {d["id"]: float(d["score"]) for d in (row.get("datatypeScores") or []) if d.get("id")}
        ot_assoc[sym] = {
            "score": float(row.get("score") or 0.0),
            "genetic_association": dt_scores.get("genetic_association"),
            "known_drug": dt_scores.get("known_drug"),
            "literature": dt_scores.get("literature"),
        }

    index_drugs_list: list[dict[str, Any]] = []
    index_drugs_by_gene: dict[str, list[dict[str, Any]]] = {}
    seen_drug_pairs: set[tuple[str, str]] = set()
    drug_rows = (
        (ot_data.get("drugAndClinicalCandidates") or {}).get("rows")
        or (ot_data.get("knownDrugs") or {}).get("rows")
        or []
    )
    for row in drug_rows:
        dr = row.get("drug") or {}
        dname = str(dr.get("name") or "").strip()
        if not dname:
            continue
        stage_raw = row.get("maxClinicalStage") or dr.get("maximumClinicalStage") or row.get("phase") or dr.get("maximumClinicalTrialPhase")
        stage_str = f"PHASE_{int(stage_raw)}" if isinstance(stage_raw, (int, float)) else str(stage_raw or "CLINICAL")
        target_syms = [
            str(t.get("approvedSymbol") or "").upper()
            for moa in ((dr.get("mechanismsOfAction") or {}).get("rows") or [])
            for t in (moa.get("targets") or [])
            if t.get("approvedSymbol")
        ]
        if not target_syms and (row.get("target") or {}).get("approvedSymbol"):
            target_syms = [str(row["target"]["approvedSymbol"]).upper()]
        for sym in target_syms:
            if sym and (sym, dname) not in seen_drug_pairs:
                seen_drug_pairs.add((sym, dname))
                item = {
                    "gene": sym,
                    "drug": dname,
                    "max_clinical_stage": stage_str,
                    "indication_scope": "index_disease",
                    "indications": [cfg.disease],
                }
                index_drugs_list.append(item)
                index_drugs_by_gene.setdefault(sym, []).append(item)
    index_drugged_genes = set(index_drugs_by_gene.keys())

    # Preliminary expression ranking to choose top genes for batched Open Targets target-level queries
    prelim_genes: list[str] = []
    if not target_universe_df.empty:
        sig_df = target_universe_df[target_universe_df["padj"] < 0.05].copy()
        sig_df["abs_lfc"] = sig_df["log2fc"].abs()
        prelim_genes = sig_df.sort_values(["abs_lfc", "padj"], ascending=[False, True])["gene"].head(60).tolist()
    prelim_genes = list(dict.fromkeys(prelim_genes + list(ot_assoc.keys())[:40]))[:80]

    # 4. P1.4 Open Targets target-level tractability, safety (LOEUF + liabilities) & all-disease drugs
    ot_target_profiles: dict[str, dict[str, Any]] = {}
    if cfg.layers.open_targets.enabled or cfg.layers.safety.enabled:
        if offline_inputs is not None:
            raw_targets = offline_inputs.get("ot_target_details") or {}
            for _ens, raw_t in raw_targets.items():
                parsed = parse_target_profile(
                    raw_t, index_disease_id=cfg.mondo_id, index_disease_name=cfg.disease
                )
                if parsed["gene"]:
                    ot_target_profiles[parsed["gene"]] = parsed
        else:
            # Resolve Ensembl IDs from HGNC + Open Targets
            ens_map: dict[str, str] = {}
            for r in target_universe_df.itertuples(index=False):
                if r.ensembl_gene_id:
                    ens_map[r.gene] = r.ensembl_gene_id
            ens_map.update(ot_ensembl_by_gene)
            target_ens_ids = [ens_map[g] for g in prelim_genes if g in ens_map]
            if target_ens_ids:
                try:
                    raw_t_map, ot_det_ck = fetch_ot_target_details(target_ens_ids, cache_dir)
                    checksums.append(ot_det_ck)
                    for raw_t in raw_t_map.values():
                        parsed = parse_target_profile(
                            raw_t, index_disease_id=cfg.mondo_id, index_disease_name=cfg.disease
                        )
                        if parsed["gene"]:
                            ot_target_profiles[parsed["gene"]] = parsed
                except Exception as exc:
                    warnings.append(f"Open Targets target-level detail query partially unavailable: {exc}")

    other_drugs_list: list[dict[str, Any]] = []
    other_drugs_by_gene: dict[str, list[dict[str, Any]]] = {}
    for g, prof_t in ot_target_profiles.items():
        for dr in (prof_t["drugs"]["other_indications"] or []):
            item = {
                "gene": g,
                "drug": dr["drug"],
                "max_clinical_stage": dr["stage"],
                "indication_scope": "other_indications",
                "indications": dr.get("indications") or [],
                "actions": dr.get("actions") or [],
            }
            other_drugs_list.append(item)
            other_drugs_by_gene.setdefault(g, []).append(item)
    other_drugged_genes = set(other_drugs_by_gene.keys()) - index_drugged_genes
    any_drugged_genes = index_drugged_genes | other_drugged_genes

    # Lifecycle: open_targets & safety
    ot_has_data = bool(ot_assoc or index_drugs_list or ot_target_profiles)
    lifecycle_map["open_targets"] = LayerLifecycleRecord(
        key="open_targets",
        requested=cfg.layers.open_targets.enabled,
        implemented=True,
        available=ot_has_data,
        processed=ot_has_data,
        reviewed=cfg.layers.open_targets.reviewed,
        redistributable=cfg.layers.open_targets.redistributable,
        required=cfg.layers.open_targets.required,
        status_code=(
            "not_requested" if not cfg.layers.open_targets.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if ot_has_data
            else "unavailable_data"
        ),
        status_reason=(
            f"Loaded {len(ot_assoc)} disease associations, {len(index_drugs_list)} index-disease drugs, "
            f"{len(other_drugs_list)} other-indication drugs, and {len(ot_target_profiles)} target tractability profiles."
            if ot_has_data else "Disabled or no Open Targets data loaded."
        ),
        notes=cfg.layers.open_targets.notes,
        provenance=LayerProvenance(
            source="Open Targets Platform GraphQL v4",
            version="26.x API",
            queried_utc=now_utc,
            stable_id=cfg.open_targets_id or cfg.mondo_id.replace(":", "_"),
            unit="association score [0,1]; clinical stage; SM/AB/PROTAC tractability buckets",
            population=f"Homo sapiens; {cfg.disease}",
            method="Disease associatedTargets + drugAndClinicalCandidates + batched target tractability/drugs",
            coverage_count=len(ot_assoc),
            coverage_universe=len(target_universe_df),
            limitations="Reflects Open Targets snapshot as of query date; absence of drug record is not proof of global novelty.",
            license="CC0 1.0 / Open Targets public API terms",
        ) if ot_has_data else None,
    )

    safety_genes_covered = sum(
        1 for p in ot_target_profiles.values()
        if p["safety"].get("gnomad_loeuf") is not None or p["safety"].get("safety_liabilities_count", 0) > 0
    )
    safety_processed = bool(cfg.layers.safety.enabled and ot_target_profiles)
    lifecycle_map["safety"] = LayerLifecycleRecord(
        key="safety",
        requested=cfg.layers.safety.enabled,
        implemented=True,
        available=bool(ot_target_profiles),
        processed=safety_processed,
        reviewed=cfg.layers.safety.reviewed,
        redistributable=cfg.layers.safety.redistributable,
        required=cfg.layers.safety.required,
        status_code=(
            "not_requested" if not cfg.layers.safety.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if safety_processed
            else "unavailable_data"
        ),
        status_reason=(
            f"Evaluated {len(ot_target_profiles)} top candidates ({safety_genes_covered} with LOEUF or safety liability records)."
            if safety_processed else "Safety layer disabled or no target details retrieved."
        ),
        notes=cfg.layers.safety.notes,
        provenance=LayerProvenance(
            source="Open Targets Platform v4 (gnomAD constraint LOEUF + safetyLiabilities)",
            version="26.x API",
            queried_utc=now_utc,
            unit="LOEUF (oeUpper) and curated adverse-event count",
            population="Homo sapiens",
            method="Target-level batched GraphQL retrieval",
            coverage_count=safety_genes_covered,
            coverage_universe=len(ot_target_profiles),
            limitations="Absence of safety events is NOT proof of clinical safety; LOEUF reflects germline constraint, not clinical toxicity.",
            license="CC0 1.0 / Open Targets & gnomAD public terms",
        ) if safety_processed else None,
    )

    # 5. Build per-gene component table (explicit None for unmeasured streams; NEVER coerce missing to 0 silently!)
    base_rows: list[dict[str, Any]] = []
    n_cohorts_total = max(1, len(cfg.cohorts))
    ot_enabled = cfg.layers.open_targets.enabled and ot_has_data

    for row in target_universe_df.itertuples(index=False):
        g = str(row.gene).upper()
        lfc = float(row.log2fc)
        padj = float(row.padj)
        sig_same = int(row.cohorts_significant_up if lfc > 0 else row.cohorts_significant_down)
        c_expr = round(min(1.0, abs(lfc) / 3.0) if padj < 0.05 else 0.0, 4)
        c_rep = round(sig_same / n_cohorts_total, 4) if n_cohorts_total >= 1 else None

        ot_rec = ot_assoc.get(g)
        c_ot = round(float(ot_rec["score"]), 4) if (ot_enabled and ot_rec is not None) else (0.0 if ot_enabled else None)
        c_gen = (
            round(float(ot_rec["genetic_association"]), 4)
            if (ot_enabled and ot_rec is not None and ot_rec.get("genetic_association") is not None)
            else (0.0 if ot_enabled else None)
        )
        c_clin = (1.0 if g in any_drugged_genes else 0.0) if ot_enabled else None
        c_nov = (0.0 if g in any_drugged_genes else 1.0) if ot_enabled else None

        ot_prof = ot_target_profiles.get(g)
        if ot_prof:
            tr = ot_prof["tractability"]
            c_tract: float | None = 1.0 if tr["has_any_clinical_precedence"] else (
                0.5 if (tr["has_predicted_without_ligand_history"] or tr["has_ligand_history"]) else 0.0
            )
        else:
            c_tract = None

        base_rows.append({
            "gene": g,
            "hgnc_id": row.hgnc_id,
            "ensembl_gene_id": row.ensembl_gene_id,
            "locus_group": row.locus_group,
            "meta_log2fc": lfc,
            "meta_se": float(row.se),
            "meta_padj": padj,
            "i2": float(row.i2),
            "cohorts": int(row.cohorts),
            "n_cohorts_sig": sig_same,
            "has_contradiction": bool(row.has_contradiction),
            "ot_score": c_ot,
            "ot_genetic": c_gen,
            "has_index_drug": g in index_drugged_genes,
            "has_other_drug": g in other_drugged_genes,
            "drugs": [f"{d['drug']} ({d['max_clinical_stage']})" for d in index_drugs_by_gene.get(g, [])[:3]],
            "other_drugs": [f"{d['drug']} ({d['max_clinical_stage']})" for d in other_drugs_by_gene.get(g, [])[:3]],
            "components": {
                "expression": c_expr,
                "replication": c_rep,
                "genetics": c_gen,
                "open_targets": c_ot,
                "clinical_precedence": c_clin,
                "tractability": c_tract,
                "novelty": c_nov,
            },
        })

    # 6. P1.2 Score all profiles + reconcile sums + run 1,000 Dirichlet sensitivity perturbations
    profile_rankings: dict[str, list[dict[str, Any]]] = {}
    profile_reconciliation: dict[str, dict[str, Any]] = {}
    profile_sensitivity: dict[str, dict[str, Any]] = {}

    for prof in cfg.ranking.profiles:
        scored, rec_meta = score_and_check_reconciliation(base_rows, prof.weights)
        sens = run_dirichlet_sensitivity(
            scored,
            prof.weights,
            n_replicates=cfg.sensitivity.n_replicates,
            seed=cfg.sensitivity.seed,
            concentration=cfg.sensitivity.concentration,
            tie_policy=cfg.sensitivity.tie_policy,
            top_k=cfg.sensitivity.top_k,
        )
        # Attach Dirichlet sensitivity stats onto scored rows
        for r in scored:
            st_g = sens["genes"].get(r["gene"])
            if st_g:
                r["sensitivity"] = st_g
        profile_rankings[prof.key] = scored
        profile_reconciliation[prof.key] = rec_meta
        profile_sensitivity[prof.key] = sens

    default_ranked = profile_rankings[cfg.ranking.default_profile]
    top_35_genes = [r["gene"] for r in default_ranked[:35]]

    # 7. P1.3 Reactome Pathways ORA (strictly separated from TF activity)
    pathways_result: dict[str, Any] | None = None
    if cfg.layers.pathways.enabled:
        try:
            if offline_inputs is not None:
                gmt_raw = offline_inputs.get("pathways_gmt")
                if gmt_raw:
                    gsets = parse_gmt_text(gmt_raw, collection="Reactome") if isinstance(gmt_raw, str) else list(gmt_raw)
                    p_ver, p_lic = "offline_fixture", "CC0 1.0 (fixture)"
                else:
                    gsets = []
                    p_ver, p_lic = "none", "none"
            else:
                gsets, p_ck = load_or_fetch_reactome_gmt(cache_dir)
                checksums.append(p_ck)
                p_ver, p_lic = "Reactome current (human R-HSA)", "CC0 1.0 (Reactome)"

            if gsets:
                up_genes = target_universe_df[(target_universe_df["padj"] < 0.05) & (target_universe_df["log2fc"] >= 0.5)]["gene"].tolist()
                down_genes = target_universe_df[(target_universe_df["padj"] < 0.05) & (target_universe_df["log2fc"] <= -0.5)]["gene"].tolist()
                pathways_result = run_pathway_ora(
                    up_genes=up_genes,
                    down_genes=down_genes,
                    universe_genes=target_universe_df["gene"].tolist(),
                    gene_sets=gsets,
                    collection_name="Reactome",
                    collection_version=p_ver,
                    collection_license=p_lic,
                )
        except Exception as exc:
            warnings.append(f"Pathways ORA unavailable: {exc}")
            pathways_result = None

    pw_ok = pathways_result is not None
    lifecycle_map["pathways"] = LayerLifecycleRecord(
        key="pathways",
        requested=cfg.layers.pathways.enabled,
        implemented=True,
        available=pw_ok,
        processed=pw_ok,
        reviewed=cfg.layers.pathways.reviewed,
        redistributable=cfg.layers.pathways.redistributable,
        required=cfg.layers.pathways.required,
        status_code=(
            "not_requested" if not cfg.layers.pathways.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if pw_ok
            else "unavailable_data"
        ),
        status_reason=(
            f"Reactome ORA: {pathways_result['upregulated']['significant_count']} up and "
            f"{pathways_result['downregulated']['significant_count']} down pathways significant (BH FDR < 0.05); "
            "TF activity inference not run (explicitly separated)."
            if pw_ok else "Pathways layer disabled or GMT unavailable."
        ),
        notes=cfg.layers.pathways.notes,
        provenance=LayerProvenance(
            source="Reactome Pathways GMT",
            version=pathways_result["version"],
            queried_utc=now_utc,
            unit="one-sided Fisher exact p-value, BH FDR, fold enrichment",
            population=f"Fixed HGNC protein-coding universe (N={pathways_result['universe_size']})",
            method=pathways_result["method"],
            coverage_count=pathways_result["upregulated"]["sets_tested"],
            coverage_universe=pathways_result["universe_size"],
            limitations="; ".join(pathways_result["limitations"]),
            license=pathways_result["license"],
        ) if pw_ok else None,
    )

    # 8. UniProt reviewed protein annotations
    if offline_inputs is None and cfg.layers.uniprot.enabled and top_35_genes:
        try:
            uniprot_data, up_ck = _fetch_uniprot_batch(top_35_genes, cache_dir)
            if up_ck:
                checksums.append(up_ck)
        except Exception as exc:
            warnings.append(f"UniProt fetch unavailable: {exc}")
            uniprot_data = {}

    up_ok = bool(cfg.layers.uniprot.enabled and uniprot_data)
    lifecycle_map["uniprot"] = LayerLifecycleRecord(
        key="uniprot",
        requested=cfg.layers.uniprot.enabled,
        implemented=True,
        available=up_ok,
        processed=up_ok,
        reviewed=cfg.layers.uniprot.reviewed,
        redistributable=cfg.layers.uniprot.redistributable,
        required=cfg.layers.uniprot.required,
        status_code=(
            "not_requested" if not cfg.layers.uniprot.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if up_ok
            else "unavailable_data"
        ),
        status_reason=f"Resolved {len(uniprot_data)} reviewed human Swiss-Prot entries." if up_ok else "UniProt disabled or no entries fetched.",
        notes=cfg.layers.uniprot.notes,
        provenance=LayerProvenance(
            source="UniProtKB/Swiss-Prot REST API",
            version="reviewed Homo sapiens (9606)",
            queried_utc=now_utc,
            coverage_count=len(uniprot_data),
            coverage_universe=len(top_35_genes),
            license="CC BY 4.0 (UniProt Consortium)",
        ) if up_ok else None,
    )

    # 9. P1.5 STRING network (CC BY 4.0) with internal atlas fallback
    string_edges: list[dict[str, Any]] = []
    if cfg.layers.string_network.enabled:
        if offline_inputs is not None:
            string_edges = list(offline_inputs.get("string_edges") or [])
        else:
            try:
                string_edges, str_ck = fetch_string_interactions(top_35_genes[:30], cache_dir)
                checksums.append(str_ck)
            except Exception as exc:
                warnings.append(f"STRING API unavailable; falling back to internal atlas network: {exc}")
                string_edges = []

    str_ok = bool(cfg.layers.string_network.enabled and string_edges)
    lifecycle_map["string_network"] = LayerLifecycleRecord(
        key="string_network",
        requested=cfg.layers.string_network.enabled,
        implemented=True,
        available=str_ok,
        processed=str_ok,
        reviewed=cfg.layers.string_network.reviewed,
        redistributable=cfg.layers.string_network.redistributable,
        required=cfg.layers.string_network.required,
        status_code=(
            "not_requested" if not cfg.layers.string_network.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if str_ok
            else "unavailable_data"
        ),
        status_reason=(
            f"Loaded {len(string_edges)} high-confidence STRING interactions (score >= 0.70)."
            if str_ok else "STRING disabled or returned 0 edges (internal atlas edges shown separately)."
        ),
        notes=cfg.layers.string_network.notes,
        provenance=LayerProvenance(
            source="STRING v12.0 REST API (Homo sapiens 9606)",
            version="v12.0",
            queried_utc=now_utc,
            unit="combined_score, experimental_score (escore), database_score (dscore)",
            coverage_count=len(string_edges),
            limitations="Differentiates experimental physical vs functional associations; does not establish causality.",
            license="CC BY 4.0 (STRING Consortium)",
        ) if str_ok else None,
    )

    # 10. P1.6 AlphaFold DB 3D structures (CC BY 4.0)
    proteins_3d_payload: dict[str, Any] = package_proteins_payload(proteins=[], unavailable=[])
    if cfg.layers.alphafold_structures.enabled:
        if offline_inputs is not None and "alphafold_structures" in offline_inputs:
            proteins_3d_payload = offline_inputs["alphafold_structures"]
        elif uniprot_data:
            ordered_up = [uniprot_data[g] for g in top_35_genes if g in uniprot_data]
            proteins_3d_payload, af_cks = fetch_alphafold_structures(ordered_up, cache_dir, max_models=8)
            checksums.extend(af_cks)

    af_ok = bool(cfg.layers.alphafold_structures.enabled and proteins_3d_payload.get("available_count", 0) > 0)
    lifecycle_map["alphafold_structures"] = LayerLifecycleRecord(
        key="alphafold_structures",
        requested=cfg.layers.alphafold_structures.enabled,
        implemented=True,
        available=af_ok,
        processed=af_ok,
        reviewed=cfg.layers.alphafold_structures.reviewed,
        redistributable=cfg.layers.alphafold_structures.redistributable,
        required=cfg.layers.alphafold_structures.required,
        status_code=(
            "not_requested" if not cfg.layers.alphafold_structures.enabled
            else ("fixture_only" if offline_inputs is not None else "functional_real") if af_ok
            else "unavailable_data"
        ),
        status_reason=(
            f"Packaged {proteins_3d_payload['available_count']} canonical AlphaFold DB monomer PDBs "
            f"({proteins_3d_payload['unavailable_count']} unavailable/capped)."
            if af_ok else "AlphaFold 3D layer disabled or no canonical PDB models resolved."
        ),
        notes=cfg.layers.alphafold_structures.notes,
        provenance=LayerProvenance(
            source="AlphaFold Protein Structure Database (EMBL-EBI)",
            version="latest canonical F1 monomer",
            queried_utc=now_utc,
            unit="3D atomic coordinates (PDB) and residue CA pLDDT [0, 100]",
            coverage_count=proteins_3d_payload["available_count"],
            coverage_universe=proteins_3d_payload["available_count"] + proteins_3d_payload["unavailable_count"],
            limitations=proteins_3d_payload["caveat"],
            license=proteins_3d_payload["license"],
        ) if af_ok else None,
    )

    # 11. P2 Optional reviewed parquet connectors
    known_gene_set = set(target_universe_df["gene"].tolist()) if not target_universe_df.empty else set()
    connector_results: dict[str, dict[str, Any]] = {}
    optional_records_by_gene: dict[str, dict[str, Any]] = {}
    for ckey, cspec in cfg.optional_parquets.items():
        cres = validate_and_load_connector(
            ckey,
            cspec,
            config_dir=cfg_path.parent,
            atlas_disease=cfg.disease,
            atlas_mondo_id=cfg.mondo_id,
            known_genes=known_gene_set,
        )
        connector_results[ckey] = cres
        lkey = CONNECTOR_TO_LAYER[ckey]
        lifecycle_map[lkey] = cres["lifecycle"]
        if cres["valid"]:
            by_g: dict[str, Any] = {}
            for rec in cres["records"]:
                g_rec = str(rec.get("gene") or "").upper()
                if g_rec and g_rec not in by_g:
                    by_g[g_rec] = rec
            optional_records_by_gene[ckey] = by_g
            checksums.append({
                "name": cspec.path,
                "source": cspec.source or cspec.path,
                "fetch_mode": "local_connector",
                "bytes": (cfg_path.parent / cspec.path).stat().st_size,
                "sha256": cres["sha256"],
                "license": cspec.license,
            })
        else:
            if cspec.required and build_mode == "approved_production":
                raise RuntimeError(f"Required optional_parquets connector {ckey!r} failed validation: {cres['errors']}")
            if cres["errors"]:
                warnings.append(f"Optional connector {ckey} not loaded: {'; '.join(cres['errors'])}")

    # Fill lifecycle records for any remaining canonical scientific layers
    for lname in CANONICAL_LAYER_NAMES:
        if lname in lifecycle_map:
            continue
        lspec = getattr(cfg.layers, lname)
        impl = lname in IMPLEMENTED_CORE_LAYERS
        if not lspec.enabled:
            st_code = "not_requested"
            reason = lspec.notes or "Not enabled in config.yaml"
        elif not impl:
            st_code = "not_implemented"
            reason = f"Layer {lname!r} has no implemented offline adapter; never marked active."
            if lspec.required and build_mode == "approved_production":
                raise RuntimeError(reason)
            warnings.append(reason)
        else:
            # Requested optional layer without a configured connector file
            is_perm_blocked = "dua" in lspec.notes.lower() or "synapse" in lspec.notes.lower() or "controlled" in lspec.notes.lower()
            st_code = "blocked_permissions" if is_perm_blocked else "unavailable_data"
            reason = lspec.notes or f"Layer {lname!r} enabled in config.yaml, but no validated optional_parquets connector was supplied."
            if lspec.required and build_mode == "approved_production":
                raise RuntimeError(reason)
            warnings.append(reason)
        lifecycle_map[lname] = LayerLifecycleRecord(
            key=lname,
            requested=lspec.enabled,
            implemented=impl,
            available=False,
            processed=False,
            reviewed=lspec.reviewed,
            redistributable=lspec.redistributable,
            required=lspec.required,
            status_code=st_code,  # type: ignore[arg-type]
            status_reason=reason,
            notes=lspec.notes,
        )

    # 12. Build 3-table GraphStore SQLite package (`kg.sqlite`)
    keep_genes: set[str] = (
        {r["gene"] for r in default_ranked[:500]}
        | {r["gene"] for r in default_ranked if r["meta_padj"] < 0.05}
        | index_drugged_genes
        | other_drugged_genes
        | set(ot_target_profiles.keys())
    )
    for rows in profile_rankings.values():
        keep_genes.update(r["gene"] for r in rows[:50])

    db_path = pkg_dir / "kg.sqlite"
    if db_path.exists():
        db_path.unlink()
    gs = GraphStore(db_path)
    dis_node = f"DISEASE:{cfg.mondo_id}"
    gs.add_node(dis_node, "Disease", cfg.disease, mondo=cfg.mondo_id)

    chunks: list[dict[str, Any]] = []
    evidence_catalog: dict[str, dict[str, Any]] = {}

    def _register_ev(eid: str, etype: str, label: str, detail: str, link: str | None = None) -> None:
        evidence_catalog[eid] = {"id": eid, "type": etype, "label": label, "detail": detail, "link": link}

    # Cohort metadata
    for co in cohort_summaries:
        eid = evidence_id("cohort_metadata", cfg.atlas_id, co["gse_id"])
        co["evidence_id"] = eid
        summary_txt = f"{co['gse_id']} ({co['platform']}): {co['n_case']} cases vs {co['n_control']} controls ({co['genes_sig']} significant DE genes)."
        gs.add_node(f"DATASET:{co['gse_id']}", "Dataset", co["gse_id"], platform=co["platform"])
        gs.add_evidence(
            eid, "cohort_metadata", f"DATASET:{co['gse_id']}", date=today,
            cohort=co["gse_id"], title=co["title"], platform=co["platform"],
            n_case=co["n_case"], n_control=co["n_control"],
            genes_tested=co["genes_tested"], genes_sig=co["genes_sig"],
            pubmed_ids=co.get("pubmed_ids", []), summary=summary_txt,
        )
        gs.add_claim(dis_node, "has_cohort", f"DATASET:{co['gse_id']}", eid)
        _register_ev(eid, "cohort_metadata", co["gse_id"], summary_txt, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={co['gse_id']}")
        chunks.append({"evidence_id": eid, "source": f"DATASET:{co['gse_id']}", "title": f"cohort {co['gse_id']}", "gene": "", "text": f"cohort {co['gse_id']} {cfg.disease} {co['title']}"})

    # Per-cohort omics_de + forest plot series
    meta_ev_ids: dict[str, str] = {}
    cohort_lfc_lookup: dict[str, dict[str, float]] = {}
    forest_by_gene: dict[str, list[dict[str, Any]]] = {}

    for g in sorted(keep_genes):
        gs.add_node(f"GENE:{g}", "Gene", g, symbol=g)

    for gse, de_df in cohort_des.items():
        # Map raw input symbols to approved HGNC symbol for per-cohort lookup
        for row in de_df.itertuples(index=False):
            raw_g = str(row.gene).upper()
            g = (resolved_by_input.get(raw_g) or {}).get("approved_symbol") or raw_g
            if g not in keep_genes:
                continue
            if g in cohort_lfc_lookup and gse in cohort_lfc_lookup[g]:
                continue
            lfc_r = round(float(row.log2fc), 4)
            se_r = round(float(row.se), 4)
            cohort_lfc_lookup.setdefault(g, {})[gse] = lfc_r
            forest_by_gene.setdefault(g, []).append({
                "cohort": gse,
                "log2fc": lfc_r,
                "se": se_r,
                "ci_low": round(lfc_r - 1.96 * se_r, 4),
                "ci_high": round(lfc_r + 1.96 * se_r, 4),
                "padj": float(row.padj),
                "n_case": int(row.n_case),
                "n_control": int(row.n_control),
            })
            eid = evidence_id("omics_de", cfg.atlas_id, gse, g)
            gs.add_evidence(
                eid, "omics_de", f"DATASET:{gse}", date=today,
                gene=g, cohort=gse, contrast=cfg.contrast_label, layer="rna",
                log2fc=lfc_r, se=se_r, pvalue=float(row.pvalue), padj=float(row.padj),
                n_disease=int(row.n_case), n_control=int(row.n_control), significant=bool(row.significant),
            )
            gs.add_claim(f"GENE:{g}", "differentially_expressed_in", dis_node, eid)

    # Secondary within-cohort contrasts (e.g. disease-control or stage comparison, stored separately!)
    for sc in secondary_contrast_des:
        gse = sc["gse_id"]
        sc_key = sc["key"]
        sc_df = sc["de"]
        seen_sc: set[str] = set()
        for row in sc_df.itertuples(index=False):
            raw_g = str(row.gene).upper()
            g = (resolved_by_input.get(raw_g) or {}).get("approved_symbol") or raw_g
            if g not in keep_genes or g in seen_sc:
                continue
            seen_sc.add(g)
            eid = evidence_id("omics_de_secondary", cfg.atlas_id, gse, sc_key, g)
            gs.add_evidence(
                eid, "omics_de_secondary", f"DATASET:{gse}:{sc_key}", date=today,
                gene=g, cohort=gse, contrast_key=sc_key, contrast=sc["label"],
                control_type=sc["control_type"], layer="rna",
                log2fc=round(float(row.log2fc), 4), se=round(float(row.se), 4),
                pvalue=float(row.pvalue), padj=float(row.padj),
                n_disease=int(row.n_case), n_control=int(row.n_control),
                significant=bool(row.significant), notes=sc.get("notes", ""),
            )
            gs.add_claim(f"GENE:{g}", f"secondary_contrast_{sc_key}", dis_node, eid)

    for row in target_universe_df.itertuples(index=False):
        g = str(row.gene).upper()
        if g not in keep_genes:
            continue
        eid = evidence_id("expression_meta", cfg.atlas_id, g)
        meta_ev_ids[g] = eid
        lfc_r = round(float(row.log2fc), 4)
        se_r = round(float(row.se), 4)
        forest_by_gene.setdefault(g, []).append({
            "cohort": "META (Random-Effects)",
            "log2fc": lfc_r,
            "se": se_r,
            "ci_low": round(lfc_r - 1.96 * se_r, 4),
            "ci_high": round(lfc_r + 1.96 * se_r, 4),
            "padj": float(row.padj),
            "is_meta": True,
        })
        gs.add_evidence(
            eid, "expression_meta", "DATASET:META", date=today,
            gene=g, hgnc_id=row.hgnc_id, layer="rna",
            log2fc=lfc_r, se=se_r, pvalue=float(row.pvalue), padj=float(row.padj),
            i2=float(row.i2), cohorts=int(row.cohorts),
            cohorts_significant_up=int(row.cohorts_significant_up),
            cohorts_significant_down=int(row.cohorts_significant_down),
            significant=bool(row.significant),
        )
        gs.add_claim(f"GENE:{g}", "meta_differentially_expressed_in", dis_node, eid)
        _register_ev(
            eid, "expression_meta", f"{g} meta-analysis",
            f"log2FC {row.log2fc:+.2f} (SE {row.se:.2f}), padj {row.padj:.2e}, I²={row.i2:.2f}, cohorts={int(row.cohorts)} (up={int(row.cohorts_significant_up)}, down={int(row.cohorts_significant_down)})",
        )
        chunks.append({"evidence_id": eid, "source": "DATASET:META", "title": f"expression_meta {g}", "gene": g, "text": f"expression_meta {g} {cfg.disease} log2fc={row.log2fc:.2f}"})

    # Open Targets associations, tractability, safety, drugs
    ot_ev_ids: dict[str, str] = {}
    for g, ot in ot_assoc.items():
        if g not in keep_genes:
            continue
        eid = evidence_id("open_targets_association", cfg.atlas_id, g)
        ot_ev_ids[g] = eid
        gs.add_evidence(
            eid, "open_targets_association", "Open Targets Platform", date=today,
            gene=g, disease=cfg.disease, score=round(ot["score"], 4),
            genetic_association=round(float(ot["genetic_association"] or 0.0), 4),
            known_drug=round(float(ot["known_drug"] or 0.0), 4),
        )
        gs.add_claim(f"GENE:{g}", "associated_with", dis_node, eid)
        _register_ev(
            eid, "open_targets_association", f"Open Targets · {g}",
            f"overall={ot['score']:.3f}, genetics={float(ot['genetic_association'] or 0.0):.3f}",
            f"https://platform.opentargets.org/disease/{cfg.open_targets_id or cfg.mondo_id.replace(':', '_')}",
        )

    tract_ev_ids: dict[str, str] = {}
    safety_ev_ids: dict[str, str] = {}
    for g, prof_t in ot_target_profiles.items():
        if g not in keep_genes:
            continue
        tr = prof_t["tractability"]
        teid = evidence_id("open_targets_tract", cfg.atlas_id, g)
        tract_ev_ids[g] = teid
        gs.add_evidence(
            teid, "open_targets_tract", "Open Targets Platform", date=today,
            gene=g, sm_status=tr["small_molecule"]["status"], ab_status=tr["antibody"]["status"],
            protac_status=tr["protac"]["status"],
            has_clinical=tr["has_any_clinical_precedence"],
            has_predicted_no_ligand=tr["has_predicted_without_ligand_history"],
        )
        gs.add_claim(f"GENE:{g}", "has_tractability", dis_node, teid)
        _register_ev(teid, "open_targets_tract", f"Tractability · {g}", f"SM={tr['small_molecule']['status']}, AB={tr['antibody']['status']}, PROTAC={tr['protac']['status']}")

        sf = prof_t["safety"]
        seid = evidence_id("target_safety", cfg.atlas_id, g)
        safety_ev_ids[g] = seid
        gs.add_evidence(
            seid, "target_safety", "Open Targets Platform / gnomAD", date=today,
            gene=g, gnomad_loeuf=sf["gnomad_loeuf"], strongly_constrained=sf["strongly_constrained"],
            safety_liabilities_count=sf["safety_liabilities_count"], safety_events=sf["safety_events"][:5],
        )
        gs.add_claim(f"GENE:{g}", "has_safety_profile", dis_node, seid)
        _register_ev(seid, "target_safety", f"Safety · {g}", f"gnomAD LOEUF={sf['gnomad_loeuf']}, liabilities={sf['safety_liabilities_count']}")

    all_drugs_display: list[dict[str, Any]] = []
    for dr in index_drugs_list + other_drugs_list:
        g = dr["gene"]
        if g not in keep_genes:
            continue
        eid = evidence_id("open_targets_drug", cfg.atlas_id, g, dr["drug"], dr["indication_scope"])
        dr["evidence_id"] = eid
        all_drugs_display.append(dr)
        gs.add_node(f"DRUG:{dr['drug']}", "Drug", dr["drug"])
        gs.add_evidence(
            eid, "open_targets_drug", "Open Targets Platform", date=today,
            gene=g, drug=dr["drug"], max_clinical_stage=dr["max_clinical_stage"],
            indication_scope=dr["indication_scope"], indications=dr.get("indications", []),
        )
        gs.add_claim(f"DRUG:{dr['drug']}", "targets", f"GENE:{g}", eid)
        _register_ev(eid, "open_targets_drug", f"{dr['drug']} → {g}", f"{dr['max_clinical_stage']} ({dr['indication_scope'].replace('_', ' ')}: {', '.join(dr.get('indications', [])[:2])})")

    # Pathways ORA evidence
    if pathways_result:
        for direction in ("upregulated", "downregulated"):
            for pr in pathways_result[direction]["rows"]:
                peid = evidence_id("pathway_enrichment", cfg.atlas_id, direction, pr["pathway_id"])
                pr["evidence_id"] = peid
                gs.add_node(f"PATHWAY:{pr['pathway_id']}", "Pathway", pr["pathway_name"])
                gs.add_evidence(
                    peid, "pathway_enrichment", f"Reactome ({pathways_result['version']})", date=today,
                    pathway_id=pr["pathway_id"], pathway_name=pr["pathway_name"], direction=direction,
                    overlap_n=pr["overlap_n"], set_size_in_universe=pr["set_size_in_universe"],
                    fold_enrichment=pr["fold_enrichment"], pvalue=pr["pvalue"], padj=pr["padj"],
                )
                gs.add_claim(f"PATHWAY:{pr['pathway_id']}", f"enriched_{direction}_in", dis_node, peid)
                _register_ev(
                    peid, "pathway_enrichment", f"{pr['pathway_name']} ({pr['pathway_id']})",
                    f"{direction}: {pr['overlap_n']}/{pr['set_size_in_universe']} genes, fold={pr['fold_enrichment']:.2f}, padj={pr['padj']:.2e}",
                    f"https://reactome.org/content/detail/{pr['pathway_id']}" if str(pr["pathway_id"]).startswith("R-HSA-") else None,
                )

    # STRING edges evidence
    string_ev_map: dict[tuple[str, str], str] = {}
    for se in string_edges:
        a, b = se["source_gene"], se["target_gene"]
        if a not in keep_genes or b not in keep_genes:
            continue
        seid = evidence_id("string_interaction", cfg.atlas_id, a, b)
        string_ev_map[(min(a, b), max(a, b))] = seid
        gs.add_evidence(
            seid, "string_interaction", "STRING v12.0", date=today,
            gene_a=a, gene_b=b, score=se["combined_score"],
            experimental_score=se["experimental_score"], relation_kind=se["relation_kind"],
        )
        gs.add_claim(f"GENE:{a}", se["relation_kind"], f"GENE:{b}", seid)
        _register_ev(seid, "string_interaction", f"STRING {a} ↔ {b}", f"{se['relation_kind']}, combined={se['combined_score']:.3f}, exp={se['experimental_score']:.3f}", se.get("url"))

    # UniProt & AlphaFold evidence
    uniprot_rows: list[dict[str, Any]] = []
    for g, up in uniprot_data.items():
        if g not in keep_genes:
            continue
        eid = evidence_id("uniprot_entry", cfg.atlas_id, g)
        gs.add_evidence(
            eid, "uniprot_entry", "UniProtKB/Swiss-Prot", date=today,
            gene=g, accession=up["accession"], protein_name=up.get("protein_name", ""), url=up.get("url", ""),
        )
        gs.add_claim(f"GENE:{g}", "has_uniprot_entry", dis_node, eid)
        _register_ev(eid, "uniprot_entry", f"UniProt {up['accession']} ({g})", up.get("protein_name", "") or f"Reviewed Swiss-Prot entry for {g}", up.get("url"))
        uniprot_rows.append({**up, "evidence_id": eid})

    for prow in proteins_3d_payload.get("summary_rows") or []:
        g = prow["gene"]
        if g not in keep_genes:
            continue
        aeid = evidence_id("protein_structure", cfg.atlas_id, g, prow["accession"])
        prow["evidence_id"] = aeid
        gs.add_evidence(
            aeid, "protein_structure", "AlphaFold DB", date=today,
            gene=g, accession=prow["accession"], model=prow["model"], version=prow["version"],
            mean_plddt=prow["mean_plddt"], residue_count=prow["residue_count"],
            experimental=prow["experimental"], sha256=prow["sha256"],
        )
        gs.add_claim(f"GENE:{g}", "has_predicted_structure", dis_node, aeid)
        _register_ev(aeid, "protein_structure", f"AlphaFold {prow['model']} ({g})", f"Predicted monomer v{prow['version']}, {prow['residue_count']} aa, mean pLDDT={prow['mean_plddt']}", prow.get("source_url"))

    # Optional connector records into kg.sqlite
    composition_active = False
    for ckey, cres in connector_results.items():
        if not cres.get("valid"):
            continue
        if ckey == "sc_summary":
            for rec in cres["records"]:
                if str(rec.get("composition_verdict") or "").strip().lower() in ("intrinsic", "partly_composition", "composition"):
                    composition_active = True
                    break
        for rec in cres["records"]:
            g = str(rec.get("gene") or "").upper()
            if not g or g not in keep_genes:
                continue
            ceid = evidence_id(ckey, cfg.atlas_id, g, str(rec.get("study") or rec.get("section_id") or rec.get("contrast") or rec.get("comparator") or ""))
            rec["evidence_id"] = ceid
            clean_props = {
                k: v for k, v in rec.items()
                if k != "evidence_id" and not (isinstance(v, float) and math.isnan(v))
            }
            gs.add_evidence(ceid, ckey, f"CONNECTOR:{ckey}", date=today, **clean_props)
            gs.add_claim(f"GENE:{g}", f"has_{ckey}", dis_node, ceid)
            _register_ev(ceid, ckey, f"{ckey} · {g}", json.dumps(clean_props)[:240])
            if ckey == "sc_summary" and str(rec.get("composition_verdict") or "").strip().lower() in ("intrinsic", "partly_composition", "composition"):
                comp_eid = evidence_id("composition_effect", cfg.atlas_id, g)
                gs.add_evidence(
                    comp_eid, "composition_effect", f"ANALYSIS:composition:{cfg.atlas_id}", date=today,
                    gene=g, layer="rna",
                    verdict=str(rec["composition_verdict"]),
                    retained_fraction=clean_props.get("composition_retained"),
                    unadjusted_log2fc=clean_props.get("unadjusted_log2fc"),
                    adjusted_log2fc=clean_props.get("adjusted_log2fc"),
                    adjusted_padj=clean_props.get("adjusted_padj"),
                )
                gs.add_claim(f"GENE:{g}", "composition_assessed_in", dis_node, comp_eid)
                _register_ev(
                    comp_eid, "composition_effect", f"Composition · {g}",
                    f"verdict={rec['composition_verdict']}, retained={clean_props.get('composition_retained')}",
                )

    terminology_mode = "target" if composition_active else "candidate_signal"

    def _gate_title(raw_title: str) -> str:
        if composition_active:
            return raw_title
        return re.sub(r"\btargets?\b", "candidate signal", raw_title, flags=re.I)

    # Per-profile Top 25 rankings with lights, sensitivity, and evidence IDs
    profile_top25: dict[str, list[dict[str, Any]]] = {}
    for prof in cfg.ranking.profiles:
        top25 = profile_rankings[prof.key][:25]
        enriched: list[dict[str, Any]] = []
        for rank_i, cand in enumerate(top25, 1):
            g = cand["gene"]
            r_eid = evidence_id("analysis_ranking", cfg.atlas_id, prof.key, g)
            sens_g = cand.get("sensitivity") or {}
            gs.add_evidence(
                r_eid, "analysis_ranking", f"ANALYSIS:ranking:{cfg.atlas_id}:{prof.key}", date=today,
                gene=g, profile=prof.key, rank=rank_i, score=cand["score"],
                rank_p05=sens_g.get("rank_p05"), rank_median=sens_g.get("rank_median"),
                rank_p95=sens_g.get("rank_p95"), freq_top25=sens_g.get("freq_top25"),
                meta_log2fc=round(cand["meta_log2fc"], 4),
            )
            gs.add_claim(f"GENE:{g}", "ranked_in", dis_node, r_eid)
            eids = [x for x in [meta_ev_ids.get(g), ot_ev_ids.get(g), tract_ev_ids.get(g), safety_ev_ids.get(g)] if x]
            cand_row = {
                **cand,
                "rank": rank_i,
                "evidence_id": meta_ev_ids.get(g, ""),
                "evidence_ids": eids,
                "uniprot_accession": (uniprot_data.get(g) or {}).get("accession"),
                "ot_profile": ot_target_profiles.get(g),
                "lights": build_candidate_lights(
                    {**cand, "evidence_id": meta_ev_ids.get(g, "")},
                    n_cohorts_total=n_cohorts_total,
                    ot_profile=ot_target_profiles.get(g),
                    optional_records=optional_records_by_gene,
                    has_contradiction=bool(cand.get("has_contradiction")),
                    reviewed=False,
                ),
            }
            enriched.append(cand_row)
        profile_top25[prof.key] = enriched

    top_candidates = profile_top25[cfg.ranking.default_profile]

    # 13. Editorial target category views (First-in-class, Known, Repurposing, Clinical, Biomarkers)
    def _enrich_card(row: dict[str, Any], cat_key: str) -> dict[str, Any]:
        g = row["gene"]
        eids = [x for x in [meta_ev_ids.get(g), ot_ev_ids.get(g), tract_ev_ids.get(g), safety_ev_ids.get(g)] if x]
        return {
            **row,
            "category": cat_key,
            "evidence_id": meta_ev_ids.get(g, ""),
            "evidence_ids": eids,
            "uniprot_accession": (uniprot_data.get(g) or {}).get("accession"),
            "ot_profile": ot_target_profiles.get(g),
            "lights": build_candidate_lights(
                {**row, "evidence_id": meta_ev_ids.get(g, "")},
                n_cohorts_total=n_cohorts_total,
                ot_profile=ot_target_profiles.get(g),
                optional_records=optional_records_by_gene,
                has_contradiction=bool(row.get("has_contradiction")),
                reviewed=False,
            ),
        }

    category_views = {
        "first_in_class": [_enrich_card(r, "first_in_class") for r in default_ranked if (r["gene"] not in any_drugged_genes and r["meta_padj"] < 0.05 and abs(r["meta_log2fc"]) >= 0.75)][:12],
        "known": [_enrich_card(r, "known") for r in default_ranked if (r["gene"] not in index_drugged_genes and (r.get("ot_score") or 0.0) >= 0.30 and r["meta_padj"] < 0.05)][:12],
        "repurposing": [_enrich_card(r, "repurposing") for r in default_ranked if (r["gene"] in other_drugged_genes and r["meta_padj"] < 0.05)][:12],
        "clinical": [_enrich_card(r, "clinical") for r in default_ranked if (r["gene"] in index_drugged_genes)][:16],
        "biomarkers": [_enrich_card(r, "biomarkers") for r in (profile_rankings.get("biomarker") or default_ranked) if (r["meta_padj"] < 0.05 and abs(r["meta_log2fc"]) >= 1.0)][:12],
    }

    # 14. Thresholded 0..max_per_list selection reusing ucatlas.decision.check_generic_selection
    decision_list_keys = cfg.selection.decision_lists or [p.key for p in cfg.ranking.profiles]
    allowed_pools: dict[str, set[str]] = {}
    decision_targets: list[dict[str, Any]] = []
    decision_abstentions: list[dict[str, Any]] = []
    decision_blocks: list[dict[str, Any]] = []
    chosen_global: set[str] = set()

    for pk in decision_list_keys:
        prof = cfg.ranking.get_profile(pk)
        eligible = [
            row for row in profile_rankings[pk]
            if _is_eligible(row, prof, index_drugged_genes, other_drugged_genes, any_drugged_genes)
            and row["gene"] in meta_ev_ids
        ]
        allowed_pools[pk] = {r["gene"] for r in eligible}

        picks: list[dict[str, Any]] = []
        for row in eligible:
            if len(picks) >= cfg.selection.max_per_list:
                break
            if cfg.selection.deduplicate_across_lists and row["gene"] in chosen_global:
                continue
            g = row["gene"]
            chosen_global.add(g)
            direction_verb = "higher" if row["meta_log2fc"] >= 0 else "lower"
            direction_tag = f"inhibit ({direction_verb} {cfg.contrast_label})" if row["meta_log2fc"] >= 0 else f"restore ({direction_verb} {cfg.contrast_label})"
            stmt = (
                f"{g} (RNA) is {direction_verb} {cfg.contrast_label} "
                f"(log2FC {row['meta_log2fc']:.2f}, padj {row['meta_padj']:.2e})."
            )
            eids = [x for x in [meta_ev_ids.get(g), ot_ev_ids.get(g), tract_ev_ids.get(g), safety_ev_ids.get(g)] if x]
            card = {
                "gene": g,
                "hgnc_id": row.get("hgnc_id", ""),
                "list": pk,
                "profile_title": _gate_title(prof.title),
                "terminology_mode": terminology_mode,
                "score": row["score"],
                "sensitivity": row.get("sensitivity"),
                "meta_log2fc": round(row["meta_log2fc"], 3),
                "meta_padj": row["meta_padj"],
                "i2": row["i2"],
                "n_cohorts_sig": row["n_cohorts_sig"],
                "cohorts": row["cohorts"],
                "has_contradiction": bool(row.get("has_contradiction")),
                "ot_score": row.get("ot_score"),
                "ot_genetic": row.get("ot_genetic"),
                "drugs": row.get("drugs") or [],
                "other_drugs": row.get("other_drugs") or [],
                "uniprot_accession": (uniprot_data.get(g) or {}).get("accession"),
                "direction": direction_tag,
                "components": row["components"],
                "weighted_components": row.get("weighted_components") or {},
                "missing_streams": row.get("missing_streams") or [],
                "incomplete_coverage": bool(row.get("incomplete_coverage")),
                "lights": build_candidate_lights(
                    {**row, "evidence_id": meta_ev_ids[g]},
                    n_cohorts_total=n_cohorts_total,
                    ot_profile=ot_target_profiles.get(g),
                    optional_records=optional_records_by_gene,
                    has_contradiction=bool(row.get("has_contradiction")),
                    reviewed=False,
                ),
                "statement": stmt,
                "evidence_ids": eids,
            }
            picks.append(card)
            decision_targets.append(card)

        ab_list: list[dict[str, Any]] = []
        missing_slots = cfg.selection.max_per_list - len(picks)
        if missing_slots > 0 and cfg.selection.allow_abstention:
            reason = (
                f"{len(picks)} of {cfg.selection.max_per_list} slots filled: "
                f"{'no eligible protein-coding genes passed' if len(picks) == 0 else 'remaining candidates did not pass'} "
                f"min_score >= {prof.min_score:.2f}, |log2FC| >= {prof.min_abs_log2fc:.2f}, "
                f"padj <= {prof.max_padj:g}, min_cohorts_sig >= {prof.min_cohorts_sig}"
                + (", undrugged filter" if prof.require_undrugged else "")
                + (", index-disease drug filter" if prof.require_clinical_drug else "")
                + (", other-indication drug filter" if prof.require_other_disease_drug else "")
                + (", genetic-support filter" if prof.require_genetic_support else "")
                + "."
            )
            ab_rec = {
                "list": pk,
                "title": _gate_title(prof.title),
                "status": decision_mod.ABSTENTION_STATUS,
                "slots": missing_slots,
                "nominated": len(picks),
                "max_slots": cfg.selection.max_per_list,
                "reason": reason,
            }
            ab_list.append(ab_rec)
            decision_abstentions.append(ab_rec)

        not_chosen = [r["gene"] for r in eligible if r["gene"] not in {p["gene"] for p in picks}][:8]
        decision_blocks.append({
            "key": pk,
            "title": _gate_title(prof.title),
            "description": prof.description,
            "weights": prof.normalized_weights(),
            "thresholds": {
                "min_score": prof.min_score,
                "min_abs_log2fc": prof.min_abs_log2fc,
                "max_padj": prof.max_padj,
                "min_cohorts_sig": prof.min_cohorts_sig,
            },
            "eligible_count": len(eligible),
            "cards": picks,
            "abstentions": ab_list,
            "not_chosen": not_chosen,
        })

    decision_check = decision_mod.check_generic_selection(
        {"targets": decision_targets, "abstentions": decision_abstentions},
        allowed_pools=allowed_pools,
        max_per_list=cfg.selection.max_per_list,
        min_per_list=cfg.selection.min_per_list,
        deduplicate=cfg.selection.deduplicate_across_lists,
    )
    if decision_check["problems"]:
        raise RuntimeError(f"Factory selection check failed: {decision_check['problems']}")

    dec_eid = evidence_id("analysis_decision", cfg.atlas_id)
    gs.add_evidence(
        dec_eid, "analysis_decision", f"ANALYSIS:decision:{cfg.atlas_id}", date=today,
        build_mode=build_mode, chosen=decision_check["chosen"],
        unique_genes_chosen=len({t["gene"] for t in decision_targets}),
        abstained_slots=decision_check["abstained_slots"], slots_total=decision_check["slots_total"],
        abstention_rate=decision_check["abstention_rate"], conditional_coverage=decision_check["conditional_coverage"],
        min_per_list=cfg.selection.min_per_list, max_per_list=cfg.selection.max_per_list,
        summary=(
            f"Thresholded 0..{cfg.selection.max_per_list} selection ({build_mode}): "
            f"{decision_check['chosen']}/{decision_check['slots_total']} slots filled "
            f"({len({t['gene'] for t in decision_targets})} unique genes), "
            f"{decision_check['abstained_slots']} abstained ({decision_check['abstention_rate']:.1%})."
        ),
    )
    gs.add_claim(dis_node, "has_selection_decision", dis_node, dec_eid)
    _register_ev(dec_eid, "analysis_decision", f"Thresholded selection ({cfg.atlas_id})", f"{decision_check['chosen']}/{decision_check['slots_total']} slots filled; abstention={decision_check['abstention_rate']:.1%}")

    gs.conn.commit()
    gs.conn.close()

    (pkg_dir / "chunks.json").write_text(json.dumps(chunks), encoding="utf-8")

    # Manifest with SHA-256 checksums
    files: list[AtlasFileEntry] = []
    total_bytes = 0
    for fname in ("kg.sqlite", "chunks.json"):
        fp = pkg_dir / fname
        sz = fp.stat().st_size
        total_bytes += sz
        files.append(AtlasFileEntry(filename=fname, sha256=sha256_file(fp), bytes=sz))

    draft_tag = " [TECHNICAL DRAFT PREVIEW - PENDING HUMAN APPROVAL]" if build_mode == "draft_preview" else ""
    manifest = AtlasManifest(
        atlas_id=cfg.atlas_id,
        version=cfg.version,
        schema_version=SUPPORTED_SCHEMA_VERSION,
        title=f"{cfg.disease.title()} Multi-Omics Atlas{draft_tag}",
        disease=f"{cfg.disease} ({cfg.mondo_id})",
        contrast_label=cfg.contrast_label,
        provenance=(
            f"Built deterministically via Universal Atlas Core ({build_mode}; "
            f"config_sha256={content_hash[:12]}, approved_by={cfg.approved_by or 'PENDING'}, "
            f"cohorts={[c.gse_id for c in cfg.cohorts]})"
        ),
        license=cfg.license,
        redistributable=cfg.redistributable if build_mode == "approved_production" else False,
        exclusions=cfg.exclusions + (
            ["Technical draft preview pending human approval; not cleared for external redistribution."]
            if build_mode == "draft_preview" else []
        ),
        maintainers=cfg.maintainers,
        language="en",
        report_url=None,
        created_utc=now_utc,
        is_synthetic=offline_inputs is not None,
        total_bytes=total_bytes,
        files=files,
    )
    (pkg_dir / "manifest.json").write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")

    pkg_validation = validate_atlas_dir(pkg_dir)
    if not pkg_validation["valid"]:
        raise RuntimeError(f"Generated package failed atlas validate: {pkg_validation['issues']}")

    # Deterministic claim verification (100% through Verifier + semantic.check)
    draft_claims: list[DraftClaim] = []
    seen_claim_genes: set[str] = set()
    for t in decision_targets:
        if t["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(t["gene"])
        draft_claims.append(DraftClaim(statement=t["statement"], gene=t["gene"], evidence_ids=[meta_ev_ids[t["gene"]]]))
    sig_up = [c for c in top_candidates if c["meta_padj"] < 0.05 and c["meta_log2fc"] >= 0.5 and c.get("evidence_id")]
    sig_down = [c for c in top_candidates if c["meta_padj"] < 0.05 and c["meta_log2fc"] <= -0.5 and c.get("evidence_id")]
    for cand in sig_up[:6]:
        if cand["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(cand["gene"])
        draft_claims.append(DraftClaim(
            statement=f"{cand['gene']} (RNA) is higher {cfg.contrast_label} (log2FC {cand['meta_log2fc']:.2f}, padj {cand['meta_padj']:.2e}).",
            gene=cand["gene"], evidence_ids=[cand["evidence_id"]],
        ))
    for cand in sig_down[:4]:
        if cand["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(cand["gene"])
        draft_claims.append(DraftClaim(
            statement=f"{cand['gene']} (RNA) is lower {cfg.contrast_label} (log2FC {cand['meta_log2fc']:.2f}, padj {cand['meta_padj']:.2e}).",
            gene=cand["gene"], evidence_ids=[cand["evidence_id"]],
        ))

    with ReadOnlyAtlasStore(pkg_dir) as st:
        verified_claims, _cites, ver_errors = verify_claims_against_store(draft_claims, st)
        stats = st.stats()
    if ver_errors:
        raise RuntimeError(f"Factory deterministic verification failed: {ver_errors}")

    # Build Cytoscape network payload
    network_payload = build_cytoscape_network(
        disease_name=cfg.disease,
        mondo_id=cfg.mondo_id,
        top_candidates=top_candidates,
        drugs=all_drugs_display,
        string_edges=string_edges,
        string_ev_map=string_ev_map,
    )

    # Presentation modules metadata (strictly separated from scientific layers!)
    pres_modules = [
        PresentationModuleRecord(key="traffic_lights", enabled=True, depends_on_layers=["bulk_expression", "open_targets"]),
        PresentationModuleRecord(key="dirichlet_stability_charts", enabled=bool(top_candidates), depends_on_layers=["bulk_expression"]),
        PresentationModuleRecord(key="forest_plot", enabled=bool(cohort_summaries), depends_on_layers=["bulk_expression"]),
        PresentationModuleRecord(key="component_heatmap", enabled=bool(top_candidates), depends_on_layers=["bulk_expression"]),
        PresentationModuleRecord(key="cytoscape_network_view", enabled=bool(network_payload["counts"]["nodes"] > 1), depends_on_layers=["bulk_expression", "string_network"]),
        PresentationModuleRecord(key="protein_3d_viewer", enabled=af_ok, depends_on_layers=["uniprot", "alphafold_structures"], notes="Includes textual/no-WebGL fallback table."),
        PresentationModuleRecord(key="evidence_modal", enabled=True, depends_on_layers=["bulk_expression"]),
    ]

    coverage_doc = CoverageSummary(
        schema_version=cfg.schema_version,
        atlas_id=cfg.atlas_id,
        version=cfg.version,
        disease=cfg.disease,
        mondo_id=cfg.mondo_id,
        build_mode=build_mode,  # type: ignore[arg-type]
        config_content_sha256=content_hash,
        approval_verified=bool(val.get("approval_verified")),
        approved_by=cfg.approved_by,
        generated_utc=now_utc,
        gene_universe=hgnc_audit,
        layers=[lifecycle_map[k] for k in CANONICAL_LAYER_NAMES if k in lifecycle_map],
        presentation_modules=pres_modules,
        warnings=warnings,
    )
    (out_dir / "coverage.json").write_text(coverage_doc.model_dump_json(indent=2) + "\n", encoding="utf-8")

    inputs_doc = {
        "schema_version": cfg.schema_version,
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "mondo_id": cfg.mondo_id,
        "build_mode": build_mode,
        "config_content_sha256": content_hash,
        "approved_by": cfg.approved_by,
        "approved_utc": cfg.approved_utc,
        "generated_utc": now_utc,
        "processed_layers": [l.key for l in coverage_doc.layers if l.processed],
        "ranking_profiles": [p.key for p in cfg.ranking.profiles],
        "sensitivity": cfg.sensitivity.model_dump(mode="json"),
        "exclusions": cfg.exclusions,
        "cohort_overlap_audit": overlap_audit,
        "inputs": checksums,
    }
    (out_dir / "inputs.json").write_text(json.dumps(inputs_doc, indent=2) + "\n", encoding="utf-8")

    decisions_doc = {
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "build_mode": build_mode,
        "composition_active": composition_active,
        "terminology_mode": terminology_mode,
        "decision_evidence_id": dec_eid,
        "policy": cfg.selection.model_dump(mode="json"),
        "summary": {**decision_check, "unique_genes_chosen": len({t["gene"] for t in decision_targets})},
        "blocks": decision_blocks,
    }
    (out_dir / "decisions.json").write_text(json.dumps(decisions_doc, indent=2) + "\n", encoding="utf-8")

    # Volcano + cross-cohort heatmap + forest plot payload
    v_df = target_universe_df.head(1500)
    volcano_points = [
        {
            "gene": str(r.gene),
            "log2fc": round(float(r.log2fc), 3),
            "neg_log10_padj": round(min(50.0, -math.log10(max(float(r.padj), 1e-50))), 3),
            "sig": bool(r.significant),
        }
        for r in v_df.itertuples(index=False)
    ]
    cohort_ids = [c["gse_id"] for c in cohort_summaries]
    heatmap_genes = [c["gene"] for c in top_candidates[:15]]
    cohort_heatmap = {
        "cohorts": cohort_ids,
        "genes": heatmap_genes,
        "z": [[cohort_lfc_lookup.get(g, {}).get(gse) for gse in cohort_ids] for g in heatmap_genes],
    }
    forest_data = {g: forest_by_gene.get(g, []) for g in [c["gene"] for c in top_candidates[:25]]}

    # Collect cited evidence records for crisp catalog
    referenced_eids: set[str] = {dec_eid}
    for co in cohort_summaries:
        if co.get("evidence_id"):
            referenced_eids.add(str(co["evidence_id"]))
    for f in verified_claims:
        referenced_eids.update(f.evidence_ids)
    for t in decision_targets:
        referenced_eids.update(t.get("evidence_ids") or [])
    for rows in profile_top25.values():
        for r in rows:
            referenced_eids.update(r.get("evidence_ids") or [])
            if r.get("evidence_id"):
                referenced_eids.add(str(r["evidence_id"]))
    for rows in category_views.values():
        for r in rows:
            referenced_eids.update(r.get("evidence_ids") or [])
            if r.get("evidence_id"):
                referenced_eids.add(str(r["evidence_id"]))
    for dr in [d for d in all_drugs_display if d.get("indication_scope") == "index_disease"][:80]:
        if dr.get("evidence_id"):
            referenced_eids.add(str(dr["evidence_id"]))
    for dr in [d for d in all_drugs_display if d.get("indication_scope") == "other_indications"][:60]:
        if dr.get("evidence_id"):
            referenced_eids.add(str(dr["evidence_id"]))
    for u in uniprot_rows:
        if u.get("evidence_id"):
            referenced_eids.add(str(u["evidence_id"]))
    for pr in (proteins_3d_payload.get("summary_rows") or []):
        if pr.get("evidence_id"):
            referenced_eids.add(str(pr["evidence_id"]))
    if pathways_result:
        for d in ("upregulated", "downregulated"):
            for pr in pathways_result[d]["rows"]:
                if pr.get("evidence_id"):
                    referenced_eids.add(str(pr["evidence_id"]))
    for e in network_payload["edges_table"]:
        if e.get("ev"):
            referenced_eids.add(str(e["ev"]))
    for cres in connector_results.values():
        if cres.get("valid"):
            for rec in cres["records"][:120]:
                if rec.get("evidence_id"):
                    referenced_eids.add(str(rec["evidence_id"]))

    cited_evidence_catalog = [v for k, v in evidence_catalog.items() if k in referenced_eids]

    report_path = render_modular_report(
        manifest=manifest.model_dump(),
        stats=stats,
        top_candidates=top_candidates,
        volcano_points=volcano_points,
        cohorts=cohort_summaries,
        verified_findings=[c.model_dump() for c in verified_claims],
        abstentions=decision_abstentions,
        drugs=all_drugs_display,
        inputs_checksums=checksums,
        dest_html=out_dir / "report.html",
        layers_status=[l.model_dump() for l in coverage_doc.layers],
        ranking_profiles=[p.model_dump(mode="json") for p in cfg.ranking.profiles],
        default_profile=cfg.ranking.default_profile,
        profile_top25=profile_top25,
        decisions=decisions_doc,
        uniprot_entries=uniprot_rows,
        cohort_heatmap=cohort_heatmap,
        evidence_catalog=cited_evidence_catalog,
        # Block 8 Universal Atlas Core payloads
        build_mode=build_mode,
        coverage_summary=coverage_doc.model_dump(),
        hgnc_audit=hgnc_audit,
        cohort_overlap_audit=overlap_audit,
        forest_data=forest_data,
        profile_sensitivity=profile_sensitivity,
        profile_reconciliation=profile_reconciliation,
        pathways_result=pathways_result,
        ot_target_profiles=ot_target_profiles,
        network_payload=network_payload,
        proteins_3d=proteins_3d_payload,
        category_views=category_views,
        category_definitions=CATEGORY_DEFINITIONS,
        optional_connectors={
            k: {
                "valid": v["valid"],
                "view": v.get("view", k),
                "row_count": v.get("row_count", 0),
                "records": v.get("records", [])[:100],
                "errors": v.get("errors", []),
                "warnings": v.get("warnings", []),
                "lifecycle": v["lifecycle"].model_dump(),
            }
            for k, v in connector_results.items()
        },
        split_site_dir=(out_dir / "site") if emit_split_site else None,
    )

    # M27 target gate verification: fail hard if 'target' wording appears without active composition adjustment
    target_gate = verify_mod.check_target_gate(
        decisions_doc,
        report_html=Path(report_path).read_text(encoding="utf-8"),
        composition_active=composition_active,
    )
    if not target_gate["passed"]:
        raise RuntimeError(f"M27 target gate verification failed: {target_gate['violations']}")

    install_res = None
    if install_home is not None:
        install_res = PackageManager(home=install_home).install(cfg.atlas_id, source=pkg_dir)

    return {
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "build_mode": build_mode,
        "composition_active": composition_active,
        "terminology_mode": terminology_mode,
        "target_gate": target_gate,
        "config_content_sha256": content_hash,
        "package_dir": str(pkg_dir),
        "report_html": str(report_path),
        "split_site_dir": str(out_dir / "site") if emit_split_site else None,
        "inputs_json": str(out_dir / "inputs.json"),
        "decisions_json": str(out_dir / "decisions.json"),
        "coverage_json": str(out_dir / "coverage.json"),
        "stats": stats,
        "hgnc_denominators": hgnc_audit["denominators"],
        "verified_findings_count": len(verified_claims),
        "abstentions_count": len(decision_abstentions),
        "decision_summary": decisions_doc["summary"],
        "processed_layers": [l.key for l in coverage_doc.layers if l.processed],
        "active_layers": [l.key for l in coverage_doc.layers if l.processed],
        "package_validation": pkg_validation,
        "installed": install_res,
    }
