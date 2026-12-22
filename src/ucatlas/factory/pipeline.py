"""Deterministic modular Atlas Factory pipeline (strictly gated by human approval in config.yaml).

Supports both:
- Real public builds from free APIs (NCBI GEO series matrix + GPL annot, Open Targets GraphQL, UniProt REST)
  with frozen SHA-256 input manifests (`inputs.json`), and
- 100% offline deterministic builds via `offline_inputs` for unit tests and CI.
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
    validate_atlas_config,
)
from .discover import OT_GRAPHQL
from .render_modular import render_modular_report


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _geo_series_prefix(acc: str) -> str:
    return re.sub(r"\d{1,3}$", "nnn", acc)


def _download_cached(url: str, cache_path: Path, timeout: int = 60) -> tuple[bytes, str]:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        raw = cache_path.read_bytes()
    else:
        resp = requests.get(url, timeout=timeout)
        resp.raise_for_status()
        raw = resp.content
        cache_path.write_bytes(raw)
    return raw, _sha256_bytes(raw)


def _load_gpl_probe_map(gpl_id: str, cache_dir: Path) -> tuple[dict[str, str], dict[str, Any]]:
    """Download and parse GEO platform annotation (`GPL*.annot.gz`) into probe_id -> primary HGNC symbol."""
    prefix = _geo_series_prefix(gpl_id)
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    raw, digest = _download_cached(url, cache_dir / f"{gpl_id}.annot.gz")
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
        if re.fullmatch(r"[A-Z][A-Z0-9-]{1,18}", sym):
            probe_map[pid] = sym
    return probe_map, {"name": f"{gpl_id}.annot.gz", "source": url, "bytes": len(raw), "sha256": digest}


def _parse_geo_series_matrix(
    spec: CohortSpec,
    cache_dir: Path,
) -> tuple[pd.DataFrame, list[int], list[int], str, list[dict[str, Any]]]:
    """Download and parse a GEO series_matrix.txt.gz into gene-level expression matrix + case/control indices."""
    prefix = _geo_series_prefix(spec.gse_id)
    fname = f"{spec.gse_id}_series_matrix.txt.gz"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{spec.gse_id}/matrix/{fname}"
    raw, digest = _download_cached(url, cache_dir / fname)
    checksums = [{"name": fname, "source": url, "bytes": len(raw), "sha256": digest}]

    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    sample_titles: list[str] = []
    sample_chars: list[list[str]] = []
    gpl_id = spec.platform
    table_lines: list[str] = []
    in_table = False

    for line in text.splitlines():
        if line.startswith("!Series_platform_id") and not gpl_id:
            parts = [p.strip('"') for p in line.split("\t")[1:] if p.strip('"')]
            if parts:
                gpl_id = parts[0]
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

    case_re = re.compile(spec.case_pattern, re.I)
    ctrl_re = re.compile(spec.control_pattern, re.I)
    case_idx: list[int] = []
    ctrl_idx: list[int] = []
    for i, meta in enumerate(sample_meta):
        is_ctrl = bool(ctrl_re.search(meta))
        is_case = bool(case_re.search(meta))
        if is_ctrl and not is_case:
            ctrl_idx.append(i)
        elif is_case and not is_ctrl:
            case_idx.append(i)

    if len(case_idx) < spec.min_samples_per_group or len(ctrl_idx) < spec.min_samples_per_group:
        raise ValueError(
            f"{spec.gse_id}: matched {len(case_idx)} case and {len(ctrl_idx)} control samples "
            f"(need >= {spec.min_samples_per_group} per group). Check case_pattern/control_pattern."
        )

    df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df = df.apply(pd.to_numeric, errors="coerce").dropna(how="all")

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

    return df, case_idx, ctrl_idx, gpl_id or "GEO", checksums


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
        })

    meta = pd.DataFrame(rows)
    if meta.empty:
        return meta
    meta["padj"] = sp_stats.false_discovery_control(meta["pvalue"].to_numpy(float), method="bh")
    meta["significant"] = (meta["padj"] < 0.05) & (meta["log2fc"].abs() >= 0.5)
    return meta.sort_values("padj").reset_index(drop=True)


def _fetch_open_targets_data(ot_id: str, cache_dir: Path, timeout: int = 30) -> tuple[dict[str, Any], dict[str, Any]]:
    """Fetch top 500 associated targets and known clinical drugs from Open Targets GraphQL."""
    cache_path = cache_dir / f"opentargets_{ot_id}.json"
    if cache_path.exists():
        raw = cache_path.read_bytes()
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
    data = (json.loads(raw.decode("utf-8")).get("data") or {}).get("disease") or {}
    return data, {"name": cache_path.name, "source": f"{OT_GRAPHQL} ({ot_id})", "bytes": len(raw), "sha256": _sha256_bytes(raw)}


def _fetch_uniprot_batch(genes: list[str], cache_dir: Path, timeout: int = 30) -> tuple[dict[str, dict[str, Any]], dict[str, Any] | None]:
    """Fetch reviewed human Swiss-Prot entries for top candidates from UniProt REST."""
    if not genes:
        return {}, None
    cache_path = cache_dir / "uniprot_top.json"
    if cache_path.exists():
        raw = cache_path.read_bytes()
    else:
        query_terms = " OR ".join(f"gene_exact:{g}" for g in genes[:30])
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
    return out, {"name": cache_path.name, "source": "https://rest.uniprot.org/uniprotkb/search", "bytes": len(raw), "sha256": _sha256_bytes(raw)}


def _score_profile_rows(
    base_rows: list[dict[str, Any]],
    profile: RankingProfileSpec,
) -> list[dict[str, Any]]:
    """Score every gene deterministically under a configured ranking profile's normalized weights."""
    weights = profile.normalized_weights()
    scored: list[dict[str, Any]] = []
    for base in base_rows:
        comps = base["components"]
        score = round(sum(weights[k] * comps.get(k, 0.0) for k in weights), 4)
        scored.append({
            **base,
            "profile": profile.key,
            "score": score,
            "weighted_components": {k: round(weights[k] * comps.get(k, 0.0), 4) for k in weights},
        })
    scored.sort(key=lambda r: (-r["score"], r["meta_padj"], r["gene"]))
    return scored


def _is_eligible(row: dict[str, Any], profile: RankingProfileSpec, drugged_genes: set[str]) -> bool:
    if row["score"] < profile.min_score:
        return False
    if abs(row["meta_log2fc"]) < profile.min_abs_log2fc:
        return False
    if row["meta_padj"] > profile.max_padj:
        return False
    if row["n_cohorts_sig"] < profile.min_cohorts_sig:
        return False
    if profile.require_undrugged and row["gene"] in drugged_genes:
        return False
    if profile.require_clinical_drug and row["gene"] not in drugged_genes:
        return False
    if profile.require_genetic_support and row["ot_genetic"] <= 0.0:
        return False
    return True


def build_atlas_from_config(
    config_path: Path | str,
    *,
    output_dir: Path | None = None,
    install_home: Path | None = None,
    offline_inputs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build a verified multi-omics atlas package and unified HTML report from an approved config.yaml.

    Refuses to run unless `approved == True` and `approved_by` is set in `config.yaml`.
    """
    cfg_path = Path(config_path).resolve()
    val = validate_atlas_config(cfg_path)
    if not val["ready_to_build"]:
        raise PermissionError(
            f"Build blocked by Atlas Factory gate for {cfg_path}: {val['issues']}"
        )

    cfg = AtlasFactoryConfig.model_validate(yaml.safe_load(cfg_path.read_text(encoding="utf-8")))
    out_dir = Path(output_dir).resolve() if output_dir else cfg_path.parent
    pkg_dir = out_dir / "package"
    cache_dir = out_dir / "cache"
    pkg_dir.mkdir(parents=True, exist_ok=True)

    today = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    checksums: list[dict[str, Any]] = []
    cohort_des: dict[str, pd.DataFrame] = {}
    cohort_summaries: list[dict[str, Any]] = []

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
                "n_case": len(entry["case_idx"]),
                "n_control": len(entry["control_idx"]),
                "genes_tested": len(de),
                "genes_sig": int(de["significant"].sum()),
            })
        ot_data = (offline_inputs.get("open_targets") or {}) if cfg.layers.open_targets.enabled else {}
        uniprot_data = (offline_inputs.get("uniprot") or {}) if cfg.layers.uniprot.enabled else {}
        checksums.append({"name": "offline_fixture", "source": "in-memory test fixture", "bytes": 0, "sha256": _sha256_bytes(b"offline")})
    else:
        for spec in cfg.cohorts:
            df, case_idx, ctrl_idx, plat, cks = _parse_geo_series_matrix(spec, cache_dir)
            checksums.extend(cks)
            de = _compute_cohort_de(df, case_idx, ctrl_idx)
            cohort_des[spec.gse_id] = de
            cohort_summaries.append({
                "gse_id": spec.gse_id,
                "title": spec.title or spec.gse_id,
                "platform": plat,
                "n_case": len(case_idx),
                "n_control": len(ctrl_idx),
                "genes_tested": len(de),
                "genes_sig": int(de["significant"].sum()),
            })
        if cfg.layers.open_targets.enabled:
            ot_id = cfg.open_targets_id or cfg.mondo_id.replace(":", "_")
            ot_data, ot_ck = _fetch_open_targets_data(ot_id, cache_dir)
            checksums.append(ot_ck)
        else:
            ot_data = {}
        uniprot_data = {}

    meta_df = _meta_analyze(cohort_des)

    # Parse Open Targets associations & clinical drugs
    ot_assoc: dict[str, dict[str, Any]] = {}
    for row in ((ot_data.get("associatedTargets") or {}).get("rows") or []):
        sym = str((row.get("target") or {}).get("approvedSymbol") or "").upper()
        if not sym:
            continue
        dt_scores = {d["id"]: float(d["score"]) for d in (row.get("datatypeScores") or []) if d.get("id")}
        ot_assoc[sym] = {
            "score": float(row.get("score") or 0.0),
            "genetic_association": dt_scores.get("genetic_association", 0.0),
            "known_drug": dt_scores.get("known_drug", 0.0),
            "literature": dt_scores.get("literature", 0.0),
        }

    ot_drugs_list: list[dict[str, Any]] = []
    drugs_by_gene: dict[str, list[dict[str, Any]]] = {}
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
                item = {"gene": sym, "drug": dname, "max_clinical_stage": stage_str}
                ot_drugs_list.append(item)
                drugs_by_gene.setdefault(sym, []).append(item)
    drugged_genes = set(drugs_by_gene.keys())

    # Build base stream components for every meta-analyzed gene
    base_rows: list[dict[str, Any]] = []
    n_cohorts_total = max(1, len(cfg.cohorts))
    for row in meta_df.itertuples(index=False):
        g = str(row.gene).upper()
        lfc = float(row.log2fc)
        padj = float(row.padj)
        sig_same = int(row.cohorts_significant_up if lfc > 0 else row.cohorts_significant_down)
        c_expr = round(min(1.0, abs(lfc) / 3.0) if padj < 0.05 else 0.0, 4)
        c_rep = round(sig_same / n_cohorts_total, 4)
        ot_rec = ot_assoc.get(g, {})
        c_ot = round(float(ot_rec.get("score") or 0.0), 4)
        c_gen = round(float(ot_rec.get("genetic_association") or 0.0), 4)
        c_clin = 1.0 if g in drugged_genes else 0.0
        c_nov = 0.0 if g in drugged_genes else 1.0
        base_rows.append({
            "gene": g,
            "meta_log2fc": lfc,
            "meta_padj": padj,
            "i2": float(row.i2),
            "cohorts": int(row.cohorts),
            "n_cohorts_sig": sig_same,
            "ot_score": c_ot,
            "ot_genetic": c_gen,
            "has_clinical_drug": g in drugged_genes,
            "drugs": [f"{d['drug']} ({d['max_clinical_stage']})" for d in drugs_by_gene.get(g, [])[:3]],
            "components": {
                "expression": c_expr,
                "replication": c_rep,
                "genetics": c_gen,
                "open_targets": c_ot,
                "clinical_precedence": c_clin,
                "novelty": c_nov,
            },
        })

    # Score all configured ranking profiles
    profile_rankings: dict[str, list[dict[str, Any]]] = {}
    for prof in cfg.ranking.profiles:
        profile_rankings[prof.key] = _score_profile_rows(base_rows, prof)

    default_ranked = profile_rankings[cfg.ranking.default_profile]
    top_30_genes = [r["gene"] for r in default_ranked[:30]]

    if offline_inputs is None and cfg.layers.uniprot.enabled and top_30_genes:
        try:
            uniprot_data, up_ck = _fetch_uniprot_batch(top_30_genes, cache_dir)
            if up_ck:
                checksums.append(up_ck)
        except Exception:
            uniprot_data = {}

    # Determine keep_genes (top 500 default + top 50 per profile + all significant + all drugged)
    keep_genes: set[str] = (
        {r["gene"] for r in default_ranked[:500]}
        | {r["gene"] for r in default_ranked if r["meta_padj"] < 0.05}
        | {d["gene"] for d in ot_drugs_list}
    )
    for rows in profile_rankings.values():
        keep_genes.update(r["gene"] for r in rows[:50])

    # Build 3-table GraphStore SQLite package
    db_path = pkg_dir / "kg.sqlite"
    if db_path.exists():
        db_path.unlink()
    gs = GraphStore(db_path)
    dis_node = f"DISEASE:{cfg.mondo_id}"
    gs.add_node(dis_node, "Disease", cfg.disease, mondo=cfg.mondo_id)

    chunks: list[dict[str, Any]] = []
    evidence_catalog: dict[str, dict[str, Any]] = {}

    def _register_ev(eid: str, etype: str, label: str, detail: str, link: str | None = None) -> None:
        evidence_catalog[eid] = {
            "id": eid,
            "type": etype,
            "label": label,
            "detail": detail,
            "link": link,
        }

    # 1. Cohort metadata records
    for co in cohort_summaries:
        eid = evidence_id("cohort_metadata", cfg.atlas_id, co["gse_id"])
        co["evidence_id"] = eid
        summary_txt = f"{co['gse_id']} ({co['platform']}): {co['n_case']} cases vs {co['n_control']} controls ({co['genes_sig']} significant DE genes)."
        gs.add_node(f"DATASET:{co['gse_id']}", "Dataset", co["gse_id"], platform=co["platform"])
        gs.add_evidence(
            eid,
            "cohort_metadata",
            f"DATASET:{co['gse_id']}",
            date=today,
            cohort=co["gse_id"],
            title=co["title"],
            platform=co["platform"],
            n_case=co["n_case"],
            n_control=co["n_control"],
            genes_tested=co["genes_tested"],
            genes_sig=co["genes_sig"],
            summary=summary_txt,
        )
        gs.add_claim(dis_node, "has_cohort", f"DATASET:{co['gse_id']}", eid)
        _register_ev(eid, "cohort_metadata", co["gse_id"], summary_txt, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={co['gse_id']}")
        chunks.append({
            "evidence_id": eid,
            "source": f"DATASET:{co['gse_id']}",
            "title": f"cohort {co['gse_id']}",
            "gene": "",
            "text": f"cohort {co['gse_id']} {cfg.disease} {co['title']}",
        })

    # 2. Per-cohort omics_de + expression_meta
    meta_ev_ids: dict[str, str] = {}
    cohort_lfc_lookup: dict[str, dict[str, float]] = {}

    for g in sorted(keep_genes):
        gs.add_node(f"GENE:{g}", "Gene", g, symbol=g)

    for gse, de_df in cohort_des.items():
        sub = de_df[de_df["gene"].isin(keep_genes)]
        for row in sub.itertuples(index=False):
            g = str(row.gene).upper()
            lfc_r = round(float(row.log2fc), 4)
            cohort_lfc_lookup.setdefault(g, {})[gse] = lfc_r
            eid = evidence_id("omics_de", cfg.atlas_id, gse, g)
            gs.add_evidence(
                eid,
                "omics_de",
                f"DATASET:{gse}",
                date=today,
                gene=g,
                cohort=gse,
                contrast=cfg.contrast_label,
                layer="rna",
                log2fc=lfc_r,
                se=round(float(row.se), 4),
                pvalue=float(row.pvalue),
                padj=float(row.padj),
                n_disease=int(row.n_case),
                n_control=int(row.n_control),
                significant=bool(row.significant),
            )
            gs.add_claim(f"GENE:{g}", "differentially_expressed_in", dis_node, eid)

    for row in meta_df.itertuples(index=False):
        g = str(row.gene).upper()
        if g not in keep_genes:
            continue
        eid = evidence_id("expression_meta", cfg.atlas_id, g)
        meta_ev_ids[g] = eid
        gs.add_evidence(
            eid,
            "expression_meta",
            "DATASET:META",
            date=today,
            gene=g,
            layer="rna",
            log2fc=round(float(row.log2fc), 4),
            se=round(float(row.se), 4),
            pvalue=float(row.pvalue),
            padj=float(row.padj),
            i2=float(row.i2),
            cohorts=int(row.cohorts),
            cohorts_significant_up=int(row.cohorts_significant_up),
            cohorts_significant_down=int(row.cohorts_significant_down),
            significant=bool(row.significant),
        )
        gs.add_claim(f"GENE:{g}", "meta_differentially_expressed_in", dis_node, eid)
        _register_ev(
            eid,
            "expression_meta",
            f"{g} meta-analysis",
            f"log2FC {row.log2fc:+.2f}, padj {row.padj:.2e}, I²={row.i2:.2f}, cohorts={int(row.cohorts)} (up={int(row.cohorts_significant_up)}, down={int(row.cohorts_significant_down)})",
        )
        chunks.append({
            "evidence_id": eid,
            "source": "DATASET:META",
            "title": f"expression_meta {g}",
            "gene": g,
            "text": f"expression_meta {g} {cfg.disease} log2fc={row.log2fc:.2f}",
        })

    # 3. Open Targets associations & clinical drugs + UniProt
    ot_ev_ids: dict[str, str] = {}
    for g, ot in ot_assoc.items():
        if g not in keep_genes:
            continue
        eid = evidence_id("open_targets_association", cfg.atlas_id, g)
        ot_ev_ids[g] = eid
        gs.add_evidence(
            eid,
            "open_targets_association",
            "Open Targets Platform",
            date=today,
            gene=g,
            disease=cfg.disease,
            score=round(ot["score"], 4),
            genetic_association=round(ot["genetic_association"], 4),
            known_drug=round(ot["known_drug"], 4),
        )
        gs.add_claim(f"GENE:{g}", "associated_with", dis_node, eid)
        _register_ev(
            eid,
            "open_targets_association",
            f"Open Targets · {g}",
            f"overall score={ot['score']:.3f}, genetics={ot['genetic_association']:.3f}, clinical drug score={ot['known_drug']:.3f}",
            f"https://platform.opentargets.org/disease/{cfg.open_targets_id or cfg.mondo_id.replace(':', '_')}",
        )

    for dr in ot_drugs_list:
        g = dr["gene"]
        if g not in keep_genes:
            continue
        eid = evidence_id("open_targets_drug", cfg.atlas_id, g, dr["drug"])
        dr["evidence_id"] = eid
        gs.add_node(f"DRUG:{dr['drug']}", "Drug", dr["drug"])
        gs.add_evidence(
            eid,
            "open_targets_drug",
            "Open Targets Platform",
            date=today,
            gene=g,
            drug=dr["drug"],
            max_clinical_stage=dr["max_clinical_stage"],
        )
        gs.add_claim(f"DRUG:{dr['drug']}", "targets", f"GENE:{g}", eid)
        _register_ev(
            eid,
            "open_targets_drug",
            f"{dr['drug']} → {g}",
            f"Open Targets clinical stage {dr['max_clinical_stage']} in {cfg.disease}",
        )

    uniprot_rows: list[dict[str, Any]] = []
    for g, up in uniprot_data.items():
        if g not in keep_genes:
            continue
        eid = evidence_id("uniprot_entry", cfg.atlas_id, g)
        gs.add_evidence(
            eid,
            "uniprot_entry",
            "UniProtKB/Swiss-Prot",
            date=today,
            gene=g,
            accession=up["accession"],
            protein_name=up.get("protein_name", ""),
            url=up.get("url", ""),
        )
        gs.add_claim(f"GENE:{g}", "has_uniprot_entry", dis_node, eid)
        _register_ev(
            eid,
            "uniprot_entry",
            f"UniProt {up['accession']} ({g})",
            up.get("protein_name", "") or f"Reviewed Swiss-Prot entry for {g}",
            up.get("url") or f"https://www.uniprot.org/uniprotkb/{up['accession']}",
        )
        uniprot_rows.append({**up, "evidence_id": eid})

    # Store per-profile top-25 rankings in kg.sqlite & prepare view tables
    profile_top25: dict[str, list[dict[str, Any]]] = {}
    for prof in cfg.ranking.profiles:
        top25 = profile_rankings[prof.key][:25]
        enriched: list[dict[str, Any]] = []
        for rank_i, cand in enumerate(top25, 1):
            g = cand["gene"]
            r_eid = evidence_id("analysis_ranking", cfg.atlas_id, prof.key, g)
            gs.add_evidence(
                r_eid,
                "analysis_ranking",
                f"ANALYSIS:ranking:{cfg.atlas_id}:{prof.key}",
                date=today,
                gene=g,
                profile=prof.key,
                rank=rank_i,
                score=cand["score"],
                meta_log2fc=round(cand["meta_log2fc"], 4),
            )
            gs.add_claim(f"GENE:{g}", "ranked_in", dis_node, r_eid)
            eids = [x for x in [meta_ev_ids.get(g), ot_ev_ids.get(g)] if x]
            enriched.append({
                **cand,
                "rank": rank_i,
                "evidence_id": meta_ev_ids.get(g, ""),
                "evidence_ids": eids,
                "uniprot_accession": (uniprot_data.get(g) or {}).get("accession"),
            })
        profile_top25[prof.key] = enriched

    top_candidates = profile_top25[cfg.ranking.default_profile]

    # 4. Calibrated 0..max_per_list selection reusing ucatlas.decision.check_generic_selection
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
            if _is_eligible(row, prof, drugged_genes) and row["gene"] in meta_ev_ids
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
            eids = [meta_ev_ids[g]]
            if g in ot_ev_ids:
                eids.append(ot_ev_ids[g])
            card = {
                "gene": g,
                "list": pk,
                "profile_title": prof.title,
                "score": row["score"],
                "meta_log2fc": round(row["meta_log2fc"], 3),
                "meta_padj": row["meta_padj"],
                "i2": row["i2"],
                "n_cohorts_sig": row["n_cohorts_sig"],
                "cohorts": row["cohorts"],
                "ot_score": row["ot_score"],
                "ot_genetic": row["ot_genetic"],
                "drugs": row["drugs"],
                "uniprot_accession": (uniprot_data.get(g) or {}).get("accession"),
                "direction": direction_tag,
                "components": row["components"],
                "statement": stmt,
                "evidence_ids": eids,
            }
            picks.append(card)
            decision_targets.append(card)

        ab_list: list[dict[str, Any]] = []
        missing_slots = cfg.selection.max_per_list - len(picks)
        if missing_slots > 0 and cfg.selection.allow_abstention:
            if len(picks) == 0:
                reason = (
                    f"0 of {cfg.selection.max_per_list} slots filled: no eligible genes passed "
                    f"min_score >= {prof.min_score:.2f}, |log2FC| >= {prof.min_abs_log2fc:.2f}, "
                    f"padj <= {prof.max_padj:g}, min_cohorts_sig >= {prof.min_cohorts_sig}"
                    + (", undrugged filter" if prof.require_undrugged else "")
                    + (", clinical-drug filter" if prof.require_clinical_drug else "")
                    + (", genetic-support filter" if prof.require_genetic_support else "")
                    + "."
                )
            else:
                reason = (
                    f"Only {len(picks)} of {cfg.selection.max_per_list} slots filled: remaining candidates did not pass "
                    f"the configured thresholds (min_score >= {prof.min_score:.2f}, min_cohorts_sig >= {prof.min_cohorts_sig}) "
                    f"or were already nominated in a higher-priority list."
                )
            ab_rec = {
                "list": pk,
                "title": prof.title,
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
            "title": prof.title,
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
        raise RuntimeError(f"Factory calibrated decision check failed: {decision_check['problems']}")

    dec_eid = evidence_id("analysis_decision", cfg.atlas_id)
    gs.add_evidence(
        dec_eid,
        "analysis_decision",
        f"ANALYSIS:decision:{cfg.atlas_id}",
        date=today,
        chosen=decision_check["chosen"],
        abstained_slots=decision_check["abstained_slots"],
        slots_total=decision_check["slots_total"],
        abstention_rate=decision_check["abstention_rate"],
        conditional_coverage=decision_check["conditional_coverage"],
        min_per_list=cfg.selection.min_per_list,
        max_per_list=cfg.selection.max_per_list,
        active_layers=cfg.layers.active_names(),
        inactive_layers=cfg.layers.inactive_names(),
        summary=(
            f"Calibrated selection ({cfg.selection.min_per_list}..{cfg.selection.max_per_list} per list): "
            f"{decision_check['chosen']}/{decision_check['slots_total']} nominated, "
            f"{decision_check['abstained_slots']} abstained (abstention_rate={decision_check['abstention_rate']:.2%})."
        ),
    )
    gs.add_claim(dis_node, "has_calibrated_decision", dis_node, dec_eid)
    _register_ev(
        dec_eid,
        "analysis_decision",
        f"Calibrated decision ({cfg.atlas_id})",
        f"{decision_check['chosen']}/{decision_check['slots_total']} nominated across {len(decision_blocks)} lists; abstention_rate={decision_check['abstention_rate']:.1%}",
    )

    gs.conn.commit()
    gs.conn.close()

    (pkg_dir / "chunks.json").write_text(json.dumps(chunks), encoding="utf-8")

    # Write manifest.json with exact SHA-256 checksums
    files: list[AtlasFileEntry] = []
    total_bytes = 0
    for fname in ("kg.sqlite", "chunks.json"):
        fp = pkg_dir / fname
        sz = fp.stat().st_size
        total_bytes += sz
        files.append(AtlasFileEntry(filename=fname, sha256=sha256_file(fp), bytes=sz))

    manifest = AtlasManifest(
        atlas_id=cfg.atlas_id,
        version=cfg.version,
        schema_version=SUPPORTED_SCHEMA_VERSION,
        title=f"{cfg.disease.title()} Multi-Omics Atlas (Atlas Factory)",
        disease=f"{cfg.disease} ({cfg.mondo_id})",
        contrast_label=cfg.contrast_label,
        provenance=(
            f"Built deterministically via Atlas Factory from human-approved config.yaml "
            f"(approved_by={cfg.approved_by}, cohorts={[c.gse_id for c in cfg.cohorts]}, "
            f"active_layers={cfg.layers.active_names()})"
        ),
        license=cfg.license,
        redistributable=cfg.redistributable,
        exclusions=cfg.exclusions,
        maintainers=cfg.maintainers,
        language="en",
        report_url=None,
        created_utc=datetime.now(timezone.utc).isoformat(),
        is_synthetic=offline_inputs is not None,
        total_bytes=total_bytes,
        files=files,
    )
    (pkg_dir / "manifest.json").write_text(manifest.model_dump_json(indent=2) + "\n", encoding="utf-8")

    pkg_validation = validate_atlas_dir(pkg_dir)
    if not pkg_validation["valid"]:
        raise RuntimeError(f"Generated package failed atlas validate: {pkg_validation['issues']}")

    # Assemble deterministic overview + decision findings and verify 100% through Verifier + semantic.check
    draft_claims: list[DraftClaim] = []
    seen_claim_genes: set[str] = set()
    for t in decision_targets:
        if t["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(t["gene"])
        draft_claims.append(DraftClaim(
            statement=t["statement"],
            gene=t["gene"],
            evidence_ids=[meta_ev_ids[t["gene"]]],
        ))
    # Also ensure top upregulated & downregulated default findings are included if not already covered
    sig_up = [c for c in top_candidates if c["meta_padj"] < 0.05 and c["meta_log2fc"] >= 0.5 and c.get("evidence_id")]
    sig_down = [c for c in top_candidates if c["meta_padj"] < 0.05 and c["meta_log2fc"] <= -0.5 and c.get("evidence_id")]
    for cand in sig_up[:6]:
        if cand["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(cand["gene"])
        draft_claims.append(DraftClaim(
            statement=(
                f"{cand['gene']} (RNA) is higher {cfg.contrast_label} "
                f"(log2FC {cand['meta_log2fc']:.2f}, padj {cand['meta_padj']:.2e})."
            ),
            gene=cand["gene"],
            evidence_ids=[cand["evidence_id"]],
        ))
    for cand in sig_down[:4]:
        if cand["gene"] in seen_claim_genes:
            continue
        seen_claim_genes.add(cand["gene"])
        draft_claims.append(DraftClaim(
            statement=(
                f"{cand['gene']} (RNA) is lower {cfg.contrast_label} "
                f"(log2FC {cand['meta_log2fc']:.2f}, padj {cand['meta_padj']:.2e})."
            ),
            gene=cand["gene"],
            evidence_ids=[cand["evidence_id"]],
        ))

    with ReadOnlyAtlasStore(pkg_dir) as st:
        verified_claims, _cites, ver_errors = verify_claims_against_store(draft_claims, st)
        stats = st.stats()
    if ver_errors:
        raise RuntimeError(f"Factory deterministic verification failed: {ver_errors}")

    # Save frozen input checksums and decisions.json
    inputs_doc = {
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "mondo_id": cfg.mondo_id,
        "approved_by": cfg.approved_by,
        "approved_utc": cfg.approved_utc,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "active_layers": cfg.layers.active_names(),
        "ranking_profiles": [p.key for p in cfg.ranking.profiles],
        "inputs": checksums,
    }
    (out_dir / "inputs.json").write_text(json.dumps(inputs_doc, indent=2) + "\n", encoding="utf-8")

    decisions_doc = {
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "decision_evidence_id": dec_eid,
        "policy": cfg.selection.model_dump(mode="json"),
        "summary": decision_check,
        "blocks": decision_blocks,
    }
    (out_dir / "decisions.json").write_text(json.dumps(decisions_doc, indent=2) + "\n", encoding="utf-8")

    # Volcano plot sample (up to 1500 points) + cross-cohort heatmap for top 15
    v_df = meta_df.head(1500)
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

    layers_status = [
        {
            "key": name,
            "enabled": getattr(cfg.layers, name).enabled,
            "notes": getattr(cfg.layers, name).notes,
        }
        for name in CANONICAL_LAYER_NAMES
    ]

    # Keep evidence catalog crisp: include all records cited in findings, decisions, top-25 profiles, cohorts, displayed drugs, and UniProt entries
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
    for dr in [d for d in ot_drugs_list if d.get("evidence_id")][:100]:
        referenced_eids.add(str(dr["evidence_id"]))
    for u in uniprot_rows:
        if u.get("evidence_id"):
            referenced_eids.add(str(u["evidence_id"]))
    cited_evidence_catalog = [v for k, v in evidence_catalog.items() if k in referenced_eids]

    report_path = render_modular_report(
        manifest=manifest.model_dump(),
        stats=stats,
        top_candidates=top_candidates,
        volcano_points=volcano_points,
        cohorts=cohort_summaries,
        verified_findings=[c.model_dump() for c in verified_claims],
        abstentions=decision_abstentions,
        drugs=[d for d in ot_drugs_list if d.get("evidence_id")],
        inputs_checksums=checksums,
        dest_html=out_dir / "report.html",
        layers_status=layers_status,
        ranking_profiles=[p.model_dump(mode="json") for p in cfg.ranking.profiles],
        default_profile=cfg.ranking.default_profile,
        profile_top25=profile_top25,
        decisions=decisions_doc,
        uniprot_entries=uniprot_rows,
        cohort_heatmap=cohort_heatmap,
        evidence_catalog=cited_evidence_catalog,
    )

    install_res = None
    if install_home is not None:
        install_res = PackageManager(home=install_home).install(cfg.atlas_id, source=pkg_dir)

    return {
        "atlas_id": cfg.atlas_id,
        "version": cfg.version,
        "disease": cfg.disease,
        "package_dir": str(pkg_dir),
        "report_html": str(report_path),
        "inputs_json": str(out_dir / "inputs.json"),
        "decisions_json": str(out_dir / "decisions.json"),
        "stats": stats,
        "verified_findings_count": len(verified_claims),
        "abstentions_count": len(decision_abstentions),
        "decision_summary": decision_check,
        "active_layers": cfg.layers.active_names(),
        "package_validation": pkg_validation,
        "installed": install_res,
    }
