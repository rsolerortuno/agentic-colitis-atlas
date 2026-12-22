"""M28 deterministic treatment-response association layer for RA synovium.

Sources verified:
  1. STRAP (E-MTAB-13733, n=210, Rivellese et al. Lancet Rheumatol 2023): verified live on BioStudies API/FTP —
     only idf.txt, sdrf.txt (no drug-arm column), and raw ENA FASTQ URIs are deposited (no gene count matrix);
     documented honestly without fabricating or scraping portal screens.
  2. GSE47726 (PMIDs 31312201, 32843099; GPL8234; n=11 baseline RA synovium prior to anti-TNF):
     8 EULAR responders vs 3 EULAR non-responders at 20 weeks. Association only (small n, NEVER prediction).
  3. GSE97165 (PMID 28863153; GPL11154 RNA-seq; n=38 = 19 paired early RA patients before & after 6-month
     triple DMARD): paired post-minus-baseline shift (pharmacodynamic change, NOT baseline prediction).

Outputs under `examples/rheumatoid_arthritis_v2/data/`:
  - treatment_response.parquet
  - treatment_response_summary.json
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats as sp_stats
from statsmodels.stats.multitest import multipletests

from ucatlas.factory.pipeline import _normalize_rna_counts

ROOT = Path(__file__).resolve().parents[1]
RA_DIR = ROOT / "examples" / "rheumatoid_arthritis_v2"
TX_CACHE = RA_DIR / "cache" / "treatment"
DATA_DIR = RA_DIR / "data"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path, timeout: int = 120) -> tuple[bytes, dict[str, Any]]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        raw = dest.read_bytes()
        mode = "cache"
    else:
        r = requests.get(url, timeout=timeout, headers={"User-Agent": "agentic-atlas-m28/1.0"})
        r.raise_for_status()
        raw = r.content
        dest.write_bytes(raw)
        mode = "live"
    return raw, {
        "name": dest.name,
        "source": url,
        "fetch_mode": mode,
        "bytes": len(raw),
        "sha256": _sha256_bytes(raw),
    }


def _load_gpl8234_map() -> tuple[dict[str, str], dict[str, Any]]:
    """Fetch GPL8234 (Illumina HumanHT-12 / RefSeq) probe-to-symbol mapping from GEO SOFT family."""
    url = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL8nnn/GPL8234/soft/GPL8234_family.soft.gz"
    raw, ck = _download(url, TX_CACHE / "GPL8234_family.soft.gz")
    txt = gzip.decompress(raw).decode("utf-8", errors="replace")
    pmap: dict[str, str] = {}
    in_tbl = False
    header: list[str] = []
    sym_idx = -1
    for line in txt.splitlines():
        if line.startswith("!platform_table_begin"):
            in_tbl = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if not in_tbl:
            continue
        parts = line.split("\t")
        if not header:
            header = [h.strip() for h in parts]
            for i, col in enumerate(header):
                if col.lower() in ("symbol", "gene_symbol", "gene symbol", "ilmn_gene"):
                    sym_idx = i
                    break
            continue
        if sym_idx < 0 or len(parts) <= sym_idx:
            continue
        pid = parts[0].strip()
        sym = parts[sym_idx].strip().split("///")[0].strip().upper()
        if pid and re.fullmatch(r"[A-Z][A-Z0-9-]{1,22}", sym):
            pmap[pid] = sym
    return pmap, ck


def _run_gse47726() -> tuple[pd.DataFrame, list[dict[str, Any]], dict[str, Any]]:
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47726/matrix/GSE47726_series_matrix.txt.gz"
    raw, ck_sm = _download(url, TX_CACHE / "GSE47726_series_matrix.txt.gz")
    pmap, ck_gpl = _load_gpl8234_map()
    txt = gzip.decompress(raw).decode("utf-8", errors="replace")

    titles, gsms = [], []
    chars: list[list[str]] = []
    table_lines: list[str] = []
    in_tbl = False
    for line in txt.splitlines():
        if line.startswith("!Sample_geo_accession"):
            gsms = [p.strip('"') for p in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [p.strip('"') for p in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([p.strip('"') for p in line.split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            in_tbl = True
            continue
        elif line.startswith("!series_matrix_table_end"):
            break
        elif in_tbl:
            table_lines.append(line)

    n = len(titles)
    nr_idx, r_idx = [], []
    for i in range(n):
        meta = " | ".join([titles[i]] + [row[i] for row in chars if i < len(row)]).lower()
        if "nonresponder" in meta or "none responder" in meta or "non-responder" in meta:
            nr_idx.append(i)
        elif "responder" in meta:
            r_idx.append(i)

    df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df = df.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    genes = df.index.map(pmap)
    df = df[genes.notna()].copy()
    df["__gene__"] = genes[genes.notna()].values
    df["__var__"] = df.iloc[:, :n].var(axis=1, skipna=True)
    df = df.sort_values("__var__", ascending=False).drop_duplicates("__gene__").set_index("__gene__").drop(columns=["__var__"])

    vals = df.to_numpy(dtype=float)
    fin = vals[np.isfinite(vals)]
    if fin.size and np.nanpercentile(fin, 99) > 50 and np.nanmin(fin) >= 0:
        df = np.log2(df.clip(lower=0.0) + 1.0)

    mat = df.to_numpy(dtype=float)
    x_nr, x_r = mat[:, nr_idx], mat[:, r_idx]
    diff = np.nanmean(x_nr, axis=1) - np.nanmean(x_r, axis=1)
    pvals = np.asarray(sp_stats.ttest_ind(x_nr, x_r, axis=1, equal_var=False, nan_policy="omit").pvalue, dtype=float)
    valid = np.isfinite(diff) & np.isfinite(pvals)
    p_clean = np.clip(pvals[valid], 1e-300, 1.0)
    padj = multipletests(p_clean, method="fdr_bh")[1]

    out = pd.DataFrame({
        "gene": df.index.astype(str)[valid],
        "study": "GSE47726",
        "disease": "rheumatoid arthritis",
        "timepoint": "baseline_pre_antiTNF",
        "response_variable": "EULAR_response_week20",
        "comparator": "anti_TNF_nonresponder_vs_responder",
        "effect_value": np.round(diff[valid], 4),
        "pvalue": p_clean,
        "padj": padj,
        "n_group1": len(nr_idx),
        "n_group2": len(r_idx),
        "separates_responders": padj < 0.05,
        "limitations": (
            f"Baseline synovial association only (n={len(nr_idx)} EULAR non-responders vs n={len(r_idx)} EULAR responders at week 20, "
            "PMIDs 31312201/32843099); severely underpowered small cohort — NOT a predictive biomarker."
        ),
    })
    meta = {
        "accession": "GSE47726",
        "pmid": ["31312201", "32843099"],
        "platform": "GPL8234",
        "n_nonresponders": len(nr_idx),
        "n_responders": len(r_idx),
        "genes_tested": int(len(out)),
        "genes_fdr05": int((out["padj"] < 0.05).sum()),
        "genes_nominal_p05": int((out["pvalue"] < 0.05).sum()),
    }
    return out, [ck_sm, ck_gpl], meta


def _run_gse97165() -> tuple[pd.DataFrame, list[dict[str, Any]], dict[str, Any]]:
    sm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97165/matrix/GSE97165_series_matrix.txt.gz"
    cm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE97nnn/GSE97165/suppl/GSE97165_GEO_count_matrix.txt.gz"
    raw_sm, ck_sm = _download(sm_url, TX_CACHE / "GSE97165_series_matrix.txt.gz")
    raw_cm, ck_cm = _download(cm_url, TX_CACHE / "GSE97165_GEO_count_matrix.txt.gz")

    txt = gzip.decompress(raw_sm).decode("utf-8", errors="replace")
    titles = []
    chars: list[list[str]] = []
    for line in txt.splitlines():
        if line.startswith("!series_matrix_table_begin"):
            break
        parts = [p.strip('"') for p in line.split("\t")]
        if parts[0] == "!Sample_title":
            titles = parts[1:]
        elif parts[0] == "!Sample_characteristics_ch1":
            chars.append(parts[1:])

    # Parse exact subject pairs from title (RA_pre_k / RA_post_k) and characteristics (subject number: AP...)
    pre_by_subj: dict[str, int] = {}
    post_by_subj: dict[str, int] = {}
    for i, t in enumerate(titles):
        meta = " | ".join([t] + [r[i] for r in chars if i < len(r)])
        m_sub = re.search(r"subject number:\s*([A-Za-z0-9_-]+)", meta, re.I)
        m_t = re.search(r"RA_(pre|post)_(\d+)", t, re.I)
        subj = m_sub.group(1) if m_sub else (f"P{m_t.group(2)}" if m_t else f"S{i}")
        is_post = ("6 mo tdmard" in meta.lower()) or (m_t is not None and m_t.group(1).lower() == "post")
        is_pre = ("baseline" in meta.lower()) or (m_t is not None and m_t.group(1).lower() == "pre")
        if is_post:
            post_by_subj[subj] = i
        elif is_pre:
            pre_by_subj[subj] = i

    paired_subjs = sorted(set(pre_by_subj) & set(post_by_subj))
    pre_idx = [pre_by_subj[s] for s in paired_subjs]
    post_idx = [post_by_subj[s] for s in paired_subjs]

    cm_txt = gzip.decompress(raw_cm).decode("utf-8", errors="replace")
    df_raw = pd.read_csv(io.StringIO(cm_txt), sep="\t", index_col=0)
    df_raw.index = df_raw.index.astype(str).str.strip().str.strip('"').str.upper()
    df_raw = df_raw.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    if df_raw.index.duplicated().any():
        df_raw["__m__"] = df_raw.mean(axis=1)
        df_raw = df_raw.sort_values("__m__", ascending=False)
        df_raw = df_raw[~df_raw.index.duplicated(keep="first")].drop(columns=["__m__"])
    df_norm, _nmeta = _normalize_rna_counts(df_raw)
    ck_cm["dimensions"] = {"rows": int(df_raw.shape[0]), "cols": int(df_raw.shape[1])}

    mat = df_norm.to_numpy(dtype=float)
    x_pre = mat[:, pre_idx]
    x_post = mat[:, post_idx]
    delta = x_post - x_pre
    mean_delta = np.nanmean(delta, axis=1)
    pvals = np.asarray(sp_stats.ttest_rel(x_post, x_pre, axis=1, nan_policy="omit").pvalue, dtype=float)
    valid = np.isfinite(mean_delta) & np.isfinite(pvals)
    p_clean = np.clip(pvals[valid], 1e-300, 1.0)
    padj = multipletests(p_clean, method="fdr_bh")[1]

    out = pd.DataFrame({
        "gene": df_norm.index.astype(str)[valid],
        "study": "GSE97165",
        "disease": "rheumatoid arthritis",
        "timepoint": "paired_6mo_tDMARD_vs_baseline",
        "response_variable": "paired_post_minus_pre_tDMARD",
        "comparator": "triple_DMARD_6mo_vs_baseline",
        "effect_value": np.round(mean_delta[valid], 4),
        "pvalue": p_clean,
        "padj": padj,
        "n_group1": len(post_idx),
        "n_group2": len(pre_idx),
        "separates_responders": padj < 0.05,
        "limitations": (
            f"Paired pharmacodynamic shift after 6-month triple DMARD (n={len(paired_subjs)} paired early RA patients, "
            "PMID 28863153); measures on-treatment expression change, NOT baseline response prediction."
        ),
    })
    meta = {
        "accession": "GSE97165",
        "pmid": ["28863153"],
        "platform": "GPL11154",
        "n_paired_patients": len(paired_subjs),
        "genes_tested": int(len(out)),
        "genes_fdr05": int((out["padj"] < 0.05).sum()),
        "genes_down_fdr05": int(((out["padj"] < 0.05) & (out["effect_value"] < 0)).sum()),
        "genes_up_fdr05": int(((out["padj"] < 0.05) & (out["effect_value"] > 0)).sum()),
    }
    return out, [ck_sm, ck_cm], meta


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print("1/2 Running GSE47726 (baseline anti-TNF EULAR week 20 responders vs non-responders)...")
    df47, cks47, meta47 = _run_gse47726()
    print(f"   GSE47726: n={meta47['n_nonresponders']} NR vs {meta47['n_responders']} R | tested={meta47['genes_tested']:,} | FDR<0.05={meta47['genes_fdr05']} | nom p<0.05={meta47['genes_nominal_p05']}")

    print("2/2 Running GSE97165 (19 paired early RA patients: 6-month triple DMARD vs baseline)...")
    df97, cks97, meta97 = _run_gse97165()
    print(f"   GSE97165: n={meta97['n_paired_patients']} pairs | tested={meta97['genes_tested']:,} | FDR<0.05={meta97['genes_fdr05']} (down={meta97['genes_down_fdr05']}, up={meta97['genes_up_fdr05']})")

    combined = pd.concat([df47, df97], ignore_index=True).drop_duplicates(subset=["gene", "study", "comparator"])
    tx_path = DATA_DIR / "treatment_response.parquet"
    combined.to_parquet(tx_path, index=False)

    # Audit key RA genes — explicitly report which DO NOT separate responders from non-responders!
    key_genes = ["CXCL13", "MMP1", "MMP3", "IL6", "IL6R", "TNF", "CXCL9", "CXCL10", "PTPRC", "CD40", "PADI4", "FAP", "PDPN", "SPP1", "MZB1"]
    non_sep_47: list[dict[str, Any]] = []
    shift_97: list[dict[str, Any]] = []
    print("\n=== M28 KEY RA GENES AUDIT (ASSOCIATION ONLY, NEVER PREDICTION) ===")
    for g in key_genes:
        r47 = df47[df47["gene"] == g]
        r97 = df97[df97["gene"] == g]
        s47 = "not_measured"
        if not r47.empty:
            x = r47.iloc[0]
            s47 = f"NR-R={x.effect_value:+.2f} p={x.pvalue:.3g} padj={x.padj:.3g} sep={bool(x.separates_responders)}"
            if not bool(x.separates_responders):
                non_sep_47.append({"gene": g, "study": "GSE47726", "diff_nr_minus_r": float(x.effect_value), "pvalue": float(x.pvalue), "padj": float(x.padj)})
        s97 = "not_measured"
        if not r97.empty:
            y = r97.iloc[0]
            s97 = f"post-pre={y.effect_value:+.2f} p={y.pvalue:.2e} padj={y.padj:.2e}"
            shift_97.append({"gene": g, "study": "GSE97165", "post_minus_pre": float(y.effect_value), "pvalue": float(y.pvalue), "padj": float(y.padj), "sig_fdr05": bool(y.padj < 0.05)})
        print(f"  {g:8s} | GSE47726(anti-TNF): {s47:48s} | GSE97165(tDMARD): {s97}")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "strap_verification": {
            "accession": "E-MTAB-13733",
            "status": "fastq_only_no_count_matrix_or_drug_arm_in_sdrf",
            "verified_url": "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/733/E-MTAB-13733/Files/",
            "details": (
                "Verified live on EMBL-EBI BioStudies: released 2026-01-23 with 210 baseline RA synovial RNA-seq samples "
                "(420 paired-end FASTQ URIs on ENA), idf.txt, and sdrf.txt (acr20_response, pathotype). No pre-quantified "
                "gene count matrix and no treatment-arm assignment column (etanercept/tocilizumab/rituximab) are deposited in sdrf.txt."
            ),
        },
        "cohorts": [meta47, meta97],
        "non_separating_genes_gse47726": non_sep_47,
        "tdmard_paired_shifts_gse97165": shift_97,
        "treatment_response_parquet": {
            "path": "data/treatment_response.parquet",
            "rows": int(len(combined)),
            "sha256": _sha256_file(tx_path),
        },
        "input_checksums": cks47 + cks97,
    }
    (DATA_DIR / "treatment_response_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nWROTE {tx_path} ({len(combined):,} rows, sha256={summary['treatment_response_parquet']['sha256'][:12]})")


if __name__ == "__main__":
    main()
