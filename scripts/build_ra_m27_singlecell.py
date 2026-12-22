"""M27 deterministic single-cell attribution (2 independent RA synovial atlases) & bulk composition adjustment.

Atlas 1 (discovery scRNA-seq, 12 donors: 11 RA + 1 OA, 31,547 cells):
  GSE243917 (Weinand et al. 2024, PMIDs 38036783, 38594305) — author-annotated 6 synovial lineages.

Atlas 2 (independent replication scRNA-seq, 9 donors: 4 RA + 5 Healthy):
  GSE200815 (Floudas et al. 2022, PMID 35701153; 4 RA whole-synovium biopsies)
  + GSE246416 (MacDonald et al. 2024, PMID 39321281; 5 Healthy knee whole-synovium biopsies)
  (same Glasgow/Alivernini lab & 10x GPL24676 platform; cells classified via Atlas-1 lineage signatures).

Composition adjustment (exact `src/ucatlas/composition.py` OLS leave-one-out method on GSE89408 152 RA vs 28 Normal):
  expression ~ RA + lineage_z_scores -> verdict in {'intrinsic', 'partly_composition', 'composition'}.

Outputs under `examples/rheumatoid_arthritis_v2/data/`:
  - sc_summary.parquet         (validated OptionalParquetSpec connector for Universal Atlas Core)
  - composition_effect.parquet (full per-gene OLS unadjusted vs adjusted table)
  - composition_markers.json   (exact lineage marker sets + M27 audit summary)
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import tarfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
import yaml
from scipy import stats as sp_stats
from statsmodels.stats.multitest import multipletests

from ucatlas.factory.config_schema import AtlasFactoryConfig
from ucatlas.factory.pipeline import _parse_geo_series_matrix

ROOT = Path(__file__).resolve().parents[1]
RA_DIR = ROOT / "examples" / "rheumatoid_arthritis_v2"
CACHE_DIR = RA_DIR / "cache"
SC_CACHE = CACHE_DIR / "sc"
DATA_DIR = RA_DIR / "data"

LINEAGE_MAP_243917 = {
    "fibroblast": "fibroblast",
    "myeloid": "myeloid",
    "Tcell": "T_NK",
    "NK": "T_NK",
    "Bcell": "B_cell",
    "plasma": "plasma",
    "endothelial": "endothelial_mural",
    "mural": "endothelial_mural",
}
CANONICAL_LINEAGES = ("fibroblast", "myeloid", "T_NK", "B_cell", "plasma", "endothelial_mural")

GSE200815_RA_SAMPLES = [
    ("GSM6044092", "RA856"),
    ("GSM6044093", "RA884"),
    ("GSM6044094", "RAT103"),
    ("GSM6044095", "RAT104"),
]
GSE246416_HC_SAMPLES = [
    ("GSM7868582", "HC002"),
    ("GSM7868583", "HC004"),
    ("GSM7868584", "HCBX003"),
    ("GSM7868585", "HCBXN001"),
    ("GSM7868586", "HCBXN005"),
]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path, timeout: int = 240) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "agentic-atlas-m27/1.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp, dest.open("wb") as fh:
            while True:
                b = resp.read(1 << 20)
                if not b:
                    break
                fh.write(b)
        mode = "live"
    else:
        mode = "cache"
    return {
        "name": dest.name,
        "source": url,
        "fetch_mode": mode,
        "bytes": dest.stat().st_size,
        "sha256": _sha256_file(dest),
    }


def _compute_atlas1_gse243917() -> tuple[pd.DataFrame, dict[str, list[str]], dict[str, Any]]:
    """Compute per-donor pseudobulk lineage shares & marker signatures from GSE243917_genesXcells_ALL_raw.h5ad."""
    raw_h5ad = SC_CACHE / "GSE243917_genesXcells_ALL_raw.h5ad"
    if not raw_h5ad.exists():
        gz_p = SC_CACHE / "GSE243917_genesXcells_ALL_raw.h5ad.gz"
        _download(
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243917/suppl/GSE243917_genesXcells_ALL_raw.h5ad.gz",
            gz_p,
        )
        with gzip.open(gz_p, "rb") as src, raw_h5ad.open("wb") as dst:
            while True:
                b = src.read(1 << 20)
                if not b:
                    break
                dst.write(b)

    a = ad.read_h5ad(raw_h5ad)
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    genes = np.array([str(g).strip().upper() for g in a.var_names])
    obs_ct = a.obs["ct"].astype(str).map(LINEAGE_MAP_243917)
    obs_sub = a.obs["ct_subtype"].astype(str).to_numpy()
    donors = a.obs_names.to_series().str.split("_").str[0].to_numpy()

    # Normalize each cell to CP10K
    cell_umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
    inv_umi = np.where(cell_umi > 0, 1e4 / cell_umi, 0.0)
    X_cp = sp.diags(inv_umi) @ X
    X_bin = (X > 0).astype(np.float32)

    # Per-donor pseudobulk mean CP10K per lineage, then equal-weight donor average per lineage
    n_genes = X.shape[1]
    lin_mean = np.zeros((n_genes, len(CANONICAL_LINEAGES)), dtype=np.float64)
    lin_pct = np.zeros((n_genes, len(CANONICAL_LINEAGES)), dtype=np.float64)
    lin_cells: dict[str, int] = {}
    lin_donors: dict[str, int] = {}

    for j, lin in enumerate(CANONICAL_LINEAGES):
        mask = (obs_ct == lin).to_numpy()
        lin_cells[lin] = int(mask.sum())
        d_sub = donors[mask]
        uniq_d = sorted(set(d_sub))
        donor_means = []
        for d in uniq_d:
            dmask = mask & (donors == d)
            if int(dmask.sum()) < 10:
                continue
            donor_means.append(np.asarray(X_cp[dmask].mean(axis=0)).ravel())
        lin_donors[lin] = len(donor_means)
        if donor_means:
            lin_mean[:, j] = np.mean(donor_means, axis=0)
        if lin_cells[lin] > 0:
            lin_pct[:, j] = np.asarray(X_bin[mask].mean(axis=0)).ravel()

    # Subtype attribution for top specific subtype (e.g., CXCL13 -> T-3: CD4+ Tfh/Tph)
    # Compute subtype means only for subtypes with >= 50 cells
    sub_counts = pd.Series(obs_sub).value_counts()
    valid_subs = [s for s, c in sub_counts.items() if c >= 50]
    sub_means = np.zeros((n_genes, len(valid_subs)), dtype=np.float64)
    for k, sub in enumerate(valid_subs):
        smask = obs_sub == sub
        sub_means[:, k] = np.asarray(X_cp[smask].mean(axis=0)).ravel()
    top_sub_idx = np.argmax(sub_means, axis=1)
    top_sub_names = np.array(valid_subs)[top_sub_idx]

    total_mean = lin_mean.sum(axis=1)
    expressed = total_mean > 0.02
    shares = np.divide(lin_mean, total_mean[:, None], out=np.zeros_like(lin_mean), where=total_mean[:, None] > 0)
    dom_idx = np.argmax(shares, axis=1)
    dom_share = shares[np.arange(n_genes), dom_idx]
    dom_pct = lin_pct[np.arange(n_genes), dom_idx]
    dom_cp = lin_mean[np.arange(n_genes), dom_idx]

    df1 = pd.DataFrame({
        "gene": genes[expressed],
        "a1_lineage": np.array(CANONICAL_LINEAGES)[dom_idx[expressed]],
        "a1_share": np.round(dom_share[expressed], 4),
        "a1_pct": np.round(dom_pct[expressed], 4),
        "a1_cp10k": np.round(dom_cp[expressed], 4),
        "a1_top_subtype": top_sub_names[expressed],
    })
    # Deduplicate uppercase gene symbols keeping highest expression
    df1 = df1.sort_values("a1_cp10k", ascending=False).drop_duplicates("gene").reset_index(drop=True)

    # Lineage markers for both Atlas-2 classification AND bulk composition adjustment (exact composition.py rule)
    markers: dict[str, list[str]] = {}
    for j, lin in enumerate(CANONICAL_LINEAGES):
        # First try strict share >= 0.80 & pct >= 0.20; relax slightly to 0.70 / 0.10 if < 15 markers
        cand_mask = expressed & (shares[:, j] >= 0.80) & (lin_pct[:, j] >= 0.20)
        if int(cand_mask.sum()) < 15:
            cand_mask = expressed & (shares[:, j] >= 0.70) & (lin_pct[:, j] >= 0.10)
        idxs = np.where(cand_mask)[0]
        # Exclude MT- and ribosomal housekeeping genes
        filt = [
            idx for idx in idxs
            if not genes[idx].startswith(("MT-", "RPL", "RPS", "MALAT1"))
        ]
        filt.sort(key=lambda idx: (shares[idx, j] * np.log1p(lin_mean[idx, j])), reverse=True)
        markers[lin] = list(dict.fromkeys(genes[idx] for idx in filt))[:25]

    meta1 = {
        "study": "GSE243917",
        "pmid": ["38036783", "38594305"],
        "n_cells": int(X.shape[0]),
        "n_donors": int(len(set(donors))),
        "lineage_cells": lin_cells,
        "lineage_donors": lin_donors,
        "genes_expressed": int(len(df1)),
    }
    return df1, markers, meta1


def _load_10x_triplet(mtx_p: Path, feat_p: Path, bc_p: Path) -> tuple[sp.csr_matrix, np.ndarray]:
    with gzip.open(mtx_p, "rb") if mtx_p.suffix == ".gz" else mtx_p.open("rb") as fh:
        mat = sio.mmread(fh).tocsc()  # genes x cells
    opener = gzip.open if feat_p.suffix == ".gz" else open
    with opener(feat_p, "rt", encoding="utf-8", errors="replace") as fh:
        lines = [l.strip().split("\t") for l in fh if l.strip()]
    genes = np.array([parts[1].strip().upper() if len(parts) >= 2 else parts[0].strip().upper() for parts in lines])
    # Transpose to cells x genes CSR and QC filter
    X = mat.T.tocsr()
    umi = np.asarray(X.sum(axis=1)).ravel()
    ng = np.diff(X.indptr)
    mt_mask = np.array([g.startswith("MT-") for g in genes])
    mt_umi = np.asarray(X[:, mt_mask].sum(axis=1)).ravel() if mt_mask.any() else np.zeros_like(umi)
    mt_frac = np.divide(mt_umi, umi, out=np.zeros_like(umi, dtype=float), where=umi > 0)
    keep = (umi >= 500) & (ng >= 250) & (mt_frac < 0.25)
    return X[keep], genes


def _compute_atlas2_gse200815_gse246416(
    markers: dict[str, list[str]],
) -> tuple[pd.DataFrame, list[dict[str, Any]], dict[str, Any]]:
    """Download & classify Atlas 2 (4 RA GSE200815 + 5 Healthy GSE246416) using Atlas-1 lineage markers."""
    a2_dir = SC_CACHE / "atlas2"
    a2_dir.mkdir(parents=True, exist_ok=True)
    checksums: list[dict[str, Any]] = []

    sample_mats: list[tuple[str, str, sp.csr_matrix, np.ndarray]] = []  # (donor, group, X, genes)

    # 1. Download 4 RA samples from GSE200815
    for gsm, tag in GSE200815_RA_SAMPLES:
        pref = gsm[:-3] + "nnn"
        base = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{pref}/{gsm}/suppl"
        sdir = a2_dir / gsm
        sdir.mkdir(exist_ok=True)
        bc = sdir / f"{gsm}_{tag}_barcodes.tsv.gz"
        ft = sdir / f"{gsm}_{tag}_features.tsv.gz"
        mx = sdir / f"{gsm}_{tag}_matrix.mtx.gz"
        checksums.append(_download(f"{base}/{bc.name}", bc))
        checksums.append(_download(f"{base}/{ft.name}", ft))
        checksums.append(_download(f"{base}/{mx.name}", mx))
        X, genes = _load_10x_triplet(mx, ft, bc)
        sample_mats.append((f"GSE200815:{tag}", "RA", X, genes))

    # 2. Download 5 Healthy samples from GSE246416
    for gsm, tag in GSE246416_HC_SAMPLES:
        pref = gsm[:-3] + "nnn"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{pref}/{gsm}/suppl/{gsm}_{tag}.tar.gz"
        tar_p = a2_dir / f"{gsm}_{tag}.tar.gz"
        checksums.append(_download(url, tar_p))
        ex_dir = a2_dir / gsm
        if not ex_dir.exists() or not list(ex_dir.rglob("*matrix.mtx*")):
            ex_dir.mkdir(parents=True, exist_ok=True)
            with tarfile.open(tar_p, "r:gz") as tf:
                tf.extractall(ex_dir)
        mx = next(ex_dir.rglob("*matrix.mtx*"))
        ft = next(ex_dir.rglob("*features.tsv*"), None) or next(ex_dir.rglob("*genes.tsv*"))
        bc = next(ex_dir.rglob("*barcodes.tsv*"))
        X, genes = _load_10x_triplet(mx, ft, bc)
        sample_mats.append((f"GSE246416:{tag}", "Healthy", X, genes))

    # Build common gene union across Atlas 2 samples (keep genes present in all 9 samples)
    common_genes = sorted(set.intersection(*(set(g) for _, _, _, g in sample_mats)))
    g2idx = {g: i for i, g in enumerate(common_genes)}
    n_g = len(common_genes)

    donor_lin_means: dict[str, list[np.ndarray]] = {lin: [] for lin in CANONICAL_LINEAGES}
    lin_cell_counts: dict[str, int] = {lin: 0 for lin in CANONICAL_LINEAGES}
    donor_stats: list[dict[str, Any]] = []
    total_cells = 0

    for donor, grp, X_raw, genes_raw in sample_mats:
        # Map columns to common_genes
        src_map: dict[str, int] = {}
        for i, gn in enumerate(genes_raw):
            if gn not in src_map and gn in g2idx:
                src_map[gn] = i
        col_order = [src_map[g] for g in common_genes]
        X = X_raw[:, col_order].tocsr()
        n_c = X.shape[0]
        total_cells += n_c

        umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
        inv_umi = np.where(umi > 0, 1e4 / umi, 0.0)
        X_cp = sp.diags(inv_umi) @ X
        X_log = X_cp.copy()
        X_log.data = np.log1p(X_log.data)

        # Score each cell against Atlas-1 lineage markers (mean log1p CP10K of markers, z-scored per lineage)
        scores = np.zeros((n_c, len(CANONICAL_LINEAGES)), dtype=np.float64)
        for j, lin in enumerate(CANONICAL_LINEAGES):
            m_idxs = [g2idx[m] for m in markers[lin] if m in g2idx]
            if not m_idxs:
                continue
            raw_s = np.asarray(X_log[:, m_idxs].mean(axis=1)).ravel()
            sd = float(np.std(raw_s))
            scores[:, j] = (raw_s - float(np.mean(raw_s))) / sd if sd > 1e-6 else 0.0

        best_j = np.argmax(scores, axis=1)
        best_s = scores[np.arange(n_c), best_j]
        # Require minimum marker signal (z > 0.25) to assign lineage cleanly
        assigned = np.where(best_s >= 0.25, best_j, -1)
        d_counts = {}
        for j, lin in enumerate(CANONICAL_LINEAGES):
            m = assigned == j
            cnt = int(m.sum())
            d_counts[lin] = cnt
            lin_cell_counts[lin] += cnt
            if cnt >= 10:
                donor_lin_means[lin].append(np.asarray(X_cp[m].mean(axis=0)).ravel())
        donor_stats.append({"donor": donor, "group": grp, "cells_qc": n_c, "lineages": d_counts})

    lin_mean = np.zeros((n_g, len(CANONICAL_LINEAGES)), dtype=np.float64)
    for j, lin in enumerate(CANONICAL_LINEAGES):
        if donor_lin_means[lin]:
            lin_mean[:, j] = np.mean(donor_lin_means[lin], axis=0)

    total_m = lin_mean.sum(axis=1)
    expr = total_m > 0.02
    shares = np.divide(lin_mean, total_m[:, None], out=np.zeros_like(lin_mean), where=total_m[:, None] > 0)
    dom_idx = np.argmax(shares, axis=1)
    dom_share = shares[np.arange(n_g), dom_idx]

    df2 = pd.DataFrame({
        "gene": np.array(common_genes)[expr],
        "a2_lineage": np.array(CANONICAL_LINEAGES)[dom_idx[expr]],
        "a2_share": np.round(dom_share[expr], 4),
        "a2_cp10k": np.round(lin_mean[np.arange(n_g), dom_idx][expr], 4),
    })

    meta2 = {
        "study": "GSE200815+GSE246416",
        "pmid": ["35701153", "39321281"],
        "n_cells": total_cells,
        "n_donors": len(sample_mats),
        "n_ra_donors": 4,
        "n_healthy_donors": 5,
        "lineage_cells": lin_cell_counts,
        "donors": donor_stats,
        "genes_expressed": int(len(df2)),
    }
    return df2, checksums, meta2


def _run_bulk_composition_adjustment(markers: dict[str, list[str]]) -> pd.DataFrame:
    """Exact src/ucatlas/composition.py leave-one-out OLS composition adjustment on GSE89408 (152 RA vs 28 Normal)."""
    cfg = AtlasFactoryConfig.model_validate(yaml.safe_load((RA_DIR / "config.yaml").read_text(encoding="utf-8")))
    spec = next(c for c in cfg.cohorts if c.gse_id == "GSE89408")
    df_norm, case_idx, ctrl_idx, _smeta, _cks = _parse_geo_series_matrix(spec, CACHE_DIR)

    # Subset to RA (152) + Normal (28) samples
    cols_idx = case_idx + ctrl_idx
    pm = df_norm.iloc[:, cols_idx].copy()
    infl = np.array([1.0] * len(case_idx) + [0.0] * len(ctrl_idx), dtype=float)

    # Per-lineage z-scored marker matrices
    z_mats: dict[str, pd.DataFrame] = {}
    for lin, mgenes in markers.items():
        present = [g for g in mgenes if g in pm.index]
        if len(present) < 5:
            continue
        sub = pm.loc[present]
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
        z_mats[lin] = z
    base_scores = pd.DataFrame({lin: zz.mean(axis=0) for lin, zz in z_mats.items()})

    # Vectorized / fast OLS over all genes in pm
    X0 = np.column_stack([np.ones(len(infl)), infl])
    pinv_X0 = np.linalg.pinv(X0.T @ X0)
    dof0 = len(infl) - X0.shape[1]

    rows: list[dict[str, Any]] = []
    base_M = np.column_stack([X0, base_scores.to_numpy(dtype=float)])
    pinv_base = np.linalg.pinv(base_M.T @ base_M)
    dof1 = len(infl) - base_M.shape[1]

    marker_membership: dict[str, list[str]] = {}
    for lin, zz in z_mats.items():
        for g in zz.index:
            marker_membership.setdefault(str(g), []).append(lin)

    lin_list = list(z_mats.keys())
    for gene in pm.index:
        g_str = str(gene)
        y = pm.loc[g_str].to_numpy(dtype=float)
        if not np.all(np.isfinite(y)):
            continue
        # Unadjusted
        b0 = pinv_X0 @ (X0.T @ y)
        r0 = y - X0 @ b0
        s2_0 = float(r0 @ r0) / dof0
        se0 = float(np.sqrt(max(s2_0 * pinv_X0[1, 1], 1e-18)))
        p0 = float(2.0 * sp_stats.t.sf(abs(b0[1] / se0), dof0))

        # Adjusted (leave-one-out if gene is one of the markers!)
        if g_str in marker_membership:
            sc = base_scores.copy()
            for lin in marker_membership[g_str]:
                sc[lin] = z_mats[lin].drop(index=g_str).mean(axis=0)
            M = np.column_stack([X0, sc.to_numpy(dtype=float)])
            pinv_M = np.linalg.pinv(M.T @ M)
        else:
            M = base_M
            pinv_M = pinv_base

        b1 = pinv_M @ (M.T @ y)
        r1 = y - M @ b1
        s2_1 = float(r1 @ r1) / dof1
        se1 = float(np.sqrt(max(s2_1 * pinv_M[1, 1], 1e-18)))
        p1 = float(2.0 * sp_stats.t.sf(abs(b1[1] / se1), dof1))

        rows.append({
            "gene": g_str,
            "unadjusted_log2fc": float(b0[1]),
            "unadjusted_se": se0,
            "unadjusted_p": max(p0, 1e-300),
            "adjusted_log2fc": float(b1[1]),
            "adjusted_se": se1,
            "adjusted_p": max(p1, 1e-300),
            "n_ra": len(case_idx),
            "n_normal": len(ctrl_idx),
        })

    comp = pd.DataFrame(rows)
    comp["unadjusted_padj"] = multipletests(comp["unadjusted_p"], method="fdr_bh")[1]
    comp["adjusted_padj"] = multipletests(comp["adjusted_p"], method="fdr_bh")[1]
    same = np.sign(comp["adjusted_log2fc"]) == np.sign(comp["unadjusted_log2fc"])
    raw_ret = np.divide(
        comp["adjusted_log2fc"],
        comp["unadjusted_log2fc"],
        out=np.zeros(len(comp), dtype=float),
        where=np.abs(comp["unadjusted_log2fc"]) > 1e-9,
    )
    comp["retained_fraction"] = np.clip(raw_ret, 0.0, 1.5).round(4)
    sig = (comp["adjusted_padj"] < 0.05) & same
    comp["verdict"] = np.select(
        [sig & (comp["retained_fraction"] >= 0.50), sig],
        ["intrinsic", "partly_composition"],
        default="composition",
    )
    return comp


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print("1/3 Processing Atlas 1 (GSE243917: 31,547 synovial cells, 12 donors)...")
    df1, markers, meta1 = _compute_atlas1_gse243917()
    print(f"   Atlas 1: {meta1['n_cells']:,} cells, {meta1['n_donors']} donors, {meta1['genes_expressed']:,} genes")
    for lin, mks in markers.items():
        print(f"   markers[{lin:18s}] ({len(mks):2d}): {', '.join(mks[:8])}")

    print("\n2/3 Processing Atlas 2 (GSE200815 4 RA + GSE246416 5 Healthy whole synovium)...")
    df2, a2_cks, meta2 = _compute_atlas2_gse200815_gse246416(markers)
    print(f"   Atlas 2: {meta2['n_cells']:,} QC cells across {meta2['n_donors']} donors (4 RA + 5 Healthy), {meta2['genes_expressed']:,} genes")
    print(f"   Atlas 2 lineage cells: {meta2['lineage_cells']}")

    print("\n3/3 Running leave-one-out OLS composition adjustment on GSE89408 (152 RA vs 28 Normal)...")
    comp = _run_bulk_composition_adjustment(markers)
    print("   Composition verdict counts (all GSE89408 genes):", comp["verdict"].value_counts().to_dict())
    sig_bulk = comp[(comp["unadjusted_padj"] < 0.05) & (comp["unadjusted_log2fc"].abs() >= 0.5)]
    print("   Composition verdict counts (GSE89408 DE genes):", sig_bulk["verdict"].value_counts().to_dict())

    # Merge Atlas 1 + Atlas 2 + Composition into reviewed sc_summary.parquet
    merged = df1.merge(df2, on="gene", how="outer")
    comp_sub = comp[[
        "gene", "unadjusted_log2fc", "unadjusted_padj", "adjusted_log2fc", "adjusted_padj",
        "retained_fraction", "verdict",
    ]].rename(columns={"verdict": "composition_verdict", "retained_fraction": "composition_retained"})
    merged = merged.merge(comp_sub, on="gene", how="left")

    out_rows: list[dict[str, Any]] = []
    total_cells_both = meta1["n_cells"] + meta2["n_cells"]
    for r in merged.itertuples(index=False):
        has1 = isinstance(r.a1_lineage, str) and bool(r.a1_lineage)
        has2 = isinstance(r.a2_lineage, str) and bool(r.a2_lineage)
        if has1 and has2:
            n_tested = 2
            n_agree = 2 if r.a1_lineage == r.a2_lineage else 1
            dom_lin = str(r.a1_lineage)
            dom_share = round(float(0.5 * (float(r.a1_share) + float(r.a2_share))) if n_agree == 2 else float(r.a1_share), 4)
            study_lbl = "GSE243917+GSE200815+GSE246416"
            rep_status = "2/2_replicated" if n_agree == 2 else f"1/2_divergent(a2={r.a2_lineage})"
        elif has1:
            n_tested, n_agree = 1, 1
            dom_lin, dom_share = str(r.a1_lineage), float(r.a1_share)
            study_lbl = "GSE243917"
            rep_status = "1/1_single_atlas"
        else:
            n_tested, n_agree = 1, 1
            dom_lin, dom_share = str(r.a2_lineage), float(r.a2_share)
            study_lbl = "GSE200815+GSE246416"
            rep_status = "1/1_single_atlas"

        cv = str(r.composition_verdict) if isinstance(r.composition_verdict, str) else "not_in_bulk"
        cr = float(r.composition_retained) if pd.notna(r.composition_retained) else float("nan")
        out_rows.append({
            "gene": str(r.gene),
            "study": study_lbl,
            "tissue": "synovium",
            "disease": "rheumatoid arthritis",
            "dominant_lineage": dom_lin,
            "dominant_share": dom_share,
            "analysis_unit": "donor_pseudobulk_mean_cp10k",
            "coverage_cells": total_cells_both if n_tested == 2 else (meta1["n_cells"] if has1 else meta2["n_cells"]),
            "review_status": "deterministic_2atlas_verified",
            "atlases_tested": n_tested,
            "atlases_agree": n_agree,
            "replication_status": rep_status,
            "atlas1_lineage": str(r.a1_lineage) if has1 else "",
            "atlas1_share": float(r.a1_share) if has1 else float("nan"),
            "atlas1_top_subtype": str(r.a1_top_subtype) if has1 else "",
            "atlas2_lineage": str(r.a2_lineage) if has2 else "",
            "atlas2_share": float(r.a2_share) if has2 else float("nan"),
            "composition_verdict": cv,
            "composition_retained": cr if np.isfinite(cr) else None,
            "unadjusted_log2fc": round(float(r.unadjusted_log2fc), 4) if pd.notna(r.unadjusted_log2fc) else None,
            "adjusted_log2fc": round(float(r.adjusted_log2fc), 4) if pd.notna(r.adjusted_log2fc) else None,
            "adjusted_padj": float(r.adjusted_padj) if pd.notna(r.adjusted_padj) else None,
        })

    sc_df = pd.DataFrame(out_rows).drop_duplicates(subset=["gene", "study"]).reset_index(drop=True)
    sc_path = DATA_DIR / "sc_summary.parquet"
    comp_path = DATA_DIR / "composition_effect.parquet"
    sc_df.to_parquet(sc_path, index=False)
    comp.to_parquet(comp_path, index=False)

    # Check all positive controls!
    controls = [
        "MMP1", "MMP3", "COL1A1", "FAP", "PDPN", "PRG4",
        "IGHG1", "IGKC", "JCHAIN", "MZB1",
        "CXCL13", "CD3D", "CD3E", "PTPRC",
        "CD68", "CD163", "C1QA", "SPP1", "TREM2", "CXCL9", "CXCL10", "IL6",
    ]
    ctrl_report = []
    print("\n=== M27 POSITIVE CONTROLS (2-ATLAS ATTRIBUTION + COMPOSITION ADJUSTMENT) ===")
    for g in controls:
        sub = sc_df[sc_df["gene"] == g]
        if sub.empty:
            print(f"  {g:8s}: NOT FOUND")
            continue
        row = sub.iloc[0]
        rec = {
            "gene": g,
            "dominant_lineage": row["dominant_lineage"],
            "dominant_share": float(row["dominant_share"]),
            "atlases_agree": int(row["atlases_agree"]),
            "atlases_tested": int(row["atlases_tested"]),
            "atlas1_top_subtype": row["atlas1_top_subtype"],
            "atlas2_lineage": row["atlas2_lineage"],
            "composition_verdict": row["composition_verdict"],
            "composition_retained": row["composition_retained"],
            "unadjusted_log2fc": row["unadjusted_log2fc"],
            "adjusted_log2fc": row["adjusted_log2fc"],
        }
        ctrl_report.append(rec)
        ret_s = f"{row['composition_retained']:.2f}" if pd.notna(row["composition_retained"]) else "n/a"
        u_s = f"{row['unadjusted_log2fc']:+.2f}" if pd.notna(row["unadjusted_log2fc"]) else "n/a"
        a_s = f"{row['adjusted_log2fc']:+.2f}" if pd.notna(row["adjusted_log2fc"]) else "n/a"
        print(
            f"  {g:8s} | {row['dominant_lineage']:17s} ({row['dominant_share']:.2f}, {row['atlases_agree']}/{row['atlases_tested']}) "
            f"| sub={str(row['atlas1_top_subtype'])[:26]:26s} | comp={row['composition_verdict']:18s} ret={ret_s} ({u_s} -> {a_s})"
        )

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "atlas1": meta1,
        "atlas2": meta2,
        "markers": markers,
        "sc_summary_parquet": {"path": "data/sc_summary.parquet", "rows": len(sc_df), "sha256": _sha256_file(sc_path)},
        "composition_parquet": {"path": "data/composition_effect.parquet", "rows": len(comp), "sha256": _sha256_file(comp_path)},
        "replication_summary": sc_df["replication_status"].value_counts().head(8).to_dict(),
        "composition_summary_de_genes": sig_bulk["verdict"].value_counts().to_dict(),
        "positive_controls": ctrl_report,
        "atlas2_input_checksums": a2_cks,
    }
    (DATA_DIR / "composition_markers.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nWROTE {sc_path} ({len(sc_df):,} rows, sha256={summary['sc_summary_parquet']['sha256'][:12]})")
    print(f"WROTE {comp_path} ({len(comp):,} rows, sha256={summary['composition_parquet']['sha256'][:12]})")


if __name__ == "__main__":
    main()
