"""M30 deterministic peer-reviewed Visium spatial transcriptomics layer for RA synovium (GSE347797).

Source (100% peer-reviewed and open on NCBI GEO):
  GSE347797 — "Spatial multi-omics identifies rheumatoid arthritis synovial niches and de-novo laminar
  histological patterns of fibroblast subtypes" (Frontiers in Immunology, Oct 2026; PMID 42964403;
  doi:10.3389/fimmu.2026.1883263).
  12 Visium FFPE synovium sections: 6 RA, 3 Healthy, 3 OA (note: shares donor FFPE blocks with PXD062696).

Methodology (mirrors src/ucatlas/spatial_deconv.py):
  1. 6-lineage synovial reference profile from GSE243917 markers (fibroblast, myeloid, T_NK, B_cell,
     plasma, endothelial_mural).
  2. Non-negative least squares (scipy.optimize.nnls) spot deconvolution on every in-tissue 55 um spot.
  3. Seeded permutation test (seed=42, n_perm=200 per section) on 6-nearest Visium spatial neighbors
     (cKDTree) testing pairwise lineage co-localization z-scores and permutation p-values.
  4. In-situ gene compartment attribution across the 6 RA sections + section-level RA vs Healthy comparison.

Strict redistribution rule: NO H&E histology images redistributed; numeric gene/niche summaries only.
Outputs under `examples/rheumatoid_arthritis_v2/data/`:
  - spatial_summary.parquet
  - spatial_neighborhood.json
"""
from __future__ import annotations

import gzip
import hashlib
import json
import tarfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import requests
import scipy.io as sio
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
RA_DIR = ROOT / "examples" / "rheumatoid_arthritis_v2"
SPATIAL_CACHE = RA_DIR / "cache" / "spatial"
SC_CACHE = RA_DIR / "cache" / "sc"
DATA_DIR = RA_DIR / "data"

GSE347797_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE347nnn/GSE347797/suppl/GSE347797_RAW.tar"
LINEAGES = ("fibroblast", "myeloid", "T_NK", "B_cell", "plasma", "endothelial_mural")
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

SECTIONS = [
    ("GSM10060707", "Healthy", "CT_504"),
    ("GSM10060710", "Healthy", "CT_502"),
    ("GSM10060713", "Healthy", "CT_19060_NH"),
    ("GSM10060708", "OA", "CT_23031_1"),
    ("GSM10060711", "OA", "CT_23031_2"),
    ("GSM10060714", "OA", "CT_23031_3"),
    ("GSM10060709", "RA", "CT_510"),
    ("GSM10060712", "RA", "CT_511"),
    ("GSM10060715", "RA", "CT_21045"),
    ("GSM10060716", "RA", "CT_513"),
    ("GSM10060717", "RA", "CT_514"),
    ("GSM10060718", "RA", "CT_19060_RA"),
]

SEED = 42
N_PERM = 200
SPATIAL_CAVEAT = (
    "55 um Visium FFPE spots mix multiple cells (GSE347797, Frontiers in Immunology 2026, PMID 42964403; "
    "6 RA, 3 Healthy, 3 OA sections); NNLS deconvolution uses GSE243917 reference signatures; shares donor "
    "FFPE blocks with PXD062696 proteomics. No H&E images redistributed."
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_tar() -> tuple[Path, dict[str, Any]]:
    SPATIAL_CACHE.mkdir(parents=True, exist_ok=True)
    tar_p = SPATIAL_CACHE / "GSE347797_RAW.tar"
    if not tar_p.exists():
        tmp = tar_p.with_suffix(".tar.part")
        with requests.get(GSE347797_URL, stream=True, timeout=300, headers={"User-Agent": "agentic-atlas-m30/1.0"}) as r:
            r.raise_for_status()
            expected = int(r.headers.get("Content-Length") or 0)
            written = 0
            with tmp.open("wb") as fh:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    if chunk:
                        fh.write(chunk)
                        written += len(chunk)
            if expected and written < expected:
                raise IOError(f"Truncated GSE347797_RAW.tar: {written} < {expected}")
        tmp.replace(tar_p)
        mode = "live"
    else:
        mode = "cache"
    return tar_p, {
        "name": tar_p.name,
        "source": GSE347797_URL,
        "fetch_mode": mode,
        "bytes": tar_p.stat().st_size,
        "sha256": _sha256_file(tar_p),
    }


def _build_reference_signature() -> tuple[list[str], np.ndarray]:
    """Build marker-gene x 6-lineage mean CP10K reference matrix from GSE243917."""
    mdata = json.loads((DATA_DIR / "composition_markers.json").read_text(encoding="utf-8"))
    ref_genes = sorted({g for mks in mdata["markers"].values() for g in mks})
    a = ad.read_h5ad(SC_CACHE / "GSE243917_genesXcells_ALL_raw.h5ad")
    var_up = [str(v).strip().upper() for v in a.var_names]
    vmap = {}
    for i, g in enumerate(var_up):
        if g not in vmap:
            vmap[g] = i
    ref_genes = [g for g in ref_genes if g in vmap]
    cols = [vmap[g] for g in ref_genes]

    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
    X_sub = X[:, cols].toarray().astype(np.float64)
    X_sub = X_sub * np.where(umi > 0, 1e4 / umi, 0.0)[:, None]
    obs_lin = a.obs["ct"].astype(str).map(LINEAGE_MAP_243917).to_numpy()

    sig = np.zeros((len(ref_genes), len(LINEAGES)), dtype=np.float64)
    for j, lin in enumerate(LINEAGES):
        m = obs_lin == lin
        if m.any():
            sig[:, j] = np.log1p(X_sub[m]).mean(axis=0)
    # Normalize each lineage column to unit L2 norm in log1p(CP10K) space so hyper-abundant IG transcripts
    # do not drown out fibroblast, myeloid, T/NK, B-cell, or endothelial signatures during NNLS.
    col_norms = np.linalg.norm(sig, axis=0, keepdims=True)
    sig = np.divide(sig, col_norms, out=sig, where=col_norms > 0)
    return ref_genes, sig


def _load_visium_section(ex_dir: Path, gsm: str) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """Load in-tissue Visium spot matrix (spots x genes), uppercase gene names, and (x, y) coords."""
    mx = next(ex_dir.glob(f"{gsm}*matrix.mtx*"))
    ft = next(ex_dir.glob(f"{gsm}*features.tsv*"))
    bc = next(ex_dir.glob(f"{gsm}*barcodes.tsv*"))
    pos = next(ex_dir.glob(f"{gsm}*tissue_positions*"))

    with gzip.open(mx, "rb") as fh:
        mat = sio.mmread(fh).tocsc()  # genes x spots
    with gzip.open(ft, "rt", encoding="utf-8", errors="replace") as fh:
        genes = np.array([l.strip().split("\t")[1].strip().upper() for l in fh if l.strip()])
    with gzip.open(bc, "rt", encoding="utf-8", errors="replace") as fh:
        barcodes = [l.strip().split("\t")[0] for l in fh if l.strip()]

    # Read tissue_positions (handle with or without header)
    with gzip.open(pos, "rt", encoding="utf-8", errors="replace") as fh:
        first = fh.readline().strip()
        fh.seek(0)
        has_hdr = "barcode" in first.lower() or "in_tissue" in first.lower()
        pdf = pd.read_csv(fh, header=0 if has_hdr else None)
    if not has_hdr:
        pdf.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"][: pdf.shape[1]]
    else:
        pdf.columns = [str(c).strip().lower() for c in pdf.columns]
    bc_col = pdf.columns[0]
    in_col = "in_tissue" if "in_tissue" in pdf.columns else pdf.columns[1]
    r_col = "array_row" if "array_row" in pdf.columns else pdf.columns[2]
    c_col = "array_col" if "array_col" in pdf.columns else pdf.columns[3]

    pos_map = {
        str(r[bc_col]): (int(r[in_col]), float(r[r_col]), float(r[c_col]))
        for _, r in pdf.iterrows()
    }
    X = mat.T.tocsr()  # spots x genes
    umi = np.asarray(X.sum(axis=1)).ravel()
    keep_idx = []
    coords = []
    for i, b in enumerate(barcodes):
        info = pos_map.get(b)
        if info and info[0] == 1 and umi[i] >= 200:
            keep_idx.append(i)
            coords.append((info[1], info[2]))
    return X[keep_idx], genes, np.asarray(coords, dtype=np.float64)


def _neighborhood_permutation(dom_idx: np.ndarray, coords: np.ndarray, rng: np.random.Generator) -> dict[str, Any]:
    """6-nearest-neighbor Visium lineage co-localization with N_PERM=200 seeded label permutations."""
    n_spots = len(dom_idx)
    k_lin = len(LINEAGES)
    if n_spots < 20:
        return {"n_spots": n_spots, "pairs": {}}
    tree = cKDTree(coords)
    dists, nbrs = tree.query(coords, k=min(7, n_spots))
    # Exclude self (col 0) and keep immediate spatial neighbors (<= 2.6 array grid units)
    src_list, dst_list = [], []
    for i in range(n_spots):
        for j_pos in range(1, nbrs.shape[1]):
            if dists[i, j_pos] <= 2.6:
                src_list.append(i)
                dst_list.append(int(nbrs[i, j_pos]))
    src = np.asarray(src_list, dtype=np.int32)
    dst = np.asarray(dst_list, dtype=np.int32)
    if len(src) == 0:
        return {"n_spots": n_spots, "pairs": {}}

    def _pair_counts(labels: np.ndarray) -> np.ndarray:
        a, b = labels[src], labels[dst]
        mat = np.zeros((k_lin, k_lin), dtype=np.float64)
        np.add.at(mat, (a, b), 1.0)
        return mat

    obs = _pair_counts(dom_idx)
    perm_mats = np.zeros((N_PERM, k_lin, k_lin), dtype=np.float64)
    for p in range(N_PERM):
        perm_mats[p] = _pair_counts(rng.permutation(dom_idx))
    p_mean = perm_mats.mean(axis=0)
    p_sd = perm_mats.std(axis=0)
    zmat = np.divide(obs - p_mean, p_sd, out=np.zeros_like(obs), where=p_sd > 1e-9)
    # Two-sided empirical permutation p-value with +1 smoothing
    ge = (perm_mats >= obs[None, :, :]).sum(axis=0)
    le = (perm_mats <= obs[None, :, :]).sum(axis=0)
    pmat = (2.0 * np.minimum(ge, le) + 1.0) / (N_PERM + 1.0)
    pmat = np.clip(pmat, 0.0, 1.0)

    pairs: dict[str, dict[str, float]] = {}
    for i, la in enumerate(LINEAGES):
        for j, lb in enumerate(LINEAGES):
            pairs[f"{la}__{lb}"] = {
                "obs_edges": int(obs[i, j]),
                "exp_edges": round(float(p_mean[i, j]), 2),
                "zscore": round(float(zmat[i, j]), 3),
                "perm_p": round(float(pmat[i, j]), 4),
            }
    return {"n_spots": n_spots, "n_neighbor_edges": int(len(src)), "pairs": pairs}


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print("1/4 Downloading & extracting GSE347797 Visium numeric files (no H&E redistributed)...")
    tar_p, tar_ck = _download_tar()
    ex_dir = SPATIAL_CACHE / "gse347797_numeric"
    ex_dir.mkdir(parents=True, exist_ok=True)
    if not list(ex_dir.glob("*matrix.mtx*")):
        with tarfile.open(tar_p, "r") as tf:
            for m in tf.getmembers():
                nm = m.name.lower()
                if any(k in nm for k in ("matrix.mtx", "features.tsv", "barcodes.tsv", "tissue_positions")):
                    tf.extract(m, ex_dir)

    print("2/4 Building 6-lineage synovial NNLS signature matrix from GSE243917...")
    ref_genes, sig_mat = _build_reference_signature()
    print(f"   Reference signature: {len(ref_genes)} marker genes x {len(LINEAGES)} lineages")

    print("3/4 Running NNLS deconvolution & seeded neighborhood permutations (seed=42, n_perm=200) across 12 sections...")
    rng = np.random.default_rng(SEED)
    sec_summaries: list[dict[str, Any]] = []
    ra_gene_lin_acc: dict[str, np.ndarray] = {}
    ra_gene_sec_means: dict[str, list[float]] = {}
    nh_gene_sec_means: dict[str, list[float]] = {}
    ra_gene_n_sec: dict[str, int] = {}

    for gsm, cond, donor in SECTIONS:
        X, genes, coords = _load_visium_section(ex_dir, gsm)
        n_spots = X.shape[0]
        g2i: dict[str, int] = {}
        for i, g in enumerate(genes):
            if g not in g2i:
                g2i[g] = i

        # Normalize spots to CP10K
        umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
        X_cp = sp.diags(np.where(umi > 0, 1e4 / umi, 0.0)) @ X

        # Extract signature gene matrix for NNLS in log1p(CP10K) space (matching reference signature)
        common_ref = [i for i, g in enumerate(ref_genes) if g in g2i]
        A = sig_mat[common_ref, :]
        src_cols = [g2i[ref_genes[i]] for i in common_ref]
        B = np.log1p(X_cp[:, src_cols].toarray())

        W = np.zeros((n_spots, len(LINEAGES)), dtype=np.float64)
        for s_i in range(n_spots):
            w, _ = nnls(A, B[s_i])
            sw = w.sum()
            W[s_i] = w / sw if sw > 0 else np.full(len(LINEAGES), 1.0 / len(LINEAGES))

        dom = np.argmax(W, axis=1)
        nbr = _neighborhood_permutation(dom, coords, rng)
        mean_props = {lin: round(float(W[:, j].mean()), 4) for j, lin in enumerate(LINEAGES)}
        dom_counts = {lin: int((dom == j).sum()) for j, lin in enumerate(LINEAGES)}
        sec_summaries.append({
            "section_id": gsm,
            "condition": cond,
            "donor_block": donor,
            "n_spots_qc": int(n_spots),
            "mean_lineage_proportions": mean_props,
            "dominant_spot_counts": dom_counts,
            "neighborhood": nbr,
        })
        print(f"   {gsm} ({cond:7s}, {donor:11s}): {n_spots:4d} spots | props={mean_props}")

        # Accumulate in-situ gene compartment attribution via non-negative spot enrichment (mean expression
        # weighted by lineage weight relative to baseline lineage mass so abundant lineages do not absorb all genes)
        uniq_genes = list(g2i.keys())
        uniq_cols = [g2i[g] for g in uniq_genes]
        X_u = X_cp[:, uniq_cols]
        sec_mean = np.asarray(X_u.mean(axis=0)).ravel()
        lin_mass = np.maximum(W.sum(axis=0), 1e-6)
        # Lineage-normalized mean expression per lineage per section: (X_u^T @ W) / lin_mass
        GW = np.asarray(X_u.T @ W) / lin_mass[None, :]
        for idx, g in enumerate(uniq_genes):
            mval = float(sec_mean[idx])
            if cond == "RA":
                ra_gene_sec_means.setdefault(g, []).append(mval)
                if mval > 0.05:
                    ra_gene_n_sec[g] = ra_gene_n_sec.get(g, 0) + 1
                prev = ra_gene_lin_acc.get(g)
                ra_gene_lin_acc[g] = GW[idx] if prev is None else (prev + GW[idx])
            elif cond == "Healthy":
                nh_gene_sec_means.setdefault(g, []).append(mval)

    # Aggregate RA neighborhood z-scores across the 6 RA sections
    ra_secs = [s for s in sec_summaries if s["condition"] == "RA"]
    nh_secs = [s for s in sec_summaries if s["condition"] == "Healthy"]
    agg_ra_nbr: dict[str, dict[str, Any]] = {}
    for la in LINEAGES:
        for lb in LINEAGES:
            key = f"{la}__{lb}"
            zs = [s["neighborhood"]["pairs"][key]["zscore"] for s in ra_secs if key in s["neighborhood"]["pairs"]]
            ps = [s["neighborhood"]["pairs"][key]["perm_p"] for s in ra_secs if key in s["neighborhood"]["pairs"]]
            agg_ra_nbr[key] = {
                "mean_z_ra": round(float(np.mean(zs)), 3) if zs else 0.0,
                "median_z_ra": round(float(np.median(zs)), 3) if zs else 0.0,
                "n_sections_z_gt_2": int(sum(1 for z in zs if z >= 2.0)),
                "min_perm_p": round(float(min(ps)), 4) if ps else 1.0,
            }

    # Best heterologous enriched neighbor per lineage in RA
    best_nbr_by_lin: dict[str, tuple[str, float, float]] = {}
    for la in LINEAGES:
        cands = [(lb, agg_ra_nbr[f"{la}__{lb}"]["mean_z_ra"], agg_ra_nbr[f"{la}__{lb}"]["min_perm_p"]) for lb in LINEAGES if lb != la]
        cands.sort(key=lambda x: x[1], reverse=True)
        best_nbr_by_lin[la] = cands[0]

    print("4/4 Writing spatial_summary.parquet & spatial_neighborhood.json...")
    rows: list[dict[str, Any]] = []
    for g, vec in ra_gene_lin_acc.items():
        tot = float(vec.sum())
        if tot <= 1.0 or ra_gene_n_sec.get(g, 0) < 2:
            continue
        shares = vec / tot
        j = int(np.argmax(shares))
        comp = LINEAGES[j]
        sh = round(float(shares[j]), 4)
        ra_m = float(np.mean(ra_gene_sec_means.get(g, [0.0])))
        nh_m = float(np.mean(nh_gene_sec_means.get(g, [0.0])))
        lfc = round(float(np.log2((ra_m + 0.1) / (nh_m + 0.1))), 4)
        nbr_lin, nbr_z, nbr_p = best_nbr_by_lin[comp]
        rows.append({
            "gene": g,
            "platform": "10x_Visium_FFPE",
            "section_id": "GSE347797_RA_6sections",
            "disease": "rheumatoid arthritis",
            "measurement_scale": "55um_spot_CP10K",
            "aggregation_method": "NNLS_6lineage_deconvolution_GSE243917_ref",
            "compartment": comp,
            "signal_value": sh,
            "ra_mean_cp10k": round(ra_m, 4),
            "healthy_mean_cp10k": round(nh_m, 4),
            "ra_vs_healthy_log2fc": lfc,
            "n_ra_sections_expressed": int(ra_gene_n_sec.get(g, 0)),
            "top_neighbor_compartment": nbr_lin,
            "neighbor_mean_zscore": nbr_z,
            "neighbor_min_perm_p": nbr_p,
            "limitations": SPATIAL_CAVEAT,
        })

    sp_df = pd.DataFrame(rows).sort_values(["signal_value", "ra_mean_cp10k"], ascending=[False, False]).reset_index(drop=True)
    sp_path = DATA_DIR / "spatial_summary.parquet"
    sp_df.to_parquet(sp_path, index=False)

    print("\n=== M30 RA SPATIAL NEIGHBORHOOD TOP CO-LOCALIZATIONS (6 RA SECTIONS, SEED=42, 200 PERMS) ===")
    for k, v in sorted(agg_ra_nbr.items(), key=lambda kv: kv[1]["mean_z_ra"], reverse=True)[:10]:
        print(f"  {k:38s}: mean_z={v['mean_z_ra']:+6.2f} (median={v['median_z_ra']:+6.2f}, z>=2 in {v['n_sections_z_gt_2']}/6 RA sections, min_p={v['min_perm_p']})")

    print("\n=== M30 POSITIVE CONTROLS IN SITU ===")
    for g in ("MMP1", "MMP3", "FAP", "PDPN", "COL1A1", "CXCL13", "IGHG1", "MZB1", "CD163", "SPP1", "CD68", "PTPRC", "CXCL9", "CXCL10"):
        sub = sp_df[sp_df["gene"] == g]
        if sub.empty:
            print(f"  {g:8s}: absent/sparse")
        else:
            r = sub.iloc[0]
            print(f"  {g:8s} | comp={r.compartment:17s} share={r.signal_value:.2f} RA/NH log2FC={r.ra_vs_healthy_log2fc:+.2f} (n_sec={r.n_ra_sections_expressed}/6) nbr={r.top_neighbor_compartment}(z={r.neighbor_mean_zscore:+.2f})")

    nbr_doc = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "study": {
            "accession": "GSE347797",
            "companion_xenium": "GSE347958 (58.8 GB; documented, not downloaded)",
            "pmid": "42964403",
            "doi": "10.3389/fimmu.2026.1883263",
            "journal": "Frontiers in Immunology (October 2026, peer-reviewed)",
            "donor_overlap_note": "Shares FFPE tissue blocks (CT_502, CT_504, CT_510, CT_511, CT_513, CT_514, CT_19060, CT_21045, CT_23031) with PXD062696 spatial proteomics.",
        },
        "permutation_config": {"seed": SEED, "n_perm_per_section": N_PERM, "k_neighbors": 6},
        "sections": sec_summaries,
        "ra_aggregated_neighborhood": agg_ra_nbr,
        "spatial_summary_parquet": {
            "path": "data/spatial_summary.parquet",
            "rows": int(len(sp_df)),
            "sha256": _sha256_file(sp_path),
        },
        "input_checksums": [tar_ck],
    }
    (DATA_DIR / "spatial_neighborhood.json").write_text(json.dumps(nbr_doc, indent=2) + "\n", encoding="utf-8")
    print(f"\nWROTE {sp_path} ({len(sp_df):,} rows, sha256={nbr_doc['spatial_summary_parquet']['sha256'][:12]})")


if __name__ == "__main__":
    main()
