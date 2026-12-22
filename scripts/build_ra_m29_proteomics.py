"""M29 deterministic synovial proteomics layer (PXD027703 TMT RA vs OA + PXD062696 DIA-NN LCM RA vs Healthy).

Sources (both 100% peer-reviewed and open on PRIDE FTP):
  1. PXD027703 (J Proteome Res 2021, doi:10.1021/acs.jproteome.1c00399):
     TMT6plex LC-MS/MS of 10 RA vs 12 OA synovial tissues (3 pools each, 4,822 proteins in Prot.xml).
     CRITICAL CAVEAT embedded in EVERY record: control is osteoarthritis (OA), NOT healthy synovium;
     protein traffic light is capped at `amber` for genes supported only by OA-controlled proteomics.
  2. PXD062696 (Proteomes 2025, doi:10.3390/proteomes13020017):
     Spatial LCM DIA-NN proteomics of FFPE synovium (24 regions across 10 donors: 6 RA, 3 Normal Healthy, 1 OA).
     Donor-aggregated RA (n=6) vs Normal Healthy (n=3) contrast (with explicit small-n caveat).

Outputs under `examples/rheumatoid_arthritis_v2/data/`:
  - proteomics_de.parquet   (validated OptionalParquetSpec connector)
  - proteomics_summary.json (RNA-protein Spearman rho, % replication, donor/pool counts, checksums)
"""
from __future__ import annotations

import hashlib
import json
import re
import sqlite3
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
import requests
from scipy import stats as sp_stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
RA_DIR = ROOT / "examples" / "rheumatoid_arthritis_v2"
PROT_CACHE = RA_DIR / "cache" / "proteomics"
DATA_DIR = RA_DIR / "data"

PXD027703_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD027703/Prot.xml"
PXD062696_PG_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/06/PXD062696/report-first-pass.pg_matrix.tsv"
PXD062696_DESIGN_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/06/PXD062696/experiment_design.xlsx"

OA_CAVEAT = (
    "Control is osteoarthritis (OA) synovium (10 RA vs 12 OA in 3 pools, PXD027703, J Proteome Res 2021), "
    "NOT healthy synovium; validates RA vs OA only, and protein traffic light is capped at amber."
)
NH_CAVEAT = (
    "Donor-aggregated spatial LCM FFPE proteomics (n=6 RA donors vs n=3 Normal Healthy donors, PXD062696, "
    "Proteomes 2025); small healthy donor sample size (n=3), shares FFPE blocks with GSE347797/GSE347958."
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path, timeout: int = 180) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        mode = "cache"
    else:
        r = requests.get(url, timeout=timeout, headers={"User-Agent": "agentic-atlas-m29/1.0"})
        r.raise_for_status()
        dest.write_bytes(r.content)
        mode = "live"
    return {
        "name": dest.name,
        "source": url,
        "fetch_mode": mode,
        "bytes": dest.stat().st_size,
        "sha256": _sha256_file(dest),
    }


def _parse_pxd027703(xml_path: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Parse SpreadsheetML Prot.xml (4,822 proteins, 3 OA pools vs 3 RA pools)."""
    ns = {"ss": "urn:schemas-microsoft-com:office:spreadsheet"}
    tree = ET.parse(xml_path)
    root = tree.getroot()
    rows_el = root.findall(".//ss:Worksheet/ss:Table/ss:Row", ns)
    parsed_rows: list[list[str]] = []
    for row_el in rows_el:
        vals: list[str] = []
        col_i = 0
        for cell in row_el.findall("ss:Cell", ns):
            idx_attr = cell.attrib.get(f"{{{ns['ss']}}}Index")
            if idx_attr:
                target = int(idx_attr) - 1
                while col_i < target:
                    vals.append("")
                    col_i += 1
            data_el = cell.find("ss:Data", ns)
            vals.append(data_el.text.strip() if (data_el is not None and data_el.text) else "")
            col_i += 1
        parsed_rows.append(vals)

    header = parsed_rows[0]
    col_ix = {h: i for i, h in enumerate(header)}
    oa_cols = [col_ix[c] for c in ("OA-1/REF", "OA-2/REF", "OA-3/REF") if c in col_ix]
    ra_cols = [col_ix[c] for c in ("RA-1/REF", "RA-2/REF", "RA-3/REF") if c in col_ix]
    acc_i, desc_i = col_ix["Accession"], col_ix["Description"]

    gn_re = re.compile(r"\bGN=([A-Za-z0-9_.-]+)")
    recs: list[dict[str, Any]] = []
    for row in parsed_rows[1:]:
        if len(row) <= max(oa_cols + ra_cols):
            continue
        acc = row[acc_i].split("-")[0].strip()
        desc = row[desc_i]
        m = gn_re.search(desc)
        if not m:
            continue
        gene = m.group(1).strip().upper()
        if not re.fullmatch(r"[A-Z][A-Z0-9-]{1,22}", gene):
            continue
        oa_v, ra_v = [], []
        for c in oa_cols:
            try:
                v = float(row[c])
                if v > 0 and np.isfinite(v):
                    oa_v.append(np.log2(v))
            except Exception:
                pass
        for c in ra_cols:
            try:
                v = float(row[c])
                if v > 0 and np.isfinite(v):
                    ra_v.append(np.log2(v))
            except Exception:
                pass
        if len(oa_v) < 2 or len(ra_v) < 2:
            continue
        lfc = float(np.mean(ra_v) - np.mean(oa_v))
        pval = float(sp_stats.ttest_ind(ra_v, oa_v, equal_var=False).pvalue)
        if not (np.isfinite(lfc) and np.isfinite(pval)):
            continue
        recs.append({
            "gene": gene,
            "protein_id": acc,
            "study": "PXD027703",
            "disease": "rheumatoid arthritis",
            "contrast": "ra_vs_oa_disease_control",
            "control_type": "disease_control",
            "effect_value": round(lfc, 4),
            "effect_unit": "log2_ratio",
            "pvalue": max(pval, 1e-300),
            "coverage_samples": 6,  # 3 RA pools (10 patients) + 3 OA pools (12 patients)
            "limitations": OA_CAVEAT,
        })

    df = pd.DataFrame(recs)
    # Keep best-quantified (lowest p) per (gene, contrast)
    df = df.sort_values("pvalue").drop_duplicates(subset=["gene", "contrast"]).reset_index(drop=True)
    df["uncertainty_value"] = multipletests(df["pvalue"], method="fdr_bh")[1]
    meta = {
        "accession": "PXD027703",
        "doi": "10.1021/acs.jproteome.1c00399",
        "total_xml_rows": len(parsed_rows) - 1,
        "quantified_genes": int(len(df)),
        "control_type": "disease_control (OA)",
        "n_pools": "3 RA pools (10 patients) vs 3 OA pools (12 patients)",
        "sig_fdr05": int((df["uncertainty_value"] < 0.05).sum()),
        "sig_nom_p05_fc12": int(((df["pvalue"] < 0.05) & (df["effect_value"].abs() >= np.log2(1.2))).sum()),
    }
    return df, meta


def _parse_pxd062696(pg_path: Path, design_path: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Parse PXD062696 DIA-NN protein-group matrix aggregated to donor level (6 RA vs 3 Normal Healthy)."""
    wb = openpyxl.load_workbook(design_path, data_only=True)
    ws = wb[wb.sheetnames[0]]
    d_rows = list(ws.iter_rows(values_only=True))
    dh = [str(x).strip() for x in d_rows[0]]
    # Map Proteomics Sample ID (e.g. P1-L) -> (donor_id P1, disease NH/RA/OA)
    samp_to_info: dict[str, tuple[str, str]] = {}
    pid_i = dh.index("Proteomics Sample ID")
    dis_i = dh.index("Disease")
    for r in d_rows[1:]:
        if not r or not r[pid_i]:
            continue
        psid = str(r[pid_i]).strip()
        dis = str(r[dis_i]).strip().upper()
        donor = psid.split("-")[0]
        samp_to_info[psid] = (donor, dis)

    pg = pd.read_csv(pg_path, sep="\t")
    # Identify sample columns matching P1-L .. P10-S
    donor_cols: dict[tuple[str, str], list[str]] = {}
    for col in pg.columns:
        m = re.search(r"(P\d+-[LSI])_", str(col))
        if m and m.group(1) in samp_to_info:
            donor, dis = samp_to_info[m.group(1)]
            if dis in ("RA", "NH"):
                donor_cols.setdefault((donor, dis), []).append(col)

    ra_donors = sorted(k for k in donor_cols if k[1] == "RA")
    nh_donors = sorted(k for k in donor_cols if k[1] == "NH")

    # Compute donor-level log2 intensity (mean of log2 across regions per donor)
    donor_mat: dict[str, np.ndarray] = {}
    for donor, dis in ra_donors + nh_donors:
        sub = pg[donor_cols[(donor, dis)]].apply(pd.to_numeric, errors="coerce")
        log_sub = np.log2(sub.where(sub > 0))
        donor_mat[f"{dis}:{donor}"] = log_sub.mean(axis=1, skipna=True).to_numpy(dtype=float)

    ra_arr = np.column_stack([donor_mat[f"RA:{d}"] for d, _ in ra_donors])
    nh_arr = np.column_stack([donor_mat[f"NH:{d}"] for d, _ in nh_donors])

    recs: list[dict[str, Any]] = []
    for i in range(len(pg)):
        raw_g = str(pg.iloc[i]["Genes"]) if pd.notna(pg.iloc[i]["Genes"]) else ""
        raw_p = str(pg.iloc[i]["Protein.Group"]) if pd.notna(pg.iloc[i]["Protein.Group"]) else ""
        gene = raw_g.split(";")[0].strip().upper()
        prot = raw_p.split(";")[0].strip()
        if not gene or not re.fullmatch(r"[A-Z][A-Z0-9-]{1,22}", gene) or not prot:
            continue
        rv = ra_arr[i][np.isfinite(ra_arr[i])]
        nv = nh_arr[i][np.isfinite(nh_arr[i])]
        if len(rv) < 3 or len(nv) < 2:
            continue
        lfc = float(np.mean(rv) - np.mean(nv))
        pval = float(sp_stats.ttest_ind(rv, nv, equal_var=False).pvalue)
        if not (np.isfinite(lfc) and np.isfinite(pval)):
            continue
        recs.append({
            "gene": gene,
            "protein_id": prot,
            "study": "PXD062696",
            "disease": "rheumatoid arthritis",
            "contrast": "ra_vs_healthy_donor_lcm",
            "control_type": "healthy",
            "effect_value": round(lfc, 4),
            "effect_unit": "log2_ratio",
            "pvalue": max(pval, 1e-300),
            "coverage_samples": len(ra_donors) + len(nh_donors),
            "limitations": NH_CAVEAT,
        })

    df = pd.DataFrame(recs).sort_values("pvalue").drop_duplicates(subset=["gene", "contrast"]).reset_index(drop=True)
    df["uncertainty_value"] = multipletests(df["pvalue"], method="fdr_bh")[1]
    meta = {
        "accession": "PXD062696",
        "doi": "10.3390/proteomes13020017",
        "ra_donors": len(ra_donors),
        "healthy_donors": len(nh_donors),
        "quantified_genes": int(len(df)),
        "control_type": "healthy (Normal Healthy LCM)",
        "sig_fdr05": int((df["uncertainty_value"] < 0.05).sum()),
        "sig_nom_p05": int((df["pvalue"] < 0.05).sum()),
    }
    return df, meta


def _rna_protein_correlation(prot_df: pd.DataFrame, rna_map: dict[str, tuple[float, float]]) -> dict[str, Any]:
    shared = []
    for r in prot_df.itertuples(index=False):
        if r.gene in rna_map:
            rlfc, rpadj = rna_map[r.gene]
            shared.append((r.gene, rlfc, rpadj, float(r.effect_value), float(r.uncertainty_value)))
    if not shared:
        return {"n_shared": 0}
    sdf = pd.DataFrame(shared, columns=["gene", "rna_lfc", "rna_padj", "prot_lfc", "prot_padj"])
    rho, p = sp_stats.spearmanr(sdf["rna_lfc"], sdf["prot_lfc"])
    sig_rna = sdf[(sdf["rna_padj"] < 0.05) & (sdf["rna_lfc"].abs() >= 0.5)]
    same_all = float(((sdf["rna_lfc"] * sdf["prot_lfc"]) > 0).mean())
    same_sig = float(((sig_rna["rna_lfc"] * sig_rna["prot_lfc"]) > 0).mean()) if len(sig_rna) else 0.0
    rho_sig, p_sig = sp_stats.spearmanr(sig_rna["rna_lfc"], sig_rna["prot_lfc"]) if len(sig_rna) >= 10 else (float("nan"), float("nan"))
    return {
        "n_shared": int(len(sdf)),
        "spearman_rho_all": round(float(rho), 4),
        "spearman_p_all": float(p),
        "same_direction_all": round(same_all, 4),
        "n_rna_sig_shared": int(len(sig_rna)),
        "spearman_rho_rna_sig": round(float(rho_sig), 4) if np.isfinite(rho_sig) else None,
        "same_direction_rna_sig": round(same_sig, 4),
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    PROT_CACHE.mkdir(parents=True, exist_ok=True)

    print("1/3 Downloading PXD027703 (Prot.xml) and PXD062696 (pg_matrix.tsv + experiment_design.xlsx)...")
    ck_277 = _download(PXD027703_URL, PROT_CACHE / "PXD027703_Prot.xml")
    ck_pg = _download(PXD062696_PG_URL, PROT_CACHE / "PXD062696_pg_matrix.tsv")
    ck_des = _download(PXD062696_DESIGN_URL, PROT_CACHE / "PXD062696_experiment_design.xlsx")
    print(f"   PXD027703 Prot.xml: {ck_277['bytes']:,} B ({ck_277['fetch_mode']})")
    print(f"   PXD062696 pg_matrix: {ck_pg['bytes']:,} B ({ck_pg['fetch_mode']})")

    print("2/3 Computing differential abundance for PXD027703 (RA vs OA) and PXD062696 (RA vs Healthy)...")
    df_277, meta_277 = _parse_pxd027703(PROT_CACHE / "PXD027703_Prot.xml")
    df_696, meta_696 = _parse_pxd062696(PROT_CACHE / "PXD062696_pg_matrix.tsv", PROT_CACHE / "PXD062696_experiment_design.xlsx")
    print(f"   PXD027703 (RA vs OA):      {meta_277['quantified_genes']:,} genes | FDR<0.05={meta_277['sig_fdr05']} | p<0.05&FC>=1.2={meta_277['sig_nom_p05_fc12']}")
    print(f"   PXD062696 (RA vs Healthy): {meta_696['quantified_genes']:,} genes | FDR<0.05={meta_696['sig_fdr05']} | nom p<0.05={meta_696['sig_nom_p05']}")

    # Put PXD062696 (healthy control) first so genes present in both get healthy-controlled primary light,
    # while genes ONLY in PXD027703 (OA control) are capped at amber in lights.py!
    combined = pd.concat([df_696, df_277], ignore_index=True).drop_duplicates(subset=["gene", "protein_id", "contrast"])
    prot_path = DATA_DIR / "proteomics_de.parquet"
    combined.to_parquet(prot_path, index=False)

    print("3/3 Computing RNA-protein Spearman correlation & direction replication against RA RNA-seq/meta...")
    # Load full GSE89408 RA vs Normal AND RA vs OA + 4-cohort meta from composition_effect & kg.sqlite
    comp_df = pd.read_parquet(DATA_DIR / "composition_effect.parquet")
    rna_89408_nh = {str(r.gene).upper(): (float(r.unadjusted_log2fc), float(r.unadjusted_padj)) for r in comp_df.itertuples(index=False)}

    conn = sqlite3.connect(RA_DIR / "package" / "kg.sqlite")
    rna_meta = {}
    for (p_txt,) in conn.execute("SELECT props FROM evidence WHERE type='expression_meta'"):
        p = json.loads(p_txt)
        rna_meta[str(p["gene"]).upper()] = (float(p["log2fc"]), float(p["padj"]))
    rna_oa = {}
    for (p_txt,) in conn.execute("SELECT props FROM evidence WHERE type='omics_de_secondary' AND json_extract(props,'$.contrast_key')='ra_vs_oa'"):
        p = json.loads(p_txt)
        rna_oa[str(p["gene"]).upper()] = (float(p["log2fc"]), float(p["padj"]))
    conn.close()

    cor_277_vs_nh = _rna_protein_correlation(df_277, rna_89408_nh)
    cor_277_vs_oa = _rna_protein_correlation(df_277, rna_oa)
    cor_696_vs_nh = _rna_protein_correlation(df_696, rna_89408_nh)
    cor_696_vs_meta = _rna_protein_correlation(df_696, rna_meta)
    cor_277_vs_meta = _rna_protein_correlation(df_277, rna_meta)

    print(f"   PXD027703 (RA vs OA)      vs GSE89408 (RA vs Normal): {cor_277_vs_nh}")
    print(f"   PXD027703 (RA vs OA)      vs GSE89408 (RA vs OA):     {cor_277_vs_oa}")
    print(f"   PXD062696 (RA vs Healthy) vs GSE89408 (RA vs Normal): {cor_696_vs_nh}")
    print(f"   PXD062696 (RA vs Healthy) vs 4-cohort RNA Meta:       {cor_696_vs_meta}")

    # Check key RA proteins (including OLFM4/MZB1/DERL3 from PXD027703 paper + MMP1/MMP3/FAP/PDPN/PTPRC/CD163/SPP1)
    print("\n=== M29 KEY PROTEINS CHECK ===")
    for g in ("OLFM4", "MZB1", "DERL3", "MMP1", "MMP3", "FAP", "PDPN", "PTPRC", "CD163", "SPP1", "CD68", "STAT1", "IGHG1"):
        r6 = df_696[df_696["gene"] == g]
        r2 = df_277[df_277["gene"] == g]
        s6 = f"log2={r6.iloc[0].effect_value:+.2f} p={r6.iloc[0].pvalue:.3g} q={r6.iloc[0].uncertainty_value:.3g}" if not r6.empty else "absent"
        s2 = f"log2={r2.iloc[0].effect_value:+.2f} p={r2.iloc[0].pvalue:.3g} q={r2.iloc[0].uncertainty_value:.3g}" if not r2.empty else "absent"
        print(f"  {g:8s} | PXD062696(RA vs NH): {s6:34s} | PXD027703(RA vs OA): {s2}")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "studies": [meta_696, meta_277],
        "rna_protein_correlations": {
            "PXD062696_vs_GSE89408_RA_vs_Normal": cor_696_vs_nh,
            "PXD062696_vs_4cohort_RNA_meta": cor_696_vs_meta,
            "PXD027703_vs_GSE89408_RA_vs_Normal": cor_277_vs_nh,
            "PXD027703_vs_GSE89408_RA_vs_OA": cor_277_vs_oa,
            "PXD027703_vs_4cohort_RNA_meta": cor_277_vs_meta,
        },
        "proteomics_de_parquet": {
            "path": "data/proteomics_de.parquet",
            "rows": int(len(combined)),
            "unique_genes": int(combined["gene"].nunique()),
            "sha256": _sha256_file(prot_path),
        },
        "input_checksums": [ck_277, ck_pg, ck_des],
    }
    (DATA_DIR / "proteomics_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nWROTE {prot_path} ({len(combined):,} rows, {combined['gene'].nunique():,} unique genes, sha256={summary['proteomics_de_parquet']['sha256'][:12]})")


if __name__ == "__main__":
    main()
