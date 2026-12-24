"""B13-M63: curated surfaceome and normal-tissue proteome in colitis.

Port of the ccRCC atlas modules (ccrcc.m16: surfaceome, surface_call, normal_proteome): the same rules, with their
parameters in config.yaml (`surface_safety`), so the two atlases differ only in their inputs and their organ of interest.

- Surfaceome. SURFY (Bausch-Fluck 2018, in-silico human surfaceome) and the Cell Surface Protein Atlas (CSPA, Bausch-Fluck 2015,
  proteins seen at the cell surface by mass spectrometry). Call per protein: CSPA high confidence (category 1) -> surface; a more
  specific UniProt location would decide next, but the colitis atlas does not use UniProt locations (declared difference), so the
  SURFY label (surface / nonsurface) decides the rest; otherwise unknown. Per gene: surface if any of its accessions is surface.
- Normal-tissue proteome. GTEx proteome (Jiang 2020): protein tissue-specificity (TS) score and relative abundance in the vital
  organs. The colon is the organ of interest of colitis and is not counted as vital (as kidney is not in ccRCC).

Inputs are the three tables copied unchanged from the ccRCC repository (data/raw/surface/manifest.json); nothing is downloaded.
Outputs: data/processed/surfaceome.parquet (per protein), surface_genes.parquet (per gene), normal_proteome.parquet and the
tracked summary evals/block13/m63_surface_colitis.json. `biologics.parquet` and every v3 figure are untouched.
"""
from __future__ import annotations

import json
import re
from datetime import date

import numpy as np
import pandas as pd

from . import config as _config
from .paths import PROCESSED, RAW, ROOT
from .xlsx import read_sheet

SUMMARY = ROOT / "evals" / "block13" / "m63_surface_colitis.json"
CELL_SURFACE = re.compile(r"cell membrane|cell surface|plasma membrane|cell projection[^;]*membrane|microvillus membrane|"
                          r"cilium membrane|synaptic[^;]*membrane|postsynaptic|presynaptic", re.I)
SECRETED = re.compile(r"\bsecreted\b|extracellular", re.I)
GENERIC = re.compile(r"^\s*membrane\s*$", re.I)


def _cfg() -> dict:
    return _config.load()["surface_safety"]


def _text(df: pd.DataFrame) -> pd.DataFrame:
    """Spreadsheet text columns mix numbers and strings (gene names such as '1-Mar'); store them as text."""
    for col in df.columns:
        if df[col].dtype == object:
            df[col] = df[col].map(lambda v: v if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
    return df


def _hgnc() -> pd.DataFrame:
    return pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id", "uniprot_ids"], dtype=str)


# ---------------------------------------------------------------- surfaceome
def surfaceome(directory=None) -> pd.DataFrame:
    """One row per UniProt accession: SURFY label and CSPA category."""
    d = directory or RAW / _cfg()["inputs_dir"]
    s = read_sheet(d / "surfy_table_S3.xlsx", "SurfaceomeMasterTable", header=1)
    s = s[["UniProt accession", "UniProt gene", "Surfaceome Label", "Surfaceome Label Source"]].rename(columns={
        "UniProt accession": "accession", "UniProt gene": "surfy_gene", "Surfaceome Label": "surfy_label",
        "Surfaceome Label Source": "surfy_source"})
    c = read_sheet(d / "cspa_S2_File.xlsx", "Table A", header=0)
    c = c[c["organism"].eq("Human")][["ID_link", "CSPA category"]].rename(columns={"ID_link": "accession", "CSPA category": "cspa_category"})
    return _text(s.merge(c, on="accession", how="outer").dropna(subset=["accession"]).drop_duplicates("accession"))


def surface_call(locations, accession: str | None, table: pd.DataFrame | None) -> tuple[str, str]:
    """'surface', 'secreted', 'internal' or 'unknown', with the evidence that decided it.

    Order: CSPA high confidence (observed at the surface) > a specific UniProt location > SURFY (in-silico), which only decides
    when UniProt says nothing more specific than "Membrane". A curated organelle location beats a prediction."""
    locs = [x for x in (locations or []) if isinstance(x, str) and x.strip()]
    row = table.loc[accession] if table is not None and accession in getattr(table, "index", []) else None
    surfy = None if row is None or pd.isna(row.get("surfy_label")) else str(row["surfy_label"])
    cspa = None if row is None or pd.isna(row.get("cspa_category")) else str(row["cspa_category"])
    src = f"UniProt: {'; '.join(locs) or 'none'} | SURFY: {surfy or 'not classified'} | CSPA: {cspa or 'not observed'}"
    if cspa and cspa.startswith("1"):
        return "surface", src
    if any(CELL_SURFACE.search(x) for x in locs):
        return "surface", src
    if any(SECRETED.search(x) for x in locs):
        return "secreted", src
    generic_only = not locs or any(GENERIC.match(x) for x in locs)
    if not generic_only:
        return "internal", src
    if surfy == "surface":
        return "surface", src
    if surfy == "nonsurface":
        return "internal", src
    return "unknown", src


_ORDER = {"surface": 3, "secreted": 2, "internal": 1, "unknown": 0}


def surface_genes(surf: pd.DataFrame, hgnc: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per HGNC gene that has at least one accession in SURFY or CSPA: the best call over its accessions."""
    hgnc = _hgnc() if hgnc is None else hgnc
    acc = hgnc.dropna(subset=["uniprot_ids"]).assign(accession=lambda d: d["uniprot_ids"].str.split("|")).explode("accession")
    t = surf.set_index("accession")
    rows = []
    for a in acc[acc["accession"].isin(t.index)].itertuples():
        call, src = surface_call(None, a.accession, t)
        r = t.loc[a.accession]
        rows.append({"gene": a.symbol, "accession": a.accession, "surface_call": call, "evidence": src,
                     "surfy_label": r.get("surfy_label"), "cspa_category": r.get("cspa_category")})
    d = pd.DataFrame(rows)
    d["_o"] = d["surface_call"].map(_ORDER)
    return d.sort_values(["gene", "_o"], ascending=[True, False]).drop_duplicates("gene").drop(columns="_o").reset_index(drop=True)


# ---------------------------------------------------------------- normal-tissue proteome
def _num(x) -> float:
    """TS cells read '0.02;NA_one_rep_in_raw' when the protein was seen once in that tissue: not reliable, NaN."""
    if isinstance(x, str):
        return np.nan if ";" in x or x.strip() in ("", "NA") else float(x)
    return np.nan if x is None else float(x)


def _argmax(df: pd.DataFrame) -> pd.Series:
    return df.fillna(-np.inf).idxmax(axis=1).where(df.notna().any(axis=1))


def normal_proteome(directory=None, cfg: dict | None = None, hgnc: pd.DataFrame | None = None) -> pd.DataFrame:
    cfg = cfg or _cfg()
    d = directory or RAW / cfg["inputs_dir"]
    vital = list(cfg["vital_proteome"])
    ts = read_sheet(d / "gtex_proteome_table_S2.xlsx", "G protein TS score", header=1)
    med = read_sheet(d / "gtex_proteome_table_S2.xlsx", "E protein tissue median", header=1).rename(columns={"gene.id": "ensembl_id"})
    vit_ts = ts[vital].map(_num)
    vit_med = med.set_index("ensembl_id")[vital].map(_num).reindex(ts["ensembl_id"]).reset_index(drop=True)
    out = pd.DataFrame({
        "gene": ts["hgnc_symbol"], "ensembl_id": ts["ensembl_id"],
        "vital_protein_detected": vit_med.notna().sum(axis=1).astype(int),
        "vital_protein_max_rel": vit_med.max(axis=1), "vital_protein_max_tissue": _argmax(vit_med),
        "vital_protein_ts_max": vit_ts.max(axis=1), "vital_protein_ts_tissue": _argmax(vit_ts)})
    out["vital_protein_enriched"] = out["vital_protein_ts_max"] >= cfg["ts_enriched"]
    hgnc = _hgnc() if hgnc is None else hgnc
    by_ens = dict(zip(hgnc["ensembl_gene_id"].dropna(), hgnc.loc[hgnc["ensembl_gene_id"].notna(), "symbol"]))
    out["gene"] = out["ensembl_id"].map(by_ens).fillna(out["gene"])        # current HGNC symbol first
    out = _text(out.dropna(subset=["gene"]))
    return out.sort_values("vital_protein_detected", ascending=False, kind="stable").drop_duplicates("gene").reset_index(drop=True)


def top_enriched(directory=None, cfg: dict | None = None, tissues=("Liver", "Heart Ventricle", "Lung"), n: int = 5) -> dict:
    """Post hoc context, not a control: the proteins with the highest tissue-specificity score in a few vital organs."""
    cfg = cfg or _cfg()
    d = directory or RAW / cfg["inputs_dir"]
    ts = read_sheet(d / "gtex_proteome_table_S2.xlsx", "G protein TS score", header=1)
    out = {}
    for t in tissues:
        v = ts[t].map(_num)
        top = ts.assign(_v=v).dropna(subset=["_v"]).nlargest(n, "_v")
        out[t] = [[str(g), round(float(x), 2)] for g, x in zip(top["hgnc_symbol"], top["_v"])]
    return out


# ---------------------------------------------------------------- controls and run
def evaluate_controls(genes: pd.DataFrame, drugs: pd.DataFrame, prot: pd.DataFrame, cfg: dict) -> dict:
    ctl = cfg["controls"]
    g = genes.set_index("gene")
    d = drugs.drop_duplicates("gene").set_index("gene")
    items = []
    for sym in ctl["surface_and_approved_drug"]:
        call = g["surface_call"].get(sym)
        stage = d["uc_stage"].get(sym) if "uc_stage" in d.columns else None
        items.append({"gene": sym, "surface_call": call, "uc_stage": None if stage is None or pd.isna(stage) else str(stage),
                      "drugs": None if sym not in d.index else str(d["uc_drugs"].get(sym)), "met": bool(call == "surface" and stage == "APPROVAL")})
    p = prot.set_index("gene")
    enr = []
    for sym in ctl["tissue_enriched"]:
        row = p.loc[sym] if sym in p.index else None
        enr.append({"gene": sym, "ts_max": None if row is None or pd.isna(row["vital_protein_ts_max"]) else round(float(row["vital_protein_ts_max"]), 2),
                    "tissue": None if row is None else row["vital_protein_ts_tissue"],
                    "enriched": bool(row is not None and row["vital_protein_enriched"] is True or (row is not None and bool(row["vital_protein_enriched"])))})
    n_enr = sum(i["enriched"] for i in enr)
    res = {"1_surface_and_approved_drug_ITGA4_ITGB7": {"items": items, "met": all(i["met"] for i in items)},
           "2_gtex_layer_measures_what_it_claims": {"items": enr, "enriched": n_enr, "required": ctl["tissue_enriched_min"],
                                                    "met": n_enr >= ctl["tissue_enriched_min"]}}
    res["all_met"] = all(v["met"] for v in res.values())
    return res


def run(write: bool = True) -> dict:
    cfg = _cfg()
    surf = surfaceome()
    genes = surface_genes(surf)
    prot = normal_proteome(cfg=cfg)
    drugs = pd.read_parquet(PROCESSED / "drug_indications.parquet")
    controls = evaluate_controls(genes, drugs, prot, cfg)
    universe = set(pd.read_parquet(PROCESSED / "convergence_table.parquet", columns=["gene"])["gene"])
    g_in = genes[genes["gene"].isin(universe)]
    bio = pd.read_parquet(PROCESSED / "biologics.parquet", columns=["gene", "c_surface"]).merge(genes[["gene", "surface_call"]], on="gene", how="left")
    bio["new_surface"] = bio["surface_call"].eq("surface")
    bio["old_surface"] = bio["c_surface"] > 0
    manifest = json.loads((RAW / cfg["inputs_dir"] / "manifest.json").read_text(encoding="utf-8"))
    summary = {
        "milestone": "B13-M63", "date": date.today().isoformat(), "atlas": "colitis",
        "preregistered_in": "evals/history.md, commit 06328f3, before the layers were computed",
        "parameters": {k: cfg[k] for k in ("ts_enriched", "vital_proteome", "organ_of_interest_proteome")},
        "inputs": [{k: e[k] for k in ("file", "url", "bytes", "sha256", "downloaded_utc", "copied_from", "sha256_verified_after_copy")} for e in manifest["files"]],
        "declared_differences_from_ccrcc": ["UniProt subcellular location is not used (no UniProt download for the genome): the call rests on CSPA and SURFY",
                                            "the colon is the organ of interest: Colon Sigmoid and Colon Transverse are not vital organs here"],
        "surfaceome": {"proteins_in_surfy_or_cspa": int(len(surf)), "genes_with_a_call": int(len(genes)),
                       "atlas_universe": len(universe), "atlas_genes_with_a_call": int(len(g_in)),
                       "atlas_coverage": round(len(g_in) / len(universe), 4),
                       "calls": {k: int(v) for k, v in g_in["surface_call"].value_counts().items()}},
        "normal_proteome": {"genes": int(len(prot)), "vital_proteome_tissues": len(cfg["vital_proteome"]),
                            "tissue_enriched_genes": int(prot["vital_protein_enriched"].astype(bool).sum())},
        "agreement_with_biologics_surface_score": {
            "genes_compared": int(len(bio)), "both_surface": int((bio.old_surface & bio.new_surface).sum()),
            "only_existing_open_targets_score": int((bio.old_surface & ~bio.new_surface).sum()),
            "only_new_surfy_cspa_call": int((~bio.old_surface & bio.new_surface).sum()),
            "neither": int((~bio.old_surface & ~bio.new_surface).sum()),
            "note": "descriptive; biologics.parquet is not modified and v3 does not use the new call"},
        "controls": controls,
        "controls_post_hoc_context": {
            "note": "post hoc, NOT the pre-registered criterion: ALB and APOA1 are plasma proteins, present in every tissue through blood, so "
                    "their GTEx tissue-specificity score in liver is negative; the layer does flag proteins that are really tissue-restricted",
            "alb_apoa1_liver_ts_in_the_gtex_table": {"ALB": -2.21, "APOA1": -0.95},
            "top_tissue_specificity_scores": top_enriched(cfg=cfg)},
    }
    if write:
        surf.to_parquet(PROCESSED / "surfaceome.parquet", index=False)
        genes.to_parquet(PROCESSED / "surface_genes.parquet", index=False)
        prot.to_parquet(PROCESSED / "normal_proteome.parquet", index=False)
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load(store=None) -> int:
    """Graph records of the two layers, written only at B13-M70 (the graph is frozen until then): one `surface_annotation` per gene with a surface call (surface or
    internal; genes with no information are not written) and one `normal_tissue_proteome` per gene with a GTEx proteome record."""
    from .graph import V4_BUILD_DATE, GraphStore, evidence_id
    store = store or GraphStore()
    today = V4_BUILD_DATE
    n = 0
    with store.batch():
        store.add_node("DATASET:SURFACE_SURFY_CSPA", "Dataset", "Curated surfaceome: SURFY (Bausch-Fluck 2018) and Cell Surface Protein Atlas (Bausch-Fluck 2015)")
        store.add_node("DATASET:GTEX_PROTEOME", "Dataset", "GTEx normal-tissue proteome, tissue-specificity scores in vital organs (Jiang 2020)")
        genes = pd.read_parquet(PROCESSED / "surface_genes.parquet")
        for r in genes[genes["surface_call"].isin(["surface", "internal"])].itertuples():
            node = store.resolve(r.gene)
            if not node or node["type"] != "Gene":
                continue
            rec = {"gene": r.gene, "accession": r.accession, "surface_call": r.surface_call, "basis": r.evidence, "surfy_label": None if pd.isna(r.surfy_label) else r.surfy_label,
                   "cspa_category": None if pd.isna(r.cspa_category) else r.cspa_category,
                   "limit": "SURFY and CSPA only; UniProt subcellular location is not used in the colitis atlas"}
            ev = store.add_evidence(evidence_id("surface_annotation", r.gene), "surface_annotation", "DATASET:SURFACE_SURFY_CSPA", today, **rec)
            store.add_claim(node["id"], "surface_annotated_as", "DATASET:SURFACE_SURFY_CSPA", ev)
            n += 1
        prot = pd.read_parquet(PROCESSED / "normal_proteome.parquet")
        for r in prot.itertuples():
            node = store.resolve(r.gene)
            if not node or node["type"] != "Gene":
                continue
            rec = {"gene": r.gene, "vital_organs_where_detected": int(r.vital_protein_detected), "highest_tissue_specificity_score": None if pd.isna(r.vital_protein_ts_max) else round(float(r.vital_protein_ts_max), 2),
                   "tissue_of_highest_specificity": None if pd.isna(r.vital_protein_ts_tissue) else r.vital_protein_ts_tissue, "tissue_enriched": bool(r.vital_protein_enriched),
                   "limit": "the colon is the organ of interest and is not counted as a vital organ; plasma proteins are not tissue-enriched in this table"}
            ev = store.add_evidence(evidence_id("normal_tissue_proteome", r.gene), "normal_tissue_proteome", "DATASET:GTEX_PROTEOME", today, **rec)
            store.add_claim(node["id"], "protein_in_normal_tissue", "DATASET:GTEX_PROTEOME", ev)
            n += 1
    return n


if __name__ == "__main__":
    s = run()
    print(json.dumps({k: s[k] for k in ("surfaceome", "normal_proteome", "agreement_with_biologics_surface_score", "controls")}, indent=1))
