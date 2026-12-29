"""omics-mcp: the biopsy omics of ulcerative colitis: differential expression in eight cohorts, the meta-analysis, replication, mucosal protein and the adjustment for cell mix.
(Called expression-mcp until 2026-12-28; the ccRCC atlas has the same server under the same name.)

Every record carries the evidence_id to cite. Values are those computed by ucatlas.expression (M2)."""
from __future__ import annotations

from functools import lru_cache

import pandas as pd

from ..graph import evidence_id
from ..paths import PROCESSED
from .common import AuditedServer, canonical_gene, clean, existing

mcp = AuditedServer("omics-mcp")
COHORT_TEXT = {"GSE193677": "MSCCR (Mount Sinai), RNA-seq, discovery", "GSE206285": "UNIFI (ustekinumab trial)",
               "GSE92415": "PURSUIT-SC (golimumab trial)", "GSE16879": "Leuven infliximab cohort",
               "GSE73661": "Leuven infliximab/vedolizumab cohort",
               "GSE109142": "PROTECT, paediatric rectum at diagnosis, RNA-seq",
               "GSE117993": "RISK, paediatric rectum at diagnosis, RNA-seq", "GSE165512": "adult colon, RNA-seq"}


@lru_cache(maxsize=1)
def _de() -> pd.DataFrame:
    return pd.read_parquet(PROCESSED / "de_results.parquet")


@lru_cache(maxsize=1)
def _meta() -> pd.DataFrame:
    return pd.read_parquet(PROCESSED / "meta.parquet").set_index("gene")


def _de_row(r) -> dict:
    return {"gene": r.gene, "cohort": r.cohort, "cohort_text": COHORT_TEXT[r.cohort], "contrast": r.contrast,
            "log2fc": round(r.log2fc, 4), "se": round(r.se, 4), "padj": float(f"{r.padj:.3g}"),
            "n_disease": int(r.n1), "n_control": int(r.n2),
            "evidence_id": existing(evidence_id("omics_de", r.cohort, r.contrast, r.gene))}


@mcp.tool()
def get_de_results(gene: str) -> list[dict]:
    """Differential expression of one gene in every cohort and contrast: MSCCR inflamed vs control, non-inflamed vs
    control and inflamed vs non-inflamed in the same patient (paired); UC vs healthy in UNIFI, PURSUIT, GSE16879,
    GSE73661, PROTECT, RISK and GSE165512. log2FC is disease minus control on each cohort's log2 scale (arrays compress fold changes)."""
    g = canonical_gene(gene)
    rows = _de()[_de()["gene"] == g]
    if rows.empty:
        return clean([{"gene": g, "message": "not measured in the cohorts"}])
    return clean([_de_row(r) for r in rows.itertuples()])


@mcp.tool()
def meta_analysis(gene: str) -> dict:
    """Random-effects meta-analysis (DerSimonian-Laird) of UC vs control across the eight cohorts: pooled log2FC, BH
    padj, heterogeneity I2, cohorts with a significant change up / down. Cite the returned evidence_id."""
    g = canonical_gene(gene)
    if g not in _meta().index:
        return clean({"gene": g, "message": "not in the meta-analysis"})
    r = _meta().loc[g]
    return clean({"gene": g, "log2fc": round(r.meta_log2fc, 4), "se": round(r.meta_se, 4),
                  "padj": float(f"{r.meta_padj:.3g}"), "i2": round(r.i2, 3), "cohorts": int(r.k),
                  "cohorts_significant_up": int(r.n_sig_up), "cohorts_significant_down": int(r.n_sig_down),
                  "evidence_id": existing(evidence_id("expression_meta", g))})


@mcp.tool()
def top_genes(direction: str = "up", n: int = 25, min_cohorts: int = 2) -> list[dict]:
    """Strongest meta-analysis changes (direction 'up' or 'down'), significant in the meta-analysis and in at least
    `min_cohorts` cohorts in the same direction."""
    direction = direction.strip().lower()
    if type(n) is not int or n < 1:
        raise ValueError("n must be a positive integer")
    if direction not in ("up", "down"):
        raise ValueError("invalid direction")
    if type(min_cohorts) is not int or not 1 <= min_cohorts <= len(COHORT_TEXT):
        raise ValueError("invalid cohort threshold")
    m = _meta().reset_index()
    m = m[m["meta_log2fc"] > 0] if direction == "up" else m[m["meta_log2fc"] < 0]
    col = "n_sig_up" if direction == "up" else "n_sig_down"
    m = m[(m["meta_padj"] < 0.05) & (m[col] >= min_cohorts)]
    m = m.nlargest(n, "meta_log2fc") if direction == "up" else m.nsmallest(n, "meta_log2fc")
    return [meta_analysis(g) for g in m["gene"]]


@mcp.tool()
def replication(gene: str) -> dict:
    """Is the change reproduced across the eight cohorts? Per cohort: direction, significance (padj < 0.05) and
    log2FC, with the evidence_id of each cohort's record."""
    g = canonical_gene(gene)
    d = _de()[(_de()["gene"] == g) & _de()["contrast"].isin(["inflamed_vs_control", "uc_vs_control"])]
    rows = [{"cohort": r.cohort, "cohort_text": COHORT_TEXT[r.cohort], "log2fc": round(r.log2fc, 4),
             "padj": float(f"{r.padj:.3g}"), "significant": bool(r.padj < 0.05),
             "evidence_id": existing(evidence_id("omics_de", r.cohort, r.contrast, g))} for r in d.itertuples()]
    return clean({"gene": g, "cohorts": rows, "significant_up": sum(r["significant"] and r["log2fc"] > 0 for r in rows),
                  "significant_down": sum(r["significant"] and r["log2fc"] < 0 for r in rows)})


def _rec(ev_type: str, gene: str) -> dict | None:
    from .common import store as _store
    eid = evidence_id(ev_type, gene)
    r = _store().get_evidence([eid])
    if not r:
        return None
    return clean({**{k: v for k, v in r[0].items() if k not in ("source", "date", "type")}, "evidence_id": eid})


@mcp.tool()
def protein_level(gene: str) -> dict:
    """Protein-level replication in UC colon mucosa (Schniers et al. 2019, label-free proteomics, inflamed mucosa of
    untreated UC at diagnosis vs healthy controls; independent patients): log2 UC/healthy protein ratio, p and BH
    padj, the authors' significance call, and whether the gene's meta-analysis RNA change replicates at protein level
    (same sign, padj < 0.05). Cite the evidence_id. Not measured is not evidence against the gene."""
    g = canonical_gene(gene)
    return _rec("proteomics_de", g) or clean({"gene": g, "message": "protein not quantified in the proteomics study"})


@mcp.tool()
def adjusted_change(gene: str) -> dict:
    """MSCCR inflamed vs control change re-estimated on biopsies with colon segment, age and sex as covariates
    (standard errors clustered by patient): adjusted log2FC and padj, the unadjusted log2FC, and whether the change
    holds (same sign, at least half the size, padj < 0.05). Cite the evidence_id."""
    g = canonical_gene(gene)
    return _rec("expression_adjusted", g) or clean({"gene": g, "message": "no adjusted estimate (not significant in the meta-analysis)"})


@mcp.tool()
def normal_tissue_protein(gene: str) -> dict:
    """Protein in vital normal organs (GTEx proteome, Jiang et al. 2020): in how many vital organs the protein is detected,
    the organ where its tissue-specificity score is highest and that score, and whether it is enriched there (an on-target,
    off-colon safety concern). The colon is the organ of interest and is not counted as a vital organ; plasma proteins are
    not tissue-enriched in this table. Absence from this proteome is not proof of absence (detection limit). Cite the
    evidence_id."""
    g = canonical_gene(gene)
    return _rec("normal_tissue_proteome", g) or clean({"gene": g, "message": "not detected in the GTEx normal-tissue proteome"})


if __name__ == "__main__":
    mcp.run()

