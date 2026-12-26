"""cell-mcp: which cell makes each gene in ulcerative colitis mucosa (four single-cell datasets) and, from M12, how
much of a bulk change is explained by cell composition. Every record carries the evidence_id to cite."""
from __future__ import annotations

from functools import lru_cache

import pandas as pd
from mcp.server.fastmcp import FastMCP

from ..graph import evidence_id
from ..paths import PROCESSED
from .common import canonical_gene, clean, store

mcp = FastMCP("cell-mcp")


def _record(ev_type: str, gene: str) -> dict | None:
    eid = evidence_id(ev_type, gene)
    rec = store().get_evidence([eid])
    if not rec:
        return None
    out = {k: v for k, v in rec[0].items() if k not in ("source", "date", "type")}
    return clean({**out, "evidence_id": eid})


@mcp.tool()
def celltype_expression(gene: str) -> dict:
    """Which cell types make a gene's transcripts in UC colon. Smillie 2019 (SCP259; 51 clusters, inflamed,
    non-inflamed and healthy mucosa; no neutrophils captured): top clusters by share of the gene's transcripts and
    % of cells expressing; dominant lineage in inflamed mucosa and its replication across the three other atlases
    (Garrido-Trigo 2023, Gubatan 2026, and GSE282122 = the anti-TNF atlas of Thomas 2024, typed into lineages here):
    the dominant lineage in each, how many agree, replicated = at least 2 of 3. Gubatan 2026 (SCP3755; inflamed and
    uninflamed UC, includes five neutrophil states): share of transcripts made by neutrophils and the top cell states.
    GSE282122 has no neutrophil cluster. Shares compare cell types, not tissue abundance (dissociation protocols enrich
    some fractions)."""
    g = canonical_gene(gene)
    return _record("sc_summary", g) or clean({"gene": g, "message": "not measured in the single-cell datasets"})


@lru_cache(maxsize=1)
def _neu() -> pd.DataFrame:
    s = pd.read_parquet(PROCESSED / "sc3_celltype_share.parquet")
    s = s[(s["health"] == "inflamed")]
    return s.groupby("gene").apply(lambda d: d.loc[d["compartment"] == "Neutrophil", "share"].sum()).rename("neutrophil_share")


@mcp.tool()
def neutrophil_genes(genes: list[str]) -> list[dict]:
    """For a list of genes: the share of each gene's transcripts made by neutrophils in inflamed UC mucosa
    (Gubatan 2026). A high share means a bulk increase may simply reflect neutrophil influx. Cite the gene's
    sc_summary evidence_id."""
    n = _neu()
    out = []
    for gene in genes:
        g = canonical_gene(gene)
        out.append({"gene": g, "neutrophil_share": round(float(n[g]), 3) if g in n.index else None,
                    "evidence_id": evidence_id("sc_summary", g) if _record("sc_summary", g) else None})
    return clean(out)


@mcp.tool()
def composition_effect(gene: str) -> dict:
    """M12: does the bulk change survive adjustment for cell composition (neutrophil, myeloid, plasma, T cell,
    epithelial, stromal proportions estimated from the biopsies)? Returns the unadjusted and adjusted log2FC of
    inflamed UC vs control in the discovery cohort, and the verdict ('intrinsic' when the adjusted change stays
    significant in the same direction, 'composition' when it does not)."""
    g = canonical_gene(gene)
    return _record("composition_effect", g) or clean({"gene": g, "message": "composition effect not computed for this gene"})


@mcp.tool()
def spatial_context(gene: str) -> dict:
    """In-situ view of a gene in UC and healthy colon, from two platforms (cite each record's evidence_id).
    xenium: Xenium 5K sections (GSE312420 and GSE339323; single cells): share of the gene's transcripts per cell
    lineage by state, and lineages enriched among the 10 nearest neighbours of expressing cells (permutation p < 0.05,
    enrichment > 1.2); sections with few typed cells are left out and named. Many candidates are not on the panel.
    visium: Visium whole transcriptome (GSE189184; 55 um spots of several cells; 7 UC inflamed, 2 healthy sections):
    the lineage whose marker score co-varies most with the gene across spots (median Spearman rho over UC sections,
    and in how many sections it ranks first), and the UC vs healthy ratio of mean CPM. Spot co-variation is weaker
    evidence of the producing cell than single-cell data; absence of enrichment is not evidence of absence.
    visium_cells: the same Visium spots deconvolved into 12 cell groups with single-cell profiles (NNLS; candidate
    genes are never deconvolution markers): the cell group that explains the gene's spot expression in situ (share of
    the in-situ signal), the composition-corrected source, and cell groups enriched around the gene's top-decile spots
    (ring of 6 neighbouring spots, permutation test, BH). This resolves the cell type, not only the compartment.
    cosmx: CosMx single cells (GSE312415, two slides of inflamed UC rectum, 6K and 1K panels): lineage shares of the
    gene's transcripts, enriched neighbours, and whether the gene is detected above background (its best lineage
    expresses it in >= 2x the cells of the median other lineage). Most candidates are at background on CosMx; say so
    rather than reading lineage shares of a background-level gene."""
    g = canonical_gene(gene)
    out = {"gene": g, "xenium": _record("spatial_summary", g) or {"message": "not on the Xenium 5K panel or too few counts"},
           "visium": _record("spatial_visium", g) or {"message": "not analysed in Visium (not a top candidate) or expressed in < 20 spots"},
           "visium_cells": _record("spatial_visium_cell", g) or {"message": "not deconvolved (not a top candidate or expressed in < 20 spots)"},
           "cosmx": _record("spatial_cosmx", g) or {"message": "not on the CosMx panels or not analysed"}}
    return clean(out)


@mcp.tool()
def discovery_profile(gene: str) -> dict:
    """M13 discovery screen record of a gene up in UC: composition verdict and retained share, dominant lineage,
    neutrophil share, UC papers in Europe PMC, clinical drug, tractability, highest vital-organ RNA (HPA) and status
    ('first-in-class opportunity' when it passes every filter)."""
    g = canonical_gene(gene)
    return _record("discovery_profile", g) or clean({"gene": g, "message": "not in the discovery pool (not up in UC)"})


@mcp.tool()
def novel_targets(n: int = 20) -> list[dict]:
    """The first-in-class opportunities of the discovery screen, strongest meta-analysis increase first."""
    d = pd.read_parquet(PROCESSED / "discovery.parquet")
    d = d[d["status"] == "first-in-class opportunity"].sort_values("meta_log2fc", ascending=False).head(n)
    return [r for g in d["gene"] if (r := _record("discovery_profile", g))]


@mcp.tool()
def structure_pockets(gene: str) -> dict:
    """AlphaFold model quality and the best cavities of the predicted monomer of a gene's protein: model version, mean
    pLDDT, fraction of confident residues, number of cavities and, for the three best, volume, depth, mean pLDDT of the
    lining residues and a pocket score in [0, 1]; plus how well the detected cavities cover the experimental ligand-contact
    residues of PDBe-KB (ligand_site_recall). Only the candidates and ten UC small-molecule targets used as controls have a
    record (87 proteins). A pocket is the shape of a predicted monomer: it is not a binding prediction, a degron or a drug.
    Cite the evidence_id."""
    g = canonical_gene(gene)
    return _record("protein_structure", g) or clean({"gene": g, "message": "no structural analysis for this gene (only candidates and control targets were modelled)"})


if __name__ == "__main__":
    mcp.run()
