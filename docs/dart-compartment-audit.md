# DART Cell-Type Compartment Fidelity Audit (`runs/2026-11-28`)

**Scope & integrity:** Read-only audit of the 3 compartment discrepancies flagged by `src/ucatlas/dart_celltype.py` (`evals/dart_celltype.json`, `10/13 = 76.9%` automated lexical concordance) in `runs/2026-11-28/findings.json`. **No files inside `runs/2026-11-28/` were modified.**

## Executive Summary

Automated compartment auditing flagged 3 of 13 target rationales that mention a cellular compartment (`CXCL1`, `CHI3L1`, `SELP`). Manual inspection against the frozen single-cell (`EV:sc_summary`, `EV:sc_replication_4atlas`), composition (`EV:composition_effect`), and spatial (`EV:spatial_summary`) evidence records reveals **zero major biological errors** in the archived run, and distinguishes three distinct root causes:

| Gene | List | Automated DART flag | Root cause category | Substantive biological accuracy | Recommended action for next human-reviewed run |
|---|---|---|---|---|---|
| **CXCL1** | `known` | Mentioned `myeloid` (`neutrophil`) vs Smillie `stromal` (`58.4%`) | **Genuine dual-compartment nuance omitted** | Partially incomplete (describes fibroblast -> neutrophil axis, omits neutrophil self-expression in Gubatan 2026) | Clarify dual source: stromal/inflammatory fibroblasts in non-neutrophil atlases (`57.6–70.1%`) + myeloid/neutrophils (`60.3%` / `50.9%`) in Gubatan 2026 |
| **CHI3L1** | `known` | Mentioned `epithelial` vs Smillie `stromal` (`94.1%`) | **Lexical false positive** (`epithelium` refers to knockout-mouse safety risk, not expression source) | Accurate (text already states *"fibroblasts make it in Smillie 2019, neutrophils make a large share in Gubatan 2026"*) | Optional clarity polish: explicitly cite *"stromal/inflammatory fibroblasts (94.1% in Smillie 2019)"* and separate safety-target organ wording |
| **SELP** | `repurposing` | Mentioned `endothelial` vs folded 5-lineage `stromal` (`85.8%`) | **Coarse-vs-fine taxonomy mismatch** (5-lineage fold merges endothelium into `stromal`) | **100 % accurate** (`Post-capillary Venules 81.0%`, `ACKR1 endothelial 57.2%`, Xenium `endothelial 83.3%`) | Keep `endothelial` attribution; optionally parenthesize *(classified under stromal in the 5-lineage fold)* |

**Adjusted substantive compartment fidelity after inspection:** **12/13 (92.3 %)** strictly complete, or **13/13 (100 %)** with zero contradicted cellular attributions (1 omission of neutrophil self-expression for `CXCL1`). This illustrates why deterministic/lexical audits are valuable triage tools that still require human biological adjudication.

---

## Detailed Gene-by-Gene Audit

### 1. `CXCL1` (`known` list)

- **Archived rationale excerpt (`runs/2026-11-28/findings.json`):**
  > *"Cell and tissue: in Gubatan 2026 single cells inflammatory fibroblasts send it to CXCR2 on neutrophils and to ACKR1 on endothelium, and UniProt records its chemotactic activity for neutrophils; most of its bulk rise is explained by cell proportions, so blocking it would act on neutrophil recruitment rather than on a change of the tissue."*
- **Frozen graph evidence:**
  - `EV:sc_summary:b36f0e2e423a` (Smillie 2019 + Gubatan 2026): `dominant_lineage = "stromal"` (`58.4%`; Inflammatory Fibroblasts `36.8%`, `74.5%` expressing); in Gubatan 2026 (which captures neutrophils), `lineage_gubatan2026 = "myeloid"`, `neutrophil_share_inflamed = 50.9%` (`Neutrophil OSM 16.8%`, `Enterocytes 14.6%`, `Neutrophil 12.6%`).
  - `EV:sc_replication_4atlas:b36f0e2e423a`: `stromal` in Smillie (`58.4%`), Garrido-Trigo (`70.1%`), and GSE282122 (`57.6%`); `myeloid` in Gubatan (`60.3%`).
  - `EV:composition_effect:b36f0e2e423a`: `unadjusted_log2fc = 2.4694`, `adjusted_log2fc = 0.3314`, `retained_fraction = 13.4%` (`partly_composition`).
- **Biological explanation:** The three droplet single-cell atlases that lose neutrophils during standard filtering attribute `CXCL1` predominantly to inflammatory fibroblasts (`stromal`, `57.6–70.1%`). In Gubatan 2026, which preserves neutrophils, myeloid/neutrophil transcripts account for `60.3%` (`50.9%` neutrophils alone). The archived rationale mentions fibroblast-to-neutrophil signalling (`CXCL1 -> CXCR2`) and composition dependence (`13.4%` retained), so the naive lexical matcher picked up `"neutrophil"` while missing `"inflammatory fibroblasts"` as stromal—and the prose itself did not note that neutrophils also produce half of the `CXCL1` transcripts in Gubatan 2026.
- **Proposed revision for future human-reviewed run:**
  > *"Cell and tissue: CXCL1 has a dual cellular source—inflammatory fibroblasts dominate in the three non-neutrophil single-cell atlases (58.4% stromal in Smillie 2019, 70.1% in Garrido-Trigo 2023, 57.6% in GSE282122), whereas neutrophils/myeloid cells account for 60.3% myeloid (50.9% neutrophil) RNA in Gubatan 2026 (`EV:sc_summary:b36f0e2e423a`, `EV:sc_replication_4atlas:b36f0e2e423a`). Only 13.4% of its bulk log2FC survives composition adjustment (`EV:composition_effect:b36f0e2e423a`), consistent with inflammatory fibroblast and infiltrating neutrophil recruitment."*

---

### 2. `CHI3L1` (`known` list)

- **Archived rationale excerpt (`runs/2026-11-28/findings.json`):**
  > *"Cell and tissue: fibroblasts make it in Smillie 2019, but neutrophils make a large share in Gubatan 2026, and part of the rise survives adjustment (adjusted log2FC 1.3967). Function: an anti-CHI3L1 antibody reduced DSS colitis, but knockout mice develop more severe colitis, so blocking it could harm the epithelium. ... First experiment: a blocking antibody on inflamed UC fibroblasts and on epithelial organoids in parallel, to see benefit and harm in one test."*
- **Frozen graph evidence:**
  - `EV:sc_summary:b3f7b3e784f8`: `dominant_lineage = "stromal"` (`94.1%`; Inflammatory Fibroblasts `65.2%`, `80.4%` expressing); in Gubatan 2026 `neutrophil_share_inflamed = 46.6%` (`Inflammatory fibroblast 28.9%`, `Neutrophil 16.3%`, `Neutrophil CXCR4 11.4%`).
  - `EV:sc_replication_4atlas:b3f7b3e784f8`: `stromal` in Smillie (`94.1%`), Garrido-Trigo (`99.5%`), and GSE282122 (`94.5%`); `myeloid` in Gubatan (`51.0%`).
  - `EV:composition_effect:b3f7b3e784f8`: `unadjusted_log2fc = 3.8187`, `adjusted_log2fc = 1.3967`, `retained_fraction = 36.6%` (`partly_composition`).
- **Biological explanation:** **Not a biological error.** The rationale accurately identifies fibroblasts (`Smillie 2019`) and neutrophils (`Gubatan 2026`) as the cellular sources of `CHI3L1`. The DART lexical script flagged `"epithelium"` / `"epithelial"` because the safety caution discusses potential harm to the **epithelium** upon knockout and proposes testing toxicity in **epithelial organoids**.
- **Proposed revision for future human-reviewed run (optional clarity polish):**
  > *"Cell and tissue: stromal inflammatory fibroblasts account for 94.1% of CHI3L1 transcripts in Smillie 2019 (99.5% in Garrido-Trigo 2023, 94.5% in GSE282122), while neutrophils contribute 46.6% (51.0% myeloid) in Gubatan 2026 (`EV:sc_summary:b3f7b3e784f8`, `EV:sc_replication_4atlas:b3f7b3e784f8`); 36.6% of bulk log2FC survives composition adjustment (`EV:composition_effect:b3f7b3e784f8`). Safety caveat: Chi3l1 knockout worsens murine colitis, raising risk of collateral epithelial injury."*

---

### 3. `SELP` (`repurposing` list)

- **Archived rationale excerpt (`runs/2026-11-28/findings.json`):**
  > *"Cell: endothelium sends it to SELPLG on neutrophils, and UniProt describes it as the receptor that binds activated endothelium or platelets to leukocytes."*
- **Frozen graph evidence:**
  - `EV:sc_summary:aa9a1b387402`: top cluster is **`Post-capillary Venules` (`81.0%`, compartment `stromal`, `53.1%` expressing)**; in Gubatan 2026 top cluster is **`ACKR1 endothelial` (`57.2%`, group `Endothelial`)**; folded `dominant_lineage = "stromal"` (`85.8%`).
  - `EV:sc_replication_4atlas:aa9a1b387402`: `stromal` across all 4 atlases (`Smillie 85.8%`, `Garrido-Trigo 99.0%`, `Gubatan 66.7%`, `GSE282122 93.4%`), where the 5-lineage fold explicitly groups *"stromal (with endothelium)"*.
  - `EV:spatial_summary:aa9a1b387402` (Xenium 5K): **`endothelial` accounts for `83.3%`** of `SELP` transcripts in inflamed mucosa (`85.8%` healthy, `85.5%` non-inflamed), with `4.35x` endothelial neighbour enrichment (`padj = 0.00627`).
- **Biological explanation:** **Taxonomy granularity difference only; the rationale is 100 % biologically accurate.** `SELP` (P-selectin) is canonical vascular endothelium (`Post-capillary Venules` / `ACKR1 endothelial`), which the 5-lineage replication fold aggregates into `stromal`.
- **Proposed revision for future human-reviewed run (optional precision polish):**
  > *"Cell: vascular endothelium (post-capillary venules, 81.0% in Smillie 2019; ACKR1 endothelial, 57.2% in Gubatan 2026; 83.3% endothelial in Xenium 5K spatial sections; grouped under the broad stromal lineage across all 4 single-cell atlases) presents SELP to SELPLG on neutrophils (`EV:sc_summary:aa9a1b387402`, `EV:sc_replication_4atlas:aa9a1b387402`, `EV:spatial_summary:aa9a1b387402`)."*
