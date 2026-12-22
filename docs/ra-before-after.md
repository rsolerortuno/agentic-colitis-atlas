# Rheumatoid Arthritis Atlas · Before vs After Comparison (Block 7 vs Block 8)

This document compares the preserved Block 7 RA example (`examples/rheumatoid_arthritis/`, commit `a0e0f1d7e015a5ff972d74081a90dfaeae635b46`) against the isolated Block 8 Universal Atlas Core technical draft preview (`examples/rheumatoid_arthritis_v2/`, branch `feat/universal-atlas-core`).

> **Governance note:** `examples/rheumatoid_arthritis_v2/config.yaml` is intentionally unapproved (`approved: false`, `redistributable: false`) and built with `--draft-preview`. The historical Block 7 example in `examples/rheumatoid_arthritis/` was preserved untouched.

## 1. Quantitative Comparison

| Metric | RA Block 7 (`examples/rheumatoid_arthritis/`) | RA Block 8 (`examples/rheumatoid_arthritis_v2/`) | Explanation of Difference |
|---|---:|---:|---|
| **Config schema & build mode** | `1.0` (`approved: true` demo) | `2.0` (`draft_preview`, `approved: false`) | New v2 config awaits human approval bound to SHA-256 `4e0cbb56...`. |
| **Bulk cohorts & samples** | `3` cohorts (`GSE55235`, `GSE55457`, `GSE77298`), `66` samples (`39` RA / `27` control) | `3` cohorts (`GSE55235`, `GSE55457`, `GSE77298`), `66` samples (`39` RA / `27` control) | Same public synovial GEO cohorts; Block 8 adds duplicate-GSM audit (`0` duplicates) and documents shared `PMID 24690414` multicenter affiliation between `GSE55235` (Charite) and `GSE55457` (Jena). |
| **Gene universe & HGNC filter** | Unfiltered microarray probes (pseudogenes, IG segments, miRNAs, `LOC*` entered top lists) | `21,723` measured → `19,509` HGNC resolved → **`17,198` protein-coding** (`2,311` non-coding excluded, `4` ambiguous, `31` mapped collisions) | Eliminates non-protein-coding noise from target nominations while retaining full audit denominators in `coverage.json`. |
| **Active scientific layers (real data)** | `3` (`bulk_expression`, `open_targets`, `uniprot`) | **`7`** (`bulk_expression`, `open_targets`, `pathways`, `safety`, `uniprot`, `string_network`, `alphafold_structures`) | Added Reactome CC0 ORA pathways, Open Targets SM/AB/PROTAC tractability + gnomAD LOEUF safety + split Clinical/Repurposing drugs, STRING v12.0 network, and AlphaFold DB 3D structures. |
| **Knowledge graph scale (`kg.sqlite`)** | Minimal 3-layer graph | `2,952` nodes · `10,453` evidence records · `10,453` claims (`0` Verifier errors) | Multi-layer evidence includes `6,632` `omics_de`, `2,518` `expression_meta`, `746` `open_targets_drug`, `207` `open_targets_association`, `100` `analysis_ranking`, `78` `open_targets_tract`, `78` `target_safety`, `34` `uniprot_entry`, `30` `pathway_enrichment`, `18` `string_interaction`, `8` `protein_structure`, `3` `cohort_metadata`, `1` `analysis_decision`. |
| **Ranking profiles** | `4` (`target`, `novel`, `repurposing`, `biomarker`) | `4` (`target`, `novel`, `repurposing`, `biomarker`) | Added 1,000-draw Dirichlet weight sensitivity (`90%` central rank interval, `p_top10`, `p_top25`) and component heatmap + CSV export. |
| **Decision slots filled vs unique entities** | `16/16` slots filled · `16` unique genes · `0` abstentions (`0.0%`) | **`12/16` slots filled · `12` unique protein-coding genes · `4` explicit abstentions (`25.0%`)** | Stricter HGNC protein-coding filter + separated other-indication repurposing filter + biomarker threshold (`min_score >= 0.70`, `|log2FC| >= 2.0`, `min_cohorts_sig >= 3`) produce honest abstentions rather than forcing low-evidence picks. |
| **Report HTML tabs & size** | `7` tabs · `687,676` bytes | **`17` active tabs** · `7,456,441` bytes (single-file offline with embedded Plotly/Cytoscape/3Dmol/8 PDBs) + split static `site/` | Matches the UC/ccRCC multi-tab architecture (`Overview`, `First-in-class`, `Known`, `Repurposing`, `Clinical`, `Biomarkers`, `Decision`, `Data Coverage`, `Cohorts`, `Expression`, `Rankings`, `Validation`, `Pathways`, `Network`, `Proteins 3D`, `Methods`, `Provenance`). |
| **Offline browser behavior (`offline=True`)** | **BROKEN:** `0` plots rendered (`1` failed CDN request to `cdn.plot.ly`, `1` console error) | **100 % OFFLINE:** `9` Plotly plots + Cytoscape + 3Dmol rendered, `0` external requests, `0` console errors, `0` broken links (`532` links / `337` unique targets) | All JavaScript libraries and PDB models bundled locally; verified via both `file://` and local HTTP split site across 4 viewports. |

## 2. Decision Lists Before vs After

| Profile (0..4 slots) | RA Block 7 (`a0e0f1d`, unfiltered) | RA Block 8 (`ra_synovium` v2, HGNC protein-coding + split drug rules) |
|---|---|---|
| **Target (`target`)** | `CXCL13`, `RASGRP1`, `CD2`, `IGKC` (4/4; included IG constant segment `IGKC`) | `CXCL13`, `RASGRP1`, `CD2`, `JCHAIN` (4/4; all HGNC protein-coding) |
| **Novel (`novel`)** | `IGLL3P` (pseudogene), `CYAT1` (unmatched), `IGLV1-44` (IG gene), `IGLC1` (IG gene) (4/4) | `LRRC15`, `SLAMF8`, `SDC1`, `AIM2` (4/4; canonical protein-coding synovial/immune genes) |
| **Repurposing (`repurposing`)** | `MS4A1`, `CXCL10`, `TNFSF11`, `MMP13` (4/4; mixed RA clinical drugs like rituximab/`MS4A1`) | `ADH1B`, `TNFRSF17`, `SLAMF7` + **1 explicit abstention** (3/4; strictly requires drugs from OTHER indications, excluding RA index clinical drugs) |
| **Biomarker (`biomarker`)** | `GUSBP11` (pseudogene), `JCHAIN`, `LOC102725526` (unmatched), `MIR8071-2` (miRNA) (4/4) | `CXCL10` + **3 explicit abstentions** (1/4; remaining candidates below `min_score >= 0.70`, `|log2FC| >= 2.00`, `min_cohorts_sig >= 3`) |

## 3. Uncertainty, Traceability & Ask the Atlas Consistency

- **Weight sensitivity (`Validation` tab):** 1,000 reproducible Dirichlet(20*w) draws (seed=42) report median rank, 90% central rank interval (`q05`–`q95`), and `p_top10`/`p_top25` for all top-25 candidates across all 4 profiles, with score-sum reconciliation verified within `1e-6`.
- **Ask the Atlas consistency check:** Installed `examples/rheumatoid_arthritis_v2/package` into an isolated temporary `ATLAS_HOME`; verified `atlas validate` (`VALID`, `0` errors, `0` warnings), `ask_atlas` & MCP `explore_gene("ra_synovium", "CXCL13")` returning identical `log2FC 5.64`, `version=2026.12.22-core-draft`, `redistributable=False`, and exact `EV:...` IDs matching `report.html`.

## 4. Scientific Limitations & Missing Modalities

- **Cohort dependence:** `GSE55235` and `GSE55457` share `PMID 24690414` (multicenter study, distinct recruitment centers and `0` shared GSM accessions); they are not completely independent publications.
- **Missing multi-omic modalities in RA v2:** Single-cell (`sc_summary`: AMP-RA `syn52297840` blocked by Synapse DUA), spatial (`spatial_summary`), proteomics (`proteomics_de`), causal genetics (`mr_results`), and therapy response (`treatment_response`) are explicitly absent in RA v2 and transparently documented in the **Data Coverage** tab.
- **No cross-disease equivalence:** Reaching structural/analytical parity on shared core layers does not imply scientific equivalence with ulcerative colitis (which integrates 8 bulk cohorts, 4 scRNA atlases, spatial Visium/Xenium/CosMx, proteomics, MR, and 3 clinical therapy cohorts).
- **Computational predictions:** AlphaFold models are predicted monomers (`pLDDT` is local coordinate confidence, not efficacy or druggability); Reactome ORA shows statistical enrichment, not causal pathway activation; absence of safety liabilities is not proof of clinical safety.
