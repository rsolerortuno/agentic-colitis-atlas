# Evidence Source Dates (`M19`)

## 1. Motivation & Separation of Dates

In schema v1 (`data/graph/kg.sqlite`), the `evidence.date` column stored the graph build date (`2026-11-14` to `2026-11-28`), not the scientific date when the underlying cohort, GWAS, trial, release, or paper became available. Without real scientific dates (`source_date`), a temporal holdout (`M20`) cannot freeze inputs at a historical cutoff without leaking post-cutoff data.

Schema v2 (`GraphStore.SCHEMA_VERSION = 2`) separates:
- `built_at TEXT`: when the record was constructed into the local graph (migrated from legacy `date`; `date` is retained in sync as an alias during transition so existing MCP servers and `GraphStore.get_evidence()` keep working unchanged).
- `source_date TEXT NULL`: ISO-8601 date (`YYYY-MM-DD`) representing when the scientific source became publicly available (or `NULL` if genuinely unknown).
- `source_date_kind TEXT NULL`: closed enum from:
  - `publication_year` — journal publication date/year of the cited paper or atlas (normalized to `YYYY-01-01` when only year is recorded, or exact publication date when recorded in metadata).
  - `geo_submission` — exact `!Series_submission_date` parsed from the local GEO series matrix header.
  - `geo_last_update` — `!Series_last_update_date` (when submission date is absent).
  - `gwas_year` — publication year of the underlying GWAS / QTL study (for multi-source MR, the most recent input study date).
  - `release_version` — release date of a curated knowledgebase snapshot (e.g., Open Targets `26.09` → `2026-09-01`, STRING v12.0, UniProt, MGI, AlphaFold DB, gnomAD v4.1).
  - `trial_start` — earliest clinical trial `studyStartDate` when dating clinical trial records directly.
  - `trial_first_posted` — ClinicalTrials.gov first-posted date when `trial_start` is unavailable.
  - `unknown` — no verifiable scientific date in local metadata (`source_date` MUST be `NULL`).

## 2. Pre-Specified Rules by Evidence Type (Fixed Before Measurement)

**Strict inheritance rule for derived evidence:** Any derived layer (`expression_meta`, `composition_effect`, `treatment_response`, `response_pathway`, `discovery_profile`, `rank_context`, `analysis_ranking`, `pathway_activity`, `tf_activity`, `sc_replication_4atlas`, `mr_sensitivity`, `cell_communication`) inherits the **most recent (maximum)** `source_date` across the specific inputs that generated that record — **never** the oldest. A ranking or meta-analysis cannot be older than the newest dataset it consumes.

| Evidence `type` | Date Source Rule | `source_date_kind` | Notes / Caveats |
|---|---|---|---|
| `omics_de` | Exact `!Series_submission_date` parsed from `data/raw/<cohort>/<cohort>_series_matrix.txt.gz` (`GSE16879`: `2009-06-29`, `GSE73661`: `2015-10-01`, `GSE92415`: `2016-12-14`, `GSE109142`: `2018-01-12`, `GSE117993`: `2018-08-01`, `GSE165512`: `2021-01-26`, `GSE193677`: `2022-01-13`, `GSE206285`: `2022-06-16`) | `geo_submission` | Primary bulk DE layer feeding rankings. |
| `disease_activity` | Same GEO `!Series_submission_date` of `props.cohort` (`GSE193677`: `2022-01-13`, `GSE73661`: `2015-10-01`) | `geo_submission` | Cohort-specific. |
| `expression_adjusted` | GEO `!Series_submission_date` of `GSE193677` (`2022-01-13`) | `geo_submission` | MSCCR covariate-adjusted model. |
| `expression_meta` | Inherited **maximum** `geo_submission` date across the cohorts actually measuring that gene in `omics_de` (if `cohorts` spans up to `GSE206285`, inherits `2022-06-16`; if a gene is only in older cohorts, inherits the newest of those cohorts) | `geo_submission` | Derived per gene; never older than newest input cohort. |
| `composition_effect` | Inherited **maximum** of `GSE193677` (`2022-01-13`) and Gubatan 2026 marker atlas `SCP3755` (`2026-01-01`) → `2026-01-01` | `publication_year` | Uses Gubatan 2026 neutrophil lineage markers on MSCCR. |
| `treatment_response` | Inherited **maximum** `geo_submission` across the cohorts present in `props.arms` (`GSE206285` ustekinumab/UNIFI placebo `2022-06-16`, `GSE92415` golimumab/PURSUIT `2016-12-14`, `GSE16879` infliximab `2009-06-29`, `GSE73661` vedolizumab `2015-10-01`, `GSE23597` ACT1 `2010-08-12`, `GSE72819` EUCALYPTUS `2015-09-09`, `GSE109142` PROTECT `2018-01-12`) | `geo_submission` | Derived per gene from arms actually present. |
| `response_pathway` | Inherited **maximum** `geo_submission` across `props.arms` | `geo_submission` | Derived from treatment response cohorts. |
| `pathway_activity`, `tf_activity` | Inherited **maximum** `geo_submission` across `props.per_cohort` (up to `2022-06-16`) | `geo_submission` | Derived across eight bulk cohorts. |
| `sc_summary`, `sc_atlas` | Smillie et al. 2019 (`SCP259`) vs Gubatan et al. 2026 (`SCP3755`): records incorporating Gubatan 2026 neutrophil fields inherit `2026-01-01`; records derived solely from Smillie 2019 use `2019-07-25` | `publication_year` | Inherited max when `top_clusters_inflamed_with_neutrophils` / `neutrophil_share_inflamed` is populated. |
| `sc_lineage_gse282122`, `antitnf_singlecell` | GEO `!Series_submission_date` of `GSE282122` (`2024-11-17`; Thomas et al. 2024 *Nat Immunol*) | `geo_submission` | Anti-TNF single-cell atlas. |
| `sc_replication_4atlas` | Inherited **maximum** across Smillie 2019, Garrido-Trigo 2023, GSE282122 (`2024-11-17`), and Gubatan 2026 (`2026-01-01`) for atlases measuring the gene | `publication_year` | Derived across up to four scRNA atlases. |
| `cell_communication` | Gubatan et al. 2026 (`SCP3755`) single-cell atlas (`2026-01-01`) | `publication_year` | Derived on Gubatan 2026. |
| `proteomics_de` | Schniers et al. 2019 (*Clin Proteomics* 16:4, `2019-01-01`) | `publication_year` | Independent mucosal proteomics study. |
| `spatial_summary` | Max GEO submission across `GSE312420` (`2025-12-03`) and `GSE339323` (`2025-12-03` / 2025 Xenium Prime) | `geo_submission` | Xenium 5K sections. |
| `spatial_visium`, `spatial_visium_cell` | `GSE189184` Visium (`2022-01-01`; `spatial_visium_cell` inherits `2026-01-01` from Gubatan 2026 deconvolution profiles) | `publication_year` | Deconvolution uses SCP3755 markers. |
| `spatial_cosmx` | `GSE312415` CosMx (`2025-12-01`; inherits `2026-01-01` where reference typing uses SCP3755) | `publication_year` | CosMx 6K/1K panels. |
| `mendelian_randomization` | UKB-PPP pQTL (Sun et al. 2023 via Open Targets 26.09) on de Lange 2017 UC GWAS + FinnGen R12 (2024) + Liu 2023 → max input GWAS/QTL year (`2024-01-01` when FinnGen R12 present, else `2023-01-01`) | `gwas_year` | Primary MR exposure/outcome publication year. |
| `mendelian_randomization_gut` | GTEx v10 (2024) / CEDAR (2018) / IBDverse (2024) eQTL on de Lange 2017 + FinnGen R12 (2024) + Liu 2023 → `2024-01-01` | `gwas_year` | Multi-source gut eQTL MR. |
| `mr_sensitivity` | Inherited from corresponding `mendelian_randomization*` layer (`2024-01-01`) | `gwas_year` | MR sensitivity diagnostics. |
| `genetic_target` | Lyu et al. 2025 UC meta-analysis (`2025-09-23`) + AlphaGenome (2025/2026) → `2026-01-01` | `release_version` | Non-commercial AlphaGenome predictions on 2025 GWAS. |
| `open_targets_association`, `open_targets_drug`, `open_targets_tractability`, `clinical_indications`, `pathway_membership` | Open Targets Platform `26.09` snapshot (`2026-09-01`) | `release_version` | Snapshot without built-in historical time-travel; explicitly non-freezable in M20 primary ablation. |
| `target_safety`, `mendelian_disease` | Open Targets `26.09` + gnomAD v4.1 + UniProt → `2026-09-01` | `release_version` | Snapshot release date. |
| `uniprot_entry` | UniProtKB/Swiss-Prot release queried at graph build (`2026-11-01`) | `release_version` | Snapshot release date. |
| `string_interaction` | STRING v12.0 (`2023-07-26`) | `release_version` | STRING v12.0 release date. |
| `protein_structure` | AlphaFold DB v4/v6 release (`2024-01-01` / snapshot `2026-11-01` with PDBe-KB) → `2026-11-01` | `release_version` | AlphaFold + PDBe-KB snapshot. |
| `mouse_colitis` | MGI phenotype report snapshot (`2026-11-01`) | `release_version` | MGI release snapshot. |
| `provenance`, `pubtator_annotation`, `literature_relation` | Publication year of `props.pmid` (or `source` `PMID:<id>`) resolved from `Publication` nodes or local `data/literature/pubtator/<pmid>.json`; if unavailable → `NULL` + `unknown` | `publication_year` (or `unknown`) | Missing PMIDs listed individually. |
| `drug_literature`, `pubmed_quote` | Exact `props.year` when present (else `Publication` node year; MeSH supplementary concept records without PMID use `release_version` `2026-11-01` if `MESH:` else `unknown`) | `publication_year` (or `release_version`/`unknown`) | Verbatim peer-reviewed sentences. |
| `shortlist_literature`, `known_literature`, `repurposing_literature`, `mouse_colitis_literature`, `pubtator_relations` | Inherited **maximum** publication year across `props.key_papers` / `top_pmids` / `uc_or_ibd_pmids` when available; if 0 dated papers → `NULL` + `unknown` | `publication_year` (or `unknown`) | Summary records inherit newest paper year. |
| `discovery_profile`, `rank_context`, `analysis_ranking` | Inherited **maximum** `source_date` across the ranking/discovery inputs (Open Targets `26.09` → `2026-09-01`, or `2026-01-01` for bulk+Gubatan-only rank sets) | `release_version` | Derived; strictly newest input date. |

## 3. Protection of Published Artifacts

The published `data/graph/kg.sqlite` is never modified in place by default. `python -m ucatlas.source_dates --audit` operates on a migrated copy (`data/graph/kg_dated.sqlite`, gitignored) or any path passed via `--db`, verifies identical node/evidence/claim counts against `data/graph/kg.sqlite`, and confirms `scripts/verify.py final 2026-11-28` passes with `0` unsupported and `0` stale statements against both databases.

---

## 4. Audit Results (Populated After Execution)

_Pending execution of `uv run python -m ucatlas.source_dates --audit --write-doc`._
