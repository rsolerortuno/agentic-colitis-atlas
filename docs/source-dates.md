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

## 4. Audit Results (Executed)

- **Schema version:** `v2` (`PRAGMA user_version = 2`)
- **Total nodes / evidence / claims:** `39,696` / `384,503` / `592,211` (`claims_without_resolvable_evidence = 0`)
- **Overall dated coverage:** `384,137 / 384,503` (`99.90%`)
- **Minimum coverage across ranking layers:** `100.00%` (M19 gate `>= 95%`: **PASS**)
- **Exact count parity vs untouched `data/graph/kg.sqlite`:** `nodes=39,696`, `evidence=384,503`, `claims=592,211` (**MATCH**)
- **`Verifier` check on `runs/2026-11-28/findings.json` against migrated v2 DB:** `140` statements checked, `0` unsupported, `0` stale.

| Evidence `type` | Ranking layer | Total | Dated | Coverage | Date range (`source_date`) | `source_date_kind` |
|---|---|---:|---:|---:|---|---|
| `omics_de` | yes | 195,856 | 195,856 | 100.00% | `2009-06-29 .. 2022-06-16` | `geo_submission` |
| `disease_activity` | no | 38,971 | 38,971 | 100.00% | `2015-10-01 .. 2022-01-13` | `geo_submission` |
| `expression_meta` | yes | 22,927 | 22,927 | 100.00% | `2015-10-01 .. 2022-06-16` | `geo_submission` |
| `sc_lineage_gse282122` | no | 21,197 | 21,197 | 100.00% | `2024-11-17 .. 2024-11-17` | `geo_submission` |
| `sc_summary` | yes | 17,328 | 17,328 | 100.00% | `2019-07-25 .. 2026-01-01` | `publication_year` |
| `mendelian_randomization_gut` | yes | 12,426 | 12,426 | 100.00% | `2024-01-01 .. 2024-01-01` | `gwas_year` |
| `treatment_response` | no | 11,259 | 11,259 | 100.00% | `2009-06-29 .. 2022-06-16` | `geo_submission` |
| `expression_adjusted` | no | 10,183 | 10,183 | 100.00% | `2022-01-13 .. 2022-01-13` | `geo_submission` |
| `composition_effect` | no | 10,039 | 10,039 | 100.00% | `2026-01-01 .. 2026-01-01` | `publication_year` |
| `provenance` | no | 6,534 | 6,534 | 100.00% | `2008-01-01 .. 2026-01-01` | `publication_year` |
| `proteomics_de` | no | 6,112 | 6,112 | 100.00% | `2019-01-01 .. 2019-01-01` | `publication_year` |
| `antitnf_singlecell` | no | 5,893 | 5,893 | 100.00% | `2024-11-17 .. 2024-11-17` | `geo_submission` |
| `cell_communication` | no | 3,529 | 3,529 | 100.00% | `2026-01-01 .. 2026-01-01` | `publication_year` |
| `rank_context` | no | 2,655 | 2,655 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `string_interaction` | no | 2,169 | 2,169 | 100.00% | `2023-07-26 .. 2023-07-26` | `release_version` |
| `open_targets_association` | yes | 1,991 | 1,991 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `pathway_membership` | no | 1,733 | 1,733 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `pubtator_annotation` | no | 1,700 | 1,700 | 100.00% | `2008-01-01 .. 2026-01-01` | `publication_year` |
| `mendelian_randomization` | yes | 1,684 | 1,684 | 100.00% | `2023-01-01 .. 2024-01-01` | `gwas_year` |
| `clinical_indications` | yes | 1,511 | 1,511 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `discovery_profile` | no | 1,127 | 1,127 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `sc_replication_4atlas` | no | 1,029 | 1,029 | 100.00% | `2026-01-01 .. 2026-01-01` | `publication_year` |
| `open_targets_drug` | no | 916 | 916 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `response_pathway` | no | 781 | 781 | 100.00% | `2015-09-09 .. 2022-06-16` | `geo_submission` |
| `tf_activity` | no | 767 | 767 | 100.00% | `2015-10-01 .. 2022-06-16` | `geo_submission` |
| `pubtator_relations` | no | 650 | 393 | 60.46% | `2011-01-01 .. 2026-01-01` | `publication_year, unknown` |
| `target_safety` | no | 555 | 555 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `open_targets_tractability` | no | 394 | 394 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `mr_sensitivity` | no | 354 | 354 | 100.00% | `2024-01-01 .. 2024-01-01` | `gwas_year` |
| `uniprot_entry` | no | 349 | 349 | 100.00% | `2026-11-01 .. 2026-11-01` | `release_version` |
| `analysis_ranking` | no | 300 | 300 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `mouse_colitis` | no | 234 | 234 | 100.00% | `2026-11-01 .. 2026-11-01` | `release_version` |
| `spatial_visium_cell` | no | 207 | 207 | 100.00% | `2026-01-01 .. 2026-01-01` | `publication_year` |
| `literature_relation` | no | 203 | 203 | 100.00% | `2021-01-01 .. 2026-01-01` | `publication_year` |
| `spatial_visium` | no | 189 | 189 | 100.00% | `2022-01-01 .. 2022-01-01` | `publication_year` |
| `mendelian_disease` | no | 149 | 149 | 100.00% | `2026-09-01 .. 2026-09-01` | `release_version` |
| `spatial_cosmx` | no | 112 | 112 | 100.00% | `2026-01-01 .. 2026-01-01` | `publication_year` |
| `protein_structure` | no | 87 | 87 | 100.00% | `2026-11-01 .. 2026-11-01` | `release_version` |
| `spatial_summary` | no | 82 | 82 | 100.00% | `2025-12-03 .. 2025-12-03` | `geo_submission` |
| `mouse_colitis_literature` | no | 82 | 9 | 10.98% | `2022-01-01 .. 2026-01-01` | `publication_year, unknown` |
| `drug_literature` | no | 59 | 59 | 100.00% | `2002-01-01 .. 2026-11-01` | `publication_year, release_version` |
| `shortlist_literature` | no | 49 | 22 | 44.90% | `2005-01-01 .. 2026-01-01` | `publication_year, unknown` |
| `repurposing_literature` | no | 41 | 37 | 90.24% | `1999-01-01 .. 2026-01-01` | `publication_year, unknown` |
| `known_literature` | no | 38 | 33 | 86.84% | `1998-01-01 .. 2026-01-01` | `publication_year, unknown` |
| `genetic_target` | no | 29 | 29 | 100.00% | `2026-01-01 .. 2026-01-01` | `release_version` |
| `pathway_activity` | no | 14 | 14 | 100.00% | `2022-06-16 .. 2022-06-16` | `geo_submission` |
| `pubmed_quote` | no | 8 | 8 | 100.00% | `2001-01-01 .. 2026-01-01` | `publication_year` |
| `sc_atlas` | no | 1 | 1 | 100.00% | `2019-07-25 .. 2019-07-25` | `publication_year` |

### Missing `source_date` in Ranking Layers (Gene-by-Gene Listing)

- **0 records missing `source_date`** across all ranking evidence types (`omics_de`, `expression_meta`, `open_targets_association`, `clinical_indications`, `mendelian_randomization`, `mendelian_randomization_gut`, `sc_summary`).

### Missing `source_date` in Non-Ranking Layers (`unknown`)

- `pubtator_relations`: `257` records with `source_date = NULL` (`kind = unknown`) — examples: EV:pubtator_relations:34a28befc91d (ABCB6), EV:pubtator_relations:07a2d445793c (ABCB9), EV:pubtator_relations:024e7c33130c (ACER1), EV:pubtator_relations:92b8bb959c6a (ADAMTS4), EV:pubtator_relations:0a5fa79db12a (ADGRE2)
- `mouse_colitis_literature`: `73` records with `source_date = NULL` (`kind = unknown`) — examples: EV:mouse_colitis_literature:1fce9fb2531f (CXCR2), EV:mouse_colitis_literature:9dfc6633064a (IL12B), EV:mouse_colitis_literature:c36b80d82ff8 (JAK2), EV:mouse_colitis_literature:221893f3b477 (MMP1), EV:mouse_colitis_literature:69eb34ed119c (DUOX2)
- `shortlist_literature`: `27` records with `source_date = NULL` (`kind = unknown`) — examples: EV:shortlist_literature:1975b12b0285 (AGPAT4), EV:shortlist_literature:97766558e2ca (ARFGAP3), EV:shortlist_literature:99e7bce64bb6 (C19orf38), EV:shortlist_literature:828b3c277e38 (CEACAM4), EV:shortlist_literature:c77baf64a62b (CHRDL2)
- `known_literature`: `5` records with `source_date = NULL` (`kind = unknown`) — examples: EV:known_literature:e47ac58985af (REG1A), EV:known_literature:07e18ced1125 (SERPINA3), EV:known_literature:4fb13b0eaf6a (TCN1), EV:known_literature:380e43c4769b (VSIG1), EV:known_literature:02496df2b616 (KLK10)
- `repurposing_literature`: `4` records with `source_date = NULL` (`kind = unknown`) — examples: EV:repurposing_literature:86f956d6899d (ADA), EV:repurposing_literature:0371438f82b0 (C3), EV:repurposing_literature:01af86629647 (LOXL2), EV:repurposing_literature:264137beb16a (SELL)
