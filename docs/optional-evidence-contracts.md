# Optional Reviewed Parquet Evidence Contracts (`src/ucatlas/factory/connectors.py`)

To support deep multi-omic modalities (single-cell, spatial transcriptomics, proteomics, Mendelian randomisation, and treatment response) across diseases without hardcoding disease-specific file layouts or bundling raw matrices, the Universal Atlas Core defines strict, declarative **optional reviewed parquet connectors**.

## 1. Activation & Governance Rules

Every connector is configured under `optional_parquets.<key>` in `config.yaml` via `OptionalParquetSpec`:

```yaml
optional_parquets:
  sc_summary:
    path: connectors/sc_summary.parquet   # MUST be relative to config.yaml directory
    enabled: true
    required: false
    expected_sha256: "<64-char-hex>"      # optional integrity pin; mismatch blocks ingestion
    source: "Dataset citation / accession"
    species: "Homo sapiens"               # non-human records rejected
    disease: "rheumatoid arthritis"       # cross-disease contamination rejected
    organ: "synovium"
    license: "CC BY 4.0"
    redistributable: true
    reviewed: true                        # human review gate
    reviewed_by: "Reviewer Name"
```

### Strict Rejection Guards
A connector file is rejected (marked `processed=False` with a structured error/warning in `coverage.json`) if ANY of the following fail:
1. Absolute path (`C:\...` or `/...`) in `config.yaml` (rejected at config validation time).
2. Missing file or non-parquet/corrupt file.
3. `expected_sha256` mismatch.
4. Non-human `species` (anything other than `Homo sapiens`).
5. Cross-disease mismatch between `spec.disease` and the atlas target `disease` (prevents silent colitis/ccRCC leakage into another disease).
6. Missing required canonical columns (after checking documented semantic aliases).
7. Null/NaN values in required key columns or duplicate primary keys.
8. Empty dataset (0 valid rows after validation).
9. `redistributable: false` is permitted only in non-redistributable local/draft builds and is propagated honestly into `coverage.json` and `manifest.json`.

## 2. Five Core Optional Connector Schemas

| Connector Key | Layer Key | Tab Rendered | Required Canonical Columns | Accepted Semantic Aliases | Optional Columns |
|---|---|---|---|---|---|
| `sc_summary` | `single_cell` | Cells (`tab-opt_sc`) | `gene`, `dominant_lineage`, `dominant_share`, `n_cells_expressing` | `symbol`→`gene`; `lineage`/`top_cell_type`→`dominant_lineage`; `lineage_share`/`share`→`dominant_share`; `n_cells`→`n_cells_expressing` | `mean_expr`, `pct_expressing`, `cohort`, `contrast`, `dataset_id`, `source_ref` |
| `spatial_summary` | `spatial` | Spatial (`tab-opt_spatial`) | `gene`, `compartment`, `log2fc`, `padj` | `symbol`→`gene`; `region`/`niche`→`compartment`; `log2_fc`/`logfc`→`log2fc`; `fdr`/`qval`→`padj` | `platform`, `cohort`, `mean_expr`, `n_spots`, `source_ref` |
| `proteomics_de` | `proteomics` | Proteomics (`tab-opt_prot`) | `gene`, `log2fc`, `padj` | `symbol`/`protein_gene`→`gene`; `log2_ratio`/`logfc`→`log2fc`; `fdr`/`qval`→`padj` | `cohort`, `contrast`, `n_cases`, `n_controls`, `method`, `source_ref` |
| `mr_results` | `genetics_mr` | Genetics / MR (`tab-opt_mr`) | `gene`, `beta`, `se`, `pvalue` | `symbol`/`exposure_gene`→`gene`; `b`/`effect`→`beta`; `pval`/`p`→`pvalue` | `odds_ratio`, `padj`, `method`, `n_snps`, `exposure_source`, `outcome_source`, `source_ref` |
| `treatment_response` | `treatment_response` | Treatment (`tab-opt_tx`) | `gene`, `drug`, `effect_nr_minus_r`, `padj` | `symbol`→`gene`; `therapy`/`arm`→`drug`; `diff_nr_minus_r`/`log2fc`→`effect_nr_minus_r`; `fdr`/`qval`→`padj` | `cohort`, `n_responders`, `n_nonresponders`, `response_definition`, `source_ref` |

Additional optional derived connectors (`tf_activity`, `dart_scores`) follow the same validation envelope when present, keeping transcription-factor activity inference strictly separated from Reactome pathway ORA.

## 3. Synthetic Fixture Verification

`write_synthetic_connector_fixture(connector_key, dest_path, disease=..., genes=...)` generates deterministic offline test parquets for all five connectors. Automated tests verify:
- `tests/test_optional_connectors.py`: valid ingestion, semantic alias mapping, missing-column rejection, null/duplicate rejection, SHA-256 mismatch rejection, non-human species rejection, and cross-disease contamination rejection.
- `tests/test_universal_core_integration.py`: end-to-end 5-connector synthetic build rendering all 5 tabs (`tab-opt_sc`, `tab-opt_spatial`, `tab-opt_prot`, `tab-opt_mr`, `tab-opt_tx`) with verified `EV:...` citations, and clean omission of `tab-opt_sc` when `sc_summary` is removed without altering ranking calculations.

## 4. Real-Data Audit for Rheumatoid Arthritis (`ra_synovium` v2)

| Connector | Status in RA v2 | Audit Findings |
|---|---|---|
| `sc_summary` | `blocked_permissions` | **AMP-RA Phase 2** (Zhang et al., *Nature* 2023, `syn52297840`, ARK Portal / Synapse, ~314,011 synovial cells) is controlled-access requiring a Synapse account and signed Data Use Agreement (DUA) and is distributed as `.rds` objects rather than open parquet summaries. Not downloaded automatically. Once the author signs the DUA and generates a reviewed `sc_summary.parquet`, enabling `optional_parquets.sc_summary` activates the Cells tab without code changes. |
| `spatial_summary` | `unavailable_data` | No open pre-summarized RA synovial spatial DE parquet was configured in this block. |
| `proteomics_de` | `unavailable_data` | No open pre-summarized RA synovial proteomics DE parquet was configured in this block. |
| `mr_results` | `unavailable_data` | No pre-reviewed RA causal Mendelian randomisation summary parquet was configured (Open Targets germline genetic score is kept distinct from causal MR). |
| `treatment_response` | `unavailable_data` | No pre-reviewed RA baseline therapy-response parquet was configured in this block. |
