# Atlas Factory · Unified Multi-Disease Atlas Template & Conversational Builder

Atlas Factory turns the shared knowledge graph, deterministic verification engine, **unified editorial HTML report template** (`src/ucatlas/report_assets/style.css`), calibrated `0..max_per_list` selection policy (`ucatlas.decision`), and universal `atlas mcp` server into a reusable **human-in-the-loop** framework.

Instead of maintaining separate codebases per disease, you change **one human-approved `config.yaml`** (cohorts, active omics layers, ranking weights, and `0..4` abstention thresholds) and regenerate an atlas with the **exact same visual design, section navigation, verification checks, clickable `EV:...` catalog/modal, and MCP integration** as the Ulcerative Colitis reference atlas.

## 1. Single-Config Control (`config.yaml`)

Every disease atlas is controlled declaratively by four sections in `config.yaml` (validated strictly by `AtlasFactoryConfig`):

1. **`cohorts`**: human-approved GEO cohorts (`GSE...`), platforms, biological contrasts (`case_pattern` vs `control_pattern`), and minimum sample counts.
2. **`layers`**: explicit availability map across the 9 canonical layers (`bulk_expression`, `proteomics`, `single_cell`, `spatial`, `genetics_mr`, `open_targets`, `uniprot`, `safety`, `literature`). Active populated layers render full interactive tabs; inactive layers are transparently listed on Overview & Provenance without creating broken or empty tabs.
3. **`ranking`**: customizable multi-profile scoring (`profiles`, e.g. `target`, `novel`, `repurposing`, `biomarker`) with normalized stream weights (`expression`, `replication`, `genetics`, `open_targets`, `clinical_precedence`, `novelty`) and explicit eligibility thresholds (`min_score`, `min_abs_log2fc`, `max_padj`, `min_cohorts_sig`, `require_undrugged`, `require_clinical_drug`, `require_genetic_support`).
4. **`selection`**: calibrated target nomination reusing `ucatlas.decision.check_generic_selection`:
   - `min_per_list: 0` (lists may nominate **0 targets** rather than forcing weak candidates),
   - `max_per_list: 4` (configurable upper bound),
   - `allow_abstention: true` (records structured `insufficient_evidence` abstentions, `abstention_rate`, and `conditional_coverage` in `decisions.json`, `kg.sqlite`, and `report.html`),
   - `deduplicate_across_lists: true` (prevents nominating the same gene in multiple lists).

## 2. Conversational Workflow in Claude Desktop (Zero Manual YAML Editing)

When connected to `agentic-atlas` via MCP (see `docs/mcp-setup.md`), a researcher designs a new disease atlas interactively:

1. Start the guided prompt `/agentic-atlas:design_new_atlas` (or ask in plain language to design an atlas for a disease).
2. Claude calls **`discover_disease_datasets(disease_name)`** — querying free public **Open Targets GraphQL** (ontology ID, target count, clinical drugs) and **NCBI GEO E-utilities** (candidate human expression cohorts `GSE...`, sample counts, platforms).
3. The researcher negotiates in natural language which cohorts to include/exclude, what contrasts apply, which omics layers are available, how ranking profiles should be weighted, what `0..4` abstention thresholds to set, and which licence applies.
4. Claude calls **`draft_atlas_config(...)`** iteratively to write and schema-validate `config.yaml` with `approved=False` until the human explicitly reviews and signs off (`approved=True`, `approved_by="<name>"`).
5. **`validate_atlas_config(config_path)`** enforces the mandatory human-approval gate (`ready_to_build=True`). Running `atlas factory build <config.yaml> --install` then executes 100 % deterministically:
   - Downloads GEO series matrices + GPL platform annotations + Open Targets + UniProt with frozen SHA-256 checksums (`inputs.json`).
   - Runs Welch t-test + BH FDR per cohort and DerSimonian-Laird random-effects meta-analysis (`expression_meta`).
   - Scores all configured ranking profiles, applies calibrated `0..max_per_list` selection (`decisions.json`), populates the 3-table `kg.sqlite` (`nodes`, `evidence`, `claims`), verifies 100 % of drafted claims with `Verifier` + `semantic.check`, renders the unified self-contained **`report.html`**, validates with `atlas validate`, and installs the read-only package into `ATLAS_HOME`.

## 3. Real End-to-End 3rd-Disease Demonstration: Rheumatoid Arthritis (`ra_synovium`)

Built end-to-end from 3 public human synovial biopsy cohorts + Open Targets (`MONDO:0008383`) + UniProt Swiss-Prot using the unified colitis-style template:

| Metric | Measured value (`ra_synovium@2026.12.22`) |
|---|---|
| Disease & ontology | Rheumatoid arthritis (`MONDO:0008383`, 3rd organ system alongside gut UC & kidney ccRCC) |
| Active / inactive layers | Active: `bulk_expression`, `open_targets`, `uniprot` (3/9); inactive layers cleanly omitted from tabs and documented on Overview |
| Cohorts | `GSE55235` (`GPL96`), `GSE55457` (`GPL96`), `GSE77298` (`GPL570`) |
| Frozen recipe & outputs | `examples/rheumatoid_arthritis/config.yaml`, `inputs.json`, `decisions.json`, `report.html` |
| Calibrated decision (`0..4` rule) | 4 configured profiles (`target`, `novel`, `repurposing`, `biomarker`): `16/16` nominated (`0` check problems, `conditional_coverage = 100%`), including known RA clinical controls (`MS4A1`, `CXCL10`, `TNFSF11`, `MMP13`) in `repurposing` |
| Unified HTML report | Uses exact `style.css` editorial layout, sticky dropdown nav, profile switcher, Plotly volcano + top-15 bar + cross-cohort heatmap, calibrated decision cards, and clickable `EV:...` inspector modal |
| Deterministic verification | 100 % of overview and decision claims passed `Verifier` + `semantic.check` (`0` errors) |
| Package installation | Installed into `ATLAS_HOME` alongside `demo`, `colitis`, and `ccrcc` (`redistributable=True`, `integrity=ok`), live in CLI, `atlas mcp`, and `atlas serve` |

## 4. Limits & Mandatory Human Checkpoints

- **No silent automation:** `atlas factory build` refuses to run unless `config.yaml` has explicit `approved: true` and `approved_by`.
- **Scientific responsibility:** Automated download, meta-analysis, calibrated scoring, and claim verification do **not** validate sample metadata accuracy, clinical confounding, or translational efficacy; specialist review of cohorts, contrasts, and the generated `report.html` remains mandatory before sharing or publishing any atlas.
- **Offline CI guarantee:** All unit tests in `tests/test_atlas_factory.py` (including custom weights, partial/total `0/4` abstention, and adaptive tab omission) run 100 % offline (`-m "not network"`).
