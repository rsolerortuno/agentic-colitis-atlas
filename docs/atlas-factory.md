# Atlas Factory · Conversational Multi-Disease Atlas Builder

Atlas Factory turns the shared graph, deterministic verification, modular HTML rendering, and `atlas mcp` architecture into a reusable **human-in-the-loop** framework for creating new documentary disease atlases.

## 1. Conversational Workflow in Claude Desktop (Zero Manual YAML Editing)

When connected to `agentic-atlas` via MCP (see `docs/mcp-setup.md`), a researcher designs a new disease atlas interactively:

1. Start the guided prompt `/agentic-atlas:design_new_atlas` (or ask in plain language to design an atlas for a disease).
2. Claude calls **`discover_disease_datasets(disease_name)`** — querying free public **Open Targets GraphQL** (ontology ID, target count, clinical drugs) and **NCBI GEO E-utilities** (candidate human expression cohorts `GSE...`, sample counts, platforms).
3. The researcher negotiates in natural language which cohorts to include/exclude, what biological contrast (`case_pattern` vs `control_pattern`) applies, and which licence/redistribution flag is valid.
4. Claude calls **`draft_atlas_config(...)`** iteratively to write and schema-validate `config.yaml` with `approved=False` until the human explicitly reviews and signs off (`approved=True`, `approved_by="<name>"`).
5. **`validate_atlas_config(config_path)`** enforces the mandatory human-approval gate (`ready_to_build=True`). Running `atlas factory build <config.yaml> --install` then executes 100 % deterministically:
   - Downloads GEO series matrices + GPL platform annotations + Open Targets + UniProt with frozen SHA-256 checksums (`inputs.json`).
   - Runs Welch t-test + BH FDR per cohort and DerSimonian-Laird random-effects meta-analysis (`expression_meta`).
   - Populates the standard 3-table `kg.sqlite` (`nodes`, `evidence`, `claims`), verifies all drafted claims with `Verifier` + `semantic.check` (with calibrated abstention), renders the self-contained explorable **`report.html`**, validates with `atlas validate`, and installs the read-only package into `ATLAS_HOME` so it is immediately live in **Claude Desktop**, **Antigravity**, **Codex**, and **FastAPI (`atlas serve`)**.

## 2. Real End-to-End 3rd-Disease Demonstration: Rheumatoid Arthritis (`ra_synovium`)

Built end-to-end from 3 public human synovial biopsy cohorts + Open Targets (`MONDO:0008383`) + UniProt Swiss-Prot:

| Metric | Measured value (`ra_synovium@2026.12.22`) |
|---|---|
| Disease & ontology | Rheumatoid arthritis (`MONDO:0008383`, 3rd organ system alongside gut UC & kidney ccRCC) |
| Cohorts | `GSE55235` (`GPL96`), `GSE55457` (`GPL96`), `GSE77298` (`GPL570`) |
| Frozen recipe & checksums | `examples/rheumatoid_arthritis/config.yaml`, `examples/rheumatoid_arthritis/inputs.json` |
| Explorable HTML report | `examples/rheumatoid_arthritis/report.html` (self-contained, modular tabs + Plotly volcano/bar charts) |
| Graph size | `3,160` nodes, `10,885` evidence records (`7,169` `omics_de`, `2,831` `expression_meta`, `649` `open_targets_drug`, `182` `open_targets_association`, `26` `uniprot_entry`, `25` `analysis_ranking`, `3` `cohort_metadata`), `10,885` claims |
| Deterministic verification | `9/9` findings passed `Verifier` + `semantic.check` (`0` errors; `0` abstentions) |
| Package size & install time | `8,244,866` bytes (~8.24 MB), installed in `81.8 ms`, `redistributable=True` |
| Sample top signal | `CXCL13` (`log2FC +5.64`), `IGLV1-44` (`+6.47`), `IGKC` (`+4.76`), `MMP3` (`+2.12`, verified via `atlas ask` & `atlas mcp`) |

*Bonus engineering catch:* Testing on a 3rd disease caught an HGNC hyphenated-symbol edge case in `semantic.py` (`IGLV1-44` had `1-` before `44`), now fixed cleanly via `\b[A-Za-z][A-Za-z0-9]*-` without loosening numeric-range checks.

## 3. Limits & Mandatory Human Checkpoints

- **No silent automation:** `atlas factory build` refuses to run unless `config.yaml` has explicit `approved: true` and `approved_by`.
- **Scientific responsibility:** Automated download, meta-analysis, and claim verification do **not** validate sample metadata accuracy, clinical confounding, or translational efficacy; specialist review of cohorts, contrasts, and the generated `report.html` remains mandatory before sharing or publishing any atlas.
- **Offline CI guarantee:** All unit tests in `tests/test_atlas_factory.py` run 100 % offline on synthetic matrices (`-m "not network"`).
