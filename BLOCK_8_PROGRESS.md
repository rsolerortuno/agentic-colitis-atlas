# Block 8 Progress · Universal Atlas Core & RA Atlas Reconstruction

- **Branch:** `feat/universal-atlas-core` (isolated worktree at `C:\Users\rafae\Documents\uc-graphrag-block8`)
- **Base branch & full SHA:** `feat/unified-atlas-template` @ `a0e0f1d7e015a5ff972d74081a90dfaeae635b46`
- **Untouched references:** `main` (`af36c9c`), all prior branches, `runs/`, `reports/uc_report.html`, `data/graph/kg.sqlite`, `examples/rheumatoid_arthritis/` (preserved as Block 7 history), and `ccrcc-graphrag` (read-only).

## Task Ledger

| ID | Task | Status | Key Change / Artifact | Verification Command & Result | Limitations / Notes | Commit |
|---|---|---|---|---|---|---|
| P0.1 | Git audit & isolated worktree | Done | Created `feat/universal-atlas-core` worktree from `a0e0f1d7e015a5ff972d74081a90dfaeae635b46`; synced `.venv` (`uv sync --frozen`) | `git worktree list`, `uv sync --frozen` (132 pkgs installed) | Main working tree untouched | Pending (initial commit) |
| P0.2 | P0 browser audit & parity matrix | Done | Audited `uc_report.html`, `ccrcc_report.html`, `examples/rheumatoid_arthritis/report.html` online/offline in real Chrome via Playwright; wrote `docs/universal-core-parity.md` | Playwright Chrome audit: UC `21 tabs/49 plots/0 ext_reqs`, ccRCC `14 tabs/40 plots/0 ext_reqs`, RA Block 7 offline `0 plots/1 CDN err` (`cdn.plot.ly`) | Confirmed CDN failure offline in Block 7 RA; verified `GSE55235`/`GSE55457` share `PMID 24690414` (distinct GSMs/centers); verified AMP-RA (`syn52297840`) requires Synapse DUA | Pending |
| P0.3 | Common data contract & content-linked approval | Pending | `schema_version`, 6-state layer lifecycle, provenance envelope, content-hash approval + `--draft-preview` | Planned: `pytest tests/test_universal_core_contract.py` | — | — |
| P1.1 | HGNC gene universe & protein-coding filter | Pending | Versioned HGNC parser, approved/prev/alias/locus resolution, explicit before/after counts & ambiguity log | Planned: `pytest tests/test_hgnc_universe.py` | — | — |
| P1.2 | Cohorts, meta-analysis, forest plot & Dirichlet sensitivity | Pending | Cohort provenance/overlap audit, forest plots, 1,000 reproducible Dirichlet weight perturbations, stream stack, component heatmap, stability chart, downloadable table | Planned: `pytest tests/test_dirichlet_stability.py` | — | — |
| P1.3 | Pathways & transcriptional activity separation | Pending | Versioned Reactome / Hallmark ORA with BH FDR + explicit separation of pathway enrichment vs TF activity inference | Planned: `pytest tests/test_pathways_core.py` | — | — |
| P1.4 | Open Targets tractability, safety & clinical/repurposing | Pending | SM/AB/PROTAC tractability, gnomAD LOEUF + safety liabilities, RA-specific Clinical vs Other-disease Repurposing, circularity disclosure | Planned: `pytest tests/test_ot_safety_repurposing.py` | — | — |
| P1.5 | Network with local Cytoscape.js & STRING | Pending | Local `cytoscape.min.js`, STRING REST API (cached/versioned) vs internal evidence fallback, filters/legend/table | Planned: `pytest tests/test_network_core.py` | — | — |
| P1.6 | Proteins 3D with UniProt, AlphaFold DB & local 3Dmol.js | Pending | Local `3Dmol-min.js` + `protein_viewer.js`, AlphaFold DB API cached PDBs (gzip+b64), pLDDT legend, textual/no-WebGL fallback | Planned: `pytest tests/test_proteins3d_core.py` | — | — |
| P1.7 | Unified cards (`sl-card`), accessible traffic lights & navigation | Pending | Shared editorial template, icon+text+color lights (green/amber/red/grey/blue/dash/fail), full adaptive navigation, zero CDN offline + split static site | Planned: Playwright + `pytest tests/test_universal_report.py` | — | — |
| P2.1 | Five optional reviewed parquet connectors | Pending | `sc_summary`, `spatial_summary`, `proteomics_de`, `mr_results`, `treatment_response` contracts + validators + fixtures + AMP-RA audit | Planned: `pytest tests/test_optional_connectors.py` | — | — |
| P2.2 | RA v2 reconstruction (`examples/rheumatoid_arthritis_v2/`) | Pending | Isolated draft preview build with real public data, `inputs.json`, `decisions.json`, `coverage.json`, `report.html`, local query package | Planned: before/after audit + Ask the Atlas consistency check | Pending human approval of new v2 config | — |
| P0.X | Offline Playwright multi-viewport QA, CI & final docs | Pending | `file://` + HTTP offline/online Chrome audits (1440/768/390/360 px), `pytest`, `regenerate`, `eval_ask_atlas`, CI updates, all docs + Codex handoff | Planned: `docs/block-8-test-report.md` | — | — |
