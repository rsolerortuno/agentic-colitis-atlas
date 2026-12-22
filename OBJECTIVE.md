# OBJECTIVE: Multi-Omics Agentic Atlas of Ulcerative Colitis

Build and leave operating end-to-end the same architecture as the kidney cancer atlas
([agentic-kidney-atlas](https://github.com/rsolerortuno/agentic-kidney-atlas)), applied to **ulcerative colitis (UC)**:
public human data + literature + external APIs in a traceable knowledge graph, MCP servers, a Claude Code
orchestrator and specialist subagents, deterministic verification of every claim, and a self-contained web report.

Core question: **"Which therapeutic targets, immune pathways, and biomarkers in ulcerative colitis have the strongest
convergent evidence?"**

Identifiers: `MONDO:0005101`, `EFO_0000729` (Open Targets), `DOID:8577`. Verify in M1 that Open Targets uses `EFO_0000729`.

*(See [docs/OBJECTIVE.md](docs/OBJECTIVE.md) for the operating guide and [docs/english-normalisation.md](docs/english-normalisation.md)
for the historical old-to-new filename equivalence table preserving archived run provenance.)*

## Constraints (inherited from the kidney atlas)
- Windows 11; Python 3.12 with `uv`; git, **one commit per milestone**. Separate repository; the kidney atlas is untouched.
- LLM: Claude Code subscription only (no Claude API, SDK, or `ANTHROPIC_API_KEY`). Orchestrator: Opus 5.5;
  specialists: `model: sonnet` (Sonnet 5.5). Do not launch two `claude -p` processes concurrently.
- All numerical computation (differential expression, meta-analysis, convergence, verification) is deterministic Python.
- No claim without an `evidence_id`; numbers are bound to their record with `numeric_annotation`.
- Public data only. No internal company data. No files with copyrighted abstracts or raw matrices in git.
- Track status in `PROGRESS.md`: current milestone, passed check with figures, and blockers.
- A milestone closes only when its verification check passes. If it fails, fix it or document why.

## Lessons from the kidney atlas applied from the start
- **Gene symbols:** always map via HGNC with previous symbols and aliases (in the kidney atlas, `COXFA4L2`/`NDUFA4L2` lost
  replication by using an outdated symbol).
- **Structured output:** every model response read by code uses a validated JSON schema.
- **Coverage step:** specialists flag key findings (`"key": true`), and `coverage.py` verifies they reach the report.
- **Evidence fingerprint (`basis.json`):** final verification fails if cited evidence changed after agents read it.
- **Isolated runs:** each `/report` run writes to its own folder (`RUN_DIR`), enabling independent repeats.
- **Windows path lengths:** project placed under `~\Documents\uc-graphrag`.
- **Cell composition before "target":** in UC, much bulk upregulation reflects immune infiltration (analogous to
  tumour purity in kidney cancer). No gene is called a target without passing this check.

---

## Milestones, in execution order

### Block A: Engine and Base Data

**M0 Environment and generic engine.** New repo with `uv`. Port the disease-agnostic engine from the kidney atlas:
`GraphStore` (SQLite + NetworkX), evidence IDs, verifier (existence, gene linkage, numbers, direction, fingerprint),
`coverage.py`, configurable convergence, MCP server scaffold, `render`, reproducibility manifest, and agent benchmark.
Disease, thresholds, and sources live in `config.yaml`.
- Check: `uv run pytest` passes on toy fixtures; `grep` finds no "ccRCC", "renal", or "kidney" in the engine.

**M1 Bulk data verification and download.** Before downloading, inspect GEO samples, platforms, and metadata
(inflammation, healthy controls, treatment response, Mayo score) for each cohort and log them in `data/README.md`:

| Role | Dataset | Expected contents (verify first) |
|---|---|---|
| Discovery | `GSE193677` (Mount Sinai, adult IBD & control biopsies, RNA-seq) | Inflamed & non-inflamed UC samples and controls |
| Replication | `GSE206285` (UNIFI, ustekinumab) | Baseline sigmoid biopsies (~550 patients, 18 healthy, microarray) |
| Replication | `GSE92415` (PURSUIT, golimumab) | 87 baseline, 21 healthy, week 6 |
| Replication | `GSE16879` (infliximab) and `GSE73661` (infliximab & vedolizumab) | Baseline responders and non-responders |
| References | Full HGNC table, platform probe annotations | |

Manifest with URL, date, SHA-256, and dimensions.
- Check: cohort sample counts match the log (or differences explained); every sample carries status (inflamed UC / non-inflamed UC / healthy) and, when present, response and endoscopic score.

**M2 Differential expression and meta-analysis.** Separately per cohort (never pooling raw platforms):
- Inflamed UC vs healthy (linear model on log expression, adjusting for age/sex when available);
- Inflamed vs non-inflamed within the same patient where available (paired analysis);
- Random-effects meta-analysis per gene, plus replication fraction across each independent cohort.
Output in `data/processed/*.parquet`.
- Check: positive controls significant (`padj < 0.05`) and same direction in at least 2 cohorts:
  up: `S100A8`, `LCN2`, `REG4`, `DUOX2`, `CXCL8`, `MMP3`, `IL1B`, `OSM`;
  down: `AQP8`, `SLC26A2`, `HMGCS2`, `ABCG2`; `tests/test_expression.py` passes.

**M3 Literature.** PubTator3 for UC and top 50 M2 genes; closed-schema relation extraction (max 100 abstracts) with
verbatim quote validation; BM25 index.
- Check: 0 relations without PMID; quotes absent verbatim from their abstract are dropped and counted.

**M4 Knowledge graph.** Nodes for Gene, Protein, Pathway, Drug, Disease (`MONDO:0005101`), Dataset, Publication, Chunk,
Evidence, and later CellType, CellCommunication, and PathwayActivity. Every claim links through an Evidence record.
External enrichment: Open Targets (`EFO_0000729`), ChEMBL, STRING, UniProt, Reactome.
- Check: counts by type; `claims_without_resolvable_evidence = 0`.

**M5 MCP servers.** `expression-mcp`, `kg-mcp`, `external-mcp` with disk caching and `evidence_id` outputs.
- Check: one unit test per tool plus stdio `list_tools` check per server.

**M6 Agents and orchestrator.** Sonnet specialists (`expression-agent`, `literature-agent`, `external-agent`) and
Opus `/report` orchestrator with deterministic integration, `verify.py agents`, narrative, `coverage.py` (step 4b),
assembly, and `verify.py final`.
- Check: `claude -p "/report"` emits `findings.json`; `verify.py final` yields 0 unsupported and 0 stale; `coverage.py` yields 0 uncited key findings.

**M7 Web report.** Modular single-file HTML with categorized "Sections" menu; volcano plots, meta-analysis forest plots,
convergence table, network, drugs, provenance, limitations, and evidence appendix.
- Check: opens without a server; 0 broken citation links; 0 console errors; 0 horizontal overflow at 390 px.

**M8 Evaluation.** (a) UC clinical targets (Open Targets / ChEMBL clinical precedence) vs ranking: AUROC, recall@100,
and comparison to tractability-only ranking (controls: `TNF`, `IL12B`, `IL23A`, `IL23R`, `ITGA4`, `ITGB7`, `MADCAM1`,
`JAK1`, `TYK2`, `S1PR1`, `S1PR5`, `TNFSF15`). (b) Temporal holdout on targets whose first UC trial post-dates a pre-fixed
cutoff. (c) 10 known-answer questions answered via `claude -p` + MCP. (d) Decision log in `evals/history.md`.
- Check: `evals/results.md` populated with (a)-(d).

**M9 Reproducibility.** Clean `uv run ucatlas run-all` rebuild from scratch with identical counts; frozen inputs in `reproducibility/`.
- Check: exit code 0, identical counts, README case study.

**M10 Publication.** GitHub repository clean of raw matrices and copyrighted abstracts.
- Check: `git log --all` clean; `gh repo view` verified.

### Block B: Cellular, Spatial, and Discovery Layers

**M11 Single-cell and spatial.**
- Single-cell: Smillie 2019 (`SCP259`) plus independent UC single-cell replication; per-donor pseudobulk cell-type attribution and replication.
- Spatial: IBD CosMx/Xenium (`GSE312415`, `GSE312420`) and colitis Xenium (`GSE282123`); seeded permutation neighborhoods.
- New `cell-agent` and `cell-mcp`.
- Check: expected attribution (`LCN2`/`DUOX2` epithelial, `OSM` myeloid, `IL11` inflammatory fibroblast), cross-atlas replication, and reproducible spatial results.

**M12 Cell composition** (tumour-purity analog). Bulk cohort adjustment using M11 lineage markers: does a bulk change
persist after composition adjustment (`intrinsic`), or is it explained by immune influx (`composition`)?
- Check: neutrophil/lymphoid influx markers flagged `composition`; epithelial control genes persist.

**M13 Novel candidate discovery.** Multi-cohort upregulation, dominant cell type, sparse UC literature, undrugged,
tractable, low vital-organ expression (HPA/GTEx), and survives composition adjustment; lists by compartment.
- Check: counts per status; M8 clinical controls never appear as "novel".

### Block C: Independent Layers and Pathways

**M14 Genetics and independence.** Open Targets IBD/UC GWAS (L2G + colocalisation), plasma pQTL MR + colon/gut eQTL MR,
tissue proteomics support (with explicit small-study caveat), endoscopic/histologic activity correlation, optional T-cell
CRISPR screens, continuous convergence v3 with separate target/biomarker profiles and 1,000 weight-sensitivity draws.
- Check: 0 unresolved evidence IDs; M8 evaluation repeated with v3.

**M15 Pathway layer.** PROGENy pathway activity, CollecTRI TF activity, LIANA cell-cell communication with spatial support,
pathway convergence ranking, `pathway-mcp`, and `pathway-agent`.
- Check: IL-23/Th17, TNF, and gut integrin axes rank among top pathways with full evidence citations.

**M16 Treatment response.** UNIFI (ustekinumab vs placebo, gene x arm interaction), PURSUIT (golimumab), infliximab, and
vedolizumab; per-gene associations with adjusted p-values; refractory pathways; `applied-agent`.
- Check: reproduces published infliximab signature (`GSE16879`); explicitly lists non-separating genes.

### Block D: Robustness and Closure

**M17 Repeats and agent benchmark.** Three independent `/report` runs (target-list Jaccard) and single-agent (`/report_single`)
vs multi-agent benchmark on quality, cost, and runtime.
- Check: 0 unsupported claims across all runs; Jaccard, cost, and runtime recorded.

**M18 Complete report and cleanup.** Full tabbed report with plain-language boxes, "?" help buttons, categorized menu,
cleaned intermediates, `.gitignore`, and verified `run-all`.
- Check: 0 broken citations, 0 console errors, 0 mobile overflow, `uv run pytest` green.

## Definition of Done
M0-M18 passed, `uv run pytest` green, report generated from real public data, evaluated in `evals/results.md`, and
final verification at 0 unsupported claims.

## Out of Scope
Crohn's disease (future extension via UNITI `GSE112366`), internal company datasets, slide decks, and any claim of wet-lab
or clinical experimental validation.
