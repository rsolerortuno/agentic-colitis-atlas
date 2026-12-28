# OBJECTIVE: agentic multi-omic atlas of ulcerative colitis

*(This is the project brief, translated from the Spanish original, `OBJETIVO.md`, on 2026-12-28. The milestone numbers are those of `PROGRESS.md`.)*

Build, and leave working from end to end, the same system as the kidney cancer atlas
([agentic-kidney-atlas](https://github.com/rsolerortuno/agentic-kidney-atlas)), applied to **ulcerative colitis (UC)**:
public human data + literature + external APIs in a knowledge graph with traceable evidence, MCP servers,
a Claude Code orchestrator and specialists, deterministic verification of every claim and a web report.

Question: **"Which therapeutic targets, immune pathways and biomarkers of ulcerative colitis have the strongest
convergent evidence?"**

Identifiers: MONDO:0005101, EFO_0000729 (Open Targets), DOID:8577. Check in M1 that Open Targets uses EFO_0000729.

## Constraints (inherited from the kidney atlas)
- Windows 11; Python 3.12 with uv; git, **one commit per milestone**. New repository; the kidney atlas is not touched.
- LLM: Claude Code with the subscription only (no Claude API, SDK or ANTHROPIC_API_KEY). Orchestrator: Opus 5.5;
  specialists: `model: sonnet` (Sonnet 5.5). Never launch two `claude -p` at once.
- Every numerical calculation (differential expression, meta-analysis, convergence, verification) is deterministic Python.
- No claim without an evidence_id; numbers are linked to their record with `numeric_annotation`.
- Public data only. No internal data of any company. No file with abstracts or raw matrices in git.
- Status in PROGRESS.md: current milestone, the check that passed with figures, blockers.
- A milestone is closed only when its check (✔) passes. If it fails, fix it or document why not.

## Lessons from the kidney atlas applied from the start
- **Gene symbols:** always map through HGNC with previous symbols and aliases (in the kidney atlas, COXFA4L2/NDUFA4L2 lost its
  replication by using the old symbol).
- **Structured output:** every model answer that a program reads uses a validated JSON schema.
- **Coverage step:** the specialists mark key findings (`"key": true`), and `coverage.py` checks that they reach
  the report.
- **Evidence fingerprint** (`basis.json`): the final verification fails if the cited evidence changed.
- **Isolated runs:** each `/report` in its own folder (`RUN_DIR`), and independent replicates.
- **Long paths on Windows:** project in `~\Documents\uc-graphrag`.
- **Cell composition before "target":** in UC, much of what goes up in bulk is immune infiltration (the equivalent of tumour
  purity in the kidney atlas). No gene is called a target without passing that check.

---

## Milestones, in order of execution

### Block A: engine and base data

**M0 Environment and generic engine.** New repository with uv. Copy from the kidney atlas the engine that does not depend on the disease:
`GraphStore` (SQLite + NetworkX), evidence identifiers, verifier (existence, gene, numbers, direction,
fingerprint), `coverage.py`, configurable convergence, MCP server scaffolding, `render`, reproducibility manifest
and agent benchmark. The disease, thresholds and sources go in `config.yaml`.
- ✔ `uv run pytest` green with toy data; `grep` finds no "ccRCC", "renal" or "kidney" in the engine.

**M1 Verification and download of bulk data.** Check in GEO, before downloading, the samples, platform and metadata
(inflammation, healthy, response, Mayo score) of each cohort, and record it in a table in `data/README.md`:

| Use | Dataset | What is expected (check) |
|---|---|---|
| Discovery | GSE193677 (Mount Sinai, biopsies of adults with IBD and controls, RNA-seq) | Inflamed and non-inflamed UC samples, and controls |
| Replication | GSE206285 (UNIFI, ustekinumab) | Baseline sigmoid biopsies of about 550 patients and 18 healthy, microarray |
| Replication | GSE92415 (PURSUIT, golimumab) | 87 baseline, 21 healthy, week 6 |
| Replication | GSE16879 (infliximab) and GSE73661 (infliximab and vedolizumab) | Baseline with responders and non-responders |
| References | Complete HGNC, annotation of each microarray platform | |

Manifest with URL, date, sha256 and dimensions.
- ✔ Counts of each cohort equal to those recorded (or the difference explained); each sample with a status (inflamed
  UC / non-inflamed UC / healthy) and, if it exists, response and endoscopic score.

**M2 Differential expression and meta-analysis.** Per cohort and separately (platforms are not mixed raw):
- inflamed UC against healthy (linear model on log expression, with age and sex if available);
- inflamed against non-inflamed of the same patient, where it exists (paired analysis, like tumour/normal in CPTAC);
- meta-analysis per gene (random effects), and the fraction of changes that replicate in each independent cohort.

Output in `data/processed/*.parquet`.
- ✔ Positive controls significant (padj < 0.05) and in the same direction in at least 2 cohorts:
  - **up:** S100A8, LCN2, REG4, DUOX2, CXCL8, MMP3, IL1B and OSM;
  - **down:** AQP8, SLC26A2, HMGCS2 and ABCG2.
- ✔ `tests/test_expression.py` green.

**M3 Literature.** PubTator3 for UC and the top 50 genes of M2, as in the kidney atlas; relation extraction
with a closed schema (at most 100 abstracts) and verbatim validation of each sentence; BM25 index.
- ✔ 0 relations without a PMID; sentences that do not appear verbatim in their abstract are discarded and counted.

**M4 Knowledge graph.** Nodes Gene, Protein, Pathway, Drug, Disease (MONDO:0005101), Dataset, Publication,
Chunk, Evidence, and later CellType, CellCommunication and PathwayActivity. Every relation goes through an Evidence.
External enrichment: Open Targets (EFO_0000729), ChEMBL, STRING, UniProt, Reactome.
- ✔ Counts by type; `claims_without_resolvable_evidence = 0`.

**M5 MCP servers.** `expression-mcp` (now `omics-mcp`, renamed on 2026-12-28; DE per cohort, meta-analysis, replication), `kg-mcp`, `external-mcp`, with
disk cache and output with evidence_id.
- ✔ One test per tool, plus one stdio `list_tools` test per server.

**M6 Agents and orchestrator.** Sonnet specialists (expression, literature, external) and the `/report` orchestrator (Opus) with
the full flow of the kidney atlas: deterministic integration, `verify.py agents`, narrative, `coverage.py` (step 4b),
assembly, `verify.py final`. Structured output and key findings from the start.
- ✔ `claude -p "/report"` produces `findings.json`; `verify.py final` 0 unsupported claims and 0 stale;
  `coverage.py` 0 key findings uncited or unjustified.

**M7 Web report.** The kidney template with the "Sections" menu by category; volcano plots, meta-analysis (forest plot
per gene), convergence table, network, drugs, provenance, limitations and evidence appendix.
- ✔ A single HTML that opens without a server; the validator finds 0 broken citations; no console errors or horizontal
  scroll at 390 px.

**M8 Evaluation.** (a) Clinical UC targets (Open Targets / ChEMBL with clinical precedence in UC) against the ranking:
AUROC, recall@100 and comparison with a ranking by tractability alone. Expected controls: TNF, IL12B, IL23A, IL23R,
ITGA4, ITGB7, MADCAM1, JAK1, TYK2, S1PR1, S1PR5 and TNFSF15 (TL1A). (b) Temporal holdout: targets whose first UC trial
is after a cutoff fixed before measuring. (c) 10 questions with a known answer answered with `claude -p` +
MCP. (d) Decision history in `evals/history.md`; no weight is changed after seeing results without recording it.
- ✔ `evals/results.md` with (a)–(d).

**M9 Reproducibility.** `uv run <cli> run-all` from scratch (downloads with sha256, analysis, frozen literature,
graph, convergence, verification, report) with identical counts; frozen inputs in `reproducibility/`.
- ✔ Clean rebuild with exit 0 and the same figures; README as a case study.

**M10 Publication.** Repository on GitHub (private until the user decides), history without abstracts or raw matrices.
- ✔ `git log --all` without those files; `gh repo view` correct.

### Block B: cellular, spatial and discovery layers

**M11 Single cells and space.**
- Cells: Smillie 2019 (SCP259: 366,650 cells, 18 UC and 12 healthy; epithelium, stroma and immune) and a second UC dataset
  (look for it in CELLxGENE). SCP259 may ask for a Google session to download; if so, ask the user.
- Pseudobulk per donor; which cell type produces each gene; replication of the attribution in the second dataset.
- Space: CosMx/Xenium atlas of IBD (GSE312415, GSE312420) and Xenium of colitis (GSE282123). Cell neighbourhoods of
  the candidates with permutations and a fixed seed.
- New agent `cell-agent` and `cell-mcp`.
- ✔ Expected attribution: LCN2 and DUOX2 epithelial, OSM myeloid and IL11 in inflammatory fibroblasts; replication of the
  attribution in the second dataset; identical spatial results with another gene list.

**M12 Cell composition** (equivalent to tumour purity). Deconvolution of the bulk cohorts with the M11 reference.
For each gene: does the change persist after adjusting for composition, or is it explained by the arrival of inflammatory cells?
- ✔ Neutrophil and lymphocyte markers that go up in bulk are marked "composition"; the change of the epithelial control
  genes persists after the adjustment.

**M13 Discovery of new candidates.** Same screen as in the kidney atlas: up in several cohorts, dominant cell type, few
publications in UC, no clinical drug, tractable, low expression in vital organs (HPA and GTEx
proteome), and surviving the composition adjustment. Lists by compartment (epithelium, stroma, immune).
- ✔ Counts by status; the positive controls of M8 do not appear as "new".

### Block C: independent layers and pathways

**M14 Genetics and independence.**
- GWAS of IBD and UC via Open Targets: most likely causal gene (L2G) and colocalisation with eQTL; if possible, with colon
  eQTL.
- Protein: Mendelian randomisation with plasma pQTL from public summary statistics. Tissue proteomics of UC is scarce
  (small studies); this is stated explicitly and it is used only as support.
- Disease activity (replaces survival): correlation with the endoscopic score and histology
  in the cohorts that have it.
- Perturbation (optional): published CRISPR screens in human T lymphocytes.
- Continuous convergence v3, separate target and biomarker profiles, and sensitivity to the weights with 1,000
  reweightings.
- ✔ 0 unresolved evidence; the M8 evaluation is repeated with v3 and the difference is recorded.

**M15 Pathway layer** (what is new compared with the kidney atlas).
- Pathway activity (PROGENy) and transcription factor activity (CollecTRI) per sample and per cell type.
- Cell-cell communication (LIANA): ligand-receptor pairs of inflamed against healthy, with their spatial confirmation.
- Pathway ranking: a pathway scores when several of its genes converge in expression, genetics, cell type and response
  to drugs.
- `pathway-mcp` and new agent `pathway-agent`.
- ✔ The IL-23/Th17 pathway, TNF and the integrin axis of intestinal lymphocytes appear among the top pathways.
  Each pathway of the report cites its evidence records.

**M16 Response to treatments.**
- UNIFI: ustekinumab against placebo, with a gene × arm interaction (like IMmotion in the kidney atlas); PURSUIT: golimumab;
  infliximab and vedolizumab.
- Genes and pathways associated with response to each drug, always as an association with its adjusted p.
- Pathways that stay active in non-responders.
- `applied-agent` adapted: treatments, immune composition and safety in vital organs for blocking antibodies or
  antibodies that remove cells.
- ✔ At least one published response signature is reproduced (for example the infliximab one in GSE16879); it is stated which
  genes do not separate the arms.

### Block D: robustness and closing

**M17 Replicates and agent benchmark.** Three independent `/report` runs (Jaccard of the target list)
and the single-agent against multi-agent benchmark with the same protocol as the kidney atlas (quality, cost and time),
with structured output and coverage step.
- ✔ 0 unsupported claims in all runs; Jaccard recorded; cost and time table.

**M18 Complete report and cleanup.** Tabs equivalent to those of the kidney atlas (Candidates, Expression, Cells & space,
Discovery, Pathways, Treatment, Genetics & validation, Literature & drugs, Network, Agent benchmark, Methods) with
plain-language explanation, a "?" button on each panel and a menu by category. Repository cleanup: remove
intermediates, adjust `.gitignore` and check that `run-all` still works.
- ✔ Valid report (0 broken citations), no console errors, no horizontal scroll on mobile; `uv run pytest` green;
  clean `run-all`.

## Definition of done
M0–M18 passed, `uv run pytest` green, the report generated with real data, evaluated in `evals/results.md` and with
the final verification at 0 unsupported claims. If the quota runs out half way, save the state in PROGRESS.md and
continue from that milestone in the next window.

## Out of scope
Crohn's disease (a possible later extension with UNITI, GSE112366), internal data of any company, the
presentation and any claim of experimental validation.
