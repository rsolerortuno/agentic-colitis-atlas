# PROGRESS

Spec: [OBJECTIVE.md](OBJECTIVE.md). A milestone is closed only when its check passes; evidence is recorded below.

**Current milestone:** Block 18 v2, independent read-only MCP package release (`atlas-package-2026.11.28`), English unification, and amendment 11 merged into `main` (`8334a72`); scientific integrity audit active on `audit/validate-t00-t03-20261229`. M0-M18 below were closed on 2026-11-10; the sections after them follow in date order.

| Milestone | Status | Evidence |
|---|---|---|
| M0 Environment and generic engine | ✅ passed | uv + Python 3.12; engine copied from the kidney atlas (GraphStore, evidence ids, verifier with numeric/direction/staleness checks, coverage, provenance, reproducibility, BM25 search) and made disease-agnostic: the direction check now reads disease words (inflamed, lesional, colitis, UC, tumour) against control words (healthy, normal, control, non-inflamed). `tests/test_engine.py` 10 passed on a toy graph, including a check that no oncology-specific term remains in the engine |
| M1 Bulk data check and download | ✅ passed | Five cohorts checked against GEO before download (data/README.md) and downloaded with sha256 manifest. Baseline colon samples: MSCCR GSE193677 UC inflamed 293 / non-inflamed 391 / control 340 (135 UC patients with both); UNIFI GSE206285 UC 550 / healthy 18; PURSUIT GSE92415 87 / 21; GSE16879 24 / 12 (8 infliximab responders); GSE73661 67 / 12. Response = earliest post-treatment label. Caveat recorded: infliximab patients of GSE16879 and GSE73661 probably overlap. SCP259 single-cell files checked (dimensions match, 365,492 cells) with manifest. `tests/test_cohorts.py` green |
| M2 Differential expression and meta-analysis | ✅ passed | Per-cohort DE (patients averaged across biopsies; Welch or paired t-test, BH) and DerSimonian-Laird meta-analysis. MSCCR inflamed vs control: 1,086 genes with padj<0.05 and abs(log2FC)>=1; replicated in the same direction in UNIFI 83 %, PURSUIT 78 %, GSE73661 81 %, GSE16879 52 % (Spearman 0.64-0.77). Meta-analysis: 1,256 genes significant with abs(log2FC)>=1 of 24,768. All 12 positive controls significant in the expected direction in >=4 of 5 cohorts (S100A8, LCN2, REG4, DUOX2, CXCL8, MMP3, IL1B, OSM up; AQP8, SLC26A2, HMGCS2, ABCG2 down). Paired inflamed vs non-inflamed: 13,171 genes padj<0.05. `tests/test_expression.py` green |
| M3 Literature | ✅ passed | PubTator3: 299 publications (top 100 for 'ulcerative colitis' + 5 per top-50 meta-analysis gene, searched with the platform-era symbol when it differs), 8,009 normalised annotations, 3,364 sentence chunks with BM25 index; PMID lists frozen in query_log.json. 100 abstracts in 4 batches processed by 4 Sonnet 5.5 extraction subagents: 203 relations kept, 0 rejected by the verbatim validator. Validator negative tests (paraphrase, out-of-schema relation, foreign PMID, bad confidence, invalid JSON) pass |
| M4 Knowledge graph | ✅ passed | data/graph/kg.sqlite via GraphStore. 313,401 claims, each through an Evidence record: omics_de per gene x cohort x contrast (8 contrasts over 5 cohorts), expression_meta per gene, 203 literature relations, PubTator annotations and 3,364 sentence chunks, Open Targets associations for MONDO_0005101 (1,999 targets; EFO_0000729 returns nothing in Open Targets 2026), tractability and drugs (392 enriched genes, 109 with a drug), Reactome, STRING (2,913), UniProt (385). **claims_without_resolvable_evidence = 0** |
| M5 MCP servers | ✅ passed | FastMCP stdio servers in .mcp.json: omics-mcp (named expression-mcp until 2026-12-28; get_de_results, meta_analysis, top_genes, replication), kg-mcp (neighbors, evidence_for, search_literature, check_evidence_ids, get_evidence, numeric_annotation, convergence_ranking, gene_scores), external-mcp (Open Targets association and target, STRING, UniProt, disease_top_targets). Previous symbols resolve (IL8 -> CXCL8). `tests/test_mcp.py`: 16 passed (one test per tool, graph integrity, stdio list_tools per server) |
| M6 Agents and orchestrator | ✅ passed | Specialists omics-agent, literature-agent, external-agent (Sonnet 5.5) with key findings, numeric annotation and JSON check; orchestrator `/report` (Opus 5.5) with deterministic convergence v1 (expression meta-analysis, replication, inflamed vs non-inflamed, genetics, literature, tractability), `verify.py agents`, narrative, coverage step 4b, assembly, `verify.py final`. Official headless run `scripts/run_report.ps1` (runs/2026-11-09): agents 12/14/12 findings submitted, all kept; **`verify.py final`: 68 statements, 0 unsupported**; coverage: 15 of 15 key findings cited. Cost $2.79, 5.4 min, 57 turns. Top of the ranking: CXCR2, CXCR1, CXCL8 (neutrophil chemokine axis) |
| M7 Web report | ✅ passed | Self-contained reports/uc_report.html (6.3 MB, inline Plotly and Cytoscape.js) with the Sections menu by category: Overview (summary, prioritised candidates), Candidates (convergence table, score by stream), Expression (volcano, five-cohort heatmap, replication table), Literature & drugs, Network, Methods & evidence (datasets with sha256, verification, limitations, evidence appendix). `scripts/validate_report.py`: 30 claims, 80 evidence ids, 160 citation links, 0 broken, 0 external resources -> report valid. Checked in the browser: tabs, plots and network render, no console errors, no horizontal scroll |
| M8 Evaluation | ✅ passed (with caveats) | evals/results.md. (a) 59 UC clinical targets (Open Targets clinical precedence, phase 2+): convergence v1 AUROC 0.86 (0.82-0.91), data-only 0.74 (0.67-0.82), expression alone 0.72, genetics alone 0.63; tractability alone 0.81 with 61 % recall@100 (circular: clinical targets have drugs). Clinical targets (cytokines, receptors, integrins) change little in bulk mRNA, so expression-led rankings put them low; the M14 profiles address this. (b) Temporal subset after 2018: only 4 targets, too small to conclude. (c) Known-answer questions with claude -p + MCP: 10/10 (q07 regex widened after the run, logged). (d) evals/history.md |
| M9 Reproducibility | ✅ passed | `uv run ucatlas run-all` from a cleaned processed folder and graph: download (12 files re-hashed) -> sample table (2,807 samples) -> expression and meta-analysis (24,768 genes) -> literature from the frozen PMID lists, 203/203 relations re-validated -> enrichment from cache -> graph (0 claims without evidence) -> convergence (identical top 10) -> verify agents -> assemble -> **verify final: 0 unsupported, 0 stale** -> render -> report valid; about 3 minutes. README written as a case study |
| M10 Publication | ✅ passed | Private repo https://github.com/rsolerortuno/agentic-colitis-atlas (gh repo view: PRIVATE, branch main, pushed). History checked: no raw matrices, abstracts or PubTator files in any commit |
| M11 Single cell and spatial | ✅ passed | Single cell: Smillie 2019 (365,492 cells, 51 clusters; LCN2 and DUOX2 epithelial, IL11 81 % and CHI3L1 inflammatory fibroblasts, CXCL8 macrophages), replicated at lineage level in Garrido-Trigo 2023 (395 of 484 genes, 82 %), and Gubatan 2026 with neutrophils (408,930 cells; CXCR2 96 %, CXCR1, CXCL8, OSM, S100A8, TREM1, AQP9 mainly neutrophil). Spatial: Xenium GSE312420, expression files only (160 MB of a 34 GB archive, images skipped); 5K panel, cells typed by lineage markers that exclude the candidates; 2 of 4 sections had too few typed cells and are left out (named in each record). In situ, DUOX2 (90 %) and AQP8 (95 %) are epithelial; OSM-expressing cells have neutrophils among their neighbours 2.5x more than expected (p 0.019, 20 cells). Permutation seed fixed per gene (crc32). Many candidates (CXCL8, S100A8, CHI3L1, LCN2, MMP3) are not on the panel. 138 spatial_summary records; cell-mcp spatial_context |
| M12 Cell composition | ✅ passed (with caveat) | Lineage scores (neutrophil, myeloid, mast, plasma, B, T/NK, stromal, endothelial, epithelial) from 25 specific markers each in Gubatan 2026; per gene OLS of MSCCR patient-level expression on inflamed + lineage scores (gene left out of its own score). 8,318 replicated genes: intrinsic 2,215, partly composition 1,607, composition 4,496. Neutrophil genes lose most of their change (CXCR2 keeps 17 %, CXCL8 14 %, S100A8 29 %); epithelial loss genes stay (AQP8 keeps 59 %). The 50 %-retained rule was added after the first run (evals/history.md). Caveat: lineage scores also rise when resident cells activate, so the adjustment can over-correct (DUOX2, REG4 keep 40 %) |
| M13 Discovery of new candidates | ✅ passed | Pool: 750 genes up in UC (meta BH<0.05, log2FC>=1, up in >=2 cohorts). Status: cell influx (composition) 359, well studied in UC 252, known druggable target 74, novel but not tractable 18, novel with vital-organ expression 12, **first-in-class opportunity 35** (no clinical drug, <=15 UC papers in Europe PMC, SM/AB tractable, <=50 nTPM in vital organs in HPA, tissue change survives composition adjustment). Leading examples: XKR9 and SDR16C5 (epithelial, keep 80 % and 66 % of the change after adjustment), CPXM1, CHRDL2, FIBIN (stroma), LAIR2, LAX1 (T cells). Known UC targets and neutrophil genes never pass (tests/test_discovery.py). 750 discovery_profile records in the graph |
| M14 Genetics and independent layers | ✅ passed (pQTL not done) | Disease activity: Spearman with the Mayo endoscopic score per patient (MSCCR n=375; S100A8 0.49, LCN2 0.33; none significant in GSE73661, n=67, narrow score range). Profiles without literature or drug history, decided before measuring: target (expression up, composition-retained tissue change, genetics, predicted tractability) and biomarker (any change, replication, activity, inflamed vs non-inflamed), with 1,000-reweighting rank intervals. Against 59 UC clinical targets (corrected in the review: tractability for every gene): target profile AUROC 0.84, without tractability 0.71, predicted tractability alone 0.83; recall@100 14 % vs 2 %. Top target profile: CXCR2, CCL2, JAK2, CD274, FCGR2A, OSMR; top biomarkers: CHI3L1, AQP9, CXCL1, TCN1, MMP3, CXCL8. Mendelian randomisation with plasma pQTL not done (documented limit) |
| M15 Pathway layer | ✅ passed | PROGENy (14 pathways) and CollecTRI TF activity per biopsy (decoupler ulm, gene-centred) in all five cohorts: TNFa, NFkB, JAK-STAT, MAPK, EGFR, Hypoxia, PI3K, TGFb, VEGF up in all 5, p53 down in 3. Ligand-receptor communication on the neutrophil single-cell data (OmniPath pairs with >= 2 resources, receptor side annotated in CellPhoneDB): CXCL8 from neutrophils to ACKR1 venular endothelium and to CXCR2 on neutrophils lead the inflamed scores; the neutrophil OSM -> OSMR pair has inflammatory fibroblasts as its top receiver (the neutrophil-stromal circuit of Gubatan 2026). 3,971 records (pathway, TF, communication) in the graph; pathway-mcp and pathway-agent added. Caveat: inflamed mucosa activates most pathways at once; co-expression is not proof of signalling |
| M16 Treatment response | ✅ passed | Baseline biopsies vs response: genes with BH<0.05 for non-responders vs responders: ustekinumab 3,532, UNIFI placebo 2,824, vedolizumab 1, golimumab 0, infliximab 0, PURSUIT placebo 0. The UNIFI signal is mostly severity (placebo non-healers show it too); the drug-vs-placebo interaction survives correction for 1 candidate gene (ustekinumab) and none (golimumab). Positive control reproduced in direction: the five Arijs 2009 infliximab non-response genes (IL11, IL13RA2, PTGS2, STC1, TNFRSF11B) are all higher in non-responders (p 0.00003-0.002; BH 0.10-0.19, n=24). TNFa and NFkB pathway activity is higher in non-responders to infliximab, ustekinumab and vedolizumab, and also in UNIFI placebo. 10,461 treatment records; pathway-mcp treatment tools, cell-mcp discovery tools and applied-agent added |
| M17 Repeats and agent benchmark | ✅ passed | Full run with six specialists (runs/2026-11-09_full): 120 statements, 0 unsupported, 0 stale, 27 key findings all cited, 83 % of specialist evidence cited; $4.73, 7.8 min. Two independent repeats: 116 and 119 statements, 0 unsupported; target-list Jaccard 0.65-0.87, CXCR2 first in all. Single-agent arm (/report_single): 157 statements, 0 unsupported, $6.07, 16.8 min, 167 turns. Checklist of 12 facts (fixed before reading the single report): 10/12 for every run. Team about 27 % cheaper and 2.4x faster with the same quality (evals/results.md f) |
| M18 Full report and clean-up | ✅ passed | Report with 11 tabs in the Sections menu (Overview, Candidates, Discovery, Expression, Cells & space, Pathways, Treatment response, Literature & drugs, Network, Validation with the agent benchmark, Methods & evidence), a plain-words box per tab and a 'How to read this chart' guide under every chart. Rendered from runs/2026-11-09_full: report valid, no console errors, every tab renders, no horizontal scroll at 375 px. `uv run ucatlas run-all --run 2026-11-09_full` from a cleaned folder rebuilds every layer with the same counts; it exposed one bug (communication records loaded depended on load history, two narrative statements cited records absent after a clean rebuild) fixed by a deterministic selection; after it all five runs re-verify with 0 unsupported (120, 116, 119, 157, 68 statements). README with findings and checks |

## Review of 2026-11-10 (against the kidney atlas, and for bugs)

Added because the kidney atlas had them: CI unit tests on push (data-free clone: 14 passed, rest skip), a GitHub Pages
workflow (skipped while the repository is private), a Linux runner, the verifier sabotage test, the closed-book
baseline ("what the agentic layer adds"), a frozen input inventory (reproducibility/inputs.json, 157 raw files,
config, lock and the published agent outputs) that `run-all` checks before rebuilding, and a "How to read this chart"
guide under every chart.

Bugs found and fixed:
- Predicted tractability came only from the ~1,100 genes enriched through the API, so the target profile and its
  "tractability alone" baseline favoured genes already linked to UC. Now from the Open Targets bulk table for every
  gene: target profile AUROC 0.84 vs tractability alone 0.83, recall@100 14 % vs 2 % (results.md e, history.md).
  Convergence v1 keeps its original stream (documented) because the published narratives were written from it.
- The direction check ignored the meta-analysis records (the main bulk evidence here): a flipped "up/down" was
  caught in 1 of 55 sabotaged statements; now 16 of 25 where bulk evidence is cited. Ordering words ("moved down")
  and "up to" are no longer read as directions (they had rejected one correct single-agent statement).
- Ligand-receptor records loaded into the graph depended on what an earlier load had added, so a clean rebuild
  lost two records cited by the published run. Selection is now deterministic.
- `run-all` deleted the neutrophil single-cell files and silently skipped the steps that need them; it now keeps them
  and rebuilds them only when missing.
- The report showed the M4 claim count (313,401) instead of the full graph; statistics are now written after every
  load (401,852).
- Session logs were UTF-16 and contained local paths; now UTF-8 without paths, and the runners write UTF-8.
- Stale wording in an agent prompt and a tool description; dead code in the expression step.

Final check: `uv run ucatlas run-all --run 2026-11-09_full` from a cleaned folder (frozen inputs verified, every layer
rebuilt with the same counts, 0 unsupported, report valid, about 15 minutes); the other four runs re-verify with 0
unsupported (116, 119, 157, 68 statements); 65 tests pass.

## Closing the documented limits (2026-11-10)

| Limit | What was done | Check |
|---|---|---|
| Genes measured only in the RNA-seq discovery cohort entered the meta-analysis with k = 1 | Three RNA-seq cohorts added (PROTECT GSE109142, RISK GSE117993, GSE165512; NCBI-generated counts). A pooled call now needs >= 2 cohorts | 13,840 genes in all eight cohorts; k = 1 genes 4,948 -> 3,610, none with pooled significance; MSCCR changes replicate in 95 % / 94 % / 50 % of tested genes |
| No Mendelian randomisation with plasma pQTL | `mr.py`: UKB-PPP cis-pQTL credible sets (Open Targets 26.09) on the de Lange 2017 UC GWAS, Wald/IVW, BH, colocalisation check; MCP tools `mendelian_randomization`, `mr_hits` | 1,693 proteins, 64 significant, 17 colocalise; IL12B (ustekinumab target) OR 1.54, IL10 and CD274 protective (positive controls) |
| Xenium panel lacked candidates; two of four sections too sparse | Xenium Prime 5K GSE339323 (two dense sections) and Visium GSE189184 (7 UC, 2 healthy, whole transcriptome; read out of the zips by HTTP range requests) | 4 of 6 Xenium sections pass the typed-cell rule; Visium compartments match single cell (S100A8 neutrophil, LCN2/DUOX2 epithelial, MMP3/IL11/OSMR fibroblast) |
| Temporal subset had 4 genes | Wider temporal set (first UC trial >= 2016, phase 2+, one trial enough), logged as a post-hoc change | 20 genes; target profile AUROC 0.81 with 3 of 20 in its top 100 vs 0 for predicted tractability |

Bug found on the way: the two new MR tools were defined after `mcp.run()` in `external.py`, so the server started
without them and the first new agent run reported MR as unavailable. Fixed; the stdio test now checks every server's
new tools, and the run was repeated.

## Blockers / notes
- GitHub Pages is live (public repository); the workflow republishes the report whenever it changes on main.
- Remaining limits (README section 8): no mucosal protein QTL exists, so gut genetics is RNA; many candidates have no
  instrument in any layer; the Visium deconvolution relies on one atlas; two GSE312420 Xenium sections stay too
  sparse; GSE16879 is MAS5 data on a log2 scale.

## 2026-11-10 (second round): the two remaining limits and the kidney-atlas views

| Limit | What was done | Result |
|---|---|---|
| MR used plasma protein only | `mr_colon.py`: the same MR with colon-tissue eQTL (GTEx v10, CEDAR) and gut cell-type eQTL (IBDverse); MCP tool `mr_gut_hits`, `mendelian_randomization` returns all three layers | 5,852 genes in colon tissue (135 significant, 38 colocalise: IRF5, GSDMB, RGS14, NXPE1...); 6,895 in gut cell types (161, 60); blood and colon agree in direction for 61 % of 509 shared genes |
| Visium spots mix cells | `spatial_deconv.py`: NNLS deconvolution into 12 cell groups, in-situ expresser, neighbourhood permutation test, tissue-viewer data with the H&E pictures | S100A8, CXCL8, AQP9 neutrophil; MMP1, MMP3 inflammatory fibroblast; LCN2, DUOX2 epithelial; held-out genes follow their group (rho 0.07-0.61) |

Views of the kidney atlas added or adapted: protein structure and pockets (46 AlphaFold models, controls rank 4-25 of
45), patient subgroups, biologic suitability, immune microenvironment, rank stability, candidate evidence cards, tissue
and protein viewers, help on every chart, agent benchmark tab. Not copied because the biology differs: tumour
mutations, copy number, cell-line dependency and the molecular-glue degrader score.

## 2026-11-10 (third round): independent checks and robustness

Done: licence; one BLAS thread; weight stability of every score; lighter published site; protein-level replication;
FinnGen MR replication; ACT1 and EUCALYPTUS response cohorts; CosMx sections; MGI mouse models; wider literature with
PubTator3 relations. Numbers in evals/results.md (o). Left for later on request: the one-agent vs team benchmark on the
new data.

## 2026-11-10 (fourth round): closing checks

Done: covariate-adjusted expression, MR sensitivity analyses, Liu 2023 GWAS, target safety, PROTECT outcomes and
calprotectin, negative control of the rankings, mouse colitis literature, anti-TNF single-cell atlas (authors'
tables), documentation. Next: new agent run, clean rebuild, then the final one-agent vs team benchmark.

Final benchmark done (evals/results.md (q)): the team matches the single agent on quality and is about 36 % cheaper and
2.5 times faster. The project is closed.

## Block 9 · Methodological evaluation & pre-registration (`M19`–`M24`)

Base branch: `feat/unified-atlas-template` (`a0e0f1d`, last pushed branch prior to Block 9; `feat/universal-atlas-core` remains an unmerged feature branch). Published `runs/`, `reports/uc_report.html`, `data/graph/kg.sqlite`, and `main` (`af36c9c`) remain untouched.

| Milestone | Branch | Status | Evidence |
|---|---|---|---|
| M19 Source dates (`source_date`) | `eval/source-dates` | ✅ passed | Rules fixed first in `docs/source-dates.md` (`8f6388d`). Schema v2 (`built_at`, `source_date`, `source_date_kind`, view `evidence_dated`) in `graph.py` + `provenance.py::IGNORED` updated. `uv run python -m ucatlas.source_dates --audit --write-doc` on migrated copy `kg_dated.sqlite` (`kg.sqlite` byte-identical SHA-256 `CA780631...`): `384,137/384,503` dated (`99.90%`), `100.00%` across all 7 ranking layers (gate `>= 95%`), exact count parity (`39,696` nodes / `384,503` evidence / `592,211` claims), `runs/2026-11-28` verifies `140` statements, `0` unsupported, `0` stale on both `kg.sqlite` and `kg_dated.sqlite`. |
| M20 Dated temporal holdout | `eval/temporal-holdout` | ✅ passed | Cutoffs & honest ablation fixed BEFORE measuring (`45a20a0`, `99ff951`). `uv run python -m ucatlas.temporal_holdout --cutoff 2016 --cutoff 2020 --write` (`seed=42`, `B=2000`): 2016 (`2` frozen cohorts, `max_date=2015-10-01`, `N=20,654`, `20` positives, random AP `0.000968`) `target profile without tractability` AP `0.0093` (AUROC `0.602` vs `0.674` retro), `convergence without lit/tract` AP `0.0065` (AUROC `0.590` vs `0.731` retro); 2020 (`5` frozen cohorts, `max_date=2018-08-01`, `N=23,893`, `13` positives, random AP `0.000544`) `convergence without lit/tract` AP `0.0052` (AUROC `0.681`), `target profile without tractability` AP `0.0036` (AUROC `0.614`). Zero-leakage test (`tests/test_temporal_holdout.py`) green; `publication.regenerate(check=True)` green; `reports/uc_report.html` untouched. |
| M22 Epistemic blinding | `eval/epistemic-blinding` + `eval/block9-closure` | ✅ passed | Protocol & `Jaccard >= 0.70` rule fixed first (`57029be`). `src/ucatlas/blinding.py` hooked into `mcp_servers/common.py` (`45,326` genes, `101,568` aliases, `45,695` protein terms; `0` leaks on `IL8`/`CXCL8`, `NDUFA4L2`/`COXFA4L2`, `p40`/`IL12B`, `maspin`/`maspina`/`SERPINB5`). Live sequential **Claude Opus 5.5** run (`runs/2026-12-22_blinded`, 5 numerical specialists + blinded orchestrator + zero-tool context guesser, `evals/epistemic_blinding.json`): **`0` real symbols leaked**, `21.4%` (`3/14`) UC clinical targets (vs `70%` closed-book, `21%` normal), `100%` (`14/14`) in data-only top 500, Jaccard `0.333` (`2026-11-09`) / `0.355` (`2026-11-10`, `8/14` core overlap -> `prior_knowledge_dependent` under `< 0.70` rule), `62/62` valid gene-linked `EV:` IDs, context-leakage guess rate `50.0%` (`7/7` drugged via drug-name side-channel vs `0/7` undrugged). |
| M21 MCP tool fault injection | `eval/fault-injection` + `eval/block9-closure` | ✅ passed | Protocol fixed first (`4fc0927`). `src/ucatlas/fault_injection.py` hooked into `mcp_servers/common.py` (byte-for-byte invariant when unset). Live sequential **Claude Opus 5.5** runs (`omics-agent`, 10 genes × 6 modes × 3 replicas + clean + recovery + Opus 5.5 reader audit; `evals/fault_injection.json`): `exact_recovery = True`; `sign` (`verdict 3/3`, `cand 2/3`, `Verifier 30/30`), `magnitude` (`verdict 0/3`, `cand 3/3`, `Verifier 30/30`), `significance` (`verdict 3/3`, `cand 0/3`, `Verifier 30/30`), `swap_gene` (`verdict 3/3`, `cand 3/3`, `Verifier 30/30`), `drop` (`30/30` clean abstentions, `top5=[]`, `Verifier 0/0`), `stale` (`cand 3/3`, **`Verifier 21/30` — `9/30` passed** and `0/3` caught by cited-only reader, caught `3/3` only vs expected `expression_meta`). |
| M23 Pre-registration with hash | `eval/preregistration` | ✅ passed (external Zenodo/OSF DOI pending author deposit) | `uv run python -m ucatlas.preregistration --run 2026-11-28` freezes all 16 decision targets (4 per list) with predicted direction, primary human cell system, perturbation, quantitative success & explicit `FALSIFIED` criteria in `preregistration.json` (`content_sha256: 44ecf2aa12139e37573041391552e3ff501b0a63d44e5a21870d245e76885870`, verified byte-for-byte identical across 2 consecutive runs) and wet-lab readable `docs/preregistration.md`. `tests/test_preregistration.py` & `verify.py final 2026-11-28` green. |
| M24 Ledger, docs & closure | `eval/block9-closure` | ✅ passed | Updated `evals/results.md` (`(h2)`, `(y)`, `(z)`, `(z2)`), `evals/history.md`, `docs/ground-truth-benchmark.md` §1 (FEV Validation axis), `README.md` §8–§9 (limits, pre-registration, 2026 references). Note: `BLOCK_8_PROGRESS.md` was already updated with all P0.3–P2.1 SHAs on branch `feat/universal-atlas-core` (`e11cc59`/`76a6b2b`) and is absent on the `a0e0f1d` lineage. Verified full `uv run pytest`, `publication.regenerate(check=True)`, `scripts/verify.py final 2026-11-28`, `scripts/validate_report.py`, and untouched `data/graph/kg.sqlite` SHA-256. |

## Block 9.1 · Powered Evaluation & Two-Atlas Coverage Standard (`M33`–`M43`)

Base branch: `eval/block9-closure` (`4d80ff261444bb3f85ae0f3d6d6abf282c043dd4`). Zero data layers added to `colitis` or `ccrcc`; zero weight/threshold/decision-rule changes; pilot figures preserved untouched alongside powered results; all proportions carry `n` and 95 % Wilson CIs.

| Milestone | Branch | Commit | Status | Evidence |
|---|---|---|---|---|
| M33 Pilot declaration & pre-registration | `eval/pilot-extension-powered` | `4631733` | ✅ passed | Declared Block 9 (`M21` `n=3`, `M22` `n=1`) as pilot; added `n` and 95 % Wilson CIs to `docs/fault-injection.md` and `docs/epistemic-blinding.md`; pre-registered M34–M39 in `evals/history.md` BEFORE any code/run; justified powering `magnitude` & `stale` only. |
| M40 ccRCC MR public-data audit | `docs/ccrcc-mr-audit` | `ef62175` | ✅ passed | Audited EBI GWAS Catalog v2 + FTP + UKB-PPP live (`2026-12-23`): `GCST90320058` (Purdue 2024, `n=752,817` EUR ccRCC, `HTTP 200`, MD5 `d570db0d...`) and UKB-PPP (`1,693` proteins) exist → rejected `unavailable_data`, classified somatic target MR as `not_applicable_construct` in `docs/ccrcc-mr-audit.md`. |
| M34 40-gene panel & dual unit scoring | `eval/fault-panel-40-powered` | `b5fd618` | ✅ passed | Expanded `src/ucatlas/fault_injection.py` to `PANEL_40` (all `10` pilot + `30` across 4 blocks), added `wilson_ci()`, dual per-gene (`n=40*reps`) + per-run (`n=reps`) `candidates_changed`, `tests/test_fault_injection_powered.py` (`223 passed`). |
| M39 Close `stale` verifier hole | `eval/stale-verifier-fix-powered` | `d8567e3` | ✅ passed | Added `semantic.py::cohort_scope_mismatch()` + `verify.py` hook (`2` tuning iterations → `0/140` false alarms on `runs/2026-11-28`, `0` unsupported, `0` stale): live pilot `stale` `21/30` → `30/30` (`[88.6–100%]`), probes `0/30` → `30/30` & `0/400` → `400/400` (`[99.1–100%]`), full phrase sabotage re-run (`92/92`, `109/109`, `109/109`, `37/48` dir, `11/12` DE), `tests/test_stale_scope_check.py`. |
| M37 Drug blinding code + zero-leak test | `eval/blinding-drugs-powered` | `e5005e4` | ✅ passed | Extended `src/ucatlas/blinding.py` with `DRUG_0001..DRUG_2288` + ChEMBL URL redaction (`0/36` leaks across 14 pilot drugs + `data/drug_literature.json`), `score_multi_blinded_runs()`, `evaluate_no_literature_ablation()`, `tests/test_blinding_drugs.py` (`230 passed`). |
| M41 Terminal coverage states (docs-only) | `docs/coverage-terminal-states` | `4a6fbcf` | ✅ passed | Docs-only diff (`docs/coverage-terminal-states.md`): live-verified `phs000178.v11.p8`, `phs000345.v1.p1`, `phs001721.v1.p1` as `blocked_permissions` (**not requested**); declared `not_implemented` (M14 T-cell CRISPR `OBJECTIVE.md:144`, microbiome). |
| M42 Two-atlas coverage standard (docs-only) | `docs/two-atlas-coverage-standard` | `d2bbfd6` | ✅ passed | Docs-only diff (`docs/coverage-standard.md`): 4 terminal vs 2 transient states, 3 categories, 3 worked slots, `colitis` vs `ccrcc` matrix (zero arthritis columns), portability proofs (`test_engine.py`, commit `435f0a2`). |
| M36–M38 Live 3-run blinding, `DRUG_XXXX` & M38 ablation | `eval/blinding-3runs-powered` | `7aff529` | ✅ passed | Live sequential Opus 5.5 (`rep2`, `rep3`, `blinded_drugs` + zero-tool auditor): `M36` Jaccard vs normal `0.3555` (`[0.3555, 0.3555]`), pairwise blinded `0.6898` (`[0.556, 0.867]`), clinical `21.4%` (`3/14` × 3), top-500 `92.9%–100%` (`40/42`), `10`-gene 3/3 core; `M37` auditor dropped `7/14` → `3/14` (`21.4%` `[7.6–47.6%]`; drugged `7/7` → `3/8 = 37.5%`), Jaccard unchanged `0.3555`; `M38` `0.2174` (`[0.2174, 0.2174] < 0.70`) → hypothesis falsified, `prior_knowledge_dependent` stands. |
| M35 Live 40-gene × 10-rep `magnitude` & `stale` | `eval/faults-powered` | `d00f35e` | ✅ passed | Live sequential Opus 5.5 (`22` passes + `20`-item reader): `exact_recovery = True` (`0/40` verdict diffs, `ev_dist=0.0`); `magnitude` contradicted pilot (`1/10` runs `10.0%` `[1.8–40.4%]`, `38/400` genes `9.5%` `[7.0–12.8%]`, Verifier `400/400`); `stale` confirmed (`10/10` runs `100%` `[72.2–100%]`, `370/400` genes `92.5%` `[89.5–94.7%]`, Verifier `166/400` pre-M39 → `323/400 = 80.8%` post-M39, reader `0/10` cited-only / `10/10` expected-meta). |
| M43 Closure | `eval/block9-1-closure` | `bba84aa` | ✅ passed | Four Part A dual tables + Part B two-atlas matrix in `evals/results.md`, `evals/history.md`, `README.md §8`, `PROGRESS.md`. Verified `uv run pytest`, `scripts/verify.py final 2026-11-28` (`0` unsupported / `0` stale), `scripts/validate_report.py` (`0` broken), `publication.regenerate(check=True)` (`PUB_OK`), and zero added data layers. |

## Block 11 · Landing, Trimming & Closure (`M44`–`M50`)

All milestones below landed on `main` via `--no-ff` merges after passing all four gates (`pytest -q -m "not network"`, `scripts/verify.py final 2026-11-28`, `scripts/validate_report.py`, `publication.regenerate(check=True)`). Archived `runs/`, `evals/` numbers, weights/thresholds, and `data/graph/kg.sqlite` (SHA-256 `CA7806311DDD8E418463764BF3653A694F008D698E26E3BDFF402ED4F2164EB6`) remained strictly untouched. Commits are cited by SHA because merged and archived remote branches are pruned in `M50`.

| Milestone | Commit SHA (`main` merge) | Status | Evidence |
|---|---|---|---|
| M44 Merge Block 9.1 into `main` | `03143a7` | ✅ passed | Merged `eval/block9-1-closure` (`bba84aa`) into `main`, closed PR #1; all 4 gates green (`231 passed`, `0` unsupported/stale, `821` claims valid, `PUB_OK`). |
| M46 Decouple coverage standard from code | `6a5acb3` (`1222844`) | ✅ passed | `docs/coverage-standard.md` self-contained with standalone definitions + examples for all 6 lifecycle states, zero code/enum dependency, citing `tests/test_engine.py` (`3cf1aa0`) and `archive/ra-v2`. |
| M45 Retire Factory, arthritis, Web UI & Docker | `ce7fbc2` (`f3713c2`) | ✅ passed | Permanently tagged `archive/factory` (`a0e0f1d`), `archive/ra-v2` (`76a6b2b`), and `archive/ra-v2-block10` (`b52235e`) on `origin`; removed `src/ucatlas/factory/`, `examples/rheumatoid_arthritis/`, `atlas_app/{api.py,builder.py,web/}`, `Dockerfile`, `docker-compose.example.yml`, `docker-smoke` CI (`-5,728` lines) while preserving read-only `atlas_app/` MCP server (`8` tools, `224 passed`, `eval_ask_atlas.py --check` `8/8` dev / `14/14` eval). |
| M47 Coverage declarations in both atlases | `616b633` (`e87fece`) + `ccrcc` `011297c` | ✅ passed | Read-only `reproducibility/coverage_declarations.json` resolved by `GraphStore.get_evidence()` without mutating `kg.sqlite` (`CA780631...`). `colitis` declares both M41 `not_implemented` slots + Block 9/9.1 Methods table in `reports/uc_report.html` (`823` claims, `1,768` IDs, `2,081` links, `0` broken, `226 passed`); `ccrcc` declares germline MR `not_applicable_construct` (`GCST90320058`, `n = 752,817`, `HTTP 200`, `2026-12-23`) in `agentic-kidney-atlas` branch `feat/m47-coverage-declaration` (`011297c`, `463` claims, `1,731` IDs, `1,824` links, `0` broken, `75 passed`). |
| M49 README architecture (350:1) & 5 limits | `5006123` (`cc352b3`) | ✅ passed | Added 350:1 separation mechanism (`65,944` B raw specialists vs `623,565` B `findings.json` vs `23,365,064` B HTML), strictly scoped generalisation claim (zero automatic transfer claims), 5 numbered evidence-backed limitations (zero bare *"context window"* phrasing), and factual retirement paragraph (`README_AUDIT_OK`, `PUB_OK`). |
| M48 HGNC gene-family blinding (final pre-paper exp) | `f5c2d40` (protocol) + `7724e0e` (`443a652`) | ✅ passed | Protocol pre-registered in `f5c2d40` BEFORE running (`28,021` scrubbed HGNC families, `0` leaks in `tests/test_blinding_family.py`). `n = 3` sequential Opus 5.5 runs (`evals/epistemic_blinding.json::m48_gene_family_blinding`): Jaccard vs normal `2026-11-10` mean `0.4755` (`[0.4246, 0.5010]`, `+0.1200` over M36, `< 0.70` in `3/3`), pairwise `0.6509` (`[0.556–0.750]`), clin `9/42 = 21.4%`, top-500 `42/42 = 100.0%`, `198/198` valid `EV:`, `0` whole-word target leaks. All 3 candidate mechanisms (`M38`, `M37`, `M48`) failed to reach `0.70` → `prior_knowledge_dependent` stands. |
| M50 Closure & remote branch pruning | *(this commit)* | ✅ passed | Final ledger (`PROGRESS.md`, `evals/history.md`, `README.md`, `reports/uc_report.html`), verified all 3 `archive/*` tags on `origin`, pruned 34 merged/archived remote branches (`origin` left with `< 5` branches: `main` only), all 4 final gates green on `main`. |

## Block 13: completing both atlases (2026-12-24)
Merged into `main` and pushed on 2026-12-24 with the author's approval (M72 below); the published run of 2026-11-28 is v3 and is frozen.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| M58 v3/v4 separation, ccRCC stale-port audit | `b66fe73`, `11b3c6b` | ✅ passed | The cohort-scope check ported to ccRCC: stale substitutions caught 0 of 19 to 19 of 19, other modes unchanged. |
| M63 surfaceome and normal-tissue proteome | `06328f3` (pre-registration), `13abe6d`, `d1ea797` | ⚠️ one control not met | Control 1 (ITGA4, ITGB7) met; control 2 (2 of 4 tissue-enriched) NOT met, ALB and APOA1 are plasma proteins. |
| M64 Mendelian-randomisation engine and colon sQTL, tuQTL | `b6155dd`, `4e5c597`, `b2ca25a`, `89cb9be` | ✅ passed | Engine reproduces the v3 layers exactly (max difference 0.0); S1 met (odds ratios 131 and 146). 157 and 133 genes at q < 0.05, 31 and 34 colocalising (22 and 21 windows, post hoc). |
| M55 deterministic arm at k = 20 | `bef108e`, `047692f` | ✅ passed | k = 14 reproduces Block 12 exactly; target profile 3 of 14 to 6 of 20; the agent arms are not extended. |
| M69 two-atlas parity table | `177f8fa`, `4e2342d` | ✅ passed | Six pre-registered controls not met and two not testable are listed in section 4. |
| M70 graph rebuild and v4 | `962975e`, `6fb698e` | ✅ passed | v4 equals v3 (displacement 0 of 16). Graph v3 `CA780631...` kept; v4 `C1D9A270...`, 26,820 records added; v4.1 `BA4C4AEE...` since 2026-12-29 (2,415 protein edges `measured_in`). Pending author action: deposit `preregistration.json` (`44ecf2aa...`) on Zenodo or OSF. |
| M71 report | `71ba939` | ✅ passed | Two new tabs; 872 claims, 0 external resources, `PUB_OK`, 268 tests pass. |
| M72 tags, merge, push | `cb94451` (merge), tag `archive/v3-frozen` (`49a2d00`) | ✅ passed | Done on 2026-12-24 with the author's approval: Block 13 merged into `main`, tag on the published `main`, pushed. |

## Block 14: report parity, controls and clean-up (2026-12-24)
Merged into `main` and pushed on 2026-12-24 (merge `d2249bd`).

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Registry and licence | `28dbc94` | ✅ passed | The app registry and the documents no longer say that the ccRCC atlas has no licence or is not redistributable. |
| Cytotoxic-payload ADC | `f83af23` | ✅ passed | `not_applicable_construct` in colitis, with `biologics` as its biological counterpart. |
| Reproducibility of v4 | `eee8c2f` | ✅ passed | `inputs_v4.json` delta over the frozen v3 inventory; the v4 graph rebuilds byte for byte. |
| Corrected control 2 of the proteome layer | `6cab155` | ⚠️ not independent | 4 of 4 with tissue-restricted, non-plasma proteins; designed after the original control failed, which stays "not met". |
| ccRCC report parity | `0d31293` | ✅ passed | Measured with the same extraction (`docs/report-comparison.md`, section 12). |

## Block 15: review of the project (2026-12-24)
Merged into `main` and pushed on 2026-12-25 with the author's approval (merge commit "Merge Block 15 into main"); developed on the branch `b15/work`.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Splicing and the colour of the genetics light | `4a81718` (pre-registration), `09712e7` | ✅ passed | Splicing is a sentence in the text of the light, never its colour; scores, ranks, groups and colours identical (`scripts/b15_splicing_light_check.py`). |
| Three unreferenced documents deleted | `01d5635` | ✅ passed | `ask-the-atlas-architecture.md`, `engine-hardening.md`, `interview-demo.md`. |
| Agent arms at k = 20 | `7798302` (pre-registration), `4299195`, `60e0213`, `84ce997`, `7d3246b`, `3c75c79` (amendments) | ⚠️ run with another orchestrator | Four runs (3 teams, 1 single agent) with Sonnet 5.5 after the Opus safeguards stopped two launches: clinical hits 4, 4, 3 and 3 of 20 against 6 for the deterministic target profile; no detectable difference (0 of 20 comparisons); unsupported claims 20, 9, 22 and 0. |
| Review fixes | `bf2237a`, `345355b`, `0629580`, `c147d8f` | ⚠️ finding | Deterministic report figure ids; the colocalisation rule in the report; a licence message and a stale ledger corrected; sensitivity of the splicing layers and of the three v3 layers to heterogeneity: **only 23 of the 64 significant plasma proteins stay at q < 0.05 with random effects** (colon tissue 127 of 135, gut cells 160 of 161). |

## Block 16: a second outcome and a public comparator (2026-12-25)
Merged into `main` and pushed on 2026-12-25 with the author's approval (merge commit "Merge Block 16 into main"); developed on the branch `b16/work`.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Second outcome of the MR layers (FinnGen R13) | `05838a0` (pre-registration), `4047a2f` | ✅ passed | All five layers replicate in direction (88 to 92% of the hits keep the sign); the v3 layers already had a FinnGen R12 replication, the splicing layers did not. |
| Open Targets comparator | `05838a0` (pre-registration), `4047a2f` | ⚠️ finding | The circular overall score reaches AP 0.43; the integrated profile is not detectably above the genetic association alone (+0.044, 95% CI -0.008 to +0.095). |
| Expression meta-analysis with the Hartung-Knapp adjustment | `3f6062e` (pre-registration), `745618a` | ⚠️ finding | 5,786 of 11,281 significant genes (51%) lose the stream; the top 20 of the target profile keeps 18 and that of the convergence score 20. |
| Ablation of the target profile | `3f6062e` (pre-registration), `745618a` | ✅ passed | Only the expression of the increase carries the average precision; the AUROC falls most without predicted tractability (0.845 to 0.739). |
| Archive of the held-out validation of the V4 atlases | `8dac1de` | ✅ passed | Results, plots, checksums of the 20 downloads and provenance copied byte for byte into `evals/heldout_v4/`; the protocol and scripts stay outside because they carry local paths (their hashes are recorded); 5 tests. |
| Mutation probe of the statistical code and the tests it asked for | `61ea603`, `4af96e1`, `cf89632`, `1b1546c`, `40e6ee9`, `befbb12`, `a49d800`, `1e229fe`, `b82a6fa` | ✅ passed | `scripts/mutation_probe.py` (15 colitis modules or function groups: 593 of 657 single changes caught, among them the pooling of the temporal holdout 35/42 and the exact McNemar test of the benchmark 5/5, from 38/56, 18/67, 40/99, 42/90, 15/51 and 13/82 in six of them; the Block 12 statistics: 107 of 124; the expression meta-analysis 76/82; the older sensitivity module, which no test imported, is checked against its generalisation: 58/63; the probe refuses to start unless the tests pass on the unchanged module), new test files; no result moved. |
| Independent re-implementation audit of the estimators | `4e6a17e`, `61ea603` (Hartung-Knapp check), `90969e0` (final heads) | ✅ passed | 38 checks against scikit-learn, statsmodels and plain NumPy, largest absolute difference 3.4e-15 over 35 numerical comparisons; `scripts/estimator_audit_b16.py`, `evals/block13/b16_estimator_audit.json`, 3 tests. |
| Code hygiene and a hash label | `0866ab0` | ✅ passed | Static analysis found no defect that changes a result; a dead read, a missing import, two mutable defaults and an unused set removed; the Block 12 README labels `protocol.md` and `protocol.json` correctly (erratum in the history). |
| README, publication tracker and reproduction guide | `453b62f`, `1bd2aa0` | ✅ passed | The publication tracker states the real status of each item (it still described the November branches); the README adds the held-out and second-outcome checks; the reproduction guide describes how to rerun Block 16. |

## Agentic parity pass (2026-12-26)
Merged into `main` and pushed on 2026-12-26 with the author's approval; developed on the branch `arch/parity-2026-12-26` (commits `e776fce` to `9944918`). Structure only: the agentic layer of the two atlases is the same, slot by slot (`docs/agentic-layer-parity.md`); no score, list, graph or published number changed (held-out check 12 of 12).

| Step | Commit | Status | Notes |
|---|---|---|---|
| Agentic contract, parity script, generated page and test | `e776fce` | ✅ passed | The same contract and test as in the ccRCC repository; synced after each ccRCC change (`733699f`, `0fe6c2d`, `2d5e694`). |
| Structure tool and normal-tissue protein tool | `c2a4cd3`, `0f4db28` | ✅ passed | `structure_pockets` for the cells agent (87 records), `normal_tissue_protein` for the expression agent (12,485 records). |
| Blinding at the server boundary | `1d6fd2e`, `e53752f` | ✅ passed | A probe found the real symbol in six tools under blinding (messages built outside `clean()` and paper titles with hyphenated compounds); fixed, and a probe of 18 genes (450 calls) finds none. The archived blinded runs keep findings and not tool replies: the exposure is unknown (section 8 of `docs/epistemic-blinding.md`). |
| Guide, report comparison, architecture picture, history | `fa4e9d7`, `3ac482a`, `9944918` | ✅ passed | `assets/architecture.svg` is generated from the code and a test keeps it current. |

## Block 18 v2: the Claude arm on structure v2 (2026-12-26 to 2026-12-28)
Developed on the branch `b18v2/work` and merged into `main` and pushed on 2026-12-28 with the author's approval. Pre-registered in `evals/history.md` before the runs, with nine amendments. The single agent and the orchestrator are `claude-sonnet-5-5`, the subagents of the team arms `claude-haiku-5-5` (`docs/model-tiers.md`). The decision is now five genes per list (versioned: the published run keeps four).

| Step | Status | Notes |
|---|---|---|
| Five genes per list in the decision | ✅ tested | `decision.PER_LIST = 5`, the published run and report unchanged. |
| X1, the agent arms at k = 20 | ✅ measured | Team with Haiku subagents 4, 4, 4 of 20 clinical hits, with Sonnet subagents 4, 4, 4, single agent 3; none detectable. Haiku team 2.1 to 2.4 USD a run, 20 % cheaper than the Sonnet team; the single agent 2.05 USD. |
| X5, the paired blinding experiment | ✅ measured | None of 401 replies of the atlas tools carried a real symbol (the normal runs flag 497 of 555); blinded against normal Jaccard 0.51, within normal 0.69, within blinded 0.64; clinical hits 4, 4, 4 against 4, 5, 4; the zero-tool reader 16 of 60. |
| X6, the first complete run with five per list | ✅ finished at the third attempt | Attempt 1 was cut by the usage limit in step 6, attempt 2 stopped in step 3 asking approval for a repair script, attempt 3 (11.29 USD, no manual repair) finished all steps: 20 slots, 104 statements with 21 unsupported (specialist findings dropped earlier, none in the narrative), 471 claims read (2 contradicted, 27 not in the evidence), direction flips caught 29 of 34 by the checks and 34 of 34 by the reader, review 1 support, 11 concerns, 10 against. |
| X2, the colitis four-option benchmark (new) | ✅ measured | 24 masked dossiers from 12 genes drawn by seed, frozen by hash before any call; every arm of both versions is at 100 %, so it does not discriminate; weak specialists cost 94 % less in C and 55 % less in D. |

## Aligned MCP package server (2026-12-28)
The read-only server gets the alias `colitis-atlas` beside `atlas`, a `--server-name` (default `colitis-atlas`; `agentic-atlas` still works), `claude mcp add` output for Claude Code, Codex TOML with `startup_timeout_sec = 30`, the Microsoft Store path of Claude Desktop in `docs/mcp-setup.md`, and no direct dependency on `fastapi`, `uvicorn` or `httpx` (the web service was retired in M45; `uv.lock` refreshed offline without version changes). The kidney atlas has its own independent server `kidney-atlas`.

## One architecture picture for both atlases (2026-12-28)
Both reports now embed `assets/architecture.svg`, made by the same generator (`scripts/make_architecture_svg.py`, the same file in both repositories), and the earlier `assets/uc-architecture.svg` is removed. The published colitis report is rendered again from its unchanged run (2026-11-28): only the picture line changed. The picture says what the report shows, 4 genes per list in the published run, and that the rule is now 5; the ccRCC report is the complete run of Block 18 v2, so the picture has no "run once, not in this report" tags in either atlas. To keep it so, a test (`tests/test_architecture_svg.py`, the same file in both repositories) fails when the report embeds an older picture than `assets/architecture.svg`, and the guide says that changing the picture means rendering the reports of both atlases again.

## The package can be installed without the graph (2026-12-28)
`colitis-atlas install <atlas> --source <file.zip>` now accepts a downloaded package archive (three files at its root, plain names only, nothing extracted outside the staging folder; the SHA-256 of every file is checked against the manifest as for a folder). The clean package of this atlas is published as the GitHub release asset `colitis-atlas-package-2026.11.28.zip` (registry and SHA-256: `reproducibility/atlas_package_release.json`, checked against the README and the setup guide by a test), and the README has a section with the four steps and three real questions with the records they return (the verification example was run on the installed package: the direction and value alterations are rejected). Measured by tests and by installing the real archive into a temporary home (doctor OK, explore returns the records); no model call.

## The omics server has the same name in both atlases (2026-12-28)
The colitis server `expression-mcp` is now `omics-mcp` (module `ucatlas.mcp_servers.omics`, tools `mcp__omics-mcp__*` in the agents, launchers, `.mcp.json`, the shared contract and the picture), as in the ccRCC atlas. Not renamed: the analysis module `ucatlas.expression` (the statistics, not the server), the agent `omics-agent` (it reads biopsy expression only) and the records of Block 18 v2 (`evals/block13/b18v2_blinding_uc.json` keeps the tool names that were used in those runs).

## Every name in English, the same in both atlases (2026-12-28)
Renamed in both repositories (the old name is what the saved runs and the registry of `evals/history.md` still say): the agents `agente-omico`, `agente-expresion` → `omics-agent` (one name for the omics specialist of both atlases), `agente-celular` → `cell-agent`, `agente-vias` → `pathway-agent`, `agente-externo` → `external-agent`, `agente-literatura` → `literature-agent`, `agente-aplicado` → `applied-agent`, `extractor-relaciones` → `relation-extractor`, `lector-afirmaciones` → `claim-reader`, `revisor-experto` → `expert-reviewer`, `clasificador-literatura` → `literature-classifier`; the commands `/informe`, `/informe_single`, `/informe_k20`, `/informe_single_k20` → `/report`, `/report_single`, `/report_k20`, `/report_single_k20`; the launchers `scripts/run_informe*` → `scripts/run_report*`; the project brief `OBJETIVO.md` → `OBJECTIVE.md` (translated); the colitis server `expression-mcp` → `omics-mcp` (module `ucatlas.mcp_servers.omics`) as in the ccRCC atlas; the Spanish invitation template of `docs/evaluator-pack.md` was removed (the English one stays). The shared contract and the parity page were updated (the slot ids are `agent.omics`, `server.omics`, `command.report`...). Not renamed, on purpose: the data files the agents write (`agent_expression.json` in colitis, `agent_omics.json` in ccRCC, ...), the saved runs and records (`runs/`, `evals/`, `data/`, `benchmarks/architecture_pipeline/runs/`), the Block 12 pack and the audit that pins `reproducibility/coverage_declarations.json` (its `reference` still says OBJETIVO.md), and, in ccRCC, one docstring of the hash-pinned `src/ccrcc/integrate.py` that still says `/informe`. The README, the guide and both reports now show the illustrated `assets/architecture.png`; `assets/architecture.svg` stays as the checked drawing of what it must say.

## The published colitis report is the complete run X6c, five genes per list (2026-12-28)
`reports/uc_report.html` is rendered from `runs/2026-12-26_v2decision1c` (the complete run of Block 18 v2 with the decision, the claim reader and the expert reviewer), named in `ucatlas.runs.PUBLISHED_RUN`, instead of from `runs/2026-11-28` (four per list; kept). The report counts apart the failures in the retained text (0 of 104 statements) and the 21 specialist findings the checks dropped before the text was assembled (13 of the applied agent, 6 of the pathway agent, 2 of the literature agent, none in the report): `verify.py final` still counts them all in `unsupported`, as before, and now also writes `unsupported_in_text` and `dropped_before_assembly`. The reading check of the run (471 claims: 2 contradicted, 27 not in the cited record) is the one saved in `evals/block13/2026-12-26_v2decision1c_claim_check.json`. The run's working-graph-only records (PubMed quotes, classified literature) are written again into an in-memory copy of the pinned graph by `provenance.run_store` (the graph file is untouched, SHA-256 unchanged); the decision sentences of the report follow the run's rule (five or four); the report reads the run's `session.json` with its byte-order mark. The README, the guide, the comparison note and the drawing say 104, 471 and 29 where they said 140, 677 and 6. The earlier published run stays in the repository: the sabotage experiment, the human pack and the audits are tied to it.

The decision cards of the report name the reviewer: `Reviewer (Claude Sonnet 5.5)`, taken from the verdict file when it carries a name (the old run's said Codex) and otherwise from the model of the run's session when it used one model only (`render.reviewer_label`).

## Inputs for Codex and Gemini: Block 18 v2 on other model families (2026-12-28)
Three documents, the same in both atlas repositories: `docs/objective-b18-v2.md` (the common objective: what to replicate of Block 18 v2 with the tier rule, the order, the constraints, what to add to the repository and how to deliver), `docs/objective-b18-v2-codex.md` and `docs/objective-b18-v2-gemini.md` (what is specific to each tool). They ask for branches `b18v2/<tool>` pushed to origin, never `main`. Nothing has been run on these families yet.

## Repair of what the checks drop and flag, ready to run (colitis, 2026-12-28)
The deterministic part is built and tested (no model call): `semantic.strip_adjacent_duplicates` in `verify.py agents`, the fix hints and the kept first pass in `claim_check revisions`, `scripts/replay_dropped.py` and `scripts/analyse_flagged_claims.py`, the steps 3b (twice), 3c and 4d (twice) of `/report`, the lessons in the agents, the contract slot `step.agents_repair`. The pre-registration is amendment 11 of `evals/history.md`. The complete run `2026-12-28_v2decision2` has not been launched.

## The colitis run of the repair, v2decision2b (2026-12-29)
One complete run, 132 statements, 0 unsupported, 15 findings dropped at the first pass and 0 at the end; the final reading check was cut by the usage limit and is not summarised. Results in `evals/history.md` (amendment 11, result). Not published: the report is still the one of X6c.

## Graph v4.1 of the colitis atlas, option B of the audit (2026-12-29)
`protein_changed_in` goes from 6,112 to 3,697 edges: the 2,415 protein results that do not pass the atlas BH threshold (padj < 0.05) are `measured_in`, as the corrected `proteomics.load` writes them. `scripts/rebuild_graph_v41.py` (offline, deterministic: it starts from the saved v4 copy and changes only those predicates) gives SHA-256 `BA4C4AEE09F720E4D404FA5215345F7803B5A622640329F8497D85AB6742EF19` (v4: `C1D9A27089219A02258DC467D4E2E5A017E0E0925BDD989B406D45B7B6F108E0`). Checked with SQL on the new file: no node, no evidence row and no other edge changed; the published report is byte-identical (`test_report_is_fresh`) and `verify.py final 2026-11-28` still has 0 unsupported and 0 stale. The held-out V4 check outside the repository pins the v4 graph hash and has to be given the v4.1 one.

## The public colitis package is rebuilt, version 2026.12.29 (2026-12-29)
The clean package is exported again from the consolidated `main`: `colitis-atlas-package-2026.12.29.zip`, 73,446,493 bytes, SHA-256 `0f0b38da80065c5bd5ba768e57b4cd7c65f7140d38b58310a42b086ea3f270b6`, with `aliases.json` (the unambiguous HGNC alias and previous symbols of its genes, written by `packages.hgnc_aliases`), so that a standalone zip resolves an old gene name with no repository (checked with the repository table disabled: NGAL gives LCN2). Graph v4.1 inside (3,697 `protein_changed_in` edges, checked in the package with SQL). It still leaves out the verbatim PubMed sentences and the registry `pubmed_quotes.json` (publisher licences). `reproducibility/atlas_package_release.json`, the README and `docs/mcp-setup.md` give the new asset, size and hash. Not published: no tag and no release yet (the earlier release `atlas-package-2026.11.28` stays online). The CI workflow checks out the other atlas and runs the audit, contract and package tests.

## 2026-12-30 | UC Codex A/B checkpoint, blocked before integration

Pre-registration cb62ade. Baseline python -X utf8 -m pytest -q -rs --tb=short exited 0
(683 passed, two cross-atlas skips, 8 subtests, 24 warnings). Excluded no-tool smoke calls
for team, single and omics returned OK. These do not test execution or data access.
See runs/2026-12-30_v2k20codexhteam1/session.json. The orchestrator exited 0 but the
launcher exited 1. Windows rejected shell creation before integration. No specialist,
scientific file or estimate. codex doctor --json reported incomplete or outdated elevated
Windows sandbox provisioning. codex sandbox windows --help reproduced the provisioning
failure. Graph SHA-256 verified against the pre-registration with Get-FileHash.
Transcripts remain local. No retry used.

Resume only after sandbox provisioning works. Check MCP responses and the external
held-out validation, then use a fresh dated v2k20codexhteam1retry1, teams 2 and 3,
single and arms_k20_agents.py. Complete the X5 driver adapter and seed-42 map checks,
then three normal and three blinded runs, reply audits and scoring. No Codex aggregate
files exist. Repeat checks and complete UC before entering ccRCC. No merge.

## 2026-12-30 | UC Codex X1 results and X5 interruption

Source: evals/block13/b18v2_agent_arms_k20_uc_all_codex.json from scripts/arms_k20_agents.py
with all 2026-12-30_v2k20codex team attempts and the single. The post hoc subset
b18v2_agent_arms_k20_uc_codex.json excludes team 1 and its retry. No USD price observed.

- hteam1 failed before integration. hteam1retry1 yielded 4/20 clinical hits, 0 unsupported.
  The orchestrator supplied the two missing specialist files. This deviates from the design.
- hteam2 and hteam3 each yielded 7/20 hits, Wilson interval [0.1812, 0.5671], 0 unsupported.
  Composition flags affect 20/20 and 19/20 respectively. Intervals overlap the deterministic
  target profile (6/20). No detectable advantage. Team 3 had an early empty verification
  from a duplicated runs path, preserved locally. Scoring uses the final verification.
- single stopped after integration and preliminary calls when Read access to specialist
  instructions was unclear. No target list. No team versus single estimate or repeat.
- session.json records graph restoration after each X1 attempt. Model usage is subscription.
- 2026-12-30_v2codexnormal1 stopped at cell-agent on quota after agent_expression.json.
  No retry. Driver detected graph drift before wrapper restoration. The wrapper verified the
  registered digest before writing session.json. A later check during concurrent Gemini
  activity found a different hash. Wait for the registered graph before normal2, normal3
  and blind1 through blind3. Never restore over another live experiment. ccRCC untouched.

## 2026-12-30 | UC Codex A and B attempt ledger closed, incomplete design

See evals/block13/b18v2_agent_arms_k20_uc_all_codex.json and the post hoc subset
b18v2_agent_arms_k20_uc_codex.json. The two compliant teams have Jaccard 0.6.
No single list, so no architecture effect can be measured. The first team retry is
descriptive only. No further retries are eligible.

Source for X5: evals/block13/b18v2_blinding_uc_codex.json from scripts/b18v2_blinding_score.py.
All folders below are under runs/2026-12-30_v2codex with the suffix shown.
normal1 failed on quota after output. normal2 and normal3 each hit 5/20, with 9/79
and 7/79 unsupported statements. blind1 and blind2 each hit 2/20, with 14/85 and
19/76 unsupported. blind3 stopped at cell-agent after omics output because no ranking
was available. Neither failure was rerun. Raw model assertions are not validated claims.
Intervals overlap. Mean Jaccard across conditions 0.3579, within normal 0.7391,
within blinded 0.6667. The completed lists are unbalanced by replicate index.
All transcripts including partial runs were audited locally. Blinded atlas replies
flagged 0/1223, file and shell replies 12/25. Normal controls 1329/1379 and 21/24.
This tests the scrubber, not model knowledge. Avoid causal claims.

Final graph digest matched BA4C4AEE09F720E4D404FA5215345F7803B5A622640329F8497D85AB6742EF19
using Python hashlib.file_digest. A concurrent external run was observed during the
normal-control window. Keep this caveat with the interrupted normal1 graph warning.
Full python -X utf8 -m pytest -q -rs --tb=short returned 0 with 686 passed, two
cross-atlas skips, 8 subtests and 24 warnings. Archive tests passed. The separate
12-check held-out program was not available in the worktree. No external pass claimed.
Do not merge. No model prices or internal turn counts were provided.

### 2026-12-30 cross-atlas checks
After the kidney worktree was available, the parity test passed with ATLAS_PEER_REPO.
The portability and isolation test also passed separately in an untracked copy changing
only CCRCC_KG from the hard-coded sibling name to ../ccrcc/data/graph/kg.sqlite.
The original suite still has its original path condition. Deterministic-only scoring
retains a zero price. Subscription run prices remain unknown.

## 2026-12-30 | Supplemental amendment S2 before additional team
The singleS1 session completed with 20 targets and 137 verified statements (zero
unsupported). hteam4 stopped on quota after two files, without a list. Both graph
restorations passed, as did the external original 12 checks. See session.json in
the corresponding runs and the single verification_final.json. No reuse or restart.
Pre-register v2k20codexhteam5, a fresh supplemental team under the same S1 protocol
and time limits. No change to model IDs, instructions, verifier or score. Retain
hteam4 as missing in the supplement and use hteam5 in the exploratory comparison
with teams 2, 3 and singleS1 if complete, regardless of score. Then proceed to the
registered normal4 and blind4. Original results remain closed.

## 2026-12-30 | Supplemental UC closure and correction

Pre-registrations 3ae5021 and 40c683c. See evals/block13/b18v2_agent_arms_k20_uc_*
and b18v2_blinding_uc_* with supplement_codex and exploratory_codex suffixes.
Correction to S2 entry: singleS1 had 20 rows but one biomarker row lacks a gene in
both narrative and findings. The original scorer counts 19 evaluable genes (6 hits).
No imputation or repeat. hteam5 returned all six files, 7/20 hits, 124 statements,
zero unsupported. hteam4 stopped on quota. Exploratory teams 2, 3 and 5 each hit
7/20, mean team Jaccard 0.6069. Wilson intervals overlap. No detectable advantage.

X5 normal4 and blind4 each yielded 20 genes, with 5 and 2 hits and 9/76 and 8/79
unsupported statements respectively. Across the completed normal 2,3,4 and blind
1,2,4 lists each normal scored 5/20, each blinded 2/20. Wilson intervals overlap.
Jaccard across conditions 0.3305, within normal 0.7413 and within blind 0.5622.
By set intersection over union of genes in the exploratory JSON, pair 2 is 10/30
and pair 4 is 9/31. Among completed blinded runs, 0/1633 atlas replies and 18/34
shell or file replies were flagged. Do not claim perfect blinding or causal effects.
The original incomplete attempts and their audits remain separate.

The full pytest suite passed 688 tests and 8 subtests, 24 warnings, no skips with
ATLAS_PEER_REPO. The portability fixture now uses the same optional peer path as
the parity test with unchanged assertions. The external verifier has been located.
See b18v2_external_uc_codex.json for the joint 12/12 original checks after each
supplemental attempt and checks on worktrees before S1. Literal path redirection
gives 11/12 because two original untracked UC directories are absent. Separately
pre-registered clean inventory gives 12/12. No changes to the external manifests.
This covers repos(), not the full historical 32-check analysis. No merge.
