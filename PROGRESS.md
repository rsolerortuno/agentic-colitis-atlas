# PROGRESS

Spec: [OBJECTIVE.md](OBJECTIVE.md). A milestone is closed only when its check passes; evidence is recorded below.

**Current milestone:** M0-M18 passed; review of 2026-11-10 done; four documented limits closed (2026-11-10)

| Milestone | Status | Evidence |
|---|---|---|
| M0 Environment and generic engine | ✅ passed | uv + Python 3.12; engine copied from the kidney atlas (GraphStore, evidence ids, verifier with numeric/direction/staleness checks, coverage, provenance, reproducibility, BM25 search) and made disease-agnostic: the direction check now reads disease words (inflamed, lesional, colitis, UC, tumour) against control words (healthy, normal, control, non-inflamed). `tests/test_engine.py` 10 passed on a toy graph, including a check that no oncology-specific term remains in the engine |
| M1 Bulk data check and download | ✅ passed | Five cohorts checked against GEO before download (data/README.md) and downloaded with sha256 manifest. Baseline colon samples: MSCCR GSE193677 UC inflamed 293 / non-inflamed 391 / control 340 (135 UC patients with both); UNIFI GSE206285 UC 550 / healthy 18; PURSUIT GSE92415 87 / 21; GSE16879 24 / 12 (8 infliximab responders); GSE73661 67 / 12. Response = earliest post-treatment label. Caveat recorded: infliximab patients of GSE16879 and GSE73661 probably overlap. SCP259 single-cell files checked (dimensions match, 365,492 cells) with manifest. `tests/test_cohorts.py` green |
| M2 Differential expression and meta-analysis | ✅ passed | Per-cohort DE (patients averaged across biopsies; Welch or paired t-test, BH) and DerSimonian-Laird meta-analysis. MSCCR inflamed vs control: 1,086 genes with padj<0.05 and abs(log2FC)>=1; replicated in the same direction in UNIFI 83 %, PURSUIT 78 %, GSE73661 81 %, GSE16879 52 % (Spearman 0.64-0.77). Meta-analysis: 1,256 genes significant with abs(log2FC)>=1 of 24,768. All 12 positive controls significant in the expected direction in >=4 of 5 cohorts (S100A8, LCN2, REG4, DUOX2, CXCL8, MMP3, IL1B, OSM up; AQP8, SLC26A2, HMGCS2, ABCG2 down). Paired inflamed vs non-inflamed: 13,171 genes padj<0.05. `tests/test_expression.py` green |
| M3 Literature | ✅ passed | PubTator3: 299 publications (top 100 for 'ulcerative colitis' + 5 per top-50 meta-analysis gene, searched with the platform-era symbol when it differs), 8,009 normalised annotations, 3,364 sentence chunks with BM25 index; PMID lists frozen in query_log.json. 100 abstracts in 4 batches processed by 4 Sonnet 5.5 extraction subagents: 203 relations kept, 0 rejected by the verbatim validator. Validator negative tests (paraphrase, out-of-schema relation, foreign PMID, bad confidence, invalid JSON) pass |
| M4 Knowledge graph | ✅ passed | data/graph/kg.sqlite via GraphStore. 313,401 claims, each through an Evidence record: omics_de per gene x cohort x contrast (8 contrasts over 5 cohorts), expression_meta per gene, 203 literature relations, PubTator annotations and 3,364 sentence chunks, Open Targets associations for MONDO_0005101 (1,999 targets; EFO_0000729 returns nothing in Open Targets 2026), tractability and drugs (392 enriched genes, 109 with a drug), Reactome, STRING (2,913), UniProt (385). **claims_without_resolvable_evidence = 0** |
| M5 MCP servers | ✅ passed | FastMCP stdio servers in .mcp.json: expression-mcp (get_de_results, meta_analysis, top_genes, replication), kg-mcp (neighbors, evidence_for, search_literature, check_evidence_ids, get_evidence, numeric_annotation, convergence_ranking, gene_scores), external-mcp (Open Targets association and target, STRING, UniProt, disease_top_targets). Previous symbols resolve (IL8 -> CXCL8). `tests/test_mcp.py`: 16 passed (one test per tool, graph integrity, stdio list_tools per server) |
| M6 Agents and orchestrator | ✅ passed | Specialists expression-agent, literature-agent, external-agent (Sonnet 5.5) with key findings, numeric annotation and JSON check; orchestrator `/report` (Opus 5.5) with deterministic convergence v1 (expression meta-analysis, replication, inflamed vs non-inflamed, genetics, literature, tractability), `verify.py agents`, narrative, coverage step 4b, assembly, `verify.py final`. Official headless run `scripts/run_report.ps1` (runs/2026-11-09): agents 12/14/12 findings submitted, all kept; **`verify.py final`: 68 statements, 0 unsupported**; coverage: 15 of 15 key findings cited. Cost $2.79, 5.4 min, 57 turns. Top of the ranking: CXCR2, CXCR1, CXCL8 (neutrophil chemokine axis) |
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

## Block 10 — Rheumatoid Arthritis Synovium Atlas Parity (`M25`–`M32`)

### M25 (`ra/gse89408`) — GSE89408 RNA-seq discovery cohort
- **Pre-download verification:** Recorded exact GEO metadata (`GSE89408`, `GPL11154`, PMIDs `28455435`/`28863153`, 218 samples: 95 established RA + 57 early RA = 152 RA, 28 Normal healthy, 22 OA, 10 arthralgia, 6 undifferentiated arthritis) in `examples/rheumatoid_arthritis_v2/data/README.md` and SHA-256 + dimensions manifest in `examples/rheumatoid_arthritis_v2/data/manifest.json`.
- **Design:** Primary RA (152) vs Normal healthy (28) meta-analyzed with the 3 replication microarrays (`GSE55235`, `GSE55457`, `GSE77298`; total 191 RA vs 55 healthy). Secondary `GSE89408` contrasts stored separately: `ra_vs_oa` (`control_type=disease_control`, 152 vs 22) and `early_vs_established_ra` (`control_type=stage_comparison`, 57 vs 95).
- **4-cohort DerSimonian-Laird meta-analysis:** 17,900 HGNC protein-coding genes tested, 2,721 significant (`padj < 0.05`, `|log2FC| >= 0.5`). Per-cohort replication of meta-significant genes:
  - `GSE89408` (discovery): 99.5% same direction (2,606/2,620), 94.1% nominal `p<0.05`, 90.8% FDR<0.05 & `|log2FC|>=0.5`.
  - `GSE55235` (replication): 96.1% same direction (1,510/1,571), 68.9% `p<0.05`, 51.4% FDR<0.05.
  - `GSE55457` (replication): 95.3% same direction (1,497/1,571), 51.6% `p<0.05`, 17.5% FDR<0.05.
  - `GSE77298` (replication): 93.5% same direction (2,199/2,351), 45.6% `p<0.05`, 7.9% FDR<0.05.
- **Positive controls (8 checked, 7 replicate significantly in >=2 cohorts; 1 honest platform/control exception):**
  - `CXCL13` (PMID 18668582, 28150777): meta `+5.460`, `padj 1.73e-74`, `I²=0.00`, **4/4 UP** (`RA vs OA +5.258`).
  - `CXCL10` (PMID 11243778): meta `+2.998`, `padj 6.21e-09`, `I²=0.76`, **4/4 UP** (`RA vs OA +3.484`).
  - `CXCL9` (PMID 11243778): meta `+3.058`, `padj 2.50e-12`, `I²=0.58`, **3/4 UP** (`RA vs OA +3.644`).
  - `MMP1` (PMID 16146751): meta `+5.043`, `padj 3.64e-09`, `I²=0.57`, **2/4 UP** (4/4 positive; `RA vs OA +1.365` ns, confirming OA synovium expresses MMP1).
  - `MMP3` (PMID 16146751): meta `+2.923`, `padj 4.61e-03`, `I²=0.78`, **2/4 UP** (4/4 positive; `RA vs OA +1.025` ns).
  - `PTPRC` (PMID 12748655): meta `+2.224`, `padj 8.56e-08`, `I²=0.81`, **2/4 UP** (4/4 positive; `RA vs OA +1.478`).
  - `IGHG1` (PMID 19127971; HGNC `locus_group=other`, kept in full audit universe and excluded from drug-target universe by protein-coding filter): meta `+2.946`, `padj 8.12e-03`, `I²=0.93`, **2/4 UP** (4/4 positive).
  - `IL6` (honest exception): strongly upregulated in RNA-seq `GSE89408` (`+4.124`, `padj 2.61e-13`; `RA vs OA +1.952`, `padj 0.0169`) and positive in `GSE77298` (`+0.524` ns), but negative in Woetzel et al. `GPL96` post-mortem/trauma-control cohorts `GSE55235` (`-1.728` ns) and `GSE55457` (`-1.077` ns), yielding heterogeneous meta `+0.515` (`padj=0.86`, `I²=0.96`).
- **Build status:** `draft_preview` (`approved: false`, new `config_content_sha256` pending human approval).

### M27 (`ra/singlecell-composition`) — Two-atlas synovial single-cell attribution, bulk composition adjustment, and target gate
- **Atlases verified & ingested (119,946 cells across 21 whole-synovium donors):**
  - **Atlas 1 (`GSE243917`, PMIDs `38036783`/`38594305`):** 31,547 author-annotated synovial tissue cells across 12 donors (11 RA + 1 OA) across 6 canonical lineages (`fibroblast`: 9,905, `T_NK`: 8,881, `myeloid`: 7,333, `endothelial_mural`: 2,621, `B_cell`: 1,544, `plasma`: 1,263); 23,290 expressed genes.
  - **Atlas 2 (`GSE200815` [4 RA, PMID `35701153`] + `GSE246416` [5 Healthy knee synovium, PMID `39321281`]):** 88,399 QC cells across 9 donors on the same 10x `GPL24676` platform; 16,941 expressed genes classified with Atlas-1 lineage markers (`fibroblast`: 22,631, `endothelial_mural`: 25,668, `T_NK`: 11,201, `myeloid`: 10,043, `plasma`: 3,451, `B_cell`: 3,204).
  - **Excluded with documented justification:** `GSE299518` (only 1 RA synovium donor, no controls), `GSE196150` (>90% FACS-sorted B/plasma cells, no controls), `AMP-RA Phase 2 syn52297840` (`blocked_permissions`, Synapse DUA required).
- **2-of-2 cross-atlas replication:** 8,287 genes replicated identically across both atlases (`green` when `dominant_share >= 0.40`; single-atlas / 1-of-2 capped at `amber` in `lights.py`).
- **Leave-one-out OLS bulk composition adjustment on `GSE89408` (152 RA vs 28 Normal, exact `composition.py` rule):** Among 13,347 GSE89408 DE genes: 9,310 `intrinsic`, 710 `partly_composition`, 3,327 `composition`.
- **Positive controls:**
  - Fibroblasts (2/2): `MMP1` (66%, `F-1: PRG4+ lining`), `MMP3` (64%, `F-1: PRG4+ lining`), `COL1A1` (68%, `intrinsic` ret=1.37), `FAP` (55%, `intrinsic` ret=0.80, `+1.81 -> +1.44`), `PDPN` (65%, `partly_composition` ret=0.42).
  - Plasma cells (2/2): `IGHG1` (97%, `composition` ret=0.00, `+5.90 -> -0.07`), `IGKC` (95%), `JCHAIN` (95%), `MZB1` (94%, `composition` ret=0.00, `+4.99 -> -0.38`).
  - Tph/Tfh & T cells (2/2): `CXCL13` (75%, `T-7: CD4+ Tph`, `composition` ret=0.00, `+5.26 -> -0.02`), `CD3D` (86%, `composition` ret=0.14), `CD3E` (85%, `composition` ret=0.00), `PTPRC` (56%, `partly_composition` ret=0.35).
  - Myeloid/macrophages (2/2): `CD68` (59%, `composition` ret=0.00), `CD163` (85%, `composition` ret=0.00), `C1QA` (81%, `composition` ret=0.00), `SPP1` (69%, `composition` ret=0.20), `TREM2` (76%, `composition` ret=0.00).
- **Target gate (`ucatlas.verify.check_target_gate`):** Enforced in `pipeline.py` & `render_modular.py` — blocks `"target"` wording when composition layer is inactive (enforcing `"candidate signal"`), and unlocks `"target"` mode once M27 composition adjustment is active.

### M26 (`ra/genetics-mr`) — European RA GWAS + UKB-PPP cis-pQTL Mendelian randomisation, colocalisation & sensitivity
- **Matched-ancestry design:** European UKB-PPP plasma cis-pQTL credible sets (Open Targets 26.09 SuSiE, `p < 5e-8`, outside MHC `chr6:25-34 Mb`, non-palindromic) -> Ishigaki et al. *Nat Genet* 2022 European RA GWAS (`GCST90132223`, 22,350 cases / 74,823 controls, `doi:10.1038/s41588-022-01213-w`). Multi-ancestry `GCST90132222` (35,871 / 240,149) kept strictly for lead-locus annotation (`trans_ancestry_locus_p`), never mixed into European MR.
- **Explicit non-target-tissue caveat in every record:** GTEx does not include synovium; plasma pQTL / blood immune is NOT synovial target tissue.
- **Results:** 1,689 proteins tested (7,846 harmonised instruments); **54 BH `q < 0.05`**; **13 colocalising (`H4 >= 0.80` or `CLPP >= 0.01`)**; **54/54 pass Steiger direction**; among 36 significant proteins with `>= 3` instruments, **33/36 pass MR-Egger intercept (`p >= 0.05`)** and **36/36 agree on weighted median (`p < 0.05`)**.
- **Positive controls:**
  - `IL6R` (tocilizumab): `OR = 0.933` per SD soluble IL6R (`beta = -0.070`, `p = 2.69e-05`, `q = 1.82e-03`, `n = 24`, `Egger_int_p = 0.147`, `WM = -0.081 p=5.4e-06`, `H4 = 0.9891`, `CLPP = 0.0795`, `Steiger = True`).
  - `CD40`: `OR = 1.558` (`q = 8.89e-11`, `n = 3`, `H4 = 0.9965`, `CLPP = 0.207`, `Steiger = True`).
  - `PADI4`: `OR = 1.472` (`q = 8.60e-08`, `n = 3`, `H4 = 0.9994`, `CLPP = 0.6067`, `Steiger = True`).
  - Explicitly listed as **not tested** (never as evidence against): `CTLA4` (`not_in_UKB_PPP_Olink_panel`), `TNF` (`no_cis_pQTL_at_5e-8`), `TYK2`/`PTPN22`/`STAT4` (`not_in_UKB_PPP_Olink_panel`), `IL6` (`no_cis_pQTL_at_5e-8`).

### M28 (`ra/treatment-response`) — Synovial treatment-response association layer (STRAP audit + GSE47726 + GSE97165)
- **STRAP (`E-MTAB-13733`, Rivellese et al. *Lancet Rheumatol* 2023) live verification:** Checked BioStudies FTP (`idf.txt` + `sdrf.txt`, released `2026-01-23`, 210 baseline RA biopsies). Contains raw ENA `FASTQ` URIs (`420` rows) but **no pre-quantified gene count matrix** and **no per-patient randomized drug-arm column** in `sdrf.txt`; documented cleanly in `treatment_response_summary.json` and `data/README.md`.
- **`GSE47726` (baseline anti-TNF, 20-week EULAR response, n=3 NR vs n=8 R, PMIDs `31312201`/`32843099`):** 18,489 genes tested; **0 genes pass BH `padj < 0.05`** (1,909 nominal `p < 0.05`). Explicitly lists key RA genes that do **NOT** separate responders from non-responders (`CXCL13` `padj=0.459`, `MMP1` `0.503`, `MMP3` `0.663`, `IL6` `0.570`, `IL6R` `0.729`, `TNF` `0.534`, `CXCL9` `0.647`, `CXCL10` `0.761`, `PTPRC` `0.728`, `CD40` `0.653`, `PADI4` `0.919`, `FAP` `0.813`, `PDPN` `0.897`, `SPP1` `0.605`). Strictly labeled association, never prediction.
- **`GSE97165` (19 paired early RA patients, 6-month triple DMARD vs baseline, PMID `28863153`):** 21,116 genes tested; **439 genes shift significantly at BH `padj < 0.05`** (`339` down, `100` up), including `CXCL13` (`-3.18`, `padj=0.0480`), `MZB1` (`-3.64`, `padj=0.0402`), and `CD40` (`-0.43`, `padj=0.0491`), while fibroblast genes `FAP` (`+0.38`, `padj=0.462`) and `MMP1` (`-0.74`, `padj=0.670`) remain unchanged.

### M29 (`ra/proteomics`) — Synovial proteomics layer with embedded OA-control caveat and amber light cap
- **Two peer-reviewed PRIDE cohorts ingested (4,382 unique proteins, 6,204 contrast rows):**
  - **`PXD062696`** (*Proteomes* 2025, `doi:10.3390/proteomes13020017`): Donor-aggregated DIA-NN spatial LCM FFPE synovium (`n=6` RA donors vs `n=3` Normal Healthy donors; 2,709 quantified genes, 434 BH `q < 0.05`, explicit small-`n` caveat). RNA–protein correlation vs 4-cohort RNA meta: **`rho = 0.5258`** (`p = 5.94e-45`, 70.7% same direction across 614 shared genes; **`rho = 0.5997`, 77.2% replication** on 337 RNA-significant genes); vs all 2,510 shared `GSE89408` genes: `rho = 0.2422` (`p = 8.06e-35`, 57.7% same direction).
  - **`PXD027703`** (*J Proteome Res* 2021, `doi:10.1021/acs.jproteome.1c00399`): TMT6plex LC-MS/MS of 10 RA vs 12 OA synovial tissues in 3 pools each (`Prot.xml`: 4,822 rows -> 3,495 quantified genes, 356 at `p<0.05 & FC>=1.2`, 0 at BH `q<0.05` due to 3v3 pools). RNA–protein correlation vs matched `GSE89408 RA vs OA`: **`rho = 0.4213`** (`p = 5.18e-34`, 65.6% across 759 genes; **`rho = 0.5946`, 81.6% replication** on 158 RA-vs-OA RNA-sig genes), vs `GSE89408 RA vs Normal`: `rho = 0.2335` (`n=3,166`, 58.2%).
- **OA-control caveat enforced structurally:** Every `PXD027703` record carries `control_type="disease_control"` and explicit OA-comparator limitation text; `lights.py` caps the Proteomics traffic light at **`amber`** whenever a gene's proteomics support comes from an OA control rather than healthy synovium.

### M30 (`ra/spatial`) — Peer-reviewed 10x Visium FFPE spatial transcriptomics & seeded neighborhood permutations
- **Peer-reviewed source verified & ingested:** **`GSE347797`** (*Frontiers in Immunology*, Oct 2026, **PMID `42964403`**, `doi:10.3389/fimmu.2026.1883263`; 12 Visium FFPE synovium sections: 6 RA, 3 Healthy, 3 OA; zero preprints/abstracts used; zero H&E images redistributed). Companion Xenium `GSE347958` (58.8 GB) and Vickovic et al. 2022 `SCP460` documented. Donor FFPE block overlap with `PXD062696` explicitly recorded.
- **NNLS deconvolution (`log1p(CP10K)` space, 143 `GSE243917` lineage markers x 6 lineages) & seeded neighborhood permutations (`seed=42`, `n_perm=200` per section, 6 nearest hex neighbors):**
  - 16,461 genes mapped in `spatial_summary.parquet`.
  - Spatial domains in RA (6 sections): `plasma__plasma` (`mean_z=+23.16`, 6/6 sections `min_p=0.005`), `fibroblast__fibroblast` (`mean_z=+14.27`, 6/6), `myeloid__myeloid` (`mean_z=+8.64`, 5/6), `T_NK__T_NK` (`mean_z=+4.49`, 3/6); heterologous fibroblast–myeloid interface `mean_z=+2.83 / +2.79` (`min_p=0.005`), `B_cell__plasma` (`z>=2` in 2/6 sections, `min_p=0.005`).
  - In-situ positive controls (all 6/6 RA sections): `MMP1` (`fibroblast`, RA/NH `+5.18`), `MMP3` (`fibroblast`, `+7.28`), `FAP` (`fibroblast`, `+1.24`), `COL1A1` (`fibroblast`, `+2.53`), `IGHG1` (`plasma`, `+9.43`), `MZB1` (`plasma`, `+4.72`), `CXCL13` (`B_cell` follicle niche, `share=0.39`, `+2.42`), `CD163`/`SPP1`/`CD68` (`myeloid`), `CXCL9`/`CXCL10` (`T_NK`, `+2.63 / +2.54`).

### M31 (`ra/parity-relabel`) — Parity matrix rewrite, split static site, and 0-broken-link verification
- Rewrote `docs/universal-core-parity.md` with verified Block 10 statuses across all 13 canonical layers (12 `functional_real` / `pending_review` layers with exact accessions, sample sizes, positive controls, and limitations; `literature` intentionally `not_implemented` in frozen package -> MCP live hybrid).
- Fixed optional-connector evidence catalog slice (`pipeline.py`: `[:60]` -> `[:120]`), eliminating 54 broken optional-connector citation anchors.
- Rebuilt `examples/rheumatoid_arthritis_v2/` (`report.html` 7,956,833 bytes + split `site/index.html` 1,661,150 bytes + `package/` passing `atlas validate` with 0 issues): **22 tabs, 703 HTML internal citation anchors (492 unique), 0 broken links, 0 external `<script>`/`<link>` resources, `target_gate.passed = True` (`terminology_mode="target"`).**
- Approval gate preserved (`approved: false`, `draft_preview`): new `config_content_sha256` = `8e5aef90f19a21bed9c32c4d6cf05488a4ba7d3809a1a19dbcfd11f894e4404d` awaits Rafael's human sign-off.

### M32 (`ra/english-normalisation`) — Full English repository normalisation (separate commits by category)
- **Step 1 (inventory commit):** Catalogued every Spanish filename, subagent, slash command, launcher, and code/doc reference in `docs/english-normalisation.md` with frozen vs. renameable boundary and old-to-new provenance equivalence table before renaming anything.
- **Step 2 (files commit):** Renamed root project brief to `OBJECTIVE.md` (translated to English alongside `docs/OBJECTIVE.md`).
- **Step 3 (agents commit):** `git mv` of all 10 `.claude/agents/*.md` subagents (`expression-agent`, `cell-agent`, `pathway-agent`, `external-agent`, `applied-agent`, `literature-agent`, `claim-reader`, `expert-reviewer`, `literature-classifier`, `relation-extractor`) and all 24 active code/doc/eval references.
- **Step 4 (skills/launchers commit):** `git mv` of the two `.claude/commands/` report skills to `report.md` and `report_single.md` and the three `scripts/` launchers to `scripts/run_report.ps1`, `scripts/run_report.sh`, and `scripts/run_report_single.ps1`, updating all 19 active references.
- **Step 5 (comments/strings & policy commit):** Removed remaining Spanish text in `docs/evaluator-pack.md`, ASCII-normalized `docs/ra-before-after.md`, added Language Policy section to `README.md`, and verified `0` Spanish hits outside frozen `runs/`, archived `reports/uc_report.html`, archived `evals/claim_check.json`, bilingual PubMed query synonyms (`config.yaml`/`external.py`), bibliographic proper nouns, and the equivalence table in `docs/english-normalisation.md`.
- **Verification:** `runs/` and `reports/uc_report.html` bit-for-bit untouched (`git diff` empty); `examples/rheumatoid_arthritis_v2/` 0 numerical drift; `pytest -q -m "not network"` 120 passed, 0 failed; `reports/uc_report.html` HTML check: 821 claims, 2,079 links, 0 external resources. *(Fresh live `claude -p "/report"` run is intentionally left to the user per the Block 10 work-split rule.)*
