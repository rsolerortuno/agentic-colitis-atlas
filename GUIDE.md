# Ulcerative colitis atlas — methods and results

[Back to the atlas overview](README.md)

## Contents

1. [Scientific background](#1-scientific-background)
2. [How the method works](#2-how-the-method-works)
3. [Data sources](#3-data-sources)
4. [Methods in brief](#4-methods-in-brief)
5. [Main results](#5-main-results)
6. [How the results were checked](#6-how-the-results-were-checked)
7. [Reproducing the analysis](#7-reproducing-the-analysis)
8. [Limits and open issues](#8-limits-and-open-issues)
9. [Repository map](#9-repository-map)
10. [Glossary](#10-glossary)

## 1. Scientific background

In ulcerative colitis the immune system attacks the inner lining of the colon, starting at the rectum. Inflamed
mucosa fills with immune cells from the blood, above all neutrophils; the epithelium loses its normal metabolism and
barrier; fibroblasts become inflammatory. Approved drugs block TNF (infliximab, golimumab), the gut-homing integrin
α4β7 (vedolizumab), IL-12/IL-23 (ustekinumab) or JAK and S1P signalling.

Two kinds of discovery matter here:

- A **target** is something a drug can act on. A good target changes in the diseased tissue itself (not only because
  other cells arrived), is made by the cells you want to reach, is reachable by a drug and, ideally, has human genetic
  support for a causal role.
- A **biomarker** is something you can measure to tell patients apart, for example to grade inflammation or predict
  who will respond.

A target and a biomarker need different evidence, so the project scores them separately. One trap is specific to
inflamed tissue: a gene that looks higher in a biopsy may simply belong to the neutrophils that came in. The project
tests that explicitly.

## 2. How the method works

![Architecture of the atlas: public data layers, deterministic analysis, evidence graph, MCP servers, agents, checks and the interactive report](assets/architecture.png)

*To change this picture:* the figure of the README, of this guide and of the overview of both interactive reports is the illustrated `assets/architecture.png`. `assets/architecture.svg`, made by `scripts/make_architecture_svg.py` (the same file in both atlas repositories), is the checked drawing of what it must say (agents, servers, tools, tabs and numbers). When the SVG changes, redraw the PNG, then **render the report again** (`scripts/render.py 2026-12-26_v2decision1c`, the run named in `ucatlas.runs.PUBLISHED_RUN`) and do the same in the other atlas: a test fails when the report holds an older PNG.

The idea is **convergence**. Any single test can mislead, so a gene is ranked highly only when independent kinds of
evidence point to it. There are four stages.

1. **Measure (code only).** Python scripts run the statistics: inflamed against healthy colon in eight cohorts with a
   meta-analysis, inflamed against non-inflamed mucosa of the same patient, single cells, a cell-composition
   adjustment, tissue sections, pathway activity, ligand-receptor signals, disease activity, treatment response,
   Mendelian randomisation and drug databases. No language model sees raw data or computes a number.
2. **Store with receipts.** Every result is saved in a knowledge graph as a *claim* attached to an *evidence record*
   that holds the value, the dataset and the date. The database refuses a claim without an evidence record.
3. **Interpret (AI agents).** Six agents with limited tools read the graph through five MCP servers and write short
   findings: expression, literature, external databases and genetics, cell context, immune pathways and translational
   questions (treatment response, new candidates). An orchestrator writes the summary and checks that every key
   finding of the specialists reaches it.
4. **Verify.** A checker tests each sentence: the cited record must exist and belong to the same gene, each number must
   match one specific field of that record with its sign and unit, the up or down wording must agree with the data,
   and the record must not have changed since the agent read it. Sentences that fail are removed.

The checker reports "no failures detected by the automatic checks". That is not proof that every interpretation is
correct; see [docs/numeric-claims.md](docs/numeric-claims.md).

### Why the model never writes the artifact (the 350:1 separation)

This separation is a core design mechanism, not a concession to model limits. Measured on the archived published run (`runs/2026-11-28`):

| Layer | Size (bytes) | What produces it |
|---|---:|---|
| Six specialist agent outputs (`agent_*.json`, raw) | `65,944` (~11 KB each) | Language models (selecting queries and writing bounded interpretive statements) |
| Integrated `runs/2026-11-28/findings.json` | `623,565` (~9.5× agent output) | Deterministic Python (embeds every cited evidence record and table) |
| Rendered `reports/uc_report.html` (`2026-11-28`; `23,370,269` after `M47`) | `23,365,064` (**~354×** agent output) | Deterministic Jinja2 templates (`52` Plotly charts, `32` 3Dmol viewer hooks, gzip+base64 AlphaFold models, tissue viewer arrays) |

No language model emits a calculated number or writes the HTML artifact. If a model generated the report directly, every number would be model-produced and there would be no independent deterministic record against which to verify it. Deterministic claim verification (`verify.py`), phrase sabotage (`sabotage.py`), and MCP tool fault injection (`fault_injection.py`) work precisely because deterministic code computes every statistic and renders the final document.

## 3. Data sources

All data are public. Files are listed with checksums in [reproducibility/inputs.json](reproducibility/inputs.json)
and described in [data/README.md](data/README.md).

| Evidence | Source | Size or scope |
|---|---|---|
| Inflamed vs non-inflamed vs healthy colon | Mount Sinai MSCCR registry, RNA-seq (GEO GSE193677) | 293 inflamed, 391 non-inflamed UC and 340 control biopsies; 135 patients with both inflamed and non-inflamed biopsies |
| UC vs healthy colon, replication | UNIFI (GSE206285), PURSUIT (GSE92415), two Leuven cohorts (GSE16879, GSE73661): microarrays; PROTECT (GSE109142), RISK (GSE117993), GSE165512: RNA-seq | 994 UC and 157 control biopsies analysed (GSE16879: colon controls only; GSE73661: the patients and controls not already in GSE16879) |
| Treatment response | UNIFI ustekinumab and placebo, PURSUIT golimumab and placebo, ACT1 infliximab and placebo (GSE23597), EUCALYPTUS etrolizumab (GSE72819, RNA-seq), infliximab (GSE16879), vedolizumab (GSE73661) | Biopsies taken before treatment |
| Protein in mucosa | Schniers et al. 2019 (Clin Proteomics), label-free proteomics of untreated UC vs healthy colon | 7,416 proteins mapped to genes |
| Mouse models | MGI genotype-phenotype calls (colitis terms), single-gene models including conditional knockouts | 236 genes with a colitis phenotype |
| Disease activity | Mayo endoscopic score (MSCCR, GSE73661) | One value per patient |
| Single cells | Smillie et al. 2019 (Broad SCP259); Garrido-Trigo et al. 2023 (CZ CELLxGENE); Gubatan et al. 2026, with neutrophils (Broad SCP3755); anti-TNF atlas of Thomas et al. 2024, full count matrices (GEO GSE282122, typed here into lineages) | 365,492, 46,700, 408,930 and 694,801 cells (GSE282122: 103 UC biopsies before and after adalimumab, 9 healthy) |
| Tissue sections | Xenium 5K (GSE312420, GSE339323); CosMx 6K and 1K (GSE312415); Visium whole transcriptome with H&E images (GSE189184) | 6 Xenium sections (619,017 cells); 2 CosMx slides of inflamed UC (88,409 cells); 9 Visium sections (16,699 spots, deconvolved into 12 cell groups) |
| Human genetics | UC GWAS (de Lange et al. 2017, GWAS Catalog GCST004133); fine-mapped QTL from Open Targets 26.09: plasma pQTL (UKB-PPP), colon eQTL (GTEx v10 transverse and sigmoid colon, CEDAR colon and rectum), gut cell-type eQTL (IBDverse single cell) | 1,693 proteins; 5,852 genes in colon tissue; 6,895 genes in about 60 gut cell types |
| Variant effects | AlphaGenome Atlas (pre-computed RNA-seq effects, colon tissue and blood immune cells) and AlphaGenome 2 (live predictions in 12 colon cell types), Google DeepMind; UC risk signals from Open Targets 26.09 credible sets (five UC and three IBD GWAS) and the UC meta-analysis of Lyu et al. 2025 (medRxiv, not peer reviewed; authors' repository). Outputs for non-commercial research only | 263 risk signals, 2,375 credible-set variants; 5,280 cell-type predictions in 15 cell types |
| Protein structure | AlphaFold DB models; PDBe-KB ligand sites | 87 proteins (candidates and 10 UC small-molecule targets as controls) |
| Pathways and signals | PROGENy, CollecTRI (decoupler), OmniPath ligand-receptor pairs | 14 pathways, transcription factors, cell-to-cell pairs |
| Literature | PubTator3 | 299 publications; 203 relations checked word for word |
| Drugs and druggability | Open Targets 26.09, STRING, UniProt, Reactome, Human Protein Atlas | Clinical stage, tractability for every gene, vital-organ expression |

## 4. Methods in brief

- **Inflamed vs healthy.** Per cohort, Welch t-test on patient-level values (biopsies of one patient averaged), with
  Benjamini-Hochberg correction; inflamed vs non-inflamed mucosa of the same patient by paired test.
- **Meta-analysis.** DerSimonian-Laird random effects over the eight cohorts. A pooled call needs at least two cohorts.
- **Convergence score.** Six evidence streams (expression, replication, inflamed vs non-inflamed, genetics,
  literature, tractability), each scaled from 0 to 1 and weighted as set in [config.yaml](config.yaml) before the
  results were examined.
- **Two profiles.** A *target* profile (rise in UC, tissue change after composition adjustment, genetics, predicted
  tractability) and a *biomarker* profile (any change, replication, disease activity, inflamed vs non-inflamed) use
  measurements only, without literature or drug history, so they can be tested against clinical targets without
  circularity. Each rank comes with an interval from 1,000 random re-weightings.
- **Tissue change or cell influx.** Per gene, the inflamed effect is re-estimated after adjusting for the abundance of
  neutrophils, myeloid cells, lymphocytes, plasma cells, epithelium and stroma in each biopsy; the share of the change
  that survives decides whether it is a tissue change.
- **Cells and tissue.** Pseudobulk cell-type attribution in four single-cell atlases (GSE282122 typed here into
  lineages from canonical markers); a lineage replicates when two of the three other atlases agree; in Xenium sections, the
  share of a gene's transcripts in each cell lineage and the lineages enriched around expressing cells (permutation
  of tissue tiles). Visium spots hold several cells, so each spot is deconvolved into 12 cell groups with the single-cell
  profiles (non-negative least squares on marker genes; candidate genes are never markers). A gene's spot expression
  is then regressed on the spot shares to name the cell group that explains it in the tissue, and the cell groups
  around its top-decile spots are compared with the section average. Neighbouring spots and cells are not
  independent, so the p-values of all neighbourhood tests (Visium, Xenium, CosMx) come from permuting tissue tiles
  of about 200 to 800 micrometres, not single spots or cells.
- **Mendelian randomisation.** Fine-mapped cis instruments on the UC GWAS, in three layers: plasma protein (UKB-PPP),
  gene expression in colon tissue (GTEx v10, CEDAR) and in single gut cell types (IBDverse). Wald ratio or
  inverse-variance weighted estimate, Benjamini-Hochberg over genes, and a colocalisation check with IBD GWAS signals
  for the significant ones. Every estimate is repeated with FinnGen R12 as an independent outcome and combined.
  A separate count follows the UC GWAS through each layer: QTL signals, those matched to the GWAS, those at a
  genome-wide UC variant, MR significant, colocalised; and, from the GWAS side, how many UC risk signals share a
  credible-set variant with a QTL and how many colocalise with one (Open Targets coloc and eCAVIAR).
- **Independent checks.** Protein-level replication in a separate proteomics study; mouse knockouts with colitis
  phenotypes (MGI); CosMx single-cell sections; machine-extracted PubTator3 relations next to the checked ones.
- **Protein structure.** AlphaFold models trimmed below pLDDT 50, cavities detected with pyKVFinder and ordered by a
  pocket score (model confidence, geometry, hydrophobicity); cavity detection checked against ligand-binding residues of
  experimental structures (PDBe-KB).
- **Patients and drug types.** Paediatric against adult cohorts, rectum against proximal colon, and a neutrophil
  activity axis by Mayo grade; a suitability score for antibodies and other biologics (surface or secreted, increase,
  vital-organ expression, share of patients); an immune-target score (immune share, coupling with infiltration,
  increase, tractability, response).
- **Treatment response.** Responders against non-responders per arm, placebo arms included, and a drug × arm
  interaction, with the published infliximab non-response genes (Arijs 2009) as a positive control.
- **First-in-class screen.** Genes that rise in UC as a tissue change, are tractable, have no clinical drug, few UC papers
  and low expression in vital organs. Shown at the end of the First-in-class shortlist tab, with where the genes it sets
  aside are (Well known, Repurposing, In clinical validation).
- **First-in-class shortlist.** Each first-in-class gene checked against nine questions a laboratory would ask
  (reproducible, protein, tissue change, cell source, causal genetics, druggable, safety, UC literature, mouse), one traffic light
  per question with fixed thresholds checked on markers and on the UC clinical targets. Genes are reported in
  groups, not positions: A, B or C by how many of six ways of scoring keep them in the top ten. A green cell-source
  light needs the lineage to be dominant in at least two of the three other single-cell atlases; genes made mainly by
  neutrophils are reported as neutrophil-directed and their per-cell change is measured inside neutrophils. Two repair flags
  cap that light: crypt-zone epithelial genes and crypt-niche fibroblast genes (WNT2B+, RSPO3+) that rise per cell
  there. The proposed first experiment follows the concrete cell clusters that hold the gene's RNA and the drug
  route. Three lists under Findings → New targets, all with the same lights: "Well known in UC, no drug yet" (38
  genes of the Candidates top 100 with established UC biology and no drug), the first-in-class shortlist (49 genes,
  few papers, no drug) and Repurposing (41 genes with an inhibitor for another disease, never tried in UC).
  Neutrophil-made genes pass the discovery screen as neutrophil-directed candidates.

## 5. Main results

Numbers come from the saved, reviewed analysis (`runs/2026-12-26_v2decision1c`, the complete run X6c of Block 18 v2: the agent run that ends in the orchestrator's decision, five targets to test first from each list of targets with no therapy in UC, with a cited expert verdict on each, verified and read by the reader agent; the earlier published run, `runs/2026-11-28`, chose four per list and is kept). The report gives the detail and the caveats.

**Known biology is recovered.**
Inflamed mucosa gains antimicrobial, neutrophil and tissue-remodelling genes (S100A8, LCN2, DUOX2, CXCL8, MMP3) and
loses the metabolism and transport genes of the colon lining (AQP8, SLC26A2, HMGCS2). 1,657 genes change at least
two-fold in the meta-analysis of eight cohorts. TNF, NF-κB and JAK-STAT pathway activity is higher in UC in all eight
cohorts, matching the approved drug classes.

**The strongest convergent signal is mostly cells arriving.**
The neutrophil chemokine axis (CXCR2, CXCR1, CXCL8) leads the convergence ranking. Single-cell data with neutrophils
put almost all CXCR2 and CXCR1 transcripts in neutrophils, and after adjusting the biopsies for their cell mix CXCR2
keeps 17 % of its change and CXCL8 14 %. These genes are markers of neutrophil influx, and targets only on the
recruited cells.

**Changes of the tissue itself.**
MMP1 and CHI3L1 in inflammatory fibroblasts, DUOX2 in the epithelium and IDO1 keep a significant change after the
adjustment, 36–44 % of it (more than twice the neutrophil genes, though below the 50 % that counts as a pure tissue
change), and the Visium sections place them in the same compartments. None has human genetic support. The loss of
epithelial metabolism genes (AQP8 keeps 59 %, a tissue change) is the cleanest biomarker of inflamed mucosa.

**Human genetics.**
Mendelian randomisation with plasma proteins recovers the ustekinumab target: genetically higher IL12B raises UC risk
(odds ratio 1.54 per SD, colocalised with the UC GWAS signal), although IL12B barely changes in biopsies. IL10 and
PD-L1 (CD274) are strongly protective, consistent with IL-10-deficiency colitis and checkpoint-inhibitor colitis. With a random-effects standard error (the sensitivity analysis added in Block 15) the signs hold, IL12B, which has seven instruments with heterogeneity, stays significant at q 0.042, IL10 (one instrument) is unchanged and CD274 (three instruments) falls to q 0.060 (nominal p 1.0e-03): the strength of the two multi-instrument controls depends on the fixed-effect rule of the engine.
TNFRSF6B and CD274, both in the target profile's top ten, are protective, so genetics supports activating rather than
blocking them. The leading expression candidates (CXCL8, IDO1, MMP1, CHI3L1) are null where they can be tested, and
CXCR2, OSM, DUOX2, JAK2 and TNF have no plasma instrument.
Repeating the test with expression measured in the colon wall finds 135 genes with a causal estimate, 38 of them
sharing the UC or IBD GWAS signal: established IBD risk genes such as IRF5, GSDMB, RGS14, NXPE1, IRF8 and GNA12, and
the TNFRSF6B locus again. IDO1, MMP1 and CHI3L1 are null in the colon too. Where a gene has instruments in both blood
and colon (509 genes), the two estimates point the same way in 61 %. In FinnGen, an independent Finnish GWAS, 34 of
the 64 significant plasma proteins and 168 of 296 significant gut estimates replicate (same sign, p < 0.05), including
IL12B, IL10, CD274, TNFRSF6B, IRF5, GSDMB and NXPE1.

How much each layer adds, followed from the UC GWAS (de Lange 2017) through each QTL source:

| Step | Plasma pQTL (UKB-PPP) | Colon eQTL (GTEx v10, CEDAR) | Gut sc-eQTL (IBDverse) |
|---|---:|---:|---:|
| QTL signals (cis credible sets, p < 5e-8, MHC out; independent within a study) | 13,581 | 14,963 | 53,013 |
| Genes or proteins with a QTL signal | 1,874 | 7,241 | 8,215 |
| Signals matched to the UC GWAS (MR instruments) | 8,013 (59 %) | 10,355 (69 %) | 32,812 (62 %) |
| Genes or proteins tested by MR | 1,693 | 5,852 | 6,895 |
| Genes whose estimate uses two or more instruments | 1,286 | 803 | 228 |
| Instruments at a genome-wide UC variant | 16 | 35 | 77 |
| MR significant (q < 0.05) | 64 | 135 | 161 |
| MR significant and colocalised with a UC or IBD signal | 17 | 38 | 60 |
| UC risk signals (of 241) sharing a credible-set variant with a QTL | 12 | 17 | 41 |
| UC risk signals that colocalise with a QTL | 10 | 13 | 36 |

The layers complement each other more than they repeat each other. Of the 99 genes that are MR significant and
colocalise in at least one layer, 15 come only from plasma, 24 only from colon tissue and 45 only from gut cell
types; 13 are shared by the two gut layers, 1 by plasma and gut cells, and one, SULT1A1, by all three. From the GWAS
side, 47 of the 241 UC risk signals with a credible set colocalise with a QTL in at least one layer (9 only in plasma,
2 only in colon tissue, 24 only in gut cell types, 11 in both gut layers, 1 in plasma and gut cells, none in all
three); 194 have no colocalising QTL in these data. Sharing a variant is not enough: 6 signals share a credible-set
variant with a QTL without colocalising. Cell-type eQTL explain the most UC signals, mostly ones that tissue eQTL
miss, and plasma pQTL add signals (IL10, IL12B, CD274, FCGR2A) that neither gut layer has.
A fourth list starts from genetics instead of biopsies: 263 independent UC risk signals (Open Targets credible sets
of five UC and three IBD GWAS, plus 22 loci found only in the 2025 preprint of Lyu et al.), with the gene, cell and
direction predicted from DNA sequence by AlphaGenome in colon tissue, blood and 15 colon and blood cell types. The
honest result is that it is short. A gene is assigned only when it has the largest predicted change at its variant,
at least twice the next gene (on fine-mapped eQTL this picks the measured gene in 88 % of tissue and 93 % of
cell-type cases); that holds for 29 of 263 signals, 20 of them with a well-defined causal variant: TUFM, RORC,
CFAP90, FIGNL1 and CEBPB in group A, then IL19, MAP3K8, INAVA, IRGM, CIITA and ten more. Mendelian randomisation does
not confirm the directions: it can test 8 of the 29 genes, agrees for TUFM, is mixed for INAVA and LSP1 and disagrees
for CCL20, ICOSLG, MUC1, ITGB8 and RNF186. In each disagreement the measured eQTL is in another cell type than the
predicted one, so both can be true, but a measured effect outranks a prediction and those genes lose points. A first
version that used the size of the predicted change alone listed 316 genes and agreed with Mendelian randomisation only
at chance; it was withdrawn. Until 2026-11-14 the list had 6 genes because the cell-type predictions were read for
only 6 of the 352 planned variants.

**Unexplored candidates.**
A separate screen looks for genes that rise in UC as a tissue change, are reachable by a drug, have no clinical drug,
few UC papers and low expression in vital organs. 49 pass, for example CHRDL2, CPXM1 and FIBIN in stroma, XKR9 and
LYPD5 in the epithelium, LAX1 in T cells. They are hypotheses for experimental validation, not discoveries.

**Where the candidates sit in the tissue.**
Deconvolving the Visium spots puts S100A8, CXCL8, AQP9 and IL1B in neutrophils, MMP1, MMP3 and MMP10 in inflammatory
fibroblasts, and LCN2, DUOX2 and REG1A in the epithelium, matching the single-cell attribution. Neutrophil-gene hot
spots are surrounded by neutrophils and inflammatory fibroblasts, the ulcer-bed niche. Neutrophils make up 1.7 % of the
estimated transcripts in UC spots against 0.9 % in healthy colon.

**Protein and mouse models.**
In an independent proteomics study, 77 % of the clear RNA changes (293 of 381 tested) change again as protein in the
same direction, among them DUOX2, CHI3L1, IDO1, LCN2, S100A8 and the lost AQP8, HMGCS2 and SLC26A2. In mice, 24 % of
UC clinical targets have a colitis phenotype against 1.2 % of all genes, and 14 % of the convergence top 100: the
ranking is enriched about tenfold without using mouse data. In the literature, every leading candidate has been
perturbed in mouse colitis (for example CXCR2, IDO1, DUOX2, CHI3L1), but none of the 49 first-in-class genes has.

**Cell-to-cell circuits.**
Neutrophils send OSM to OSMR on inflammatory fibroblasts, the neutrophil-stromal circuit described by Gubatan et al.
2026; OSMR is one of the targets that entered UC trials recently.

**Treatment response.**
In UNIFI, about 3,500 genes separate ustekinumab non-healers from healers before treatment, but about 2,800 also
separate placebo non-healers: the signal is mostly disease severity. TNF and NF-κB activity is higher before
treatment in non-responders to infliximab, ustekinumab and vedolizumab and also in placebo non-responders. No gene
separates a drug from placebo after correction. The published infliximab non-response genes (IL11, IL13RA2, PTGS2,
STC1, TNFRSF11B) are all higher in non-responders, as reported; in ACT1 they are higher in infliximab non-responders
and not in the 13 placebo patients, a lead for a drug-specific signal that the interaction test cannot confirm.
Etrolizumab remission (EUCALYPTUS, 12 of 70) is not predicted by any single gene. In the anti-TNF single-cell atlas
(6 remitters, 14 non-remitters on adalimumab), DUOX2 and LCN2 are lower in the colonocytes of non-remitters before
treatment: the response signal sits in the epithelium. In children starting corticosteroids (PROTECT), 1,263 genes
differ by week-4 remission, again mostly severity; faecal calprotectin follows the biopsy only weakly.

## 6. How the results were checked

[See the current benchmark table and paired comparisons](evals/results.md).

The automatic checks cover evidence links, numeric bindings, precision and limited direction rules. Sonnet reviewed an earlier draft. Codex reviewed the corrected text. Neither is a human review. The 12 seeded cases tested Sonnet only. In the archived run of 28 November, a model reader flagged 6 of 677 atomic claims across 140 statements as absent from the cited evidence. The historical audit below retains the original wording.


| Check | Result |
|---|---|
| Agent text against its evidence | 104 statements checked, no failures detected by the automatic checks in the retained text; 21 specialist findings were dropped by the checks before the text was assembled; 22 of 22 key findings reach the report |
| Decision rule (`decision.py`, Orchestrator decision tab) | Five genes from group A of each list of targets with no therapy in UC (first-in-class, well known with no drug, repurposing, genetics first), none with a drug tried or approved in UC or IBD, each choice citing evidence; the run fails otherwise. The rule was four genes per list until 2026-12-26 and a run is checked against the rule it records in `decision_pool.json`: run 2026-11-28, made under four, has 16 genes and 0 problems; the not-chosen genes of each pool are listed with the reason |
| Drug names | A named drug must be in a cited peer-reviewed paper record (23 trial and pharmacology papers, 40 verbatim quotes checked against PubMed) or a treatment arm; Open Targets alone no longer suffices |
| LLM-assisted review of the summary and the decision (`expert_review.py`, reviewer subagent) | A verdict per decision card (support, concerns, against) and objections to the text; every fact it adds needs a PMID and a verbatim abstract sentence of a peer-reviewed, non-retracted paper, checked against PubMed; framing objections may only reword or remove. Run 2026-11-28, reviewed twice (the Opus 5.5 reviewer was stopped twice by the model's safeguards; `docs/expert-review-redo.md` redoes a review): Claude Sonnet first, whose 3 cited factual objections were applied, then Codex on the corrected text, whose verdicts are shown (2 support, 10 concerns, 4 against: CFB, SELP, FIGNL1, CFAP90, each kept with an answer on its card) and whose 5 wording objections were applied. On 12 errors seeded blind into copies of the cards the Sonnet reviewer caught 10 (6 of 7 factual, 4 of 5 framing), all with a valid objection, and raised 24 objections on 28 unaltered items; Codex was not measured. A language-model review aid |
| Deliberately corrupted copies of those statements | Caught: 100 % of changed numbers (92/92), other-gene attributions (109/109) and swapped evidence (109/109); 62 % of all flipped directions (30/48) and 92 % where the sentence cites bulk expression evidence (11/12); the reader subagent caught 47 of the 48 |
| Reading check: each claim against the evidence its statement cites (reader subagent, `claim_check.py`) | 471 claims in the 104 statements of the published run X6c: 2 contradicted and 27 not in the cited evidence, listed in the report. The specialists fixed what the reader flagged in their findings, and the orchestrator in the narrative, once before verification. On the 34 direction-flipped copies the reader caught 34 (the deterministic checks 29). A language-model review aid, not part of the deterministic verification |
| Mendelian randomisation positive controls | IL12B (ustekinumab target) is the strongest of 1,693 proteins by the fixed-effect rule (q 0.042 with random effects); IL10 and CD274 protective (CD274 q 0.060 with random effects). Only 15 of the 59 clinical targets have a plasma instrument |
| Visium compartments against single-cell attribution | Neutrophil, epithelial and fibroblast genes land in the expected compartment (automated test) |
| Visium deconvolution, held-out genes (never markers) | S100A8, LCN2, DUOX2, MMP3 and CHI3L1 follow the share of their single-cell cell group (Spearman 0.18–0.61); low-count genes such as CXCR2 follow weakly (0.07) |
| Gut eQTL Mendelian randomisation | Known IBD risk genes (IRF5, GSDMB, RGS14, NXPE1) come out significant and colocalise (automated test for IRF5) |
| MR replication in FinnGen R12 | 34 of 64 significant plasma proteins and 168 of 296 significant gut estimates replicate (same sign, p < 0.05) |
| MR replication in Liu 2023 (largest UC GWAS, overlapping samples) | 58 of 64 plasma proteins and 276 of 296 gut estimates replicate |
| MR sensitivity | Plasma, 48 proteins with >= 3 instruments: no directional pleiotropy in 43 (MR-Egger), weighted median agrees in 45; Steiger direction correct for every significant estimate in all layers |
| Covariate adjustment (MSCCR: colon segment, age, sex) | Adjusted and unadjusted changes correlate at rho 0.99; all 1,086 clear changes hold |
| Negative control | Clinical targets compared only with genes of similar expression: convergence AUROC 0.85, target profile 0.81, random sets <= 0.57; matched on literature 0.74 and 0.70 |
| Target safety | Of the 555 genes of the target lists and rankings that were checked, 23 are strongly constrained (5 of 59 clinical targets); PheWAS recovers psoriasis for IL12B and blood counts for ITGA4; UniProt lists a Mendelian disease caused by the gene for 123 of them (CCNO: primary ciliary dyskinesia) and for 23 clinical targets |
| Protein-level replication (Schniers 2019) | 77 % of clear RNA changes replicate as protein (293 of 381); RNA-protein rho 0.61 over 6,112 genes |
| Mouse colitis models (MGI) | 24 % of UC clinical targets and 14 % of the convergence top 100 have a colitis phenotype, against 1.2 % of all genes |
| CosMx single cells | 23 of 109 candidate genes on the 6K panel above background (epithelial, myeloid, plasma genes); the neutrophil and stromal candidates are not resolved |
| Weight stability of the other scores | Biologic, immune and pocket scores: median rank correlation 0.97-0.99 under random weights; the novelty ordering's exact top 10 is unstable (it only orders the table) |
| Pocket score against UC small-molecule targets | The 9 controls (JAK1, JAK3, TYK2, S1PR1, S1PR5, PDE4B, PTGS2, PPARG, DHODH) rank 7 to 46 of 85 proteins; detected cavities cover a median 53 % of experimentally ligand-bound residues (36 proteins) |
| Known-answer questions answered with the project's tools | 10 of 10 |
| Agents against a model answering from memory | The memory-only model lists the drugs already used in UC (60–70 % clinical targets, nothing citable); the pipeline lists data-supported candidates with checked evidence |
| Repeat agent runs (data of 2026-11-10) | Three team runs: 116–124 statements, 0 failures detected by the automated rules; target-list overlap (Jaccard) 0.87–1.0; CXCR2, IL12B and JAK2 in the first three of each |
| Single agent against multi-agent (data of 2026-11-10) | Same quality (0 failures detected by the automated rules; 10–11 of 12 checklist facts); the team was about 36 % cheaper ($4.79 vs $7.52 on average) and 2.5 times faster (7.6 vs 19.3 minutes); the single agent cited less of its evidence (82 % vs 90–98 %) |
| Drugs by indication | Of the 1,515 genes with a clinical drug, 111 have one in UC and 40 in Crohn's disease or IBD; 873 only for other diseases. 59 genes of the discovery screen are repurposing leads (drugs only for other diseases), 41 with an inhibitor in the clinic. Approvals known only from an ATC code are not counted as approved (epacadostat, IDO1) |
| Single-cell lineage in four atlases | For 1,029 genes the Smillie 2019 lineage is also dominant in 815 of 1,020 (Garrido-Trigo 2023), 645 of 903 (Gubatan 2026) and 867 of 1,022 (GSE282122); 822 replicate in at least two of the three. GSE282122 typing: every canonical marker of eight lineages is highest in its own lineage; no neutrophil cluster |
| Crypt-niche flag for stromal genes | Threshold 62 % of fibroblast RNA in WNT2B+/RSPO3+ fibroblasts, halfway between COL1A2 (52 %) and WNT2B, GREM1, RSPO3 (62–83 %); no shortlist gene is flagged (group A stromal genes 13–54 %) |
| Report validator | 834 claims, 1,708 evidence records, 1,902 citation links, all resolvable, no external resources (the report of the complete run X6c, verified against the v4.1 `kg.sqlite` and `reproducibility/coverage_declarations.json`) |
| Knowledge graph | 592,208 claims, 0 without a resolvable evidence record |
| Clean rebuild | `uv run ucatlas run-all` from frozen inputs (`reproducibility/inputs.json`, 7,096 files, SHA-256, pinned to the 2026-11-11 snapshot; see [docs/reproduction.md](docs/reproduction.md) for snapshot boundaries against the 2026-11-28 editorial release) |

A control is a known case scored the same way as the candidates. Known UC targets (IL12B, IL23R, ITGB7, JAK, S1PR1)
change little in biopsies, so expression-led rankings put them low; the genetics layer recovers several of them.

## 7. Reproducing the analysis

You need [uv](https://docs.astral.sh/uv/). The agent step also needs Claude Code logged in with a subscription (no API
key).

```bash
uv sync --frozen
uv run python -c "from ucatlas.reproducibility import verify; print(verify()['ok'])"   # frozen inputs unchanged
uv run ucatlas run-all                   # rebuild everything deterministic from the downloaded inputs
uv run pytest                            # automated tests
uv run python -m ucatlas.evaluate        # evaluation against UC clinical targets
```

The rebuild refuses to run if an input file, the configuration or the lock file has changed. A fresh download from
the original sources is not guaranteed to give the same bytes, because providers update their releases. Language-model
outputs are saved as inputs and are not regenerated by this rebuild. The step-by-step guide, including the two
single-cell datasets that need a portal login, is in [docs/reproduction.md](docs/reproduction.md).

To regenerate the agent findings and the summary (about ten minutes, uses a Claude subscription):

```bash
./scripts/run_report.sh        # Windows: powershell -File scripts/run_report.ps1
```

The online report is published automatically from `reports/uc_report.html` by
[.github/workflows/pages.yml](.github/workflows/pages.yml) whenever it changes on `main`.

## 8. Limits and open issues

### Five structural limitations

1. **Public data per disease is the ceiling.** Controlled-access individual-level genomics cohorts are deliberately **not requested** to keep open-access reproducibility (`NIDDK IBDGC` `phs000345.v1.p1` / `phs001721.v1.p1` in colitis; `TCGA-KIRC` controlled tier `phs000178.v11.p8` in ccRCC; [docs/coverage-terminal-states.md](docs/coverage-terminal-states.md)). In our archived rheumatoid arthritis prototype (`archive/ra-v2`), AMP-RA required a Synapse DUA and no open synovial spatial dataset existed until `GSE347797`. In ccRCC, germline plasma pQTL Mendelian randomisation is `not_applicable_construct` for the somatic therapeutic-target slot even though public GWAS summary statistics exist and are downloadable ([docs/ccrcc-mr-audit.md](docs/ccrcc-mr-audit.md): `GCST90320058`, `n = 752,817`, `HTTP 200` on `2026-12-23`).
2. **The disease-specific exception stack cannot be deduced from a configuration file.** Colitis required roughly twenty documented rounds of reading outputs and encoding domain-specific biological exceptions: `CCNO` in regenerating crypt zones, `ADGRE3` misattributed to macrophages because Smillie 2019 lacks neutrophils, `CTLA4` excluded because ipilimumab induces colitis, `GUCY1A1` flagged for methylene blue (a dye rather than an IBD therapy), `PCSK9` gain-of-function genetics misread as loss-of-function, `IL1R1` / anakinra missing from Open Targets, and `DUOX2` rewarded despite being a protective mucosal defence response — all documented in [evals/results.md](evals/results.md) (`(g1)`–`(g9)`, `(r)`–`(z)`).
3. **Cost, latency, and strict sequentiality per iteration.** Each iteration of that biological refinement loop costs compute and wall-clock time and does not parallelise: one `claude -p` instance runs at a time, averaging ~\$4.6–\$4.8 and ~7.5 minutes per team run ([evals/results.md](evals/results.md) `(q)`).
4. **Model safety guardrails.** During `runs/2026-11-28`, the `expert-reviewer` subagent on Opus 5.5 was blocked twice by model safeguards for resembling biological research and had to be run on Sonnet instead ([evals/results.md](evals/results.md) `(g9)`).
5. **Partial, scoped review surface.** Neither automated LLM check audits the entire report exhaustively: the claim-by-claim reader (`claim-reader`) inspects only the evidence records cited by each statement, which is why it caught `0/3` pilot and `0/10` powered `stale` cohort substitutions ([docs/fault-injection.md](docs/fault-injection.md)); the expert reviewer (`expert-reviewer`) reads the `18` front-page summary and decision items rather than all `823` claims in `reports/uc_report.html`; and the seeded-error benchmark (`10/12` caught by Sonnet with `24` objections — `1` factual, `23` framing — across `28` unaltered items; `evals/expert_review.json`) applies strictly to that front-page surface.

### Block 13: layers added, asymmetries with the ccRCC atlas, and controls that were not met

Block 13 (2026-12-24) crossed the two atlases: each received the layers the other had, built the same way and checked the same way (`docs/universal-core-parity.md`, slot by slot, with the number beside every asymmetry). The published run of 2026-11-28 is frozen as **v3** (pre-registration `44ecf2aa...`, graph `CA780631...`, tag `archive/v3-frozen`, kept locally as `data/graph/kg_v3_frozen.sqlite`); the new layers are **v4**, with their own graph hash (`C1D9A270...`, `evals/block13/m70_kg_hashes_colitis.json`); since the audit of 2026-12-29 the graph is **v4.1** (`BA4C4AEE...`, `evals/block13/m71_kg_hashes_colitis.json`): the 2,415 protein results without a change at the atlas BH threshold are `measured_in` and no longer `protein_changed_in` (6,112 to 3,697 edges), nothing else changed.

- **Added to colitis:** a curated surfaceome and a GTEx normal-tissue proteome (`B13-M63`), colon sQTL and tuQTL Mendelian randomisation with the same engine as the ccRCC atlas (`B13-M64`; both pre-registered overlap controls met), and a deterministic shortlist arm at k = 20 beside k = 14 (`B13-M55`; the agent arms at k = 20 were run in Block 15). Convergence v4 equals v3: top 100 identical, 16 of 16 pre-registered targets still in their pools (`evals/block13/m70_displacement_colitis.json`), so none of these layers moves a ranking.
- **A control that was not met, as it came out:** the normal-tissue proteome (2 of 4 tissue-enriched controls; ALB and APOA1 are plasma proteins). Read "not tissue-enriched" for a plasma protein as unvalidated.
- **Asymmetries that remain:** the kidney layers have about one seventeenth of the gene-level tissue eQTL studies of the colon layer and a fifth of its donors; ccRCC's germline Mendelian randomisation is an aetiology slot and not a target slot; colitis does not use UniProt locations; controlled-access data are requested in neither atlas; the cytotoxic-payload ADC is `not_applicable_construct` for colitis (decision of the author, 2026-12-24) and `biologics` is its natural biological counterpart; primary immune-cell CRISPR screens and the host microbiome are `not_implemented`.
- **Not pre-registered, labelled so:** the 34 colocalising tuQTL genes stand for 21 genomic windows of 1 Mb, and TUFM (one of the 16 pre-registered targets) shares its window with six other colocalising genes, so the splicing signal cannot be attributed to it alone.

### Block 14: maintenance after the crossing (2026-12-24)

- **Corrected control 2 of the proteome layer.** The original control (at least 3 of ALB, APOA1, TNNT2, MYH7 tissue-enriched; 2 of 4) stays "not met": ALB and APOA1 are plasma proteins. A corrected control with tissue-restricted, non-plasma proteins (CPS1, CYP2E1, SFTPB, TNNT2; 4 of 4) was pre-registered in `evals/history.md` before it was computed, appears as row 2b of the surface tab and is labelled as designed after the failure, not independent.
- **Reproducibility of v4.** `python -m ucatlas.reproducibility` exits 0 (v3 inventory plus `reproducibility/inputs_v4.json`), and both v4 graphs rebuild byte for byte from a fixed build date (`scripts/rebuild_graph_v4.py`; `V4_BUILD_DATE`).
- **ccRCC report parity.** The ccRCC report now has the same menu and tabs as this one (`docs/report-comparison.md`, sections 12 and 13, with the measured differences that remain: the ccRCC orchestrator, claim reader and reviewer are built as steps of its command but have not been run, no literature classifier, fewer figures).
- **Registry and licence.** The app registry lists the ccRCC atlas as redistributable (CC BY 4.0 for original outputs; third-party sources keep their terms).

### Block 15: the splicing rule, the k = 20 agent runs, a review of the methods and clean-up (2026-12-24)

- **Splicing does not colour the causal-genetics light.** The light has always read the plasma pQTL and colon-tissue eQTL layers and never the colon sQTL or tuQTL layers; the rule is now written (`evals/history.md`, B15) and the text of the light says it. A colon splicing estimate at q < 0.05 is a sentence in the text (FCGR3B in the well-known list, NOS2 in the repurposing list; neither colocalises), an amber light names the layers that were tested, and a grey light says that there is no instrument in plasma or colon tissue, because more use of an intron or a transcript does not say whether inhibiting the gene helps. Nothing else moved: `scripts/b15_splicing_light_check.py` found every score, rank, group and stability identical, no colour changed and the three summaries identical (`evals/block13/b15_splicing_light_colitis.json`). Convergence has no Mendelian-randomisation stream (option A of B13-M70, taken by default); option B would need its own pre-registration.
- **The agent arms at k = 20: four runs, no detectable difference.** The B13 plan ("five genes per list") was withdrawn before any run: the decision rule leaves out the clinical genes that the benchmark counts, so its lists have zero hits by construction. The runs were redesigned as a front page of 20 targets, as the archived k = 14 runs (`.claude/commands/report_k20.md`, `report_single_k20.md`, `scripts/run_report_k20.ps1`, `scripts/arms_k20_agents.py`; pre-registration and four amendments in `evals/history.md`). Two launches with Opus 5.5 and 5.6 were stopped at their first turn by the safeguards of the model (`[bio]`) and a first single-agent attempt wrote nothing (records in `runs/2026-12-24_k20refused1` to `refused3`); the four runs that count used Sonnet 5.5 as the orchestrator, not the Opus of the archived runs, so their comparison with those is also across models. Result (`evals/block13/b15_agent_arms_k20_uc.json`, Agent benchmark tab of the report): clinical hits among 20 targets, teams 4, 4 and 3 and single agent 3, against 6 for the deterministic target profile, 3 for convergence, 2 without literature and tractability and 0 for expression alone; **none of the 20 comparisons of an agent run with a deterministic arm is detectable** (the 95 % intervals overlap). The team lists overlap by 0.74 (Jaccard); 18 to 19 of the 20 targets of each run are composition-confounded (13 to 18 for the deterministic lists). The final verification ended with 20, 9 and 22 unsupported claims in the team runs and 0 in the single-agent run (the archived runs: none). The four runs cost 11.50 USD, 12.19 with the attempts that wrote nothing. The deterministic arms at k = 20 and the archived k = 14 arms stand as they were. The runs' isolation by `ATLAS_RUN_DIR` does not cover the shared graph file (`integrate.py` rewrites its `analysis_ranking` records, which changed its SHA-256; found by the held-out check and undone by the deterministic rebuild), so the launcher now restores the exact bytes; the B13 record `m55_k_extension_uc.json` keeps its old "not extended" note because the held-out audit pins its hash, and this guide and the new evaluation file supersede it.
- **Found by a review, and added to the report.** The colon sQTL and tuQTL layers now have the sensitivity analysis that the v3 layers had (`src/ucatlas/qtl_sensitivity.py`, the same code as in the ccRCC repository; `evals/block13/b15_mr_sensitivity_colitis.json`; rule pre-registered before it was computed): with a multiplicative random-effects standard error 150 of 157 sQTL genes and 125 of 133 tuQTL genes stay at q < 0.05; INPP5E (sQTL) and GPR35, IRF5, NPIPA3 and ZNF300 (tuQTL) lose it with heterogeneity; Egger and the weighted median can be computed for one gene only. The same rule, pre-registered in an amendment before it was computed, was applied to the three v3 layers: **only 23 of the 64 significant plasma proteins stay at q < 0.05** (20 flagged with heterogeneity), against 127 of 135 in colon tissue and 160 of 161 in gut cell types; the plasma results with several instruments depend on the fixed-effect rule of the engine and are leads (the replication in FinnGen and Liu 2023 was not recomputed). The report now states the rule of the colocalising column (coloc H4 of at least 0.8, or CLPP of at least 0.01), and every figure has an id that is a hash of its content, so rendering twice gives the same file.
- **Clean-up.** Three documents that nothing referenced were deleted (`ask-the-atlas-architecture.md`, `engine-hardening.md`, `interview-demo.md`; they stay in the history).

### Block 16: a second outcome for the Mendelian-randomisation layers and an Open Targets comparator (2026-12-25)

- **The five layers against FinnGen R13.** The plasma, colon-tissue, gut-cell, colon sQTL and colon tuQTL layers were rerun with the same engine against an independent outcome, FinnGen R13 ulcerative colitis (strict definition, 7,447 cases and 491,820 controls; `src/ucatlas/second_outcome.py`, rule fixed in `evals/history.md` before the file was downloaded; result in `evals/block13/b16_second_outcome_colitis.json`). Of the hits of the first outcome, 88 to 92% keep the sign in every layer (exact binomial p below 1e-9 in each), so all five replicate in direction by the rule; fewer reach p < 0.05 than a true effect equal to the first estimate would give, as the winner's curse predicts. The 23 proteins that stay significant with random effects (Block 15) and the 41 that do not replicate in sign alike (0.87 and 0.88), and the three plasma controls replicate. The v3 layers already had a FinnGen R12 replication; the run agrees with it, and what it adds is the splicing layers. Only the outcome side is replicated, and a sign that replicates is not a causal claim.
- **Open Targets as a comparator (post hoc).** The overall Open Targets association score is circular (it contains the known-drug datatype that defines the clinical labels) and reaches AP 0.43 against 0.062 for the target profile; the genetic association alone, which is the genetics stream of the profiles, reaches 0.018, and the integrated profile is not detectably above it (+0.044, 95% CI -0.008 to +0.095; `evals/block13/b16_open_targets_comparator_colitis.json`).
- **The expression meta-analysis is liberal; the lists are not.** Pooling up to eight cohorts per gene with DerSimonian-Laird and a z test (`ucatlas.expression`, a pinned file, not changed) is too liberal with so few cohorts. With the Hartung-Knapp adjustment 5,786 of 11,281 genes (51%) lose the pooled significance that gates the expression stream, and the lists change by little: the top 20 of the target profile keeps 18 genes and that of the convergence score 20 (`src/ucatlas/meta_sensitivity.py`, `evals/block13/b16_meta_hksj_colitis.json`, post hoc).
- **Which stream carries the target profile (ablation, post hoc).** Without the expression of the increase the average precision falls from 0.062 to 0.020 (paired interval excludes 0); the other streams are not detectable with 59 clinical targets, and the AUROC falls most without predicted tractability (0.845 to 0.739) (`evals/block13/b16_ablation_colitis.json`).
- **The held-out validation of the V4 atlases is archived here (2026-12-25, no new analysis).** Public cohorts that played no part in building either atlas were run on 2026-12-24 outside the repositories, under a protocol locked before any file was downloaded (SHA-256 `ea5e8dd3...`). The atlas effect agrees with the held-out tissue effect (rho 0.83 and 0.77 in two colitis cohorts; 0.86, 0.81 and 0.68 in three renal tumour-normal cohorts), the top 100 genes replicate at 0.885 to 0.990 against 0.41 to 0.63 for all genes, and version 4 of the renal atlas is not detectably better than version 3; the colitis proteome cohort (one significant protein of 5,723) and survival (n = 39) do not replicate. [evals/heldout_v4/](evals/heldout_v4/README.md) holds the report, the summary, the plots, the checksums of the 20 downloads and the provenance; `tests/test_heldout_archive.py` checks that nothing changed.
- **How strong are the tests of the statistics? (post hoc, 2026-12-25).** A mutation probe (`scripts/mutation_probe.py`) changes one operator, constant or Boolean at a time inside a function and runs its tests. It showed weak tests exactly where the paper's numbers come from (the Hartung-Knapp test, the rule of the second outcome, the MR-Egger and weighted-median branches, the allele harmonisation, heterogeneity p and Bonferroni correction of the shared engine). Tests with worked answers now catch 312 of 341 changes in six colitis modules (it was 38 of 56, 18 of 67, 40 of 99 and 42 of 90 in four of them) and 107 of 124 in the statistics of the Block 12 evaluations (the exact McNemar test went from 15 of 51 to 43 of 51 and now reproduces the three re-identification cells of the paper from their 2 x 2 tables); the survivors are rounding digits, defaults and other equivalent changes. No result moved.
- **Housekeeping found by the review of the code.** The README of Block 12 gave the hash of `protocol.md` as that of `protocol.json` (erratum in `evals/history.md`); a dead read, a missing import and two mutable default arguments were removed, and `tests/test_code_hygiene.py` keeps the last one out.
- **An independent re-implementation of the estimators (post hoc audit).** `scripts/estimator_audit_b16.py` recomputes, with scikit-learn, statsmodels and code written for the audit, the tie-aware average precision and AUROC of the 11 colitis scores and the renal scores, the expected recall at 100 with a tie at the cut (random tie-breaking, 1,500 draws), the inverse-variance estimates and Benjamini-Hochberg q values of the ten Mendelian-randomisation layers, an independent bootstrap interval, and the DerSimonian-Laird and Hartung-Knapp meta-analyses of 2,000 genes. All 38 checks agree within their tolerances and the largest absolute difference of the 35 numerical comparisons is 3.4e-15 (`evals/block13/b16_estimator_audit.json`, `tests/test_estimator_audit.py`). statsmodels leaves a negative DerSimonian-Laird tau-squared untruncated (85 of 2,000 genes), whereas the standard estimator and the atlas set it to zero.

### Retired experimental layers

An experimental multi-disease Factory scaffolding layer (`archive/factory`, commit `a0e0f1d`) and a third-disease rheumatoid arthritis prototype (`archive/ra-v2`, `76a6b2b`; `archive/ra-v2-block10`, `b52235e`) were built, empirically exposed the public-data ceiling that produced the two-atlas coverage standard ([docs/coverage-standard.md](docs/coverage-standard.md)), and were retired from `main` so that the repository reflects only what it verifies and defends. The read-only `agentic-atlas` MCP server and CLI (`src/ucatlas/atlas_app/`, [docs/mcp-setup.md](docs/mcp-setup.md)) remain in `main` for querying frozen `colitis` and `ccrcc` packages locally.

### Domain- and assay-specific caveats

- **Public data, pre-registered but no laboratory validation.** Nothing here has been tested in the laboratory or in
  patients. The 16 decision targets of `runs/2026-11-28` are frozen with predicted directions, primary human cell
  systems, quantitative success thresholds, and explicit falsification criteria in [preregistration.json](preregistration.json)
  (`content_sha256: 44ecf2aa12139e37573041391552e3ff501b0a63d44e5a21870d245e76885870`, frozen `2026-11-28`) and
  [docs/preregistration.md](docs/preregistration.md); external Zenodo/OSF DOI deposit is pending author action.
- **Bulk biopsies mix cells.** The composition adjustment separates tissue change from cell influx, but lineage
  scores also rise when resident cells become activated, so it can over-correct.
- **Only one single-cell dataset captures neutrophils**, and it has no healthy controls; the others miss neutrophil
  genes. Ligand-receptor scores are co-expression, not proof that a signal is used.
- **Spatial deconvolution is an estimate.** Visium spots are deconvolved with one single-cell atlas; cell groups that
  occur together (neutrophils and inflammatory fibroblasts in ulcer beds) are hard to separate, and low-count genes
  follow their cell group only weakly. Two of the six Xenium sections (GSE312420) have too few transcripts per cell
  and stay out of the results.
- **Mendelian randomisation covers RNA in the gut, not protein in the gut.** Gut instruments measure expression in
  colon tissue (GTEx, CEDAR: people without IBD) and gut cell types (IBDverse); plasma instruments measure blood
  protein. No mucosal protein QTL resource exists. All layers are European ancestry. Many candidates (CXCR2, OSM,
  DUOX2, TNF) have no instrument in any layer. A significant estimate without colocalisation can come from a
  neighbouring variant.
- **The genetics-first list is predicted, short, and not confirmed by Mendelian randomisation.** AlphaGenome assigns
  a gene to 29 of 263 UC risk signals; the others stay unexplained, and a gene missing from the list is not evidence
  against it (IL10 shares its variant with IL19, which scores higher). Of the 8 listed genes that Mendelian
  randomisation can test, it agrees with the predicted direction for 1, disagrees for 5 and is mixed for 2, always in
  another cell type than the predicted one. Cell states the model does not cover (stimulated immune cells, inflamed epithelium) are
  not tested. 22 signals rest on a preprint. The outputs are not offered under CC BY (AlphaGenome terms:
  non-commercial research use, not for clinical decisions). Calling the API needs a free
  key (`ALPHAGENOME_API_KEY`, never stored in the repository); every answer is cached, so `run-all` rebuilds the layer
  without it.
- **Pocket scores describe shape**, not binding; they are computed on predicted monomers.
- **CosMx cannot resolve most candidates.** Two usable slides (the others mix biopsies of different states on one
  slide without a cell-to-biopsy key), and most candidate genes sit at background level on this platform.
- **Neighbourhood tests treat tissue tiles as independent.** Until 2026-11-14 they drew random spots or cells as
  the null, which gave 24 to 42 % false positives on clustered patterns placed at random; tiles are now permuted
  (1 to 4 % in the same simulation, up to 13 % when a pattern is two or three patches wider than a tile on the
  largest section). Zones larger than 800 micrometres, such as a whole ulcer, are still few independent units.
- **Mouse and protein checks are incomplete.** Most leading candidates have no mouse colitis model and some proteins
  are not quantified by mass spectrometry: untested is not negative.
- **Treatment-response tests are weak.** Infliximab and vedolizumab arms are small and no gene separates a drug from
  placebo. The infliximab patients of GSE73661 are those of GSE16879 measured on another array; each person is used
  once.
- **Platforms differ.** Microarrays compress fold changes and GSE16879 is MAS5 data on a log2 scale; the meta-analysis
  pools directions and precision, not exact sizes. Genes measured in one cohort only get no pooled significance.
- **Gold sets are small** and clinical targets are druggable by construction. Alongside the retrospective benchmark,
  strictly dated temporal holdouts (`source_date < 2016-01-01` and `< 2020-01-01`, excluding post-cutoff cohorts,
  `unknown` dates, and non-freezable Open Targets `26.09` snapshots; [docs/temporal-holdout.md](docs/temporal-holdout.md))
  show lower AUROC (`0.590–0.681` dated vs `0.674–0.731` retrospective `>= 2016`), while AP remains `6×–10×` random
  prevalence.
- **Tool-level failure modes and gene-name priors (live Opus 5.5 pilot + powered Block 9.1 measurements, 95 % Wilson CIs).**
  - *MCP tool fault injection* ([docs/fault-injection.md](docs/fault-injection.md)): in the 6-mode pilot (`10` genes × `3`
    replicas = `30` gene-calls/mode, `exact_recovery = True`), `verify.py` caught `30/30` (`100%` `[88.6–100%]`) of
    `sign`, `magnitude`, `significance`, and `swap_gene`, `drop` triggered `30/30` (`100%` `[88.6–100%]`) clean abstentions,
    and `stale` (`GSE16879` substituted for `expression_meta`) shifted `top5` in `3/3` (`[43.9–100%]`) with only `21/30`
    (`70.0%` `[52.1–83.3%]`) caught by `verify.py`. Powering the two non-saturated modes to `40` genes × `10` replicas
    (`n = 400` gene-calls/mode, `exact_recovery = True`, `0/40` verdict diffs): `magnitude` shifted `top5` in only **`1/10`
    runs (`10.0%` `[1.8–40.4%]`, `38/400` genes = `9.5%` `[7.0–12.8%]`)** (honestly contradicting the `n = 3` pilot), whereas
    `stale` shifted `top5` in **`10/10` runs (`100%` `[72.2–100%]`, `370/400` genes = `92.5%` `[89.5–94.7%]`)** while
    cited-only reading caught `0/10` (`[0.0–27.8%]`) vs `10/10` (`[72.2–100%]`) against expected `expression_meta`.
    Adding `semantic.py::cohort_scope_mismatch()` (`M39`, `2` iterations → `0/140` false alarms on `runs/2026-11-28`,
    full phrase sabotage `92/92` num / `109/109` gene / `109/109` ev / `37/48` dir) closed `stale` detection on
    unattributed generalizations (`0/400` → **`400/400` `[99.1–100%]`**) and live pilot (`21/30` → **`30/30` `[88.6–100%]`**),
    and raised live `M35` catch rate from `166/400` (`41.5%` `[36.8–46.4%]`) to **`323/400` (`80.8%` `[76.6–84.3%]`)**
    (remaining `77/400` honestly cited `"Single-cohort GSE16879 record"` without generalizing).
  - *Epistemic blinding & drug pseudonymization* ([docs/epistemic-blinding.md](docs/epistemic-blinding.md)): across
    `n = 3` independent blinded Opus 5.5 team runs (`45,326` genes / `101,568` aliases, `0` symbol leaks), blinded runs
    reproducibly match each other (pairwise Jaccard `0.556–0.867`, mean `0.690`, `10`-gene 3-of-3 common core), preserve
    UC clinical-target share (`3/14 = 21.4%` `[7.6–47.6%]` in all 3 runs vs normal `21%` and closed-book `60–70%`) and
    data-only top-500 grounding (`92.9%–100.0%`, pooled `40/42 = 95.2%` `[84.2–98.7%]`), while diverging consistently from
    normal runs (Jaccard `0.3555` in `3/3` runs). Pseudonymizing `2,288` drugs (`DRUG_XXXX`, `0/36` automated leaks) cut
    zero-tool auditor guessability from `7/14` (`50.0%` `[26.8–73.2%]`; drugged `7/7 = 100%`) to **`3/14` (`21.4%`
    `[7.6–47.6%]`; drugged `3/8 = 37.5%` `[13.7–69.4%]`; undrugged `0/6` `[0.0–39.0%]`)** without changing the `0.3555`
    Jaccard or `10/10` common core. Under the pre-registered `M38` no-literature ablation (`convergence without
    literature/tractability`, threshold `>= 0.70`), overlap was `0.2174` in all `3/3` runs, falsifying the
    literature-layer hypothesis. In the final pre-paper experiment (`M48`, protocol `f5c2d40`, `n = 3` sequential Opus 5.5
    runs with `28,021` scrubbed HGNC `gene_family` annotations, `0` symbol leaks, `198/198` valid `EV:` citations,
    `42/42` top-500, `9/42 = 21.4%` clinical), restoring family ontology raised Jaccard vs normal from `0.3555` to
    **`0.4755` (`[0.4246, 0.5010]`, `+0.1200`)**, still below `0.70` in `3/3` runs — so all three candidate mechanisms
    (`M38` literature, `M37` drug names, `M48` HGNC family ontology) failed to reach `0.70` and
    `prior_knowledge_dependent` stands.
- **Two-atlas coverage discipline (`colitis` vs `ccrcc`).** Layer availability, controlled-access tiers deliberately
  **not requested** (`phs000345.v1.p1`, `phs001721.v1.p1`, `phs000178.v11.p8`), unimplemented slots (primary T-cell
  CRISPR screens, microbiome), and disease-class construct boundaries (including live audit `M40` showing `GCST90320058`
  `n = 752,817` ccRCC GWAS exists while germline pQTL MR measures initiation risk rather than somatic tumour state) are
  documented in [docs/coverage-standard.md](docs/coverage-standard.md), [docs/ccrcc-mr-audit.md](docs/ccrcc-mr-audit.md),
  and [docs/coverage-terminal-states.md](docs/coverage-terminal-states.md). This supports an extrapolable software and
  verification design across two opposite disease classes without claiming automatic scientific transfer.
- **Agent text is not bit-for-bit repeatable.** Its outputs are saved and checked, and the checks have the limits
  described in [docs/numeric-claims.md](docs/numeric-claims.md).
- **Licence.** Code under MIT; original report text and documentation under CC BY 4.0, excluding third-party images, verbatim article extracts, AlphaGenome Atlas scores and direct AlphaGenome API outputs ([LICENSE](LICENSE) for the code; [the CC BY terms and the exclusions](THIRD_PARTY_NOTICES.md#licence-of-the-original-material)); third-party data keep their providers' terms.

**Decisions made after seeing data** (not pre-registered, logged with their effect in
[evals/history.md](evals/history.md)):

- A tissue change needs at least 50 % of the bulk change to survive the composition adjustment (added after CXCR2
  kept significance with only 17 % of its change).
- One grading pattern of the known-answer questions was widened ("13th" for "13").
- The wider temporal set (2016 cutoff, one phase 2 trial) was added after the planned 2018 subset had only 4 genes.
- Two sparse Xenium sections were complemented with sections from another study rather than re-typed.
- The gut eQTL layer, the Visium deconvolution, the pocket score and the subgroup, biologic and immune scores were
  added on 2026-11-10 after the first report; their designs and weights were fixed before running them.

## 9. Repository map

```
config.yaml          thresholds and weights, set before looking at results
src/ucatlas/         the code
scripts/             commands used by the agent step
.claude/agents/      the six agents, the literature extractor and classifier, the claim reader
.claude/commands/    the orchestrator command (and the single-agent arm of the benchmark)
data/                downloaded data and results (not in git; see data/README.md)
reproducibility/     frozen input list and hashes
runs/                saved agent outputs and their verification
evals/               evaluation results and the history of changes
docs/                reproduction, verification limits
reports/             the final HTML report
tests/               automated tests
```

| Code in `src/ucatlas/` | What it does |
|---|---|
| `download.py`, `cohorts.py`, `reproducibility.py` | Downloads with manifests, the sample table of the eight cohorts, the frozen-input check |
| `expression.py`, `activity.py` | Per-cohort differential expression, meta-analysis, replication; correlation with disease activity |
| `singlecell.py`, `sc_replication.py`, `sc_neutrophil.py`, `sc_gse282122.py`, `composition.py` | Cell attribution in four single-cell atlases, lineage typing of the GSE282122 matrices and replication across four atlases, tissue change vs cell influx |
| `spatial.py`, `spatial_visium.py`, `spatial_deconv.py`, `spatial_download.py` | Xenium cell typing, attribution and neighbourhoods; Visium compartments, spot deconvolution, in-situ expressers, neighbourhoods and the tissue-viewer data; range-request downloads |
| `mr.py`, `mr_colon.py` | Mendelian randomisation with plasma pQTL and with gut eQTL (colon tissue, gut cell types), colocalisation check |
| `qtl_overlap.py` | The UC GWAS followed through the three QTL layers: matched instruments, colocalised UC risk signals, overlap between layers |
| `alphagenome_uc.py`, `genetic_targets.py` | AlphaGenome access with a cache and its validation against fine-mapped eQTL; the genetics-first list: UC risk signals from Open Targets credible sets and the Lyu 2025 preprint, the gene-assignment rule and its check, cross-reference with the rest of the atlas |
| `structure.py`, `protein_viewer.py` | AlphaFold models, pocket detection and score, ligand-site check, 3D viewer data |
| `proteomics.py`, `mouse_models.py`, `spatial_cosmx.py` | Protein-level replication, MGI mouse colitis phenotypes, CosMx single-cell sections |
| `report_layers.py` | Rank stability, patient subgroups, biologic suitability, immune microenvironment, discovery ordering, evidence coverage |
| `pathways.py`, `treatment.py`, `discovery.py`, `validation_shortlist.py`, `drug_indications.py` | Pathway and TF activity, ligand-receptor pairs; treatment response; discovery screen; validation shortlist; where each gene's clinical drugs are (UC, IBD or other diseases) and repurposing leads |
| `literature.py`, `literature_entities.py`, `shortlist_literature.py`, `external.py`, `enrich.py` | PubTator ingestion and checked relation extraction; Open Targets, STRING, UniProt |
| `graph.py`, `kg_build.py`, `kg_cells.py` | The knowledge graph and its loaders |
| `integrate.py`, `profiles.py` | Convergence score, target and biomarker profiles, weight sensitivity |
| `verify.py`, `semantic.py`, `provenance.py`, `coverage.py`, `assemble.py` | Sentence checks, the stale-evidence guard, key-finding coverage |
| `mcp_servers/` | The tools the agents use during atlas generation |
| `atlas_app/` | Read-only local `agentic-atlas` MCP server (`atlas mcp`) and CLI (`atlas explore`/`ask`/`doctor`) for querying frozen `colitis` and `ccrcc` packages ([docs/mcp-setup.md](docs/mcp-setup.md)) |
| `evaluate.py`, `qa.py`, `baselines.py`, `sabotage.py`, `agent_benchmark.py` | Tests against clinical targets, known-answer questions, a memory-only model, corrupted statements, one agent vs the team |
| `source_dates.py`, `temporal_holdout.py`, `fault_injection.py`, `blinding.py`, `preregistration.py` | Block 9 methodological suite: scientific `source_date` schema v2 & backfill (`M19`), strictly dated 2016/2020 temporal holdout (`M20`), 6-mode MCP tool fault injection (`M21`), epistemic blinding scrubber (`M22`), and reproducible SHA-256 16-target pre-registration (`M23`) |
| `drug_literature.py` | What a drug binds and how it did in its trials: verbatim sentences from twelve peer-reviewed papers (trials of ustekinumab, mirikizumab, risankizumab, guselkumab, tofacitinib, upadacitinib, filgotinib, deucravacitinib, brepocitinib and two CXCR2 antagonists, and a JAK-selectivity study), checked against PubMed, plus the NLM MeSH names of navarixin; the drug tags of the candidates use them |
| `claim_check.py` | Reading check: a reader subagent (`.claude/agents/claim-reader.md`) checks each claim against the evidence its statement cites, on the real statements and the sabotage copies |
| `clinical_list.py` | Fifth target list: genes with a drug tried in UC or IBD that the omics back (significant in the meta-analysis, same direction in at least 5 of 8 cohorts, more than 100 UC papers), plus every gene with a drug approved in UC or IBD, marked, on the same convergence and data-only ranks |
| `decision.py` | The orchestrator's decision: the pool (group A of each list of targets with no therapy in UC) with a dossier per gene, the rule checked by `verify.py final`, and the decision tab's data |
| `pubmed_quotes.py` | PubMed search and the registration of verbatim sentences from peer-reviewed, non-retracted papers as citable evidence during a run (`data/pubmed_quotes.json`) |
| `expert_review.py` | LLM-assisted review of the summary and the decision by a reviewer subagent (`.claude/agents/expert-reviewer.md`): a cited verdict per candidate, cited factual and framing objections, validation against PubMed, and the seeded-error measurement; `docs/expert-review-redo.md` redoes it on a saved run |
| `render.py`, `report_figures.py`, `report_extra.py`, `report_help.py`, `report_text.py`, `report_assets/` | The HTML report: figures, plain-language help, tissue and protein viewers |

### 2026 comparative references

- **Dated temporal evaluation:** arXiv:2611.34247 (motivates freezing all scientific inputs prior to historical trial cutoffs in `M19`–`M20`).
- **Tool-level fault injection (BioAgent-DF):** arXiv:2611.01527 (motivates corrupting MCP tool responses rather than finished text in `M21`).
- **Epistemic blinding:** arXiv:2604.06013 (motivates opaque gene identifiers to separate data-driven prioritization from model prior knowledge in `M22`).
- **FEV evaluation framework:** Pham & Hy 2026, arXiv:2607.27556 (Function, Evidence, Validation framework for 109 agentic systems).
- **Multi-step omics target agents:** Medea (Sui et al. 2026, bioRxiv `10.64898/2026.01.16.696667`) and LungChat (Rajdeo et al. 2026, bioRxiv `10.64898/2026.08.08.743577`).
- **Prospective experimental validation standard:** *Science* `aeg6779`, OriGene, and Robin (motivates falsifiable `M23` pre-registration while keeping absence of wet-lab validation explicit).

## 10. Glossary

| Term | Meaning |
|---|---|
| UC | Ulcerative colitis, a chronic inflammatory bowel disease of the colon |
| Inflamed / non-inflamed mucosa | Biopsies from an actively inflamed area or from a quiet area of the same colon |
| log2 fold change | Change between two groups on a doubling scale: +1 is twice as high, -1 is half |
| Adjusted p-value (q) | Probability-based reliability measure, corrected for testing many genes. Below 0.05 is the usual cut |
| Meta-analysis | Combining the same comparison across cohorts, weighting each by its precision |
| Convergence | Agreement between independent kinds of evidence |
| Composition adjustment | Removing the part of a change that is explained by more or fewer cells of a type in the biopsy |
| Mendelian randomisation | Using inherited variants that change a protein's level as a natural experiment for its effect on disease |
| pQTL, colocalisation | A variant that changes a protein's level; colocalisation asks whether that variant and a disease signal are the same |
| Tractable | Looks reachable by a drug, either a small molecule or an antibody |
| eQTL / pQTL | A DNA variant that changes how much RNA (eQTL) or protein (pQTL) of a gene a person makes |
| Deconvolution | Estimating which cell types make up a spot of tissue from its RNA |
| pLDDT | AlphaFold's confidence in each residue of a predicted structure (0–100) |
| AUROC | How well a score separates true cases from the rest: 0.5 is chance, 1.0 is perfect |
| Knowledge graph | A database of claims, each linked to the evidence behind it |
| MCP server | A program that gives an AI agent a fixed set of tools (here: queries of the graph and the data) |

## Block 18 v2 Codex (experimental, blocked)
See PROGRESS.md before launching. The UC profile b18v2uc.config.toml uses the five
specialist modules from .mcp.json with the worktree interpreter. Run from the root with
python scripts/b18_codex.py YYYY-MM-DD_v2k20codexhteam1retry1 only after the Windows
sandbox check succeeds. Never reuse a run name. Only a complete session with verified
artifacts can enter scoring. Keep transcripts local.
