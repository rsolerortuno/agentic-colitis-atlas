# Colitis report against ccRCC report: what each one has (2026-12-24, v4)

Measured from the two published self-contained files (`reports/uc_report.html`, `reports/ccrcc_report.html`) and from their templates (`src/ucatlas/report_assets`, `src/ccrcc/report_assets`).
Purpose: the checklist for making the ccRCC report as equal to the colitis one as the data allow. "Gap" means something the colitis report has and the ccRCC one lacks;
"ccRCC only" means the reverse. Nothing here judges which is better.

## 0. At a glance

| Metric | Colitis | ccRCC |
|---|---:|---:|
| HTML file size (MB) | 23.4 | 21.8 |
| Panels (tabs) | 23 | 20 |
| Menu categories / sub-groups | 5 / 14 | 5 / 13 |
| Section headings (h2 / h3) | 50 / 158 | 40 / 93 |
| Tables / table rows | 81 / 1,817 | 67 / 957 |
| Plotly figures | 52 | 40 |
| KPI tiles | 47 | 41 |
| Claim elements (each with evidence ids) | 852 | 529 |
| Evidence records in the appendix | 1827 | 1785 |
| Citation links | 2,125 | 1,821 |
| "How to read" boxes | 35 | 11 |
| "In plain words" boxes | 22 | 19 |
| Note boxes | 21 | 27 |
| "?" help bubbles | 92 | 66 |
| Collapsible <details> | 20 | 23 |
| Dossier cards | 88 | 39 |
| Text characters outside the Methods tab | 416,337 | 219,297 |

## 1. What is already the same

- One self-contained HTML file with inline Plotly, Cytoscape and 3Dmol; no external script, link or import (both validators report 0 external resources).
- Same top bar (brand, generated date, config sha), "Sections" menu with 5 categories, previous and next arrows, breadcrumb.
- Same stylesheet: the 120 selectors that ccRCC defines are byte-identical to colitis, with the same palette (`--s1` to `--s8`, `--good`, `--warn`, `--bad`).
- Same evidence model: every claim element carries `data-evidence` ids, every id has a numbered anchor in the evidence appendix at the end of the Methods tab, citations are superscript links.
- Same tab skeleton: an "In plain words" box, a lede, KPI tiles, tables, figures with "?" help bubbles, agent findings "(passed automated checks)" at the bottom of the evidence tabs.
- Same Methods tab skeleton: Provenance, Limitations, What is still missing, Coverage declarations, the two-atlas parity block, the evidence list.
- Same convergence-ranking tab (`candidates`): evidence coverage and proposed use, Top 25, Integration; same two scores (target profile, biomarker profile).
- Same tabs for tissue viewer, network, literature and drugs, structure and pockets (protein explorer), treatment response, antibody-type targets, validation and robustness, agent benchmark.

## 2. Menu: tab by tab

| Menu group | Colitis | ccRCC | Gap |
|---|---|---|---|
| Start | Overview | Overview | Different content (section 3) |
| Findings / Target lists | First-in-class shortlist (49), Well known in UC no drug yet, Repurposing, Genetics first, In clinical validation | "Ranking: Candidates" and "New targets: Discovery (55)" | **Four of five list tabs missing**; ccRCC Discovery is the counterpart of the shortlist only |
| Findings / Decision | Orchestrator decision (4 lists x 5 genes, reviewer verdicts) | none | **Missing** (section 6) |
| Evidence / Molecular data | Expression, Pathways | Omics, Pathways & TFs | Equivalent; names and content differ |
| Evidence / Cells and tissue | Cells & space, Tissue viewer | Cells & space, Tissue viewer, Cell communication | ccRCC splits communication into its own tab; colitis keeps ligand-receptor inside Pathways |
| Evidence / Causal genetics | Genetics, Splicing genetics | Germline aetiology | Colitis has two tabs and a much deeper Genetics tab (section 7) |
| Evidence / Protein structure | Structure | Structure & MGD | ccRCC only: degron and molecular-glue sections |
| Evidence / Surface and safety | Surface & tissue safety | none | **Missing** (ccRCC has the surfaceome and HPA data inside ADC & immune and Discovery) |
| Evidence / Replication and animal models | (inside Validation) | Replication cohorts, Mouse kidney phenotype | ccRCC only as separate tabs |
| Clinical use / Patients and trials | Treatment & subgroups | Treatment & subtypes | Colitis richer (section 7) |
| Clinical use / Drug types | Biologics & immune | ADC & immune | Equivalent analogue |
| Clinical use / Already known | Literature & drugs, Network | Literature & drugs, Network | Same |
| Trust and methods / How genes are scored | Convergence score | (the ranking sits under Findings) | Placement differs |
| Trust and methods / Checks | Validation & robustness | Validation & robustness, Convergence v4 & ties | ccRCC only: the v4 tab |
| Trust and methods / How it was made | Agent benchmark, Methods & evidence | Agent benchmark, Methods & evidence | Same slots, different content |

## 3. Overview (landing) tab

| Element | Colitis | ccRCC |
|---|---|---|
| Question, lay introduction to the disease, "how it was built in four steps" | yes | yes |
| Architecture figure (SVG) | yes | no |
| "How much to trust it" note | yes | yes |
| KPI tiles | 8 | 6 |
| "Summary of the findings" with cited claims | yes (4 claims) | yes (5 claims) |
| **"Where to look, by what you are after"**: six intent cards (new targets nobody works on; well known no drug; drug exists for another disease; inherited risk; orchestrator decision; already in the clinic), each linking to a tab | yes | **no** |
| **Prioritised candidates**: numbered gene cards (CA9, CD70, NNMT ...) | no (the decision tab carries them) | yes (10 cards) |

## 4. How the ranking is organised

- Both rank the whole gene universe by the same kind of weighted convergence score and expose the same two profiles. Colitis streams: expression 2.0, replication 1.0, inflammation 1.0, genetics 2.0, literature 1.0, tractability 0.5. ccRCC streams: omics 2.0, cnv 0.5, literature 1.0, genetics 2.0, tractability 0.5, dependency 1.0, replication 1.0.
- Colitis then turns the ranking into **five curated lists** and a **16-gene decision pool** (section 5); ccRCC stops at the ranking, one discovery screen and the orchestrator's ten cards.
- Evaluation metric in the validation tab: colitis uses tie-aware **Average Precision** with paired-bootstrap intervals, a benchmark table with several historical cutoffs and recall ranges under ties; ccRCC still shows **AUROC** with its interval (the tie-aware recall exists only in the v4 tab).
- Colitis has a **negative control** figure and table ("are the rankings just rewarding expressed or famous genes?"); ccRCC has none.

## 5. The lists (colitis only, except Discovery)

All five colitis list tabs share one design, absent in ccRCC:
- a **question box** ("The question") and a lede stating the rule of the list;
- a **traffic-light legend** (meets, partly, fails, not measured) and a criteria box that explains each light;
- a **table with one coloured light per criterion**: Reproducible, Protein, Tissue change, Cell source, Causal genetics, Druggable, Safety, UC literature, Mouse;
- **Groups A and B** ("stable in the top 10 under six scorings"), an explanation of protein bias, and the position range of each gene across the six scorings;
- one **dossier card per gene**: cell family, direction, lights, key numbers, safety flags, literature verdict from a classifier agent with key papers, and a **proposed first experiment**.

| Tab | What it lists | ccRCC counterpart |
|---|---|---|
| First-in-class shortlist (49 genes; groups A and B; 23 cards; 3 figures; "How these 49 genes were found" funnel) | rises as a tissue change, few papers, no clinical drug, druggable, low in vital organs | Discovery (55 genes, 12 spotlight cards, the same three figures, one filter box) but **without lights, groups, six-way stability, literature classification or proposed experiments** |
| Well known in UC, no drug yet | genes among the top 100 by convergence that rise as a tissue change or are made by neutrophils, have more than 15 UC papers, a predicted antibody or small-molecule route and no drug | none |
| Repurposing: existing inhibitors never tried in UC | inhibitor in the clinic for another disease, never tried in UC; the "druggable" light reads as the inhibitor's stage | none |
| Genetics first: risk variant, gene, cell, direction (29 signals in groups A, B, C) | starts from inherited risk, before the disease; KPI tiles; fine-mapping tier; predicted effect | Germline aetiology is a causal-genetics tab, **not a list** |
| In clinical validation, backed by the omics | genes with a drug tried or approved in UC or IBD, marked "approved", with convergence and data-only ranks | the 75 clinical targets exist only as a benchmark (AUROC, recall), **not as a tab** |

## 6. The orchestrator and the reviewer (colitis only)

- The **decision pool** is fixed by the data before the orchestrator reads it: group A of each list. The orchestrator (a language model) chose **five genes per list, 20 in all**, in the published run (the earlier published run, of 2026-11-28, chose four per list, 16 in all; the rule is five per list since 2026-12-26); a program checks the rule the run was made under (per list, from the pool, no gene with a drug tried or approved in UC or IBD).
- The tab shows, per list: four numbered cards (group, direction, cell family, "also a biomarker", reviewer verdict tag support, concerns or against; lights; numbers; "Why the orchestrator chose it" as a cited statement; the proposed first experiment; collapsible key papers; a **reviewer box** with a summary and reasons, each either a judgement or a fact with a PubMed id and the copied abstract sentence); the genes **not chosen**; and a table of **genes of the earlier selection that left**.
- A "How the decision was made and checked" box, the 16 targets **pre-registered** with predicted directions (hash in the Methods tab), and the methodological evaluations of Blocks 9 and 9.1 (temporal hold-out, fault injection, blinding), also in the Methods tab.
- ccRCC has none of this: the orchestrator writes ten free-form cards in the overview and a table "orchestrator decisions against the numeric rank" in Validation; no pool, no four-per-list rule, no reviewer, no pre-registration.

## 7. Content of the paired tabs

- **Expression (colitis) against Omics (ccRCC).** Colitis: eight cohorts, UC against control, **inflamed against non-inflamed** ("local inflammation or disease-wide?"), replication table across cohorts, association with disease activity, **robustness to age, sex and colon segment** (adjusted model), 5 figures. ccRCC: one discovery cohort (CPTAC, 75 pairs) and tumour grade, 5 figures. Gap: multi-cohort replication, inflamed-against-uninflamed contrast and the adjusted model have no ccRCC twin in this tab (the four GEO cohorts live in Replication cohorts).
- **Cells & space.** Colitis: four single-cell atlases (one with neutrophils), composition adjustment of the bulk biopsies, in-situ single-cell data (**Xenium 5K**, **CosMx**), spatial context, 8 figures, 150 claims. ccRCC: Li 2022 with Zhang 2021 as second dataset, Visium (16 sections), 6 figures, 119 claims. Gap: the composition-adjusted bulk change (the "tissue change or cell influx" idea) and the in-situ platforms.
- **Pathways.** Colitis: pathway and TF activity across eight cohorts plus ligand-receptor circuits (one tab). ccRCC: pathways and TFs in two cohorts, with communication in a separate tab (control not met).
- **Genetics (+ Splicing).** Colitis: three MR layers (plasma, colon tissue, gut cell types), a funnel of UC risk variants against the QTL layers, sensitivity analyses (MR-Egger, weighted median, Steiger, heterogeneity), **FinnGen replication**, a second GWAS (Liu 2023), AlphaGenome variant-to-gene-to-cell predictions, 5 figures and a candidates matrix. ccRCC: five exposures against one GWAS, controls, windows and top genes; no sensitivity analyses, no second outcome, no figures.
- **Structure.** Same protein explorer and best-pocket figures; ccRCC adds the molecular-glue/degron sections.
- **Surface & tissue safety.** Colitis tab with controls and the 32 decision-pool genes. ccRCC: the surfaceome and vital-organ data appear in Discovery and in ADC & immune.
- **Treatment & subgroups (colitis) against Treatment & subtypes (ccRCC).** Colitis: four biologics with placebo arms, 12 KPI tiles, anti-TNF single-cell responders, faecal-calprotectin follow-up, a neutrophil-lineage violin, 5 figures. ccRCC: IMmotion150, CheckMate 025 and Choueiri 2016, VHL/PBRM1/BAP1/SETD2 and ccA/ccB subtypes, 4 figures.
- **Biologics & immune (colitis) against ADC & immune (ccRCC).** Same role, same four weights; colitis adds a safety table of the leading targets.
- **Validation & robustness.** Colitis (9 sections, 12 figures): held-out cohorts, proteomics, mouse colitis, negative control, two questions two scores, weight robustness, retrospective evaluation, agentic layer. ccRCC (6 sections, 11 figures): confirmatory cohort, two questions two scores, robustness, outcomes, agentic layer. Gap: held-out cohort replication, mouse tests and negative control sections (their ccRCC material sits in separate Replication and Mouse tabs).
- **Agent benchmark.** Colitis: one agent against a team, three replicas, marked reports, the six checks of the published run. ccRCC: two experiments (24 test cases with four options; the real pipeline) and how the team was improved. Different experiments, same slot.
- **Methods.** Colitis additionally has "Methodological evaluation (Blocks 9 and 9.1)" with the frozen pre-registration, temporal hold-out, fault-injection and blinding results.

## 8. Figures (Plotly) by tab

| Tab | Colitis | ccRCC |
|---|---|---|
| Convergence | stream contribution bars, component heatmap | same two |
| Expression / Omics | 3 volcano-type scatters (UC against control, inflamed against non-inflamed, MSCCR), heatmap, bar | 2 volcanoes (RNA, protein), RNA against protein, arm-loss bars, one more bar |
| Cells | 8 (dot plots, lineage share, in-situ share, spatial maps, heatmap) | 6 (dot plot, share stack, tumour-cell share, two spatial maps, neighbour heatmap) |
| Pathways | heatmap + activity bars | none (tables only) |
| Genetics | 2 MR volcanoes, blood against gut, cell types, FinnGen | none |
| Structure | 4 (volume, components, ligand recall, pocket score) | the same 4 |
| Lists | 3 in the shortlist | 3 in Discovery |
| Response | 5 (t bars, placebo arm, heatmap, UC genes, neutrophil violin) | 4 (hazard ratios, sunitinib, mutant against wild type, ccA/ccB violin) |
| Biologics / ADC | 2 | 2 (change in tumour, immune class box) |
| Validation | 12 | 11 |
| Literature | 4 (relations, publications, PubTator3, heatmap) | 3 |

## 9. Visual and interaction differences

- Colitis-only components in the stylesheet (22 selectors): traffic-light dots and the criteria table, the question box, the Top-25 table style, the architecture figure, "ok" and "bad" tags, epithelial and stromal tags, the how-to-read summary toggle.
- Colitis uses a how-to-read box on almost every figure group (35 against 11) and a "?" help bubble on 92 figures or tables (ccRCC 66).
- Interactive pieces present in both: section menu, protein explorer (3Dmol), tissue viewer (spot selection, neighbours), network (Cytoscape), evidence filter. ccRCC only: the Discovery filter box. Colitis only: collapsible key papers under each decision card (9 of them).

## 10. ccRCC only

Convergence v4 and tie-corrected recall; the Replication cohorts and Mouse kidney phenotype tabs; a separate Cell communication tab; the molecular-glue/degron sections; the ADC and radioligand suitability analysis; two agent-benchmark experiments with 24 test cases.

## 11. Work list to make ccRCC match (ordered)

1. **Menu and tab names**: same five categories, same sub-groups, same tab order; rename Omics to Expression, Discovery to First-in-class shortlist, ADC & immune to Biologics & immune; move the ranking under "How genes are scored". Data: none.
2. **Overview**: architecture figure, intent cards "Where to look", eight KPI tiles. Data: none.
3. **Question box, traffic-light legend and criteria box** components in every list tab. Data: none.
4. **First-in-class shortlist** for ccRCC with the nine lights (reproducible, protein, tissue change, cell source, causal genetics, druggable, safety, literature, mouse kidney), groups A and B from six scorings, a card per gene with a proposed first experiment. Data: exists (CPTAC, TCGA and four GEO cohorts, confirmatory proteome, single cell, MR, Open Targets, HPA, MGI); the literature classification needs the classifier agent.
5. **Well known, no drug yet**, **Repurposing** and **Genetics first** tabs for ccRCC from the same machinery. Data: exists (Open Targets clinical precedence, somatic recurrence, germline MR).
6. **In clinical validation** tab from the 75-target clinical gold set, with approved targets marked and the data-only rank. Data: exists.
7. **Surface & tissue safety** tab for ccRCC (surfaceome, HPA vital-organ expression, GTEx proteome, with controls). Data: exists.
8. **Expression** tab: inflamed-against-uninflamed has no ccRCC analogue; tumour against normal across CPTAC, TCGA and the four GEO cohorts, plus grade and the adjusted model, can sit here.
9. **Genetics** tab: sensitivity analyses (MR-Egger, weighted median, Steiger), a funnel of risk variants against the QTL layers and figures. Data: exists for the instruments; a second outcome GWAS needs a download.
10. **Pathways** figures and **evaluation metric**: tie-aware average precision with bootstrap intervals, negative control figure. Data: exists.
11. **Orchestrator decision**: decision pool, five genes per list (four in the earlier run of 2026-11-28), reviewer verdicts, pre-registration. Needs the orchestrator and the reviewer to be run for ccRCC (language-model runs).
12. **Methods**: methodological evaluations of Blocks 9 and 9.1 for ccRCC. Needs the same experiments to be run on ccRCC.

## 12. Status after the parity pass (B14, 2026-12-24)

*The table below is the snapshot measured at the end of B14. Block 15 added a sensitivity table to the Genetics tab of both reports, a note on sample overlap and on the colocalisation rule in the ccRCC one, and a Heterogeneity column to its genetics-first list; the menu, the tabs and the claim counts are unchanged.*

Items 1 to 8 of the work list above are done in the ccRCC report (ccRCC repository, merged into its `main` as `df2b418`; commits `6f7a1a0` and `af01b53`); the same extraction as in section 0, run on the regenerated ccRCC report:

| Metric | Colitis | ccRCC before (2026-12-23) | ccRCC after (B14) |
|---|---:|---:|---:|
| HTML file size (MB) | 23.4 | 21.8 | 23.4 |
| Panels (tabs) | 23 | 20 | 23 |
| Menu categories / sub-groups | 5 / 14 | 5 / 13 | 5 / 14 |
| Section headings (h2 / h3) | 50 / 158 | 40 / 93 | 49 / 202 |
| Tables / table rows | 81 / 1,817 | 67 / 957 | 81 / 1,271 |
| Plotly figures | 52 | 40 | 46 |
| KPI tiles | 47 | 41 | 50 |
| Claim elements | 852 | 529 | 808 |
| Evidence records in the appendix | 1827 | 1785 | 2072 |
| Citation links | 2,125 | 1,821 | 2,211 |
| "How to read" boxes | 35 | 11 | 19 |
| "In plain words" boxes | 22 | 19 | 22 |
| Note boxes | 21 | 27 | 31 |
| "?" help bubbles | 92 | 66 | 79 |
| Collapsible details | 20 | 23 | 23 |
| Dossier cards | 88 | 39 | 130 |
| Text characters outside Methods | 416,337 | 219,297 | 349,191 |

What is now the same: the menu (five categories, 14 sub-groups, the same 23 tab keys in the same order; pinned by `tests/test_m15.py::test_section_menu_is_the_one_of_the_colitis_report`), the stylesheet (`style.css` is the colitis file), the Jinja macros, the question box, the traffic-light table and criteria box, the dossier cards with a proposed first experiment, the intent cards of the overview with eight KPI tiles and the architecture picture, the "In plain words" box of every tab, and the evidence appendix with numbered citations (validator: 853 claims, 2,043 evidence ids, 2,219 citation links, no external resources).

How the ccRCC tabs map to the colitis ones: Omics became **Expression** (with the four replication cohorts at the end), ADC & immune became **Biologics & immune**, Discovery moved inside the **First-in-class shortlist** (the screen that found the genes is its last section), Cell communication sits at the end of **Pathways**, the germline tab is split into **Genetics** (plasma, kidney expression, immune cells) and **Splicing genetics** (sQTL and tuQTL), Convergence v4 sits at the end of **Convergence score**, the tie-corrected recall and the mouse kidney phenotype sit at the end of **Validation & robustness**, and **Surface & tissue safety**, **Well known**, **Repurposing**, **Genetics first**, **In clinical validation** and **Decision pool** are new (`src/ccrcc/lists.py`, rules pre-registered in `evals/history.md` before any list was computed).

What is still different, and why:

- **No language-model orchestrator or reviewer for ccRCC.** The decision tab takes five genes per list by a fixed rule (k = 20) and says so on the page; the written reasons, the reviewer verdicts and the pre-registration of the chosen genes (17 "how to read" boxes and nine collapsible key-paper blocks in colitis) need agent runs that have a cost and were not made.
- **The literature classifier of ccRCC is built (Block 18 v2, L1) and is not in the published report.** The literature light of ccRCC still counts verbatim-validated relations (the lists and pools of B14 are unchanged); the classifier adds a gene-by-gene table of what the papers say, in the dossiers of the decision, and its result is in `evals/block13/b18v2_list_literature_ccrcc.json` of the ccRCC repository once it has been run.
- **Figures (46 against 52).** The remaining gap is in Cells (Xenium and neutrophil panels), Genetics (the replication against an independent second outcome GWAS: none exists for ccRCC, because the public all-renal-cell-carcinoma GWAS, GCST90320057, contains the ccRCC cases and is used in B15 only for the plasma control), Literature and Response (four biologic arms against two trials).
- **Calibration of the lights is small** (8 of the 75 clinical targets pass the candidate filters), and the surface layer has no pre-registered controls: its two checks are post hoc.
- The README architecture picture is the one of the earlier release (13 tabs); it is shown unchanged.

## 13. Status after the agentic parity pass (2026-12-26)

The two atlases now have the same agentic layer, slot by slot, in a contract that a test checks against the code of each repository ([agentic-layer-parity.md](agentic-layer-parity.md)): six specialist agents (the pathway specialist is new in ccRCC), five MCP servers, the team command with the decision pool, the specialists' reading check, the expert review and the narrative reading check, the claim reader, the PubMed quote registry, the decision rule in the final verification, the k = 20 commands, and the two tool audits (fault injection and epistemic blinding).

| Agentic layer | Colitis | ccRCC |
|---|---|---|
| Specialist agents / support roles | 6 / 4 (relation extractor, claim reader, expert reviewer, literature classifier) | 6 / 4 (the same four roles) |
| MCP servers / tools | 5 / 42 | 5 / 48 |
| Commands | team, single agent, and the two k = 20 | the same four |
| Steps of the team command with their own function | 14 | 13 (no first-pass capture) |
| Orchestrator decision | 5 genes per list since 2026-12-26, 20 in all (the published report, of the run X6c, has 5 per list; the earlier run of 2026-11-28 had 4, 16 in all) | 5 genes per list, 20 in all (k = 20 is the size of the lists) |

What section 12 lists as missing for ccRCC is therefore **built and tested, not measured**: the ccRCC orchestrator decision, the claim reader and the expert reviewer have not been run on ccRCC, and the report of 2026-11-03 predates them (its decision tab still says so; it changes by itself, with no new text, when a run has a decision). Their measurement, and that of the tool audits on ccRCC, belong to the Block 18 repetition on this structure. Still different, each with its reason on the parity page: the literature classifier (it would change the definition of the ccRCC literature light, a new analysis that needs its own pre-registration), the pooled meta-analysis (ccRCC reports each replication cohort on its own), the pathway-level response analysis, the target-safety records and PubTator relations (absent from the kidney graph), the first-pass capture, and the colitis-only tools that describe a tumour or an inflamed mucosa (copy number, mutations, DepMap, PRISM, subtypes, neutrophils).

The README pictures were redrawn on 2026-12-26 as `assets/architecture.svg` in each repository, generated by `scripts/make_architecture_svg.py` from the agents, servers and tools of the code and the tabs of the committed report (a test fails when they fall behind); the numbers of the data layers are the sentences of each README. Since 2026-12-28 the overviews of the two reports embed that same picture (the earlier pictures, `assets/uc-architecture.svg` and `assets/ccrcc-architecture.png`, were removed); the ccRCC report was rendered again from the complete run of Block 18 v2 and the colitis report from its unchanged published run, so only the picture changed in it.
