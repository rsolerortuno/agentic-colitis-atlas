# Ulcerative Colitis Target Atlas

[Manuscript validation, corrections and limits of automated checks](docs/manuscript-validation.md)

[![tests](https://github.com/rsolerortuno/agentic-colitis-atlas/actions/workflows/tests.yml/badge.svg)](https://github.com/rsolerortuno/agentic-colitis-atlas/actions/workflows/tests.yml)

**Which genes are worth testing first as ulcerative colitis (UC) drug targets? This atlas ranks them by combining every public omic layer, from biopsy RNA to single cells, tissue sections and human genetics, and checks each sentence it writes against the evidence behind it.**

[**Explore the interactive atlas →**](https://rsolerortuno.github.io/agentic-colitis-atlas/) · [Methods and results](GUIDE.md) · [Rebuild the atlas](docs/reproduction.md) · [Kidney cancer atlas, same engine](https://github.com/rsolerortuno/agentic-kidney-atlas)

## Why combine every omic

Each omic answers one question and has one blind spot. Bulk RNA mixes cell types, single-cell data come from few patients, genetics says little about the tissue, and drug databases only know what has already been tried. A target picked from one layer inherits that layer's blind spot.

**CXCR2 shows the problem.** It ranks near the top across eight biopsy cohorts. Single-cell data place most of its signal in neutrophils, and after accounting for the mix of cells in each biopsy only **17% of the original expression change** remains. CXCR2 marks neutrophils arriving, not the tissue changing. No single omic shows that; together they do.

So the atlas asks every layer its own question about the same gene, puts the answers on one scale, and ranks a gene highly when several layers agree.

## How the omics add up

Every layer has one of three roles, defined under the table, so none is left out.

| Omic layer | Question it asks | Role |
| --- | --- | --- |
| Biopsy RNA, 8 cohorts | Is the gene changed in UC, in every cohort and within the same patient? | **Score**: expression, replication, inflammation · **Light**: reproducible |
| Cell mix of each biopsy | Does the tissue change, or do cells arrive? | **Score**: target profile · **Light**: tissue change |
| Single cells, 4 atlases | Which cell makes it? | **Light**: cell source |
| Tissue sections (Xenium, CosMx, Visium) | Where does it sit, and next to which cells? | **Context** |
| Proteomics | Does the RNA change show up as protein? | **Light**: protein |
| Human genetics: Open Targets, Mendelian randomisation (plasma, colon, gut cells), variant effects predicted from DNA sequence | Does the gene cause disease, and in which direction? | **Score**: genetics · **Light**: causal genetics · starts the genetics-first list |
| Disease activity | Does it follow how severe the disease is? | **Score**: biomarker profile |
| Pathways, cell-to-cell signalling, treatment response | Which circuits drive disease, and who responds to which drug? | **Context** |
| Literature | What is published, checked word for word? | **Score**: literature · **Light**: literature |
| Drugs, tractability, protein structure, safety, mouse models | Can a drug reach it, is it safe, has it been tested in colitis models? | **Score**: tractability · **Lights**: druggable, safety, mouse |

- **Score** adds points to the scores that rank every gene: the convergence score (six streams) and the target and biomarker profiles, which use measurements only. Each stream is scaled from 0 to 1 and multiplied by a weight fixed in [`config.yaml`](config.yaml) before the results were examined. In the convergence score no stream can supply more than 2 of the 7.5 points, and biopsy RNA supplies three of the six streams, 4 of the 7.5 points.
- **Light** is a green, amber, red or grey check that each shortlisted gene gets for each question. Green adds 2 points, amber 1 and red takes away 1. Grey means no data and adds nothing, so a gene never gains from a missing measurement. The mouse light is shown but not scored. Mendelian randomisation sets a light but is in no score; making it a stream would need its own pre-registration.
- **Context** appears in the report and is read by the specialist agents, but changes no number.
- **Declared gaps.** A layer that cannot be built is declared, not dropped: no public UC mucosal phosphoproteome or colon protein-QTL study exists, controlled-access genomics was not requested, and the host microbiome is not built ([coverage standard](docs/coverage-standard.md)).

## How it works, step by step

1. **Measure.** Python runs every statistic on public data: eight biopsy cohorts, single cells, tissue sections, genetics, pathways, treatment response and drug databases. No language model sees raw data or computes a number.
2. **Store with receipts.** Each result enters a knowledge graph as a claim attached to an evidence record that holds the value, the dataset and the date. The database refuses a claim without a record.
3. **Score.** Fixed rules turn the layers into a ranking of about 26,500 genes, with an interval from 1,000 random re-weightings, and into nine lights for every shortlisted gene.
4. **Interpret.** Six specialist agents read the graph through five MCP servers, each with its own limited tools, and write short findings: expression, cells, pathways, translational questions, external genetics and drugs, and literature. An orchestrator writes the summary and checks that every key finding reaches it.
5. **Verify.** A checker tests every sentence. The cited record must exist and belong to the same gene, each number must match its field with the right sign and unit, the up or down wording must agree with the data, and the record must not have changed since the agent read it. Sentences that fail are removed.
6. **Render.** Python builds the interactive report. No language model writes a number or the HTML.

![Architecture of the atlas: public data layers, deterministic analysis, evidence graph, MCP servers, agents, checks and the interactive report](assets/architecture.png)

## Explore it

| Question | Where to look in the atlas |
| --- | --- |
| Does the signal replicate? | Compare the eight biopsy cohorts, then the protein level in an independent proteomics study. |
| Which cells carry it? | Compare four single-cell atlases with Xenium, CosMx and Visium tissue sections. Check how much of the change survives the adjustment for cell mix. |
| What kind of target might it be? | Compare human genetics, treatment response, pathways and 3D protein structures. Then open the 16 candidates selected from a screen of about 26,500 genes: each dossier explains the choice and proposes an experiment that could disprove it. |

## Ask it from your own AI app

You can put this atlas inside Claude Desktop, Claude Code, Codex or Antigravity and ask it questions in plain words. The server (`colitis-atlas`) is read-only and offline: it opens a local copy of the evidence graph, never writes to it and makes no network call. Four steps, about five minutes:

1. **Get the code and its environment** (you need [uv](https://docs.astral.sh/uv/)): `git clone https://github.com/rsolerortuno/agentic-colitis-atlas` then, inside the folder, `uv sync --frozen`.
2. **Download the evidence package** (73 MB): [colitis-atlas-package-2026.12.29.zip](https://github.com/rsolerortuno/agentic-colitis-atlas/releases/download/atlas-package-2026.12.29/colitis-atlas-package-2026.12.29.zip). Check it before you use it: `Get-FileHash .\colitis-atlas-package-2026.12.29.zip -Algorithm SHA256` must print `0f0b38da80065c5bd5ba768e57b4cd7c65f7140d38b58310a42b086ea3f270b6`. The package holds the evidence graph of this atlas (graph v4.1: `protein_changed_in` has the 3,697 protein results that pass the atlas BH threshold, the 2,415 others are `measured_in`), the same records the report cites, with the HGNC alias and previous symbols (`aliases.json`), so that it resolves a gene by an old name with no repository. It leaves out, because of publisher licences, the verbatim PubMed sentences and the registry of PubMed quotes (`pubmed_quotes.json`), and it holds no raw matrices or images.
3. **Install it.** Nothing leaves your machine: `uv run colitis-atlas install colitis --source .\colitis-atlas-package-2026.12.29.zip`, then `uv run colitis-atlas doctor` (it re-checks the SHA-256 of every file).
4. **Connect your app.** `uv run colitis-atlas mcp config --client claude-desktop` prints the block to paste into its configuration file (Claude Desktop: Settings, Developer, Edit config; then restart it). For Claude Code use `--client claude-code-command`; for Codex `--client codex`; for Antigravity `--client antigravity`. The Microsoft Store version of Claude Desktop keeps its file in another folder: see [docs/mcp-setup.md](docs/mcp-setup.md).

Then ask. Three questions to start with; the tools return records with their evidence ids and the app writes the answer:

| You ask | The atlas returns (real records of the installed package) |
| --- | --- |
| "With colitis-atlas, what does the atlas hold for OSM in ulcerative colitis, and is its rise in the biopsies a tissue change or cells arriving? Cite the evidence ids." | Up in the cross-cohort meta-analysis (log2FC 2.37, adjusted p 5.1e-9; significant up in 8 cohorts, down in none); after adjusting for the cell mix of each biopsy only 17 % of the change is left (adjusted log2FC 0.41), so it is partly composition; single cells place it mainly in T/NK cells |
| "Is SERPINB5 an epithelial gene, and does its rise survive the adjustment for cell composition?" | Meta-analysis log2FC 3.01 (adjusted p 1.2e-30), protein up in inflamed UC (log2 ratio 0.32, adjusted p 0.04), 68 % of the change retained after the composition adjustment (intrinsic), dominant lineage epithelial, and a gut-eQTL Mendelian randomisation record (odds ratio 1.07 per SD) |
| "Check this sentence against the atlas: OSM RNA is lower in inflamed colon than in controls (log2FC 2.37)." | Rejected: the text says down next to a log2FC of the opposite sign. With "higher" the same sentence passes; with log2FC 5.00 it fails as an unmatched number |

Every figure the app writes can be checked with the tool `verify_claims`, which is the same verifier the atlas uses on its own agents. The answers stand on the frozen evidence (each record names its cohort and date); this is a research tool, not clinical advice. Other commands, the eight tools and the two guided prompts are in [docs/mcp-setup.md](docs/mcp-setup.md).

## How far to trust it

| Question | What we measured |
| --- | --- |
| Does it recover known targets? | Against 59 clinical UC targets the target profile reached **0.0654 average precision**, against **0.0064** for predicted tractability alone, both without ligand history (that comparator is not a row of the table below; it is in the [ranking audit](docs/ranking-audit.md)). A score that uses known drug history reached 0.2291, which partly rewards prior drug development. |
| Does every layer pull its weight? | In the target profile only expression is detectably needed, and 59 known targets are too few to say more. Removing the rise in expression cuts average precision from 0.062 to 0.020; removing genetics, tissue change or tractability does not change it detectably, although the AUROC falls most without tractability (0.845 to 0.739) ([ablation, post hoc](evals/block13/b16_ablation_colitis.json)). The other layers stay because each asks a question the benchmark cannot, such as which cell makes the gene. |
| Does it hold on data it never saw? | Public cohorts that played no part in building the atlas agree with its tissue effects (Spearman rho 0.83 and 0.77 in two colitis cohorts; [held-out validation](evals/heldout_v4/README.md)). Mendelian-randomisation hits keep their sign in an independent outcome (FinnGen R13: 56 of 64 plasma hits), but with a random-effects standard error only 23 of those 64 stay significant. |
| Are the written findings right? | Automated checks flagged none of the 104 statements of the published run, and dropped 21 specialist findings before the text was assembled (none is in the report). An AI-assisted reader found 29 of 471 claims unsupported by their citations (2 contradicted, 27 not in the cited record; [reading check](evals/block13/2026-12-26_v2decision1c_claim_check.json)). |
| What happens when a tool fails? | When one cohort replaced a multi-cohort result, a new check raised detection from 41.5% to 80.8% across 400 calls ([tool failures](docs/fault-injection.md)). Masking gene identities changed the shortlist; hiding drug names made genes harder to recognise, but overlap with the original shortlist stayed low ([blinded selection](docs/epistemic-blinding.md)). |

<details>
<summary>Show the full benchmark table, including historical cutoffs</summary>

<!-- benchmark:start -->
Retrospective recovery of clinical references (tie-aware step-function Average Precision [AP] as primary metric; midrank AUROC and tie-aware Recall@100 as secondary). Genes without a UC clinical label are unlabeled (untested), not confirmed negatives. Prevalence (n/universe) is the random-ranking AP baseline. Step-function AP groups tied scores by threshold and differs from trapezoidal PR-AUC. The 59 clinical references are distinct from the 16 decision cards (each reference = 1.69 pp of Recall@100). Convergence v1 reuses literature and drug history; the target profile excludes direct UC clinical drug history, while predicted tractability retains ligand history (tested separately without ligand history). The temporal rows below are retrospective (preserved for continuity): ≥ 2018 (n = 4) is descriptive and ≥ 2016 (n = 20) is exploratory retrospective; strictly dated holdouts with inputs frozen before 2016-01-01 and 2020-01-01 (excluding post-cutoff/unknown-dated evidence and non-freezable Open Targets 26.09 snapshots) are reported alongside in docs/temporal-holdout.md and evals/temporal_holdout.json. Intervals use a stratified paired bootstrap (2,000 replicates, seed 42).

| Reference | Score | Universe (prevalence) | AP (95% CI) | AUROC (95% CI) | Recall@100 | Median rank |
| --- | --- | --- | --- | --- | --- | --- |
| UC clinical targets | convergence v1 (incl. literature + drugs) | 26,551 (0.22%) | 0.0614 (0.0259–0.1279) | 0.874 (0.832–0.914) | 10/59 (16.9%) | 1,108 |
| UC clinical targets | expression alone | 26,551 (0.22%) | 0.0108 (0.0065–0.0206) | 0.763 (0.698–0.825) | 3/59 (5.1%) | 3,454 |
| UC clinical targets | target profile (M14) | 26,551 (0.22%) | 0.0618 (0.0176–0.1348) | 0.845 (0.800–0.886) | 7/59 (11.9%) | 2,915 |
| UC clinical targets | predicted tractability alone | 26,551 (0.22%) | 0.0081 (0.0064–0.0096) | 0.816 (0.764–0.860) | 0–49/59 (exp 0.9, 1.6%) | 2,648.5 |
| UC clinical targets | target profile, tractability without ligand history | 26,551 (0.22%) | 0.0654 (0.0158–0.1377) | 0.826 (0.776–0.869) | 7/59 (11.9%) | 3,646 |
| First UC trial ≥ 2018 (descriptive, n=4) | convergence v1 (incl. literature + drugs) | 26,496 (0.02%) | 0.0006 (0.0003–0.0026) | 0.770 (0.603–0.934) | 0/4 (0.0%) | 5,766 |
| First UC trial ≥ 2018 (descriptive, n=4) | expression alone | 26,496 (0.02%) | 0.0003 (0.0002–0.0007) | 0.647 (0.419–0.823) | 0/4 (0.0%) | 7,020.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | target profile (M14) | 26,496 (0.02%) | 0.0004 (0.0004–0.0006) | 0.755 (0.715–0.795) | 0/4 (0.0%) | 6,563 |
| First UC trial ≥ 2018 (descriptive, n=4) | predicted tractability alone | 26,496 (0.02%) | 0.0008 (0.0007–0.0008) | 0.901 (0.899–0.903) | 0–4/4 (exp 0.1, 1.9%) | 2,626 |
| First UC trial ≥ 2018 (descriptive, n=4) | target profile, tractability without ligand history | 26,496 (0.02%) | 0.0004 (0.0004–0.0006) | 0.772 (0.738–0.805) | 0/4 (0.0%) | 6,126.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | convergence v1 (incl. literature + drugs) | 26,460 (0.08%) | 0.0117 (0.0031–0.0522) | 0.806 (0.705–0.891) | 3/20 (15.0%) | 2,550 |
| First UC trial ≥ 2016 (exploratory, n=20) | expression alone | 26,460 (0.08%) | 0.0029 (0.0012–0.0106) | 0.686 (0.565–0.803) | 1/20 (5.0%) | 5,530.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | target profile (M14) | 26,460 (0.08%) | 0.0120 (0.0025–0.0529) | 0.798 (0.716–0.871) | 3/20 (15.0%) | 5,437 |
| First UC trial ≥ 2016 (exploratory, n=20) | predicted tractability alone | 26,460 (0.08%) | 0.0023 (0.0015–0.0034) | 0.777 (0.677–0.875) | 0–15/20 (exp 0.3, 1.4%) | 2,609 |
| First UC trial ≥ 2016 (exploratory, n=20) | target profile, tractability without ligand history | 26,460 (0.08%) | 0.0088 (0.0025–0.0360) | 0.811 (0.732–0.880) | 3/20 (15.0%) | 5,170.5 |
<!-- benchmark:end -->

</details>

## Run it yourself

You need [uv](https://docs.astral.sh/uv/).

```bash
uv sync --frozen
uv run pytest -q -m "not network"    # the tests that need no downloaded data
```

The full rebuild downloads about 6 GB of public data and runs `uv run ucatlas run-all`, which refuses to start if an input, the configuration or the lock file has changed ([step-by-step guide](docs/reproduction.md)). To query the frozen evidence without rebuilding it, see [Ask it from your own AI app](#ask-it-from-your-own-ai-app).

## Where things are

| Path | What it holds |
| --- | --- |
| `config.yaml` | every threshold and weight, fixed before the results were examined |
| `src/ucatlas/` | the code: statistics, graph, scoring, verifier, report |
| `.claude/agents/` | the specialist agents and their tools |
| `runs/` | saved agent outputs and their verification |
| `evals/` | benchmarks, validations and the [history of every change](evals/history.md) |
| `docs/` | audits and guides |
| `reports/` | the interactive HTML report |

## Limits, licence and citation

**Research limits.** The 16 candidates await experimental validation. The 28 November 2026 report is newer than the 11 November input manifest, so a full reproduction of that report is unconfirmed. [Publication status](docs/publication-status.md)

[Licence: MIT for code](LICENSE), [CC BY 4.0 for reports and documents](THIRD_PARTY_NOTICES.md#licence-of-the-original-material) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [How to cite](CITATION.cff)
