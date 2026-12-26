# Ulcerative Colitis Target Atlas

**When a gene looks more active in an inflamed biopsy, are cells changing what they do, or are different cells arriving?**

[**Explore the interactive atlas →**](https://rsolerortuno.github.io/agentic-colitis-atlas/) · [Methods and results](GUIDE.md) · [Rebuild the atlas](docs/reproduction.md)

Start with **CXCR2**. It ranks near the top across eight biopsy cohorts. Single-cell data place most of its signal in neutrophils. After accounting for the mix of cells in each biopsy, only **17% of the original expression change** remains. That changes how we interpret the signal.

## Follow a candidate through the evidence

1. **Start with the shortlist.** Explore 16 candidates selected from a screen of roughly 26,500 genes. Each dossier explains the selection and proposes an experiment that could challenge it.
2. **Locate the signal.** Compare four single-cell atlases with Xenium, Visium and CosMx tissue sections. Check which cells express the gene and where they sit.
3. **Look for independent support.** Compare human genetics, treatment response, pathways and 3D protein structures. Follow the evidence links to see where results disagree.

## How much can you trust the ranking?

In a retrospective test against 59 clinical UC targets, the multi-omics profile reached **0.0654 average precision** versus **0.0064** for predicted tractability alone when both excluded ligand history (that comparator is not a row of the table below; it is in the ranking audit). A separate score that uses known drug history reached **0.2291**. That comparison partly rewards prior drug development. [Read the ranking audit](docs/ranking-audit.md).

Two later checks qualify the ranking. Public cohorts that played no part in building the atlas agree with its tissue effects (Spearman rho 0.83 and 0.77 in two colitis cohorts; [held-out validation](evals/heldout_v4/README.md)), and the Mendelian-randomisation hits keep their sign in an independent outcome (FinnGen R13: 56 of 64 plasma hits), but with a random-effects standard error only 23 of those 64 stay significant ([Block 16 notes](GUIDE.md)).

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

## What did the agents get wrong?

Python calculates the statistics and renders the report. Six specialist agents use five MCP servers to inspect evidence and draft explanations. We tested where that process can fail.

| Test | What we found |
| --- | --- |
| [Claim review](docs/phase-1.md) | Automated checks flagged none of 140 statements. An AI-assisted review found 6 of 677 claims unsupported by their citations and no direct contradictions. |
| [Tool failures](docs/fault-injection.md) | When one cohort replaced a multi-cohort result, a new check raised detection from 41.5% to 80.8% across 400 calls. |
| [Blinded selection](docs/epistemic-blinding.md) | Masking gene identities changed the shortlist. Hiding drug names made genes harder to recognise, but overlap with the original shortlist stayed low. |

[View the full workflow](assets/uc-architecture.png) · [Query frozen evidence via MCP](docs/mcp-setup.md)

![From biopsy cohorts to candidate dossiers, claim checks and the interactive atlas](assets/uc-architecture.png)

**Research limits.** The 16 candidates await experimental validation. The 28 November 2026 report is newer than the 11 November input manifest. Full reproduction of that report remains unconfirmed.

[Publication status](docs/publication-status.md) · [Licence: MIT for code](LICENSE), [CC BY 4.0 for reports and documents](THIRD_PARTY_NOTICES.md#licence-of-the-original-material) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Kidney cancer atlas](https://github.com/rsolerortuno/agentic-kidney-atlas)
