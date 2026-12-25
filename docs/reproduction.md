# Reproducing the ulcerative colitis atlas

## Snapshot boundaries

The supplied input manifest points to runs/2026-11-11. The archived November 28 report is a later release.
Do not claim a clean reproduction of that report from the November 11 inventory. Keep both versions separate.
The benchmark tables can be checked without clinical data or model credentials using
'uv run pytest -q tests/test_result_consistency.py'. See [the audit](phase-1.md).

## Safety guard for `ucatlas run-all`

A clean rebuild deletes existing processed tables (except cached single-cell pseudobulks) and
`data/graph/kg.sqlite`. To prevent accidental data loss:
- Preview without touching disk: `uv run ucatlas run-all --dry-run`
- Incremental rebuild preserving existing outputs: `uv run ucatlas run-all --keep`
- Explicit destructive clean rebuild (use an isolated copy): `uv run ucatlas run-all --force` (or `--yes`)

## What you need

- [uv](https://docs.astral.sh/uv/) (Python 3.12 and every package are pinned in `uv.lock`).
- About 6 GB of disk for the raw data, 16 GB of RAM.
- For a new agent run only: Claude Code logged in with a subscription (no API key is used anywhere).

## 1. Data

```bash
uv sync --frozen
uv run python -m ucatlas.download          # bulk cohorts, platforms, HGNC, HPA, Open Targets tables, UC GWAS
uv run python -m ucatlas.mr download       # Open Targets credible sets filtered to UKB-PPP pQTL (~1.8 GB streamed)
uv run python -m ucatlas.spatial_download  # Xenium GSE312420 expression files
uv run python -c "from ucatlas.spatial_download import run_extra; run_extra()"   # Xenium GSE339323 + Visium GSE189184 (with H&E)
uv run python -m ucatlas.mr_colon download # Open Targets credible sets filtered to gut eQTL (GTEx colon, CEDAR, IBDverse)
uv run python -m ucatlas.spatial_cosmx_download   # CosMx GSE312415: streams a 6.5 GB archive once, keeps 15 files (~1.6 GB)
```

Two single-cell datasets need a Broad Single Cell Portal login and are placed by hand (see `data/README.md`):
Smillie et al. 2019 (SCP259) in `data/raw/scp259/` and Gubatan et al. 2026 (SCP3755) in `data/raw/scp3755/`. GSE282122 (anti-TNF atlas, 3.0 GB) is fetched by `download.run_gse282122()` into `data/raw/gse282122/`.
Every downloaded file is listed with its URL, date, size and SHA-256 in a manifest next to it. `ucatlas.download`
also fetches the FinnGen and Liu 2023 GWAS (about 0.8 GB each), the proteomics table, the MGI reports, gnomAD constraint
and the supplementary tables of the anti-TNF atlas. Open Targets API answers (colocalisation, safety) and Europe PMC
counts are cached under data/raw/extra and data/cache, so a rebuild does not depend on the network.

## 2. Deterministic rebuild

```bash
uv run python -c "from ucatlas.reproducibility import verify; print(verify()['ok'])"   # check the frozen inputs
uv run ucatlas run-all                     # analyses, knowledge graph, verification of the saved agent run, report
uv run pytest -q                           # tests (data-free tests also run in GitHub Actions)
uv run python -m ucatlas.evaluate          # evaluation against UC clinical targets
```

`run-all` refuses to start when a frozen input, `config.yaml` or `uv.lock` differs from
`reproducibility/inputs.json`. It deletes the processed tables and the graph first and keeps only the single-cell
pseudobulk files, which come from long streaming steps. AlphaFold models and PDBe-KB ligand sites are fetched once
into `data/cache/alphafold` (not part of the frozen inputs). It does not call a language model: the agent outputs of the
published run are inputs, re-verified against the rebuilt graph.

A fresh download is not guaranteed to give the same bytes: GEO, NCBI and Open Targets update their files. The
manifests record what was used.

## 3. A new agent run

```bash
./scripts/run_informe.sh        # Windows: powershell -File scripts/run_informe.ps1
```

The orchestrator (Claude Opus) writes `runs/<date>/convergence.json`, launches six Sonnet specialists in parallel,
verifies their findings, writes the narrative, checks that every key finding reaches it, verifies the narrative and
renders `reports/uc_report.html`. Text from a language model is not bit-for-bit repeatable; the saved run is what the
report shows. Then refresh the frozen inventory with
`uv run python -c "from ucatlas.reproducibility import freeze; freeze('<run folder>')"`.

## 4. Publication

`.github/workflows/pages.yml` publishes `reports/uc_report.html` to GitHub Pages whenever it changes on `main`.

## 5. The analyses added by the review of Block 15 (2026-12-24)

All of them read what Blocks 13 and 14 already built; none changes a published estimate. Run them from the repository root.

```
# The splicing rule: nothing but the text of the genetics light may move.
# BEFORE_DIR holds copies of validation_{shortlist,known,repurposing,shortlist_calibration}.parquet and the three validation_*_summary.json built at commit d2249bd.
uv run python -m ucatlas.validation_shortlist
uv run python scripts/b15_splicing_light_check.py BEFORE_DIR        # writes evals/block13/b15_splicing_light_colitis.json, exits 1 if the rule is broken

# Sensitivity of the Mendelian-randomisation layers to heterogeneity (random-effects IVW, Egger, weighted median, Steiger)
uv run python -m ucatlas.qtl_sensitivity                            # writes evals/block13/b15_mr_sensitivity_colitis.json

# The report is byte-reproducible: two renders have the same SHA-256, and the committed file equals a fresh render (tests/test_report_is_fresh.py)
uv run python scripts/render.py 2026-11-28
uv run python scripts/validate_report.py

# The agent arms at k = 20, pre-registered in evals/history.md (B15 and its amendments); one run at a time, in isolated folders, with the Claude Code login
powershell -File scripts/run_informe_k20.ps1 -Run 2026-12-24_k20team1 -Mode team -Model claude-sonnet-5-5
powershell -File scripts/run_informe_k20.ps1 -Run 2026-12-24_k20single -Mode single -Model claude-sonnet-5-5
uv run python scripts/arms_k20_agents.py                            # writes evals/block13/b15_agent_arms_k20_uc.json
```

`scripts/verify_heldout_v4.py` of the held-out validation requires `config.yaml` and the scoring modules (`integrate.py`, `profiles.py`, `evaluate.py`, `config.py`) to stay byte-identical to the audited main, so none of these analyses puts a value in `config.yaml`.

## 6. The analyses added in Block 16 (2026-12-25)

The first four were pre-registered or labelled post hoc in `evals/history.md`; none puts a value in `config.yaml` or changes a published estimate. A second run of the four modules reproduces the tracked summaries byte for byte. Run them from the repository root.

```
# The five Mendelian-randomisation layers against an independent second outcome, FinnGen R13 ulcerative colitis (K11_UC_STRICT2, 803,752,575 bytes, MD5 c8ce47dc9a9658a0200a7978d82e9222).
# Put the file in a new folder data/raw/finngen_r13_uc_strict2/ (the URL is the constant SECOND_OUTCOME in src/ucatlas/second_outcome.py) and refreeze the inventory with
# scripts/freeze_inputs_v4.py --trees raw --exclude 'raw/extra/_manual_parts/*' --run runs/2026-11-28
uv run python -m ucatlas.second_outcome                             # reduces the file to the instrument positions, runs the engine unchanged, writes evals/block13/b16_second_outcome_colitis.json

# Post hoc: Open Targets association as a comparator of the target profile, the Hartung-Knapp adjustment of the expression meta-analysis, and the ablation of the target profile by stream
uv run python -m ucatlas.ot_comparator                              # writes evals/block13/b16_open_targets_comparator_colitis.json
uv run python -m ucatlas.meta_sensitivity                           # writes evals/block13/b16_meta_hksj_colitis.json
uv run python -m ucatlas.target_ablation                            # writes evals/block13/b16_ablation_colitis.json

# Post hoc: the independent re-implementation audit (scikit-learn and statsmodels are not otherwise required; the folder of the renal atlas is needed too)
CCRCC_REPO=../agentic-kidney-atlas uv run --with scikit-learn --with statsmodels python scripts/estimator_audit_b16.py     # writes evals/block13/b16_estimator_audit.json
```

How strong are the tests of the statistical code? `scripts/mutation_probe.py` changes one operator, constant or Boolean at a time inside named functions and runs their tests; a change that no test notices is a survivor (many are equivalent changes: a rounding digit, a default). The numbers of the entries of 2026-12-25 in `evals/history.md` come from it.

```
uv run python scripts/mutation_probe.py src/ucatlas/qtl_mr.py harmonise,per_study,summarise tests/test_qtl_mr.py,tests/test_qtl_mr_engine.py --max 120 --seed 1
```

The held-out validation of the V4 atlases was run outside the repository; `evals/heldout_v4/` archives its results with the checksums of its downloads (`tests/test_heldout_archive.py`).
