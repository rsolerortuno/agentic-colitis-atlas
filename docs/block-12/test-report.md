# Block 12 Test, Integrity & Diff Audit Report

**Date (UTC):** `2026-12-23`
**Coordinator repo (`uc-graphrag`):** local branch `block12/evaluation-and-transfer` (base `main` `7567ff38dde38401ba8977f46349b703519b6d74`)
**Renal worktree (`ccrcc-graphrag-b12`):** local branch `block12/evaluation-and-transfer` (base `main` `0f55255056c5a7bdc1ac2477727cead54696fabb`)

---

## 1. Automated Verification Commands & Real Outputs

| Suite / Check | Exact Command | Real Result | Status |
|---|---|---|---|
| Block 12 + core metrics + engine + coverage (`uc-graphrag`) | `uv run pytest -q tests/test_block12.py tests/test_evaluate_metrics.py tests/test_engine.py tests/test_coverage_declarations.py` | `26 passed` (after adding `test_block12_live_and_audit_artifacts_integrity`) | **PASS** |
| Full offline suite excluding MCP (`uc-graphrag`) | `uv run pytest -q -m "not network" --ignore=tests/test_atlas_mcp.py` | `229 passed in 253.99s` | **PASS** |
| MCP offline suite (`uc-graphrag`) | `uv run pytest -q tests/test_atlas_mcp.py` | `4 passed in 4.54s` (`233` total passed pre-expansion; `234` post-expansion) | **PASS** |
| Renal offline suite (`ccrcc-graphrag-b12`) | `uv run pytest -q -m "not network"` | `74 passed, 64 skipped, 4 deselected in 29.82s` (64 skipped require local `data/` intentionally kept untouched in main clone) | **PASS** |
| Archived UC report validation | `uv run python scripts/validate_report.py` | `claims: 823 \| distinct evidence ids: 1768 \| citation links: 2081 \| external resources: 0 \| report valid` | **PASS** |
| Publication consistency check | `uv run python -c "from ucatlas.publication import regenerate; regenerate(check=True)"` | `PUBLICATION_CHECK_OK` | **PASS** |
| Archived UC 2026-11-28 verifier check | `uv run python scripts/verify.py final 2026-11-28` (followed by `git checkout -- runs/2026-11-28/verification_final.json`) | `statements checked: 140 \| unsupported claims: 0 (semantic: 0, stale: 0)` | **PASS** |
| Secret & token scan (all Block 12 files across both repos) | Regex scan (`sk-ant-*`, `sk-proj-*`, `AIza*`, `ghp_*`, `Bearer *`) | `files=57, hits=0` (`0` secrets in repo or bundle) | **PASS** |
| Minimal public release bundle audit (`B12-M57`) | `uv run python -m ucatlas.block12.rights_release_m57` | `25` files, `0` secret hits, stripped `public_summary_clean.html`, excludes GSE189184 H&E, verbatim PubMed quotes, AlphaGenome, session logs, reverse keys | **PASS** |

---

## 2. Frozen Asset & Immutability Verification

- **UC `data/graph/kg.sqlite` SHA-256:** `CA7806311DDD8E418463764BF3653A694F008D698E26E3BDFF402ED4F2164EB6` (byte-identical before and after Block 12).
- **ccRCC `data/graph/kg.sqlite` SHA-256:** `70AA58EE91E25ACA76239954743757BBA33020AC3A66C2233EE0BB6F2FD29977` (byte-identical before and after Block 12).
- **Historical `runs/`, `evals/`, `reports/uc_report.html`, `main`:** zero modifications (`git diff main -- runs/ evals/ reports/` empty).
- **Private files protected by `.gitignore`:** `data/block12/` (containing reverse blinding maps `data/block12/maps/`, execution cache/logs `data/block12/execution_log.jsonl`, human validation private key `data/block12/human_validation_private/`, and minimal bundle staging `data/block12/public_minimal_bundle/`) is gitignored and never committed.

---

## 3. Operational Failures Encountered & Fixed During Block 12

1. **PowerShell 5.1 empty-argument stripping (`--setting-sources ""`):** Fixed by invoking `claude.exe` exclusively via Python `subprocess.run` list arguments in `src/ucatlas/block12/registry.py`.
2. **Codex CLI stdin/CLI-arg handling on Windows:** Initial positional prompt argument worked for short prompts but failed on long JSON batches (`ccrcc/drugs_visible/batch_02`) and truncated stderr at the Codex banner (`[:240]`). Fixed in `registry.py` by passing prompts via `codex exec -` over `stdin` and logging the tail of `stderr` (`[-500:]`), which immediately revealed the real ChatGPT Plus usage limit error (`try again at 8:40 PM`).
3. **ccRCC module path patching in read-only cross-repo imports:** Initial `reconcile_ccrcc()` and `ccrcc_faults_m52.py` runs missed `ccrcc.scores` / `ccrcc.layers` / `ccrcc.literature_entities` data paths; fixed by patching all 6 renal modules to point read-only to the `data` folder of the ccRCC checkout (`CCRCC_DATA`; by default the sibling folder `ccrcc-graphrag/data`), yielding exact reconciliation (`AUROC 0.895`, `AP 0.0460`, `13/75`).
4. **System sleep mid-Phase 2 (`task-2922`):** Laptop suspended at run `41/52`; killed stalled process and resumed cleanly from `ExecutionRegistry` disk cache, completing all remaining `11/52` runs (`52/52`, `errors = 0`).
5. **`figures_b12.py` ccRCC universe key:** Fixed `m49['ccrcc']['universe']` → `m49['ccrcc']['universe_recomputed']` and added explicit denominators (`n=30..400` vs `n=19`) to `fig6`; regenerated all 6 HTML figures cleanly.
