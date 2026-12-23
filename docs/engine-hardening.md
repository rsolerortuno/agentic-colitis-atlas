# Block 1 · Base engine hardening (`feat/engine-hardening`)

Summary of deterministic hardening changes layered on top of `phase-2-ranking-stats` (`4883214`):

## 1. Calibrated abstention (`src/ucatlas/decision.py`, `src/ucatlas/verify.py`)
- Preserves full backward compatibility with archived run `runs/2026-11-28/findings.json` (16/16 nominations, 0 abstentions, `verify.py final` passes with 0 failures).
- Allows explicit slot-level abstentions via an optional `abstentions` list (`{"list": ..., "status": "insufficient_evidence", "slots": k, "reason": "...", "evidence_ids": [...]}`).
- Enforces full slot accounting (`chosen + abstained == min(PER_LIST, len(pool))`), rejects vague or malformed abstentions, verifies any `evidence_ids` cited by an abstention, and reports `abstained_slots`, `abstained_per_list`, `abstention_rate`, and `conditional_coverage`.
- Verified in `tests/test_decision_abstention.py` (5/5 passed).

## 2. Destructive-rebuild safety guard (`src/ucatlas/cli.py`, `docs/reproduction.md`)
- `ucatlas run-all --dry-run` previews which graph and processed files would be deleted vs preserved without modifying disk.
- `ucatlas run-all` without `--keep` now refuses to delete existing `data/graph/kg.sqlite` or `data/processed/*` unless `--force` / `--yes` (`-y`) is explicitly passed.
- Verified in `tests/test_cli_guards.py` (3/3 passed).

## 3. Principled deterministic direction-check improvements (`src/ucatlas/semantic.py`)
- Five general, non-overfitted improvements:
  1. Extract direction from statistically significant (`padj < 0.05`) `expression_meta` and `inflamed_vs_control` `omics_de` records even when `|log2fc| < 1.0`, plus match canonical `[... log2fc=...]` annotations in `PRINTED_LFC`.
  2. Lower `discovery_profile` direction threshold from `cohorts_up >= 5` to `cohorts_up >= 2`.
  3. Split contrastive clauses on `although`, `though`, and `yet` (preventing MR risk clauses from colliding with downstream expression clauses).
  4. Separate `tf_activity` on an explicit `"activity"` layer (`regulon` / `activity` cues) and handle `baseline ... non-response` treatment clauses.
  5. Scan verbatim `quote` fields inside curated dossier literature records (`known_literature`, `repurposing_literature`, `shortlist_literature`) using the same strict expression/no-intervention filter as `literature_relation`.
- **Sabotage evaluation on `runs/2026-11-28` (historical `evals/verifier_sabotage.json` left untouched):**
  - **False positives on all 140 real statements:** `0 / 140`.
  - **Direction flips caught:** improved from **`30/48 (62.5%)`** to **`37/48 (77.1%)`** (+14.6 pp); `number` `92/92 (100%)`, `gene` `109/109 (100%)`, `evidence` `109/109 (100%)`, `direction_with_de` `11/12 (91.7%)`.
  - **Remaining 11 missed flips (explicitly out of deterministic scope):** antibody/drug intervention in mouse colitis (1), non-significant MR trends (2), literature-reported MR in abstract prose (1), trial dosing prose (1), cross-gene Open Targets / cell-communication score comparisons (2), and literature paraphrases without matching verbatim gene/expression cues (4).
- Regression tests added in `tests/test_direction.py`.
