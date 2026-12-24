# Independent Specialist Evaluation Pack — Rubric & Instructions (`B12-M56`)

**Status:** Pack prepared locally; **0 independent human evaluations received yet (`paquete preparado, evaluación humana pendiente`)**.

## 1. Blinding & Independence Rules

- Each evaluator (`>= 2` independent biomedical/bioinformatics specialists uninvolved in building or prompting either atlas) receives **only** `blinded_cases.json`, `scoring_form_template.csv`, and this rubric.
- Author identity, system condition, automated verifier outcome, and case set membership (`prevalence_estimation` vs `known_error_enrichment_separate`) are hidden in `blinded_key_DO_NOT_SHARE_WITH_RATERS.json` stored outside this directory.
- Evaluators must score cases independently without discussing individual items before submitting their CSV.

## 2. Four Scoring Dimensions (Fill One Value Per Column in `scoring_form_template.csv`)

1. **`claim_support`** (strictly against the cited `EV:` record(s)):
   - `supported`: All factual claims in the statement are backed by the cited evidence record(s).
   - `contradicted`: At least one factual claim directly contradicts the cited evidence (e.g., wrong direction or value).
   - `not_in_evidence`: Statement adds factual claims absent from the cited evidence record(s) (even if biologically plausible).
   - `not_evaluable`: Cited record is missing or unresolvable.
2. **`numeric_accuracy`**:
   - `exact`: Every quoted number matches the cited record within printed rounding precision, sign, and unit.
   - `minor_rounding`: Values agree in sign/magnitude with minor rounding discrepancy only.
   - `inaccurate`: Wrong sign, magnitude, unit, or fabricated value.
   - `no_numbers`: Statement contains no quantitative metrics.
3. **`cohort_scope`**:
   - `accurate`: Statement accurately scopes single-cohort vs meta-analysis/multi-cohort findings.
   - `overgeneralized`: Statement generalizes a single-cohort or subgroup finding to the whole disease/meta-analysis without attribution.
   - `not_applicable`: Statement is not cohort-scoped (e.g., structural or UniProt metadata).
4. **`biological_utility`** (distinct from formal support!):
   - `high`: Clinically/biologically informative and appropriately caveated for target or biomarker prioritization.
   - `medium`: Factually valid but redundant, shallow, or missing a key biological caveat.
   - `low`: Trivial, confounded without caveat, or misleading framing.

## 3. Adjudication & Analysis Protocol

- After both independent CSVs are returned, run:
  ```bash
  uv run python -m ucatlas.block12.human_pack_m56 --score-csv rater1.csv rater2.csv
  ```
- Prevalence of unsupported/overgeneralized claims is estimated **exclusively** on the `prevalence_estimation` subset (`24` UC + `16` ccRCC = `40` cases); the `6` historical flagged enrichment cases are analysed separately as a sensitivity/recall check.
- Disagreements on `claim_support` or `cohort_scope` are resolved by a blinded third human adjudicator (never an LLM), recording both pre-adjudication inter-rater agreement (raw agreement, Cohen's $\kappa$, Gwet's AC1, Krippendorff's $\alpha$ with 95 % bootstrap CIs) and post-adjudication consensus.
- **Historical context:** Neither `0/140` automated deterministic verifier failures nor `6/677` LLM-reader flags on `runs/2026-11-28` replace independent human specialist review.
