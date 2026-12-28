# Objective and operating guide

This is the English working guide to the [project brief](../OBJECTIVE.md) (translated from the Spanish original `OBJETIVO.md`).
The original describes planned milestones. See [the audit](phase-1.md) for what has actually been checked.

## Purpose

The ulcerative colitis atlas presents a reproducible, evidence-linked synthesis of published biomedical research.
It builds on the architecture of the kidney project. Readers can inspect the records behind a claim,
see which checks ran, and distinguish retrospective findings from open questions. The software does
not establish clinical benefit or experimental validation.

## Working rules

- Use public resources and respect provider-specific terms. Keep credentials, raw matrices, private
  drafts and internal company material outside version control.
- Preserve stable entity identifiers and previous symbols. Track sources and versions explicitly.
  Refer to config.yaml for current identifiers, rather than copying the provisional IDs in the brief.
- Keep numerical computation in deterministic code. Validate structured responses, link numbers to
  evidence records and preserve the original evidence fingerprints.
- Isolate runs. Use a separate run folder and avoid concurrent writes to the same inputs.
  Keep a record of changes, checks, unresolved questions and their impact.
- Distinguish machine checks from human assessment. Follow the [capture protocol](first-pass.md)
  before any review in a new first-pass evaluation.

## Map of the original milestones

| Milestones | Deliverable | How to inspect it |
|---|---|---|
| M0–M2 | Environment, cohort inventory and expression summaries | Frozen dependencies, data README and per-cohort records |
| M3–M5 | Literature, graph provenance and MCP interfaces | Source identifiers, unresolved evidence checks and tool tests |
| M6–M7 | Specialist outputs, synthesis and browser report | Run files, citation links, coverage and scope of automatic checks |
| M8–M10 | Evaluation, reproduction and distribution | Results JSON, regenerated tables, manifest and repository history |
| M11–M13 | Cell and tissue views, composition and candidate summaries | Dataset labels, study limitations and supporting records |
| M14–M16 | Genetics, pathways and treatment sections | Coverage, caveats and distinction between association and causality |
| M17–M18 | Repeated reports, agent comparisons and final presentation | Run dates, denominators, checks and limitations |

## Reading and reproducing a release

Start from [the report](https://rsolerortuno.github.io/agentic-colitis-atlas/) or the local HTML.
Use the [reproduction guide](reproduction.md) for dependencies and data requirements.
Use an isolated copy for a rebuild because the full command clears processed tables.
A clean unit-test run alone cannot demonstrate that the published data were reproduced.
Keep historical prompts attached to their original commits. The active agent definitions and the
two command guides were already written in English at the baseline commit.

## Completion and exclusions

Record checks, skipped tests and unresolved sources in the status log. Complete a milestone only
when its supporting evidence is available. If model access is exhausted, retain the last complete
run and resume from a recorded checkpoint. Alternative diseases, internal datasets and experimental
validation are outside the original release scope.
