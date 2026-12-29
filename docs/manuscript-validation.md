# Evidence boundaries for the manuscript

The archived outputs describe particular runs. A positive automatic verdict cannot establish factual accuracy. Use the linked source records for any scientific assertion. Keep exploratory rankings separate from clinical effectiveness and causal claims.

## Colitis

The [reader audit](../evals/block13/2026-12-26_v2decision1c_claim_check.json) flagged 29 of 471 atomic claims in 104 statements. The reader classified 27 as unsupported by the cited evidence and 2 as contradicted. Exclude flagged wording pending source review. The reader was a model and its labels are not expert adjudications.

* CFB, EV:proteomics_de:d0a797252888. Protein log2 ratio +0.238, atlas BH-adjusted p approximately 0.0237. The source authors did not call it significant. Among 381 eligible RNA changes, 293 (76.9%) agreed in sign with a protein result at atlas BH-adjusted p below 0.05. Using the source authors' significance flag with the same denominator and sign rule gives 171 (44.9%). The second calculation is a post hoc sensitivity check.
* MMP10, EV:literature:12aa37a7bfcb, PMID 34298022. The cited comparison was preclinical colitis versus controls. It cannot substantiate active disease versus remission.
* The graph v4 labelled all 6,112 protein results as protein_changed_in, 2,415 of them without a change at the atlas BH threshold. The graph is now **v4.1**: the predicate of those 2,415 edges is `measured_in`, so `protein_changed_in` has exactly 3,697 edges and none with padj >= 0.05; no node, no evidence record and no other edge changed (`scripts/rebuild_graph_v41.py`, offline, deterministic; `evals/block13/m71_kg_hashes_colitis.json`). SHA-256 of `data/graph/kg.sqlite`: v4 (6,112 raw edges, kept locally as `data/graph/kg_v4_raw_6112.sqlite`) `C1D9A27089219A02258DC467D4E2E5A017E0E0925BDD989B406D45B7B6F108E0`; v4.1 `BA4C4AEE09F720E4D404FA5215345F7803B5A622640329F8497D85AB6742EF19`. The runs, the reports and the packages published before 2026-12-29 were made on v4; their evidence records are the same ones, so they still verify. The revised producer and the source MCP tools neighbors and evidence_for distinguish measurements from changes.
* The MSCCR analysis uses 135 matched patient pairs. Permuting the second group after patient alignment reproduced all 20,383 archived effects, standard errors and p values. The previous positional implementation depended on identically ordered lists, which the archived pipeline supplied.
* The approved ITGB7 answer key now excludes etrolizumab. The frozen Open Targets record only reports PHASE_3. The old reserved set contains a superseded positive example. Do not compare its scores across specifications without relabelling and versioning.

## Reproduction and scoring

From the repository root with the archived local inputs, run:

```sh
uv run --frozen python scripts/check_paper_inputs.py
uv run --frozen python -m pytest -q
uv run --frozen python -m ucatlas.qa_strict answers.json
```

The last command checks a separate canonical JSON response file. Use the snapshot string from evals/qa_v3.yaml and a claims object keyed by question ID. Each value is one assertion using the exact fields and canonical units of expected_claim. Omit tol and subject_aliases. Replace entities by one entity and allowed_statuses by status (not_measured for both measurement questions). Missing answers or null are abstentions. Extra or inconsistent fields fail. Use fractions between 0 and 1, not percentages. Supply the answer before inspecting the reference key.

The JSON score measures agreement with the specified key only. It does not check prose or prove a source supports the original answer. Report coverage and abstentions separately. Do not use the free-text parser as an independent accuracy endpoint. The regression examples were used during development. Historical benchmark and model-reader results must retain their original run IDs and grading versions.
