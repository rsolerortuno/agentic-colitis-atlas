# Scientific integrity audit T00–T03

Base 8334a72ffd22118afe1fdaf9542168ce69f6e2da. Implementation 35a094e9915c7cd90ac39c004c3e92ad4a496d0f. See [task records](tasks.json), [baseline](baseline/manifest.json), [initial failures](baseline/before.txt) and [tool inventory](mcp_inventory.json). The inventory covers 50 decorated definitions. Test-name mentions are not coverage. Source snapshots use normalized line endings. Prior fault-injection notes and historical QA are preserved.

## Replay from the repository root

```sh
python tests/test_integrity_offline.py
python tests/test_expression_contract.py
python tests/test_registration_offline.py
python -m pytest -q
```

Python 3.12.14 and pandas 3.0.1. The first three commands cover 8 + 6 + 2 offline tests. All passed. Initially 6/8 failed in the regression suite. Both package registration tests failed before instrumentation. The native-unit case initially errored before the legacy adapter existed. The ranking tests isolate the actual function body. The registration tests substitute a decorator and service. The fourth command failed before collection because pytest was missing. MCP was unavailable and the local checkout was older than GitHub. Selected modules were retrieved at fixed commits. Full coverage, production graphs matched to those commits and live transport remain unverified. No new model runs or benchmark scores.

## Scientific impact and residual risks

| Risk | Evidence and remaining work |
|---|---|
| Sign reversal | Fixed noun forms and simple terminal denials in signed expression. Free prose, compound negations and treatment language still require review. |
| Direction fallback | Invalid directions now raise. Mixed-case values normalize. A negative pooled effect is excluded from up even if two cohorts rose. |
| Wrong identity | Selected DE and cell tools check returned symbols outside blinded mode. Other tools need graph-backed tests. |
| Missing values | New expression adapter separates null, zero and significance. Upstream AlphaGenome, variant context and missing-value aggregation belong to T04. |
| Hardcoded groups, sample alignment | Pending original matrices and metadata in T05–06. |
| QA leakage, replicates and reporting | Historical regex scoring is not an independent benchmark. Preserve reference versions and reassess in T07–09. |

No changes to saved rankings, figures, evidence stores, answers or scoring keys. No estimate of real ranking changes. No claims of causal or clinical validity.

## Interface and review policy

Use expression(record, gene=..., layer=..., contrast=..., provenance=...) from the integrity module for measured DE. Require commit, dataset_version, input_hash and method. For an omitted historical contrast adapt_legacy also requires source and source_contrast from trusted metadata. The adapter preserves native units and explicit significance. Without a significance flag the fallback is adjusted p below 0.05. render_expression is opt-in. The legacy report generator has not been migrated.

Accept supported fields, reject contradictions or missing evidence, split partial statements, flag ambiguity for review and label hypotheses explicitly. This policy still needs human review for prose that the verifier cannot parse.

Set ATLAS_INTEGRITY_LOG to a private writable JSONL file and ATLAS_DATA_VERSION to a verified data version to opt in. Keep logs outside version control. The guard records selected fields, errors and available evidence IDs, excluding free queries and suppressing gene identifiers and evidence IDs under blinding. Counts are requested bounds before any internal caps. Paths must be writable. A failed log write raises an error. Disabled by default.

No compatible local UC graph was found.
