# Single agent vs multi-agent: the colitis four-option benchmark (Block 18 v2, X2)

The colitis counterpart of Experiment 1 of the ccRCC architecture benchmark. **Status: built and frozen, pre-registered in `evals/history.md` (2026-12-27); results are added to this file when the runs are done.**

**Question.** Does splitting the interpretation of gathered evidence across specialist agents, with or without an orchestrator, beat one agent reading everything, and is it worth its cost?

- **Suite** (`frozen/`, SHA-256 in `manifest.json`): 24 masked dossiers from 12 genes drawn by seed (three per verdict class), 12 native and 12 counterfactual with one decisive record changed. Records come from the processed atlas tables; look-alike records of other entities are mixed in.
- **Task**: six yes / no / insufficient sub-questions and a four-class verdict, by the definitions in `frozen/protocol.txt`, which every arm receives. The composition rule is the atlas's own (`src/ucatlas/composition.py`).
- **Arms**: B single agent; C specialists only (four contexts, verdict by rule); D specialists and an orchestrator. Version 1: every role on `claude-sonnet-5-5`. Version 2 (model tiers, `docs/model-tiers.md`): specialists on `claude-haiku-5-5`, B and the orchestrator on `claude-sonnet-5-5`.

```bash
python -m benchmarks.architecture_v2.run                                  # dry run: settings and call count
python -m benchmarks.architecture_v2.run --execute --claude <claude.exe> --reps 1 2 3 --structured
python -m benchmarks.architecture_v2.run --execute --claude <claude.exe> --reps 1 2 3 --structured --specialist-model claude-haiku-5-5
python -m benchmarks.architecture_v2.run --execute --claude <claude.exe> --reps 1 2 3 --structured --batch-size 12   # and with --specialist-model
python -m benchmarks.architecture_v2.evaluate structured                  # or structured_tiered, structured_load12, structured_load12_tiered
```

Limits: masked dossiers, definitions given explicitly, one disease, two models; it measures integration under stated rules, not open-ended judgement. Nothing here validates any target.
