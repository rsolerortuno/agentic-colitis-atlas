# English Repository Normalisation Inventory & Equivalence Table (M32)

- **Normalisation date:** `2026-12-22`
- **Branch:** `ra/english-normalisation`
- **Purpose:** Remove the remaining Spanish islands in filenames, Claude Code subagent definitions, slash-command skills, launcher scripts, and code/documentation strings so the public repository is consistently English-only while keeping archived experimental runs bit-for-bit untouched for scientific provenance.

---

## 1. Frozen vs. Renameable Boundary

### Frozen (NEVER rewritten — preserved as provenance records)
Historical runs and archived publications retain the exact agent, skill, and script names that were active when those runs were executed. Rewriting archived provenance files would falsify the historical record of how the published outputs were generated.

| Frozen Path | Reason Preserved |
|---|---|
| `runs/**` (including `runs/2026-11-28/`, `runs/last_informe_session.json`, `findings.json`, `verification_*.json`) | Archived experimental runs and audit trails; preserve original execution provenance verbatim. |
| `reports/uc_report.html` | Frozen published ulcerative colitis report. |
| `evals/claim_check.json` | Frozen `2026-11-28` claim-checker evaluation output recording the reader filename active at evaluation time. |
| `data/literature/shortlist/classified/batch_004.jsonl` | Cached PubMed bibliographic author metadata (contains a proper-noun accented surname). |
| `examples/rheumatoid_arthritis/` | Preserved Block 7 historical artifact. |
| `config.yaml` (L13) & `src/ucatlas/external.py` (L146) | Bilingual PubMed / Europe PMC search synonym `"colitis ulcerosa"` preserved so literature query behavior does not change. |
| `docs/english-normalisation.md` (this file) | Carries the historical old → new equivalence table below. |

### Renameable (migrated with `git mv` in one commit per category)
1. **Files (1):** `OBJETIVO.md` → `OBJECTIVE.md` (translated cleanly to English alongside `docs/OBJECTIVE.md`, plus explicit language policy note in `README.md`).
2. **Agents (10):** All ten `.claude/agents/*.md` subagent definitions and their code/doc references.
3. **Skills & launchers (5):** `.claude/commands/informe.md`, `.claude/commands/informe_single.md`, `scripts/run_informe.ps1`, `scripts/run_informe.sh`, `scripts/run_informe_single.ps1`.
4. **Comments, docs & strings:** Remaining Spanish references and strings in `src/ucatlas/` (`assemble.py`, `claim_check.py`, `expert_review.py`, `cli.py`, `kg_build.py`, `literature.py`, `provenance.py`, `runs.py`, `shortlist_literature.py`, `agent_benchmark.py`), `scripts/` (`integrate.py`, `verify.py`), `docs/` (`OBJECTIVE.md`, `evaluator-pack.md`, `expert-review-redo.md`, `first-pass.md`, `publication-status.md`, `ra-before-after.md`, `reproduction.md`), `evals/` (`history.md`, `results.md`), `README.md`, and `PROGRESS.md`.
   *(Note: bilingual PubMed/Europe PMC query strings in `config.yaml` and `src/ucatlas/external.py` match published disease synonyms and are reviewed carefully to ensure zero functional drift.)*

---

## 2. Old → New Equivalence Table (Effective `2026-12-22`)

Archived runs under `runs/` and the archived report `reports/uc_report.html` reference the **Old name** because those were the exact paths active when the runs were produced. All new runs from `2026-12-22` onward use the **New name**.

| Category | Old Name (Archived Runs) | New Name (`2026-12-22` onward) |
|---|---|---|
| Project brief | `OBJETIVO.md` | `OBJECTIVE.md` (English; working guide in `docs/OBJECTIVE.md`) |
| Subagent | `.claude/agents/agente-expresion.md` (`agente-expresion`) | `.claude/agents/expression-agent.md` (`expression-agent`) |
| Subagent | `.claude/agents/agente-celular.md` (`agente-celular`) | `.claude/agents/cell-agent.md` (`cell-agent`) |
| Subagent | `.claude/agents/agente-vias.md` (`agente-vias`) | `.claude/agents/pathway-agent.md` (`pathway-agent`) |
| Subagent | `.claude/agents/agente-externo.md` (`agente-externo`) | `.claude/agents/external-agent.md` (`external-agent`) |
| Subagent | `.claude/agents/agente-aplicado.md` (`agente-aplicado`) | `.claude/agents/applied-agent.md` (`applied-agent`) |
| Subagent | `.claude/agents/agente-literatura.md` (`agente-literatura`) | `.claude/agents/literature-agent.md` (`literature-agent`) |
| Subagent | `.claude/agents/lector-afirmaciones.md` (`lector-afirmaciones`) | `.claude/agents/claim-reader.md` (`claim-reader`) |
| Subagent | `.claude/agents/revisor-experto.md` (`revisor-experto`) | `.claude/agents/expert-reviewer.md` (`expert-reviewer`) |
| Subagent | `.claude/agents/clasificador-literatura.md` (`clasificador-literatura`) | `.claude/agents/literature-classifier.md` (`literature-classifier`) |
| Subagent | `.claude/agents/extractor-relaciones.md` (`extractor-relaciones`) | `.claude/agents/relation-extractor.md` (`relation-extractor`) |
| Skill / command | `.claude/commands/informe.md` (`/informe`) | `.claude/commands/report.md` (`/report`) |
| Skill / command | `.claude/commands/informe_single.md` (`/informe_single`) | `.claude/commands/report_single.md` (`/report_single`) |
| Launcher (PS1) | `scripts/run_informe.ps1` | `scripts/run_report.ps1` |
| Launcher (Bash) | `scripts/run_informe.sh` | `scripts/run_report.sh` |
| Launcher (Single) | `scripts/run_informe_single.ps1` | `scripts/run_report_single.ps1` |

---

## 3. Pre-Rename Scan Summary (Step 1 Baseline)

Executed prior to any rename across all tracked text files outside frozen paths (`runs/`, `reports/uc_report.html`, `examples/rheumatoid_arthritis/`):
- **16 renameable files** with Spanish names (1 root brief, 10 `.claude/agents/*.md`, 2 `.claude/commands/*.md`, 3 `scripts/run_informe*`).
- **36 additional tracked text files** containing references to those legacy names or Spanish strings/accents (`docs/evaluator-pack.md`: 22 accented characters in an email template; `docs/ra-before-after.md`: 1 accented hospital name `Charite`; `src/ucatlas/*` and `scripts/*`: docstrings/messages citing legacy agent/command names; `README.md`, `PROGRESS.md`, `docs/*`, `evals/*`: documentation references).
- **Post-rename verification target:** `0` non-ASCII Spanish characters and `0` Spanish legacy-name/keyword hits outside frozen `runs/`, archived `reports/uc_report.html`, archived `evals/claim_check.json`, proper-noun bibliographic records, and this equivalence table; `pytest` 100% green; `0` numerical changes anywhere.
