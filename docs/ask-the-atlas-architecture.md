# Ask the Atlas · Local architecture (`feat/ask-the-atlas`)

This document records which existing deterministic modules are reused unchanged and which product modules are added under `src/ucatlas/atlas_app/`.

## 1. Isolation from the scientific experiment

- Branch `feat/ask-the-atlas` is isolated from `main` (`af36c9c`), `codex/phase-1-publication` (`d432e85`), and `phase-2-ranking-stats` (`4883214`).
- Historical runs (`runs/`), benchmark snapshots (`evals/results.json`), blind-evaluation protocols, and `src/ucatlas/verify.py` / `src/ucatlas/semantic.py` rules remain intact.
- Installed atlas packages live **outside the repository** (under `ATLAS_HOME` or the user's local data directory) and are opened strictly in **SQLite read-only mode** (`file:...?mode=ro`).

## 2. Reused vs newly added modules

| Layer | Reused from `src/ucatlas/` | Added under `src/ucatlas/atlas_app/` |
|---|---|---|
| Knowledge graph & retrieval | `graph.py` (`GraphStore` schema & `evidence_id`), `search.py` (BM25 pattern), `mcp_servers/kg.py` (interactive MCP reference) | `store.py` (`ReadOnlyAtlasStore` enforcing SQLite `mode=ro` + offline explorer + BM25 over package chunks) |
| Verification | `verify.py` (`Verifier.check_statement`), `semantic.py` (`check`, `numbers_in`, `uncited_drugs`, direction checks), `literature_entities.py` (`resolve_gene`) | Conversational claim-verification bridge inside `graph_flow.py` checking package/version binding, numbers, and direction on every draft and revision |
| Packaging & lifecycle | `THIRD_PARTY_NOTICES.md` exclusion rules (applied when exporting `colitis`) | `packages.py` (synthetic `demo` generator, authorization-filtered `colitis` exporter, atomic staging `install`/`update`/`rollback`/`remove`/`doctor` with SHA-256 verification) |
| Contracts & orchestration | `pydantic` (existing dep), `evals/qa.yaml` (regression suite) | `contracts.py` (shared Pydantic v2 schemas for CLI/MCP/API), `graph_flow.py` (`langgraph` `StateGraph` with max 1 revision and abstention), `adapters.py` (`MockLLMClient` + opt-in `RemoteAPIAdapter` strictly separate from interactive MCP) |
| Tracing & privacy | — | `traces.py` (per-query random `query_id`, per-stage timings, privacy-redacted default, retention policy, verifiable `delete`/`purge`) |
| User interface | `cli.py` (`ucatlas` kept unchanged) | `cli.py` (`atlas` entrypoint: `install`, `update`, `rollback`, `remove`, `doctor`, `explore`, `ask`, `chat`, `traces`) |

## 3. Data flow & control boundaries

```text
Question -> select_atlas (manifest + version check) -> retrieve (read-only SQLite + BM25, treated as untrusted data)
  |- No sufficient evidence -> abstain (explicit missing_evidence + atlas version)
  `- Evidence retrieved -> draft (MockLLMClient or opt-in RemoteAPIAdapter with pre-send disclosure)
       -> verify (Verifier + semantic.check + active atlas/version citation check)
            |- Passes all checks -> answer (verified citations + checked numbers + limits)
            `- Fails -> revise (max 1 retry) -> verify again -> answer OR abstain (never invent)
```

## 4. Provider separation & security boundaries

- **Offline explorer (`atlas explore`):** zero LLM calls, zero network calls.
- **Interactive MCP (`kg-mcp`):** continues to serve interactive MCP clients directly; never reused as a hidden programmatic billing wrapper.
- **Programmatic LLM (`atlas ask` / `atlas chat`):** defaults to deterministic `MockLLMClient` for cost-free local demos and CI; remote API use requires explicit `--provider api --allow-remote` and explicit environment credentials, prints a pre-send disclosure of the exact evidence IDs/sources leaving the machine, and is never labelled "offline".
