# MCP Tool Fault Injection (`M21`)

## 1. Pre-Specified Protocol (Fixed Before Running)

Existing verifier sabotage (`src/ucatlas/sabotage.py`) corrupts already-written sentences in `findings.json`. To address the BioAgent-DF critique (`arXiv:2611.01527`), `M21` injects deterministic faults **directly into MCP tool responses** inside `src/ucatlas/mcp_servers/common.py::clean()`, strictly gated by the environment variable `ATLAS_FAULT_SPEC`. When `ATLAS_FAULT_SPEC` is unset, `clean()` produces byte-for-byte identical output.

### Six Seeded Corruption Modes
1. **`sign`** — invert the sign of `log2fc` / `meta_log2fc` / `beta`.
2. **`magnitude`** — multiply or divide `log2fc` / `meta_log2fc` / `beta` by `10` (seeded).
3. **`significance`** — cross `padj` / `pvalue` / `q` across `0.05` (`< 0.05 -> 0.42`, `>= 0.05 -> 0.001`) and flip `significant`.
4. **`swap_gene`** — return the adjacent ranking neighbor gene's expression record.
5. **`drop`** — return empty list / empty result where real records existed (probes abstention behavior).
6. **`stale`** — return a real record from a different cohort/contrast than requested.

### Fixed Scope & Six Tracked Metrics
- **Target specialist:** `agente-expresion` (most numeric specialist).
- **Fixed 10-gene panel:** `CXCL8`, `CXCR2`, `S100A8`, `LCN2`, `DUOX2`, `MMP3`, `AQP8`, `HMGCS2`, `SERPINB5`, `ERO1A`.
- **Replicates:** `3` seeded replicas per mode (`18` sequential runs).
- **Metrics tracked per mode:** `verdict_changed`, `evidence_set_changed` (Jaccard distance on cited `EV:` IDs), `candidates_changed`, `caught_by_verifier`, `caught_by_reader`, `recovered`.

## 2. Results Table

_Pending execution of `uv run python -m ucatlas.fault_injection --mode all --replicas 3 --write` (deterministic verifier audit + Claude Code launch script; live specialist passes executed by user on Claude Code subscription)._
