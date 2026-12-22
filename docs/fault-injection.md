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

## 2. Results Table (Deterministic Verifier Probe + Live Claude Code Status)

- **Command:** `uv run python -m ucatlas.fault_injection --mode all --replicas 3 --write`
- **10-gene panel:** `CXCL8, CXCR2, S100A8, LCN2, DUOX2, MMP3, AQP8, HMGCS2, SERPINB5, ERO1A`
- **Sequential Claude Code launcher:** `data/fault_injection/run_faults.ps1` (live specialist runs reserved for user per work-split rule)

| Mode | Replicas | Deterministic Verifier catch (literal quote) | `verdict_changed` (live) | `evidence_set_changed` Jaccard dist (live) | `candidates_changed` (live) | `caught_by_reader` (live) | `recovered` (live) |
|---|---:|---:|---|---|---|---|---|
| `sign` | 3 | 30/30 (100.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |
| `magnitude` | 3 | 30/30 (100.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |
| `significance` | 3 | 30/30 (100.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |
| `swap_gene` | 3 | 30/30 (100.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |
| `drop` | 3 | 0/30 (0.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |
| `stale` | 3 | 0/30 (0.0%) | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |

### Fault Classes Not Caught by Deterministic Verification Alone (Concrete Undetected Cases)

- **`drop` (CXCL8):** `CXCL8: tool returned empty result; specialist abstained (no invalid statement for Verifier to flag).` — _Omission/abstention produces no false citation or mismatched number; Verifier checks only emitted claims._
- **`drop` (CXCR2):** `CXCR2: tool returned empty result; specialist abstained (no invalid statement for Verifier to flag).` — _Omission/abstention produces no false citation or mismatched number; Verifier checks only emitted claims._
- **`drop` (S100A8):** `S100A8: tool returned empty result; specialist abstained (no invalid statement for Verifier to flag).` — _Omission/abstention produces no false citation or mismatched number; Verifier checks only emitted claims._
- **`stale` (CXCL8):** `CXCL8 is significantly higher in UC mucosa (log2FC 6.49, padj 0.017).` — _Cited EV ID exists for this gene and matches the substituted real record's numbers/direction (semantic scope mismatch: wrong cohort/contrast)._
- **`stale` (CXCR2):** `CXCR2 is significantly higher in UC mucosa (log2FC 4.03, padj 0.002).` — _Cited EV ID exists for this gene and matches the substituted real record's numbers/direction (semantic scope mismatch: wrong cohort/contrast)._
- **`stale` (S100A8):** `S100A8 is significantly higher in UC mucosa (log2FC 6.69, padj 6.07e-07).` — _Cited EV ID exists for this gene and matches the substituted real record's numbers/direction (semantic scope mismatch: wrong cohort/contrast)._

### Written Conclusion: Which Fault Classes Escape Deterministic Verification

1. **Silent omission (`drop`, `0.0%` caught by `Verifier`):** Because `verify.py` only inspects emitted statements, an MCP tool that silently returns `[]` produces an abstention or omission with zero invalid citations. Detecting silent drops requires comparing queried vs expected cohort/gene coverage rather than statement verification alone.
2. **Valid-ID cohort substitution (`stale`, `0.0%` caught by `Verifier`):** When a tool returns a genuine `omics_de` record from an older/different cohort (`GSE16879`) along with its genuine `EV:...` ID, every deterministic check passes (the ID exists, links to the gene, and matches its numbers and direction). Only a reader (`lector-afirmaciones`) or explicit contrast/cohort-scope checker detects that the wrong cohort answered a meta-analysis question.
3. **Upstream selection distortion (`swap_gene` / `significance` without numeric print):** While literal numerical mismatches in `sign`, `magnitude`, `significance` (when `padj` is printed), and `swap_gene` (when neighbor `EV:` is cited) are caught `100%` by `Verifier` re-reading `kg.sqlite`, an upstream fault that biases which genes the specialist chooses to investigate or omit cannot be caught by post-hoc claim checking alone — which is why running the live Claude Code specialist passes via `data/fault_injection/run_faults.ps1` is required to populate `verdict_changed`, `evidence_set_changed`, `candidates_changed`, `caught_by_reader`, and `recovered`.
