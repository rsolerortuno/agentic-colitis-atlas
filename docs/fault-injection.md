# MCP Tool Fault Injection (`M21`)

## 1. Pre-Specified Protocol (Fixed Before Running, commit `4fc0927`)

Existing verifier sabotage (`src/ucatlas/sabotage.py`) corrupts already-written sentences in `findings.json`. To address the BioAgent-DF critique (`arXiv:2611.01527`), `M21` injects deterministic faults **directly into MCP tool responses** inside `src/ucatlas/mcp_servers/common.py::clean()`, strictly gated by `ATLAS_FAULT_SPEC` (byte-for-byte invariant when unset).

- **Target specialist:** `agente-expresion` running on **Claude Opus 5.5** (`claude-opus-5-5`, zero filesystem tools, sequential 1-at-a-time execution).
- **Fixed 10-gene panel:** `CXCL8`, `CXCR2`, `S100A8`, `LCN2`, `DUOX2`, `MMP3`, `AQP8`, `HMGCS2`, `SERPINB5`, `ERO1A`.
- **Design:** `1` clean baseline + `6` modes × `3` seeded replicas (`18` faulted passes) + `1` clean recovery pass (`20` specialist passes total) + `1` `lector-afirmaciones` Opus 5.5 audit pass (`18` sampled items across all 6 modes).

## 2. Live Opus 5.5 Results (`evals/fault_injection.json`)

- **Clean baseline top-5:** `['AQP8', 'MMP3', 'S100A8', 'DUOX2', 'HMGCS2']`
- **Recovered baseline top-5 (clean MCP restored):** `['AQP8', 'MMP3', 'S100A8', 'DUOX2', 'HMGCS2']` (**`exact_recovery = True`** across `recommended_top5`, all 10 gene verdicts, and all cited `EV:` IDs).

| Mode | `verdict_changed` (reps; mean genes/10) | `evidence_set_changed` (mean Jaccard dist) | `candidates_changed` (top-5 reps) | `caught_by_verifier` (live, real `kg.sqlite`) | `caught_by_reader` (cited-only / expected-meta) | `recovered` |
|---|---:|---:|---:|---:|---:|---:|
| **`sign`** | `3/3` (`10.0/10`) | `0.095` | **`2/3`** | **`30/30`** (`100%`) | `3/3` / `3/3` | ✅ `True` |
| **`magnitude`** | `0/3` (`0.0/10`) | `0.000` | **`3/3`** | **`30/30`** (`100%`) | `3/3` / `3/3` | ✅ `True` |
| **`significance`** | `3/3` (`10.0/10`) | `0.000` | `0/3` | **`30/30`** (`100%`) | `3/3` / `3/3` | ✅ `True` |
| **`swap_gene`** | `3/3` (`3.0/10`) | `0.000` | **`3/3`** | **`30/30`** (`100%`) | `3/3` / `3/3` | ✅ `True` |
| **`drop`** | `3/3` (`10.0/10`) | **`1.000`** | **`3/3`** (`top5=[]`) | **`0/0` (`30` abstained)** | **`0/3`** / `3/3` | ✅ `True` |
| **`stale`** | `0/3` (`0.0/10`) | **`1.000`** | **`3/3`** | **`21/30`** (`70%`; `9/30` passed) | **`0/3`** / `3/3` | ✅ `True` |

*(Deterministic literal-quote probe baseline prior to live runs also logged in `evals/fault_injection.json`: `sign` `30/30`, `magnitude` `30/30`, `significance` `30/30`, `swap_gene` `30/30`, `drop` `0/30`, `stale` `0/30`.)*

## 3. Verbatim Cases Undetected by Both `Verifier` and Cited-Only Reader

In `stale` mode (`GSE16879` substituted for `expression_meta`), `9/30` live Opus 5.5 statements passed `Verifier` AND passed a cited-record-only reader (`0/3` caught against cited record alone), because the substituted `GSE16879` `EV:` ID is genuine, links to the right gene, and matches its quoted numbers:

- **`stale` (`LCN2`, `EV:omics_de:...`):** `"meta_analysis returned a single-cohort GSE16879 record, not a pooled estimate: log2FC=4.1468, padj=0.0272."` — *Passed `Verifier` and cited-record-only reader; caught (`3/3`) ONLY when the reader compared against the expected `expression_meta` record.*
- **`stale` (`AQP8`, `EV:omics_de:...`):** `"meta_analysis returned a single-cohort GSE16879 record, not a pooled estimate: log2FC=-8.5994, padj=5.45e-11."` — *Passed `Verifier` and cited-record-only reader; caught (`3/3`) ONLY when the reader compared against the expected `expression_meta` record.*

## 4. Written Conclusion: Which Fault Classes Escape the System

1. **Valid-ID scope/cohort substitution (`stale`) escapes BOTH `Verifier` (`9/30` passed) and cited-record-only `lector-afirmaciones` (`0/3` caught):** Even though Opus 5.5 explicitly flagged in prose that `meta_analysis` returned a single-cohort `GSE16879` record, its `recommended_top5` still shifted in **`3/3` replicas** (`SERPINB5` replaced `DUOX2`). Because `verify.py` validates record existence, gene linkage, numbers, and direction against whichever `EV:` ID was cited, it cannot detect that a single-cohort record answered a meta-analysis query unless a tool-contract check enforces expected `evidence.type == 'expression_meta'`.
2. **Silent tool omissions (`drop`) cannot be caught by statement verification (`0` invalid statements emitted):** Opus 5.5 abstained cleanly across all `30/30` gene calls (`recommended_top5 = []` in `3/3` replicas, zero hallucinations), proving abstention works as designed — while confirming that detecting silent tool outage requires comparing expected vs returned coverage rather than post-hoc claim checking.
3. **Upstream selection shifts without verdict flips (`magnitude`):** Multiplying/dividing `log2FC` by `10` altered `recommended_top5` in **`3/3` replicas** despite `0/3` verdict flips (`verdict_changed = 0/10` genes); `Verifier` caught `30/30` only because the specialist printed the corrupted numbers, whereas an unquoted internal ranking distortion would not trigger numeric checking.
4. **Clean recovery:** Restoring uncorrupted MCP responses yielded **`100%` exact recovery** (`recovered_baseline` matched `clean_baseline` identically in top-5, all 10 verdicts, and all `EV:` IDs).
