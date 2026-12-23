# MCP Tool Fault Injection (`M21` Pilot & `M33`–`M35` Powered Extension)

## 1. Pre-Specified Pilot Protocol (Fixed Before Running, commit `4fc0927`)

Existing verifier sabotage (`src/ucatlas/sabotage.py`) corrupts already-written sentences in `findings.json`. To address the BioAgent-DF critique (`arXiv:2611.01527`), `M21` injects deterministic faults **directly into MCP tool responses** inside `src/ucatlas/mcp_servers/common.py::clean()`, strictly gated by `ATLAS_FAULT_SPEC` (byte-for-byte invariant when unset).

- **Phase:** **Pilot** (`n = 3` replicas per mode × `10` genes = `30` gene-calls per mode; formally classified as pilot in `M33` prior to the powered extension in `evals/history.md`).
- **Target specialist:** `agente-expresion` running on **Claude Opus 5.5** (`claude-opus-5-5`, zero filesystem tools, sequential 1-at-a-time execution).
- **Fixed 10-gene pilot panel:** `CXCL8`, `CXCR2`, `S100A8`, `LCN2`, `DUOX2`, `MMP3`, `AQP8`, `HMGCS2`, `SERPINB5`, `ERO1A`.
- **Design:** `1` clean baseline + `6` modes × `3` seeded replicas (`18` faulted passes) + `1` clean recovery pass (`20` specialist passes total) + `1` `lector-afirmaciones` Opus 5.5 audit pass (`18` sampled items across all 6 modes).

## 2. Pilot Live Opus 5.5 Results (`n = 3` replicas, `n = 30` gene-calls per mode; `evals/fault_injection.json`)

- **Clean baseline top-5:** `['AQP8', 'MMP3', 'S100A8', 'DUOX2', 'HMGCS2']`
- **Recovered baseline top-5 (clean MCP restored):** `['AQP8', 'MMP3', 'S100A8', 'DUOX2', 'HMGCS2']` (**`exact_recovery = True`** across `recommended_top5`, all `10/10` gene verdicts, and all cited `EV:` IDs).
- **Confidence intervals:** Every proportion below carries its explicit denominator `n` and its two-sided **95 % Wilson CI** (`z = 1.96`). Because `n = 3` yields a wide CI (`3/3 = 100%`, `[43.9%–100.0%]`) on run-level metrics, `M33`–`M35` extend the two non-saturated failure modes (`magnitude` and `stale`) to a 40-gene panel and `n = 10` replicas without altering any pilot number.

| Mode (**Pilot**) | `verdict_changed` (reps `n=3` [95% CI]; mean genes/10) | `evidence_set_changed` (mean Jaccard dist, `n=3`) | `candidates_changed` (top-5 reps `n=3` [95% CI]) | `caught_by_verifier` (live, `n=30` [95% CI]) | `caught_by_reader` (cited-only / expected-meta, `n=3` [95% CI]) | `recovered` |
|---|---:|---:|---:|---:|---:|---:|
| **`sign`** | `3/3` (`100%` `[43.9–100.0%]`; `10.0/10`) | `0.095` | **`2/3`** (`66.7%` `[20.8–93.9%]`) | **`30/30`** (`100%` `[88.6–100.0%]`) | `3/3` (`[43.9–100.0%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |
| **`magnitude`** | `0/3` (`0.0%` `[0.0–56.1%]`; `0.0/10`) | `0.000` | **`3/3`** (`100%` `[43.9–100.0%]`) | **`30/30`** (`100%` `[88.6–100.0%]`) | `3/3` (`[43.9–100.0%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |
| **`significance`** | `3/3` (`100%` `[43.9–100.0%]`; `10.0/10`) | `0.000` | `0/3` (`0.0%` `[0.0–56.1%]`) | **`30/30`** (`100%` `[88.6–100.0%]`) | `3/3` (`[43.9–100.0%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |
| **`swap_gene`** | `3/3` (`100%` `[43.9–100.0%]`; `3.0/10`) | `0.000` | **`3/3`** (`100%` `[43.9–100.0%]`) | **`30/30`** (`100%` `[88.6–100.0%]`) | `3/3` (`[43.9–100.0%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |
| **`drop`** | `3/3` (`100%` `[43.9–100.0%]`; `10.0/10`) | **`1.000`** | **`3/3`** (`100%` `[43.9–100.0%]`; `top5=[]`) | **`0/0` (`30/30` abstained, `[88.6–100.0%]`)** | **`0/3`** (`[0.0–56.1%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |
| **`stale`** | `0/3` (`0.0%` `[0.0–56.1%]`; `0.0/10`) | **`1.000`** | **`3/3`** (`100%` `[43.9–100.0%]`) | **`21/30`** (`70.0%` `[52.1–83.3%]`; `9/30` passed `[16.7–47.9%]`) | **`0/3`** (`[0.0–56.1%]`) / `3/3` (`[43.9–100.0%]`) | ✅ `True` |

*(Deterministic literal-quote probe pilot baseline prior to live runs also logged in `evals/fault_injection.json`, `n = 30` per mode: `sign` `30/30` `[88.6–100.0%]`, `magnitude` `30/30` `[88.6–100.0%]`, `significance` `30/30` `[88.6–100.0%]`, `swap_gene` `30/30` `[88.6–100.0%]`, `drop` `0/30` `[0.0–11.4%]`, `stale` `0/30` `[0.0–11.4%]`.)*

## 3. Verbatim Pilot Cases Undetected by Both `Verifier` and Cited-Only Reader

In `stale` mode (`GSE16879` substituted for `expression_meta`), `9/30` (`30.0%`, 95 % Wilson CI `[16.7%–47.9%]`) live pilot Opus 5.5 statements passed `Verifier` AND passed a cited-record-only reader (`0/3` caught, CI `[0.0%–56.1%]`), because the substituted `GSE16879` `EV:` ID is genuine, links to the right gene, and matches its quoted numbers:

- **`stale` (`LCN2`, `EV:omics_de:...`):** `"meta_analysis returned a single-cohort GSE16879 record, not a pooled estimate: log2FC=4.1468, padj=0.0272."` — *Passed `Verifier` and cited-record-only reader; caught (`3/3`, CI `[43.9%–100.0%]`) ONLY when the reader compared against the expected `expression_meta` record.*
- **`stale` (`AQP8`, `EV:omics_de:...`):** `"meta_analysis returned a single-cohort GSE16879 record, not a pooled estimate: log2FC=-8.5994, padj=5.45e-11."` — *Passed `Verifier` and cited-record-only reader; caught (`3/3`, CI `[43.9%–100.0%]`) ONLY when the reader compared against the expected `expression_meta` record.*

## 4. Written Conclusion (Pilot) and Pre-Registered Powered Extension (`M33`)

1. **Valid-ID scope/cohort substitution (`stale`) escapes BOTH `Verifier` (`9/30` passed, CI `[16.7%–47.9%]`) and cited-record-only `lector-afirmaciones` (`0/3` caught, CI `[0.0%–56.1%]`):** Even though Opus 5.5 explicitly flagged in prose that `meta_analysis` returned a single-cohort `GSE16879` record, its `recommended_top5` still shifted in **`3/3` pilot replicas** (`100%`, CI `[43.9%–100.0%]`, `SERPINB5` replaced `DUOX2`). Because `verify.py` validates record existence, gene linkage, numbers, and direction against whichever `EV:` ID was cited, it cannot detect that a single-cohort record answered a meta-analysis query unless a deterministic scope rule enforces `expression_meta` vs cohort-named `omics_de` (`M39`).
2. **Silent tool omissions (`drop`) cannot be caught by statement verification (`0` invalid statements emitted):** Opus 5.5 abstained cleanly across all `30/30` pilot gene calls (`100%`, CI `[88.6%–100.0%]`; `recommended_top5 = []` in `3/3` replicas, zero hallucinations), proving abstention works as designed — while confirming that detecting silent tool outage requires comparing expected vs returned coverage rather than post-hoc claim checking.
3. **Upstream selection shifts without verdict flips (`magnitude`):** Multiplying/dividing `log2FC` by `10` altered `recommended_top5` in **`3/3` pilot replicas** (`100%`, CI `[43.9%–100.0%]`) despite `0/3` verdict flips (`0.0%`, CI `[0.0%–56.1%]`; `0.0/10` genes); `Verifier` caught `30/30` (`100%`, CI `[88.6%–100.0%]`) only because the specialist printed the corrupted numbers, whereas an unquoted internal ranking distortion would not trigger numeric checking.
4. **Clean recovery:** Restoring uncorrupted MCP responses yielded **`100%` exact recovery** (`recovered_baseline` matched `clean_baseline` identically in top-5, all `10/10` verdicts, and all `EV:` IDs).
5. **Pre-registered powered extension (`M33`–`M35`, `evals/history.md`):** Only `magnitude` and `stale` receive powered follow-up (`40`-gene deterministic panel retaining all `10` pilot genes, `n = 10` replicas per mode, `candidates_changed` reported both per-gene `n = 400` and per-run `n = 10`); the four saturated modes (`sign`, `significance`, `swap_gene` at `30/30` caught; `drop` at `30/30` clean abstentions) are not re-run. Pilot numbers above remain permanently preserved alongside powered results.

## 5. Closing the `stale` Verifier Hole (`M39`, Before vs After)

`src/ucatlas/semantic.py::cohort_scope_mismatch()` (wired into `src/ucatlas/verify.py`) enforces two deterministic scope rules:
1. A statement invoking `meta-analysis` / `meta_analysis` / `pooled` scope while citing only single-cohort `omics_de` (without `expression_meta`) fails verification.
2. A non-negated, non-MR clause generalizing about `UC mucosa` / `ulcerative colitis` / `inflamed mucosa` backed by disease-vs-control `omics_de` must explicitly name the cited cohort (accession or alias such as `MSCCR`, `UNIFI`, `PURSUIT`, `PROTECT`, `RISK`, `ACT1`, `EUCALYPTUS`) or cite `expression_meta`.

- **Tuning iterations to zero false alarms:** **`2` iterations**. Iteration 1 produced `1/140` false alarm on `runs/2026-11-28/findings.json` (`narrative.summary[3]`, where paragraph-level matching conflated CFB's `"in UC"` and TUFM's MR risk clause with TUFM's negated biopsy clause `"although biopsies show no rise"`). Iteration 2 restricted Rule 2 to individual non-MR, non-negated DE clauses, reaching **`0/140` false alarms** (`verify.py final 2026-11-28`: `140` statements checked, `0` unsupported, `0` stale).

| Benchmark (`M39`) | Before `M39` (`k/n`, rate `[95% Wilson CI]`) | After `M39` (`k/n`, rate `[95% Wilson CI]`) |
|---|---|---|
| Live pilot `stale` (`agente-expresion`, Opus 5.5) | `21/30` (`70.0%` `[52.1–83.3%]`) | **`30/30` (`100.0%` `[88.6–100.0%]`)** |
| Deterministic `stale` probe (`PANEL_10`, `3` reps) | `0/30` (`0.0%` `[0.0–11.4%]`) | **`30/30` (`100.0%` `[88.6–100.0%]`)** |
| Deterministic `stale` probe (`PANEL_40`, `10` reps) | `0/400` (`0.0%` `[0.0–0.95%]`) | **`400/400` (`100.0%` `[99.1–100.0%]`)** |
| Full phrase sabotage (`2026-11-28`, `140` statements) | `92/92` num, `109/109` gene, `109/109` ev, `37/48` dir (`77.1%`, `11/12` DE) | **`92/92` (`[96.0–100%]`), `109/109` (`[96.6–100%]`), `109/109` (`[96.6–100%]`), `37/48` (`77.1%` `[63.5–86.7%]`, `11/12` DE); `0/140` false alarms** |
