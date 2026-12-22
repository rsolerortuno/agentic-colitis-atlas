# Ask the Atlas · Interview Demo Walkthrough (3 Reproducible Scenarios)

> **Disclosure:** The commands below run completely **offline** using the synthetic `demo@1.0.0` package and the deterministic `MockLLMClient` (`--provider mock`), requiring zero API keys or billing. Any remote LLM run must pass `--provider api --allow-remote` explicitly and is never described as offline.

## Quick setup (clean environment, < 2 seconds)

```bash
uv sync --frozen
uv run atlas install demo
uv run atlas doctor
uv run atlas explore --atlas demo --cohorts
```

---

## Scenario 1 · Grounded answer with verified citations and checked numbers

**Command:**
```bash
uv run atlas ask "What happens to DEMO_LCN2 in ulcerative colitis?" --atlas demo
```

**What to point out in the interview:**
- `ReadOnlyAtlasStore` opens `kg.sqlite` strictly via `mode=ro` outside the repository (`ATLAS_HOME`).
- LangGraph (`select_atlas -> retrieve -> draft -> verify -> finalize`) passes every drafted claim through `ucatlas.verify.Verifier` and `ucatlas.semantic.check`.
- The output separates:
  - **Verified citations** bound to `demo@1.0.0` (`EV:expression_meta:...`, `EV:proteomics_de:...`),
  - **Checked numbers & direction** (`log2FC 3.20` RNA, `log2FC 1.45` protein),
  - **Interpretation pending human review** (`interpretation_pending_review=True`).
- Inspect the privacy-redacted trace (no raw question or answer stored):
  ```bash
  uv run atlas traces list
  ```

---

## Scenario 2 · Contradictory evidence surfaced transparently (no cherry-picking)

**Command:**
```bash
uv run atlas ask "What does the atlas show for DEMO_CONTRA?" --atlas demo
```

**What to point out in the interview:**
- `DEMO_CONTRA` is upregulated in `DEMO_COHORT_A` (`log2FC 1.80`) and downregulated in `DEMO_COHORT_B` (`log2FC -1.50`).
- Rather than collapsing to one side, the pipeline emits two separately verified claims—each linked to its own cohort evidence ID—so both conflicting records are inspectable via `atlas explore --id <EV_ID>`.

---

## Scenario 3 · Calibrated abstention & fail-closed verification (never invent)

**3a. Missing evidence / out-of-scope clinical efficacy:**
```bash
uv run atlas ask "Does DEMO_LCN2 have proven clinical efficacy to cure UC in patients?" --atlas demo
```
- Returns `[ABSTAINED]` (`insufficient_evidence`) listing explicitly what evidence is missing from the atlas.

**3b. Bounded max-1 revision failing closed on persistent bad draft (simulated fault):**
```bash
uv run atlas ask "What happens to DEMO_LCN2?" --atlas demo --mock-mode always_bad
```
- Attempt 1 fails deterministic citation/direction verification → LangGraph triggers **at most 1 revision** → Attempt 2 fails verification again → graph terminates in `[ABSTAINED]` (`verification_failed`) with `revisions=1` and zero unverified claims shown.

**3c. Verifiable trace deletion (privacy control):**
```bash
uv run atlas traces delete <query_id>
```
- Rewrites the trace log atomically and returns `verified_absent=True`.
