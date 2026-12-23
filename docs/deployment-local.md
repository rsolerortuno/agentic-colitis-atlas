# Ask the Atlas · Local Web Service, Docker, and Hosting Cost Comparison

`atlas serve` exposes the exact same Pydantic contracts, read-only SQLite packages, and LangGraph deterministic verifier as the CLI via **FastAPI + OpenAPI** plus an interactive Plotly web interface.

## 1. Quick local run (zero cost, zero credentials)

```bash
atlas install demo
atlas serve --host 127.0.0.1 --port 8000
```

Open `http://127.0.0.1:8000/` in your browser (OpenAPI docs at `http://127.0.0.1:8000/docs`).
Pass `--public-only` to hide packages marked `redistributable=False` (such as `ccrcc` before a licence file is added or `--local-full` exports).

## 2. API Endpoints

| Route | Purpose | Safety & Isolation |
|---|---|---|
| `GET /` | Self-contained web explorer with Plotly charts | No external credentials stored |
| `GET /health` | Process liveness probe (`200`) | Distinguishes running process from package readiness |
| `GET /ready` | Package integrity readiness (`200` / `503`) | Fails closed if no verified package is installed |
| `GET /v1/atlases` | Lists authorized packages & versions | Respects `--public-only` (`redistributable=True`) |
| `POST /v1/ask` | Verified Q&A via LangGraph (max 1 revision) | Per-request semaphore, BYOK key never written to disk |
| `GET /v1/evidence/{atlas_id}/{evidence_id}` | Read-only single record lookup | Scoped strictly to `atlas_id@version` (`404` on cross-atlas IDs) |
| `GET /v1/plot/{atlas_id}/{gene}` | Verified multi-omic, single-cell & spatial plot data | Includes optional lightweight `optional_assets` if declared |
| `POST /v1/feedback` | Voluntary structured rating (`up`/`down` + category) | Rejects free-text fields by default (`extra="forbid"`) |

## 3. Reproducible Docker container

```bash
docker build -t ask-the-atlas:local .
docker run --rm -p 127.0.0.1:8000:8000 ask-the-atlas:local
```

- Runs as non-root user `atlasuser` (`uid 10001`).
- Keeps dynamic API separated from the static GitHub Pages HTML report.
- Never embeds API keys or session tokens; mount local packages read-only (`:ro`) as shown in `docker-compose.example.yml`.

## 4. Hosting & Inference Cost Comparison (Assumptions Before Contracting)

Estimated monthly USD ranges separating **infrastructure** from **optional remote LLM inference** (assuming ~1.5 GB RAM + 2 GB SSD for `demo` + `colitis` clean SQLite, ~3k input + 400 output tokens per remote query, estimated — not billed):

| Usage tier | Hosting option | Infra / month (est.) | Remote LLM inference / month (est., Sonnet-class) | Offline / Ollama / BYOK inference |
|---|---|---:|---:|---:|
| **Tier 1 · Local / Interview Demo** (1–50 queries/mo) | Local machine / Docker | \$0 | \$0 (mock/Ollama) or <\$1 (BYOK) | \$0 |
| **Tier 2 · Small Private Pilot** (3–5 invited users, ~500 queries/mo) | Fly.io / Render / Cloud Run (2 GB RAM, 1 vCPU, 2 GB volume) | \$10–\$25 | \$5–\$10 (hard spend cap required) | \$0 (BYOK) |
| **Tier 3 · Public Research Service** (~5,000 queries/mo) | Small VPS / Cloud Run + persistent SSD + rate limits | \$25–\$60 | \$50–\$100 (or \$0 if offline explorer + BYOK only) | \$0 (BYOK) |

*Note: Offline evidence exploration (`/v1/evidence`, `/v1/plot`) remains operational even when remote LLM providers are disabled, down, or budget-capped.*
