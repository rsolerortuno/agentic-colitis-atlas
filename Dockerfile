# Reproducible non-root container for Ask the Atlas FastAPI service (`atlas serve`).
# Mount pre-installed atlas packages read-only at /data/atlas/packages and writable traces at /data/atlas/traces.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    ATLAS_HOME=/data/atlas

WORKDIR /app

RUN pip install --no-cache-dir uv==0.6.14 \
    && useradd --create-home --uid 10001 atlasuser \
    && mkdir -p /data/atlas/packages /data/atlas/traces \
    && chown -R atlasuser:atlasuser /data/atlas /app

COPY --chown=atlasuser:atlasuser pyproject.toml uv.lock README.md LICENSE ./
COPY --chown=atlasuser:atlasuser src ./src

USER atlasuser

RUN uv sync --frozen --no-dev \
    && uv run --frozen atlas --home /data/atlas install demo

EXPOSE 8000

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
  CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=3)" || exit 1

CMD ["uv", "run", "--frozen", "atlas", "--home", "/data/atlas", "serve", "--host", "0.0.0.0", "--port", "8000"]
