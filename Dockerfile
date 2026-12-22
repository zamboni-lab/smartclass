FROM python:3.12-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    libxi6 \
    libxrender1 \
    libxtst6 \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir uv

WORKDIR /app

COPY pyproject.toml uv.lock README.rst LICENSE ./
COPY smartclass ./smartclass

RUN --mount=type=cache,target=/root/.cache/uv uv sync --frozen --no-dev

RUN adduser --system --no-create-home nonroot \
    && chown -R nonroot /app

USER nonroot

ENTRYPOINT ["/app/.venv/bin/smartclass"]
