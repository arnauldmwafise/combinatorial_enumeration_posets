# =============================================================================
# STAGE 1: Build & Dependency Resolution Engine
# =============================================================================
FROM python:3.12-slim AS builder

# Prevent interactive prompts from blocking the automated pipe
ENV DEBIAN_FRONTEND=noninteractive

WORKDIR /build

# Build dependencies in isolation to minimize layer footprint
COPY requirements.txt .
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir --target=/build/deps -r requirements.txt

# =============================================================================
# STAGE 2: Pristine Production Runtime Container Layout
# =============================================================================
FROM python:3.12-slim AS final

ENV DEBIAN_FRONTEND=noninteractive
# Secure standard workspace execution boundaries across both module folder paths
ENV PYTHONPATH="/app:/app/src"

WORKDIR /app

# Pull built third-party dependencies out of the builder footprint layer cleanly
COPY --from=builder /build/deps /usr/local/lib/python3.12/site-packages

# Copy your stable, verified project layout source data files into the runtime zone
COPY src/ ./src
COPY tests/ ./tests
COPY pyproject.toml verify_ops.py ./

# Single-command default execution instruction contract for interviewers
CMD ["python", "-m", "pytest", "-v"]
