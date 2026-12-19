# Reproducible environment: docker build -t posetmatrices . && docker run --rm posetmatrices
FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends gcc make && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY . /app
RUN python -m pip install --no-cache-dir numpy pytest sympy && make all
CMD ["make", "check"]
