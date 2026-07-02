# 1. Use an official lightweight Python runtime as a parent image
FROM python:3.12-slim

# 2. Set system environment variables to optimize Python inside Docker
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1
ENV PYTHONPATH="/app/src"

# 3. Set the working directory inside the container
WORKDIR /app

# 4. Copy only the requirements checklist first to leverage Docker's caching layers
COPY requirements.txt .

# 5. Upgrade pip and install standard libraries
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir -r requirements.txt

# 6. Copy the rest of your application's structured research directories
COPY src/ ./src
COPY tests/ ./tests
COPY pyproject.toml verify_ops.py benchmark_poset.py plot_benchmark.py ./

# 7. Create missing storage directories so runtime logs can write safely
RUN mkdir -p data/logs docs

# 8. Set the default execution command to run your 25 unit tests on startup
CMD ["python", "-m", "pytest", "-v"]
