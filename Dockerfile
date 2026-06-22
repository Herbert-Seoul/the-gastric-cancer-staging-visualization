FROM python:3.9-slim

LABEL maintainer="Maximilian Herbert Dressler"
LABEL description="TCGA STAD survival analysis and staging visualization"
LABEL version="1.0.0"

WORKDIR /app

# Install dependencies first for better layer caching
COPY requirements.lock.txt pyproject.toml ./
RUN pip install --no-cache-dir -r requirements.lock.txt

# Copy source code
COPY staging_visualization/ ./staging_visualization/
COPY config.yaml ./
COPY data/ ./data/

# Verify installation
RUN python -c "import staging_visualization; print(f'Version: {staging_visualization.__version__}')"

ENTRYPOINT ["python", "-m", "staging_visualization"]
CMD ["--help"]
