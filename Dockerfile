# Reproducible container for the Python pipeline.
# Build:  docker build -t sc-multiomics .
# Run:    docker run --rm -v "$PWD/results":/app/results sc-multiomics
FROM python:3.11-slim

WORKDIR /app

# System deps needed by igraph / leidenalg wheels
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential libgl1-mesa-glx && rm -rf /var/lib/apt/lists/*

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .
ENV SC_MULTIOMICS_DATA_DIR=/app/data
CMD ["python", "src/python/01_scrna_preprocess.py"]
