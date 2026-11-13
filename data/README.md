# Data

This demo uses **real, publicly available datasets** so every figure is reproducible.

| Module | Dataset | Source | Size | Auto-download |
|--------|---------|--------|------|---------------|
| `01_scrna_preprocess.py` | PBMC 3k / 68k | 10x Genomics via `scanpy.datasets` | ~5 MB | ✅ |
| `02_cite_seq.py` | 10x PBMC CITE-seq (RNA + 11 proteins) | 10x Genomics | ~30 MB | ✅ (curl) |
| `03_scrna_atac.py` | 10x multiome (RNA + ATAC) | 10x Genomics | ~200 MB | ✅ (curl) |
| `04_spatial.py` | 10x Visium (mouse brain / human lymph node) | `squidpy.datasets` | ~50–150 MB | ✅ |

## How data is fetched

- **scRNA / spatial**: pulled automatically by `scanpy.datasets` / `squidpy.datasets` the first
  time a script runs (cached under `data/raw/`).
- **CITE-seq / multiome**: downloaded from the official 10x Genomics永久 links via `curl`
  inside the script; see the `DATA_URLS` dict in `src/python/common.py`.

> Nothing in `data/raw/` is committed to git (see `.gitignore`). Re-running any script
> regenerates everything from source.
