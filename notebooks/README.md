# Notebooks (optional)

The analysis under `src/` is written as plain, reusable scripts (Python + R) so it
runs head-less in CI and on the command line. If you prefer an interactive,
story-telling format, drop Jupyter / Rmd wrappers here that import / `source`
the scripts in `src/python/` and `src/r/`.

Suggested starting points:
- `python/01_scrna.ipynb` — call `run.py`'s `main()` and add commentary + extra plots.
- `r/01_scrna.Rmd` — `source("src/r/01_scrna_preprocess.R")` then extend.
