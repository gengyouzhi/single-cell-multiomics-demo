#!/usr/bin/env python
"""05 — Batch integration / correction (ComBat, no GPU required).

Demonstrates the classic single-cell problem — batch effects — and corrects
them with **ComBat** (empirical-Bayes batch correction, the long-standing
standard in genomics). To keep the demo self-contained we synthesize a batch
effect by splitting PBMC 3k into two "batches" and shifting expression in one,
then show UMAP separation *before* vs. *after* correction.

Requires: pyComBat  (pip install pyComBat)
Run     : python src/python/05_batch_integration.py
Outputs : results/figures/integration_before.png, integration_after.png
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
from pycombat import Combat
from matplotlib import rcParams

from common import FIG_DIR, banner, savefig

sc.settings.verbosity = 1
sc.settings.figdir = str(FIG_DIR)
rcParams["figure.figsize"] = (6, 5)


def main() -> None:
    banner("05 · Batch integration (ComBat)")

    # ── 1. Load data + standard preprocessing ────────────────────────────────
    adata = sc.datasets.pbmc3k()  # 10x PBMC 3k raw filtered counts
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
    adata = adata[:, adata.var.highly_variable].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=30)

    # ── 2. Synthesize a batch effect (two random halves; shift one) ───────────
    rng = np.random.default_rng(0)
    mask = rng.random(adata.n_obs) < 0.5
    b0 = adata[mask].copy()
    b1 = adata[~mask].copy()
    shift = np.zeros(b1.n_vars)
    shift[:50] = 2.0  # push 50 genes up in batch 1 → visible artifact
    b1.X = b1.X + shift
    b0.obs["batch"] = "batch_0"
    b1.obs["batch"] = "batch_1"

    # ── 3. UMAP BEFORE correction (shows the artificial batch separation) ─────
    raw = sc.concat([b0, b1], label="batch")
    sc.pp.neighbors(raw, n_pcs=30)
    sc.tl.umap(raw)
    fig = sc.pl.umap(raw, color="batch", return_fig=True, frameon=False)
    savefig(fig, "integration_before.png")

    # ── 4. ComBat batch correction ────────────────────────────────────────────
    # pyComBat expects samples × features, with a per-sample batch label.
    batch_codes = raw.obs["batch"].astype("category").cat.codes.values
    corrected = Combat().fit_transform(raw.X, batch_codes)  # cells × genes
    raw.X = corrected

    # re-embed on the corrected expression
    sc.tl.pca(raw, n_comps=30)
    sc.pp.neighbors(raw, n_pcs=30)
    sc.tl.umap(raw)
    fig = sc.pl.umap(raw, color="batch", return_fig=True, frameon=False)
    savefig(fig, "integration_after.png")
    print("[done] batch effect removed — clusters now mix across batches.")


if __name__ == "__main__":
    main()
