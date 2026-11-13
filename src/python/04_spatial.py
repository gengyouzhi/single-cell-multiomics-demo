#!/usr/bin/env python
"""04 — Spatial transcriptomics analysis (Squidpy + 10x Visium).

Dataset : 10x Visium mouse brain, fetched automatically via squidpy.datasets.
Pipeline: QC → normalization → HVG → PCA → neighbors → UMAP → Leiden →
          spatial neighbor graph → Moran's I spatial autocorrelation →
          identification of spatially-variable genes → visualization on the
          tissue image.

This module shows how to go from a Visium slice to spatially-informed biology.
Run:     python src/python/04_spatial.py
Outputs: results/figures/spatial_*.png  +  results/visium_processed.h5ad
"""
from __future__ import annotations

import scanpy as sc
import squidpy as sq
from matplotlib import pyplot as plt
from matplotlib import rcParams

from common import FIG_DIR, REPO_ROOT, banner, savefig

sc.settings.verbosity = 1
sc.settings.figdir = str(FIG_DIR)
rcParams["figure.figsize"] = (6, 5)


def main() -> None:
    banner("04 · Spatial transcriptomics (Visium mouse brain)")

    # ── 1. Load real Visium data (includes tissue H&E image) ─────────────────
    adata = sq.datasets.visium(sample_id="V1_Mouse_Brain_Sagittal_Posterior")
    adata.var_names_make_unique()
    print(f"[load] {adata.n_obs} spots × {adata.n_vars} genes")

    # ── 2. Standard preprocessing (reuse Scanpy machinery) ───────────────────
    sc.pp.normalize_total(adata, target_sum=1e6)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    adata.raw = adata
    adata = adata[:, adata.var.highly_variable]
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata)
    sc.pp.neighbors(adata, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.6, flavor="igraph", directed=False,
                 key_added="leiden")

    # ── 3. Spatial graph + autocorrelation ───────────────────────────────────
    sq.gr.spatial_neighbors(adata, coord_type="generic")
    # Moran's I identifies genes with non-random spatial patterns
    sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100, n_jobs=1)
    top_svgs = (
        adata.uns["moranI"]
        .sort_values("I", ascending=False)
        .head(4)
        .index.tolist()
    )
    print(f"[svg ] top spatially-variable genes: {top_svgs}")

    # ── 4. Figures ───────────────────────────────────────────────────────────
    sq.pl.spatial_scatter(
        adata, color="leiden", title="Visium · Leiden clusters"
    )
    savefig(plt.gcf(), "spatial_clusters.png")

    sq.pl.spatial_scatter(adata, color=top_svgs, ncols=2, size=2)
    savefig(plt.gcf(), "spatial_genes.png")

    sc.pl.umap(adata, color="leiden", return_fig=True)
    savefig(plt.gcf(), "spatial_umap.png")

    # ── 5. Persist ───────────────────────────────────────────────────────────
    out = REPO_ROOT / "results" / "visium_processed.h5ad"
    adata.write(out)
    print(f"[save] {out}")


if __name__ == "__main__":
    main()
