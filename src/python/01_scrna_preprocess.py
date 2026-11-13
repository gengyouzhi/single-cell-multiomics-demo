#!/usr/bin/env python
"""01 — scRNA-seq preprocessing, clustering & marker discovery (Scanpy).

Dataset : PBMC 3k (10x Genomics), fetched automatically via scanpy.datasets.
Pipeline: QC filtering → normalization → log1p → HVG → scaling → PCA →
          kNN graph → UMAP → Leiden clustering → Wilcoxon marker genes.

This is the canonical Scanpy workflow and the entry point of the demo.
Run:     python src/python/01_scrna_preprocess.py
Outputs: results/figures/scrna_*.png  +  results/pbmc3k_processed.h5ad
"""
from __future__ import annotations

import scanpy as sc
from matplotlib import pyplot as plt
from matplotlib import rcParams

from common import FIG_DIR, REPO_ROOT, banner, savefig

sc.settings.verbosity = 1
sc.settings.figdir = str(FIG_DIR)
rcParams["figure.figsize"] = (6, 5)


def main() -> None:
    banner("01 · scRNA-seq preprocessing (PBMC 3k)")

    # ── 1. Load real public data ─────────────────────────────────────────────
    adata = sc.datasets.pbmc3k()  # 10x PBMC 3k raw filtered counts
    print(f"[load] {adata.n_obs} cells × {adata.n_vars} genes")

    # ── 2. Quality control ───────────────────────────────────────────────────
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.var["mt"] = adata.var_names.str.startswith(("MT-", "mt-"))
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    adata = adata[adata.obs.n_genes_by_counts < 2500, :].copy()
    adata = adata[adata.obs.pct_counts_mt < 5, :].copy()
    print(f"[qc  ] kept {adata.n_obs} cells × {adata.n_vars} genes")

    # ── 3. Normalization, log-transform, HVG ─────────────────────────────────
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata, min_mean=0.0125, max_mean=3, min_disp=0.5
    )
    print(
        f"[hvg ] {adata.var.highly_variable.sum()} highly variable genes"
    )

    # keep raw counts for differential expression later
    adata.raw = adata

    # ── 4. Scaling + PCA ─────────────────────────────────────────────────────
    adata = adata[:, adata.var.highly_variable]
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")

    # ── 5. Graph + embedding + clustering ────────────────────────────────────
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.9, flavor="igraph", directed=False,
                 key_added="leiden")

    # ── 6. Marker genes (Wilcoxon rank-sum) ──────────────────────────────────
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    sc.tl.dendrogram(adata, groupby="leiden")

    # ── 7. Figures ───────────────────────────────────────────────────────────
    fig = sc.pl.umap(
        adata, color="leiden", return_fig=True, title="PBMC 3k · Leiden clusters"
    )
    savefig(fig, "scrna_umap.png")

    fig = sc.pl.umap(
        adata,
        color=["MS4A1", "CD3D", "CD14", "FCER1A", "PPBP", "GNLY"],
        return_fig=True,
        ncols=3,
        vmax="p99",
    )
    savefig(fig, "scrna_markers.png")

    fig = sc.pl.rank_genes_groups_dotplot(
        adata, n_genes=3, return_fig=True
    )
    savefig(fig, "scrna_marker_dotplot.png")

    sc.pl.pca_variance_ratio(adata, log=True)
    savefig(plt.gcf(), "scrna_pca_variance.png")

    # ── 8. Persist processed object ──────────────────────────────────────────
    out = REPO_ROOT / "results" / "pbmc3k_processed.h5ad"
    adata.write(out)
    print(f"[save] {out}")

    # quick sanity summary for the log
    print("\n[done] cluster sizes:")
    print(adata.obs["leiden"].value_counts().sort_index().to_string())


if __name__ == "__main__":
    main()
