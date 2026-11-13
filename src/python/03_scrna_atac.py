#!/usr/bin/env python
"""03 — scRNA + scATAC integration with MultiVI (10x multiome).

Dataset : 10x Chromium multiome PBMC (pbmc_unsorted_10k), downloaded from the
          official 10x Genomics永久 link and read with scvi.data.read_10x_multiome.
Model   : scvi.model.MULTIVI — jointly models paired RNA + ATAC, and can
          *impute* the missing modality for single-modality cells. The demo
          splits the multiome into paired / RNA-only / ATAC-only subsets to
          showcase cross-modality imputation.

Requires: torch + scvi-tools (>=1.0)   (pip install scvi-tools)
Run     : python src/python/03_scrna_atac.py
Outputs : results/figures/atac_*.png  +  results/multiome_multivi.h5ad

Note: the 10x tarball is ~358 MB; the script downloads + extracts it once and
caches under data/raw/.
"""
from __future__ import annotations

import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import scanpy as sc
import scvi
from matplotlib import rcParams

from common import DATA_DIR, FIG_DIR, REPO_ROOT, banner, savefig

sc.settings.verbosity = 1
sc.settings.figdir = str(FIG_DIR)
rcParams["figure.figsize"] = (6, 5)
scvi.settings.seed = 420

MULTIOME_URL = (
    "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_unsorted_10k/"
    "pbmc_unsorted_10k_filtered_feature_bc_matrix.tar.gz"
)


def fetch_multiome() -> Path:
    """Download + extract the 10x multiome tarball; return the matrix folder."""
    tar_path = DATA_DIR / "pbmc_unsorted_10k.tar.gz"
    matrix_dir = DATA_DIR / "filtered_feature_bc_matrix"
    if (matrix_dir / "matrix.mtx.gz").exists():
        return matrix_dir
    if not tar_path.exists():
        print(f"[dl ] downloading 10x multiome (~358 MB) …")
        urllib.request.urlretrieve(MULTIOME_URL, tar_path)
    print(f"[unpack] extracting {tar_path.name}")
    with tarfile.open(tar_path) as tf:
        tf.extractall(DATA_DIR)
    return matrix_dir


def main() -> None:
    banner("03 · scRNA + scATAC integration (MultiVI)")

    matrix_dir = fetch_multiome()

    # ── 1. Read multiome ─────────────────────────────────────────────────────
    adata = scvi.data.read_10x_multiome(str(matrix_dir))
    adata.var_names_make_unique()
    print(f"[load] {adata.n_obs} cells × {adata.n_vars} features")

    # ── 2. Build paired / RNA-only / ATAC-only subsets (demo of unpaired data)
    n = 4004
    adata_rna = adata[:n, adata.var.modality == "Gene Expression"].copy()
    adata_paired = adata[n:2 * n].copy()
    adata_atac = adata[2 * n:, adata.var.modality == "Peaks"].copy()

    adata_mvi = scvi.data.organize_multiome_anndatas(
        adata_paired, adata_rna, adata_atac
    )
    # MultiVI requires genes to appear *before* peaks in the feature axis
    adata_mvi = adata_mvi[:, adata_mvi.var["modality"].argsort()].copy()
    sc.pp.filter_genes(adata_mvi, min_cells=int(adata_mvi.shape[0] * 0.01))
    print(f"[organize] {adata_mvi.shape[0]} cells × {adata_mvi.shape[1]} features")

    # ── 3. Setup + train ─────────────────────────────────────────────────────
    scvi.model.MULTIVI.setup_anndata(adata_mvi, batch_key="modality")
    mvi = scvi.model.MULTIVI(
        adata_mvi,
        n_genes=(adata_mvi.var["modality"] == "Gene Expression").sum(),
        n_regions=(adata_mvi.var["modality"] == "Peaks").sum(),
    )
    mvi.train()

    # ── 4. Joint latent + UMAP ───────────────────────────────────────────────
    adata_mvi.obsm["MultiVI_latent"] = mvi.get_latent_representation()
    sc.pp.neighbors(adata_mvi, use_rep="MultiVI_latent")
    sc.tl.umap(adata_mvi, min_dist=0.2)

    fig = sc.pl.umap(
        adata_mvi, color="modality", return_fig=True, frameon=False,
    )
    savefig(fig, "atac_modality_umap.png")

    # ── 5. Cross-modality imputation highlight ───────────────────────────────
    # Impute RNA expression for ALL cells (incl. ATAC-only) and color marker genes.
    imputed = mvi.get_normalized_expression()
    for gene, fname in [("CD3G", "atac_CD3G_imputed.png"),
                        ("CD19", "atac_CD19_imputed.png"),
                        ("NCAM1", "atac_NCAM1_imputed.png")]:
        if gene in adata_mvi.var.index:
            idx = np.where(adata_mvi.var.index == gene)[0][0]
            adata_mvi.obs[f"{gene}_imputed"] = imputed.iloc[:, idx].values
            fig = sc.pl.umap(
                adata_mvi, color=f"{gene}_imputed",
                return_fig=True, frameon=False,
            )
            savefig(fig, fname)

    out = REPO_ROOT / "results" / "multiome_multivi.h5ad"
    adata_mvi.write(out)
    print(f"[save] {out}")


if __name__ == "__main__":
    main()
