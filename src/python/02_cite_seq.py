#!/usr/bin/env python
"""02 — CITE-seq multi-modal integration: RNA + surface protein with totalVI.

Dataset : 10x PBMC (PBMC10k + PBMC5k), loaded via scvi.data.pbmcs_10x_cite_seq().
Model   : scvi.model.TOTALVI — joint probabilistic model of paired
          transcriptome + proteome; yields a shared latent space, denoised
          RNA & protein, and protein imputation across batches.

This is the "multi-omics integration" centerpiece: a single model that learns
RNA and 11–14 antibodies together and lets you query both modalities.

Requires: torch + scvi-tools  (pip install scvi-tools)
Run     : python src/python/02_cite_seq.py
Outputs : results/figures/cite_*.png  +  results/cite_totalvi.h5ad
"""
from __future__ import annotations

import numpy as np
import scanpy as sc
import scvi
from matplotlib import rcParams

from common import FIG_DIR, REPO_ROOT, banner, savefig

sc.settings.verbosity = 1
sc.settings.figdir = str(FIG_DIR)
rcParams["figure.figsize"] = (6, 5)
scvi.settings.seed = 0


def main() -> None:
    banner("02 · CITE-seq integration (totalVI)")

    # ── 1. Load paired RNA + protein data ────────────────────────────────────
    # pbmcs_10x_cite_seq returns an AnnData whose .X is RNA counts and
    # .obsm["protein_expression"] holds the antibody-derived tag (ADT) matrix.
    adata = scvi.data.pbmcs_10x_cite_seq()
    print(f"[load] {adata.n_obs} cells, {adata.n_vars} genes, "
          f"{adata.obsm['protein_expression'].shape[1]} proteins")
    print(f"[load] batches: {adata.obs['batch'].unique().tolist()}")

    # ── 2. Register with totalVI ─────────────────────────────────────────────
    scvi.model.TOTALVI.setup_anndata(
        adata,
        batch_key="batch",
        protein_expression_obsm_key="protein_expression",
    )

    # ── 3. Train ─────────────────────────────────────────────────────────────
    model = scvi.model.TOTALVI(adata, latent_distribution="normal")
    model.train(max_epochs=400)  # early-stops on validation ELBO

    # ── 4. Joint latent space + clustering ───────────────────────────────────
    adata.obsm["X_totalVI"] = model.get_latent_representation()
    sc.pp.neighbors(adata, use_rep="X_totalVI")
    sc.tl.umap(adata, min_dist=0.4)
    sc.tl.leiden(adata, key_added="leiden_totalVI")

    # ── 5. Figures ───────────────────────────────────────────────────────────
    fig = sc.pl.umap(
        adata, color=["leiden_totalVI", "batch"], ncols=1,
        return_fig=True, frameon=False,
    )
    savefig(fig, "cite_clusters.png")

    # protein expression projected onto the joint UMAP
    prot = sc.AnnData(adata.obsm["protein_expression"].copy())
    prot.var_names = adata.obsm["protein_expression"].columns
    prot.obsm["X_umap"] = adata.obsm["X_umap"]
    key_markers = ["CD3_TotalSeqB", "CD4_TotalSeqB", "CD8a_TotalSeqB",
                   "CD14_TotalSeqB", "CD19_TotalSeqB", "CD56_TotalSeqB"]
    present = [m for m in key_markers if m in prot.var_names]
    fig = sc.pl.umap(
        prot, color=present, ncols=3, return_fig=True,
        vmax="p99", frameon=False, size=20,
    )
    savefig(fig, "cite_proteins.png")

    # ── 6. Biological interpretation (demo): marker-based cell typing ─────────
    # totalVI denoises protein; here we use foreground probability for a quick,
    # interpretable labeling. Swap in any marker panel for your own study.
    fg = model.get_protein_foreground_probability()
    prot_names = adata.obsm["protein_expression"].columns

    def label_cell(i: int) -> str:
        p = {prot_names[j]: fg[i, j] for j in range(len(prot_names))}
        if p.get("CD3_TotalSeqB", 0) > 0.5:
            return "T cell" if p.get("CD4_TotalSeqB", 0) >= p.get("CD8a_TotalSeqB", 0) else "Cytotoxic T"
        if p.get("CD19_TotalSeqB", 0) > 0.5:
            return "B cell"
        if p.get("CD14_TotalSeqB", 0) > 0.5:
            return "Monocyte"
        if p.get("CD56_TotalSeqB", 0) > 0.5:
            return "NK cell"
        return "Other"

    adata.obs["cell_type_guess"] = [label_cell(i) for i in range(adata.n_obs)]
    fig = sc.pl.umap(
        adata, color="cell_type_guess", return_fig=True, frameon=False,
    )
    savefig(fig, "cite_celltypes.png")
    print("\n[done] guessed cell-type counts:")
    print(adata.obs["cell_type_guess"].value_counts().to_string())

    # ── 7. Persist ───────────────────────────────────────────────────────────
    out = REPO_ROOT / "results" / "cite_totalvi.h5ad"
    adata.write(out)
    print(f"[save] {out}")


if __name__ == "__main__":
    main()
