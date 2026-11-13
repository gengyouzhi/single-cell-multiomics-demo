# Methodology

This document explains the analytical choices behind each module so the results
are defensible in an interview. Code references point to `src/python/` and
`src/r/`.

---

## 1. scRNA-seq preprocessing (module 01)

**Goal:** turn raw UMI counts into biologically meaningful cell clusters.

**Steps**
1. **QC** — filter cells with `<200` genes and genes in `<3` cells; compute
   mitochondrial fraction (`MT-` genes) and drop cells with
   `n_genes > 2500` or `pct_mt > 5 %` (dead/doublet removal).
2. **Normalization** — `normalize_total` to 10 000 counts/cell, `log1p`
   transform. Equivalent Seurat step: `NormalizeData` (log-normalization).
3. **Feature selection** — highly-variable genes (HVG) via dispersion
   (`min_mean=0.0125, max_mean=3, min_disp=0.5`); Seurat uses `vst`.
4. **Scaling + PCA** — z-score scaling (cap 10), top 50 PCs (`arpack`).
5. **Graph + embedding** — 10-nearest-neighbour graph on 40 PCs → UMAP.
6. **Clustering** — Leiden (`resolution=0.9`) / Seurat Louvain.
7. **Markers** — Wilcoxon rank-sum (`rank_genes_groups`) / `FindAllMarkers`.

**Interpretation:** canonical PBMC populations (T, B, NK, monocyte, DC,
platelet) recover from marker genes MS4A1 (B), CD3D (T), CD14 (monocyte),
FCER1A (DC), PPBP (platelet), GNLY (NK).

---

## 2. CITE-seq — RNA + protein (module 02)

**Goal:** integrate transcriptome and surface-protein (ADT) measurements.

**totalVI (Python)** — a deep VAE that models RNA counts (negative binomial)
and protein counts (negative-binomial + background) jointly. It outputs:
- a **shared latent representation** `X_totalVI` used for neighbours/UMAP,
- **denoised** RNA and protein,
- **protein foreground probability** for clean cell typing,
- **batch-aware imputation** (`transform_batch`).

**Seurat WNN (R)** — *Weighted Nearest Neighbors*: a kNN graph where each cell's
neighbourhood weights RNA vs. ADT by how informative each modality is for that
cell (`FindMultiModalNeighbors`), then UMAP + clustering on the `wsnn` graph.

**Why both:** totalVI is a single probabilistic model; WNN is a graph-based
method. Showing both demonstrates command of the two dominant paradigms.

---

## 3. scRNA + scATAC — paired multiome (module 03)

**Goal:** jointly analyze gene expression and chromatin accessibility.

**MultiVI (Python)** — deep VAE over a MuData/AnnData where genes precede peaks
(`n_genes` / `n_regions` set the architecture). Key property: it **imputes the
missing modality** for single-modality cells using the paired anchor set, so an
ATAC-only cell still gets a gene-expression profile.

**Seurat WNN + Signac (R)** — RNA PCA (`rna_pca`) and ATAC LSI (`RunSVD` on
TF-IDF peak matrix) are fed to `FindMultiModalNeighbors`; `GeneActivity`
provides an imputed promoter/enhancer activity track per gene.

**Multiome prep note:** features must be ordered genes-before-peaks
(`adata.var["modality"].argsort()`); peaks are filtered to those in ≥1 % of
cells. The 10x tarball is ~358 MB and cached under `data/raw/`.

---

## 4. Spatial transcriptomics — Visium (module 04)

**Goal:** recover tissue structure and spatially-variable genes.

**Pipeline** — same QC/PCA/UMAP as module 01, **plus** a **spatial neighbour
graph** (`sq.gr.spatial_neighbors` / Seurat `Spatial` assay) that encodes
physical spot adjacency.

**Spatially-variable genes** — Moran's I autocorrelation
(`sq.gr.spatial_autocorr`, Seurat `FindSpatiallyVariableFeatures`) scores each
gene by how non-random its expression is across space; top hits are plotted on
the H&E image (`sq.pl.spatial_scatter` / `SpatialFeaturePlot`).

**Interpretation:** known brain layers / region markers (e.g. *Hpca*, *Ttr*)
show clear spatial structure, validating the method.

---

## 5. Batch integration (module 05)

**Goal:** remove technical batch effects without losing biology.

A batch effect is synthesized (two random halves of PBMC 3k, one shifted) to
make the problem visible, then **ComBat** (empirical-Bayes batch correction —
the long-standing standard in genomics) adjusts the expression so batches
align. UMAP coloured by batch shows separation *before* and mixing *after*.
Lightweight, pure-Python, no GPU.

---

## Reproducibility notes

- All datasets come from **permanent 10x Genomics links**; `scanpy.datasets` /
  `squidpy.datasets` / `scvi.data` handle caching.
- `requirements.txt` + `environment.yml` + `Dockerfile` pin the Python stack;
  `src/r/install_packages.R` pins the R stack.
- CI runs a smoke test (imports + syntax) on Python 3.10/3.11 so the repo
  never silently breaks.
