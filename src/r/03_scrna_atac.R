#!/usr/bin/env Rscript
# 03_scrna_atac.R — scRNA + scATAC integration via Seurat WNN (Signac).
#
# Dataset : 10x Chromium multiome PBMC (pbmc_unsorted_10k).
#           Need BOTH the .h5 count matrix AND the fragments file from 10x:
#             h5      : .../pbmc_unsorted_10k_filtered_feature_bc_matrix.h5
#             fragments: .../pbmc_unsorted_10k_atac_fragments.tsv.gz
# Method  : Weighted Nearest Neighbor across the RNA PCA and the ATAC LSI
#           (SVD) reductions — the Seurat/Signac approach for paired
#           multiome data. Also demonstrates gene-activity imputation.
#
# Run:  Rscript src/r/03_scrna_atac.R
# Out:  results/figures/r_atac_*.png  +  results/r_pbmc_multiome.rds
# Deps: install via src/r/install_packages.R (Seurat, Signac, EnsDb.Hsapiens.v86)

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(EnsDb.Hsapiens.v86)
  library(ggplot2)
  library(patchwork)
})

FIG_DIR <- "results/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

DATA_DIR <- "data/raw"
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

H5 <- file.path(DATA_DIR, "pbmc_multiome.h5")
FRAG <- file.path(DATA_DIR, "pbmc_multiome_fragments.tsv.gz")

cat("== 03 · scRNA + scATAC integration (Seurat WNN / Signac) ==\n")
cat("  [note] download the 10x PBMC multiome .h5 and fragments.tsv.gz into",
    DATA_DIR, "\n")

# ── 1. Read multiome matrix (RNA + ATAC peaks) ───────────────────────────────
input <- Read10X_h5(H5, use.names = TRUE)
rna_counts <- input[["Gene Expression"]]
atac_counts <- input[["Peaks"]]

# ── 2. Build ATAC assay (needs fragments + gene annotation for activity) ─────
atac_assay <- CreateChromatinAssay(
  counts = atac_counts,
  sep = c(":", "-"),
  fragments = FRAG,
  min.cells = 10
)

pbmc <- CreateSeuratObject(
  counts = rna_counts,
  assay = "RNA"
)
pbmc[["ATAC"]] <- atac_assay

# Add gene activity (imputed promoter/enhancer activity per gene)
gene.act <- GeneActivity(pbmc, features = rownames(pbmc))
pbmc[["ACTIVITY"]] <- CreateAssayObject(gene.act)

# ── 3. RNA preprocessing + PCA ───────────────────────────────────────────────
pbmc <- NormalizeData(pbmc, assay = "RNA")
pbmc <- FindVariableFeatures(pbmc, assay = "RNA", selection.method = "vst")
pbmc <- ScaleData(pbmc, assay = "RNA")
pbmc <- RunPCA(pbmc, assay = "RNA", npcs = 50, reduction.name = "rna_pca",
               verbose = FALSE)

# ── 4. ATAC preprocessing → LSI (SVD) ────────────────────────────────────────
pbmc <- RunTFIDF(pbmc, assay = "ATAC")
pbmc <- FindTopFeatures(pbmc, assay = "ATAC", min.cutoff = 2)
pbmc <- RunSVD(pbmc, assay = "ATAC", reduction.name = "lsi", verbose = FALSE)

# ── 5. Weighted Nearest Neighbor across RNA + ATAC ───────────────────────────
pbmc <- FindMultiModalNeighbors(
  pbmc,
  reduction.list = list("rna_pca", "lsi"),
  weighted.nn.name = "wnn",
  snn.graph.name = "wsnn",
  modality.weight.name = "rna_weight",
  verbose = FALSE
)
pbmc <- RunUMAP(pbmc, nn.name = "wnn", reduction.name = "wnn.umap",
               return.model = FALSE)
pbmc <- FindClusters(pbmc, graph.name = "wsnn", algorithm = 3,
                     resolution = 2, verbose = FALSE)

# ── 6. Figures ───────────────────────────────────────────────────────────────
g1 <- DimPlot(pbmc, reduction = "wnn.umap", label = TRUE,
              repel = TRUE) + ggtitle("WNN · joint RNA+ATAC clusters")
ggsave(file.path(FIG_DIR, "r_atac_clusters.png"), g1, width = 7, height = 6, dpi = 150)

# Compare: clusters driven by each single modality vs. the joint WNN graph
g2 <- DimPlot(pbmc, reduction = "rna_pca", group.by = "seurat_clusters",
              label = TRUE) + ggtitle("RNA-only PCA")
g3 <- DimPlot(pbmc, reduction = "lsi", group.by = "seurat_clusters",
              label = TRUE) + ggtitle("ATAC-only LSI")
ggsave(file.path(FIG_DIR, "r_atac_modality_compare.png"),
       g2 + g3, width = 12, height = 5, dpi = 150)

# Gene-activity (imputed expression) of canonical markers on the joint embedding
g4 <- FeaturePlot(pbmc, features = c("MS4A1", "CD3D", "CD14", "CD19"),
                  reduction = "wnn.umap", ncol = 2, assay = "ACTIVITY") +
  ggtitle("Gene activity (imputed) on WNN embedding")
ggsave(file.path(FIG_DIR, "r_atac_gene_activity.png"), g4, width = 9, height = 7, dpi = 150)

saveRDS(pbmc, "results/r_pbmc_multiome.rds")
cat("[save] results/r_pbmc_multiome.rds\n[done]\n")
