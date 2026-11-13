#!/usr/bin/env Rscript
# 04_spatial.R — Spatial transcriptomics with Seurat (mirrors Python 04).
#
# Dataset : 10x Visium mouse brain (anterior1), via SeuratData::stxBrain.
# Pipeline: SCTransform → PCA → SNN → UMAP → clusters →
#           spatially-variable genes (Moran's-I style variogram) → plotting
#           on the tissue image with SpatialFeaturePlot.
#
# Run:  Rscript src/r/04_spatial.R
# Out:  results/figures/r_spatial_*.png  +  results/r_stxbrain.rds
# Deps: install via src/r/install_packages.R

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
})

FIG_DIR <- "results/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

cat("== 04 · Spatial transcriptomics (Seurat / Visium stxBrain) ==\n")

# 1. Load Visium slice (carries the tissue H&E image in the object)
brain <- LoadData("stxBrain", type = "anterior1")
cat(sprintf("[load] %d spots × %d genes\n", ncol(brain), nrow(brain)))

# 2. SCTransform + dimensionality reduction
brain <- SCTransform(brain, assay = "Spatial", verbose = FALSE)
brain <- RunPCA(brain, assay = "SCT", npcs = 30, verbose = FALSE)
brain <- FindNeighbors(brain, reduction = "pca", dims = 1:30, verbose = FALSE)
brain <- FindClusters(brain, verbose = FALSE)
brain <- RunUMAP(brain, reduction = "pca", dims = 1:30, verbose = FALSE)

# 3. Spatially-variable genes (Moran's-I style mark variogram)
brain <- FindSpatiallyVariableFeatures(
  brain, assay = "SCT",
  features = VariableFeatures(brain)[1:1000]
)
top_svgs <- head(brain[["SCT"]]@var.features, 4)
cat(sprintf("[svg ] top spatially-variable genes: %s\n",
            paste(top_svgs, collapse = ", ")))

# 4. Figures on the tissue image
g1 <- SpatialDimPlot(brain, label = TRUE) + ggtitle("Visium · clusters")
ggsave(file.path(FIG_DIR, "r_spatial_clusters.png"), g1, width = 7, height = 6, dpi = 150)

g2 <- SpatialFeaturePlot(brain, features = c("Hpca", "Ttr"),
                         ncol = 2) + ggtitle("Marker genes")
ggsave(file.path(FIG_DIR, "r_spatial_genes.png"), g2, width = 9, height = 4, dpi = 150)

g3 <- SpatialFeaturePlot(brain, features = top_svgs, ncol = 2) +
  ggtitle("Top spatially-variable genes")
ggsave(file.path(FIG_DIR, "r_spatial_svgs.png"), g3, width = 9, height = 7, dpi = 150)

saveRDS(brain, "results/r_stxbrain.rds")
cat("[save] results/r_stxbrain.rds\n[done]\n")
