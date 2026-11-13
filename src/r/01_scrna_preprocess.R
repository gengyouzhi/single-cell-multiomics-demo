#!/usr/bin/env Rscript
# 01_scrna_preprocess.R — scRNA-seq workflow with Seurat (mirrors Python 01).
#
# Dataset : PBMC 3k (10x Genomics), via SeuratData::pbmc3k (raw counts).
# Pipeline: QC → normalization → HVG → scaling → PCA → SNN → UMAP →
#           Louvain/resolution clustering → marker discovery.
#
# Run:  Rscript src/r/01_scrna_preprocess.R
# Out:  results/figures/r_scrna_*.png  +  results/r_pbmc3k.rds
# Deps: install via src/r/install_packages.R

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
})

FIG_DIR <- "results/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

cat("== 01 · scRNA-seq preprocessing (Seurat / PBMC 3k) ==\n")

# 1. Load raw PBMC 3k counts
pbmc <- LoadData("pbmc3k", type = "pbmc3k")
cat(sprintf("[load] %d cells × %d genes\n", ncol(pbmc), nrow(pbmc)))

# 2. Quality control
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
cat(sprintf("[qc  ] kept %d cells\n", ncol(pbmc)))

# 3. Normalize, find variable features, scale, PCA
pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc, npcs = 50, verbose = FALSE)

# 4. Graph + UMAP + clustering
pbmc <- FindNeighbors(pbmc, dims = 1:30, verbose = FALSE)
pbmc <- FindClusters(pbmc, resolution = 0.9, verbose = FALSE)
pbmc <- RunUMAP(pbmc, dims = 1:30, verbose = FALSE)

# 5. Marker genes
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, verbose = FALSE)
top_markers <- markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(n = 2, wt = avg_log2FC)

# 6. Figures
g1 <- DimPlot(pbmc, reduction = "umap", label = TRUE) + ggtitle("PBMC 3k · clusters")
ggsave(file.path(FIG_DIR, "r_scrna_umap.png"), g1, width = 6, height = 5, dpi = 150)

g2 <- FeaturePlot(pbmc, features = c("MS4A1", "CD3D", "CD14", "FCER1A", "PPBP", "GNLY"),
                  ncol = 3) + ggtitle("Canonical lineage markers")
ggsave(file.path(FIG_DIR, "r_scrna_markers.png"), g2, width = 9, height = 6, dpi = 150)

# 7. Persist
saveRDS(pbmc, "results/r_pbmc3k.rds")
cat(sprintf("[save] results/r_pbmc3k.rds (%d clusters)\n",
            length(unique(Idents(pbmc)))))
cat("[done]\n")
