#!/usr/bin/env Rscript
# 02_cite_seq.R — CITE-seq RNA + protein integration via Seurat WNN.
#
# Dataset : PBMC 10k CITE-seq (RNA + 14 ADT antibodies), via SeuratData::pbmc10k.
# Method  : Weighted Nearest Neighbor (WNN) — learns a joint RNA+ADT graph so
#           each cell's neighborhood weights the two modalities by reliability.
#           The gold-standard Seurat approach for CITE-seq.
#
# Run:  Rscript src/r/02_cite_seq.R
# Out:  results/figures/r_cite_*.png  +  results/r_pbmc10k_wnn.rds
# Deps: install via src/r/install_packages.R

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
  library(patchwork)
})

FIG_DIR <- "results/figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

cat("== 02 · CITE-seq integration (Seurat WNN) ==\n")

# 1. Load CITE-seq object (RNA + ADT assays, pre-annotated celltype.l1/l2)
pbmc10k <- LoadData("pbmc10k")
cat(sprintf("[load] %d cells, assays: %s\n", ncol(pbmc10k),
            paste(Assays(pbmc10k), collapse = ", ")))

# 2. RNA preprocessing + PCA
pbmc10k <- NormalizeData(pbmc10k) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(verbose = FALSE)

# 3. ADT preprocessing + PCA (CLR normalization for antibody counts)
pbmc10k <- NormalizeData(pbmc10k, assay = "ADT", normalization.method = "CLR") %>%
  FindVariableFeatures(assay = "ADT", selection.method = "vst", nfeatures = 10) %>%
  ScaleData(assay = "ADT") %>%
  RunPCA(assay = "ADT", npcs = 10, verbose = FALSE)

# 4. Weighted Nearest Neighbor graph + joint UMAP + clustering
pbmc10k <- FindMultiModalNeighbors(
  pbmc10k,
  reduction.list = list("pca", "apca"),
  weighted.nn.name = "wnn",
  snn.graph.name = "wsnn",
  modality.weight.name = "RNA.weight",
  verbose = FALSE
)
pbmc10k <- RunUMAP(pbmc10k, nn.name = "wnn", reduction.name = "wnn.umap",
                   return.model = FALSE)
pbmc10k <- FindClusters(pbmc10k, graph.name = "wsnn", algorithm = 3,
                        resolution = 2, verbose = FALSE)

# 5. Figures
g1 <- DimPlot(pbmc10k, reduction = "wnn.umap", group.by = "celltype.l1",
              label = TRUE, repel = TRUE) + ggtitle("WNN · cell types")
ggsave(file.path(FIG_DIR, "r_cite_celltypes.png"), g1, width = 8, height = 6, dpi = 150)

g2 <- FeaturePlot(pbmc10k, features = c("CD3E", "CD4", "CD8A", "CD14",
                                        "CD19", "NCAM1"),
                  reduction = "wnn.umap", ncol = 3) +
  ggtitle("RNA markers on WNN embedding")
ggsave(file.path(FIG_DIR, "r_cite_rna_markers.png"), g2, width = 10, height = 6, dpi = 150)

# ADT (protein) expression on the same embedding
adt_markers <- c("CD3", "CD4", "CD8", "CD14", "CD19", "CD56")
present <- intersect(adt_markers, rownames(pbmc10k[["ADT"]]))
g3 <- FeaturePlot(pbmc10k, features = present, reduction = "wnn.umap",
                  ncol = 3, assay = "ADT") + ggtitle("Protein (ADT) on WNN embedding")
ggsave(file.path(FIG_DIR, "r_cite_proteins.png"), g3, width = 10, height = 6, dpi = 150)

saveRDS(pbmc10k, "results/r_pbmc10k_wnn.rds")
cat("[save] results/r_pbmc10k_wnn.rds\n[done]\n")
