# install_packages.R
# One-shot installer for the R / Seurat side of the demo.
# Run once:  Rscript src/r/install_packages.R
# (Requires R >= 4.2 and the Bioconductor + Seurat toolchain.)

options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

pkgs_cran <- c(
  "Seurat", "SeuratData", "ggplot2", "patchwork", "dplyr",
  "R.utils", "hdf5r"
)
for (p in pkgs_cran) {
  if (!require(p, character.only = TRUE, quietly = TRUE)) install.packages(p)
}

# Signac + reference annotation for the RNA+ATAC module
bioc_pkgs <- c("Signac", "EnsDb.Hsapiens.v86", "BSgenome.Hsapiens.UCSC.hg38")
for (p in bioc_pkgs) {
  if (!require(p, character.only = TRUE, quietly = TRUE)) BiocManager::install(p)
}

# Make the demo datasets available offline
SeuratData::InstallData("pbmc3k")
SeuratData::InstallData("pbmc10k")   # CITE-seq (RNA + ADT)
SeuratData::InstallData("stxBrain")  # 10x Visium brain

cat("\n[ok] R dependencies installed.\n")
