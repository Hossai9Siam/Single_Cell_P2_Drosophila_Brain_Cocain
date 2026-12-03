# 1. CRAN packages
cran_pkgs <- c(
    "Seurat", "tidyverse", "patchwork", "cowplot", "clustree",
    "openxlsx", "readxl", "TopKLists", "eulerr", "gridExtra", "ggrepel"
)
install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

# 2. Bioconductor packages (fast SCTransform, MAST DE, & Drosophila pathway enrichment)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_pkgs <- c("glmGamPoi", "MAST", "clusterProfiler", "ReactomePA", "org.Dm.eg.db")
BiocManager::install(setdiff(bioc_pkgs, rownames(installed.packages())), update = FALSE)
