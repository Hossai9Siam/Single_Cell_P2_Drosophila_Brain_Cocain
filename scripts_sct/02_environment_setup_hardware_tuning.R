# ==============================================================================
# COMPLETE SEURAT v6 REPRODUCTION — ALL SECTIONS (1–11) IN ONE SCRIPT
# Paper:   Baker et al., 2021 (Genome Research) — Drosophila Brain on Cocaine
# Dataset: GEO GSE152495 (8 local 10x folders under data/)
# System:  Windows | Seurat v6 | 128 GB RAM | 8 GB GPU (CPU-bound) | 10 TB Disk
# ==============================================================================


# SECTION 1: ENVIRONMENT SETUP, HARDWARE TUNING & HELPERS ----

library(Seurat)
library(tidyverse)
library(patchwork)
library(cowplot)
library(clustree)
library(openxlsx)
library(readxl)
library(TopKLists)
library(eulerr)
library(MAST)
library(clusterProfiler)
library(ReactomePA)
library(org.Dm.eg.db)
select <- dplyr::select
filter <- dplyr::filter

# Enable Seurat v6 C++ multithreading (defaults to half of available CPU cores)
setThreads()
message("Seurat v", packageVersion("Seurat"), " | Active C++ threads: ", getThreads())

# Reproducibility seed for PCA, UMAP, Louvain clustering, and TopKLists CEMC
set.seed(42)

# Hardware settings for 128 GB RAM on Windows:
# - 80 GB ceiling gives wide headroom above the paper's ~50 GB setting
# - Keep future sequential on Windows so massive Seurat objects aren't duplicated
options(future.globals.maxSize = 80 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")

# Isolated output directories (keeps your existing results/ and plots/ untouched)
dir.create("scripts_sct",             showWarnings = FALSE, recursive = TRUE)
dir.create("results_sct",             showWarnings = FALSE, recursive = TRUE)
dir.create("results_sct/de",          showWarnings = FALSE, recursive = TRUE)
dir.create("results_sct/enrichment",  showWarnings = FALSE, recursive = TRUE)
dir.create("results_sct/networks",    showWarnings = FALSE, recursive = TRUE)
dir.create("plots_sct",               showWarnings = FALSE, recursive = TRUE)
dir.create("plots_sct/venn",          showWarnings = FALSE, recursive = TRUE)
dir.create("plots_sct/feature_plots", showWarnings = FALSE, recursive = TRUE)

# Helper 1: maps author's "Dmel-..." or legacy FlyBase symbols (e.g. VGlut -> VGlut1)
# to the exact feature names present in your GEO count matrices
match_genes <- function(query_genes, available_genes) {
    resolved <- vapply(query_genes, function(g) {
        if (g %in% available_genes) return(g)
        g_clean <- sub("^Dmel-", "", g)
        if (g_clean %in% available_genes) return(g_clean)
        if (g_clean == "VGlut" && "VGlut1" %in% available_genes) return("VGlut1")
        return(NA_character_)
    }, character(1))
    unique(na.omit(resolved))
}

# Helper 2: guarantees requested genes exist in SCT scale.data before DoHeatmap / FetchData
ensure_sct_residuals <- function(obj, features) {
    DefaultAssay(obj) <- "SCT"
    features <- intersect(features, rownames(obj[["SCT"]]))
    scaled_now <- rownames(LayerData(obj[["SCT"]], layer = "scale.data"))
    missing_f <- setdiff(features, scaled_now)
    if (length(missing_f) > 0) {
        message("Computing missing SCT Pearson residuals for ", length(missing_f), " genes...")
        obj <- GetResidual(obj, features = missing_f, assay = "SCT", verbose = FALSE)
    }
    obj
}
