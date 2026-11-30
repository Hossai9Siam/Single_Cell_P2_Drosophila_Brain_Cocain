# Load required packages
library(tidyverse)
library(Seurat)
library(clustree)

# Enable Seurat v6 multithreading & fix seed for reproducibility
setThreads()
set.seed(42)

# Load checkpoint from dimensionality reduction
seu <- readRDS("results/02_seu_before_integration.rds")

# Data integration
# Split RNA layers by sample (only if not already split in Script 2)
if (length(Layers(seu[["RNA"]], search = "counts")) == 1) {
    seu[["RNA"]] <- split(seu[["RNA"]], f = seu$orig.ident)
}

# Integrate all 8 samples (RPCA is fast & memory-safe for ~86k cells;
# swap RPCAIntegration -> CCAIntegration if you have >=32 GB RAM)
seu <- IntegrateLayers(
    object = seu,
    method = RPCAIntegration,
    orig.reduction = "pca",
    new.reduction = "integrated.rpca",
    verbose = FALSE
)

# Re-join layers after integration (required before marker discovery & DE)
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])

# Clustering across multiple resolutions & UMAP on integrated space
seu <- FindNeighbors(seu, reduction = "integrated.rpca", dims = 1:25)
seu <- FindClusters(seu, resolution = seq(0.1, 0.8, by = 0.1))
seu <- RunUMAP(
    seu,
    reduction = "integrated.rpca",
    dims = 1:25,
    reduction.name = "umap.rpca"
)

# Set active cluster identity to resolution 0.8 (paper's stable resolution)
Idents(seu) <- "RNA_snn_res.0.8"

# 1. Mixing: shuffle so no sample hides another, then view each sample on its own
p_mix <- DimPlot(
    seu,
    reduction = "umap.rpca",
    group.by = "orig.ident",
    shuffle = TRUE,
    raster = TRUE
)
ggsave("plots/03_umap_integrated_mixing.png", p_mix, width = 8, height = 6, dpi = 300, bg = "white")

p_split <- DimPlot(
    seu,
    reduction = "umap.rpca",
    split.by = "orig.ident",
    ncol = 4,
    raster = TRUE
) + NoLegend()
ggsave("plots/03_umap_integrated_split.png", p_split, width = 14, height = 7, dpi = 300, bg = "white")

# 2. Cell types still separate? Use known Drosophila brain markers
#    elav (neurons), repo (glia), ey (Kenyon cells),
#    ple (dopaminergic), Gad1 (GABAergic), VGlut (glutamatergic)
p_markers <- FeaturePlot(
    seu,
    reduction = "umap.rpca",
    features = c("elav", "repo", "ey", "ple", "Gad1", "VGlut"),
    ncol = 3,
    raster = TRUE
)
ggsave("plots/03_canonical_markers.png", p_markers, width = 12, height = 8, dpi = 300, bg = "white")

# 3. Cluster stability across resolutions (0.1 to 0.8)
p_tree <- clustree(
    seu@meta.data[, grep("RNA_snn_res", colnames(seu@meta.data))],
    prefix = "RNA_snn_res."
)
ggsave("plots/03_clustree.png", p_tree, width = 10, height = 10, dpi = 300, bg = "white")

# 4. Numbers: what fraction of each cluster comes from each sample?
round(prop.table(table(seu$RNA_snn_res.0.8, seu$orig.ident), margin = 1), 3)

# Save integrated & clustered object
saveRDS(seu, "results/03_clustered_data.rds")
