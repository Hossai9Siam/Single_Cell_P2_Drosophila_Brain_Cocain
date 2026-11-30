library(Seurat)
library(ggplot2)

# Verify Seurat v6 and enable multithreading (uses half your CPU cores by default)
packageVersion("Seurat")
setThreads()
getThreads()
set.seed(42)

# Load your QC-filtered object
seu <- readRDS("results/01_filtered_data.rds")

# 1. Split RNA assay into 8 per-sample layers
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$orig.ident)

# 2. Normalize, find variable features, scale, and run PCA (accelerated by Seurat v6)
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu)

# 3. Inspect PCA & Elbow Plot
DimPlot(seu, reduction = "pca", group.by = "orig.ident", raster = TRUE)
FeaturePlot(seu, reduction = "pca", features = "percent_mito", raster = TRUE)

p_Elbow <- ElbowPlot(seu, ndims = 40) +
    geom_vline(xintercept = 25, linetype = "dashed", color = "red", linewidth = 1)

ggsave(
    filename = "plots/02_Elbow.png",
    plot = p_Elbow,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
)

# 4. Unintegrated UMAP (baseline before integration)
seu <- RunUMAP(seu, dims = 1:25, reduction = "pca", reduction.name = "umap.unintegrated")
p_umap <- DimPlot(seu, reduction = "umap.unintegrated", group.by = "orig.ident", raster = TRUE)

ggsave(
    filename = "plots/02_umap_unintegrated.png",
    plot = p_umap,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
)

# 5. Save checkpoint
saveRDS(seu, "results/02_seu_before_integration.rds")
