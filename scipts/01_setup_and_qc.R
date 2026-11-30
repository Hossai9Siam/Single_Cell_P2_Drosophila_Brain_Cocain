# Step 3. Load required packages
library(tidyverse)
library(Seurat)
library(patchwork)
library(Matrix)
library(clustree)
library(celldex)
library(SingleR)
library(edgeR)
library(limma)
library(scuttle)
library(presto)
library(clusterProfiler)
library(ggiraph)
library(enrichplot)

#Step 4.
#Creating meta data and saving it as sample_info.csv
#Meta data information will be found on GEO, inside SRA run selector
sample_info <- data.frame(
    GSM        = paste0("GSM46165", 50:57),
    SampleName = c("Female_Sucrose_1", "Female_Sucrose_2",
                   "Male_Sucrose_1",   "Male_Sucrose_2",
                   "Female_Cocaine_1", "Female_Cocaine_2",
                   "Male_Cocaine_1",   "Male_Cocaine_2"),
    Sex        = c("Female", "Female", "Male", "Male",
                   "Female", "Female", "Male", "Male"),
    Treatment  = c(rep("Sucrose", 4), rep("Cocaine", 4)),
    Replicate  = rep(c(1, 2), 4)
)

write.csv(sample_info, "data/sample_info.csv", row.names = FALSE)


#Load the data
sample_info <- read.csv("data/sample_info.csv")

# Point directly to data/<SampleName>
data_dirs <- file.path("data", sample_info$SampleName)
names(data_dirs) <- gsub("_", "-", sample_info$SampleName)

# Verify all 8 paths exist (should return TRUE)
all(dir.exists(data_dirs))
data_dirs

# Sparse matrix
sparse_matrix <- Read10X(data.dir = data_dirs)

# Optional: preview the first 5 Drosophila genes in the first 10 cells
sparse_matrix[1:5, 1:10]


# Step 5. Crete Seurat Object
seu <- CreateSeuratObject(counts = sparse_matrix,
                          project = "CocaineStudy",
                          min.cells = 5,
                          min.features = 100)
seu

#Checking 8 samples WITH CELL COUNTS UNDER EACH
table(seu$orig.ident)

#Free up 1.1 GB of RAM: Now that seu holds your counts,
#i no longer need sparse_matrix in MY Environment
rm(sparse_matrix)
gc()


# Syntax
# seurat_object <- Seurat::function(seurat_object)
head(seu@meta.data)

# Visualizing QC per cell and gene
FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
VlnPlot(seu, features = c("nCount_RNA",
                          "nFeature_RNA"))

# mitochondrial genes
seu <- PercentageFeatureSet(seu,
                            pattern = "^mt:",
                            col.name = "percent_mito")

# ribosomal genes (Drosophila doesn't have hemoglobin genes in brain like human)
seu <- PercentageFeatureSet(seu,
                            pattern = "^Rp[SL]",
                            col.name = "percent_ribo")


head(seu@meta.data)


# 2. Memory-safe top expressed genes function (for 88k+ cells)
plot_most_expressed <- function(object, ngenes = 20) {
    cts <- GetAssayData(object, assay = "RNA", layer = "counts")
    cts <- t(cts) / Matrix::colSums(cts) * 100

    # Stay sparse while ranking genes (avoids ~9 GB RAM spike)
    gene_means <- Matrix::colMeans(cts)
    most_expressed <- order(gene_means, decreasing = TRUE)[ngenes:1]
    most_exp_matrix <- as.matrix(cts[, most_expressed])

    most_exp_df <- stack(as.data.frame(most_exp_matrix))
    colnames(most_exp_df) <- c("perc_total", "gene")

    ggplot(most_exp_df, aes(x = gene, y = perc_total)) +
        geom_boxplot(outlier.size = 0.2) +
        coord_flip() +
        theme_minimal() +
        labs(y = "% of total counts per cell", x = NULL)
}

# 3. Pre-filter QC plots (no percent_globin; pt.size = 0 for speed)
p_qc_pre <- VlnPlot(
    seu,
    features = c("nCount_RNA", "nFeature_RNA", "percent_mito", "percent_ribo"),
    ncol = 2,
    pt.size = 0
)
ggsave("plots/01_qc_pre_filter.png", p_qc_pre, width = 12, height = 8)

p_top_genes <- plot_most_expressed(seu, 20)
ggsave("plots/01_top_expressed_genes.png", p_top_genes, width = 8, height = 6)

# 4. Filter cells using the paper's exact feature thresholds
# (Check 01_qc_pre_filter.png first; add `& percent_mito < 15` only if you see a dead-cell tail)
seu <- subset(
    seu,
    subset = nFeature_RNA >= 300 & nFeature_RNA <= 2500 & percent_mito < 10
)

# Check remaining cell count (paper reports 86,224 cells)
ncol(seu)

# 5. Post-filter QC plot and save
p_qc_post <- VlnPlot(
    seu,
    features = c("nFeature_RNA", "percent_mito"),
    pt.size = 0
)
ggsave("plots/01_qc_post_filter.png", p_qc_post, width = 10, height = 5)

saveRDS(seu, "results/01_filtered_data.rds")
