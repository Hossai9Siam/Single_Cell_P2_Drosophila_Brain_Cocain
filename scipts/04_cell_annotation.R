# Load required packages
library(tidyverse)
library(Seurat)
library(dittoSeq)

# Enable Seurat v6 multithreading
setThreads()
set.seed(42)

# Load clustered object from Script 3
seu <- readRDS("results/03_clustered_data.rds")

# Set active cluster identity to resolution 0.8 (paper's stable resolution)
Idents(seu) <- "RNA_snn_res.0.8"
DefaultAssay(seu) <- "RNA"

# 1. Module scores for major Drosophila brain lineages (replaces human T-cell/monocyte scores)
neuron_genes <- c("elav", "nSyb", "brp", "Syt1")
glia_genes   <- c("repo", "alrm", "Eaat1", "Gs2")
kenyon_genes <- c("ey", "Pka-R2", "Rgk1", "crb")

seu <- AddModuleScore(
    seu,
    features = list(neuron_genes, glia_genes, kenyon_genes),
    name = c("Neuron_Score", "Glia_Score", "Kenyon_Score")
)

p_modules <- FeaturePlot(
    seu,
    reduction = "umap.rpca",
    features = c("Neuron_Score1", "Glia_Score2", "Kenyon_Score3"),
    ncol = 3,
    raster = TRUE
)
ggsave("plots/04_lineage_module_scores.png", p_modules, width = 14, height = 4.5, dpi = 300, bg = "white")

# 2. Find cluster marker genes (paper's exact method, replaces SingleR)
#    Note: Seurat v5/v6 reports log2FC; multiply by log(2) to match the paper's natural log (lnFC)
all_markers <- FindAllMarkers(
    seu,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.5,
    verbose = FALSE
) %>%
    mutate(avg_lnFC = avg_log2FC * log(2))

# Paper's exact filter: |log_e FC| > 0.5 & Bonferroni-adjusted p < 0.05
sig_markers <- all_markers %>%
    filter(avg_lnFC > 0.5, p_val_adj < 0.05)

# Extract top 3 positive markers per cluster for annotation
top3_markers <- sig_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_lnFC, n = 3, with_ties = FALSE) %>%
    ungroup()

write_csv(sig_markers,  "results/04_all_cluster_markers.csv")
write_csv(top3_markers, "results/04_top3_cluster_markers.csv")

# Print a compact summary of top 3 markers per cluster in the Console
top3_markers %>%
    group_by(cluster) %>%
    summarise(top3 = paste(gene, collapse = " / ")) %>%
    print(n = 50)

# 3. Canonical Drosophila brain marker DotPlot (visual verification)
canonical_genes <- c(
    "elav", "nSyb",          # Pan-neuronal
    "repo", "alrm", "Eaat1", # Glia / Astrocytes
    "Indy", "Mdr65",         # Surface glia (blood-brain barrier)
    "ey", "Pka-R2", "crb",   # Kenyon cells (mushroom bodies)
    "ple", "DAT", "Vmat",    # Dopaminergic / Monoaminergic
    "VAChT", "ChAT",         # Cholinergic
    "Gad1", "VGAT",          # GABAergic
    "VGlut",                 # Glutamatergic
    "Arr1", "Arr2", "ninaE", # Photoreceptors
    "Tk", "sNPF"             # Neuropeptidergic
)
present_genes <- intersect(canonical_genes, rownames(seu))

p_dot <- DotPlot(seu, features = present_genes) +
    RotatedAxis() +
    ggtitle("Canonical Drosophila Brain Markers Across Clusters")
ggsave("plots/04_canonical_markers_dotplot.png", p_dot, width = 12, height = 9, dpi = 300, bg = "white")

# 4. Plot labeled clusters on UMAP using dittoSeq (rasterized for 86k cells)
p_clusters <- dittoDimPlot(
    seu,
    var = "RNA_snn_res.0.8",
    reduction.use = "umap.rpca",
    do.label = TRUE,
    labels.repel = TRUE,
    do.raster = TRUE,
    size = 0.5
) + NoLegend()
ggsave("plots/04_clusters_umap.png", p_clusters, width = 9, height = 7, dpi = 300, bg = "white")

# 5. Assign biological cell types after checking results/04_top3_cluster_markers.csv
#    Uncomment and fill in your cluster numbers once you match them to Paper Fig. 2 / Table S4:
#
# Paper's exact marker-to-cell-type reference (Fig. 2 + author GitHub code)
paper_ref <- list(
    "Glutamatergic neurons type 1"              = c("VGlut", "VGlut1", "CG2269", "CG32017"),
    "GABAergic neurons type 1"                  = c("Gad1", "CG14989", "CG32017"),
    "Neuropeptide/cholinergic neurons"          = c("spab", "jeb", "CG31221"),
    "Glutamatergic neurons type 2"              = c("VGlut", "VGlut1", "CG34355", "CG9650"),
    "Optic lobe type 1"                         = c("SoxN", "CG9650", "klg"),
    "Central brain A type 1"                    = c("pros", "dati", "spab"),
    "Central brain A type 2"                    = c("pros", "br", "beat-IIIc", "beat-IIIC"),
    "Olfactory projection neurons"              = c("sosie", "acj6", "nAChRalpha6"),
    "GABAergic neurons type 2"                  = c("Gad1", "Lim3", "CG14989"),
    "Central brain B cholinergic neurons"       = c("mbl", "Imp", "CG31345"),
    "Kenyon cells type 1"                       = c("jdp", "Pka-R2", "Rgk1", "ey"),
    "GABAergic neurons type 3"                  = c("ct", "Gad1", "CG14989"),
    "Glia type 1"                               = c("Obp44a", "CG8369", "CG15201", "repo"),
    "Optic lobe type 2"                         = c("pdm3", "vvl", "CG18598"),
    "Optic lobe and antennal lobe neurons"      = c("CNMaR", "SoxN", "CG42750"),
    "Astrocytes"                                = c("Eaat1", "alrm", "CG2016", "CG15522"),
    "Optic lobe type 3"                         = c("DIP-theta", "aop", "CG42458"),
    "Glia type 2"                               = c("Gs2", "CG1552", "CG8369", "repo"),
    "Kenyon cells type 2"                       = c("Pka-R2", "crb", "Rgk1", "ey"),
    "Central brain type 2 glutamatergic"        = c("VGlut", "VGlut1", "mbl", "Proc"),
    "Surface glia and fat body"                 = c("Cys", "SPARC", "CG3168", "Indy", "Mdr65"),
    "GABAergic and monoaminergic neurons"       = c("Nos", "Octbeta1R", "CG14989"),
    "Central brain type 2 monoaminergic"        = c("Vmat", "Hsp23", "CG4577"),
    "Mushroom body and ellipsoid body"          = c("Dh31", "Nep1", "CG14687"),
    "Dopaminergic neurons"                      = c("DAT", "Vmat", "ple"),
    "Photoreceptor cells"                       = c("Arr2", "Arr1", "ninaE"),
    "Glutamatergic neurons type 3"              = c("VGlut", "VGlut1", "Ca-alpha1T", "CG8034"),
    "Tachykinin/neuropeptidergic neurons"       = c("Tk", "Nplp1", "nAChRalpha6"),
    "Central brain GABAergic neurons"           = c("sNPF", "CG14989", "lncRNA:CR45223")
)

# Score each of your clusters using its top 10 marker genes
top10_per_cluster <- sig_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_lnFC, n = 10, with_ties = FALSE) %>%
    summarise(
        top3  = paste(head(gene, 3), collapse = "/"),
        genes = list(gene),
        .groups = "drop"
    )

auto_annot <- top10_per_cluster %>%
    rowwise() %>%
    mutate(
        best_match = {
            scores <- sapply(paper_ref, function(ref_g) sum(genes %in% ref_g))
            if (max(scores) == 0) "Unannotated" else names(which.max(scores))
        },
        matched_genes = {
            scores <- sapply(paper_ref, function(ref_g) sum(genes %in% ref_g))
            if (max(scores) == 0) "" else paste(intersect(genes, paper_ref[[which.max(scores)]]), collapse = ", ")
        }
    ) %>%
    ungroup() %>%
    select(cluster, top3, best_match, matched_genes)

# View the suggested cell type table
View(auto_annot)
write_csv(auto_annot, "results/04_suggested_cell_types.csv")

# Store both the cell type name and the cluster number so each cluster stays distinct
cell_type_map <- setNames(
    paste0(auto_annot$best_match, " (C", auto_annot$cluster, ")"),
    auto_annot$cluster
)

Idents(seu) <- "RNA_snn_res.0.8"
seu <- RenameIdents(seu, cell_type_map)
seu$cell_type <- Idents(seu)

# Save annotated UMAP and checkpoint
p_annot <- DimPlot(
    seu,
    reduction = "umap.rpca",
    label = TRUE,
    repel = TRUE,
    label.size = 2.5,
    raster = TRUE
) + NoLegend()

ggsave("plots/04_annotated_umap.png", p_annot, width = 12, height = 8, dpi = 300, bg = "white")
saveRDS(seu, "results/04_annotated_data.rds")
