# SECTION 4: ELBOW PLOT, UMAP, RESOLUTION SWEEP (0.4–2.0) & CLUSTERING ----

ckpt_03 <- "results_sct/03_Brain_clustered.rds"

if (!file.exists(ckpt_03)) {
    DefaultAssay(Brain) <- "SCT"

    # 1. ElbowPlot to verify variance saturation at PC 10 (paper's cutoff)
    p_elbow <- ElbowPlot(Brain, ndims = 30) +
        geom_vline(xintercept = 10, linetype = "dashed", color = "red") +
        ggtitle("PCA Elbow Plot (Red line = paper's 10 PCs)")
    ggsave("plots_sct/03_elbow_plot.png", p_elbow, width = 7, height = 4.5, dpi = 300, bg = "white")

    # 2. SNN graph & UMAP on integrated CCA space (paper uses dims = 1:10)
    message("[Section 4] Computing SNN neighbors, UMAP (dims 1:10), and resolution sweep (0.4–2.0)...")
    Brain <- FindNeighbors(Brain, reduction = "integrated.cca", dims = 1:10, verbose = FALSE)
    Brain <- RunUMAP(
        Brain,
        reduction      = "integrated.cca",
        dims           = 1:10,
        reduction.name = "umap",
        verbose        = FALSE
    )

    # 3. Resolution sweep (0.4 to 2.0 by 0.1, reproducing the paper's stability check)
    res_grid <- seq(0.4, 2.0, by = 0.1)
    Brain <- FindClusters(Brain, resolution = res_grid, verbose = FALSE)

    res_table <- tibble(
        resolution = res_grid,
        col_name   = paste0("SCT_snn_res.", res_grid),
        n_clusters = sapply(paste0("SCT_snn_res.", res_grid), function(col) {
            length(unique(Brain@meta.data[[col]]))
        })
    )
    print(res_table, n = 20)
    write_csv(res_table, "results_sct/03_resolution_sweep.csv")

    # Saturation plot + clustree (0.4 to 1.2)
    p_res <- ggplot(res_table, aes(x = resolution, y = n_clusters)) +
        geom_line(linewidth = 1) + geom_point(size = 2.5) +
        geom_vline(xintercept = 0.8, linetype = "dashed", color = "red") +
        theme_bw() + labs(title = "Cluster Count vs. Resolution", x = "Resolution", y = "Clusters")
    ggsave("plots_sct/03_resolution_saturation.png", p_res, width = 7, height = 4.5, dpi = 300, bg = "white")

    tree_cols <- paste0("SCT_snn_res.", seq(0.4, 1.2, by = 0.1))
    p_tree <- clustree(Brain@meta.data[, tree_cols], prefix = "SCT_snn_res.")
    ggsave("plots_sct/03_clustree.png", p_tree, width = 10, height = 10, dpi = 300, bg = "white")

    # 4. Lock in paper's chosen resolution = 0.8
    Idents(Brain) <- "SCT_snn_res.0.8"
    Brain$Celltype <- Idents(Brain)

    # 5. Before vs. After Integration UMAP check
    p_before <- DimPlot(Brain, reduction = "umap.unintegrated", group.by = "sample_id", shuffle = TRUE, raster = TRUE) +
        ggtitle("Before Integration") + NoLegend()
    p_after  <- DimPlot(Brain, reduction = "umap", group.by = "sample_id", shuffle = TRUE, raster = TRUE) +
        ggtitle("After Seurat v6 CCA Integration (SCT)")
    ggsave("plots_sct/03_before_vs_after_integration.png", p_before | p_after, width = 14, height = 6, dpi = 300, bg = "white")

    # 6. Fixed 4-panel diagnostic UMAP (paper Supplemental Fig. S1; patchwork replaces CombinePlots)
    plots <- DimPlot(
        Brain,
        reduction = "umap",
        group.by  = c("stim", "gender_stim", "Celltype", "sample_id"),
        combine   = FALSE,
        raster    = TRUE
    )
    plots <- lapply(plots, function(x) {
        x + theme(legend.position = "top") +
            guides(color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 3)))
    })
    ggsave("plots_sct/03_diagnostic_umaps.png", wrap_plots(plots, ncol = 2), width = 15, height = 13, dpi = 300, bg = "white")

    # 7. Combined grouping metadata for Section 6 DE analysis (exact paper naming)
    Brain$celltype.stim        <- paste(Brain$Celltype, Brain$stim, sep = "_")
    Brain$celltype.gender_stim <- paste(Brain$Celltype, Brain$gender_stim, sep = "_")

    saveRDS(Brain, ckpt_03)
} else {
    message("[Section 4] Loading cached clustered object: ", ckpt_03)
    Brain <- readRDS(ckpt_03)
}

message("Clusters at res 0.8: ", length(levels(Brain$Celltype)))
