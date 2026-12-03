# SECTION 9: VISUALIZATION — FEATUREPLOTS, CLUSTER HIGHLIGHT & HEATMAPS ----

message("[Section 9] Generating FeaturePlots, cluster highlight, and heatmaps...")
DefaultAssay(Brain) <- "SCT"
avail_sct <- rownames(Brain[["SCT"]])

# --- 9A. Globally Regulated Genes (Paper Section 10A) ---
global_genes <- match_genes(
    c("Dmel-CR34335", "Dmel-CG11352", "Dmel-CG17228", "Dmel-CG31795",
      "Dmel-CG32169", "Dmel-CG30425", "Dmel-CR34094", "Dmel-CG4899"),
    avail_sct
)

if (length(global_genes) > 0) {
    pdf("plots_sct/feature_plots/08A_global_regulated_FeaturePlots.pdf", width = 12, height = 10)
    for (g in global_genes) {
        print(
            FeaturePlot(Brain, features = g, reduction = "umap", split.by = "gender_stim",
                        cols = c("grey85", "purple"), ncol = 2, raster = TRUE)
        )
    }
    dev.off()
}

# --- 9B. Highlight Surface Glia / Paper Cluster 22 Across Sex & Treatment ---
glia_cl <- annot_table %>% filter(grepl("Surface glia", suggested_cell_type, ignore.case = TRUE)) %>% pull(cluster) %>% as.character()
target_c22 <- if (length(glia_cl) > 0) glia_cl[1] else if ("22" %in% levels(Brain$Celltype)) "22" else levels(Brain$Celltype)[1]

Idents(Brain) <- "Celltype"
p_hl <- DimPlot(
    Brain,
    reduction       = "umap",
    group.by        = "Celltype",
    split.by        = "gender_stim",
    cells.highlight = WhichCells(Brain, idents = target_c22),
    cols.highlight  = "purple",
    sizes.highlight = 0.25,
    ncol            = 2,
    raster          = TRUE
) + NoLegend() + ggtitle(paste0("Highlighted Surface Glia Cluster (C", target_c22, ") Across Sex & Treatment"))
ggsave(paste0("plots_sct/08B_highlight_cluster_C", target_c22, ".png"), p_hl, width = 11, height = 9, dpi = 300, bg = "white")

# --- 9C. Candidate Cocaine-Responsive Genes (Paper Section 10C) ---
candidate_genes <- match_genes(
    c("Dmel-CG3822", "Dmel-CR33925", "Dmel-CR31400", "Dmel-CG10693", "Dmel-CG2239",
      "Dmel-CG33527", "Dmel-CG18345", "Dmel-CG33517", "Dmel-CG6702", "Dmel-CG45477",
      "Dmel-CG14989", "Dmel-CG10804", "Dmel-CG4128", "Dmel-CG11387", "Dmel-CG34418",
      "Dmel-CG34387", "Dmel-CG31000", "Dmel-CG7503", "Dmel-CG32490", "Dmel-CG1130",
      "Dmel-CG4838", "Dmel-CG32169", "Dmel-CG16944", "Dmel-CG42338", "Dmel-CG13739",
      "Dmel-CG1429", "Dmel-CG7533", "Dmel-CG6575", "Dmel-CG9887"),
    avail_sct
)

if (length(candidate_genes) > 0) {
    pdf("plots_sct/feature_plots/08C_candidate_genes_FeaturePlots.pdf", width = 12, height = 10)
    for (g in candidate_genes) {
        print(
            FeaturePlot(Brain, features = g, reduction = "umap", split.by = "gender_stim",
                        cols = c("grey85", "firebrick"), ncol = 2, raster = TRUE)
        )
    }
    dev.off()
}

# --- 9D. Expression Heatmaps (Paper Section 10D) ---
heatmap_genes <- match_genes(
    c("Dmel-CR32665", "Dmel-CR34335", "Dmel-CR33925", "Dmel-CG31795", "Dmel-CR31400",
      "Dmel-CG14994", "Dmel-CG6058", "Dmel-CG42338", "Dmel-CG17228", "Dmel-CG31000",
      "Dmel-CG9887", "Dmel-CG5099", "Dmel-CR34094", "Dmel-CG30425", "Dmel-CG43395",
      "Dmel-CG31221", "Dmel-CG32169", "Dmel-CG4838", "Dmel-CG2239", "Dmel-CG10693",
      "Dmel-CG44011", "Dmel-CG4899", "Dmel-CG3139", "Dmel-CG17907", "Dmel-CG17716",
      "Dmel-CG12348", "Dmel-CG5744", "Dmel-CG32626", "Dmel-CG32538", "Dmel-CG14274",
      "Dmel-CG43795", "Dmel-CG32444", "Dmel-CG1634", "Dmel-CG3694", "Dmel-CG7607",
      "Dmel-CG2297", "Dmel-CG7811", "Dmel-CG3039", "Dmel-CG18389", "Dmel-CG10045",
      "Dmel-CG16936", "Dmel-CG6781", "Dmel-CG4784", "Dmel-CG33527", "Dmel-CG3578",
      "Dmel-CG18598", "Dmel-CG3504", "Dmel-CG4550", "Dmel-CG3966", "Dmel-CG5125",
      "Dmel-CG18345", "Dmel-CG3151", "Dmel-CG7220", "Dmel-CG7875", "Dmel-CG3822"),
    avail_sct
)

if (length(heatmap_genes) > 0) {
    Brain <- ensure_sct_residuals(Brain, heatmap_genes)

    # Broad heatmap across all cluster x treatment groups (downsampled to 120 cells/group for crispness)
    Idents(Brain) <- "celltype.stim"
    sub_hm <- subset(Brain, downsample = 120)

    p_hm_global <- DoHeatmap(
        sub_hm,
        features = heatmap_genes,
        group.by = "celltype.stim",
        slot     = "scale.data",
        angle    = 90,
        disp.max = 0.5
    ) + NoLegend() + scale_fill_gradientn(colors = c("darkorange", "black"))
    ggsave("plots_sct/08D_heatmap_global_55genes.png", p_hm_global, width = 19, height = 11, dpi = 300, bg = "white")

    # Focused Kenyon-cell heatmap (Paper C11 female cocaine vs. female sucrose)
    kc_cl <- annot_table %>% filter(grepl("Kenyon cells type 1", suggested_cell_type, ignore.case = TRUE)) %>% pull(cluster) %>% as.character()
    target_kc <- if (length(kc_cl) > 0) kc_cl[1] else if ("11" %in% levels(Brain$Celltype)) "11" else levels(Brain$Celltype)[1]

    kc_genes <- match_genes(c("Dmel-CR32665", "Dmel-CG2239", "Dmel-CG10693", "Dmel-CG44011"), avail_sct)
    Idents(Brain) <- "celltype.gender_stim"
    kc_cells <- WhichCells(Brain, idents = c(paste0(target_kc, "_female_cocaine"), paste0(target_kc, "_female_sucrose")))

    if (length(kc_genes) > 0 && length(kc_cells) > 5) {
        Brain <- ensure_sct_residuals(Brain, kc_genes)
        p_hm_kc <- DoHeatmap(
            Brain,
            features = kc_genes,
            cells    = kc_cells,
            slot     = "scale.data",
            angle    = 90,
            disp.max = 0.5
        ) + NoLegend() + scale_fill_gradientn(colors = c("darkorange", "black"))
        ggsave(paste0("plots_sct/08D_heatmap_Kenyon_C", target_kc, ".png"), p_hm_kc, width = 9, height = 5, dpi = 300, bg = "white")
    }
}
