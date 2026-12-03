# SECTION 11: EXPORT SCT SCALED MATRICES FOR COEXPRESSION NETWORKS (FIGS. 4–6) ----

message("[Section 11] Exporting SCT scale.data matrices for RMT / Cytoscape networks...")

# 1. Automated barcode-prefix -> sample_id lookup table (replaces author's manual _# mapping)
barcode_map <- tibble(
    barcode_prefix = sub("_[^_]+$", "", colnames(Brain)),
    sample_id      = Brain$sample_id,
    gender_stim    = Brain$gender_stim
) %>%
    distinct() %>%
    arrange(sample_id)

print(barcode_map)
write_csv(barcode_map, "results_sct/networks/00_barcode_to_sample_map.csv")

# 2. Export helper using Seurat v6 layer = "scale.data" syntax
export_network_matrix <- function(obj, cluster_id, de_df, tag, cond_filter = NULL) {
    if (is.null(de_df)) return(invisible(NULL))
    sig_genes <- rownames(de_df)[de_df$p_val_adj <= 0.05]
    if (length(sig_genes) < 2) {
        message("  Skipping ", tag, " (< 2 significant DEGs).")
        return(invisible(NULL))
    }

    obj <- ensure_sct_residuals(obj, sig_genes)
    Idents(obj) <- "Celltype"
    cells_use <- WhichCells(obj, idents = as.character(cluster_id))

    if (!is.null(cond_filter)) {
        cells_use <- cells_use[obj$gender_stim[cells_use] %in% cond_filter]
    }
    if (length(cells_use) < 5) return(invisible(NULL))

    mat <- FetchData(
        obj,
        vars  = intersect(sig_genes, rownames(obj[["SCT"]])),
        cells = cells_use,
        layer = "scale.data"
    )

    write.xlsx(mat, file = file.path("results_sct/networks", paste0(tag, "_scale_data.xlsx")), rowNames = TRUE)
    write.csv(mat,  file = file.path("results_sct/networks", paste0(tag, "_scale_data.csv")),  row.names = TRUE)
    message("  Exported ", tag, ": ", nrow(mat), " cells x ", ncol(mat), " genes")
}

target_c16 <- if (length(optic_cl) > 0) optic_cl[1] else if ("16" %in% levels(Brain$Celltype)) "16" else top_resp_cl[1]

# Full-cluster exports (matching author's C22_scale_data.xlsx & C16_scale_data.xlsx)
export_network_matrix(Brain, target_c22, Female_DE_list[[paste0("Female_C", target_c22)]], paste0("C", target_c22, "_SurfaceGlia_female_all"))
export_network_matrix(Brain, target_c22, Male_DE_list[[paste0("Male_C", target_c22)]],     paste0("C", target_c22, "_SurfaceGlia_male_all"))
export_network_matrix(Brain, target_c16, Male_DE_list[[paste0("Male_C", target_c16)]],     paste0("C", target_c16, "_OpticAntennal_male_all"))

# Condition-specific splits (automates author's final barcode-parsing note)
export_network_matrix(Brain, target_c22, Male_DE_list[[paste0("Male_C", target_c22)]], paste0("C", target_c22, "_SurfaceGlia_male_cocaine"),   cond_filter = "male_cocaine")
export_network_matrix(Brain, target_c22, Male_DE_list[[paste0("Male_C", target_c22)]], paste0("C", target_c22, "_SurfaceGlia_male_sucrose"),   cond_filter = "male_sucrose")
export_network_matrix(Brain, target_c16, Male_DE_list[[paste0("Male_C", target_c16)]], paste0("C", target_c16, "_OpticAntennal_male_cocaine"), cond_filter = "male_cocaine")
export_network_matrix(Brain, target_c16, Male_DE_list[[paste0("Male_C", target_c16)]], paste0("C", target_c16, "_OpticAntennal_male_sucrose"), cond_filter = "male_sucrose")

# Save final session info for reproducibility
writeLines(capture.output(sessionInfo()), "results_sct/11_session_info.txt")
message("=== FULL SEURAT v6 PAPER REPRODUCTION COMPLETE ===")
