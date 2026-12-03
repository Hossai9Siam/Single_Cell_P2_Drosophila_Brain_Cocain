# SECTION 6: MAST DIFFERENTIAL EXPRESSION (FEMALE, MALE & GLOBAL) + EXCEL ----

ckpt_05 <- "results_sct/de/05_MAST_DE_results.rds"

if (!file.exists(ckpt_05)) {
    # Mandatory Seurat v5/v6 step before DE on multi-model SCT objects:
    # recorrects counts across all 8 SCT models to a common minimum median UMI depth
    message("[Section 6] Running PrepSCTFindMarkers() on the 8-model SCT assay...")
    DefaultAssay(Brain) <- "SCT"
    Brain <- PrepSCTFindMarkers(Brain, verbose = FALSE)

    run_mast_de <- function(obj, ident_col, suffix_1, suffix_2, sheet_prefix) {
        Idents(obj) <- ident_col
        clusters <- levels(obj$Celltype)
        de_out <- list()

        for (cl in clusters) {
            id1 <- paste0(cl, "_", suffix_1)
            id2 <- paste0(cl, "_", suffix_2)
            n1 <- sum(Idents(obj) == id1)
            n2 <- sum(Idents(obj) == id2)

            if (n1 < 3 || n2 < 3) {
                message("  Skipping Cluster ", cl, " (insufficient cells: ", n1, " vs ", n2, ")")
                next
            }

            message("  MAST DE: ", id1, " (n=", n1, ") vs ", id2, " (n=", n2, ")")
            res <- FindMarkers(
                obj,
                ident.1       = id1,
                ident.2       = id2,
                test.use      = "MAST",
                assay         = "SCT",
                recorrect_umi = FALSE,
                verbose       = FALSE
            )
            res$avg_lnFC <- res$avg_log2FC * log(2)
            de_out[[paste0(sheet_prefix, "_C", cl)]] <- res
        }
        de_out
    }

    message("[Section 6A] Running Female Cocaine vs. Sucrose MAST DE...")
    Female_DE_list <- run_mast_de(Brain, "celltype.gender_stim", "female_cocaine", "female_sucrose", "Female")

    message("[Section 6B] Running Male Cocaine vs. Sucrose MAST DE...")
    Male_DE_list   <- run_mast_de(Brain, "celltype.gender_stim", "male_cocaine",   "male_sucrose",   "Male")

    message("[Section 6C] Running Global (Both Sexes) Cocaine vs. Sucrose MAST DE...")
    Global_DE_list <- run_mast_de(Brain, "celltype.stim",        "cocaine",        "sucrose",        "Global")

    # Export exact multi-sheet Excel workbooks matching the paper's GitHub repo
    write.xlsx(rownames(Brain[["RNA"]]), file = "results_sct/de/Gene_names.xlsx")
    write.xlsx(Female_DE_list, file = "results_sct/de/Brain_Cocaine_Female_DE.xlsx", rowNames = TRUE)
    write.xlsx(Male_DE_list,   file = "results_sct/de/Brain_Cocaine_Male_DE.xlsx",   rowNames = TRUE)
    write.xlsx(Global_DE_list, file = "results_sct/de/Brain_Cocaine_Global_DE.xlsx", rowNames = TRUE)

    de_bundle <- list(Female = Female_DE_list, Male = Male_DE_list, Global = Global_DE_list)
    saveRDS(de_bundle, ckpt_05)
} else {
    message("[Section 6] Loading cached MAST DE results: ", ckpt_05)
    de_bundle <- readRDS(ckpt_05)
    Female_DE_list <- de_bundle$Female
    Male_DE_list   <- de_bundle$Male
    Global_DE_list <- de_bundle$Global
}
