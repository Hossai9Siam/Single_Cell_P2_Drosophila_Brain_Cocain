# SECTION 10: GO & REACTOME PATHWAY ENRICHMENT (org.Dm.eg.db) ----

message("[Section 10] Running Drosophila GO BP & Reactome enrichment...")

# Automatically analyze top 5 responsive clusters + Kenyon cells + Optic/antennal lobe
top_resp_cl <- sex_overlap_df %>% arrange(desc(male_total + female_total)) %>% pull(cluster)
optic_cl    <- annot_table %>% filter(grepl("Optic lobe and antennal", suggested_cell_type, ignore.case = TRUE)) %>% pull(cluster) %>% as.character()
kc2_cl      <- annot_table %>% filter(grepl("Kenyon cells", suggested_cell_type, ignore.case = TRUE)) %>% pull(cluster) %>% as.character()
enrich_targets <- unique(c(head(top_resp_cl, 5), optic_cl, kc2_cl))

run_dm_enrichment <- function(gene_symbols, tag) {
    if (length(gene_symbols) < 10) return(invisible(NULL))
    mapped <- tryCatch(
        bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Dm.eg.db),
        error = function(e) NULL
    )
    if (is.null(mapped) || nrow(mapped) < 5) return(invisible(NULL))

    ego <- enrichGO(
        gene          = mapped$ENTREZID,
        OrgDb         = org.Dm.eg.db,
        ont           = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff  = 0.05,
        readable      = TRUE
    )
    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
        write_csv(as.data.frame(ego), file.path("results_sct/enrichment", paste0("GO_BP_", tag, ".csv")))
        p_go <- dotplot(ego, showCategory = 15) + ggtitle(paste("GO BP:", tag))
        ggsave(file.path("results_sct/enrichment", paste0("GO_BP_", tag, ".png")), p_go, width = 9, height = 6, dpi = 300, bg = "white")
    }

    ereact <- enrichPathway(
        gene          = mapped$ENTREZID,
        organism      = "fly",
        pAdjustMethod = "BH",
        pvalueCutoff  = 0.05,
        readable      = TRUE
    )
    if (!is.null(ereact) && nrow(as.data.frame(ereact)) > 0) {
        write_csv(as.data.frame(ereact), file.path("results_sct/enrichment", paste0("Reactome_", tag, ".csv")))
    }
}

for (cl in enrich_targets) {
    f_df <- Female_DE_list[[paste0("Female_C", cl)]]
    m_df <- Male_DE_list[[paste0("Male_C", cl)]]
    if (!is.null(f_df)) run_dm_enrichment(rownames(f_df)[f_df$p_val_adj <= 0.05], paste0("Female_C", cl))
    if (!is.null(m_df)) run_dm_enrichment(rownames(m_df)[m_df$p_val_adj <= 0.05], paste0("Male_C", cl))
}
