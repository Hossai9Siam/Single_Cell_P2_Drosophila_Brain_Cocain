# SECTION 7: SEXUAL DIMORPHISM SUMMARY & AREA-WEIGHTED VENN DIAGRAMS (FIG. 3) ----

message("[Section 7] Summarizing Male vs. Female DEGs & generating Venn diagrams...")

clusters_all <- levels(Brain$Celltype)

sex_overlap_df <- map_dfr(clusters_all, function(cl) {
    f_df <- Female_DE_list[[paste0("Female_C", cl)]]
    m_df <- Male_DE_list[[paste0("Male_C", cl)]]

    f_sig <- if (!is.null(f_df)) rownames(f_df)[f_df$p_val_adj <= 0.05] else character(0)
    m_sig <- if (!is.null(m_df)) rownames(m_df)[m_df$p_val_adj <= 0.05] else character(0)

    f_str <- if (!is.null(f_df)) rownames(f_df)[f_df$p_val_adj <= 0.05 & abs(f_df$avg_lnFC) > 1.0] else character(0)
    m_str <- if (!is.null(m_df)) rownames(m_df)[m_df$p_val_adj <= 0.05 & abs(m_df$avg_lnFC) > 1.0] else character(0)

    tibble(
        cluster              = cl,
        female_only          = length(setdiff(f_sig, m_sig)),
        male_only            = length(setdiff(m_sig, f_sig)),
        shared               = length(intersect(f_sig, m_sig)),
        female_total         = length(f_sig),
        male_total           = length(m_sig),
        female_stringent_ln1 = length(f_str),
        male_stringent_ln1   = length(m_str)
    )
}) %>%
    left_join(
        annot_table %>% mutate(cluster = as.character(cluster)) %>% select(cluster, suggested_cell_type),
        by = "cluster"
    )

write_csv(sex_overlap_df, "results_sct/de/06_sexual_dimorphism_summary.csv")
print(sex_overlap_df %>% arrange(desc(male_total + female_total)), n = 45)

# Fig. 3 bar plot: Male vs. Female DEG counts across every cluster
p_sex_bar <- sex_overlap_df %>%
    mutate(cluster = factor(cluster, levels = clusters_all)) %>%
    select(cluster, Female = female_total, Male = male_total) %>%
    pivot_longer(-cluster, names_to = "Sex", values_to = "DEGs") %>%
    ggplot(aes(x = cluster, y = DEGs, fill = Sex)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = c("Female" = "#E64B35", "Male" = "#4DBBD5")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) +
    labs(
        title    = "Sexually Dimorphic Cocaine Response Across All Clusters",
        subtitle = "Bonferroni p_val_adj <= 0.05 (MAST on Seurat v6 SCT assay)",
        x = "Cluster", y = "Number of Significant DEGs"
    )
ggsave("plots_sct/06_Fig3_sex_dimorphism_bar.png", p_sex_bar, width = 14, height = 5.5, dpi = 300, bg = "white")

# Area-proportional circular Venn diagrams (eulerr replaces archived Vennerable)
# Generates Cluster 0 (paper example) + top 8 most responsive clusters
venn_targets <- unique(c("0", head(sex_overlap_df %>% arrange(desc(male_total + female_total)) %>% pull(cluster), 8)))

for (cl in venn_targets) {
    row <- sex_overlap_df %>% filter(cluster == cl)
    if (nrow(row) == 0 || (row$female_only + row$male_only + row$shared) == 0) next

    fit <- euler(c(
        "Female"      = row$female_only,
        "Male"        = row$male_only,
        "Female&Male" = row$shared
    ))
    png(file.path("plots_sct/venn", paste0("Venn_Cluster_", cl, ".png")), width = 6, height = 5, units = "in", res = 300)
    print(plot(
        fit,
        quantities = TRUE,
        fills      = list(fill = c("#E64B35", "#4DBBD5"), alpha = 0.6),
        main       = paste0("Cluster ", cl, ": ", row$suggested_cell_type)
    ))
    dev.off()
}
