# SECTION 5: CLUSTER MARKERS (JOINED RNA ASSAY) & CELL TYPE ANNOTATION (FIG. 2) ----

ckpt_04 <- "results_sct/04_Brain_annotated.rds"

if (!file.exists(ckpt_04)) {
    # Switch to RNA assay, join the 8 per-sample layers (mandatory in Seurat v6), & LogNormalize
    message("[Section 5] Joining RNA layers, LogNormalizing, and finding cluster markers...")
    DefaultAssay(Brain) <- "RNA"
    Brain[["RNA"]] <- JoinLayers(Brain[["RNA"]])
    Brain <- NormalizeData(Brain, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)

    Idents(Brain) <- "Celltype"

    # Paper criteria: min.pct = 0.25, |lnFC| > 0.5, only.pos = TRUE, Bonferroni p_adj < 0.05
    # Convert Seurat v6 avg_log2FC -> avg_lnFC = avg_log2FC * log(2)
    markers_all <- FindAllMarkers(
        Brain,
        min.pct         = 0.25,
        logfc.threshold = 0.5,
        only.pos        = TRUE,
        verbose         = FALSE
    ) %>%
        mutate(avg_lnFC = avg_log2FC * log(2))

    markers_sig <- markers_all %>% filter(avg_lnFC > 0.5, p_val_adj < 0.05)

    markers_top3 <- markers_sig %>%
        group_by(cluster) %>%
        slice_max(order_by = avg_lnFC, n = 3, with_ties = FALSE) %>%
        ungroup()

    write_csv(markers_all,  "results_sct/04_markers_all.csv")
    write_csv(markers_top3, "results_sct/04_Brain_integrated_cluster_markers_top3.csv")

    # Auto-match your clusters against Baker et al. Fig. 2 / Supplemental Table S4
    paper_ref <- list(
        "Glutamatergic neurons type 1"         = c("VGlut", "VGlut1", "CG2269", "CG32017"),
        "GABAergic neurons type 1"             = c("Gad1", "CG14989", "CG32017"),
        "Neuropeptide/cholinergic neurons"     = c("spab", "jeb", "CG31221"),
        "Glutamatergic neurons type 2"         = c("VGlut", "VGlut1", "CG34355", "CG9650"),
        "Optic lobe type 1"                    = c("SoxN", "CG9650", "klg"),
        "Central brain A type 1"               = c("pros", "dati", "spab"),
        "Central brain A type 2"               = c("pros", "br", "beat-IIIc", "beat-IIIC"),
        "Olfactory projection neurons"         = c("sosie", "acj6", "nAChRalpha6"),
        "GABAergic neurons type 2"             = c("Gad1", "Lim3", "CG14989"),
        "Central brain B cholinergic neurons"  = c("mbl", "Imp", "CG31345"),
        "Kenyon cells type 1"                  = c("jdp", "Pka-R2", "Rgk1", "ey"),
        "GABAergic neurons type 3"             = c("ct", "Gad1", "CG14989"),
        "Glia type 1"                          = c("Obp44a", "CG8369", "CG15201", "repo"),
        "Optic lobe type 2"                    = c("pdm3", "vvl", "CG18598"),
        "Optic lobe and antennal lobe neurons" = c("CNMaR", "SoxN", "CG42750"),
        "Astrocytes"                           = c("Eaat1", "alrm", "CG2016", "CG15522"),
        "Optic lobe type 3"                    = c("DIP-theta", "aop", "CG42458"),
        "Glia type 2"                          = c("Gs2", "CG1552", "CG8369", "repo"),
        "Kenyon cells type 2"                  = c("Pka-R2", "crb", "Rgk1", "ey"),
        "Central brain type 2 glutamatergic"   = c("VGlut", "VGlut1", "mbl", "Proc"),
        "Surface glia and fat body"            = c("Cys", "SPARC", "CG3168", "Indy", "Mdr65"),
        "GABAergic and monoaminergic neurons"  = c("Nos", "Octbeta1R", "CG14989"),
        "Central brain type 2 monoaminergic"   = c("Vmat", "Hsp23", "CG4577"),
        "Mushroom body and ellipsoid body"     = c("Dh31", "Nep1", "CG14687"),
        "Dopaminergic neurons"                 = c("DAT", "Vmat", "ple"),
        "Photoreceptor cells"                  = c("Arr2", "Arr1", "ninaE"),
        "Glutamatergic neurons type 3"         = c("VGlut", "VGlut1", "Ca-alpha1T", "CG8034"),
        "Tachykinin/neuropeptidergic neurons"  = c("Tk", "Nplp1", "nAChRalpha6"),
        "Central brain GABAergic neurons"      = c("sNPF", "CG14989", "lncRNA:CR45223")
    )

    annot_table <- markers_sig %>%
        group_by(cluster) %>%
        slice_max(order_by = avg_lnFC, n = 10, with_ties = FALSE) %>%
        summarise(
            top3  = paste(head(gene, 3), collapse = "/"),
            genes = list(gene),
            .groups = "drop"
        ) %>%
        rowwise() %>%
        mutate(
            suggested_cell_type = {
                sc <- sapply(paper_ref, function(r) sum(genes %in% r))
                if (max(sc) == 0) "Unannotated" else names(which.max(sc))
            },
            matched_markers = {
                sc <- sapply(paper_ref, function(r) sum(genes %in% r))
                if (max(sc) == 0) "" else paste(intersect(genes, paper_ref[[which.max(sc)]]), collapse = ", ")
            }
        ) %>%
        ungroup() %>%
        dplyr::select(cluster, top3, suggested_cell_type, matched_markers)

    write_csv(annot_table, "results_sct/04_cluster_annotations_matched.csv")
    print(annot_table, n = 50)

    # Store dynamic top-3 gene labels (author's style) & suggested biological names in metadata
    top3_map <- setNames(annot_table$top3, as.character(annot_table$cluster))
    bio_map  <- setNames(annot_table$suggested_cell_type, as.character(annot_table$cluster))

    Brain$cluster_ids <- unname(top3_map[as.character(Brain$Celltype)])
    Brain$cell_type   <- unname(bio_map[as.character(Brain$Celltype)])

    # Figure 2 UMAPs (numbered, top-3 markers, and biological labels)
    p_fig2_num <- DimPlot(Brain, reduction = "umap", group.by = "Celltype", label = TRUE, repel = TRUE, raster = TRUE) +
        NoLegend() + ggtitle(paste0("Drosophila Brain Clusters (res = 0.8, n = ", length(levels(Brain$Celltype)), ")"))
    p_fig2_top3 <- DimPlot(Brain, reduction = "umap", group.by = "cluster_ids", label = TRUE, repel = TRUE, label.size = 2.4, raster = TRUE) +
        NoLegend() + ggtitle("Clusters Labeled by Top 3 Positive Marker Genes")
    p_fig2_bio <- DimPlot(Brain, reduction = "umap", group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 2.6, raster = TRUE) +
        NoLegend() + ggtitle("Clusters Annotated Against Paper Fig. 2 / Table S4")

    ggsave("plots_sct/04_Fig2_umap_numbered.png",   p_fig2_num,  width = 10, height = 8, dpi = 300, bg = "white")
    ggsave("plots_sct/04_Fig2_umap_top3.png",       p_fig2_top3, width = 12, height = 9, dpi = 300, bg = "white")
    ggsave("plots_sct/04_Fig2_umap_biological.png", p_fig2_bio,  width = 12, height = 9, dpi = 300, bg = "white")

    # Canonical Drosophila brain marker DotPlot check
    canonical <- match_genes(
        c("elav", "nSyb", "repo", "alrm", "Eaat1", "Indy", "Mdr65", "ey", "Pka-R2", "crb",
          "ple", "DAT", "Vmat", "VAChT", "ChAT", "Gad1", "VGAT", "VGlut", "Arr1", "Arr2", "ninaE", "Tk", "sNPF"),
        rownames(Brain[["RNA"]])
    )
    p_dot <- DotPlot(Brain, features = canonical) + RotatedAxis()
    ggsave("plots_sct/04_canonical_markers_dotplot.png", p_dot, width = 13, height = 9, dpi = 300, bg = "white")

    saveRDS(Brain, ckpt_04)
} else {
    message("[Section 5] Loading cached annotated object: ", ckpt_04)
    Brain <- readRDS(ckpt_04)
}

annot_table <- read_csv("results_sct/04_cluster_annotations_matched.csv", show_col_types = FALSE)
