# SECTION 8: GLOBAL RANK-ORDER CONSENSUS (TopKLists — SUPP. FIG. S2) ----

message("[Section 8] Building Global rank-order tables & running TopKLists (Borda, MC, CEMC)...")

# Automatically constructs Brain_Cocaine_Global_rank_order.xlsx from Global_DE_list
build_rank_table <- function(de_list, direction = c("up", "down"), min_genes = 20, max_rows = 200) {
    direction <- match.arg(direction)
    cols <- lapply(de_list, function(df) {
        sub_df <- if (direction == "up") {
            df[df$avg_lnFC > 0, , drop = FALSE] %>% arrange(desc(avg_lnFC))
        } else {
            df[df$avg_lnFC < 0, , drop = FALSE] %>% arrange(avg_lnFC)
        }
        rownames(sub_df)
    })
    cols <- cols[sapply(cols, length) >= min_genes]
    if (length(cols) < 2) return(NULL)
    n_keep <- min(max_rows, min(sapply(cols, length)))
    as.data.frame(lapply(cols, function(v) v[seq_len(n_keep)]), stringsAsFactors = FALSE)
}

run_topk <- function(rank_df, label, fallback_k) {
    if (is.null(rank_df) || ncol(rank_df) < 2) {
        message("  Skipping TopKLists for ", label, " (insufficient ranked columns).")
        return(NULL)
    }

    topk_res <- j0.multi(rank_df, d = 6, v = 5)
    k_val <- topk_res$maxK
    if (is.null(k_val) || is.na(k_val) || k_val < 5) {
        k_val <- min(fallback_k, nrow(rank_df))
        message("  [", label, "] Using fallback k = ", k_val)
    } else {
        message("  [", label, "] j0.multi estimated maxK = ", k_val)
    }

    gene_lists <- lapply(seq_len(ncol(rank_df)), function(j) as.character(rank_df[seq_len(k_val), j]))
    common_space <- unique(unlist(gene_lists))
    space_list <- replicate(length(gene_lists), common_space, simplify = FALSE)

    out_Borda <- Borda(gene_lists, space_list)
    out_MC    <- MC(gene_lists, space_list)
    out_CEMC  <- CEMC(gene_lists, space_list, N = 2000)

    # Fixed the author's original trailing-comma typo: TopK[, 4]
    agg_list <- list(
        ARM  = out_Borda$TopK[, 1],
        MED  = out_Borda$TopK[, 2],
        GEO  = out_Borda$TopK[, 3],
        L2N  = out_Borda$TopK[, 4],
        MC1  = out_MC$MC1.TopK,
        MC2  = out_MC$MC2.TopK,
        MC3  = out_MC$MC3.TopK,
        CEMC = out_CEMC$TopK
    )

    png(file.path("plots_sct", paste0("07_Kendall_plot_", label, ".png")), width = 9, height = 6, units = "in", res = 300)
    Kendall.plot(gene_lists, agg_list, space_list, algorithm = names(agg_list))
    dev.off()

    max_len <- max(sapply(agg_list, length))
    agg_df <- as.data.frame(lapply(agg_list, function(v) c(v, rep(NA, max_len - length(v)))))
    write_csv(agg_df, file.path("results_sct/de", paste0("07_TopK_consensus_", label, ".csv")))
    agg_df
}

upreg_rank_df   <- build_rank_table(Global_DE_list, "up",   min_genes = 20, max_rows = 200)
downreg_rank_df <- build_rank_table(Global_DE_list, "down", min_genes = 15, max_rows = 200)

write.xlsx(
    list(Upreg_rankorder = upreg_rank_df, Downreg_rankorder = downreg_rank_df),
    file = "results_sct/de/Brain_Cocaine_Global_rank_order.xlsx"
)

upreg_consensus   <- run_topk(upreg_rank_df,   "upreg",   fallback_k = 50)
downreg_consensus <- run_topk(downreg_rank_df, "downreg", fallback_k = 20)
