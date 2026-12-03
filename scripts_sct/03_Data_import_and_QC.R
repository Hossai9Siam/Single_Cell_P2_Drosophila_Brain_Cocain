# SECTION 2: DATA IMPORT, METADATA TAGGING & PER-SAMPLE QC FILTERING ----

ckpt_01 <- "results_sct/01_merged_qc_filtered.rds"

if (!file.exists(ckpt_01)) {
    # Sample order matches author's SelectIntegrationFeatures() order (Male first, Female second)
    sample_map <- tibble::tribble(
        ~obj_name,           ~folder,                 ~project,          ~sex,     ~stim,     ~gender_stim,      ~sample_id,
        "Male_cocaine_R1",   "data/Male_Cocaine_1",   "Male_Cocaine",    "male",   "cocaine", "male_cocaine",    "male_cocaine_R1",
        "Male_cocaine_R2",   "data/Male_Cocaine_2",   "Male_Cocaine",    "male",   "cocaine", "male_cocaine",    "male_cocaine_R2",
        "Male_sucrose_R1",   "data/Male_Sucrose_1",   "Male_Sucrose",    "male",   "sucrose", "male_sucrose",    "male_sucrose_R1",
        "Male_sucrose_R2",   "data/Male_Sucrose_2",   "Male_Sucrose",    "male",   "sucrose", "male_sucrose",    "male_sucrose_R2",
        "Female_cocaine_R1", "data/Female_Cocaine_1", "Female_Cocaine",  "female", "cocaine", "female_cocaine",  "female_cocaine_R1",
        "Female_cocaine_R2", "data/Female_Cocaine_2", "Female_Cocaine",  "female", "cocaine", "female_cocaine",  "female_cocaine_R2",
        "Female_sucrose_R1", "data/Female_Sucrose_1", "Female_Sucrose",  "female", "sucrose", "female_sucrose",  "female_sucrose_R1",
        "Female_sucrose_R2", "data/Female_Sucrose_2", "Female_Sucrose",  "female", "sucrose", "female_sucrose",  "female_sucrose_R2"
    )

    stopifnot("Missing one or more sample folders under data/!" = all(dir.exists(sample_map$folder)))

    qc_list <- vector("list", nrow(sample_map))
    names(qc_list) <- sample_map$sample_id
    qc_stats <- vector("list", nrow(sample_map))

    for (i in seq_len(nrow(sample_map))) {
        row <- sample_map[i, ]
        message("[Section 2] Loading & QC-filtering [", i, "/8]: ", row$sample_id)

        # Read 10x matrix & drop ultra-rare genes in < 5 cells (exact paper setting)
        counts <- Read10X(data.dir = row$folder)
        obj <- CreateSeuratObject(counts = counts, project = row$project, min.cells = 5)

        # Exact metadata columns used in the paper's script
        obj$sex         <- row$sex
        obj$stim        <- row$stim
        obj$gender_stim <- row$gender_stim
        obj$sample_id   <- row$sample_id

        # Drosophila mitochondrial (^mt:) and ribosomal (^Rp[SL]) QC percentages
        obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt:")
        obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^Rp[SL]")

        n_pre <- ncol(obj)

        # Exact paper QC filter: remove sparse droplets (<=300) and multiplets (>=2500)
        obj <- subset(obj, subset = nFeature_RNA > 300 & nFeature_RNA < 2500)
        n_post <- ncol(obj)

        qc_stats[[i]] <- tibble(
            sample_id   = row$sample_id,
            cells_pre   = n_pre,
            cells_post  = n_post,
            median_feat = median(obj$nFeature_RNA),
            median_umi  = median(obj$nCount_RNA),
            median_mt   = round(median(obj$percent.mt), 2)
        )

        qc_list[[i]] <- obj
        rm(counts, obj)
        gc()
    }

    qc_df <- bind_rows(qc_stats)
    print(qc_df)
    write_csv(qc_df, "results_sct/01_qc_summary.csv")

    # Native Seurat v6 merge: combines into ONE Assay5 object while preserving
    # 8 separate per-sample layers inside Brain[["RNA"]]
    Brain <- merge(
        x            = qc_list[[1]],
        y            = qc_list[-1],
        add.cell.ids = names(qc_list),
        project      = "Drosophila_Cocaine"
    )
    rm(qc_list); gc()

    # Save post-QC violin plot across all 8 samples
    p_qc <- VlnPlot(
        Brain,
        features = c("nCount_RNA", "nFeature_RNA", "percent.mt", "percent.rb"),
        group.by = "sample_id",
        ncol     = 2,
        pt.size  = 0
    )
    ggsave("plots_sct/01_qc_post_filter.png", p_qc, width = 14, height = 9, dpi = 300, bg = "white")

    saveRDS(Brain, ckpt_01)
} else {
    message("[Section 2] Loading cached QC-filtered object: ", ckpt_01)
    Brain <- readRDS(ckpt_01)
}

message("Total QC-passing cells: ", ncol(Brain), " | RNA layers: ", length(Layers(Brain[["RNA"]], search = "counts")))
