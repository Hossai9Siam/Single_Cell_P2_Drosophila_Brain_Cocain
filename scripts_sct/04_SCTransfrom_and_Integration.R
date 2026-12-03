# SECTION 3: LAYER-WISE SCTRANSFORM & NATIVE SEURAT v6 CCA INTEGRATION ----
#CCA: Identifies students with similar academic profiles across universities.
#Anchors: The matched students.
#Integration: Uses those matches to align the datasets into a common representation.

ckpt_02 <- "results_sct/02_Brain_integrated_cca.rds"

if (!file.exists(ckpt_02)) {
    # 1. Per-layer SCTransform across all 8 RNA layers automatically
    #    - variable.features.n = 1500 matches the paper's 1,500 anchor features
    #    - return.only.var.genes = FALSE retains Pearson residuals for ALL genes
    #      (128 GB RAM handles this cleanly; needed for Section 10-11 heatmaps & networks)
    message("[Section 3] Running per-layer SCTransform across all 8 samples...")
    Brain <- SCTransform(
        Brain,
        vst.flavor            = "v2",
        vars.to.regress       = "percent.mt",
        variable.features.n   = 1500,
        return.only.var.genes = FALSE,
        verbose               = FALSE
    )

    # 2. PCA & Unintegrated UMAP (baseline check before CCA integration)
    message("[Section 3] Running PCA & unintegrated baseline UMAP...")
    Brain <- RunPCA(Brain, npcs = 50, verbose = FALSE)
    Brain <- RunUMAP(
        Brain,
        reduction      = "pca",
        dims           = 1:10,
        reduction.name = "umap.unintegrated",
        verbose        = FALSE
    )

    # 3. Native Seurat v6 Layer Integration using full CCA on SCT models
    #    (Exact mathematical counterpart to the paper's SCT + CCA integration; ~15-45 min CPU)
    message("[Section 3] Running Seurat v6 IntegrateLayers(CCAIntegration, SCT)...")
    Brain <- IntegrateLayers(
        object               = Brain,
        method               = CCAIntegration,
        normalization.method = "SCT",
        orig.reduction       = "pca",
        new.reduction        = "integrated.cca",
        verbose              = FALSE
    )

    saveRDS(Brain, ckpt_02)
} else {
    message("[Section 3] Loading cached CCA-integrated object: ", ckpt_02)
    Brain <- readRDS(ckpt_02)
}


