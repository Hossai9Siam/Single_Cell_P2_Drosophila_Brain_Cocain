# The *Drosophila* Brain on Cocaine at Single-Cell Resolution (Dual-Pipeline Seurat v6 Reproduction)

Reproducible single-cell RNA-seq (scRNA-seq) analysis of adult *Drosophila melanogaster* brains exposed to cocaine versus sucrose, reproducing **Baker et al. (2021), *Genome Research*** using **Seurat v6** in R.

This repository intentionally implements and compares **two complete workflows** on the same 8-sample dataset (`GSE152495`):
1. **Workflow 1 (Instructor-Guided Modern Pipeline):** Fast `LogNormalize` + `RPCAIntegration` workflow (`scipts/`, `plots/`, `results/`).
2. **Workflow 2 (Full Paper Reproduction in Seurat v6):** Original study's `SCTransform` + full `CCAIntegration` + `MAST` differential expression + `TopKLists` rank-order consensus + GO/Reactome enrichment + coexpression network analysis (`scripts_sct/`, `plots_sct/`, `results_sct/`).

---

## Study Overview & Experimental Design

* **Reference Paper:** Baker BM, Mokashi SS, Shankar V, Hatfield JS, Hannah RC, Mackay TFC, Anholt RRH. *The Drosophila brain on cocaine at single-cell resolution.* **Genome Research** (2021).
* **Public Dataset:** [NCBI GEO — GSE152495](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152495) (10x Genomics Chromium).
* **Experimental Design (8 Libraries):**
  * **Sex:** Female vs. Male
  * **Treatment:** Cocaine vs. Sucrose (control)
  * **Biological Replicates:** 2 independent replicates per sex × treatment group (`R1`, `R2`)

| Sample ID | Sex | Treatment | Replicate |
| :--- | :--- | :--- | :--- |
| `Female_Sucrose_1` / `_2` | Female | Sucrose | R1, R2 |
| `Male_Sucrose_1` / `_2` | Male | Sucrose | R1, R2 |
| `Female_Cocaine_1` / `_2` | Female | Cocaine | R1, R2 |
| `Male_Cocaine_1` / `_2` | Male | Cocaine | R1, R2 |

---

## Comparison of the Two Workflows

Running both pipelines side by side highlights how normalization, integration method, and PC selection influence cluster granularity while preserving core brain cell populations.

| Pipeline Stage | Workflow 1: Instructor-Guided (`scipts/`) | Workflow 2: Paper Reproduction (`scripts_sct/`) |
| :--- | :--- | :--- |
| **Seurat Engine** | Seurat v6 (`Assay5` layered workflow) | Seurat v6 (`Assay5` layered workflow, updated from paper's Seurat v3 code) |
| **QC Metrics & Filtering** | `percent_mito` (`^mt:`), `percent_ribo` (`^Rp[SL]`), `300 <= nFeature_RNA <= 2500` | `min.cells = 5`, `percent.mt` (`^mt:`), `300 < nFeature_RNA < 2500` |
| **Normalization** | `LogNormalize` (`scale.factor = 10000`) + 2,000 HVGs | Per-layer `SCTransform` (`vst.flavor = "v2"`, regressing `percent.mt`, `return.only.var.genes = FALSE`) |
| **Integration** | `IntegrateLayers(method = RPCAIntegration)` (2,000 features) | `IntegrateLayers(method = CCAIntegration, normalization.method = "SCT")` (1,500 features) |
| **Dimensionality & Clustering** | 25 PCs (`dims = 1:25`), `res = 0.1–0.8` + `clustree` | 10 PCs (`dims = 1:10`), `res = 0.4–2.0` + `clustree`, locked at `res = 0.8` |
| **Cluster Markers & Annotation** | Joined `RNA` assay, `FindAllMarkers`, `avg_lnFC` conversion, canonical marker `DotPlot` | Joined `RNA` assay, `FindAllMarkers` (`min.pct = 0.25`, `lnFC > 0.5`), top-3 gene labels + Table S4 auto-matching |
| **Differential Expression** | — | `PrepSCTFindMarkers()` + within-cluster `MAST` DE (Female, Male, and Global Cocaine vs. Sucrose) |
| **Downstream Analyses** | Cell-type annotation & visualization | Sexual dimorphism Venn diagrams (`eulerr`), global rank aggregation (`TopKLists`), GO/Reactome enrichment (`clusterProfiler`, `ReactomePA`, `org.Dm.eg.db`), `FeaturePlot`s, `DoHeatmap`s, and coexpression network matrices (`igraph`/`ggraph` & Cytoscape) |

---

## Repository Structure

```text
Single_Cell_P2_Drosophila_Brain_Cocain/
├── data/                         # Sample metadata (sample_info.csv); raw 10x matrices gitignored (>100 MB)
├── scipts/                       # Workflow 1: Instructor-guided LogNormalize + RPCA scripts
├── plots/                        # Workflow 1: QC, UMAP, clustree, and annotation plots
├── results/                      # Workflow 1: Marker tables & summaries (.rds checkpoints gitignored)
├── scripts_sct/                  # Workflow 2: Full paper reproduction scripts in Seurat v6
├── plots_sct/                    # Workflow 2: Integration, Fig. 2 UMAPs, Fig. 3 DE/Venns, TopKLists, Heatmaps, Networks
├── results_sct/                  # Workflow 2: Marker CSVs, MAST Excel workbooks, GO/Reactome tables, Cytoscape exports
├── .gitignore                    # Excludes raw 10x data/ subfolders and large *.rds checkpoints
├── LICENSE                       # MIT License
└── Single_Cell_P2_Drosophila_Brain_Cocain.Rproj
```

---

## Key Results Preview (Workflow 2 — Seurat v6 Paper Reproduction)

### 1. Batch Correction Across All 8 Libraries (SCT + Full CCA)
![Before vs After Integration](plots_sct/03_before_vs_after_integration.png)

### 2. Brain Cell-Type Atlas (Resolution 0.8 — Fig. 2 Reproduction)
![Annotated Brain UMAP](plots_sct/04_Fig2_umap_biological.png)

### 3. Sexually Dimorphic Response to Cocaine (MAST DE — Fig. 3 Reproduction)
![Sexual Dimorphism Bar Plot](plots_sct/06_Fig3_sex_dimorphism_bar.png)

### 4. Global Rank-Order Consensus Across Clusters (`TopKLists` — Supp. Fig. S2)
![TopKLists Upregulated Kendall Plot](plots_sct/07_Kendall_plot_upreg.png)

> Additional figures—including per-cluster area-proportional Venn diagrams (`plots_sct/venn/`), split-condition `FeaturePlot` PDFs (`plots_sct/feature_plots/`), expression heatmaps, pathway dotplots, and coexpression networks—are available inside `plots_sct/` and `results_sct/`.

---

## How to Reproduce This Analysis

### 1. Download Raw Data
Raw 10x Genomics Cell Ranger count matrices are excluded from GitHub due to file size limits. Download all 8 libraries from [GEO GSE152495](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152495) and place each sample's `barcodes.tsv.gz`, `features.tsv.gz`, and `matrix.mtx.gz` inside `data/` matching the folder names in `data/sample_info.csv`.

### 2. Software & Environment
* **R:** `4.4.3` | **Core Toolkit:** `Seurat` v6 (`setThreads()` C++ multithreading enabled)
* **Hardware Used:** Windows workstation, 128 GB RAM, 10 TB storage (required for full `SCTransform(return.only.var.genes = FALSE)` + full CCA integration; on 16–32 GB RAM machines, switch `CCAIntegration` to `RPCAIntegration` and `return.only.var.genes = TRUE`).

```r
# Install CRAN dependencies
install.packages(c(
  "Seurat", "tidyverse", "patchwork", "cowplot", "clustree",
  "openxlsx", "readxl", "TopKLists", "eulerr", "ggrepel",
  "igraph", "ggraph", "tidygraph"
))

# Install Bioconductor dependencies
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("glmGamPoi", "MAST", "clusterProfiler", "ReactomePA", "org.Dm.eg.db"))
```

### 3. Run the Scripts
Open `Single_Cell_P2_Drosophila_Brain_Cocain.Rproj` in RStudio and run scripts sequentially:
* **Workflow 1:** Run scripts in `scipts/` in numerical order.
* **Workflow 2:** Run scripts in `scripts_sct/` in numerical order (heavy stages automatically cache `.rds` checkpoints in `results_sct/`).

---

## Key Technical Notes (Seurat v3 → Seurat v6 Migration)

Adapting the authors' original 2020 Seurat v3 code to Seurat v6 required several methodological updates while preserving the original biological parameters:
* Replaced legacy multi-object anchor chaining with `Assay5` layer-based `IntegrateLayers(method = CCAIntegration, normalization.method = "SCT")`.
* Added `JoinLayers()` before `RNA` marker discovery and `PrepSCTFindMarkers()` prior to multi-model `SCT` `MAST` testing.
* Converted Seurat v6 `avg_log2FC` to natural log (`avg_lnFC = avg_log2FC * log(2)`) so the paper's original cutoffs (`|lnFC| > 0.5` for markers, `|lnFC| > 1.0` for stringent DE) remain exact.
* Resolved `AnnotationDbi::select()` masking conflicts from `org.Dm.eg.db` and automated `CG`/`CR` annotation ID translation to official FlyBase gene symbols.

---

## License & Author

* **Author:** Hossain Siam ([GitHub: @Hossai9Siam](https://github.com/Hossai9Siam))
* **License:** This project is licensed under the [MIT License](LICENSE).
