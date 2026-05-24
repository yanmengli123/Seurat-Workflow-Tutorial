# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Single-cell RNA sequencing (scRNA-seq) analysis pipeline in R. Educational project for learning standard scRNA-seq workflows, created by Bilibili user "Broca区想发言" (GitHub: A-Ben-Mao). Documentation and comments are in Chinese.

## How to Run

Scripts are run interactively in RStudio, not automated. Open scripts sequentially in `R_code/` starting from `0.Sort_10X.R` through `8.2 CellChat_Group.R`. Each script requires manually setting `setwd()` and updating file paths. Intermediate Seurat objects are saved as `.rds` files between steps.

**Optional scripts** (can be skipped):
- `2.Data_Doublet_ Optional.R` - doublet removal
- `3.Data_CellCycle_Optional.R` - cell cycle regression

**Alternative approaches** (choose one per pair):
- QC: `2.Data_QC.R` (absolute thresholds) vs `2.Data_QC_pct.R` (percentage-based)
- Dimensionality reduction: `4.Dimensionality_Reduction.R` (standard) vs `4.Dimensionality_Reduction_harmony.R` (batch correction)
- Annotation: `5.Annotation_Auto.R` (SingleR) vs `5.Annotation_Manual.R` (marker genes)

## Architecture

Linear pipeline where each script reads a `.rds` Seurat object from the previous step:

1. `0.Sort_10X.R` - Organize raw 10X Genomics files
2. `1.Data_Reading_multiple.R` - Read data (10X, H5, TXT/CSV, TSV, RDS formats), merge samples
3. `2.Data_QC*.R` - Filter low-quality cells (nFeature 200-10000, percent.mt < 10%)
4. `3.Data_Normalize.R` - LogNormalize or SCTransform (do not mix both on same object)
5. `4.Dimensionality_Reduction*.R` - PCA, clustering (clustree for resolution), UMAP/t-SNE
6. `5.Annotation_*.R` - Cell type annotation (SingleR automatic or manual marker-based)
7. `6.1/6.2 scRNA_DEG_*.r` - Differential expression (Wilcoxon, volcano plots)
8. `7.DEG_GO_KEGG.R` - GO/KEGG pathway enrichment
9. `8.1/8.2 CellChat_*.r` - Cell-cell communication analysis

## Key Dependencies

| Category | Packages |
|----------|----------|
| Core | `Seurat`, `sctransform` |
| Data | `data.table`, `dplyr`, `tidyr`, `Matrix` |
| Viz | `ggplot2`, `patchwork`, `clustree`, `ggpubr`, `ggrepel`, `scRNAtoolVis` |
| Batch correction | `harmony` |
| Annotation | `SingleR`, `celldex` |
| Communication | `CellChat`, `NMF` |
| Enrichment | `clusterProfiler`, `org.Hs.eg.db` (human) / `org.Mm.eg.db` (mouse), `enrichplot` |

## Reference Data

SingleR reference datasets are not included in the repo. See `reference_data/SingleR_ref` for Baidu Cloud download link. Sample data is brain tissue scRNA-seq from GEO (GSE302285, GSE291575, GSE153935, GSE165722).
