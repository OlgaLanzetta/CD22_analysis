CD22_analysis
1. Overview and Repository Contents

Repository for preprocessing and integrating single-cell RNA-seq and TCR-seq data from WT samples (WT_1, WT_2).

    scripts/preprocessing_tcr_wt_github.R: main script for preprocessing, TCR clonotype integration, and batch integration up to the final Seurat object.

    renv.lock: lock file recording R package versions in the reference environment.

    sessionInfo.txt: record of packages and versions loaded in the reference session.

    Plots/ and tables/ (created at runtime): output directories for plots and tables.

2. Reference and DOI

Reference publication: [https://doi.org/10.1084/jem.20252528](https://doi.org/10.1084/jem.20252528).


3. Preprocessing and Integration Script

The pipeline is in scripts/preprocessing_tcr_wt_github.R and prompts for the working directory path and the CellRanger output base directory path via readline(). It covers:

    Reading expression matrices (Read10X_h5) and VDJ annotations (filtered_contig_annotations.csv).

    Quality control, cell cycle scoring, doublet removal with scDblFinder, and mitochondrial gene filtering.

    TCR clonotype processing and integration with scRepertoire (combineTCR and combineExpression with cloneCall = "gene+nt").

    Normalization, PCA, batch integration with Harmony (IntegrateLayers), clustering, and UMAP up to saving the integrated object.

4. Processed .rds Objects and Zenodo

Processed .rds files (such as so_list.rds and seurat.integrated_processed_harmony_final.rds) are archived on Zenodo: [https://doi.org/10.5281/zenodo.25133594](https://doi.org/10.5281/zenodo.25133594).

After downloading the .rds files locally into your working directory, load them in R with readRDS().

5. Reproducibility, renv.lock, and Cross-Environment Variability

renv.lock records R package versions from the reference environment. Even when restoring from the lock file, numerical values, clusters, and UMAP coordinates can still vary due to:

    Differences across R versions and subversions, Bioconductor versions, or packages compiled or resolved differently across environments.

    Differences in C/C++ compilers and underlying C/C++ libraries (such as linear algebra, BLAS/LAPACK, compiler flags, or C++ routines in Seurat, Harmony, and scDblFinder), where minor floating-point differences can affect tie-breaking, neighbor graphs, clustering, or UMAP layout.

    Differences in CPU architecture, thread count, or parallel execution, and random seeds.
