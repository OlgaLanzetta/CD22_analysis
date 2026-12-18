library(Seurat)
library(scDblFinder)
library(ggplot2)
library(scRepertoire)

work_dir <- readline(prompt = "Enter working directory path: ")
data_base_dir <- readline(prompt = "Enter CellRanger outs base directory path: ")

setwd(work_dir)

if (!dir.exists("Plots")) dir.create("Plots")
sample_list <- c("WT_1", "WT_2")
so_list <- list()
tcr_list <- list()

for (isample in sample_list) {
  set.seed(123)
  print("----------------------------------")
  print(paste0(isample, " Start Reading!"))

  myfile <- file.path(data_base_dir, "per_sample_outs", isample, "count", "sample_filtered_feature_bc_matrix.h5")
  h5_obj <- Read10X_h5(filename = myfile, use.names = TRUE, unique.features = TRUE)

  Seurat_obj <- CreateSeuratObject(
    counts = h5_obj$`Gene Expression`,
    project = isample,
    min.cells = 0,
    min.features = 200
  )

  clean_barcodes <- gsub("-1$", "", colnames(Seurat_obj))
  Seurat_obj <- RenameCells(object = Seurat_obj, new.names = clean_barcodes)

  vdj_path <- file.path(data_base_dir, "per_sample_outs", isample, "vdj_t", "filtered_contig_annotations.csv")
  if (file.exists(vdj_path)) {
    tcr_data <- read.csv(vdj_path)
    tcr_list[[isample]] <- tcr_data
  }

  Seurat_obj <- RenameCells(object = Seurat_obj, add.cell.id = isample)
  Seurat_obj[["percent.mt"]] <- PercentageFeatureSet(Seurat_obj, pattern = "^mt-", assay = "RNA")

  pdf(file.path("Plots", paste0(isample, "_QC_VlnPlot_wt.pdf")), width = 10, height = 7)
  print(VlnPlot(Seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  dev.off()

  Seurat_obj <- subset(
    Seurat_obj,
    subset = nCount_RNA > 500 & nCount_RNA < 20000 &
      nFeature_RNA > 500 & nFeature_RNA < 4000 &
      percent.mt < 7.5
  )

  DefaultAssay(Seurat_obj) <- "RNA"
  Seurat_obj <- NormalizeData(Seurat_obj)

  s.genes <- cc.genes.updated.2019$s.genes
  g2m.genes <- cc.genes.updated.2019$g2m.genes
  s.genes <- paste0(toupper(substring(s.genes, 1, 1)), tolower(substring(s.genes, 2)))
  g2m.genes <- paste0(toupper(substring(g2m.genes, 1, 1)), tolower(substring(g2m.genes, 2)))
  Seurat_obj <- CellCycleScoring(Seurat_obj, s.features = s.genes, g2m.features = g2m.genes)

  Seurat_obj <- FindVariableFeatures(Seurat_obj, nfeatures = 3500, verbose = FALSE)
  Seurat_obj <- ScaleData(Seurat_obj)
  Seurat_obj <- RunPCA(Seurat_obj, verbose = FALSE)

  ndims_pre <- 40
  Seurat_obj <- FindNeighbors(Seurat_obj, dims = 1:ndims_pre, verbose = FALSE)
  Seurat_obj <- FindClusters(Seurat_obj, resolution = 0.5, verbose = FALSE)
  Seurat_obj <- RunUMAP(Seurat_obj, dims = 1:ndims_pre, verbose = FALSE)

  print(paste0("Running scDblFinder for ", isample))
  sce <- as.SingleCellExperiment(Seurat_obj)
  sce <- scDblFinder(sce, clusters = "seurat_clusters")
  Seurat_obj$doublet <- sce$scDblFinder.class

  Seurat_obj <- subset(Seurat_obj, subset = doublet == "singlet")

  mito_genes <- grep("^MT-|^mt-", rownames(Seurat_obj), value = TRUE)
  Seurat_obj <- subset(Seurat_obj, features = setdiff(rownames(Seurat_obj), mito_genes))

  so_list[[isample]] <- Seurat_obj
  rm(sce, h5_obj)
  gc()
  print(paste0(isample, " .....DONE!"))
}

saveRDS(so_list, file = file.path(work_dir, "so_list.rds"))

print("Combining TCR contigs with scRepertoire...")
combined_tcr <- combineTCR(
  tcr_list,
  samples = sample_list
)
for (i in seq_along(combined_tcr)) {
  combined_tcr[[i]]$barcode <- gsub("-1$", "", combined_tcr[[i]]$barcode)
}

set.seed(123)
options(future.globals.maxSize = 50 * 1024^3)
combined <- merge(x = so_list[[1]], y = so_list[2:length(so_list)])

print("Integrating TCR Clonotypes into Seurat Object...")
combined <- combineExpression(
  combined_tcr,
  combined,
  cloneCall = "gene+nt",
  proportion = FALSE,
  cloneSize = c(Single = 1, Small = 5, Medium = 20, Large = 100, Hyperexpanded = 500)
)

combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 3000)
combined <- ScaleData(combined)
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)

pdf(file.path("Plots", "Combined_RNA_ElbowPlot_wt.pdf"), width = 7, height = 5)
print(ElbowPlot(combined, ndims = 50) + ggtitle("Elbow Plot - PC Selection for Integration"))
dev.off()

ndims <- 40
combined <- FindNeighbors(combined, dims = 1:ndims, reduction = "pca")
combined <- FindClusters(combined, resolution = 0.2, cluster.name = "unintegrated_clusters")
combined <- RunUMAP(combined, dims = 1:ndims, reduction = "pca", reduction.name = "umap.unintegrated")

set.seed(123)
obj <- IntegrateLayers(
  object = combined,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "Harmony",
  verbose = TRUE
)

dims <- 40
obj <- FindNeighbors(obj, reduction = "Harmony", dims = 1:dims)
obj <- FindClusters(obj, resolution = 0.3, cluster.name = "harmony_0.3")
obj <- FindClusters(obj, resolution = 0.35, cluster.name = "harmony_0.35")
obj <- FindClusters(obj, resolution = 0.4, cluster.name = "harmony_0.4")

obj <- RunUMAP(obj, reduction = "Harmony", reduction.name = "umap_harmony", dims = 1:dims)
obj$sample <- obj$orig.ident
obj <- JoinLayers(obj)

saveRDS(obj, file = file.path(work_dir, "seurat.integrated_processed_harmony_final.rds"))
