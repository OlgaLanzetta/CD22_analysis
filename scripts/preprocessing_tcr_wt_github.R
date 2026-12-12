library(Seurat)
library(scDblFinder)
library(ggplot2)
library(scRepertoire)

setwd("/home/olgalanzetta/Documenti/KW13902_JHu/WT_analysis/")

if(!dir.exists("Plots")) dir.create("Plots")
sample_list <- c( "WT_1", "WT_2")
so_list <- list()
tcr_list <- list() 

# ==============================================================================
# FASE 1: Caricamento, QC VlnPlots e Pre-processing dell'RNA
# ==============================================================================
for (isample in sample_list) {
  set.seed(123) 
  print("----------------------------------")
  print(paste0(isample, " Start Reading!"))
  
  myfile <- paste0("/home/olgalanzetta/Documenti/KW13902_JHu/Cellranger_olga/CD22follicular_tdRFP/outs/per_sample_outs/", isample, "/count/sample_filtered_feature_bc_matrix.h5")
  h5_obj <- Read10X_h5(filename = myfile, use.names = TRUE, unique.features = TRUE)
  
  Seurat_obj <- CreateSeuratObject(counts = h5_obj$`Gene Expression`, 
                                   project = isample,
                                   min.cells = 0,
                                   min.features = 200)
  
  clean_barcodes <- gsub("-1$", "", colnames(Seurat_obj))
  Seurat_obj <- RenameCells(object = Seurat_obj, new.names = clean_barcodes)
  
  # Caricamento file TCR per scRepertoire
  vdj_path <- paste0("/home/olgalanzetta/Documenti/KW13902_JHu/Cellranger_olga/CD22follicular_tdRFP/outs/per_sample_outs/", isample, "/vdj_t/filtered_contig_annotations.csv")
  if (file.exists(vdj_path)) {
    tcr_data <- read.csv(vdj_path)
    tcr_list[[isample]] <- tcr_data
  }
  
  Seurat_obj <- RenameCells(object = Seurat_obj, add.cell.id = isample)
  
  # Calcolo della percentuale di geni mitocondriali
  Seurat_obj[["percent.mt"]] <- PercentageFeatureSet(Seurat_obj, pattern = "^mt-", assay = "RNA")
  
  # GRAFICO 1: VlnPlot di Controllo Qualità PRE-FILTRAGGIO
  #pdf(paste0("Plots/", isample, "_QC_VlnPlot_wt.pdf"), width = 10, height = 7)
  print(VlnPlot(Seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  #dev.off()
  
  # Filtraggio delle cellule di bassa qualità o doublet biologici evidenti
  Seurat_obj <- subset(Seurat_obj, 
                       subset = nCount_RNA > 500 & nCount_RNA < 20000 &
                         nFeature_RNA > 500 & nFeature_RNA < 4000 &
                         percent.mt < 7.5)
  
  DefaultAssay(Seurat_obj) <- "RNA"
  Seurat_obj <- NormalizeData(Seurat_obj)
  
  # Cell Cycle Scoring
  s.genes <- cc.genes.updated.2019$s.genes
  g2m.genes <- cc.genes.updated.2019$g2m.genes
  s.genes <- paste0(toupper(substring(s.genes, 1,1)), tolower(substring(s.genes, 2)))
  g2m.genes <- paste0(toupper(substring(g2m.genes, 1,1)), tolower(substring(g2m.genes, 2)))
  Seurat_obj <- CellCycleScoring(Seurat_obj, s.features = s.genes, g2m.features = g2m.genes)
  
  Seurat_obj <- FindVariableFeatures(Seurat_obj, nfeatures = 3500, verbose = FALSE)
  Seurat_obj <- ScaleData(Seurat_obj)
  Seurat_obj <- RunPCA(Seurat_obj, verbose = FALSE)
  
  ndims_pre = 40 
  Seurat_obj <- FindNeighbors(Seurat_obj, dims = 1:ndims_pre, verbose = FALSE)
  Seurat_obj <- FindClusters(Seurat_obj, resolution = 0.5, verbose = FALSE)
  Seurat_obj <- RunUMAP(Seurat_obj, dims = 1:ndims_pre, verbose = FALSE)
  
  # Rimozione Doublet con scDblFinder
  print(paste0("Running scDblFinder for ", isample))
  sce <- as.SingleCellExperiment(Seurat_obj)
  sce <- scDblFinder(sce, clusters = "seurat_clusters")
  Seurat_obj$doublet <- sce$scDblFinder.class
  
  Seurat_obj <- subset(Seurat_obj, subset = doublet == "singlet")
  
  # Pulizia dai geni mitocondriali
  mito_genes <- grep("^MT-|^mt-", rownames(Seurat_obj), value = TRUE)
  Seurat_obj <- subset(Seurat_obj, features = setdiff(rownames(Seurat_obj), mito_genes))
  
  so_list[[isample]] <- Seurat_obj 
  rm(sce, h5_obj)
  gc()
  print(paste0(isample, " .....DONE!"))
}
#saveRDS(so_list, file = "so_list.rds")
set.seed(123)
so_list <- readRDS(file = "so_list.rds")

# ==============================================================================
# FASE 2: Processamento e combinazione dei TCR con scRepertoire
# ==============================================================================
print("Combining TCR contigs with scRepertoire...")
combined_tcr <- combineTCR(tcr_list, 
                           samples = sample_list) 
for (i in seq_along(combined_tcr)) {
  combined_tcr[[i]]$barcode <- gsub("-1$", "", combined_tcr[[i]]$barcode)
}
# ==============================================================================
# FASE 3: Merge e Integrazione dei Cloni del TCR nel Dataset Completo
# ==============================================================================
set.seed(123)
options(future.globals.maxSize = 50 * 1024^3)
combined <- merge(x = so_list[[1]], y = so_list[2:length(so_list)])

print("Integrating TCR Clonotypes into Seurat Object...")
combined <- combineExpression(combined_tcr, 
                              combined, 
                              cloneCall = "gene+nt", 
                              proportion = FALSE, 
                              cloneSize = c(Single = 1, Small = 5, Medium = 20, Large = 100, Hyperexpanded = 500))

# ==============================================================================
# FASE 4: Processamento RNA globale ed ElbowPlot
# ==============================================================================
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 3000) 
combined <- ScaleData(combined)
combined <- RunPCA(combined, npcs = 50, verbose = FALSE)

# GRAFICO 2: ElbowPlot per giustificare la scelta delle PC (Dimensionalità)
#pdf("Plots/Combined_RNA_ElbowPlot_wt.pdf", width = 7, height = 5)
print(ElbowPlot(combined, ndims = 50) + ggtitle("Elbow Plot - Selezione PC per l'Integrazione"))
#dev.off()

# Eseguiamo il clustering non integrato di riferimento
ndims = 40
combined <- FindNeighbors(combined, dims = 1:ndims, reduction = "pca")
combined <- FindClusters(combined, resolution = 0.2, cluster.name = "unintegrated_clusters")
combined <- RunUMAP(combined, dims = 1:ndims, reduction = "pca", reduction.name = "umap.unintegrated")

# Integrazione dei batch tramite Harmony
set.seed(123)
obj <- IntegrateLayers(
  object = combined, 
  method = HarmonyIntegration, 
  orig.reduction = "pca",
  new.reduction = "Harmony", 
  verbose = TRUE
)

# Clustering definitivo sull'Embedding di Harmony
dims = 40
obj <- FindNeighbors(obj, reduction = "Harmony", dims = 1:dims)
obj <- FindClusters(obj, resolution = 0.3, cluster.name = "harmony_0.3")
obj <- FindClusters(obj, resolution = 0.35, cluster.name = "harmony_0.35")
obj <- FindClusters(obj, resolution = 0.4, cluster.name = "harmony_0.4")
obj <- FindClusters(obj, resolution = 0.5, cluster.name = "harmony_0.5")

obj <- RunUMAP(obj, reduction = "Harmony", reduction.name = "umap_harmony", dims = 1:dims)
obj$sample <- obj$orig.ident
obj <- JoinLayers(obj)

#saveRDS(obj, file = "/home/olgalanzetta/Documenti/KW13902_JHu/WT_analysis/seurat.integrated_processed_harmony_final.rds")
#obj <- readRDS(file = "/home/olgalanzetta/Documenti/KW13902_JHu/WT_analysis/seurat.integrated_processed_harmony_final.rds")

print("Generazione dei plots clonali finali...")

#pdf("Plots/TCR_Advanced_Analysis_Plots_wt.pdf", width = 12, height = 6)

# DimPlot dei cloni 
p1 <- DimPlot(obj, reduction = "umap_harmony", group.by = "cloneSize", pt.size = 0.6, label = F, label.size = 4,
              label.box = F) + 
  scale_color_manual(values = c("Single (0 < X <= 1)" = "lightcyan", "Small (1 < X <= 5)" = "#74add1", 
                                "Medium (5 < X <= 20)" = "#f46d43", "Large (20 < X <= 100)" = "#d73027", 
                                "Hyperexpanded (100 < X <= 500)" = "#a50026")) +
  ggtitle("Clonal Distribution") +
  theme_minimal()
print(p1)

library(dplyr)

plot_data <- obj@meta.data %>%
  #filter(!is.na(cloneSize)) %>% # Tolgo 
  group_by(sample, harmony_0.35, cloneSize) %>%
  tally() %>%
  group_by(sample, harmony_0.35) %>%
  mutate(Proporzione = n / sum(n))

clone_colors <- c(
  "Single (0 < X <= 1)"          = "lightgreen", 
  "Small (1 < X <= 5)"           = "#4A90E2", 
  "Medium (5 < X <= 20)"         = "orange", 
  "Large (20 < X <= 100)"        = "#d73027", 
  "Hyperexpanded (100 < X <= 500)" = "#a50026"
)

plot_data$cloneSize <- factor(plot_data$cloneSize, levels = names(clone_colors))

p2 <- ggplot(plot_data, aes(x = harmony_0.35, y = Proporzione, fill = cloneSize)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~sample) +
  scale_fill_manual(values = clone_colors) +
  labs(x = "Cluster (Harmony 0.35)", y = "Proporzione delle Cellule T", fill = "Dimensione Clone") +
  ggtitle("Proporzione di Espansione Clonale per Cluster (KO vs WT)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank(),
        legend.position = "right")

print(p2)

library(dplyr)
library(ggplot2)

plot_data_p3 <- obj@meta.data %>%
  #filter(!is.na(clonalFrequency)) %>% # Solo cellule con TCR
  group_by(sample, clonalFrequency) %>%
  tally() %>%
  group_by(sample) %>%
  mutate(Proporzione_Cloni = n / sum(n))

p3 <- ggplot(plot_data_p3, aes(x = clonalFrequency, y = Proporzione_Cloni, color = sample)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  scale_x_log10() + 
  labs(x = "Frequenza del Clone (Scala Log)", 
       y = "Proporzione di Cellule nel Campione", 
       color = "Campione") +
  ggtitle("Distribuzione dell'Abbondanza Clonale") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank())

print(p3)
dev.off()
print("Esecuzione completata con successo! Controlla la cartella 'Plots'.")

colors= c("0"= "aquamarine", "2"= "red", "1"="blue", "3"="violet", "11"="gold", "17" = "purple" ,"15"= "gray", "9"= "navy", "7"= "pink", 
          "18"= "darkslateblue",
          "6"="lightgreen", "10"= "darkcyan", "14"= "firebrick",
          "12"="orange", "13" ="magenta", "5" = "dodgerblue", "16" = "black", 
          "4" = "darkgreen", "19" = "lightyellow",
          "8"= "salmon2")

mypal = c(
  "0"= "#4EA8DE",   # Sky Blue (Un bell'azzurro limpido, fresco)
  "1"= "#FF70A6",   # Rosa Fragola (Vivace ma morbido, non fucsia fluo)
  "2"= "#FF9770",   # Mandarino/Albicocca (Un arancione caldo e solare)
  "4"= "#70E000",   # Verde Mela (Luminoso e naturale, non acido)
  "3"= "#9B5DE5",   # Viola Ametista (Ricco e vellutato)
  "8"= "#FEE440",   # Giallo Banana (Solare, dorato e finalmente ben visibile)
  "5"= "#00F5D4",   # Menta/Ghiaccio (Un turchese chiarissimo che dà luce)
  "9"="#B5E2FA",   # Rosa Ciclamino (Acceso al punto giusto)
  "7"= "#FF6B6B",   # Blu Key-West (Un azzurro tropicale molto nitido)
  "6"= "#90E0EF",   # Acqua marina chiaro (Rilassante ma luminoso)
  "10"= "#FFB703",  # Giallo Ambra/Mango (Caldo e saturo)
  "11"= "#98F5E1",  # Verde Melone chiarissimo
  "12"= "#E0AAFF"   # Glicine/Lillà acceso
)

Idents(obj) <- "harmony_0.35"

a1 <- DimPlot(obj, reduction = "umap_harmony", cols = mypal, group.by = "harmony_0.35", label = T, label.size = 10, repel = T, pt.size = 0.6, label.box = F,
)
a <-FeaturePlot(obj, features = "Cd22", reduction = "umap_harmony", label = T, label.size = 10, pt.size = 0.6, order = F, max.cutoff = "q95", repel = T)
b <-FeaturePlot(obj, features = "Foxp3", reduction = "umap_harmony", label = T,label.size = 10, pt.size = 0.6, order = F, max.cutoff = "q95", repel = T)
c <- FeaturePlot(obj, features = "tdRFP", reduction = "umap_harmony", label = T, label.size = 10, pt.size = 0.6, max.cutoff = "q95", order = F, repel = T)
a1|b|c
FeaturePlot(obj, features = "Cd22", reduction = "umap_harmony", label = T, label.size = 14, pt.size = 0.6, 
            max.cutoff = "q95", order = F, split.by = "orig.ident")

a1 <- VlnPlot(obj, features = "Foxp3", group.by = "harmony_0.35", cols = mypal)
b1 <- VlnPlot(obj, features = "tdRFP", group.by = "harmony_0.35", cols = mypal)
c1 <- VlnPlot(obj, features = "Cd22", group.by = "harmony_0.35", cols = mypal)
a1/b1/c1

a1 <- a1 +
  theme(
    axis.text.x = element_text(size = 22)
  )

b1 <- b1 +
  theme(
    axis.text.x = element_text(size = 22)
  )

c1 <- c1 +
  theme(
    axis.text.x = element_text(size = 22)
  )
a1/b1

tfh_markers <- c("Cd4", "Cxcr5", "Pdcd1", "Bcl6", "Icos", "Il21", "Cd40lg")
tfr_markers <- c("Cd4", "Cxcr5", "Pdcd1", "Foxp3", "Il2ra", "Ctla4", "Ikzf2")
FeaturePlot(obj, features = unique(c(tfh_markers,tfr_markers)), reduction = "umap_harmony", label = T)
FeaturePlot(obj, features = tfr_markers, reduction = "umap_harmony", label = T)
Idents(obj) <- "harmony_0.35"
d1 <- FeaturePlot(obj, features = "Cd22", reduction = "umap_harmony", label = T, pt.size = 0.6, max.cutoff = "q95", order = T)
d1 |a 
library(dplyr)
Idents(obj) <- obj$harmony_0.35
all.markers<-FindAllMarkers(obj,logfc.threshold = 0.25,min.pct = 0.1, slot = "data",
                            only.pos = TRUE, test.use = "wilcox")
library(dplyr)
features <- all.markers %>%
  dplyr::filter(
    abs(avg_log2FC) > 0.25
  ) %>%
  group_by(cluster) %>%
  arrange(p_val_adj, desc(avg_log2FC)) %>%
  slice_head(n = 5)

p6<-DotPlot(obj, features = unique(features$gene)) + RotatedAxis()
p6

features25 <- all.markers %>%
  dplyr::filter(
    abs(avg_log2FC) > 0.25
  ) %>%
  group_by(cluster) %>%
  arrange(p_val_adj, desc(avg_log2FC)) %>%
  slice_head(n = 25)
features50 <- all.markers %>%
  mutate(significance_score = (-log10(p_val_adj+ 1e-300)) * avg_log2FC) %>%
  group_by(cluster) %>%
  arrange(desc(significance_score), .by_group = TRUE) %>% 
  slice_head(n = 50) 
if (!dir.exists("tables")) {
  dir.create("tables")
}

write.csv(features50, file = "tables/allmarkers_04.csv")

# markers_identita <- c("Klf2", "S1pr1", "Vim", "Flna", "Il7r",
#    "Foxp3", "tdRFP", "Lrrc32" ,  "Ikzf2" , "Il2ra", "Ctla4", "Nrp1",
#   # 1. CORE FOLLICOLARE & Tfr (I capisaldi)
#   "Bcl6", "Cxcr5", "Foxp3", "Il10", "Cd25", "Ikzf2", 
#   
#   # 2. LINEAGE TFH1 (Profilo antivirale / Th1-like)
#   "Tbx21", "Cxcr3", "Ifng", 
#   
#   # 3. LINEAGE TFH2 / TFH13 (Profilo anticorpale / allergico / Th2-like)
#   "Gata3", "Il4", "Il13", "Il5", 
#   
#   # 4. LINEAGE TFH17 (Profilo mucosale / Th17-like)
#   "Rorc", "Ccr6", "Il17a", 
#   
#   # 5. CO-STIMOLAZIONE & AIUTO AI LINFOCITI B (Funzioni Tfh generiche)
#   "Icos", "Pdcd1", "Cd40lg", "Il21",
#   
#   # 6. GENI DEL CICLO CELLULARE (Fase S e G2/M per vedere chi prolifera)
#   "Mki67", "Top2a", "Pcna", "Cdk1", "Stmn1",
#   
#   # 7. IFN-RELATED GENES (Interferon Stimulated Genes - ISGs)
#   "Isg15", "Ifit1", "Ifit3", "Irf7", "Stat1", "Oas1a"
# )


markers <- c(
  # Core Tfh / helper follicolari
  "Cd4", "Cd3e", "Cxcr5", "Bcl6", "Pdcd1", "Cd40lg", "Il21", "Il10", "Maf",
  "Zbtb20", "Aff3", "Themis", "Skap1",
  
  # Traffico / mantenimento T centrale
  "Il7r", "S1pr1", "Klf2",
  
  # Treg-like
  "Foxp3", "Ctla4", "Il2ra", "Ikzf2", "Entpd1", "Gzmb",
  #Naive 
  "Ccr7", "Sell", "Lef1", "Bach2", "Satb1",
  
  # Th1 / citotossico
  "Cxcr3", "Ccl5", "Runx3", "Gzmk", "Prf1", "Tbx21",
  
  # Th2
  "Il4", "Gata3", 
  
  # Th17
  "Rorc", "Ccr6", "Ahr",
  
  # Interferon response
  "Ifit1", "Isg15", "Rsad2", "Stat1",
  
  # NK / innate-like T
  "Zbtb16", "Klrb1c", "Klrc1", "Trav11", "Tcf7", "Slamf6",
  
  # Reporter
  "tdRFP"
)
VlnPlot(obj, 
        features = markers, 
        pt.size = 0.5,
        assay = "RNA", cols = rep("orange", 52),
        group.by = "harmony_0.35", 
        stack = TRUE, flip = T, adjust = 2) +  geom_jitter(size = 0.1, width = 0.3, alpha = 0.3) & NoLegend()

library(scCustomize)
DotPlot_scCustom(obj, features = markers, group.by = "harmony_0.35") +
  coord_flip() +
  scale_x_discrete(limits = rev(markers)) +
  guides(color = guide_colorbar(title = "Scaled Expression")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

DotPlot_scCustom(obj, features = markers, group.by = "harmony_0.35") +
  coord_flip() +
  scale_x_discrete(limits = rev(markers)) +
  guides(color = guide_colorbar(title = "Scaled Expression")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

grid.edit("Expression", label = "Scaled Expression", grep = TRUE)
library(dplyr)

obj@meta.data <- obj@meta.data %>%
  mutate(condition = case_when(
    orig.ident %in% c("WT_1", "WT_2")         ~ "WT",
    TRUE ~ "Unknown" # Sicurezza nel caso ci siano altri campioni
  ))


obj@meta.data <- obj@meta.data %>%
  mutate(sample = case_when(
    orig.ident %in% c("WT_1") ~ c("Sample_3"),
    orig.ident %in% c("WT_2") ~ c("Sample_5"),
    TRUE ~ "Unknown")) # Sicurezza nel caso ci siano altri campioni

table(obj$sample)



# Plot cell type proportions
#plotCellTypeProps(clusters=cell_info$clusters, sample=cell_info$samples)
scRepertoire::clonalOccupy(obj, x.axis = "harmony_0.35")


library(scCustomize)
as.anndata(obj, file_path = "~/Documenti/KW13902_JHu/WT_analysis/", file_name = "cd22.h5ad")

## sccoda setup in R

obj$cluster_merged <- as.character(obj$harmony_0.35) 
obj$cluster_merged <- factor(obj$cluster_merged, levels = c("0", "1",  "2", "3", "4", "5", "6", "7", "8",
                                                            "9", "10", "11", "12"))

df= table(obj$orig.ident, obj$cluster_merged)
df_df <- as.data.frame.matrix(df)  # usa as.data.frame.matrix per mantenere i cluster come colonne
df_df$Sample <- rownames(df)

df_df$Condition <- ifelse(grepl("WT", df_df$Sample), "WT")
head(df_df)
write.csv(df_df, file = "~/Documenti/KW13902_JHu/WT_analysis/cluster_harmony_0.35_Sccoda.csv")




## DEG Analysis



## Load Libraries and Data
library(DESeq2)
library(EnhancedVolcano)
condition_pal <- c(
  "C1" = "#1f77b4",
  "C3" = "firebrick"
)



p3 <- DimPlot(
  obj,
  group.by = "harmony_0.35",
  reduction = "umap_harmony", cols = mypal
)
p3



## TCR analisi
library(Seurat)
library(ggplot2)

DimPlot(sub, group.by = "cloneSize", reduction = "umap_harmony", pt.size = 0.6, 
        cols = clone_colors) + 
  theme_classic() 


sample_clone <- names(sort(table(obj$CTgene), decreasing = TRUE))[1] # Il clone più abbondante

obj$is_target_clone <- ifelse(obj$CTgene == sample_clone, "Target Clone", "Other")
DimPlot(obj, group.by = "is_target_clone", cols = c("Target Clone" = "red", "Other" = "lightgrey"), pt.size = 0.6,
        reduction = "umap_harmony")

tcr_cols <- c("CTstrict", "CTnt", "CTaa", "CTgene", "cloneSize")

# for (col in tcr_cols) {
#   if (col %in% colnames(obj@meta.data)) {
#     # 1. Convertiamo in character per sbloccare i livelli del fattore
#     obj@meta.data[[col]] <- as.character(obj@meta.data[[col]])
#     
#     # 2. Ora possiamo sostituire i NA senza subire i blocchi di R
#     obj@meta.data[[col]][is.na(obj@meta.data[[col]])] <- "No_Tcr"
#   }
# }

DimPlot(obj, group.by = "is_target_clone", cols = c("Target Clone" = "red", "Other" = "lightgrey"), pt.size = 0.6,
        reduction = "umap_harmony")


#INKT
library(dplyr)
library(Seurat)
library(ggplot2)

obj$is_iNKT <- ifelse(
  grepl("TRAV11", obj$CTgene) & grepl("TRAJ18", obj$CTgene),
  "iNKT Cell", 
  "Other T Cell"
)

obj$is_MAIT <- ifelse(grepl("TRAV1", obj$CTgene) & grepl("TRAJ33", obj$CTgene), "MAIT", "Other T cell")

# obj$is_iNKT <- ifelse(
#   grepl("TRAV11", obj$CTgene) & grepl("TRAJ18", obj$CTgene) & 
#   (grepl("TRBV13-2", obj$CTgene) | grepl("TRBV1", obj$CTgene) | grepl("TRBV29", obj$CTgene)),
#   "iNKT Cell", 
#   "Other T Cell"
# )

print("Numero di cellule iNKT identificate tramite TCR-seq:")
print(table(obj$is_iNKT))
print(table(obj$is_MAIT))

print("Distribuzione delle iNKT nei cluster:")
print(table(obj$harmony_0.35, obj$is_iNKT))

# 4. Evidenziale sulla UMAP per vedere dove si posizionano fisicamente
DimPlot(obj, reduction = "umap_harmony", group.by = "is_iNKT", 
        cols = c("iNKT Cell" = "red", "Other T Cell" = "grey90"), pt.size = 0.8) +
  ggtitle("Identificazione clonale delle cellule iNKT (TRAV11-TRAJ18)") +
  theme_minimal()


library(scRepertoire)
library(ggplot2)

# # 1. Isola i cluster follicolari di interesse
# follicular_clusters <- c("0", "1", "2", "3", "5", "7", "8", "11")
# obj_subset <- subset(obj, subset = harmony_0.35 %in% follicular_clusters)
# 
# # 2. Convertiamo la variabile in stringa pulita (a scanso di equivoci con i fattori di Seurat)
# obj_subset$harmony_0.35 <- as.character(obj_subset$harmony_0.35)
# 
# # 3. Lanciamo clonalOverlap direttamente sull'oggetto Seurat
# p_overlap <- clonalOverlap(obj_subset, 
#                            cloneCall = "gene+nt", 
#                            group.by = "harmony_0.35", 
#                            method = "morisita") + 
#   ggtitle("Overlap dei Clonotipi TCR tra i Cluster Follicolari") +
#   theme_classic() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# 
# # Mostra la heatmap
# print(p_overlap)

library(scRepertoire)
library(Seurat)
obj$clonalFrequency
Idents(obj) <- "harmony_0.35"
a1 <- FeaturePlot(obj, features = c("Cd3e"), pt.size = 0.6, reduction = "umap_harmony", label = T, label.size = 12)
obj$TCR_Status <- ifelse(is.na(obj$CTaa), "Missing TCR (NA)", "Has TCR")
b1 <- DimPlot(obj, group.by = "TCR_Status", cols = c("red", "lightgrey"), reduction = "umap_harmony",
              pt.size = 0.6) + 
  ggtitle("TCR Recovery on UMAP")
a1|b1
tab_tcr <- table(obj$TCR_Status)
percentuali <- round(prop.table(tab_tcr) * 100, 2)
print(percentuali)

VlnPlot(obj, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        group.by = "TCR_Status", 
        pt.size = 0, # Mettiamo 0 per non sovraffollare il grafico con i puntini
        ncol = 3)

# 2. Scatter Plot: Relazione tra molecole totali e geni unici
FeatureScatter(obj, 
               feature1 = "nCount_RNA", 
               feature2 = "nFeature_RNA", 
               group.by = "TCR_Status")
validation_panel <- c(
  # Confirm T cell
  "Cd3e", "Cd3d", "Trac", "Trbc2",
  
  # Confirm CD4 helper lineage
  "Cd4", "Cd40lg",
  
  # Confirm Tfh identity
  "Bcl6", "Cxcr5", "Pdcd1", "Icos", "Maf",
  
  # Distinguish Tfh vs Tfr
  "Foxp3",
  
  # Exclude non-T cells
  "Cd19", "Cd14", "Ncr1"
)

# Dot plot showing expression across clusters
DotPlot(
  obj,
  features = validation_panel,
  group.by = "TCR_Status" 
) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) # Ruota i nomi dei geni per leggerli meglio
dev.off()



# Set default assay
DefaultAssay(obj) <- "RNA"
library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Estrazione dati
df <- FetchData(obj, vars = c("TCR_Status", validation_panel)) %>%
  mutate(cell = rownames(.)) %>%
  pivot_longer(cols = all_of(validation_panel), names_to = "gene", values_to = "expression")

# 2. Setup fattori e colori
# Assicurati che i nomi dei livelli corrispondano ESATTAMENTE a quelli in TCR_Status
df$TCR_Status <- factor(df$TCR_Status)
df$gene <- factor(df$gene, levels = validation_panel)

# Definisci i colori mappandoli ai livelli attuali di TCR_Status
# Se i tuoi livelli sono diversi, cambia le chiavi qui sotto
my_colors <- c("Has TCR" = "red", "NA" = "lightgrey") 

# 3. Plot
p <- ggplot(df, aes(x = TCR_Status, y = expression, fill = TCR_Status)) +
  geom_violin(scale = "width", trim = TRUE, adjust = 1.5, width = 1) +
  geom_jitter(size = 0.05, width = 0.2, alpha = 0.2) +
  facet_wrap(~gene, nrow = length(validation_panel), strip.position = "right", scales = "free_y") +
  scale_fill_manual(values = my_colors) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 14, angle = 0, face = "bold"),
    axis.text.y = element_text(size = 8),
    axis.title = element_blank(),
    strip.text.y.right = element_text(angle = 0, size = 14, face = "bold", hjust = 0),
    strip.placement = "outside",
    legend.position = "none",
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5)
  )

print(p)
dev.off()
library(scRepertoire)
sub <- subset(obj, subset = TCR_Status == "Has TCR")
clonalHomeostasis(sub, 
                  group.by = "orig.ident",
                  cloneCall = "strict", order.by = c("WT_1", "WT_2"))
clonalHomeostasis(obj, 
                  group.by = "harmony_0.35",
                  cloneCall = "strict", 
                  order.by = c(0:12))

clonalQuant(sub, 
            cloneCall="strict", 
            chain = "both", 
            scale = TRUE, group.by = "condition")

DimPlot(sub, group.by = "cloneSize", reduction = "umap_harmony", pt.size = 0.6) + 
  ggtitle("Clonal size distribution")
DimPlot(sub, group.by = "cloneSize", reduction = "umap_harmony", pt.size = 0.6,split.by = "sample") + 
  ggtitle("Clonal size distribution")
p <- clonalOverlay(sub, 
                   reduction = "umap_harmony", 
                   cut.category = "clonalFrequency",
                   cutpoint = 1, 
                   bins = 10, 
                   facet.by = "sample") + 
  scale_color_manual(values = mypal) + 
  guides(color = "none")
p$layers[[2]] <- stat_density_2d(aes(color = NULL), bins = 10, size = 0.8, color = "black")
# 
p$layers[[1]]$aes_params$alpha <- 0.6  # Regola l'alpha (trasparenza) da 0 a 1
# p <- p + coord_cartesian(xlim = c(-15, 15), ylim = c(-15, 15)) 
# p <- p + theme(
#   panel.background = element_rect(fill = "white"),
#   panel.grid.major = element_line(color = "grey90", size = 0.2)
# )

print(p)
clonalAbundance(sub, 
                cloneCall = "strict", 
                scale = FALSE,  group.by = "sample")
Idents(sub) <-"sample"
clonalHomeostasis(sub, 
                  cloneCall = "strict",group.by = "sample")


p <- clonalDiversity(
  sub, 
  cloneCall = "strict",      
  group.by = "sample",     
  exportTable = FALSE        
) + 
  theme_classic() +
  scale_fill_manual(values = c("#4A90E2", "cyan", "#E24A4A", "orange")) 

set.seed(123)

diversity_data <- clonalDiversity(
  sub, 
  cloneCall = "strict",      
  group.by = "sample",     
  exportTable = FALSE, metric = c( "shannon"), x.axis = "sample",    
) + 
  theme_classic() + 
  scale_fill_manual(values = c("#4A90E2", "cyan", "#E24A4A", "orange"))


diversity_data <- clonalDiversity(
  sub, 
  cloneCall = "strict",      
  group.by = "sample",     
  exportTable = TRUE, metric = c( "shannon"), x.axis = "sample",    
)

#diversity_data$condition <- c("CD22ko", "CD22ko", "WT", "WT")
diversity_data$group <- c( "WT", "WT")

wt     <- diversity_data %>% filter(group == "WT")     %>% pull(value)


set.seed(123)

ggplot(diversity_data, aes(x = sample, y = value, fill = sample)) +
  stat_summary(fun = mean, geom = "bar", width = 0.35, color = "black", size = 0.6, alpha = 0.85) +
  coord_cartesian(ylim = c(7.0, 7.5)) +
  scale_fill_manual(values = c("#4A90E2", "cyan", "#E24A4A", "orange")) +  
  theme_classic(base_size = 14) +
  labs(
    x = "Genotype", 
    y = "Shannon Index Score"
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black", size = 12),
    axis.ticks = element_line(color = "black"),
    axis.title = element_text(face = "bold")
  )


diversity_data <- clonalDiversity(
  sub, 
  cloneCall = "strict",      
  group.by = "sample",     
  exportTable = TRUE, metric = c( "inv.simpson"), x.axis = "sample",    
)
diversity_data$group <- c("WT", "WT")

wt     <- diversity_data %>% filter(group == "WT")     %>% pull(value)

#diversity_data$condition <- c("CD22ko", "CD22ko", "WT", "WT")
library(ggplot2)
set.seed(123)

ggplot(diversity_data, aes(x = sample, y = value, fill = sample)) +
  stat_summary(fun = mean, geom = "bar", width = 0.35, color = "black", size = 0.6, alpha = 0.85) +
  #coord_cartesian(ylim = c(7.0, 7.5)) +
  scale_fill_manual(values = c("#4A90E2", "cyan", "#E24A4A", "orange")) +  
  theme_classic(base_size = 14) +
  labs(
    x = "Genotype", 
    y = "Inverse simpson Score"
  ) +
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black", size = 12),
    axis.ticks = element_line(color = "black"),
    axis.title = element_text(face = "bold")
  )

clonalHomeostasis(sub, 
                  cloneCall = "gene+nt", 
                  cloneSize = c(Single = 1, 
                                Small = 5, 
                                Medium = 20, 
                                Large = 100, 
                                Hyperexpanded = 500))

DimPlot(sub, group.by = "cloneSize", reduction = "umap_harmony", cols = clone_colors, split.by = "sample", pt.size = 0.8)
clonalOverlap(sub, 
              cloneCall = "strict", 
              method = "morisita", group.by = "harmony_0.35")
clonalOccupy(sub, 
             x.axis = "sample",  label = F, proportion = T) 

clonalOccupy(sub, 
             x.axis = "sample",  label = F, proportion = F) 

clonalOccupy(sub, 
             x.axis = "harmony_0.35", order.by = c(0:12), label = F)
# 1. Definiamo la palette fissa con i nomi esatti delle tue categorie
colori_cloni <- c(
  "Hyperexpanded (100 < X <= 500)" = "#FFFFCD", 
  "Large (20 < X <= 100)"          = "#FF9933", 
  "Medium (5 < X <= 20)"           = "#C7387A", 
  "Small (1 < X <= 5)"             = "#661266", 
  "Single (0 < X <= 1)"            = "#000000"
)

sub_wt1 <- subset(sub, subset = sample == "Sample_3")
sub_wt2 <- subset(sub, subset = sample == "Sample_5")


q1 <- clonalOccupy(sub_wt1, 
                   x.axis = "harmony_0.35", order.by = c(0:12), label = F)
q2 <- clonalOccupy(sub_wt2, 
                   x.axis = "harmony_0.35", order.by = c(0:12), label = F)


q1_fixed <- q1 + scale_fill_manual(values = colori_cloni)
q2_fixed <- q2 + scale_fill_manual(values = colori_cloni)
sub_wt <- subset(sub, subset = condition == "WT")
    
sub_wt$harmony_0.35 <- as.character(sub_wt$harmony_0.35) 
sub_wt$harmony_0.35 <- factor(sub_wt$harmony_0.35, levels = c(0:12))   
clonalOverlap(sub_wt, 
              cloneCall = "strict", 
              method = "morisita", group.by = "harmony_0.35")




sub_wt$harmony_0.35 <- droplevels(sub_wt$harmony_0.35)

library(ggplot2)
library(patchwork)

## Clonal occupacy
#c2 <- clonalOccupy(sub_wt, x.axis = "harmony_0.35", order.by = c(0:12), label = FALSE, proportion = T)

c2 <- clonalOccupy(sub_wt, x.axis = "harmony_0.35", order.by = c(0:12), label = FALSE, proportion = F)

c2_fixed <- c2 + scale_fill_manual(values = colori_cloni)

c2_fixed 
str(c2_fixed)


c2 <- clonalOccupy(sub_wt, x.axis = "orig.ident", label = FALSE, proportion = T)

c2_fixed <- c2 + scale_fill_manual(values = colori_cloni)

c2_fixed 

c3 <- clonalOccupy(sub_wt, x.axis = "condition", label = FALSE, proportion = T)

c3_fixed <- c3 + scale_fill_manual(values = colori_cloni)

c3_fixed

df_meta <-  clonalOccupy(sub_wt, x.axis = "condition", label = FALSE, proportion = F, exportTable = T)
# Nota: Sostituisci "tua_funzione" con il nome reale della funzione (es. clonalSizeDistribution)

# 2. Filtra per un singolo campione/identità (es. "Campione_A") per non sovrapporre i dati
# Sostituisci 'ident' con la tua colonna e 'Campione_A' con il nome del tuo campione
library(dplyr)
df_single <- df_meta %>% 
  filter(condition == "WT") 

# 3. Disegna il Pie Chart con ggplot2
library(ggplot2)
ggplot(df_single, aes(x = "", y = n, fill = cloneSize)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) + # Questo trasforma il bar chart in un pie chart
  theme_void() +               # Rimuove griglie e assi inutili
  scale_fill_manual(values = colori_cloni) + # Mantiene la palette inferno
  labs(title = "ClonalOccupy - WT", fill = "CloneSize")


# Devo unore i due plot!!
dati_A <- c2_fixed$data

dati_A$Condition <- "WT"



library(scRepertoire)
k2 <- clonalOverlap(
  sub_wt, 
  cloneCall = "strict", 
  method = "morisita", 
  group.by = "harmony_0.35", 
  order.by = as.character(0:12) 
)


common_limits <- c(0, 0.5) 


k2_scaled <- k2 + 
  scale_fill_viridis_c(
    option = "magma", 
    limits = common_limits, 
    na.value = "white"
  )

k2_scaled
library(ggplot2)

alluvialClones(sub,
               cloneCall = "aa",
               y.axes = c("orig.ident", "harmony_0.35"),
               color = "harmony_0.35") + 
  scale_fill_manual(values = mypal)     

alluvialClones(sub,
               cloneCall = "aa",
               y.axes = c("condition", "harmony_0.35"),
               color = "harmony_0.35") + 
  scale_fill_manual(values = mypal) +
  theme(text = element_text(size = 10)) # Regola la dimensione del font interno per adattarsi alla nuova struttura  


alluvialClones(sub,
               cloneCall = "aa",
               y.axes = c("condition", "harmony_0.35", "cloneSize"),
               color = "harmony_0.35") + 
  scale_fill_manual(values = mypal) +
  theme(text = element_text(size = 10)) # Regola la dimensione del font interno per adattarsi alla nuova struttura  

table <- alluvialClones(sub,
               cloneCall = "aa",
               y.axes = c("orig.ident", "harmony_0.35"),
               color = "harmony_0.35", exportTable = T) 
alluvialClones(sub,
               cloneCall = "strict",
               y.axes = c("orig.ident", "harmony_0.35", "condition"),
               color = "harmony_0.35") + 
  scale_fill_manual(values = mypal) +
  theme(text = element_text(size = 10))


library(circlize)

# 1. Recupera i dati clonetipici da scRepertoire
circles <- scRepertoire::getCirclize(sub_wt, cloneCall = "strict", group.by = "harmony_0.35")

my_colors <- mypal

circos.clear() 

chordDiagram(
  df_wt,  
  self.link = 1,
  grid.col = my_colors,                
  annotationTrack = c("grid"), 
  annotationTrackHeight = c(0.03, 0.05),
  directional = 1,                             
  direction.type = c("arrows"), 
  link.arr.type = "big.arrow"                 
)
# Aggiungi manualmente le label con font ingrandito
circos.trackPlotRegion(
  track.index = 1, 
  panel.fun = function(x, y) {
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    sector.name <- get.cell.meta.data("sector.index")
    circos.text(
      mean(xlim), ylim[1] + 0.1, 
      sector.name, 
      facing = "outside", 
      niceFacing = TRUE, 
      adj = c(0, 2.5), 
      cex = 1.4          # <-- qui controlli la dimensione del font
    )
  }, 
  bg.border = NA
)
circos.clear() 


library(circlize)
library(scRepertoire)

# ==========================================
# 0. DEFINISCI L'ORDINE UNICO DEI SETTORI
# ==========================================
df_wt <- scRepertoire::getCirclize(sub_wt, cloneCall = "strict", group.by = "harmony_0.35")

my_colors <- mypal

# ==========================================
# 1. PLOT WILD TYPE (sub_wt)
# ==========================================
circos.clear() 

# Configura i parametri globali (facoltativo: start.degree = 90 fa partire il primo settore dall'alto)
circos.par(start.degree = 90) 

chordDiagram(
  df_wt,  
  self.link = 1,
  grid.col = my_colors,                
  annotationTrack = c("grid", "name"), 
  annotationTrackHeight = c(0.03, 0.05),
  directional = 1,                             
  direction.type = c("arrows"), 
  link.arr.type = "big.arrow"                 
)
circos.clear() 


cells.keep <- colnames(obj)
length(cells.keep)
obj1 <- subset(obj, cells = cells.keep)
common.cells <- intersect(colnames(obj1), colnames(obj))

length(common.cells)
subobj <- subset(obj, cells = common.cells)
subobj$wt <- paste0(subobj$harmony_0.35,"_WT")
obj1$all <-  paste0(obj1$harmony_0.4,"_ALL")

library(c2c)
library(RColorBrewer)
check = get_conf_mat(subobj$wt, obj1$all)
cM = check / rowSums(check)

##heatmap of confusion matrix
library(pheatmap)
p04 <- pheatmap(mat = as.matrix(cM), 
                                 border_color = "black", 
                                 col = brewer.pal(4, "Blues"), 
                                 fontsize_row = 20, 
                                 fontsize_col = 20, 
                                 main = "confusion matrix", 
                                 fontsize = 15,          # Questo controlla la dimensione generale, inclusi i numeri
                                 display_numbers = TRUE,
                                 number_color = "black",  # Cambia il colore dei numeri (es. "white", "black", o "red")
                                 fontsize_number = 18)   # Parametro specifico per ingrandire SOLO i numeri interni
harmony_0.35

# --- 1. Add a metadata variable splitting cells by gene expression ---
gene <- "Cd22"   # gene of interest

expr <- FetchData(sub, vars = gene)[, 1]   # log-normalized values
sub$gene_group <- ifelse(expr > 0,
                                   paste0(gene, "_pos"),
                                   paste0(gene, "_neg"))

# --- 2. Use that variable as group.by in any clonal function ---
clonalProportion(sub,
                 cloneCall = "strict",
                 group.by  = "gene_group")

#Cells belonging to the same clone all carry the same clonalFrequency, so a per-cell test treats non-independent observations as independent and will overstate significance for expanded repertoires. You can test the significance after deduplication using:
  
  library(dplyr)

# --- 3. Extract metadata ---
meta <- sub[[]]                        # cell-level metadata
meta <- meta[!is.na(meta$clonalFrequency), ]     # keep only cells with a clone

# --- 4. Dropping repeated clonal groups ---
clone_level <- meta %>%
  group_by(gene_group, CTstrict) %>%
  summarise(freq = dplyr::first(clonalFrequency), .groups = "drop")

# --- 5. Running rank sum testing  ---
test <- wilcox.test(freq ~ gene_group, data = clone_level)
test$p.value
#You should be able to swap "CD8A" for any gene in your object, and adjust the expr > 0 threshold if you want a stricter positivity cutoff. Hope that helps!
clone_level$gene_group <- factor(clone_level$gene_group, levels = c("Cd22_pos", "Cd22_neg"))

# 2. Esegui il test ad una coda specificando che Cd22_pos > Cd22_neg
test_one_sided <- wilcox.test(freq ~ gene_group, data = clone_level, alternative = "greater")

test_one_sided
#  Nick

my_clonalOverlap(
  sub, 
  cloneCall = "strict", 
  method = "morisita", 
  group.by = "harmony_0.35", 
  cluster.order = c(0:12)  
) + 
  # GRADIENTE MANUALE STILE MAKO: da azzurro/verde acqua chiaro a blu notte scuro
  scale_fill_gradient(low = "#0B1D3A", high = "#A8E6CF", na.value = "white") +
  
  # Il testo diventa NERO sui valori bassi (chiari) e BIANCO sui valori alti (scuri)
  geom_text(aes(label = round(value, digits = 3), 
                color = ifelse(value <= 0.2, "white", "black")), na.rm = TRUE) +
  
  # INGRANDIMENTO TESTO DELLE ASSI
  theme(
    axis.text.x = element_text(size = 14, face = "bold", color = "black"), # Cluster asse X
    axis.text.y = element_text(size = 14, face = "bold", color = "black")  # Cluster asse Y
  )


### rebuttal 
sub <- readRDS("/home/olgalanzetta/Documenti/KW13902_JHu/WT_analysis/seurat.integrated_processed_harmony_final_tcr.rds")
library(dplyr)
library(ggvenn)
library(scRepertoire)


 meta_expanded <- sub@meta.data %>%
   filter(harmony_0.35 %in% c("1", "2", "4")) %>%
   filter(!is.na(CTstrict)) %>%
   
   # cloni espansi (escludendo i singletons oppure devo definire una soglia??)
   filter(cloneSize != "Single (0 < X <= 1)") %>%
   #filter(cloneSize %in% c("Medium (5 < X <= 20)", "Large (20 < X <= 100)")) 
   
   mutate(population = case_when(
     harmony_0.35 %in% c("1") ~ "CD22+ TFR",
     harmony_0.35 %in% c("2") ~ "TFH",
     harmony_0.35 %in% c("4") ~ "ex-TFR"
  ))
sub$cluster_rep <- as.factor(paste(sub$harmony_0.35, sub$orig.ident,sep = "_"))
                             
meta_clonotype <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "TFR",
      harmony_0.35 == "2" ~ "TFH",
      harmony_0.35 == "4" ~ "exTFR"
    )
  ) %>% 
  mutate(
    pop_rep = case_when(
      cluster_rep == "1_WT_1" ~ "TFR_1",
      cluster_rep == "1_WT_2" ~ "TFR_2",
      cluster_rep == "2_WT_1" ~ "TFH_1",
      cluster_rep == "2_WT_2" ~ "TFH_2",
      cluster_rep == "4_WT_1" ~ "exTFR_1",
      cluster_rep == "4_WT_2" ~ "exTFR_2"
    )
  )
                             

# sequenze amminoacidiche
expanded_venn_list <- split(meta_expanded$CTstrict, meta_expanded$population) %>% 
  lapply(unique)

# VennDIAGRAM
venn_p <- ggvenn(
  expanded_venn_list,
  fill_color = c("#0073C2FF", "#EFC050FF", "#CD5C5C"),
  stroke_size = 0.5,
  set_name_size = 4.5
)

print(venn_p)

# ==============================================================================
#risposta ai revisori 2:
# - We can also extract a table for the most abundant clone and the number of sequence in each of the three clusters of interest.
# ==============================================================================

  # Conteggio sequenze
clone_counts_table <- meta_clonotype %>%
  group_by(population, CTstrict) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(population) %>%
  mutate(percentage = (n_cells / sum(n_cells)) * 100) %>%
  arrange(population, desc(n_cells))

# top 5 clones
top_clones_summary <- clone_counts_table %>%
  group_by(population) %>%
  slice_max(order_by = n_cells, n = 5, with_ties = FALSE)

#save incsv
write.csv(clone_counts_table, "All_Expanded_Clones_Table.csv", row.names = FALSE)
write.csv(top_clones_summary, "Top5_Clones_Per_Population.csv", row.names = FALSE)


## tabella delle sequenze condivise
library(dplyr)
library(tidyr)
library(purrr)

# Sequenze uniche per popolazione
tfr_seq  <- expanded_venn_list[["TFR"]]
tfh_seq  <- expanded_venn_list[["TFH"]]
extfr_seq <- expanded_venn_list[["exTFR"]]

#  TUTTE E TRE
shared_all_3 <- intersect(intersect(tfr_seq, tfh_seq), extfr_seq)

# TFR ed ex-TFR
shared_TFR_exTFR <- setdiff(intersect(tfr_seq, extfr_seq), tfh_seq)

#  TFR e TFH
shared_TFR_TFH <- setdiff(intersect(tfr_seq, tfh_seq), extfr_seq)

#  ex-TFR e TFH
shared_exTFR_TFH <- setdiff(intersect(extfr_seq, tfh_seq), tfr_seq)

# Tutte le sequenze condivise (in almeno 2 popolazioni)
all_shared_sequences <- unique(c(shared_all_3, shared_TFR_exTFR, shared_TFR_TFH, shared_exTFR_TFH))



# Tabella dei conteggi per sequenza amminoacidica
shared_venn_table <- meta_clonotype %>%
  filter(CTstrict %in% all_shared_sequences) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = population,
    values_from = n_cells,
    values_fill = 0
  ) %>%

    mutate(
    Venn_Intersection = case_when(
      CTstrict %in% shared_all_3 ~ "All 3",
      CTstrict %in% shared_TFR_exTFR ~ "TFR & ex-TFR",
      CTstrict %in% shared_TFR_TFH ~ "TFR & TFH",
      CTstrict %in% shared_exTFR_TFH ~ "ex-TFR & TFH"
    ),
    Total_Cells = `TFR` + `TFH` + `exTFR`
  ) %>%
  arrange(Venn_Intersection, desc(Total_Cells))


# Salva la tabella completa con sequenze e conteggi
write.csv(shared_venn_table, "Venn_Exact_Shared_Sequences_Table.csv", row.names = FALSE)

# Stampa un riassunto dei numeri per la risposta ai revisori
cat("\n--- RIASSUNTO INTERSEZIONI VENN ---\n")
cat("Sequenze condivise in tutte e 3 le popolazioni:", length(shared_all_3), "\n")
cat("Sequenze condivise SOLO tra CD22+ TFR ed ex-TFR:", length(shared_TFR_exTFR), "\n")
cat("Sequenze condivise SOLO tra CD22+ TFR e TFH:", length(shared_TFR_TFH), "\n")
cat("Sequenze condivise SOLO tra ex-TFR e TFH:", length(shared_exTFR_TFH), "\n")

#### ANALisi corretta!

library(dplyr)
library(tidyr)
library(readr)

select_col <- "condition" 
meta_clonotype <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "TFR",
      harmony_0.35 == "2" ~ "TFH",
      harmony_0.35 == "4" ~ "exTFR"
    ),
    sample = .data[[select_col]]
  )
  
# 
 filtered_clones <- meta_clonotype %>%
   filter(cloneSize != "Single (0 < X <= 1)")
 top_clones_all <- unique(filtered_clones$CTstrict)
# top50_per_cluster <- meta_clonotype %>%
#   group_by(population, CTstrict) %>%
#   summarise(total_cells_in_cluster = n(), .groups = "drop") %>%
#   group_by(population) %>%
#   slice_max(order_by = total_cells_in_cluster, n = 50, with_ties = FALSE)
# 
# top_clones_all_50 <- unique(top50_per_cluster$CTstrict)

clone_rep_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, orig.ident, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(rep_clust = paste0(orig.ident, "_", population))

clone_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") 
order_rep <- c(
  "Clone_CTstrict",
  "WT_1_TFR", "WT_2_TFR",
  "WT_1_TFH", "WT_2_TFH",
  "WT_1_exTFR", "WT_2_exTFR"
)
order <- c(
  "Clone_CTstrict",
  "TFR",
  "TFH",
  "exTFR"
)
top50_matrix_table_rep <- clone_rep_cluster_counts %>%
  dplyr::select(CTstrict, rep_clust, n_cells) %>%
  pivot_wider(
    names_from = rep_clust,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict)%>%
  dplyr::select(any_of(order_rep), everything())
top50_matrix_table <- clone_cluster_counts %>%
  dplyr::select(CTstrict, population, n_cells) %>%
  pivot_wider(
    names_from = population,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict)%>%
  dplyr::select(any_of(order), everything())
# top50_matrix_both_reps <- top50_matrix_table %>%
#   filter(
#     (WT_1_TFR > 0 & WT_2_TFR > 0) |
#       (WT_1_TFH > 0 & WT_2_TFH > 0) |
#       (WT_1_exTFR > 0 & WT_2_exTFR > 0)
#   )

# Anteprima a schermo
print(head(top50_matrix_table))
write.csv(top50_matrix_table, "tables/expanded_Clones_Per_Population.csv", row.names = FALSE)
write.csv(top50_matrix_table_rep, "tables/expanded_Clones_Per_Population_By_Replicate.csv", row.names = FALSE)


# 1. Filtra i cloni non-singoletti
filtered_clones <- meta_clonotype %>%
  filter(cloneSize != "Single (0 < X <= 1)")

# 2. Crea la lista dividendo i cloni per popolazione
venn_list_expanded <- split(filtered_clones$CTstrict, filtered_clones$population)

# 3. Rimuovi i duplicati all'interno di ciascuna popolazione della lista
venn_list_expanded <- lapply(venn_list_expanded, unique)

library(ggvenn)

# 1. Mappatura esplicita dei colori secondo le popolazioni
# Nota: Rinominato 'TFR_CD22pos' per matchare la tua chiave "TFR" della palette
mypalette <- c(
  "TFR" = "#FF70A6", # Rosa Fragola
  "TFH"         = "#FF9770", # Mandarino/Albicocca
  "exTFR"       = "#70E000"  # Verde Mela
)

# 2. Generazione del Diagramma di Venn con palette custom e testo ingrandito
ggvenn(
  venn_list_expanded, 
  fill_color = unname(mypalette[names(venn_list_expanded)]), # Applica i colori mantenendo l'ordine dei gruppi
  stroke_size = 0.5, 
  set_name_size = 6,  # Dimensione dei nomi delle popolazioni (es. TFH, exTFR)
  text_size = 5,
  show_percentage = F# Dimensione dei conteggi numerici/percentuali nelle intersezioni
) + 
  ggtitle("Clonal Overlap of Expanded TCRs (>1 Cell)") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16) # Titolo ingrandito e centrato
  )
#### cd22 positive 

#  Salva la tua lista di geni
my_pos_genes <- c(
  'Igkv2-109', 'Gal', 'Ighv1-42', 'Igkv1-110', 'Igkv9-120', 'Mir6978', 
  'Garin3', 'C3', 'Igkv4-59', 'Gfra4', 'Ascl2', 'Gm40372', 'Gm30211', 
  'Mir6973b', 'Ighg2c', 'Scnn1b', 'Apoc4', 'Igkj3', 'Acod1', 'Atp1a3', 
  'Il1rn', 'Slc1a4', 'BC018473', 'Mir7047', 'Stc2', 'Tex13d', 'Gm12305', 
  'Krt81', 'Igkj1', 'Gm20658', 'Slc2a6', 'Gm34703', 'Igkv3-2', 'Krt17', 
  'Vwde', 'Mef2b', 'Atp1b1', 'Reep1', 'Cxxc5', 'Pou2af1', 'Sostdc1', 
  'Vat1l', 'Ctsl', 'Krt83', 'Dnase1l3', 'Krt6b', 'Gm8075', 'Padi4', 
  'Gm56828', 'Gm45453', 'Gm12534', 'Il21', '4930562D21Rik', 'Dmwd', 
  'Igkj2', 'Gm11730', 'Il13ra1', 'Gm14718', 'Cebpa', 'Igkj5', 'Igkc', 
  'Vdr', 'Ppp1r14b', 'Anxa3', 'Klrb1a', 'Krt86', 'Tmem176a', 'Gm47828', 
  'Gm9885', 'ENSMUSG00000115869', 'Tmem176b', 'Pih1d2', 'Gm57428', 'Art2a', 
  'Kctd15', 'Rnf39', 'Pax5', 'Kcnq1', 'Serpina9', 'Sbk2', 'Vipr2', 
  'Gm14377', 'Fam20a', 'Il4', 'Coq8a', 'Meox1', 'Prss50', 'Gstm5', 
  'Tuba8', 'Arc', 'Spsb1', 'Igkj4', 'ENSMUSG00000116173', 'Gpr35', 
  'Coro2b', 'Gna14', 'Mir7080', 'Cnga1', 'Rnf144a', 'Cxcr5', 'Stfa3', 
  'Zfp768', 'Ier5l', 'Atp6v1g3', 'Slc16a3', 'Maged1', 'Rhov', 'Chn1os1', 
  'Cstad', 'Cfap300', 'Gm49925', 'Prx', 'Gm57070', 'Ndrg4', 'Gm7332', 
  'Cd22', 'Tmcc3', 'Tmem121', 'Igf2bp2', 'Il1r2', 'Nanos1', 'Tubb6', 
  'Slc37a2', 'Bcl6', 'Gm49709', 'Gm26686', 'Slc6a9', 'Il1r1', 'Gm29439', 
  'Dapk2', 'Cpne7', 'Tpi1', '9530085L11Rik', 'Gm28402', 'Rasd1', 'Apoe', 
  'Ltbr', 'Ak4', 'Rasgrf1', 'Ccdc80', 'Hap1', 'Fam83g', 'Olr1', 
  'Col16a1', 'Stx11', 'Gm45847', 'Kirrel3', 'Gm44511', 'Fam43a', 'Aldoc', 
  'Hif1a', 'H2-Q3', 'Gm13070', 'Ecel1', 'Smox', 'Il23r', 'Pgam2', 
  'Ccdc120', 'Chn1', 'Tpi-rs11', 'H1f5', 'Tmem107', 'Tox2', 'Gm55836', 
  'Rubcnl', 'Fcmr', 'Gm11946', 'Tmem38a', 'Klrb1c', 'Arnt2', 
  'ENSMUSG00000110291', 'Pou2af3', 'Gab2', 'Ntf5', 'Nrgn', 'Grtp1', 
  'Tpi-rs10', 'Oaf', 'Gm8767', 'Smtn', 'BC037039', 'Ptrh1', 'Cox7a1', 
  'Gm12565', 'Gm46961', 'Epdr1', 'Anxa2', 'Pdcd1', 'Cdk5r1', 'Tubb2a', 
  'Lrfn4', 'Gpr153', 'Gm49708', 'Galnt9', 'Kdelr3', 'Ntrk3', 'Gm15283', 
  'Sccpdh', 'Abcc3', 'Gm30564', 'Nat14', 'Wdr54', 'Mageh1', 'Gm13528', 
  'Dram1', 'Adss1', 'Susd2', '1700001O22Rik', 'Lratd1', 'Gm15856', 
  'Gm42031', 'Tmem26', 'Plxnb2', 'Ablim2', 'Zfp383', 'Slc16a10', 'H2-Q2', 
  'Rnf157', 'Marcksl1', 'Lamp1', 'Gna13', 'Zcchc12', 'Pard6g', 'Fah', 
  'Flrt2', 'Gm15340', 'Siah3', 'Crppa', 'Dok3', 'Mturn', 'Prxl2b', 
  'Lmo4', 'Prss2', 'Snn', 'Chn1os3', 'Syt5', 'Gm6992', 'Cd9', 'Aldoa-ps4', 
  'Mir3547', 'Spint1', 'Pnck', 'Ica1l', 'Smco4', 'Deup1', 'Micall2', 
  'Fam131a', 'C030013C21Rik', 'Tmie', 'Rnf128', 'Chd9', 'Slc35d3', 
  'Gm57263', 'Rnf138rt1', 'Shtn1', 'Ccdc126', 'Dap', 'Zbtb47', 'Gm43058', 
  'Slc26a11', 'Lpar3', 'Krt87', 'Plekhg3', 'Trav7d-2', 'S1pr2', 'Cap2', 
  'Gm11696', 'Shcbp1', 'Evi2a', 'Baiap3', 'Ighd4-1', 'Dennd2d', 'Lzts3', 
  'Gm16439', 'Asb2', 'Fam222a', 'Fam217b', 'Tshz2', 'Plekho1', 'Zfp580', 
  'Bcar1', 'Rapgef5', 'Tsc22d1', 'Liph', 'Rhbdf1', 'Lig1', 'Nfe2', 
  'Reep2', 'Trav7-2', 'Tmc3', 'Nfia', 'Pim2', 'Lrp1', 'Atp6v0e2', 
  'Gm6316', 'Gm7862', 'Slc7a10', 'Dync2li1', 'Egln3', 'Ddc', 'Chchd10', 
  'C330013E15Rik', 'Gm56640', 'C030005K06Rik', 'Setmar', 'Morn2', 'Palld', 
  'Pgam1', 'Icam4', 'Trbv30', 'Gm10059', 'Gm26728', 'Jazf1', 'Pgam1-ps2', 
  'Aldoa', 'Chac2', 'Cxcr4', 'Ripk4', 'Grhpr', 'Trbv12-1', 'Slc9a9', 
  '1810008B01Rik', 'Msrb3', 'Rapsn', 'Gm45507', 'Gm9247', 'Gm8666', 
  'Aldoart1', 'Ighj1', 'Trerf1', 'Stat4', '2010007H06Rik', 'Gm3222', 
  'Pde3b', 'St3gal3', 'D830050J10Rik', 'Myh3', 'Gm29667', 'Slc5a10', 
  'Serpinf1', 'Nab1', 'Psat1', 'Flnb', 'Raf1', 'Gm34316', 'Traj57', 
  'Hsp25-ps1', 'Gm5276', 'Rassf6', 'Pak1', 'Tlcd3b', 'Ikzf3', 'Pgk1-rs7', 
  'Ngly1', '2010204K13Rik', 'Tmem220', 'Mif-ps6', 'Slc43a1', 'Gm13339', 
  'Cisd1', 'Trbv31', 'Nphp1', 'Thnsl2', 'Npdc1', 'Gm3534', 'Ms4a6d', 
  'Dgki', 'Cd68', 'Ankrd37', 'Ltbp4', 'Tmem256', 'Gm31616', 'Gm49180', 
  'Trav4-4-dv10', 'Spock2', 'Hpcal1', 'Ptprf', 'Gm5537', 'Gm49673', 
  'Rnaset2a', '9930022D16Rik', 'Gm6532', 'Jdp2', 'Stard10', 'Cc2d2a', 
  'Dhrs1', 'Sh2d1a', 'Gm49721', 'Rnaset2b', 'Epb42', 'Ccdc88a', 'Sec16b', 
  'Ncaph', 'Kras', 'Mif', 'Ptpn11', 'Cdc25b', 'Gm15191', 'Rnf227', 
  'Gm4609', 'Trav4d-4', 'Bdh1', 'Gm11454', 'Gm47942', 'Zc2hc1c', 
  'Rasl11a', 'Clybl', 'Optn', 'Rflna', 'Fgf2', 'Pcdhgc3', 'Hmgn1', 
  'Mif-ps4', 'Gm867', 'Pkig', 'Avpi1', '1810055G02Rik', 'Gapdh-ps15', 
  'Pfkp', 'Pkm', 'Gm10291', 'Fam81a', 'Itgb5', 'Luzp1', 'Hmox1', 
  'Gstt3', 'Pgk1', 'Gm2451', 'Gm7336', 'Gm6560', 'Spata24', 'Acy3', 
  'Gapdhrt', 'Rap1gap', 'Bmf', 'Gm2445', '2010004M13Rik', 'Gm2574', 
  'Cstb', 'Rgs10', 'Tcf7', '0610009L18Rik', 'Spsb2', 'Gm10293', 
  'Gapdh-ps16', 'Timp2', 'Gm2606', 'Tbc1d4', 'Gm16302', 'Ankrd9', 
  'Serp2', '1110065P20Rik', 'Slc7a7', 'Nenf', 'Elapor1', 'Cited2', 
  'Lrp3', 'Gm10359', 'Eea1', 'Gm48952', 'S100a1', 'Gm13292', 'Gm12033', 
  'Tspan3', 'Hspa12a', 'Pkdcc', 'Syce2', 'D430019H16Rik', 'Man1c1', 
  'Nrbp2', 'Pcdhga9', 'Pcdhga2', 'Plek', 'Gm9790', 'Gpm6b', 'Rabl2', 
  'Gm16470', 'Gm47230', 'Fkbpl', 'B9d1', 'Gm10284', 'Gm13464', 
  'Pcdhga10', 'Higd1a', 'Ighd', 'Ddx28', 'Gm12671', 'Tnfaip8', 'Gm14845', 
  'Il1rl2', 'Cfap157', 'Nhsl1', 'Npnt', 'Pcdhga3', 'Tg', 'Gm5138', 
  'Tmem38b', 'Gm57504', 'Pfkl', 'C1qtnf4', 'Mir692-2', 'Smim3', 
  'Trav4n-4', 'Pcdhga6', 'Galnt2', 'Spcs1', 'Gm5559', 'Hey1', 'Dync2i2', 
  'Hspa2', 'Rcan1', 'Ccdc28b', 'Gm12070', 'Gm2546', 'Gapdhrt2', 
  'Pcdhgb8', 'Pcdhgb2', 'Cd40lg', 'Tgm2', 'Pierce2', 'Gm48067', 
  'Tspan6', 'Trappc2b', 'Gna12', 'Ehd1', 'Susd3', 'Dus2', 'Mir5114', 
  'Gfra1', 'Nudt17', 'Gm39556', 'Cyb561', 'Mtln', 'Lgalsl', 'Pcdhgb1', 
  'Pcdhga1', 'Gm20441', 'Tspan5', 'Lag3', 'Fez1', 'Gm16374', 
  'Cdc42bpa', 'Gm53055', 'Pcdhgb7', 'Ift57', 'Krt222', 'Dab2ip', 
  'Muc16', 'Pcdhgb4', 'Gm12537', 'Gm13394', 'Scd2', 'Mkrn2', 'Gm10566', 
  'ENSMUSG00000100334', 'Arl6', 'Bnip3', 'Pcdhga8', 'Pcdhga4', 'Pcdhgc5', 
  'Gm14760', 'ENSMUSG00000110647', 'Pigbos1', 'Map7', 'Tnfsf14', 
  'Pcdhgb5', 'Pcdhga7', 'Cltb', 'Fkbp2', 'Mrpl54', 'Arap2', 'Btla', 
  'AB010352', 'Klhl4', 'Samd14', 'Gm3219', 'Pex11a', 'Uqcc2', 'Gaa', 
  'Rcl1', 'Tnfrsf8', 'Abhd4', 'Gm13882', 'Gm32702', 'Ghdc', 'Gm12164', 
  'Gm38182', 'Ift22', 'Lrrc42', 'Lamp2', 'Gm16120', 'Trav21-dv12', 
  'Gm37759', 'Gm16272', 'Gadd45a', 'Slc25a10', 'Fth1-ps', 'Gm49759', 
  'Gm4742', 'Pcdha4b', 'Ryk', 'Cmss1', 'Pcdhga5', 'Atcay', 'Gm55884', 
  'Rab5if', 'Fam162a', 'Ces2c', '1700017B05Rik', 'Chpt1', 'Gm4691', 
  'Ppic', 'Klf7', 'Clip3', 'Pigyl', 'Pdlim7', 'Rab20', 'Gm56536', 
  'Uqcr10', 'Ctsz', 'Cyfip1', 'Gm12286', 'Arl2', 'Gm44616', 'Gm55175', 
  'Pex7', 'Mrpl34', 'Ndufc1', 'Cfap418', 'Nbn', 'Ube2srt', 'Malt1', 
  'Gm49735', 'Adam33', '2210408F21Rik', 'Mir8097', 'Rgs11', 'Ly96', 
  'Rhbdd3', 'Renbp', 'Kif3a', 'Mcub', 'Kctd11', 'Gm12727', 'Gm10481', 
  'Gm14455', 'Mmp11', 'Lgmn', 'Pcdhga11', 'Pcdhgb6', 'Ces2d-ps', 
  'Lnx2', 'Gm10252', 'Lrp2bp', 'Ndufaf2', 'Gm14017', 'Prxl2a', 'Dctpp1', 
  'Csgalnact1', 'Slc35e4', 'Susd4', 'Pcdhgc4', 'Vcf2', 'Btf3l4b', 
  'Tceal9', 'Trav14d-2', 'Pxmp2', 'Per2', 'Rpusd3', 'Zdhhc24', 
  'Trav7-3', 'St3gal5', 'Gcat (chr15) 1', 'Pcdhga12', 'Gnptab', 'Msra', 
  'Lyst', 'Gatd3a', 'Ece1', 'Grcc10', 'Gm15743', 'Gm48249', 'Ndufs5', 
  'Mtmr7', 'Ralgps1', 'Ext1', 'Lmnb2', 'Gm13453', 'Praf2', 'Trav7-4', 
  'Tle5', 'Ftl2-ps', 'D17H6S56E-5', 'Ftl1', 'Zfp704', 'Gm9234', 'Fmc1', 
  'Tmem218', 'Gm5884', 'Gcat (chr15) 2', 'Supt3', 'Alas1', 'Fut8', 
  'Dbi', 'Hsd11b1', 'Cox8a', 'Gm56125', 'Wdpcp', 'Ftl1-ps2', 'Gm56058', 
  'Mzt2', '2510009E07Rik', 'Ddt', 'Ldhb-ps', 'Pptc7', 'Ndufb2', 
  'Ptpn5', 'Hmces', 'Max', '4930506C21Rik', 'Enpp2', 'Gm16638', 
  'Dpm3', 'Gm56670', 'Aldh7a1', 'Nme7', 'Gpr155', 'Gm7204', 'Tpd52', 
  'Mphosph6', 'Vamp5', 'Gm15590', 'Itprip', 'Trbv12-2', 'Abtb2', 
  'Gm45234', 'Itk', 'Ogfod3', 'Gm19705', 'Rbbp9', 'Gm15720', 
  'Slc12a8', 'Gm6419', 'Gm7099', 'Pomt1', 'B4gat1', 'Galk1', 'Mpc2', 
  'Sdf2l1', 'Mir692-3', 'Rab11a', 'Gm47428', 'Zap70', 'Ftl1-ps1', 
  'Mxd3', 'Sqor', 'Chn2', 'Cemip2', 'Gm21399', 'Atp5if1', 'Cdk2ap2', 
  'B230217C12Rik', 'Zfpm1', 'Npcd', 'Slc24a3', 'Adat2', 'Gm45315', 
  'Gm8242', 'Arl3', 'Cisd3', 'Idh2', 'Ldlrap1', 'Grn', 'Gm7926', 
  'Gm36738', 'Rsph1', 'Gm11960', 'Gm14251', 'Gpr19', 'Errfi1', 'Alg2', 
  'Cmc2', 'Pgrmc2', 'Dag1', 'Itgb3bp', 'Prg4', 'Atp5mc1', 'Fhip1a', 
  'Nsg2', 'Tpgs1', 'Cep43', 'Ndufs6', 'Atp5f1e', 'Bcl2a1d', 'Atp6v1g1', 
  'Ldhb', 'Prdx1', 'Tbc1d19', 'Smim24', 'Tmt1a', 'Znhit2', 'Gm49711', 
  'Ankrd6', 'Dnajc30', 'Inafm2', 'Cyp4f16', 'Atp5me', 'Gabarapl1', 
  'P4ha1', 'Mrpl51', 'Gm4708', 'Ndufa5', 'Fkbp5', 'Slc25a39', 'Il6st', 
  'Rab39b', 'Golm2', 'Cacna1s', 'Gm2614', 'Pard6a', 'Ptms', 'Klf4', 
  'Tmod1', 'Romo1', 'Ndufs5-ps', 'Por', 'Smdt1', 'Ndufa1', 'Cd3d', 
  'Gm8798', 'Gm6054', 'Gm29718', 'P3h1', 'Ptk2', 'Ifi30', 'Siva1', 
  'Dusp14', 'Trbv15', 'Phpt1', 'Gm21981', 'Slco3a1', 'Uqcr11', 
  'Ndufb11', 'Commd1b', 'Cd52', 'Gm9791', 'Gm44280', 'Nme6', 'Sh3tc1', 
  'Tomm6os', 'Mpc1', 'Ublcp1', 'Tmem106c', 'Fam216a', 'Gapdh', 
  'Tomm6', 'Gsn', 'Trim8', 'Gm10039', 'Polr2g', 'Angptl2', 'Gmfg-ps', 
  'Bcl2a1b', 'Batf', 'Srgn', 'Gm12167', 'Mpst', 'Gm18194', 'Ift122', 
  'Card19', 'Cox19', 'Tmem242', 'Acot13', 'Ppfibp1', 'Gzf1', 
  'Gm16418', 'Mpc1-ps', 'Ndufa12-ps', 'Isyna1', 'Timm13', 'Ehd3', 
  'Ndufa2', 'Gpx4-ps2', 'Pdia6', 'Cacna1d', 'Ethe1', 'Ndufaf8', 
  'Fcrl1', 'Chchd1', 'Gpx4', 'Impa2', 'Gm28513', 'Lsm10', 'Gm4459', 
  'Ccdc124', 'Nfatc2', 'Atp6v1f', 'Vsir', 'Rgs16', 'Gm46416', 'Eno2', 
  '2810039B14Rik', 'Scand1', 'Cttn', 'Pam16l', 'Fam241b', 'Pyurf', 
  'Nutf2-ps2', 'Tdrd3', 'Hmbs', 'Usp6nl', 'Prmt3', 'Atp6v0d1', 
  'Gramd2b', 'Trappc1', 'Cox17', 'Txndc17', 'Hcst', 'Uqcrq', 
  'Ndufs8', 'Eno1', 'Cox6b1', 'Tigit', 'Gm4735', 'Slc25a5', 'Ctsb', 
  'Prrg1', 'Gm8971', '2200002D01Rik', 'Sac3d1', 'Zswim4', 'Isoc2b', 
  'Ndufb4b', 'Ndufb1', 'Sdhc', 'Cdh23', 'Yif1b', 'Atp6v0c-ps2', 
  'H2az2', 'Gpx1', 'Gm2991', 'Gm7774', 'Dynll2', 'Cenpb', 'Il9r', 
  'Nfic', 'Gm9349', 'Nudt14', 'Fut11', 'Adissp', 'Sgsh', 'Gm11802', 
  'Gm12999', 'Wdfy1', 'Tmem9', 'Sufu', 'Manf', 'Elob', 'Sf3b5', 
  'Timm17b', 'Mrps6', 'Gm10250', 'Slc25a4', 'Mapre2', 'Gm57050', 
  'Cops6', 'Eno1b', 'Pfn1', 'Tmem88', 'Acyp1', 'Cgrrf1', 'Aldh4a1', 
  'Dhrs3', 'Timm8b', 'Gtf2h5', 'Emc10', 'Rsu1', 'Mthfsl', 'Qng1', 
  'Selenow', 'Gltp', 'Sting1', 'Pmm1', 'Znrd2', 'Prkrip1', 'Stk39', 
  'Anapc13', 'Mrps11', 'Anapc11', 'Ndufb6', 'Pck2', 'Tma7-ps', 
  'Cox14', 'Art2b', 'Gm20538', 'Gm12481', 'Fam221a', 'Med29', 
  'Tm2d1', 'Plxnb1', 'Gm16098', 'Ndufa12', 'Mmp24os1', 'Gm55635', 
  'Cbr1', 'Amz2', 'Ube2a', 'Tma7', 'Atraid', 'Mrpl42', 'Tnfrsf26', 
  'Id3', 'Micos10', 'Tasp1', 'Cox6a1', 'Fam221b', 'Coq7', 'Coa6', 
  'Dnajc12', 'Ficd', 'Polr2i', 'Snx10', 'Ncbp2as2', 'Ybx3', 'Cenpx', 
  'Mrpl14', 'Naprt', 'Gstt2', 'Gpi-ps', 'Ndufb9', 'Ppt1', 'Gm13340', 
  'Myo1f', 'Tox', 'Ptpn1', 'Spata13', 'Zswim9', 'Glt8d1', 'Tnf', 
  'Hexim1', 'Actg-ps1', 'Dpp7', 'Trmt112', 'Kansl1l', 'Pfdn1', 
  'Mrps21', 'Il6ra', '1810009A15Rik', 'Adprh', 'Ndufb8', 'Rnh1', 
  'Psmd8', 'Hacd3', 'Trac', 'Gm20650', 'Elmo3', 'Slc41a3', 'Pcyox1', 
  'Cdpf1', 'Gng5', 'Ggt7', 'Mrpl58', 'Slc25a1', 'Icam2', 'Sptlc1', 
  'Tmem135', 'St3gal1', 'Mrpl28', 'Mettl26', 'Pgm1', 'Gm49416', 
  'Ndufa3', 'Abhd8', 'Ech1', 'Fis1', 'Map2k3', 'Prkcq', 'Oaz1-ps', 
  'Ighm', 'Mmp24', 'Lpp', 'Cfap298', 'Pfn2', 'Carhsp1', 'Mrpl41', 
  'Gm48228', 'H2aj', 'Ppme1', 'Gm49356', 'Tor2a', 'Derl1', 'mt-Rnr2', 
  'Gadd45gip1', 'Higd2a', 'Lbhd1', 'Sod2', 'Lsm4', 'Ndufb7', 
  'Zwint', 'Psmb6', 'Ephx1', 'Repin1', 'Ndufab1-ps', 'Rab2b', 
  'Als2cl', 'Tmem223', 'Gm14270', 'Jagn1', 'Tmsb10b', 'Hypk', 
  'Sirt2', 'Ndufa7', 'Tpp1', 'Arrb2', 'Ndufv2', 'Fyn', 'Arxes2', 
  'Ndufab1', 'Znhit1', 'Thap4', 'Smim12', 'Nudt19', 'Trappc6a', 
  'Abcb9', 'Coa3', 'D8Ertd738e', 'Ddx41', 'Oaz1', 'Tmed9', 'Pfdn6', 
  'Rce1', 'Pin1', 'Ndufb10', 'Gm21983', 'Rab4b', 'Eif6', 'Ppt2', 
  'Selenok-ps5', 'Timm22', 'Mafg', 'Egln2', 'Alad', 'Scamp4', 
  'Cbx6', 'Ubac2', 'Med28', 'AI467606', 'Vamp8', 'Gm29216', 
  'Rad9b', 'Hes6', 'Rabggta', 'Lamtor1', 'Sra1', 'Jak2', 'Npm3-ps1', 
  'Gpr89', 'Rab27a', 'St6gal1', 'Pld3', 'Ap5b1', 'Lrrc20', 'Ppie', 
  'Plekhj1', 'Psmb3', 'Gm49322', 'Kcnn4', 'Rpl10', 'Gtf2i', 
  'Slc2a1', 'Mrps24', 'Capns1', 'Gm8325', 'Dgkz', 'Tmco3', 'Gipc1', 
  'Tmx4', 'Szrd1', 'P2rx4', 'Ube2g2', 'Tmem219', 'Clpp', 'Tfe3', 
  'Matk', 'Evl', 'Mrpl57', 'Tomm40', 'Atp6v0b', 'Ube2v1', 'Ubtf', 
  'Map3k11', 'Med15', 'Uap1l1', 'Plekhm1', 'Gm16069', 'Bcl2l13', 
  'Atp9a', 'Agpat3'
)

# Consiglio: Se la lista è molto lunga, considera di prendere solo i primi N geni top
 #my_pos_genes_top <- my_pos_genes[1:100]

# lista per AUCell
gene_set <- list(Pos_Module = my_pos_genes)

# punteggio AUCell 
library(AUCell)

expr_matrix <- GetAssayData(sub, layer = "data") # Seurat v5
cells_rankings <- AUCell_buildRankings(expr_matrix, plotStats = FALSE)
cells_AUC <- AUCell_calcAUC(gene_set, cells_rankings)

#  punteggio ai metadata
sub$Pos_Signature_Score <- as.numeric(getAUC(cells_AUC)["Pos_Module", ])

sub <- AddModuleScore(
  object = sub,
  features = list(my_pos_genes), # <- FONDAMENTALE: la lista!
  name = "Pos_Signature_Score"
)

tail(colnames(sub@meta.data), 1)

# Clone analisis delle cellule cd22
# "Pos_Signature_Score1"
library(ggplot2)

FeaturePlot(sub, features = "Pos_Signature_Score1", label = T, label.color = "white", reduction = "umap_harmony") & 
  scale_color_viridis_c(option = "magma")

VlnPlot(sub, features = "Pos_Signature_Score1", cols = mypal) 


library(dplyr)
library(dplyr)

table(sub$harmony_0.35)

# controllo negativo sul cluster 3
neg_control_scores <- sub$Pos_Signature_Score1[sub$harmony_0.35 == "3"]


# percentile alto ( 99°) del controllo negativo
 #soglia <- quantile(neg_control_scores, 0.99)
 soglia <- quantile(neg_control_scores, 0.95)
 
# Applico la soglia a TUTTE le cellule
sub$Modulo_Espresso <- sub$Pos_Signature_Score1 > soglia

table(sub$Modulo_Espresso, sub$harmony_0.35)

df_clusters <- sub@meta.data %>% 
  filter(harmony_0.35 %in% c("1", "2", "4"))

tabella_riassunto <- df_clusters %>% 
  group_by(harmony_0.35) %>% 
  summarise(
    Cellule_Totali = n(),
    Modulo_Positive = sum(Modulo_Espresso == TRUE),
    Modulo_Negative = sum(Modulo_Espresso == FALSE),
    Perc_Positive = round((Modulo_Positive / Cellule_Totali) * 100, 2)
  )

print(tabella_riassunto)
library(ggplot2)

ggplot(tabella_riassunto, aes(x = factor(harmony_0.35), y = Perc_Positive, fill = factor(harmony_0.35))) +
  geom_col(width = 0.6) +
  geom_text(aes(label = paste0(Perc_Positive, "% (", Modulo_Positive, "/", Cellule_Totali, ")")), 
            vjust = -0.5, size = 4) +
  theme_minimal() +
  labs(
    #title = "Percentuale di cellule Modulo-Positive nei cluster 1, 2 e 4",
    x = "Cluster (harmony_0.35)",
    y = "% Cellule Positive",
    fill = "Cluster"
  ) +
  ylim(0, 100)

meta_clonotype <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  # Mantiene SOLO le cellule sopra soglia (Modulo_Espresso == TRUE), in tutti e tre i cluster
  filter(Modulo_Espresso == TRUE) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "Cd22_TFR",
      harmony_0.35 == "2" ~ "Cd22_TFH",
      harmony_0.35 == "4" ~ "Cd22_exTFR"
    ),
    sample = .data[[select_col]]
  )

table(meta_clonotype$harmony_0.35)

# 
filtered_clones <- meta_clonotype %>%
  filter(cloneSize != "Single (0 < X <= 1)")
top_clones_all <- unique(filtered_clones$CTstrict)

clone_rep_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, orig.ident, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(rep_clust = paste0(orig.ident, "_", population))

clone_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") 
order_rep <- c(
  "Clone_CTstrict",
  "WT_1_Cd22_TFR", "WT_2_Cd22_TFR",
  "WT_1_Cd22_TFH", "WT_2_Cd22_TFH",
  "WT_1_Cd22_exTFR", "WT_2_Cd22_exTFR"
)
order <- c(
  "Clone_CTstrict",
  "Cd22_TFR",
  "Cd22_TFH",
  "Cd22_exTFR"
)
top50_matrix_table_rep <- clone_rep_cluster_counts %>%
  dplyr::select(CTstrict, rep_clust, n_cells) %>%
  pivot_wider(
    names_from = rep_clust,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict)%>%
  dplyr::select(any_of(order_rep), everything())
top50_matrix_table <- clone_cluster_counts %>%
  dplyr::select(CTstrict, population, n_cells) %>%
  pivot_wider(
    names_from = population,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict)%>%
  dplyr::select(any_of(order), everything())


# Anteprima a schermo
print(head(top50_matrix_table))
write.csv(top50_matrix_table, "tables/expanded_Clones_Per_Population_cd22signature.csv", row.names = FALSE)
write.csv(top50_matrix_table_rep, "tables/expanded_Clones_Per_Population_By_Replicate_cd22signature.csv", row.names = FALSE)


# 1. Filtra i cloni non-singoletti
filtered_clones <- meta_clonotype %>%
  filter(cloneSize != "Single (0 < X <= 1)")

# 2. Crea la lista dividendo i cloni per popolazione
venn_list_expanded <- split(filtered_clones$CTstrict, filtered_clones$population)

# 3. Rimuovi i duplicati all'interno di ciascuna popolazione della lista
venn_list_expanded <- lapply(venn_list_expanded, unique)

library(ggvenn)

mypalette <- c(
  "Cd22_TFR" = "#FF70A6", # Rosa Fragola
  "Cd22_TFH"         = "#FF9770", # Mandarino/Albicocca
  "Cd22_exTFR"       = "#70E000"  # Verde Mela
)

# 2. Generazione del Diagramma di Venn con palette custom e testo ingrandito
ggvenn(
  venn_list_expanded, 
  fill_color = unname(mypalette[names(venn_list_expanded)]), # Applica i colori mantenendo l'ordine dei gruppi
  stroke_size = 0.5, 
  set_name_size = 6,  # Dimensione dei nomi delle popolazioni (es. TFH, exTFR)
  text_size = 5,
  show_percentage = F# Dimensione dei conteggi numerici/percentuali nelle intersezioni
) + 
  ggtitle("Clonal Overlap of Expanded TCRs Cd22+") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16) # Titolo ingrandito e centrato
  )

# "Pos_Signature_Score1" - NEGATIVE SET
library(ggplot2)
library(dplyr)

# (FeaturePlot, VlnPlot e calcolo soglia/Modulo_Espresso restano invariati,
#  non serve rifarli se sub$Modulo_Espresso è già stato calcolato)

meta_clonotype_neg <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  # Mantiene SOLO le cellule sotto soglia (Modulo_Espresso == FALSE), in tutti e tre i cluster
  filter(Modulo_Espresso == FALSE) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "Cd22_TFR_neg",
      harmony_0.35 == "2" ~ "Cd22_TFH_neg",
      harmony_0.35 == "4" ~ "Cd22_exTFR_neg"
    ),
    sample = .data[[select_col]]
  )

table(meta_clonotype_neg$harmony_0.35)

# 
filtered_clones_neg <- meta_clonotype_neg %>%
  filter(cloneSize != "Single (0 < X <= 1)")
top_clones_all_neg <- unique(filtered_clones_neg$CTstrict)

clone_rep_cluster_counts_neg <- meta_clonotype_neg %>%
  filter(CTstrict %in% top_clones_all_neg) %>%
  group_by(CTstrict, orig.ident, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(rep_clust = paste0(orig.ident, "_", population))

clone_cluster_counts_neg <- meta_clonotype_neg %>%
  filter(CTstrict %in% top_clones_all_neg) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") 

order_rep_neg <- c(
  "Clone_CTstrict",
  "WT_1_TFR_neg", "WT_2_TFR_neg",
  "WT_1_TFH_neg", "WT_2_TFH_neg",
  "WT_1_exTFR_neg", "WT_2_exTFR_neg"
)
order_neg <- c(
  "Clone_CTstrict",
  "Cd22_TFR_neg",
  "Cd22_TFH_neg",
  "Cd22_exTFR_neg"
)

top50_matrix_table_rep_neg <- clone_rep_cluster_counts_neg %>%
  dplyr::select(CTstrict, rep_clust, n_cells) %>%
  pivot_wider(
    names_from = rep_clust,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order_rep_neg), everything())

top50_matrix_table_neg <- clone_cluster_counts_neg %>%
  dplyr::select(CTstrict, population, n_cells) %>%
  pivot_wider(
    names_from = population,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order_neg), everything())

# Anteprima a schermo
print(head(top50_matrix_table_neg))
write.csv(top50_matrix_table_neg, "tables/expanded_Clones_Per_Population_cd22signature_NEG.csv", row.names = FALSE)
write.csv(top50_matrix_table_rep_neg, "tables/expanded_Clones_Per_Population_By_Replicate_cd22signature_NEG.csv", row.names = FALSE)


venn_list_expanded_neg <- split(filtered_clones_neg$CTstrict, filtered_clones_neg$population)

venn_list_expanded_neg <- lapply(venn_list_expanded_neg, unique)

library(ggvenn)

mypalette_neg <- c(
  "Cd22_TFR_neg"   = "#FF70A6", # Rosa Fragola
  "Cd22_TFH_neg"   = "#FF9770", # Mandarino/Albicocca
  "Cd22_exTFR_neg" = "#70E000"  # Verde Mela
)

ggvenn(
  venn_list_expanded_neg, 
  fill_color = unname(mypalette_neg[names(venn_list_expanded_neg)]),
  stroke_size = 0.5, 
  set_name_size = 6,
  text_size = 5,
  show_percentage = F
) + 
  ggtitle("Clonal Overlap of Expanded TCRs Cd22-") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

# Subset POSITIVO
sub_pos <- subset(
  sub,
  subset = Modulo_Espresso == TRUE
)

# Subset NEGATIVO
sub_neg <- subset(
  sub,
  subset = Modulo_Espresso == FALSE
)

# Controllo rapido dimensioni
table(sub_pos$harmony_0.35)
table(sub_neg$harmony_0.35)

v1<- VlnPlot(sub_pos, features = "Cd22", group.by = "harmony_0.35", cols = mypal) & ggtitle("Expression Cd22 in subset cd22+")
v2 <- VlnPlot(sub_neg, features = "Cd22", group.by = "harmony_0.35", cols = mypal)  & ggtitle("Expression Cd22 in subset cd22-")
v1/v2



# script rifatto per salvare tutto
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(ggvenn)
library(patchwork)

output_dir <- "/home/olgalanzetta/Documenti/KW13902_JHu/Publication_plot"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

tables_dir <- "/home/olgalanzetta/Documenti/KW13902_JHu/WT_analysis/tables"
if (!dir.exists(tables_dir)) {
  dir.create(tables_dir, recursive = TRUE)
}

if (!exists("select_col")) select_col <- "condition"

# ==============================================================================
# ANALISI POS_SIGNATURE_SCORE1 E SOGLIATURA
# ==============================================================================

p_feat <- FeaturePlot(sub, features = "Pos_Signature_Score1", label = TRUE, label.color = "white", reduction = "umap_harmony") & 
  scale_color_viridis_c(option = "magma")

#ggsave(filename = file.path(output_dir, "01_FeaturePlot_Pos_Signature_Score1.pdf"), plot = p_feat, width = 7, height = 6, dpi = 300)
#ggsave(filename = file.path(output_dir, "01_FeaturePlot_Pos_Signature_Score1.png"), plot = p_feat, width = 7, height = 6, dpi = 300)

p_vln_score <- VlnPlot(sub, features = "Pos_Signature_Score1", cols = mypal)

#ggsave(filename = file.path(output_dir, "02_VlnPlot_Pos_Signature_Score1.pdf"), plot = p_vln_score, width = 7, height = 5, dpi = 300)
#ggsave(filename = file.path(output_dir, "02_VlnPlot_Pos_Signature_Score1.png"), plot = p_vln_score, width = 7, height = 5, dpi = 300)

neg_control_scores <- sub$Pos_Signature_Score1[sub$harmony_0.35 == "3"]
soglia <- quantile(neg_control_scores, 0.95)

sub$Modulo_Espresso <- sub$Pos_Signature_Score1 > soglia

df_clusters <- sub@meta.data %>% 
  filter(harmony_0.35 %in% c("1", "2", "4"))

tabella_riassunto <- df_clusters %>% 
  group_by(harmony_0.35) %>% 
  summarise(
    Cellule_Totali = n(),
    Modulo_Positive = sum(Modulo_Espresso == TRUE),
    Modulo_Negative = sum(Modulo_Espresso == FALSE),
    Perc_Positive = round((Modulo_Positive / Cellule_Totali) * 100, 2)
  )

print(tabella_riassunto)

p_bar_perc <- ggplot(tabella_riassunto, aes(x = factor(harmony_0.35), y = Perc_Positive, fill = factor(harmony_0.35))) +
  geom_col(width = 0.6) +
  geom_text(aes(label = paste0(Perc_Positive, "% (", Modulo_Positive, "/", Cellule_Totali, ")")), 
            vjust = -0.5, size = 4) +
  theme_minimal() +
  labs(
    x = "Cluster (harmony_0.35)",
    y = "% Cellule Positive",
    fill = "Cluster"
  ) +
  ylim(0, 100)

#ggsave(filename = file.path(output_dir, "03_Barplot_Perc_Positive_Clusters.pdf"), plot = p_bar_perc, width = 6, height = 5, dpi = 300)
#ggsave(filename = file.path(output_dir, "03_Barplot_Perc_Positive_Clusters.png"), plot = p_bar_perc, width = 6, height = 5, dpi = 300)


# ==============================================================================
# CLONE ANALYSIS - SET POSITIVO (Cd22+)
# ==============================================================================

meta_clonotype <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  filter(Modulo_Espresso == TRUE) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "Cd22_TFR",
      harmony_0.35 == "2" ~ "Cd22_TFH",
      harmony_0.35 == "4" ~ "Cd22_exTFR"
    ),
    sample = .data[[select_col]]
  )

filtered_clones <- meta_clonotype %>%
  filter(cloneSize != "Single (0 < X <= 1)")
top_clones_all <- unique(filtered_clones$CTstrict)

clone_rep_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, orig.ident, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(rep_clust = paste0(orig.ident, "_", population))

clone_cluster_counts <- meta_clonotype %>%
  filter(CTstrict %in% top_clones_all) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") 

order_rep <- c(
  "Clone_CTstrict",
  "WT_1_Cd22_TFR", "WT_2_Cd22_TFR",
  "WT_1_Cd22_TFH", "WT_2_Cd22_TFH",
  "WT_1_Cd22_exTFR", "WT_2_Cd22_exTFR"
)
order <- c(
  "Clone_CTstrict",
  "Cd22_TFR",
  "Cd22_TFH",
  "Cd22_exTFR"
)

top50_matrix_table_rep <- clone_rep_cluster_counts %>%
  dplyr::select(CTstrict, rep_clust, n_cells) %>%
  pivot_wider(names_from = rep_clust, values_from = n_cells, values_fill = 0, values_fn = sum) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order_rep), everything())

top50_matrix_table <- clone_cluster_counts %>%
  dplyr::select(CTstrict, population, n_cells) %>%
  pivot_wider(names_from = population, values_from = n_cells, values_fill = 0, values_fn = sum) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order), everything())

write.csv(top50_matrix_table, file.path(tables_dir, "expanded_Clones_Per_Population_cd22signature.csv"), row.names = FALSE)
write.csv(top50_matrix_table_rep, file.path(tables_dir, "expanded_Clones_Per_Population_By_Replicate_cd22signature.csv"), row.names = FALSE)

# Plot 4: Venn Diagram Cd22+
venn_list_expanded <- split(filtered_clones$CTstrict, filtered_clones$population)
venn_list_expanded <- lapply(venn_list_expanded, unique)

mypalette <- c(
  "Cd22_TFR"   = "#FF70A6",
  "Cd22_TFH"   = "#FF9770",
  "Cd22_exTFR" = "#70E000"
)

p_venn_pos <- ggvenn(
  venn_list_expanded, 
  fill_color = unname(mypalette[names(venn_list_expanded)]),
  stroke_size = 0.5, 
  set_name_size = 6, 
  text_size = 5,
  show_percentage = FALSE
) + 
  ggtitle("Clonal Overlap of Expanded TCRs Cd22+") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

#ggsave(filename = file.path(output_dir, "04_Venn_Expanded_TCRs_Cd22_Pos.pdf"), plot = p_venn_pos, width = 7, height = 7, dpi = 300)
#ggsave(filename = file.path(output_dir, "04_Venn_Expanded_TCRs_Cd22_Pos.png"), plot = p_venn_pos, width = 7, height = 7, dpi = 300)


# ==============================================================================
# CLONE ANALYSIS - SET NEGATIVO (Cd22-)
# ==============================================================================

meta_clonotype_neg <- sub@meta.data %>%
  filter(harmony_0.35 %in% c("1", "2", "4")) %>%
  filter(!is.na(CTstrict)) %>%
  filter(Modulo_Espresso == FALSE) %>%
  mutate(
    population = case_when(
      harmony_0.35 == "1" ~ "Cd22_TFR_neg",
      harmony_0.35 == "2" ~ "Cd22_TFH_neg",
      harmony_0.35 == "4" ~ "Cd22_exTFR_neg"
    ),
    sample = .data[[select_col]]
  )

filtered_clones_neg <- meta_clonotype_neg %>%
  filter(cloneSize != "Single (0 < X <= 1)")
top_clones_all_neg <- unique(filtered_clones_neg$CTstrict)

clone_rep_cluster_counts_neg <- meta_clonotype_neg %>%
  filter(CTstrict %in% top_clones_all_neg) %>%
  group_by(CTstrict, orig.ident, population) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(rep_clust = paste0(orig.ident, "_", population))

clone_cluster_counts_neg <- meta_clonotype_neg %>%
  filter(CTstrict %in% top_clones_all_neg) %>%
  group_by(CTstrict, population) %>%
  summarise(n_cells = n(), .groups = "drop") 

order_rep_neg <- c(
  "Clone_CTstrict",
  "WT_1_TFR_neg", "WT_2_TFR_neg",
  "WT_1_TFH_neg", "WT_2_TFH_neg",
  "WT_1_exTFR_neg", "WT_2_exTFR_neg"
)
order_neg <- c(
  "Clone_CTstrict",
  "Cd22_TFR_neg",
  "Cd22_TFH_neg",
  "Cd22_exTFR_neg"
)

top50_matrix_table_rep_neg <- clone_rep_cluster_counts_neg %>%
  dplyr::select(CTstrict, rep_clust, n_cells) %>%
  pivot_wider(names_from = rep_clust, values_from = n_cells, values_fill = 0, values_fn = sum) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order_rep_neg), everything())

top50_matrix_table_neg <- clone_cluster_counts_neg %>%
  dplyr::select(CTstrict, population, n_cells) %>%
  pivot_wider(names_from = population, values_from = n_cells, values_fill = 0, values_fn = sum) %>%
  dplyr::rename(Clone_CTstrict = CTstrict) %>%
  dplyr::select(any_of(order_neg), everything())

write.csv(top50_matrix_table_neg, file.path(tables_dir, "expanded_Clones_Per_Population_cd22signature_NEG.csv"), row.names = FALSE)
write.csv(top50_matrix_table_rep_neg, file.path(tables_dir, "expanded_Clones_Per_Population_By_Replicate_cd22signature_NEG.csv"), row.names = FALSE)

venn_list_expanded_neg <- split(filtered_clones_neg$CTstrict, filtered_clones_neg$population)
venn_list_expanded_neg <- lapply(venn_list_expanded_neg, unique)

mypalette_neg <- c(
  "Cd22_TFR_neg"   = "#FF70A6",
  "Cd22_TFH_neg"   = "#FF9770",
  "Cd22_exTFR_neg" = "#70E000"
)

p_venn_neg <- ggvenn(
  venn_list_expanded_neg, 
  fill_color = unname(mypalette_neg[names(venn_list_expanded_neg)]),
  stroke_size = 0.5, 
  set_name_size = 6, 
  text_size = 5,
  show_percentage = FALSE
) + 
  ggtitle("Clonal Overlap of Expanded TCRs Cd22-") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))

#ggsave(filename = file.path(output_dir, "05_Venn_Expanded_TCRs_Cd22_Neg.pdf"), plot = p_venn_neg, width = 7, height = 7, dpi = 300)
#ggsave(filename = file.path(output_dir, "05_Venn_Expanded_TCRs_Cd22_Neg.png"), plot = p_venn_neg, width = 7, height = 7, dpi = 300)


# ==============================================================================
# VIOLIN PLOTS COMPARATIVI ESPRESSIONE CD22
# ==============================================================================

sub_pos <- subset(sub, subset = Modulo_Espresso == TRUE)
sub_neg <- subset(sub, subset = Modulo_Espresso == FALSE)

v1 <- VlnPlot(sub_pos, features = "Cd22", group.by = "harmony_0.35", cols = mypal) + ggtitle("Expression Cd22 in subset cd22+")
v2 <- VlnPlot(sub_neg, features = "Cd22", group.by = "harmony_0.35", cols = mypal) + ggtitle("Expression Cd22 in subset cd22-")

# Plot 6: Combined Violin Plots
p_vln_cd22_combined <- v1 / v2

#ggsave(filename = file.path(output_dir, "06_VlnPlot_Cd22_Expression_Pos_vs_Neg.pdf"), plot = p_vln_cd22_combined, width = 8, height = 8, dpi = 300)
#ggsave(filename = file.path(output_dir, "06_VlnPlot_Cd22_Expression_Pos_vs_Neg.png"), plot = p_vln_cd22_combined, width = 8, height = 8, dpi = 300)

