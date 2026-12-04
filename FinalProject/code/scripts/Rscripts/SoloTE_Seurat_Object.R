# Script for processing soloTE results from multiome data set
# Locus-level analysis
# Individual samples

# Testis from D. Melanogaster w1118 strain - 4 samples with about 32129 cells (Just during early spermatogenesis)

######################################

### Load Matrix from SoloTE and create Seurat Object
# Load libraries
library(dplyr)
library(Seurat)
library(patchwork)
library(SeuratDisk) 
library(reshape2)
library(glmGamPoi)
library(Matrix)
library(ggplot2)
#library(dittoSeq)
library(plotly)
#library(SeuratWrappers)
#library(clustree)
library(DoubletFinder)
library(monocle3)

if (!requireNamespace("remotes", quietly = TRUE)) {
install.packages("remotes")
}
remotes::install_github("mojaveazure/seurat-disk")
library(metap)

# SAMPLE 1
data1 <- Read10X('w1118_rep1_locustes_MATRIX',
                 gene.column = 2,
                 cell.column = 1,
                 unique.features = TRUE,
                 strip.suffix = FALSE)

Male_testis_sample1 <- CreateSeuratObject(data1,min.cells=5,min.features=200)

#SAMPLE 2
data2 <- Read10X('w1118_rep2_locustes_MATRIX',
                 gene.column = 2,
                 cell.column = 1,
                 unique.features = TRUE,
                 strip.suffix = FALSE)
Male_testis_sample2 <- CreateSeuratObject(data2,min.cells=5,min.features=200)

#SAMPLE 3
data3 <- Read10X('w1118_rep3_locustes_MATRIX',
                 gene.column = 2,
                 cell.column = 1,
                 unique.features = TRUE,
                 strip.suffix = FALSE)
Male_testis_sample3 <- CreateSeuratObject(data3,min.cells=5,min.features=200)

#SAMPLE 4
data4 <- Read10X('w1118_rep4_locustes_MATRIX',
                 gene.column = 2,
                 cell.column = 1,
                 unique.features = TRUE,
                 strip.suffix = FALSE)
Male_testis_sample4 <- CreateSeuratObject(data4,min.cells=5,min.features=200)



### Process Data
# Filter
Male_testis_sample1_filtered <- subset(Male_testis_sample1, subset = nFeature_RNA >= 100 & nCount_RNA >= 1000)
Male_testis_sample2_filtered <- subset(Male_testis_sample2, subset = nFeature_RNA >= 100 & nCount_RNA >= 1000)
Male_testis_sample3_filtered <- subset(Male_testis_sample3, subset = nFeature_RNA >= 100 & nCount_RNA >= 1000)
Male_testis_sample4_filtered <- subset(Male_testis_sample4, subset = nFeature_RNA >= 100 & nCount_RNA >= 1000)

# Normalize Data and Find Variable Features
Male_testis_sample1_filtered_normalized <- NormalizeData(Male_testis_sample1_filtered)
Male_testis_sample1_filtered_normalized <- FindVariableFeatures(Male_testis_sample1_filtered_normalized)

Male_testis_sample2_filtered_normalized <- NormalizeData(Male_testis_sample2_filtered)
Male_testis_sample2_filtered_normalized <- FindVariableFeatures(Male_testis_sample2_filtered_normalized)

Male_testis_sample3_filtered_normalized <- NormalizeData(Male_testis_sample3_filtered)
Male_testis_sample3_filtered_normalized <- FindVariableFeatures(Male_testis_sample3_filtered_normalized)

Male_testis_sample4_filtered_normalized <- NormalizeData(Male_testis_sample4_filtered)
Male_testis_sample4_filtered_normalized <- FindVariableFeatures(Male_testis_sample4_filtered_normalized)

# Remove Doublets
Male_testis_sample1_filtered_normalized <- ScaleData(Male_testis_sample1_filtered_normalized)
Male_testis_sample1_filtered_normalized <- RunPCA(Male_testis_sample1_filtered_normalized)
Male_testis_sample1_filtered_normalized <- FindNeighbors(Male_testis_sample1_filtered_normalized, dims = 1:20)
Male_testis_sample1_filtered_normalized <- FindClusters(Male_testis_sample1_filtered_normalized, resolution = 1)

Male_testis_sample2_filtered_normalized <- ScaleData(Male_testis_sample2_filtered_normalized)
Male_testis_sample2_filtered_normalized <- RunPCA(Male_testis_sample2_filtered_normalized)
Male_testis_sample2_filtered_normalized <- FindNeighbors(Male_testis_sample2_filtered_normalized, dims = 1:20)
Male_testis_sample2_filtered_normalized <- FindClusters(Male_testis_sample2_filtered_normalized, resolution = 1)

Male_testis_sample3_filtered_normalized <- ScaleData(Male_testis_sample3_filtered_normalized)
Male_testis_sample3_filtered_normalized <- RunPCA(Male_testis_sample3_filtered_normalized)
Male_testis_sample3_filtered_normalized <- FindNeighbors(Male_testis_sample3_filtered_normalized, dims = 1:20)
Male_testis_sample3_filtered_normalized <- FindClusters(Male_testis_sample3_filtered_normalized, resolution = 1)

Male_testis_sample4_filtered_normalized <- ScaleData(Male_testis_sample4_filtered_normalized)
Male_testis_sample4_filtered_normalized <- RunPCA(Male_testis_sample4_filtered_normalized)
Male_testis_sample4_filtered_normalized <- FindNeighbors(Male_testis_sample4_filtered_normalized, dims = 1:20)
Male_testis_sample4_filtered_normalized <- FindClusters(Male_testis_sample4_filtered_normalized, resolution = 1)

identify_pk <- function(strain) {
  #strain <- ScaleData(strain)
  #strain <- RunPCA(strain, features = VariableFeatures(strain))
  sweep.res.list <- paramSweep(strain, PCs = 1:20, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  find.pK(sweep.stats)
}

doublet_estimate <- function(strain, strain_folder, pk) {
  annotations <- strain@meta.data$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi <- round(0.076*nrow(strain@meta.data))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  strain <- doubletFinder(strain, PCs = 1:20, pN = 0.25, pK = pK, nExp = nExp_poi)
  relevant_columns <- grep("^DF.classifications_", colnames(strain@meta.data), value = TRUE)
  return(strain)
}

pK <- identify_pk(Male_testis_sample1_filtered_normalized)
Male_testis_sample1_filtered_normalized_singlet <- doublet_estimate(Male_testis_sample1_filtered_normalized, "w1118_rep1_output", pK)

pK <- identify_pk(Male_testis_sample2_filtered_normalized)
Male_testis_sample2_filtered_normalized_singlet <- doublet_estimate(Male_testis_sample2_filtered_normalized, "w1118_rep2_output", pK)

pK <- identify_pk(Male_testis_sample3_filtered_normalized)
Male_testis_sample3_filtered_normalized_singlet <- doublet_estimate(Male_testis_sample3_filtered_normalized, "w1118_rep3_output", pK)

pK <- identify_pk(Male_testis_sample4_filtered_normalized)
Male_testis_sample4_filtered_normalized_singlet <- doublet_estimate(Male_testis_sample4_filtered_normalized, "w1118_rep4_output", pK)

round(0.076*nrow(Male_testis_sample4_filtered_normalized@meta.data))

Male_testis_sample1_filtered_normalized_singlet <- subset(Male_testis_sample1_filtered_normalized_singlet, subset = DF.classifications_0.25_0.23_535 == "Singlet")
Male_testis_sample2_filtered_normalized_singlet <- subset(Male_testis_sample2_filtered_normalized_singlet, subset = DF.classifications_0.25_0.08_468 == "Singlet")
Male_testis_sample3_filtered_normalized_singlet <- subset(Male_testis_sample3_filtered_normalized_singlet, subset = DF.classifications_0.25_0.09_1102 == "Singlet")
Male_testis_sample4_filtered_normalized_singlet <- subset(Male_testis_sample4_filtered_normalized_singlet, subset = DF.classifications_0.25_0.21_537 == "Singlet")

# Merge
Male_testis_sample1234_filtered_normalized_singlet <- merge(Male_testis_sample1_filtered_normalized_singlet, y = c(Male_testis_sample2_filtered_normalized_singlet, Male_testis_sample3_filtered_normalized_singlet, Male_testis_sample4_filtered_normalized_singlet), project = "TE.Expression.Locus", merge.data = TRUE)



### Visualize UMAP and Annotate Cell Types
# Process merged data
Male_testis_sample1234_filtered_normalized_singlet <- ScaleData(Male_testis_sample1234_filtered_normalized_singlet)

features <- VariableFeatures(Male_testis_sample1234_filtered_normalized_singlet)

Male_testis_sample1234_filtered_normalized_singlet <- RunPCA(Male_testis_sample1234_filtered_normalized_singlet, features = features, verbose = TRUE)

Male_testis_sample1234_filtered_normalized_singlet <- FindNeighbors(Male_testis_sample1234_filtered_normalized_singlet, dims = 1:20)

Male_testis_sample1234_filtered_normalized_singlet <- FindClusters(Male_testis_sample1234_filtered_normalized_singlet, resolution = 1.0)

Male_testis_sample1234_filtered_normalized_singlet <- RunUMAP(Male_testis_sample1234_filtered_normalized_singlet,dims = 1:20)

# Elbow plot
ElbowPlot(Male_testis_sample1234_filtered_normalized_singlet, ndims = 50)

# Feature plot
FeaturePlot(
  Male_testis_sample1234_filtered_normalized_singlet,
  features = "esg",
  cols = c("lightgrey", "red")
)

# Dot plot
genes = c("esg", "ovo", "Cdk4", "stg", "klu","bam", "lov", "twe", "bol", "upd1", 
          "org-1", "Fas3", "Wnt6", "pnt", "tj", "zfh1", "eya", "rdo", "santa-maria")

genes <- rev(genes)

DotPlot(seu,
        features = genes,
        group.by = "seurat_clusters",
        scale = TRUE) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Genes", y = "Cell Type")

new_order <- c("18", "0", "17", "2", "1", "7", "11", "10", "8", "12", "3", 
               "16", "14", "13", "5", "6", "19", "4", "9", "15", 
               "21", "20")

seu$seurat_clusters <- factor(seu$seurat_clusters, levels = new_order)
Idents(seu) <- seu$seurat_clusters

Male_testis_sample1234_filtered_normalized_singlet$celltype <-
  as.character(Male_testis_sample1234_filtered_normalized_singlet$seurat_clusters)

Male_testis_sample1234_filtered_normalized_singlet$celltype <- Idents(Male_testis_sample1234_filtered_normalized_singlet)

Male_testis_sample1234_filtered_normalized_singlet$celltype <- plyr::mapvalues(
  Male_testis_sample1234_filtered_normalized_singlet$celltype,
  from = c("0", "1", "2", "3", "4", "5",
           "6", "7", "8", "9", "10", 
           "11", "12", "13", "14", "15", 
           "16", "17", "18", "19", "20", 
           "21", "22", "23"),
  to   = c("Spermatocytes-D", "Spermatocytes-D", "GSC + Gb", "Sp-2 + Sp-4", "Sp-8 + Sp-16", "CySC + eSCC",
           "1° SC", "2° SC", "Spermatocytes-B", "1° SC", "2° SC",
           "Spermatocytes-D", "2° SC", "lSCC", "Spermatocytes-A", "Spermatocytes-E",
           "Spermatocytes-A", "2° SC", "SdA + SdB", "1° SC", "Hub",
           "Spermatocytes-E", "Spermatocytes-C", "Unannotated")
)

Idents(Male_testis_sample1234_filtered_normalized_singlet) <- Male_testis_sample1234_filtered_normalized_singlet$seurat_celltype

# Clustree
clustree(Male_testis_sample1234_filtered_normalized_singlet, prefix = "RNA_snn_res.", layout = "sugiyama")

clustree(Male_testis_sample1234_filtered_normalized_singlet, prefix = "RNA_snn_res.", use_core_edges = FALSE)

# UMAP
umap_plot <- DimPlot(Male_testis_sample1234_filtered_normalized_singlet, reduction = "umap",
label = TRUE, group.by="celltype",
label.size = 3, label.box = FALSE, repel = TRUE, raster=FALSE)

umap_plot

umap_plot + xlab("UMAP_1") + ylab("UMAP_2") + guides(color = guide_legend(ncol = 1, override.aes = list(size = 3))) 



### Save Seurat Object
# Save
saveRDS(Male_testis_sample1234_filtered_normalized_singlet, file = "Male_testis_sample1234_filtered_normalized_singlet.rds")


