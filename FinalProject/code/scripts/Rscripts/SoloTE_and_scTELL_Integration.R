# Script for integrating SoloTE and scTELL results from multiome data set
# Locus-level analysis
# Individual samples

# Testis from D. Melanogaster w1118 strain - 4 samples with about 9294 integrated cells (Just during early spermatogenesis)

######################################

### Load Libraries
# Libraries
suppressPackageStartupMessages({
  library(Seurat)
  library(ArchR)
  library(Matrix)
})



### Load Data (Seurat Object and ArchR Project)
# Seurat Object
seu  <- readRDS("~/Master's_Project/GitHub/SoloTE_Seurat_Object/Male_testis_sample1234_filtered_normalized_singlet.rds")

# ArchR Project
proj <- readRDS("~/Master's_Project/GitHub/scTELL_ArchR_Project/proj_DoubletRemoved.rds")



### Create Global Unique Cell IDs
# Seurat ID already unique → keep as-is
seu_cells <- colnames(seu)

# ArchR ID → convert to SAME format as Seurat
archr_cells <- getCellNames(proj)

archr_cells_fixed <- paste0(
  sub(".*#", "", archr_cells),  # barcode
  "_",
  sub(".*rep([0-9]+)#.*", "\\1", archr_cells)  # replicate ID
)



### Integrate
# Build Safe Alignment Table
seu_df <- data.frame(
  seurat_cell = seu_cells,
  cell_id = seu_cells
)

archr_df <- data.frame(
  archr_cell = archr_cells,
  cell_id = archr_cells_fixed
)

stopifnot(!any(duplicated(seu_df$cell_id)))
stopifnot(!any(duplicated(archr_df$cell_id)))

# Match Cells
map <- merge(seu_df, archr_df, by = "cell_id")

cat("Matched cells:", nrow(map), "\n")
stopifnot(nrow(map) > 1000)

# Subset Objects
seu <- seu[, map$seurat_cell]

proj <- subsetArchRProject(
  proj,
  cells = map$archr_cell,
  outputDirectory = "ArchR_subset_clean",
  force = TRUE
)

# Extract ArchR TE Matrix
te_atac <- getMatrixFromProject(proj, useMatrix = "TEMatrix")
te_atac_mat <- assay(te_atac)

if (is.null(rownames(te_atac_mat)) || any(rownames(te_atac_mat) == "")) {
  rownames(te_atac_mat) <- rowData(te_atac)$name
}

# Align Matrix Using Cell IDs
archr_cells_now <- colnames(te_atac_mat)

archr_cells_now_fixed <- paste0(
  sub(".*#", "", archr_cells_now),
  "_",
  sub(".*rep([0-9]+)#.*", "\\1", archr_cells_now)
)

idx <- match(map$cell_id, archr_cells_now_fixed)

stopifnot(!any(is.na(idx)))

te_atac_mat <- te_atac_mat[, idx]
colnames(te_atac_mat) <- map$seurat_cell

# Extract RNA TEs
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
te_rna_mat <- GetAssayData(seu[["RNA"]], layer = "counts")
te_rna_mat <- te_rna_mat[grepl("^SoloTE", rownames(te_rna_mat)), ]
te_rna_mat <- te_rna_mat[, map$seurat_cell]

# Add Assays
seu[["TE_ATAC"]] <- CreateAssayObject(counts = te_atac_mat)
seu[["TE_RNA"]]  <- CreateAssayObject(counts = te_rna_mat)

cat("TE assays successfully added\n")

# Normalize
seu <- NormalizeData(seu, assay = "RNA")
seu <- NormalizeData(seu, assay = "TE_ATAC")
seu <- NormalizeData(seu, assay = "TE_RNA")

seu <- ScaleData(seu, assay = "TE_ATAC")

te_features <- rownames(seu[["TE_ATAC"]])

seu <- FindVariableFeatures(
  seu,
  assay="TE_ATAC",
  nfeatures=2000
)

seu <- RunPCA(
  seu,
  assay="TE_ATAC",
  features=VariableFeatures(seu[["TE_ATAC"]]),
  reduction.name = "TE_ATAC_pca"
)

# Save
saveRDS(seu, "integrated_SoloTE_ArchR.rds")


