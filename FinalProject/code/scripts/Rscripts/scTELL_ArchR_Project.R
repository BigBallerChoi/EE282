# Script for processing scTELL results from multiome data set
# Locus-level analysis
# Individual samples

# Testis from D. Melanogaster w1118 strain - 4 samples with about 16980 cells (Just during early spermatogenesis)

######################################

### Installation
# Install devtools if not already installed
if (!require("devtools")) {
  install.packages("devtools")
}

# Install scTELL
devtools::install_github("Khreat0205/scTELL")



### Creating ArrowFiles and ArchR Project
# Making Genome Annotations
BiocManager::install("BSgenomeForge")

library(ArchR)
library(GenomicRanges)
library(Rsamtools)
library(BSgenomeForge)

forgeBSgenomeDataPkg(
  "/data/homezvol3/joshuc23/scTELL/w1118_seed.txt",
  replace = TRUE
)

install.packages(
  "BSgenome.Dmelanogaster.w1118",
  repos = NULL,
  type = "source"
)

library(BSgenome.Dmelanogaster.w1118)

fa <- FaFile("/data/homezvol3/joshuc23/scTELL/genome.fa")
open(fa)
chromSizes <- seqlengths(fa)
close(fa)

chromGR <- GRanges(
  seqnames = names(chromSizes),
  ranges = IRanges(
    start = 1,
    end = chromSizes
  )
)

genomeAnnotation <- list(
  chromSizes = chromGR,
  genome = "BSgenome.Dmelanogaster.w1118",
  blacklist = GRanges()
)

# Making Gene Annotations
BiocManager::install("GenomicFeatures")
BiocManager::install("txdbmaker")
BiocManager::install("org.Dm.eg.db")

library(GenomicFeatures)
library(txdbmaker)
library(org.Dm.eg.db)

txdb <- makeTxDbFromGFF(
  "/data/homezvol3/joshuc23/scTELL/w1118_v4_sorted.protein_coding.gtf",
  format = "gtf"
)

geneAnnotation <- createGeneAnnotation(
  TxDb = txdb,
  OrgDb = org.Dm.eg.db
)

genes <- geneAnnotation$genes
genes <- genes[start(genes) > 0]
geneAnnotation$genes <- genes

# Fragments From rep1 To rep4
inputFiles <- c(
  w1118_rep1 = "/data/homezvol3/joshuc23/w1118_rep1_atac_fragments/atac_fragments.tsv.gz",
  w1118_rep2 = "/data/homezvol3/joshuc23/w1118_rep2_atac_fragments/atac_fragments.tsv.gz",
  w1118_rep3 = "/data/homezvol3/joshuc23/w1118_rep3_atac_fragments/atac_fragments.tsv.gz",
  w1118_rep4 = "/data/homezvol3/joshuc23/w1118_rep4_atac_fragments/atac_fragments.tsv.gz"
)

# ArrowFiles For rep1 to rep4
addArchRThreads(threads = 8)

# Changed 1 to 0.5 to 1.5 for minTSS
# Changed from 500 to 100 to 300 for minFrags
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  genomeAnnotation = genomeAnnotation,
  geneAnnotation = geneAnnotation,
  minTSS = 2,
  minFrags = 400,
  addTileMat = TRUE,
  addGeneScoreMat = FALSE
)

# ArchR 
proj <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = "ArchRProject",
  copyArrows = FALSE,
  geneAnnotation = geneAnnotation,
  genomeAnnotation = genomeAnnotation
)

saveArchRProject(proj)



### Quick Start
# Load your data
proj <- readRDS("~/ArchRProject/proj.rds")

rmsk <- read.table(
  "/data/homezvol3/joshuc23/ArchRProject/chr_ragtag.scaffold.fasta.out",
  skip = 3,
  header = FALSE,
  fill = TRUE,
  strip.white = TRUE,
  stringsAsFactors = FALSE
)

colnames(rmsk) <- c(
  "swScore", "milliDiv", "milliDel", "milliIns",
  "genoName", "genoStart", "genoEnd", "genoLeft",
  "strand", "repName", "repClassFamily",
  "repStart", "repEnd", "repLeft", "id"
)

tmp <- strsplit(rmsk$repClassFamily, "/")

rmsk$repClass  <- sapply(tmp, `[`, 1)
rmsk$repFamily <- sapply(tmp, `[`, 2)

rmsk$strand[rmsk$strand == "C"] <- "-"
rmsk$strand[rmsk$strand == "+"] <- "+"

# Define target TEs
library(scTELL)
unique(rmsk$repName[rmsk$repClass == "LINE"])

rmsk <- rmsk[
  !is.na(rmsk$genoStart) &
    !is.na(rmsk$genoEnd) &
    !is.na(rmsk$repName),
]

l1_catalog <- create_te_catalog(
  rmsk_table = rmsk,
  element_types = unique(rmsk$repName),
  min_length = 100
)

#Initially min_length was 5000 but it was too high 

filtered_catalog <- filter_te_loci(
  te_catalog = l1_catalog,
  peak_regions = getPeakSet(proj),
  blacklist = GRanges(),
  upstream_extension = 1000
)

# Calculate TE accessibility scores
filtered_catalog <- keepSeqlevels(
  filtered_catalog,
  value = c("2L", "2R", "3L", "3R", "4", "X", "Y"),
  pruning.mode = "coarse"
)

buffer <- 1000

filtered_catalog <- filtered_catalog[
  start(filtered_catalog) > buffer
]

proj <- compute_te_scores(
  archr_proj = proj,
  te_loci = filtered_catalog,
  upstream_params = list(min = 100, max = 1000),
  downstream_params = list(min = 100, max = 1000),
  force = TRUE
)

te_mat <- extract_te_matrix(
  archr_proj = proj,
  matrix_name = "TEMatrix"
)

# Doublet Detection
proj <- addDoubletScores(
  input = proj,
  k = 10,
  knnMethod = "UMAP",
  LSIMethod = 1
)

proj <- filterDoublets(proj)

table(proj$DoubletEnrichment > 1)
hist(proj$DoubletEnrichment, breaks = 100)

# Perform cell type-specific analysis
proj <- addIterativeLSI(proj)
proj <- addClusters(proj)
proj <- addUMAP(proj)

# te_markers <- find_te_markers(
#   archr_proj = proj,
#   group_by = "celltype",
#   test_method = "wilcoxon"
# )

# Perform cluster-free analysis
haystack_results = analyze_te_heterogeneity(
  archr_proj = proj,
  reduction = "UMAP",
  grid_points = 50
)

saveArchRProject(proj)


