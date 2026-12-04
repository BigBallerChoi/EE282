library(Seurat)
library(dplyr)
library(tidyr)
library(stringr)
library(GenomicRanges)
library(readr)
library(openxlsx)
library(readxl)
library(tidyverse)
library(ggplot2)
library(scales)
library(Signac)
library(rtracklayer)
library(UpSetR)

### Load Annotation Excel and Pre-computed Expression/ATAC Data
# Load TE Annotation Excel File
te_annotation_path <- "~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/full_vs_truncated_expression_by_locus.xlsx"
te_anno <- read_excel(te_annotation_path)

# Load expression and accessibility from pre-computed spreadsheet
te_data_path <- "~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/Graphs_and_Spreadsheets/TE_Loci_Expression_and_Accessibility_Summary.csv"
te_summary_raw <- read_csv(te_data_path)

# Standardize Chromosome Names
chrom_map <- c(
  "NT_033779.5_RagTag" = "2L",
  "NT_033778.4_RagTag" = "2R",
  "NT_037436.4_RagTag" = "3L",
  "NT_033777.3_RagTag" = "3R",
  "NC_004353.4_RagTag" = "4",
  "NC_004354.4_RagTag" = "X",
  "NC_024512.1_RagTag" = "Y"
)

# Parse Annotation File
te_anno_parsed <- te_anno %>%
  separate(locus_id, into = c("chrom", "start_pos", "end_pos", "te_family_anno"), 
           sep = "\\|", remove = FALSE) %>%
  mutate(
    start_pos = as.numeric(start_pos),
    end_pos   = as.numeric(end_pos),
    chrom_std = dplyr::recode(chrom, !!!chrom_map, .default = chrom),
    # Clean strings: strip punctuation and lowercase for fuzzy matching
    family_clean = tolower(gsub("[^[:alnum:]]", "", TE)),
    class_clean  = tolower(trimws(broad_class))
  )

# Standardize Summary File
te_summary_clean <- te_summary_raw %>%
  mutate(
    family_clean = tolower(gsub("[^[:alnum:]]", "", te_family)),
    class_clean  = tolower(trimws(class))
  )

# Build GRanges
gr_anno <- GRanges(
  seqnames = te_anno_parsed$chrom_std,
  ranges   = IRanges(start = te_anno_parsed$start_pos, end = te_anno_parsed$end_pos),
  locus_id = te_anno_parsed$locus_id,
  family   = te_anno_parsed$family_clean,
  class    = te_anno_parsed$class_clean
)

gr_summary <- GRanges(
  seqnames = te_summary_clean$chrom,
  ranges   = IRanges(start = te_summary_clean$start_pos, end = te_summary_clean$end_pos),
  te_locus = te_summary_clean$te_locus,
  family   = te_summary_clean$family_clean,
  class    = te_summary_clean$class_clean
)

# Overlap Matching with Class Matching + Fuzzy Family Search
hits <- findOverlaps(gr_anno, gr_summary, maxgap = 20)

hits_df <- data.frame(
  queryHits   = queryHits(hits),
  subjectHits = subjectHits(hits),
  anno_family = gr_anno$family[queryHits(hits)],
  summ_family = gr_summary$family[subjectHits(hits)],
  anno_class  = gr_anno$class[queryHits(hits)],
  summ_class  = gr_summary$class[subjectHits(hits)]
) %>%
  # Filter: Require matching Class AND family containing/matching substring
  filter(
    anno_class == summ_class & 
    (stringr::str_detect(summ_family, anno_family) | stringr::str_detect(anno_family, summ_family))
  ) %>%
  distinct(queryHits, .keep_all = TRUE)

# Assign matched locus IDs
te_anno_parsed$matched_te_locus <- NA_character_
te_anno_parsed$matched_te_locus[hits_df$queryHits] <- gr_summary$te_locus[hits_df$subjectHits]

cat("Successfully matched", sum(!is.na(te_anno_parsed$matched_te_locus)), 
    "out of", nrow(te_anno_parsed), "annotation loci using Fuzzy Family + Spatial Overlap.\n")

# Build Integrated Master Table
final_te_summary <- te_anno_parsed %>%
  filter(!is.na(matched_te_locus)) %>%
  inner_join(
    te_summary_raw %>% 
      dplyr::select(te_locus, overlapping_peaks, ends_with("_RNA_expr"), ends_with("_ATAC_access")),
    by = c("matched_te_locus" = "te_locus")
  ) %>%
  mutate(across(ends_with("_ATAC_access"), ~ replace_na(.x, 0)))

# Save Deliverables
write_csv(final_te_summary, "TE_Full_vs_Truncated_Summary.csv")
write.xlsx(final_te_summary, "TE_Full_vs_Truncated_Summary.xlsx", overwrite = TRUE)



### Long-Format Transformation & 4-Case Categorization
threshold_rna  <- 0.50  
threshold_atac <- 0.30

custom_order <- c(
  "CySC + eSCC", "lSCC", "SdA + SdB", "GSC", "Gb", 
  "Sp-2", "Sp-4", "Sp-8", "Sp-16", "g1° SC", "g2° SC", "Spermatocytes"
)

# Convert RNA columns to long format
rna_long_te <- final_te_summary %>%
  dplyr::select(locus_id, TE, broad_class, copy_length, reference_length, 
                relative_length, length_status, chrom, start_pos, end_pos, 
                ends_with("_RNA_expr")) %>%
  pivot_longer(
    cols      = ends_with("_RNA_expr"),
    names_to  = "celltype",
    values_to = "rna_expr"
  ) %>%
  mutate(celltype = gsub("_RNA_expr$", "", celltype))

# Convert ATAC columns to long format
atac_long_te <- final_te_summary %>%
  dplyr::select(locus_id, ends_with("_ATAC_access")) %>%
  pivot_longer(
    cols      = ends_with("_ATAC_access"),
    names_to  = "celltype",
    values_to = "atac_access"
  ) %>%
  mutate(celltype = gsub("_ATAC_access$", "", celltype))

# Combine and classify by dual threshold
te_celltype_classified <- rna_long_te %>%
  inner_join(atac_long_te, by = c("locus_id", "celltype")) %>%
  mutate(
    rna_expr    = ifelse(is.na(rna_expr), 0, rna_expr),
    atac_access = ifelse(is.na(atac_access), 0, atac_access),
    celltype    = factor(celltype, levels = custom_order),
    category    = case_when(
      rna_expr > threshold_rna  & atac_access > threshold_atac  ~ "RNA+ & ATAC+",
      rna_expr > threshold_rna  & atac_access <= threshold_atac ~ "RNA+ & ATAC-",
      rna_expr <= threshold_rna & atac_access > threshold_atac  ~ "RNA- & ATAC+",
      TRUE                                                      ~ "RNA- & ATAC-"
    )
  )

# Summary table comparing Full vs. Truncated TE counts per cell type
celltype_length_summary <- te_celltype_classified %>%
  group_by(celltype, length_status, category) %>%
  dplyr::summarise(te_count = n(), .groups = "drop") %>%
  pivot_wider(names_from = category, values_from = te_count, values_fill = 0)

cat("\n--- Cell Type Summary (Counts by Length Status) ---\n")
print(celltype_length_summary)



### Scatter Plot
# Both full and truncated
plot_data <- celltype_length_summary %>%
  mutate(
   #Active_RNA = `RNA+ & ATAC+` + `RNA+ & ATAC-`,
    Active_RNA = `RNA+ & ATAC-`,
    Total_TEs  = `RNA+ & ATAC+` + `RNA+ & ATAC-` + `RNA- & ATAC+` + `RNA- & ATAC-`
  )

p_active_tes <- ggplot(plot_data, aes(x = celltype, y = Active_RNA, color = length_status, group = length_status)) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "Transcribed TE Loci (RNA+/ATAC-) Across Testis Cell Types",
    subtitle = "Stratified by Full-Length vs. Truncated Status",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold"),
    plot.title  = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_active_tes

### Only Full
p_full <- plot_data %>%
  filter(length_status == "Full") %>%
  ggplot(aes(x = celltype, y = Active_RNA, group = 1)) +
  geom_point(size = 3.5, color = "firebrick") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "firebrick") +
  labs(
    title    = "Transcribed Full-Length TEs (RNA+/ATAC-) Across Testis Cell Types",
    subtitle = "Loci with active RNA expression in closed chromatin",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold"),
    plot.title  = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_full

# Only Truncated
p_truncated <- plot_data %>%
  filter(length_status == "Truncated") %>%
  ggplot(aes(x = celltype, y = Active_RNA, group = 1)) +
  geom_point(size = 3.5, color = "dodgerblue4") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "dodgerblue4") +
  labs(
    title    = "Transcribed Truncated TEs (RNA+/ATAC-) Across Testis Cell Types",
    subtitle = "Loci with active RNA expression in closed chromatin",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold"),
    plot.title  = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_truncated



### Checking for Genic or Integenic Regions
# Load Drosophila Gene Annotations (GTF)
gtf_path <- "~/Desktop/GitHub/scTELL_ArchR_Project/w1118_v4_sorted.protein_coding.gtf"
gtf_gr <- import(gtf_path)

# Extract gene boundaries
genes_gr <- gtf_gr[gtf_gr$type == "gene"]

# Extract unique TE loci and their coordinates
te_loci_df <- te_celltype_classified %>%
  distinct(locus_id, TE, length_status, chrom, start_pos, end_pos) %>%
  mutate(
    # Ensure chromosome names match standard naming
    chrom_std = dplyr::recode(chrom, !!!chrom_map, .default = chrom)
  )

te_gr <- GRanges(
  seqnames = te_loci_df$chrom_std,
  ranges   = IRanges(start = te_loci_df$start_pos, end = te_loci_df$end_pos),
  locus_id = te_loci_df$locus_id,
  length_status = te_loci_df$length_status
)

# Find overlaps with gene boundaries
gene_overlaps <- findOverlaps(te_gr, genes_gr)

# TEs that overlap a gene are "Genic"; others are "Intergenic"
te_loci_df$genomic_region <- "Intergenic"
te_loci_df$genomic_region[unique(queryHits(gene_overlaps))] <- "Genic"

# QUESTION 1a: How many TRUNCATED TEs total are Intergenic vs. Genic?
truncated_overall_summary <- te_loci_df %>%
  filter(length_status == "Truncated") %>%
  count(genomic_region, name = "te_count") %>%
  mutate(pct = round((te_count / sum(te_count)) * 100, 2))

cat("--- Overall Truncated TE Genomic Distribution ---\n")
truncated_overall_summary

# QUESTION 1b: How many TRUNCATED TEs total are Intergenic vs. Genic?
full_overall_summary <- te_loci_df %>%
  filter(length_status == "Full") %>%
  count(genomic_region, name = "te_count") %>%
  mutate(pct = round((te_count / sum(te_count)) * 100, 2))

cat("--- Overall Full TE Genomic Distribution ---\n")
full_overall_summary

# Integrate Genomic Region back into Classified Cell Type Table
te_classified_annotated <- te_celltype_classified %>%
  left_join(
    te_loci_df %>% dplyr::select(locus_id, genomic_region),
    by = "locus_id"
  )

# QUESTION 2: Of the TEs in the "RNA+ & ATAC-" scenario, how many are Intergenic?
poised_intergenic_summary <- te_classified_annotated %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(celltype, length_status, genomic_region) %>%
  summarise(count = n(), .groups = "drop") %>%
  pivot_wider(names_from = genomic_region, values_from = count, values_fill = 0) %>%
  mutate(
    total_poised = Genic + Intergenic,
    pct_intergenic = round((Intergenic / total_poised) * 100, 2)
  )

cat("\n--- RNA- & ATAC+ Scenario: Intergenic vs. Genic Breakdown per Cell Type ---\n")
print(poised_intergenic_summary, n = 30)

# Summary averaged across all cell types
poised_overall_avg <- te_classified_annotated %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(length_status, genomic_region) %>%
  summarise(total_instances = n(), .groups = "drop") %>%
  group_by(length_status) %>%
  mutate(
    pct = round((total_instances / sum(total_instances)) * 100, 2)
  )

cat("\n--- RNA- & ATAC+ Overall Proportions ---\n")
print(poised_overall_avg)



### Checking for Exon or Intron TE Regions
# Extract Exon Boundaries from GTF
exons_gr <- gtf_gr[gtf_gr$type == "exon"]

# Overlap TEs with Exons
exon_overlaps <- findOverlaps(te_gr, exons_gr)
exonic_te_ids <- unique(te_gr$locus_id[queryHits(exon_overlaps)])

# Classify as Exonic, Intronic, or Intergenic
te_loci_df <- te_loci_df %>%
  mutate(
    detailed_region = case_when(
      locus_id %in% exonic_te_ids ~ "Exonic",
      genomic_region == "Genic"   ~ "Intronic",
      TRUE                        ~ "Intergenic"
    )
  )

# QUESTION 1a: Breakdown of All Full TEs
full_detailed_summary <- te_loci_df %>%
  filter(length_status == "Full") %>%
  count(detailed_region, name = "te_count") %>%
  mutate(pct = round((te_count / sum(te_count)) * 100, 2))

cat("--- Full TE Detailed Genomic Breakdown ---\n")
print(full_detailed_summary)

genic_full_summary <- te_loci_df %>%
  filter(length_status == "Full" & genomic_region == "Genic") %>%
  count(detailed_region, name = "te_count") %>%
  mutate(pct_of_genic = round((te_count / sum(te_count)) * 100, 2))

cat("\n--- Genic Full TEs (Intronic vs. Exonic) ---\n")
print(genic_full_summary)

# QUESTION 1b: Breakdown of All Truncated TEs
truncated_detailed_summary <- te_loci_df %>%
  filter(length_status == "Truncated") %>%
  count(detailed_region, name = "te_count") %>%
  mutate(pct = round((te_count / sum(te_count)) * 100, 2))

cat("--- Truncated TE Detailed Genomic Breakdown ---\n")
print(truncated_detailed_summary)

genic_truncated_summary <- te_loci_df %>%
  filter(length_status == "Truncated" & genomic_region == "Genic") %>%
  count(detailed_region, name = "te_count") %>%
  mutate(pct_of_genic = round((te_count / sum(te_count)) * 100, 2))

cat("\n--- Genic Truncated TEs (Intronic vs. Exonic) ---\n")
print(genic_truncated_summary)

# Breakdown for the "RNA+ & ATAC-" Scenario
poised_detailed_summary <- te_celltype_classified %>%
  left_join(
    te_loci_df %>% dplyr::select(locus_id, detailed_region),
    by = "locus_id"
  ) %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(length_status, detailed_region) %>%
  summarise(total_instances = n(), .groups = "drop") %>%
  group_by(length_status) %>%
  mutate(pct = round((total_instances / sum(total_instances)) * 100, 2))

cat("\n--- RNA+ & ATAC- Category (Detailed Breakdown) ---\n")
print(poised_detailed_summary)



### Checking by Class of TEs
# Summarize counts by Cell Type, Length Status, and Broad Class
class_length_summary <- te_celltype_classified %>%
  filter(broad_class %in% c("DNA", "LTR", "LINE")) %>% # Focus on primary classes
  group_by(celltype, length_status, broad_class, category) %>%
  dplyr::summarise(te_count = n(), .groups = "drop") %>%
  pivot_wider(names_from = category, values_from = te_count, values_fill = 0) %>%
  mutate(Active_RNA = `RNA+ & ATAC-`)

# Full and truncated
p_class_combined <- ggplot(class_length_summary, 
                           aes(x = celltype, y = Active_RNA, 
                               color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ broad_class, ncol = 3) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "Transcribed TE Loci (RNA+/ATAC-) by TE Class Across Cell Types",
    subtitle = "Stratified by DNA, LTR, and LINE elements",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_class_combined

# Full only
p_full_by_class <- class_length_summary %>%
  filter(length_status == "Full") %>%
  ggplot(aes(x = celltype, y = Active_RNA, group = broad_class)) +
  geom_point(size = 3, color = "firebrick") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "firebrick") +
  facet_wrap(~ broad_class, ncol = 3) +
  labs(
    title    = "Transcribed Full-Length TEs (RNA+/ATAC-) by TE Class",
    subtitle = "Faceted by DNA, LTR, and LINE classes across testis cell types",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

print(p_full_by_class)

# Truncated only
p_truncated_by_class <- class_length_summary %>%
  filter(length_status == "Truncated") %>%
  ggplot(aes(x = celltype, y = Active_RNA, group = broad_class)) +
  geom_point(size = 3, color = "dodgerblue4") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "dodgerblue4") +
  facet_wrap(~ broad_class, ncol = 3) +
  labs(
    title    = "Transcribed Truncated TEs (RNA+/ATAC-) by TE Class",
    subtitle = "Faceted by DNA, LTR, and LINE classes across testis cell types",
    x        = "Cell Type",
    y        = "Active TE Count (RNA+/ATAC-)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

print(p_truncated_by_class)



### Checking by Class of TEs (As a Percentage)
# Summarize counts by Cell Type, Length Status, and Broad Class
class_length_percentage_summary <- te_celltype_classified %>%
  filter(broad_class %in% c("DNA", "LTR", "LINE")) %>%
  group_by(celltype, length_status, broad_class, category) %>%
  dplyr::summarise(te_count = n(), .groups = "drop") %>%
  pivot_wider(names_from = category, values_from = te_count, values_fill = 0) %>%
  mutate(
    # Total TEs in this specific cell type, length status, and broad class
    Total_Class_Length_TEs = `RNA+ & ATAC+` + `RNA+ & ATAC-` + `RNA- & ATAC+` + `RNA- & ATAC-`,
    
    # Absolute count of RNA+/ATAC-
    Active_RNA_Count = `RNA+ & ATAC-`,
    
    # Proportional percentage of the class expressing RNA+/ATAC-
    Pct_Active_RNA = (Active_RNA_Count / Total_Class_Length_TEs) * 100
  )

# Full and truncated
p_class_combined_pct <- ggplot(class_length_percentage_summary, 
                               aes(x = celltype, y = Pct_Active_RNA, 
                                   color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ broad_class, ncol = 3) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) + # Formats axis as %
  labs(
    title    = "Percentage of TE Class Transcribed (RNA+/ATAC-)",
    subtitle = "Normalized by total annotated TEs in each Class × Length Status category",
    x        = "Cell Type",
    y        = "Proportion of Class Loci (%)",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_class_combined_pct

# Full Only
p_full_by_class_pct <- class_length_percentage_summary %>%
  filter(length_status == "Full") %>%
  ggplot(aes(x = celltype, y = Pct_Active_RNA, group = broad_class)) +
  geom_point(size = 3, color = "firebrick") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "firebrick") +
  facet_wrap(~ broad_class, ncol = 3) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(
    title    = "Percentage of Full-Length TEs Transcribed (RNA+/ATAC-)",
    subtitle = "Faceted by DNA, LTR, and LINE classes (Normalized by Full-Length totals)",
    x        = "Cell Type",
    y        = "Proportion of Full-Length Loci (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_full_by_class_pct

# Truncated Only
p_truncated_by_class_pct <- class_length_percentage_summary %>%
  filter(length_status == "Truncated") %>%
  ggplot(aes(x = celltype, y = Pct_Active_RNA, group = broad_class)) +
  geom_point(size = 3, color = "dodgerblue4") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "dodgerblue4") +
  facet_wrap(~ broad_class, ncol = 3) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(
    title    = "Percentage of Truncated TEs Transcribed (RNA+/ATAC-)",
    subtitle = "Faceted by DNA, LTR, and LINE classes (Normalized by Truncated totals)",
    x        = "Cell Type",
    y        = "Proportion of Truncated Loci (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_truncated_by_class_pct



### Plotting Actual Expression Values Based on Classes
# Filter for RNA+ & ATAC- loci and compute mean & median expression per group
expr_summary <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(broad_class %in% c("DNA", "LTR", "LINE")) %>%
  group_by(celltype, length_status, broad_class) %>%
  summarise(
    mean_expr   = mean(rna_expr, na.rm = TRUE),   # Fixed: rna_expr is lowercase in your dataset
    median_expr = median(rna_expr, na.rm = TRUE), # Fixed: rna_expr is lowercase in your dataset
    n_loci      = n(),
    .groups     = "drop"
  )

# Combined Expression
p_expr_combined <- ggplot(expr_summary, 
                          aes(x = celltype, y = mean_expr, 
                              color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ broad_class, ncol = 3) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "Mean RNA Expression Level of Active TEs (RNA+/ATAC-)",
    subtitle = "Faceted by TE Class (Shared Y-Axis for direct comparison)",
    x        = "Cell Type",
    y        = "Mean RNA Expression",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_expr_combined

# Full Only
p_full_expr <- expr_summary %>%
  filter(length_status == "Full") %>%
  ggplot(aes(x = celltype, y = mean_expr, group = broad_class)) +
  geom_point(size = 3, color = "firebrick") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "firebrick") +
  facet_wrap(~ broad_class, ncol = 3) +
  labs(
    title    = "Mean Expression of Active Full-Length TEs (RNA+/ATAC-)",
    subtitle = "Faceted by DNA, LTR, and LINE classes across testis cell types",
    x        = "Cell Type",
    y        = "Mean RNA Expression"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_full_expr

# Truncated Only
p_truncated_expr <- expr_summary %>%
  filter(length_status == "Truncated") %>%
  ggplot(aes(x = celltype, y = mean_expr, group = broad_class)) +
  geom_point(size = 3, color = "dodgerblue4") +
  geom_line(linewidth = 0.8, linetype = "dashed", color = "dodgerblue4") +
  facet_wrap(~ broad_class, ncol = 3) +
  labs(
    title    = "Mean Expression of Active Truncated TEs (RNA+/ATAC-)",
    subtitle = "Faceted by DNA, LTR, and LINE classes across testis cell types",
    x        = "Cell Type",
    y        = "Mean RNA Expression"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_truncated_expr



### Plotting Actual Expression Values Based on Superfamilies
# Load TE Annotation Excel File
te_annotation_path <- "~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/full_vs_truncated_expression_by_locus.xlsx"
te_anno <- read_excel(te_annotation_path)

# Load expression and accessibility from pre-computed spreadsheet
te_data_path <- "~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/Graphs_and_Spreadsheets/TE_Loci_Expression_and_Accessibility_Summary.csv"
te_summary_raw <- read_csv(te_data_path)

# Standardize Chromosome Names
chrom_map <- c(
  "NT_033779.5_RagTag" = "2L",
  "NT_033778.4_RagTag" = "2R",
  "NT_037436.4_RagTag" = "3L",
  "NT_033777.3_RagTag" = "3R",
  "NC_004353.4_RagTag" = "4",
  "NC_004354.4_RagTag" = "X",
  "NC_024512.1_RagTag" = "Y"
)

# Parse Annotation File
te_anno_parsed <- te_anno %>%
  separate(locus_id, into = c("chrom", "start_pos", "end_pos", "te_family_anno"), 
           sep = "\\|", remove = FALSE) %>%
  mutate(
    start_pos = as.numeric(start_pos),
    end_pos   = as.numeric(end_pos),
    chrom_std = dplyr::recode(chrom, !!!chrom_map, .default = chrom),
    # Clean strings: strip punctuation and lowercase for fuzzy matching
    family_clean = tolower(gsub("[^[:alnum:]]", "", TE)),
    class_clean  = tolower(trimws(broad_class))
  )

# Standardize Summary File
te_summary_clean <- te_summary_raw %>%
  mutate(
    family_clean = tolower(gsub("[^[:alnum:]]", "", te_family)),
    class_clean  = tolower(trimws(class))
  )

# Build GRanges
gr_anno <- GRanges(
  seqnames = te_anno_parsed$chrom_std,
  ranges   = IRanges(start = te_anno_parsed$start_pos, end = te_anno_parsed$end_pos),
  locus_id = te_anno_parsed$locus_id,
  family   = te_anno_parsed$family_clean,
  class    = te_anno_parsed$class_clean
)

gr_summary <- GRanges(
  seqnames = te_summary_clean$chrom,
  ranges   = IRanges(start = te_summary_clean$start_pos, end = te_summary_clean$end_pos),
  te_locus = te_summary_clean$te_locus,
  family   = te_summary_clean$family_clean,
  class    = te_summary_clean$class_clean
)

# Overlap Matching with Class Matching + Fuzzy Family Search
hits <- findOverlaps(gr_anno, gr_summary, maxgap = 20)

hits_df <- data.frame(
  queryHits   = queryHits(hits),
  subjectHits = subjectHits(hits),
  anno_family = gr_anno$family[queryHits(hits)],
  summ_family = gr_summary$family[subjectHits(hits)],
  anno_class  = gr_anno$class[queryHits(hits)],
  summ_class  = gr_summary$class[subjectHits(hits)]
) %>%
  # Filter: Require matching Class AND family containing/matching substring
  filter(
    anno_class == summ_class & 
      (stringr::str_detect(summ_family, anno_family) | stringr::str_detect(anno_family, summ_family))
  ) %>%
  distinct(queryHits, .keep_all = TRUE)

# Assign matched locus IDs
te_anno_parsed$matched_te_locus <- NA_character_
te_anno_parsed$matched_te_locus[hits_df$queryHits] <- gr_summary$te_locus[hits_df$subjectHits]

cat("Successfully matched", sum(!is.na(te_anno_parsed$matched_te_locus)), 
    "out of", nrow(te_anno_parsed), "annotation loci using Fuzzy Family + Spatial Overlap.\n")

# Build Integrated Master Table (ADDED superfamily)
final_te_summary <- te_anno_parsed %>%
  filter(!is.na(matched_te_locus)) %>%
  inner_join(
    te_summary_raw %>% 
      # Include superfamily here alongside te_locus and expression columns
      dplyr::select(te_locus, te_superfamily, overlapping_peaks, ends_with("_RNA_expr"), ends_with("_ATAC_access")),
    by = c("matched_te_locus" = "te_locus")
  ) %>%
  mutate(across(ends_with("_ATAC_access"), ~ replace_na(.x, 0)))

# Long-Format Transformation & 4-Case Categorization
threshold_rna  <- 0.50  
threshold_atac <- 0.30

custom_order <- c(
  "CySC + eSCC", "lSCC", "SdA + SdB", "GSC", "Gb", 
  "Sp-2", "Sp-4", "Sp-8", "Sp-16", "g1° SC", "g2° SC", "Spermatocytes"
)

# Convert RNA columns to long format (ADDED superfamily)
rna_long_te <- final_te_summary %>%
  dplyr::select(locus_id, TE, broad_class, te_superfamily, copy_length, reference_length, 
                relative_length, length_status, chrom, start_pos, end_pos, 
                ends_with("_RNA_expr")) %>%
  pivot_longer(
    cols      = ends_with("_RNA_expr"),
    names_to  = "celltype",
    values_to = "rna_expr"
  ) %>%
  mutate(celltype = gsub("_RNA_expr$", "", celltype))

# Convert ATAC columns to long format
atac_long_te <- final_te_summary %>%
  dplyr::select(locus_id, ends_with("_ATAC_access")) %>%
  pivot_longer(
    cols      = ends_with("_ATAC_access"),
    names_to  = "celltype",
    values_to = "atac_access"
  ) %>%
  mutate(celltype = gsub("_ATAC_access$", "", celltype))

# Combine and classify by dual threshold
te_celltype_classified <- rna_long_te %>%
  inner_join(atac_long_te, by = c("locus_id", "celltype")) %>%
  mutate(
    rna_expr    = ifelse(is.na(rna_expr), 0, rna_expr),
    atac_access = ifelse(is.na(atac_access), 0, atac_access),
    celltype    = factor(celltype, levels = custom_order),
    category    = case_when(
      rna_expr > threshold_rna  & atac_access > threshold_atac  ~ "RNA+ & ATAC+",
      rna_expr > threshold_rna  & atac_access <= threshold_atac ~ "RNA+ & ATAC-",
      rna_expr <= threshold_rna & atac_access > threshold_atac  ~ "RNA- & ATAC+",
      TRUE                                                      ~ "RNA- & ATAC-"
    )
  )

# Summary table comparing Full vs. Truncated TE counts per cell type
celltype_length_summary <- te_celltype_classified %>%
  group_by(celltype, length_status, category) %>%
  dplyr::summarise(te_count = n(), .groups = "drop") %>%
  pivot_wider(names_from = category, values_from = te_count, values_fill = 0)

cat("\n--- Cell Type Summary (Counts by Length Status) ---\n")
print(celltype_length_summary)

# Identify the top 6 most abundant superfamilies in the RNA+ & ATAC- state
top_superfamilies <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  count(te_superfamily, sort = TRUE) %>%
  top_n(18, n) %>%
  pull(te_superfamily)

# Compute expression statistics for top superfamilies
superfamily_expr_summary <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(te_superfamily %in% top_superfamilies) %>%
  group_by(celltype, length_status, te_superfamily) %>%
  summarise(
    mean_expr   = mean(rna_expr, na.rm = TRUE),
    median_expr = median(rna_expr, na.rm = TRUE),
    n_loci      = n(),
    .groups     = "drop"
  )

# Combined Plot (Full vs. Truncated Mean Expression across Superfamilies)
p_superfamily_combined <- ggplot(superfamily_expr_summary, 
                                 aes(x = celltype, y = mean_expr, 
                                     color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ te_superfamily, ncol = 3) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "Mean RNA Expression Level of Active TEs by Superfamily (RNA+/ATAC-)",
    subtitle = "Faceted by top TE superfamilies across testis cell types",
    x        = "Cell Type",
    y        = "Mean RNA Expression",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 11),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_superfamily_combined



### Looking at TEs based on the Regions of Chromatin
# Defining the regions of chromatin
regions_tbl <- tibble::tribble(
  ~chr, ~start, ~end, ~region,
  "2L", 1,        34496,    "Tel",
  "2L", 34497,    21806874, "Eu",
  "2L", 21806875, 23219612, "PCH",
  
  "2R", 1,        4651836,  "PCH",
  "2R", 4651837,  24535303, "Eu",
  "2R", 24535304, 24550778, "Tel",
  
  "3L", 1,        29781,    "Tel",
  "3L", 29782,    22811581, "Eu",
  "3L", 22811582, 27189634, "PCH",
  
  "3R", 1,        3415214,  "PCH",
  "3R", 3415215,  31253423, "Eu",
  "3R", 31253424, 31281498, "Tel",
  
  "X",  1,        138429,   "Tel",
  "X",  138430,   22110469, "Eu",
  "X",  22110470, 22604182, "PCH"
)

# Convert regions_tbl into a GRanges object
regions_gr <- GRanges(
  seqnames = regions_tbl$chr,
  ranges   = IRanges(start = regions_tbl$start, end = regions_tbl$end),
  chromatin_region = regions_tbl$region
)

# Match TE Loci with Chromatin Domains
te_chromatin_gr <- GRanges(
  seqnames = te_loci_df$chrom_std,
  ranges   = IRanges(start = te_loci_df$start_pos, end = te_loci_df$end_pos),
  locus_id = te_loci_df$locus_id
)

# Find overlaps between TEs and Chromatin Domains
domain_hits <- findOverlaps(te_chromatin_gr, regions_gr)

# Annotate te_loci_df with chromatin domain (default to "Unmapped/Heterochromatin" if outside bounds)
te_loci_df$chromatin_region <- "Other/Het"
te_loci_df$chromatin_region[queryHits(domain_hits)] <- regions_gr$chromatin_region[subjectHits(domain_hits)]

# Overall Genome-Wide TE Distribution by Chromatin Region
te_chromatin_overall <- te_loci_df %>%
  count(length_status, chromatin_region, name = "te_count") %>%
  group_by(length_status) %>%
  mutate(pct = round((te_count / sum(te_count)) * 100, 2))

cat("--- Overall Genome-Wide TE Distribution by Chromatin Region ---\n")
print(te_chromatin_overall)

# Add chromatin_region into te_celltype_classified
te_celltype_classified <- te_celltype_classified %>%
  left_join(
    te_loci_df %>% dplyr::select(locus_id, chromatin_region),
    by = "locus_id"
  )

# Calculate percentage of RNA+/ATAC- TEs within each Chromatin Region by Cell Type
chromatin_active_summary <- te_celltype_classified %>%
  filter(broad_class %in% c("DNA", "LTR", "LINE")) %>%
  group_by(celltype, length_status, chromatin_region, category) %>%
  dplyr::summarise(te_count = n(), .groups = "drop") %>%
  pivot_wider(names_from = category, values_from = te_count, values_fill = 0) %>%
  mutate(
    Total_Region_TEs = `RNA+ & ATAC+` + `RNA+ & ATAC-` + `RNA- & ATAC+` + `RNA- & ATAC-`,
    Active_RNA_Count = `RNA+ & ATAC-`,
    Pct_Active_RNA   = (Active_RNA_Count / Total_Region_TEs) * 100
  )

p_chromatin_domain <- chromatin_active_summary %>%
  filter(chromatin_region %in% c("Eu", "PCH", "Tel")) %>%
  ggplot(aes(x = celltype, y = Pct_Active_RNA, 
             color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ chromatin_region, ncol = 3) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(
    title    = "Proportion of Transcribed TEs (RNA+/ATAC-) by Chromatin Region",
    subtitle = "Faceted by Euchromatin (Eu), Pericentric Heterochromatin (PCH), and Telomeres (Tel)",
    x        = "Cell Type",
    y        = "Proportion of Loci (%)",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

p_chromatin_domain



### Looking at TE Expressions based on the Regions of Chromatin
# Summarize mean and median RNA expression for RNA+ & ATAC- loci by Chromatin Region
chromatin_expr_summary <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  # Filter out any unmapped contigs if desired
  filter(chromatin_region %in% c("Eu", "PCH", "Tel")) %>%
  group_by(celltype, length_status, chromatin_region) %>%
  summarise(
    mean_expr   = mean(rna_expr, na.rm = TRUE),
    median_expr = median(rna_expr, na.rm = TRUE),
    n_loci      = n(),
    .groups     = "drop"
  )

# Scatter Plot of Expression Level by Chromatin Domain
p_chromatin_expr <- ggplot(chromatin_expr_summary, 
                           aes(x = celltype, y = mean_expr, 
                               color = length_status, group = length_status)) +
  geom_point(size = 3, alpha = 0.9) +
  geom_line(linewidth = 0.8, linetype = "dashed") +
  facet_wrap(~ chromatin_region, ncol = 3) + # Uniform shared Y-axis across domains
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "Mean RNA Expression Level of Active TEs (RNA+/ATAC-) by Chromatin Region",
    subtitle = "Faceted by Euchromatin (Eu), Pericentric Heterochromatin (PCH), and Telomeres (Tel)",
    x        = "Cell Type",
    y        = "Mean RNA Expression",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

print(p_chromatin_expr)



### Exploring Telomeric Heterochromatic Regions
# Rank Superfamily Contributions in Telomeric Regions (RNA+/ATAC-)
telomeric_superfamily_summary <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(chromatin_region == "Tel") %>%
  group_by(te_superfamily) %>%
  summarise(
    total_active_loci = n(),                           # Number of active loci across cell types
    total_rna_output  = sum(rna_expr, na.rm = TRUE),   # Total sum of expression
    mean_rna_expr     = mean(rna_expr, na.rm = TRUE),  # Average expression magnitude
    median_rna_expr   = median(rna_expr, na.rm = TRUE),
    .groups           = "drop"
  ) %>%
  arrange(desc(total_rna_output))

# Print top contributing superfamilies in Telomeric regions
cat("--- Top Superfamilies Driving Expression in Telomeric Regions (RNA+/ATAC-) ---\n")
print(telomeric_superfamily_summary)

# Bar Plot: Total Expression Contribution by Superfamily in Telomeric Domain
p_tel_superfamily_bar <- telomeric_superfamily_summary %>%
  top_n(10, total_rna_output) %>% # Select top 10 superfamilies
  ggplot(aes(x = reorder(te_superfamily, total_rna_output), y = total_rna_output, fill = te_superfamily)) +
  geom_bar(stat = "identity", show.legend = FALSE, alpha = 0.85) +
  coord_flip() +
  labs(
    title    = "Top Superfamilies Contributing to Telomeric Expression (RNA+/ATAC-)",
    subtitle = "Ranked by aggregate RNA expression magnitude in Telomeric regions",
    x        = "Superfamily",
    y        = "Total Aggregate RNA Expression"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    axis.text.y = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank()
  )

p_tel_superfamily_bar

# Extract Physical TE Insertions in RNA+/ATAC- within Telomeric Heterochromatin
telomeric_poised_tes <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(chromatin_region == "Tel") %>%
  # Deduplicate across cell types to extract unique physical loci
  distinct(locus_id, .keep_all = TRUE) %>%
  dplyr::select(
    locus_id,
    TE,                 # Specific family name (e.g., HeT-A, TART-A, TAHRE)
    te_superfamily,        # Superfamily clade (e.g., Jockey)
    broad_class,        # Broad class (LINE, LTR, DNA)
    length_status,      # Full vs. Truncated
    chrom,
    start_pos,
    end_pos,
    chromatin_region
  ) %>%
  arrange(te_superfamily, TE, chrom, start_pos)

# Output summary counts to console
cat("--- Telomeric Heterochromatin TEs (RNA+/ATAC-) ---\n")
cat("Total unique physical insertions found:", nrow(telomeric_poised_tes), "\n\n")

# Display top 25 insertions
print(head(telomeric_poised_tes, 25))



### Explore Jockey's Contributions to RNA+/ATAC-
# Summarize Expression: Jockey vs. Non-Jockey across Chromatin Domains
jockey_chromatin_impact <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(chromatin_region %in% c("Eu", "PCH", "Tel")) %>%
  mutate(
    is_jockey = ifelse(te_superfamily == "Jockey", "Jockey Superfamily", "Other Superfamilies")
  ) %>%
  group_by(chromatin_region, is_jockey, length_status) %>%
  summarise(
    n_active_loci   = n(),
    mean_rna_expr   = mean(rna_expr, na.rm = TRUE),
    sum_rna_output  = sum(rna_expr, na.rm = TRUE),
    .groups         = "drop"
  ) %>%
  group_by(chromatin_region, length_status) %>%
  mutate(
    # Percentage of total RNA output in that domain contributed by Jockey
    pct_domain_rna_output = round((sum_rna_output / sum(sum_rna_output)) * 100, 2)
  )

cat("--- Jockey vs. Non-Jockey Expression Impact across Chromatin Domains ---\n")
jockey_chromatin_impact

# Find Jockey superfamily TE insertions
jockey_telomeric_loci_vector <- te_celltype_classified %>%
  filter(
    category == "RNA+ & ATAC-",
    chromatin_region == "Tel",
    te_superfamily == "Jockey"
  ) %>%
  pull(locus_id) %>%
  unique()

cat("Total unique Jockey telomeric locus IDs found:", length(jockey_telomeric_loci_vector), "\n\n")
print(head(jockey_telomeric_loci_vector, 30))

# Bar Plot: Mean Expression Level (Jockey vs. Other Superfamilies)
p_jockey_vs_other_expr <- ggplot(jockey_chromatin_impact, 
                                 aes(x = chromatin_region, y = mean_rna_expr, 
                                     fill = is_jockey)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, alpha = 0.9) +
  facet_wrap(~ length_status) +
  scale_fill_manual(values = c("Jockey Superfamily" = "firebrick3", "Other Superfamilies" = "grey40")) +
  labs(
    title    = "Mean RNA Expression of Active TEs (RNA+/ATAC-)",
    subtitle = "Comparing Jockey vs. Non-Jockey elements across Euchromatin, PCH, and Telomeres",
    x        = "Chromatin Region",
    y        = "Mean RNA Expression",
    fill     = "Superfamily Group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank()
  )

p_jockey_vs_other_expr

# Recalculate RNA+/ATAC- Baseline Percentages Excluding Jockey
baseline_denominators <- te_celltype_classified %>%
  group_by(length_status) %>%
  summarise(
    total_obs_all_tes   = n(),                                            # Total observations across all TEs
    total_obs_no_jockey = sum(te_superfamily != "Jockey" | is.na(te_superfamily)), # Total observations excluding Jockey
    .groups = "drop"
  )

# Compute active RNA+/ATAC- observation counts with and without Jockey
jockey_impact_table <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(length_status) %>%
  summarise(
    initial_active_obs   = n(),                                            # Active observations (All TEs)
    active_obs_no_jockey = sum(te_superfamily != "Jockey" | is.na(te_superfamily)), # Active observations (Excluding Jockey)
    jockey_active_obs    = sum(te_superfamily == "Jockey", na.rm = TRUE),     # Active observations from Jockey alone
    .groups = "drop"
  ) %>%
  inner_join(baseline_denominators, by = "length_status") %>%
  mutate(
    # Baseline active % (Your initial ~16% Full and ~11% Truncated figures)
    initial_pct_active = round((initial_active_obs / total_obs_all_tes) * 100, 2),
    
    # Option 1: % active out of ALL observations when Jockey's active signals are removed
    pct_active_fixed_denom = round((active_obs_no_jockey / total_obs_all_tes) * 100, 2),
    
    # Option 2: % active out of NON-JOCKEY observations only (removing Jockey from dataset)
    pct_active_filtered_denom = round((active_obs_no_jockey / total_obs_no_jockey) * 100, 2),
    
    # Percentage-point drop attributable directly to Jockey (Fixed Denominator)
    pct_point_drop = round(initial_pct_active - pct_active_fixed_denom, 2),
    
    # Relative reduction in active RNA+/ATAC- observations when Jockey is removed
    relative_reduction_pct = round((jockey_active_obs / initial_active_obs) * 100, 2)
  )

cat("--- Impact of Excluding Jockey on RNA+/ATAC- Baseline Percentages ---\n")
print(jockey_impact_table)



### Explore Other Superfamilies' Contributions to RNA+/ATAC-
# Filter Dataset for Eu & PCH Regions (Excluding Jockey)
non_jockey_eu_pch <- te_celltype_classified %>%
  filter(chromatin_region %in% c("Eu", "PCH")) %>%
  filter(te_superfamily != "Jockey" | is.na(te_superfamily))

# Metric A: Highest Insertion Count (Physical Loci)
top_insertions_summary <- non_jockey_eu_pch %>%
  # Deduplicate to physical loci level to avoid counting cell-type duplicates
  distinct(locus_id, chromatin_region, length_status, broad_class, te_superfamily) %>%
  group_by(chromatin_region, length_status, broad_class, te_superfamily) %>%
  summarise(
    insertion_count = n(),
    .groups          = "drop"
  ) %>%
  group_by(chromatin_region, length_status) %>%
  arrange(desc(insertion_count)) %>%
  slice_head(n = 5) # Top 5 per domain x length status

cat("--- Top 5 Superfamilies by Physical TE Insertion Count (Eu vs. PCH) ---\n")
print(top_insertions_summary, n = 30)

# Metric B: Highest Average RNA Expression (RNA+/ATAC- State)
top_expression_summary <- non_jockey_eu_pch %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(chromatin_region, length_status, broad_class, te_superfamily) %>%
  summarise(
    n_active_obs = n(),
    mean_expr    = mean(rna_expr, na.rm = TRUE),
    median_expr  = median(rna_expr, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  # Filter out low-n edge cases (require at least 5 active observations)
  filter(n_active_obs >= 5) %>%
  group_by(chromatin_region, length_status) %>%
  arrange(desc(mean_expr)) %>%
  slice_head(n = 5) # Top 5 per domain x length status

cat("\n--- Top 5 Superfamilies by Average RNA Expression (RNA+/ATAC-) ---\n")
print(top_expression_summary, n = 30)

# Metric C: Calculate Magnitude & Contribution of Superfamilies (RNA+/ATAC-)
poised_te_data <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(chromatin_region %in% c("Eu", "PCH", "Tel"))

superfamily_length_summary <- poised_te_data %>%
  group_by(te_superfamily, length_status) %>%
  summarise(
    unique_loci_count = n_distinct(locus_id),          # Physical locus count
    active_obs_count  = n(),                          # Active observations across cell types
    total_rna_output  = sum(rna_expr, na.rm = TRUE),  # Aggregate RNA expression
    mean_rna_expr     = mean(rna_expr, na.rm = TRUE), # Mean expression per active locus
    median_rna_expr   = median(rna_expr, na.rm = TRUE),
    .groups           = "drop"
  ) %>%
  group_by(length_status) %>%
  mutate(
    pct_of_poised_loci = round((unique_loci_count / sum(unique_loci_count)) * 100, 2),
    pct_of_total_rna   = round((total_rna_output / sum(total_rna_output)) * 100, 2)
  ) %>%
  arrange(length_status, desc(total_rna_output))

cat("--- Superfamily Breakdown of RNA+/ATAC- Scenario (Full vs. Truncated) ---\n")
print(superfamily_length_summary, n = 30)

top_8_superfamilies <- superfamily_length_summary %>%
  group_by(te_superfamily) %>%
  summarise(grand_total = sum(total_rna_output)) %>%
  slice_max(grand_total, n = 8) %>%
  pull(te_superfamily)

plot_data <- superfamily_length_summary %>%
  mutate(superfamily_grouped = ifelse(te_superfamily %in% top_8_superfamilies, te_superfamily, "Other"))

p_superfamily_magnitude <- ggplot(plot_data, 
                                  aes(x = length_status, y = total_rna_output, fill = superfamily_grouped)) +
  geom_bar(stat = "identity", position = "stack", width = 0.5, alpha = 0.9) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title    = "Aggregate RNA Expression Magnitude of RNA+/ATAC- TEs",
    subtitle = "Decomposed by Superfamily and Length Status (Full vs. Truncated)",
    x        = "Length Status",
    y        = "Total Aggregate RNA Expression",
    fill     = "Superfamily"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )

print(p_superfamily_magnitude)



### Observe TEs considering Superfamily, Full/Truncated, and Chromatin Region
# Recalculate Summary Preserving Chromatin Region
superfamily_region_summary <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  filter(chromatin_region %in% c("Eu", "PCH", "Tel")) %>%
  group_by(chromatin_region, te_superfamily, length_status) %>%
  summarise(
    total_rna_output = sum(rna_expr, na.rm = TRUE),
    unique_loci_count = n_distinct(locus_id),
    .groups = "drop"
  )

# Extract overall top 8 superfamilies across all regions to keep colors consistent
top_8_superfamilies <- superfamily_region_summary %>%
  group_by(te_superfamily) %>%
  summarise(grand_total = sum(total_rna_output), .groups = "drop") %>%
  slice_max(grand_total, n = 8) %>%
  pull(te_superfamily)

# Group remaining superfamilies into "Other"
plot_data_region <- superfamily_region_summary %>%
  mutate(
    superfamily_grouped = ifelse(te_superfamily %in% top_8_superfamilies, te_superfamily, "Other"),
    # Set explicit facet display order
    chromatin_region = factor(chromatin_region, levels = c("Eu", "PCH", "Tel"))
  )

# Faceted Stacked Bar Chart: Decomposed by Chromatin Region
p_superfamily_magnitude_region <- ggplot(
  plot_data_region, 
  aes(x = length_status, y = total_rna_output, fill = superfamily_grouped)
) +
  geom_bar(stat = "identity", position = "stack", width = 0.5, alpha = 0.9) +
  facet_wrap(~ chromatin_region, ncol = 3, scales = "free_y") + # Set scales = "fixed" if you want a direct magnitude comparison across domains
  scale_fill_brewer(palette = "Set2") +
  labs(
    title    = "Aggregate RNA Expression Magnitude of RNA+/ATAC- TEs",
    subtitle = "Decomposed by Chromatin Region, Superfamily, and Length Status",
    x        = "Length Status",
    y        = "Total Aggregate RNA Expression",
    fill     = "Superfamily"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    axis.text.x      = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_superfamily_magnitude_region)



### Looking into the RNA+/ATAC- Percentages
# Calculate Superfamily Decompositions of the 16% and 11% Baseline
length_denominators <- te_celltype_classified %>%
  group_by(length_status) %>%
  summarise(
    total_obs = n(), # Total locus x celltype observations in the entire dataset
    .groups   = "drop"
  )

# Decompose RNA+/ATAC- category by superfamily
superfamily_baseline_breakdown <- te_celltype_classified %>%
  filter(category == "RNA+ & ATAC-") %>%
  group_by(length_status, te_superfamily) %>%
  summarise(
    active_obs        = n(),                          # Active locus-celltype observations
    unique_loci_count = n_distinct(locus_id),          # Physical insertions represented
    total_rna_output  = sum(rna_expr, na.rm = TRUE),  # Aggregate RNA volume
    .groups           = "drop"
  ) %>%
  inner_join(length_denominators, by = "length_status") %>%
  group_by(length_status) %>%
  mutate(
    # A. Percentage-point contribution to the 16% / 11% totals
    pct_point_contrib = round((active_obs / total_obs) * 100, 2),
    
    # B. Share of the active RNA+/ATAC- pool alone (sums to 100% per length group)
    pct_of_active_pool = round((active_obs / sum(active_obs)) * 100, 2)
  ) %>%
  arrange(length_status, desc(pct_point_contrib))

# Print complete tabular output
cat("--- Superfamily Contributions to Baseline RNA+/ATAC- Percentages ---\n")
print(superfamily_baseline_breakdown, n = 40)

# Collapse smaller superfamilies into "Other" for visual clarity (top 7 retained)
top_superfamilies <- superfamily_baseline_breakdown %>%
  group_by(te_superfamily) %>%
  summarise(grand_obs = sum(active_obs), .groups = "drop") %>%
  slice_max(grand_obs, n = 7) %>%
  pull(te_superfamily)

plot_data_decomp <- superfamily_baseline_breakdown %>%
  mutate(
    superfamily_grouped = ifelse(te_superfamily %in% top_superfamilies, te_superfamily, "Other")
  ) %>%
  group_by(length_status, superfamily_grouped) %>%
  summarise(
    pct_point_contrib = sum(pct_point_contrib),
    .groups           = "drop"
  )

p_baseline_decomposition <- ggplot(
  plot_data_decomp, 
  aes(x = length_status, y = pct_point_contrib, fill = superfamily_grouped)
) +
  geom_bar(stat = "identity", width = 0.45, alpha = 0.9) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(
    title    = "Superfamily Breakdown of Baseline RNA+/ATAC- Percentages",
    subtitle = "Bar height represents total baseline %",
    x        = "Length Status",
    y        = "Percentage of Total Dataset Observations (%)",
    fill     = "Superfamily"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    axis.text.x      = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

p_baseline_decomposition



### Sensitivity Analysis
# Seurat Object
seu_sub <- readRDS("~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/seu_ATAC.rds")

# Build GRanges of your exact TE insertions (+ 500bp upstream for 5' promoters)
te_windows <- promoters(te_gr, upstream = 500, downstream = end(te_gr) - start(te_gr) + 1)
te_windows <- trim(te_windows)

# Clamp any start coordinate < 1 to 1 (prevents NA parsing errors in CreateChromatinAssay)
start(te_windows) <- pmax(1L, start(te_windows))

# Quantify raw ATAC fragments directly over every TE window
te_direct_counts <- FeatureMatrix(
  fragments = Fragments(seu_sub[["ATAC"]]),
  features = te_windows,
  cells = colnames(seu_sub)
)

# Align rownames and pass ranges explicitly so Signac doesn't re-parse strings
rownames(te_direct_counts) <- GRangesToString(te_windows)

seu_sub[["TE_ATAC_direct"]] <- CreateChromatinAssay(
  counts = te_direct_counts,
  ranges = te_windows
)
seu_sub <- RunTFIDF(seu_sub, assay = "TE_ATAC_direct")

# Extract cell-type averaged continuous ATAC signal
avg_te_atac_direct <- AverageExpression(
  seu_sub,
  assays = "TE_ATAC_direct",
  group.by = "harmony_celltype",
  slot = "data"
)$TE_ATAC_direct %>%
  as.data.frame()

# Attach exact locus_id (row order matches te_windows 1-to-1) and pivot to long format
avg_te_atac_direct$locus_id <- te_windows$locus_id

atac_direct_long <- avg_te_atac_direct %>%
  pivot_longer(
    cols      = -locus_id,
    names_to  = "celltype",
    values_to = "atac_direct"
  )

# Join continuous direct ATAC signal into your existing classified table
te_sensitivity_df <- te_celltype_classified %>%
  left_join(atac_direct_long, by = c("locus_id", "celltype")) %>%
  mutate(
    atac_direct = replace_na(atac_direct, 0),
    celltype    = factor(celltype, levels = custom_order)
  )

# New Thresholds
threshold_grid <- expand.grid(
  rna_cut  = c(0.25, 0.50, 0.75),
  atac_cut = c(0.00, 0.15, 0.30, 0.45)
)

# Sweep using continuous TE_ATAC_direct signal (no peak-calling filter)
sensitivity_direct_results <- pmap_dfr(threshold_grid, function(rna_cut, atac_cut) {
  te_sensitivity_df %>%
    mutate(
      category = case_when(
        rna_expr > rna_cut  & atac_direct > atac_cut  ~ "RNA+ & ATAC+",
        rna_expr > rna_cut  & atac_direct <= atac_cut ~ "RNA+ & ATAC-",
        rna_expr <= rna_cut & atac_direct > atac_cut  ~ "RNA- & ATAC+",
        TRUE                                          ~ "RNA- & ATAC-"
      )
    ) %>%
    group_by(celltype, length_status, category) %>%
    summarise(n = n(), .groups = "drop_last") %>%
    mutate(
      pct            = 100 * n / sum(n),
      rna_threshold  = rna_cut,
      atac_threshold = atac_cut,
      method         = "Direct_TE_ATAC"
    )
})

# Plot: How RNA+ & ATAC- and RNA+/- & ATAC+/- proportions behave across ATAC thresholds
p_sweep <- sensitivity_direct_results %>%
  filter(rna_threshold == 0.75, category %in% c("RNA+ & ATAC+", "RNA+ & ATAC-","RNA- & ATAC+", "RNA- & ATAC-")) %>%
  ggplot(aes(x = factor(atac_threshold), y = pct, fill = category)) +
  geom_col(position = "dodge") +
  facet_grid(length_status ~ celltype) +
  labs(
    title = "Sensitivity Analysis Across Continuous ATAC Thresholds (RNA > 0.50)",
    x     = "Continuous TE_ATAC_direct Threshold",
    y     = "Percentage of TE Loci (%)",
    fill  = "Classification"
  ) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_sweep


### Threshold percentages (without log)
all_categories <- c("RNA+ & ATAC+", "RNA+ & ATAC-", "RNA- & ATAC+", "RNA- & ATAC-")

# Compute counts and percentages per (celltype, length_status, threshold pair)
sensitivity_direct_complete <- pmap_dfr(threshold_grid, function(rna_cut, atac_cut) {
  te_sensitivity_df %>%
    mutate(
      category = factor(
        case_when(
          rna_expr > rna_cut  & atac_direct > atac_cut  ~ "RNA+ & ATAC+",
          rna_expr > rna_cut  & atac_direct <= atac_cut ~ "RNA+ & ATAC-",
          rna_expr <= rna_cut & atac_direct > atac_cut  ~ "RNA- & ATAC+",
          TRUE                                          ~ "RNA- & ATAC-"
        ),
        levels = all_categories
      )
    ) %>%
    group_by(celltype, length_status, category) %>%
    summarise(n = n(), .groups = "drop") %>%
    complete(celltype, length_status, category, fill = list(n = 0)) %>%
    group_by(celltype, length_status) %>%
    mutate(
      pct            = round(100 * n / sum(n), 2),
      rna_threshold  = rna_cut,
      atac_threshold = atac_cut
    ) %>%
    ungroup()
})

sensitivity_direct_complete

# TOTAL ACROSS ENTIRE DATASET (All Cell Types + Full & Truncated Combined -> 12 Rows)
total_all_loci_summary <- sensitivity_direct_complete %>%
  group_by(rna_threshold, atac_threshold, category) %>%
  summarise(total_n = sum(n), .groups = "drop_last") %>%
  mutate(
    total_observations = sum(total_n),
    total_pct          = round(100 * total_n / total_observations, 2)
  ) %>%
  ungroup() %>%
  dplyr::select(rna_threshold, atac_threshold, total_observations, category, total_pct) %>%
  pivot_wider(
    names_from  = category,
    values_from = total_pct,
    values_fill = 0
  ) %>%
  mutate(
    # Verification column confirming all 4 scenarios sum to ~100%
    row_sum_pct = round(`RNA+ & ATAC+` + `RNA+ & ATAC-` + `RNA- & ATAC+` + `RNA- & ATAC-`, 1)
  ) %>%
  arrange(rna_threshold, atac_threshold)

print(total_all_loci_summary, n = 12)

# TOTAL ACROSS ALL CELL TYPES, SPLIT BY FULL VS. TRUNCATED (24 Rows)
total_by_length_summary <- sensitivity_direct_complete %>%
  group_by(length_status, rna_threshold, atac_threshold, category) %>%
  summarise(total_n = sum(n), .groups = "drop_last") %>%
  mutate(
    total_observations = sum(total_n),
    total_pct          = round(100 * total_n / total_observations, 2)
  ) %>%
  ungroup() %>%
  dplyr::select(length_status, rna_threshold, atac_threshold, total_observations, category, total_pct) %>%
  pivot_wider(
    names_from  = category,
    values_from = total_pct,
    values_fill = 0
  ) %>%
  mutate(
    row_sum_pct = round(`RNA+ & ATAC+` + `RNA+ & ATAC-` + `RNA- & ATAC+` + `RNA- & ATAC-`, 1)
  ) %>%
  arrange(length_status, rna_threshold, atac_threshold)

print(total_by_length_summary, n = 24)



### Sensitivity Sweep (with log)
# Calibrated to empirical quartiles of log1p(atac_direct_kb)
threshold_grid_log <- expand.grid(
  rna_cut  = c(0.25, 0.50, 0.75),
  atac_cut = c(0, 1.4, 2.25, 2.85)
)

all_categories <- c("RNA+ & ATAC+", "RNA+ & ATAC-", "RNA- & ATAC+", "RNA- & ATAC-")

sensitivity_log_results <- pmap_dfr(threshold_grid_log, function(rna_cut, atac_cut) {
  te_sensitivity_df %>%
    mutate(
      category = factor(
        case_when(
          rna_expr > rna_cut  & log_atac_kb > atac_cut  ~ "RNA+ & ATAC+",
          rna_expr > rna_cut  & log_atac_kb <= atac_cut ~ "RNA+ & ATAC-",
          rna_expr <= rna_cut & log_atac_kb > atac_cut  ~ "RNA- & ATAC+",
          TRUE                                          ~ "RNA- & ATAC-"
        ),
        levels = all_categories
      )
    ) %>%
    group_by(celltype, length_status, category) %>%
    summarise(n = n(), .groups = "drop") %>%
    complete(celltype, length_status, category, fill = list(n = 0)) %>%
    group_by(celltype, length_status) %>%
    mutate(
      pct            = round(100 * n / sum(n), 2),
      rna_threshold  = rna_cut,
      atac_threshold = atac_cut
    ) %>%
    ungroup()
})

# Global Totals Across All 12 Threshold Combinations
total_log_all_loci <- sensitivity_log_results %>%
  group_by(rna_threshold, atac_threshold, category) %>%
  summarise(total_n = sum(n), .groups = "drop_last") %>%
  mutate(total_pct = round(100 * total_n / sum(total_n), 2)) %>%
  ungroup() %>%
  dplyr::select(-total_n) %>%
  pivot_wider(names_from = category, values_from = total_pct, values_fill = 0) %>%
  arrange(rna_threshold, atac_threshold)

print(total_log_all_loci, n = 12)

# Global Totals Split by Full vs. Truncated
total_log_by_length <- sensitivity_log_results %>%
  group_by(length_status, rna_threshold, atac_threshold, category) %>%
  summarise(total_n = sum(n), .groups = "drop_last") %>%
  mutate(total_pct = round(100 * total_n / sum(total_n), 2)) %>%
  ungroup() %>%
  dplyr::select(-total_n) %>%
  pivot_wider(names_from = category, values_from = total_pct, values_fill = 0) %>%
  arrange(length_status, rna_threshold, atac_threshold)

print(total_log_by_length, n = 24)



### Threshold-Free Continuous ATAC Analysis (Correlations & Distributions)
# Spearman correlation between continuous RNA expression & continuous direct ATAC per cell type
continuous_correlations <- te_sensitivity_df %>%
  group_by(celltype, length_status) %>%
  summarise(
    spearman_r_direct = cor(rna_expr, atac_direct, method = "spearman"),
    p_val_direct      = cor.test(rna_expr, atac_direct, method = "spearman", exact = FALSE)$p.value,
    spearman_r_peak   = cor(rna_expr, atac_access, method = "spearman"),
    .groups           = "drop"
  )

print(n=24, continuous_correlations)

# Compare continuous ATAC signal across RNA+ vs RNA- groups (without ATAC binary cutoffs)
p_continuous_dist <- te_sensitivity_df %>%
  mutate(rna_status = ifelse(rna_expr > 0.50, "RNA+ (>0.50)", "RNA- (<=0.50)")) %>%
  ggplot(aes(x = celltype, y = log1p(atac_direct), fill = rna_status)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.8) +
  facet_wrap(~ length_status, ncol = 1) +
  labs(
    title = "Continuous Direct ATAC Signal by TE Transcription Status",
    x     = "Cell Type",
    y     = "log1p(Mean Direct TE ATAC Signal)",
    fill  = "RNA Status"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_continuous_dist






### Summary Plot (Full/Truncated)
# Calculate Summary Percentages per Category and Length Status
te_category_summary <- te_celltype_classified %>%
  group_by(length_status, category) %>%
  summarise(
    obs_count = n(),
    .groups   = "drop_last"
  ) %>%
  mutate(
    percentage = round((obs_count / sum(obs_count)) * 100, 2)
  ) %>%
  ungroup()

# Display summary table in console
cat("--- Overall Percentage Breakdown Across 4 Categories ---\n")
print(te_category_summary)

# Set category factor order and distinct palette
category_colors <- c(
  "RNA+ & ATAC+" = "#2E7D32",  # Dark Green (Concordant Active)
  "RNA+ & ATAC-" = "#C62828",  # Deep Red (Active Transcription, Closed Chromatin)
  "RNA- & ATAC+" = "#1565C0",  # Strong Blue (Poised / Accessible, Silent)
  "RNA- & ATAC-" = "#757575"   # Neutral Grey (Silent & Closed)
)

te_category_summary <- te_category_summary %>%
  mutate(
    category = factor(category, levels = c("RNA+ & ATAC+", "RNA+ & ATAC-", "RNA- & ATAC+", "RNA- & ATAC-")),
    length_status = factor(length_status, levels = c("Full", "Truncated"))
  )

# Overall Bar Plot (Percentages by Length Status)
p_overall_category <- ggplot(te_category_summary, 
                             aes(x = length_status, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, alpha = 0.9) +
  geom_text(
    aes(label = paste0(percentage, "%")), 
    position = position_dodge(width = 0.8), 
    vjust = -0.5, 
    fontface = "bold", 
    size = 3.5
  ) +
  scale_fill_manual(values = category_colors) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, max(te_category_summary$percentage) * 1.15)) +
  labs(
    title    = "Proportion of TEs Across RNA/ATAC Dual Threshold Categories",
    subtitle = paste0("Thresholds: RNA > ", threshold_rna, " | ATAC > ", threshold_atac),
    x        = "Length Status",
    y        = "Percentage of Locus-Celltype Observations (%)",
    fill     = "Expression / Accessibility Category"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    axis.text.x      = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom"
  )

print(p_overall_category)

# Stacked Bar Chart Across Spermatogenesis Cell Types
celltype_category_summary <- te_celltype_classified %>%
  group_by(celltype, length_status, category) %>%
  summarise(
    obs_count = n(),
    .groups   = "drop_last"
  ) %>%
  mutate(
    percentage = round((obs_count / sum(obs_count)) * 100, 2)
  ) %>%
  ungroup() %>%
  mutate(
    category = factor(category, levels = c("RNA- & ATAC-", "RNA- & ATAC+", "RNA+ & ATAC-", "RNA+ & ATAC+")),
    celltype = factor(celltype, levels = custom_order)
  )

p_celltype_stacked <- ggplot(celltype_category_summary, 
                             aes(x = celltype, y = percentage, fill = category)) +
  geom_bar(stat = "identity", position = "fill", width = 0.75, alpha = 0.9) +
  facet_wrap(~ length_status, ncol = 1) +
  scale_fill_manual(values = category_colors) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title    = "TE Functional Category Proportions Across Testis Cell Types",
    subtitle = "Tracking shifts in RNA/ATAC status during germline development",
    x        = "Cell Type",
    y        = "Proportion of TE Loci (%)",
    fill     = "Category"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 10),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold", size = 12),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

print(p_celltype_stacked)



### Summary Plot (Both)
# Calculate Combined Category Percentages (Ignoring Length Status)
te_combined_summary <- te_celltype_classified %>%
  group_by(category) %>%
  summarise(
    obs_count = n(),
    .groups   = "drop"
  ) %>%
  mutate(
    percentage = round((obs_count / sum(obs_count)) * 100, 2),
    category   = factor(category, levels = c("RNA+ & ATAC+", "RNA+ & ATAC-", "RNA- & ATAC+", "RNA- & ATAC-"))
  )

# Print tabular summary to console
cat("--- Combined TE Category Percentages (Full + Truncated) ---\n")
print(te_combined_summary)

# Define matching color palette
category_colors <- c(
  "RNA+ & ATAC+" = "#2E7D32",  # Dark Green (Concordant Active)
  "RNA+ & ATAC-" = "#C62828",  # Deep Red (Active Transcription, Closed Chromatin)
  "RNA- & ATAC+" = "#1565C0",  # Strong Blue (Poised / Accessible, Silent)
  "RNA- & ATAC-" = "#757575"   # Neutral Grey (Silent & Closed)
)

# Generate Single Combined Bar Plot
p_te_combined <- ggplot(te_combined_summary, 
                        aes(x = category, y = percentage, fill = category)) +
  geom_bar(stat = "identity", width = 0.55, alpha = 0.9, show.legend = FALSE) +
  geom_text(
    aes(label = paste0(percentage, "%")), 
    vjust = -0.5, 
    fontface = "bold", 
    size = 4
  ) +
  scale_fill_manual(values = category_colors) +
  scale_y_continuous(
    labels = function(x) paste0(x, "%"), 
    limits = c(0, max(te_combined_summary$percentage) * 1.15)
  ) +
  labs(
    title    = "Combined TE Expression & Chromatin Accessibility",
    subtitle = paste0("All TE insertions (Full + Truncated) | Thresholds: RNA > ", threshold_rna, ", ATAC > ", threshold_atac),
    x        = "Functional Category",
    y        = "Percentage of Locus-Celltype Observations (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    axis.text.x      = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

print(p_te_combined)



### Checking Regions (Eu, PCH, Tel) of Where Peaks Lie (Both MACS3 and Fragment Peaks)
# Defining the regions of chromatin
regions_tbl <- tibble::tribble(
  ~chr, ~start, ~end, ~region,
  "2L", 1,        34496,    "Tel",
  "2L", 34497,    21806874, "Eu",
  "2L", 21806875, 23219612, "PCH",
  
  "2R", 1,        4651836,  "PCH",
  "2R", 4651837,  24535303, "Eu",
  "2R", 24535304, 24550778, "Tel",
  
  "3L", 1,        29781,    "Tel",
  "3L", 29782,    22811581, "Eu",
  "3L", 22811582, 27189634, "PCH",
  
  "3R", 1,        3415214,  "PCH",
  "3R", 3415215,  31253423, "Eu",
  "3R", 31253424, 31281498, "Tel",
  
  "X",  1,        138429,   "Tel",
  "X",  138430,   22110469, "Eu",
  "X",  22110470, 22604182, "PCH"
)

# Convert chromatin domain boundaries to GRanges
domains_gr <- GRanges(
  seqnames = regions_tbl$chr,
  ranges   = IRanges(start = regions_tbl$start, end = regions_tbl$end),
  region   = regions_tbl$region
)

## Map MACS3 (Significant) Peaks
# Extract GRanges of all called MACS3 peaks from your ATAC assay
macs3_peaks_gr <- granges(seu_sub[["ATAC"]])

# Overlap MACS3 peaks with chromatin domains (using midpoint or max overlap)
# Using resize(macs3_peaks_gr, width = 1, fix = "center") assigns each peak cleanly to a single domain
peak_midpoints <- resize(macs3_peaks_gr, width = 1, fix = "center")
hits_macs3 <- findOverlaps(peak_midpoints, domains_gr)

macs3_domain_df <- tibble(
  peak_id = GRangesToString(macs3_peaks_gr),
  chr     = as.character(seqnames(macs3_peaks_gr)),
  start   = start(macs3_peaks_gr),
  end     = end(macs3_peaks_gr),
  region  = NA_character_
)

macs3_domain_df$region[queryHits(hits_macs3)] <- domains_gr$region[subjectHits(hits_macs3)]
macs3_domain_df <- macs3_domain_df %>%
  mutate(region = replace_na(region, "Other_Chr")) # e.g., chr 4 or Y

# Summary count & percentage of all called MACS3 peaks across chromatin domains
macs3_summary <- macs3_domain_df %>%
  count(region, name = "n_macs3_peaks") %>%
  mutate(pct_macs3_peaks = round(100 * n_macs3_peaks / sum(n_macs3_peaks), 2))

print(macs3_summary)

## Map Fragment (All) Peaks
# Ensure length-normalized and log1p-transformed direct ATAC columns exist
te_sensitivity_df <- te_sensitivity_df %>%
  mutate(
    window_kb      = (end_pos - start_pos + 501) / 1000,
    atac_direct_kb = atac_direct / window_kb,
    log_atac_kb    = log1p(atac_direct_kb)
  )

# Run the domain comparison summary
domain_comparison <- te_sensitivity_df %>%
  group_by(chrom_domain, length_status) %>%
  summarise(
    total_obs                   = n(),
    pct_with_macs3_peak         = round(100 * mean(atac_access > 0), 2),
    pct_macs3_above_0.30        = round(100 * mean(atac_access > 0.30), 2),
    pct_direct_any_frag         = round(100 * mean(log_atac_kb > 0), 2),
    median_log_direct_kb        = round(median(log_atac_kb), 3),
    pct_RNA_pos_ATAC_neg_peak   = round(100 * mean(rna_expr > 0.50 & atac_access <= 0.30), 2),
    pct_RNA_pos_ATAC_neg_direct = round(100 * mean(rna_expr > 0.50 & log_atac_kb <= 2.25), 2),
    .groups = "drop"
  )

print(domain_comparison)



### Checking Regions (Intergenic, Genic) of Where Peaks Lie (Both MACS3 and Fragment Peaks)
# Load Reference Annotations (Host Genes & Chromatin Domains)
gtf_gr <- rtracklayer::import("~/Desktop/GitHub/scTELL_ArchR_Project/w1118_v4_sorted.protein_coding.gtf")

genes_gr          <- gtf_gr[gtf_gr$type == "gene"]
exons_gr          <- gtf_gr[gtf_gr$type == "exon"]
host_promoters_gr <- trim(promoters(genes_gr, upstream = 250, downstream = 100))

domains_gr <- GRanges(
  seqnames = regions_tbl$chr,
  ranges   = IRanges(start = regions_tbl$start, end = regions_tbl$end),
  region   = regions_tbl$region
)

# Strand-aware Drosophila TE 5' promoter windows (-100 bp flank to +500 bp inside 5' TE end)
te_5prime_prom <- promoters(
  te_gr,
  upstream   = 100,
  downstream = pmin(500L, width(te_gr))
)
te_5prime_prom <- trim(te_5prime_prom)
start(te_5prime_prom) <- pmax(1L, start(te_5prime_prom))

# Helper function to annotate any GRanges object with Genic/Intergenic & Chromatin Domain
annotate_te_locations <- function(gr) {
  # Genic vs. Intergenic (strand-agnostic overlap with protein-coding genes)
  is_gene      <- overlapsAny(gr, genes_gr, ignore.strand = TRUE)
  is_exon      <- overlapsAny(gr, exons_gr, ignore.strand = TRUE)
  is_host_prom <- overlapsAny(gr, host_promoters_gr, ignore.strand = TRUE)
  
  # Strand-specific orientation relative to host genes
  is_sense <- overlapsAny(gr, genes_gr, ignore.strand = FALSE)
  is_anti  <- overlapsAny(gr, invertStrand(genes_gr), ignore.strand = FALSE)
  
  # Chromatin domain via interval midpoint (Eu, PCH, Tel, or Other_Chr)
  mid_gr <- resize(gr, width = 1, fix = "center")
  hits   <- findOverlaps(mid_gr, domains_gr)
  domain <- rep(NA_character_, length(gr))
  domain[queryHits(hits)] <- domains_gr$region[subjectHits(hits)]
  
  tibble(
    genic_status = ifelse(is_gene, "Genic", "Intergenic"),
    sub_region   = case_when(
      is_host_prom             ~ "Near_Host_Promoter (-250/+100bp)",
      is_exon                  ~ "Genic_Exonic",
      is_gene & !is_exon       ~ "Genic_Intronic",
      TRUE                     ~ "Intergenic"
    ),
    host_orientation = case_when(
      !is_gene                 ~ "Intergenic",
      is_sense & !is_anti      ~ "Genic_Sense",
      !is_sense & is_anti      ~ "Genic_Antisense",
      TRUE                     ~ "Genic_Both_Strands"
    ),
    chrom_domain = replace_na(domain, "Other_Chr")
  )
}

# Significant MACS3 Peak Overlaps
macs3_peaks_gr <- granges(seu_sub[["ATAC"]])

# Subset strictly to MACS3 peaks that overlap a TE insertion (or TE 5' promoter)
te_macs3_peaks_gr <- subsetByOverlaps(macs3_peaks_gr, te_5prime_prom, ignore.strand = TRUE)
# Note: Use `te_gr` instead of `te_5prime_prom` above if you want MACS3 peaks overlapping ANY part of a TE

macs3_te_only_df <- annotate_te_locations(te_macs3_peaks_gr) %>%
  mutate(
    method  = "MACS3_TE_Peaks",
    peak_id = GRangesToString(te_macs3_peaks_gr)
  )

# Summary: Genic vs. Intergenic for TE-overlapping MACS3 Peaks
macs3_te_genic_pct <- macs3_te_only_df %>%
  count(method, genic_status, sub_region, name = "n") %>%
  mutate(pct = round(100 * n / sum(n), 2))

print(macs3_te_genic_pct)

# Fragment Window from Tn5 Overlap
# Keep only TE 5' promoter windows with actual detected fragments (counts > 0)
has_5p_frags <- rowSums(GetAssayData(seu_sub, assay = "TE_ATAC_5prime", layer = "counts")) > 0
active_te_5p_gr <- te_5prime_prom[has_5p_frags]

frag_te_only_df <- annotate_te_locations(active_te_5p_gr) %>%
  mutate(
    method        = "Direct_TE_5prime_Windows",
    locus_id      = active_te_5p_gr$locus_id,
    length_status = active_te_5p_gr$length_status
  )

# Summary: Genic vs. Intergenic for Direct TE Fragment Windows
frag_te_genic_pct <- frag_te_only_df %>%
  count(method, genic_status, sub_region, name = "n") %>%
  mutate(pct = round(100 * n / sum(n), 2))

print(frag_te_genic_pct)

# Comparison between MACS3 TE Peaks vs. Direct TE Windows
# A. Overall Genic vs. Intergenic percentages
genic_side_by_side <- bind_rows(
  macs3_te_only_df %>% dplyr::select(method, genic_status, sub_region, chrom_domain),
  frag_te_only_df  %>% dplyr::select(method, genic_status, sub_region, chrom_domain)
) %>%
  group_by(method, genic_status) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()

print(genic_side_by_side)

# B. Detailed sub-region + chromatin domain percentages
detailed_side_by_side <- bind_rows(
  macs3_te_only_df %>% dplyr::select(method, genic_status, sub_region, chrom_domain),
  frag_te_only_df  %>% dplyr::select(method, genic_status, sub_region, chrom_domain)
) %>%
  group_by(method, chrom_domain, genic_status, sub_region) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  group_by(method) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()

print(detailed_side_by_side, n = 31)



###  Matrix of Presence/Absence and Upset Plot
# Load Summary Table
te_summary <- read_excel("~/Desktop/GitHub/SoloTE_and_scTELL_Analysis/Graphs_and_Spreadsheets/TE_Loci_Expression_and_Accessibility_Summary.xlsx")

custom_order <- c(
  "Hub", "CySC + eSCC", "lSCC", "SdA + SdB", "TEC",
  "GSC", "Gb", "Sp-2", "Sp-4", "Sp-8", "Sp-16",
  "g1° SC", "g2° SC", "Spermatocytes"
)

# Build Binary (1/0) Matrix (No rows dropped)
te_peak_binary_full <- te_summary %>%
  # Use te_locus (or locus_id if that is your column name in the Excel sheet)
  dplyr::select(te_locus, ends_with("_ATAC_access")) %>%
  rename_with(~ gsub("_ATAC_access$", "", .x), ends_with("_ATAC_access")) %>%
  # Convert NA and 0 to 0L; convert any positive peak signal (> 0) to 1L
  mutate(across(-te_locus, ~ ifelse(!is.na(.x) & .x > 0, 1L, 0L)))

# Order cell-type columns
present_celltypes <- intersect(custom_order, colnames(te_peak_binary_full))
te_peak_binary_full <- te_peak_binary_full %>%
  dplyr::select(te_locus, all_of(present_celltypes))

# Convert tibble to base data.frame for UpSetR
upset_df_full <- as.data.frame(te_peak_binary_full)
rownames(upset_df_full) <- upset_df_full$te_locus
upset_df_full$te_locus <- NULL

# Generate Upset Plot
upset(
  upset_df_full,
  sets = rev(present_celltypes),
  keep.order = TRUE,
  order.by = "freq",
  nsets = length(present_celltypes),
  nintersects = 25,
  # empty.intersects = "on",   # <-- Displays the ~8,100 all-zero loci
  mainbar.y.label = "TE Loci Count (Including Closed Chromatin)",
  sets.x.label = "Total Accessible TE Loci per Cell Type"
)































# ==============================================================================
# SECTION 3: Visualizations (Scatter Plots & Heatmaps)
# ==============================================================================

### 1. Global Scatter Plot Split by Length Status
scatter_te_data <- te_celltype_classified %>%
  filter(!is.na(rna_expr) & !is.na(atac_access)) %>%
  mutate(
    log_rna  = log1p(rna_expr),
    log_atac = log1p(atac_access)
  )

p_global_te <- ggplot(scatter_te_data, aes(x = log_atac, y = log_rna, color = length_status)) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  geom_vline(xintercept = log1p(threshold_atac), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = log1p(threshold_rna), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "TE Expression vs. Chromatin Accessibility",
    subtitle = "Comparing Full-Length vs. Truncated Transposable Elements",
    x        = "Chromatin Accessibility (log1p ATAC Signal)",
    y        = "TE Expression (log1p RNA Expression)",
    color    = "Length Status"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14))

p_global_te

### 2. Faceted Scatter Plot Across Cell Types
p_faceted_te <- ggplot(scatter_te_data, aes(x = log_atac, y = log_rna, color = length_status)) +
  geom_point(alpha = 0.2, size = 0.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
  facet_wrap(~ celltype, ncol = 4) +
  scale_color_manual(values = c("Full" = "firebrick", "Truncated" = "dodgerblue4")) +
  labs(
    title    = "TE Expression vs. Accessibility Across Cell Types",
    subtitle = "Stratified by Full vs. Truncated TE Annotation",
    x        = "Chromatin Accessibility (log1p ATAC Signal)",
    y        = "TE Expression (log1p RNA Expression)",
    color    = "Length Status"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 13),
    strip.background = element_rect(fill = "grey92"),
    strip.text       = element_text(face = "bold")
  )

p_faceted_te

### 3. Heatmap of Top Variable TEs Stratified by Length Status
top_variable_loci <- te_celltype_classified %>%
  group_by(locus_id) %>%
  dplyr::summarise(var_rna = var(rna_expr), .groups = "drop") %>%
  arrange(desc(var_rna)) %>%
  slice(1:20) %>%
  pull(locus_id)

heatmap_data <- te_celltype_classified %>%
  filter(locus_id %in% top_variable_loci) %>%
  dplyr::select(locus_id, TE, length_status, celltype, rna_expr, atac_access) %>%
  pivot_longer(
    cols      = c(rna_expr, atac_access),
    names_to  = "Modality",
    values_to = "Signal"
  ) %>%
  mutate(
    Modality    = ifelse(Modality == "rna_expr", "RNA Expression", "ATAC Accessibility"),
    log2_signal = log2(Signal + 1),
    celltype    = factor(celltype, levels = rev(custom_order)),
    Modality    = factor(Modality, levels = c("RNA Expression", "ATAC Accessibility"))
  )

p_heatmap_te <- ggplot(heatmap_data, aes(x = locus_id, y = celltype, fill = log2_signal)) +
  geom_tile(color = "grey90", linewidth = 0.2) +
  facet_grid(length_status ~ Modality, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "white", high = "darkred", name = "log2(Signal + 1)") +
  labs(
    title = "TE Expression vs. Accessibility (Top Variable Loci)",
    x     = "TE Locus ID",
    y     = "Cell Type"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    strip.background = element_rect(fill = "grey92", color = "black"),
    strip.text       = element_text(size = 10, face = "bold")
  )

print(p_heatmap_te)