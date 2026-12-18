# =============================================================================
# 07 - Within-tumor correlation between pathway gene expression and
#      mature miRNA repertoire diversity (Shannon H)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Normal samples are set aside. Within each cancer type, for every primary
#   tumor that has both RNA-seq and miRNA-seq data:
#     1) Shannon diversity (H) of its mature miRNA pool
#     2) expression of the six major pathway components
#   and the Spearman correlation between the two across tumors.
#   The result is the input of 08_plot_DICER1_threshold.R (Figure 3).
#
# DIVERSITY
#   H = -sum(p_i * log2 p_i), where p_i is the share of miRNA i in the
#   tumor's mature miRNA reads. H is scale-invariant, so it does not depend
#   on library size (normalizing by a size factor leaves every p_i unchanged).
#   Only miRNAs that passed the low-count filter in script 05 are used.
#
# MATCHING
#   RNA-seq and miRNA-seq data are matched by sample barcode (first 15
#   characters, e.g. TCGA-AB-1234-01). If a sample has several aliquots,
#   their values are averaged.
#
# MULTIPLE TESTING
#   BH adjustment across all tests (6 genes x 13 cancer types).
#
# INPUT   01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           NormalizedCount_<CODE>.csv           (01_run_DESeq2_analysis.R)
#         02_TCGA_miRNA/results_by_cancer/TCGA-<CODE>/
#           miRNA_raw_counts_<CODE>.csv          (05_TCGA_miRNA_...R)
#           miRNA_DESeq2_results_<CODE>.csv      (05_TCGA_miRNA_...R)
#
# OUTPUT  07_DICER1_diversity/
#           tumor_miRNA_diversity_and_expression.csv  one row per tumor
#           spearman_diversity_vs_expression.csv      Cancer, Gene, n, rho, p, padj
#
# REQUIREMENTS
#   R >= 4.0, dplyr, readr, tidyr
#     install.packages(c("dplyr", "readr", "tidyr"))
#
# USAGE
#   Run from the project root directory, after scripts 01 and 05:
#     Rscript "R scripts/07_DICER1_miRNA_diversity.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(tidyr)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

cancer_projects <- c(
  COAD = "TCGA-COAD", ESCA = "TCGA-ESCA", BLCA = "TCGA-BLCA",
  BRCA = "TCGA-BRCA", LUAD = "TCGA-LUAD", LUSC = "TCGA-LUSC",
  KIRC = "TCGA-KIRC", LIHC = "TCGA-LIHC", THCA = "TCGA-THCA",
  UCEC = "TCGA-UCEC", GBM  = "TCGA-GBM",  STAD = "TCGA-STAD",
  PRAD = "TCGA-PRAD"
)

# The six major components of the pathway
major_components <- c("AGO2", "DROSHA", "DICER1", "TARBP2", "XPO1", "XPO5")

# Primary tumor sample type code in the TCGA barcode (positions 14-15)
TUMOR_CODE <- "01"

# Number of barcode characters that identify one sample (TCGA-AB-1234-01)
SAMPLE_KEY_LENGTH <- 15


# Paths
# -----------------------------------------------------------------------------

mrna_dir  <- file.path(project_dir, "01_TCGA_expression", "results_by_cancer")
mirna_dir <- file.path(project_dir, "02_TCGA_miRNA", "results_by_cancer")
out_dir   <- file.path(project_dir, "07_DICER1_diversity")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# Helpers
# -----------------------------------------------------------------------------

sample_key <- function(barcode) substr(barcode, 1, SAMPLE_KEY_LENGTH)

is_tumor <- function(barcode) substr(barcode, 14, 15) == TUMOR_CODE

shannon <- function(counts) {
  counts <- counts[!is.na(counts) & counts > 0]
  if (length(counts) < 2) return(NA_real_)
  p <- counts / sum(counts)
  -sum(p * log2(p))
}

read_required <- function(path) {
  if (!file.exists(path)) {
    stop("Input file not found:\n  ", path,
         "\nRun 01_run_DESeq2_analysis.R and ",
         "05_TCGA_miRNA_download_and_analysis.R first.")
  }
  read_csv(path, show_col_types = FALSE)
}


# Per-tumor diversity and gene expression
# -----------------------------------------------------------------------------
# Aliquots of the same sample are averaged (key = first 15 barcode characters).

diversity_list  <- list()
expression_list <- list()

for (code in names(cancer_projects)) {
  
  project_id <- cancer_projects[[code]]
  
  # Mature miRNA counts from script 05, restricted to the miRNAs tested there
  tested <- read_required(file.path(mirna_dir, project_id,
                                    paste0("miRNA_DESeq2_results_", code,
                                           ".csv")))$MIMAT_ID
  mir <- read_required(file.path(mirna_dir, project_id,
                                 paste0("miRNA_raw_counts_", code, ".csv")))
  mir_mat <- as.matrix(mir[mir$MIMAT_ID %in% tested, -1])
  
  diversity_list[[code]] <- data.frame(
    Cancer    = code,
    Barcode   = colnames(mir_mat),
    Shannon_H = apply(mir_mat, 2, shannon)
  )
  
  # Gene expression: log2(normalized count + 1) from script 01
  mrna <- read_required(file.path(mrna_dir, project_id,
                                  paste0("NormalizedCount_", code, ".csv")))
  expression_list[[code]] <- mrna %>%
    filter(Gene %in% major_components) %>%
    pivot_longer(-Gene, names_to = "Barcode", values_to = "Expression") %>%
    mutate(Cancer = code)
}

diversity <- bind_rows(diversity_list) %>%
  filter(is_tumor(Barcode)) %>%
  mutate(Sample = sample_key(Barcode)) %>%
  group_by(Cancer, Sample) %>%
  summarise(Shannon_H = mean(Shannon_H, na.rm = TRUE), .groups = "drop")

expression <- bind_rows(expression_list) %>%
  filter(is_tumor(Barcode)) %>%
  mutate(Sample = sample_key(Barcode)) %>%
  group_by(Cancer, Gene, Sample) %>%
  summarise(Expression = mean(Expression, na.rm = TRUE), .groups = "drop")

joined <- inner_join(diversity, expression, by = c("Cancer", "Sample")) %>%
  filter(!is.na(Shannon_H), !is.na(Expression))

cat("\n--- Matched tumors per cancer type ---\n")
print(as.data.frame(count(filter(joined, Gene == "DICER1"), Cancer,
                          name = "n_matched_tumors")))

write_csv(
  pivot_wider(joined, names_from = Gene, values_from = Expression),
  file.path(out_dir, "tumor_miRNA_diversity_and_expression.csv")
)


# Spearman correlation per cancer type and gene, BH across all tests
# -----------------------------------------------------------------------------

cors <- joined %>%
  group_by(Cancer, Gene) %>%
  summarise(
    n   = n(),
    rho = cor(Expression, Shannon_H, method = "spearman"),
    p   = suppressWarnings(
      cor.test(Expression, Shannon_H, method = "spearman")$p.value),
    .groups = "drop"
  ) %>%
  mutate(padj = p.adjust(p, method = "BH")) %>%
  arrange(Gene, desc(rho))

write_csv(cors, file.path(out_dir, "spearman_diversity_vs_expression.csv"))

cat("\n--- DICER1 vs miRNA diversity, within tumors ---\n")
print(as.data.frame(filter(cors, Gene == "DICER1")), digits = 3)

message("\nDone. Output: ", out_dir)