# =============================================================================
# 16 - Sample-level copy number - expression correlation of the six major
#      components in 13 TCGA cancer types (Supplementary Table)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Within each cancer type, correlate gene-level absolute copy number with
#   RNA expression of the same gene across individual primary tumors
#   (Spearman), for the six major components (6 genes x 13 cancers = 78 tests).
#
# DATA
#   Expression : STAR counts of primary tumors (downloaded by script 00),
#                size-factor normalized across the tumors of each cancer type,
#                log2(normalized count + 1)
#   Copy number: GDC "Gene Level Copy Number", workflow "ABSOLUTE LiftOver"
#                (downloaded by this script)
#   Tumors are matched by patient barcode (first 12 characters); several
#   aliquots of one patient are averaged.
#
# STATISTICS
#   Spearman correlation per gene and cancer type; BH adjustment across all
#   78 tests.
#
# INPUT   Data/TCGA_raw_data/        (00_download_TCGA_data.R)
#         05_TCGA_integration/tcga_expression_alteration_integration_summary.csv
#           optional, adds the alteration frequency of each gene
#           (15_plot_expression_alteration_integration.R)
#
# OUTPUT  Data/TCGA_CNV_data/        raw GDC copy number files
#         06_CNV_expression/
#           CNV_expression_matched_data_all_cancers.csv
#           CNV_expression_coupling_table.csv      (Supplementary Table)
#
# REQUIREMENTS
#   R >= 4.0, TCGAbiolinks, SummarizedExperiment, DESeq2 (Bioconductor),
#   dplyr, tidyr, tibble, readr
#   Internet connection for the copy number download.
#
# USAGE
#   Run from the project root directory, after script 00:
#     Rscript "R scripts/16_CNV_expression_correlation.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
})


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

cancers <- c("COAD", "ESCA", "BLCA", "BRCA", "LUAD", "LUSC", "KIRC",
             "LIHC", "THCA", "UCEC", "GBM", "STAD", "PRAD")

genes_of_interest <- c("DROSHA", "DICER1", "XPO1", "XPO5", "TARBP2", "AGO2")

FDR_CUT <- 0.05


# Paths
# -----------------------------------------------------------------------------

tcga_data_dir <- file.path(project_dir, "Data", "TCGA_raw_data")
cnv_data_dir  <- file.path(project_dir, "Data", "TCGA_CNV_data")
out_dir       <- file.path(project_dir, "06_CNV_expression")

alteration_file <- file.path(project_dir, "05_TCGA_integration",
                             "tcga_expression_alteration_integration_summary.csv")

dir.create(cnv_data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir,      recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(tcga_data_dir)) {
  stop("The TCGA raw data directory does not exist:\n  ", tcga_data_dir,
       "\nRun 00_download_TCGA_data.R first.")
}


# Helpers
# -----------------------------------------------------------------------------

# Rows of the genes of interest, named by gene symbol
extract_genes <- function(mat, symbols) {
  idx <- match(genes_of_interest, symbols)
  if (anyNA(idx)) {
    stop("Genes not found: ",
         paste(genes_of_interest[is.na(idx)], collapse = ", "))
  }
  out <- mat[idx, , drop = FALSE]
  rownames(out) <- genes_of_interest
  out
}

# Gene x sample matrix -> one value per patient and gene
to_patient_long <- function(mat, value_name) {
  as.data.frame(t(mat)) %>%
    rownames_to_column("sample_barcode") %>%
    mutate(patient_id = substr(sample_barcode, 1, 12)) %>%
    pivot_longer(all_of(genes_of_interest),
                 names_to = "gene", values_to = "value") %>%
    mutate(value = as.numeric(value)) %>%
    group_by(patient_id, gene) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    rename(!!value_name := value)
}


# Matched expression and copy number for one cancer type
# -----------------------------------------------------------------------------

get_matched_data <- function(cancer) {
  
  project <- paste0("TCGA-", cancer)
  message("\n", project)
  
  # Expression of primary tumors
  query_expression <- GDCquery(
    project = project,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type = "Primary Tumor"
  )
  
  expression_se <- GDCprepare(query_expression, directory = tcga_data_dir)
  
  raw_counts <- assay(expression_se, "unstranded")
  
  # Size factors estimated on all genes of the tumors of this cancer type
  size_factors <- estimateSizeFactorsForMatrix(raw_counts)
  log2_expression <- log2(sweep(raw_counts, 2, size_factors, "/") + 1)
  
  expression_long <- to_patient_long(
    extract_genes(log2_expression, rowData(expression_se)$gene_name),
    "expression"
  )
  
  # Gene-level absolute copy number of primary tumors
  query_cnv <- GDCquery(
    project = project,
    data.category = "Copy Number Variation",
    data.type = "Gene Level Copy Number",
    workflow.type = "ABSOLUTE LiftOver",
    access = "open",
    sample.type = "Primary Tumor"
  )
  
  # Files already present are not downloaded again
  GDCdownload(query_cnv, method = "api", directory = cnv_data_dir,
              files.per.chunk = 20)
  
  cnv_se <- GDCprepare(query_cnv, directory = cnv_data_dir)
  
  cnv_long <- to_patient_long(
    extract_genes(assay(cnv_se, "copy_number"), rowData(cnv_se)$gene_name),
    "copy_number"
  )
  
  inner_join(expression_long, cnv_long, by = c("patient_id", "gene")) %>%
    filter(is.finite(expression), is.finite(copy_number)) %>%
    mutate(Cancer = cancer)
}


# Run all cancer types
# -----------------------------------------------------------------------------

matched_data <- bind_rows(lapply(cancers, get_matched_data))

write_csv(matched_data,
          file.path(out_dir, "CNV_expression_matched_data_all_cancers.csv"))


# Spearman correlation per gene and cancer type, BH across all tests
# -----------------------------------------------------------------------------

coupling <- matched_data %>%
  group_by(Gene = gene, Cancer) %>%
  summarise(
    n   = n(),
    rho = cor(expression, copy_number, method = "spearman"),
    p   = suppressWarnings(
      cor.test(expression, copy_number, method = "spearman",
               exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  mutate(
    fdr         = p.adjust(p, method = "BH"),
    significant = fdr < FDR_CUT,
    Cancer      = factor(Cancer, levels = cancers)
  ) %>%
  arrange(Cancer, Gene)

# Alteration frequency of each gene (optional, from script 15)
if (file.exists(alteration_file)) {
  coupling <- coupling %>%
    left_join(
      read_csv(alteration_file, show_col_types = FALSE) %>%
        select(Cancer, Gene, total_alt_freq = Total_Alteration_Frequency) %>%
        mutate(Cancer = factor(Cancer, levels = cancers)),
      by = c("Cancer", "Gene")
    )
}

write_csv(coupling, file.path(out_dir, "CNV_expression_coupling_table.csv"))


# Numbers quoted in the Results text
# -----------------------------------------------------------------------------

sig <- filter(coupling, significant)

cat("\n=== Copy number - expression coupling ===\n")
cat("Tests                         :", nrow(coupling), "\n")
cat("Significant (FDR < 0.05)      :", nrow(sig), "\n")
cat("  of which positive           :", sum(sig$rho > 0), "\n")
cat("Median rho (all 78 tests)      :", round(median(coupling$rho), 3), "\n")
top <- slice_max(coupling, rho, n = 1)
cat("Maximum rho                   :", round(top$rho, 3),
    "(", as.character(top$Gene), "in", as.character(top$Cancer), ")\n")
cat("Not significant               :\n")
print(as.data.frame(filter(coupling, !significant) %>%
                      select(Cancer, Gene, n, rho, fdr)),
      row.names = FALSE, digits = 3)