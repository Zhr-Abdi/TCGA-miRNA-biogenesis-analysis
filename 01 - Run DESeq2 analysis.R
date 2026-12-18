# =============================================================================
# 01 - Differential expression of 16 miRNA biogenesis genes (tumor vs normal)
#      in 13 TCGA cancer types with DESeq2
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   For each cancer type, compare primary tumors (TP) with solid tissue
#   normals (NT) using DESeq2 on raw STAR counts, and extract the results of
#   the 16 pathway genes.
#
#   Design: ~ group (Tumor vs Normal). Tumor and normal samples are treated
#   as two independent groups; the analysis is NOT paired.
#
# INPUT   Data/TCGA_raw_data/   raw GDC files from 00_download_TCGA_data.R
#
# OUTPUT  01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           NormalizedCount_<CODE>.csv                 log2(normalized count + 1)
#           DESeq2_results_all_genes_<CODE>.csv        all genes
#           DESeq2_results_selected_16_genes_<CODE>.csv the 16 pathway genes
#         01_TCGA_expression/combined_results/
#           sample_sizes_by_cancer.csv                 tumor / normal n per cancer
#           sessionInfo_01_DESeq2.txt
#
# METHOD NOTES (report these in the Methods section)
#   - Genes with a total count < 10 across all samples are removed.
#   - When several Ensembl IDs map to the same gene symbol, the first one is
#     kept.
#   - p values and BH-adjusted p values come from DESeq2 (Wald test) across
#     all genes; log2 fold changes are shrunk with lfcShrink(type = "normal").
#
# REQUIREMENTS
#   R >= 4.0 and the Bioconductor packages TCGAbiolinks, SummarizedExperiment,
#   DESeq2, AnnotationDbi and org.Hs.eg.db:
#     install.packages("BiocManager")
#     BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment", "DESeq2",
#                            "AnnotationDbi", "org.Hs.eg.db"))
#   Large cohorts (e.g. BRCA) need several GB of RAM.
#
# USAGE
#   Run from the project root directory, after 00_download_TCGA_data.R:
#     Rscript "R scripts/01_run_DESeq2_analysis.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(TCGAbiolinks)
library(SummarizedExperiment)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(DESeq2)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

# TCGA cancer types
cancer_projects <- c(
  COAD = "TCGA-COAD",
  ESCA = "TCGA-ESCA",
  BLCA = "TCGA-BLCA",
  BRCA = "TCGA-BRCA",
  LUAD = "TCGA-LUAD",
  LUSC = "TCGA-LUSC",
  KIRC = "TCGA-KIRC",
  LIHC = "TCGA-LIHC",
  THCA = "TCGA-THCA",
  UCEC = "TCGA-UCEC",
  GBM  = "TCGA-GBM",
  STAD = "TCGA-STAD",
  PRAD = "TCGA-PRAD"
)

# Cancer types to analyse. Default: all 13.
selected_cancers <- names(cancer_projects)

# To analyse only one cancer type, use for example:
# selected_cancers <- c("PRAD")
# To analyse selected cancer types, use for example:
# selected_cancers <- c("COAD", "BRCA", "LIHC")

# Genes of interest
genes_of_interest <- c(
  "DROSHA", "DGCR8", "DICER1", "TARBP2",
  "XPO1", "XPO5",
  "AGO1", "AGO2", "AGO3", "AGO4",
  "TNRC6A", "PRKRA",
  "GEMIN4", "DDX5", "DDX17", "DDX20"
)

# Low-count filter: minimum total count of a gene across all samples
MIN_TOTAL_COUNT <- 10


# Paths
# -----------------------------------------------------------------------------

tcga_data_dir <- file.path(project_dir, "Data", "TCGA_raw_data")
results_dir   <- file.path(project_dir, "01_TCGA_expression", "results_by_cancer")
combined_dir  <- file.path(project_dir, "01_TCGA_expression", "combined_results")

dir.create(results_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)


# Checks
# -----------------------------------------------------------------------------

if (!dir.exists(tcga_data_dir)) {
  stop("The TCGA raw data directory does not exist:\n  ", tcga_data_dir,
       "\nRun 00_download_TCGA_data.R first.")
}

if (length(selected_cancers) == 0) {
  stop("No cancer type was selected. Please check selected_cancers.")
}

if (!all(selected_cancers %in% names(cancer_projects))) {
  stop("One or more selected cancer codes are not valid. ",
       "Use codes such as PRAD, COAD, BRCA.")
}


# Function: DESeq2 analysis for one cancer type
# -----------------------------------------------------------------------------
# Returns the number of tumor and normal samples used.

run_deseq2_for_cancer <- function(cancer_code, project_id, data_dir,
                                  output_dir, genes_of_interest) {
  
  message("\nStarting DESeq2 analysis for: ", project_id)
  
  cancer_output_dir <- file.path(output_dir, project_id)
  dir.create(cancer_output_dir, recursive = TRUE, showWarnings = FALSE)
  
  
  # Query and prepare the downloaded raw counts
  # ---------------------------------------------------------------------------
  
  query <- GDCquery(
    project = project_id,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    experimental.strategy = "RNA-Seq"
  )
  
  query_counts <- GDCprepare(query, directory = data_dir)
  
  raw_counts <- as.data.frame(SummarizedExperiment::assay(query_counts))
  
  
  # Convert Ensembl IDs to gene symbols
  # ---------------------------------------------------------------------------
  
  ens_clean <- sub("\\..*", "", rownames(raw_counts))
  
  gene_symbols <- mapIds(
    org.Hs.eg.db,
    keys = ens_clean,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  
  gene_symbols <- as.character(gene_symbols)
  
  # Keep genes with a valid symbol; for duplicated symbols keep the first ID
  keep_rows <- !is.na(gene_symbols) & gene_symbols != "" &
    !duplicated(gene_symbols)
  
  exp_matrix <- round(as.matrix(raw_counts[keep_rows, , drop = FALSE]))
  rownames(exp_matrix) <- gene_symbols[keep_rows]
  
  
  # Identify primary tumor (TP) and solid tissue normal (NT) samples
  # ---------------------------------------------------------------------------
  
  sample_barcodes <- getResults(query, cols = "cases")
  
  tumor_samples  <- intersect(TCGAquery_SampleTypes(sample_barcodes, "TP"),
                              colnames(exp_matrix))
  normal_samples <- intersect(TCGAquery_SampleTypes(sample_barcodes, "NT"),
                              colnames(exp_matrix))
  
  message("Primary tumor samples: ", length(tumor_samples))
  message("Normal samples       : ", length(normal_samples))
  
  if (length(tumor_samples) == 0 || length(normal_samples) == 0) {
    stop("Tumor or normal samples were not found for ", project_id)
  }
  
  
  # Build the DESeq2 dataset
  # ---------------------------------------------------------------------------
  
  count_matrix <- exp_matrix[, c(normal_samples, tumor_samples), drop = FALSE]
  
  coldata <- data.frame(
    group = factor(
      c(rep("Normal", length(normal_samples)),
        rep("Tumor",  length(tumor_samples))),
      levels = c("Normal", "Tumor")
    ),
    row.names = colnames(count_matrix)
  )
  
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ group
  )
  
  # Low-count filter
  dds <- dds[rowSums(counts(dds)) >= MIN_TOTAL_COUNT, ]
  
  
  # Normalization and differential expression
  # ---------------------------------------------------------------------------
  
  dds <- DESeq(dds)
  
  
  # Save normalized counts, log2(normalized count + 1)
  # ---------------------------------------------------------------------------
  
  normalized_counts <- log2(1 + counts(dds, normalized = TRUE))
  
  write.csv(
    data.frame(Gene = rownames(normalized_counts), normalized_counts,
               check.names = FALSE),
    file = file.path(cancer_output_dir,
                     paste0("NormalizedCount_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # Differential expression results
  # ---------------------------------------------------------------------------
  # p values and adjusted p values are calculated by DESeq2;
  # log2 fold changes are then shrunk for more stable estimates.
  
  res_raw <- results(dds, contrast = c("group", "Tumor", "Normal"))
  
  res_lfc <- as.data.frame(
    lfcShrink(
      dds,
      coef = "group_Tumor_vs_Normal",
      res = res_raw,
      type = "normal"
    )
  )
  
  res_lfc <- res_lfc[order(res_lfc$padj, na.last = TRUE), , drop = FALSE]
  
  write.csv(
    data.frame(Gene = rownames(res_lfc), res_lfc, check.names = FALSE),
    file = file.path(cancer_output_dir,
                     paste0("DESeq2_results_all_genes_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # Extract the 16 genes of interest
  # ---------------------------------------------------------------------------
  # The padj column is kept from the DESeq2 result across all genes;
  # it is NOT recalculated among the 16 selected genes.
  
  available_genes <- intersect(genes_of_interest, rownames(res_lfc))
  missing_genes   <- setdiff(genes_of_interest, rownames(res_lfc))
  
  if (length(missing_genes) > 0) {
    warning("Genes not found in ", project_id, ": ",
            paste(missing_genes, collapse = ", "))
  }
  
  selected <- res_lfc[available_genes, , drop = FALSE]
  
  write.csv(
    data.frame(Cancer = cancer_code, Gene = rownames(selected), selected,
               check.names = FALSE),
    file = file.path(cancer_output_dir,
                     paste0("DESeq2_results_selected_16_genes_",
                            cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  message("Finished DESeq2 analysis for: ", project_id)
  
  data.frame(
    Cancer   = cancer_code,
    n_tumor  = length(tumor_samples),
    n_normal = length(normal_samples)
  )
}


# Run the analysis
# -----------------------------------------------------------------------------

sample_sizes <- list()

for (cancer_code in selected_cancers) {
  
  sample_sizes[[cancer_code]] <- run_deseq2_for_cancer(
    cancer_code       = cancer_code,
    project_id        = cancer_projects[[cancer_code]],
    data_dir          = tcga_data_dir,
    output_dir        = results_dir,
    genes_of_interest = genes_of_interest
  )
}


# Save sample sizes and session information
# -----------------------------------------------------------------------------

sample_sizes <- do.call(rbind, sample_sizes)

write.csv(
  sample_sizes,
  file = file.path(combined_dir, "sample_sizes_by_cancer.csv"),
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(combined_dir, "sessionInfo_01_DESeq2.txt")
)

message("\nDone.")
print(sample_sizes, row.names = FALSE)
