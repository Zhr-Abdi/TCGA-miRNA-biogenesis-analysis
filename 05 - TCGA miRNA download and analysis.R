# =============================================================================
# 05 - Differential expression of mature miRNAs (tumor vs normal)
#      in 13 TCGA cancer types with DESeq2
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   For each cancer type:
#     1) download the miRNA-seq isoform quantification files from the GDC
#     2) sum the isoform read counts of each mature miRNA (MIMAT accession)
#     3) compare primary tumors (01) with solid tissue normals (11) using
#        DESeq2, design ~ Sample_Type. Tumor and normal samples are treated
#        as two independent groups; the analysis is NOT paired.
#   Then combine all cancer types into one table used by 06b (volcano plots)
#   and by the DICER1 analysis, and write Supplementary Table 1.
#
# INPUT   None for the download. For Supplementary Table 1, optionally:
#           01_TCGA_expression/combined_results/mRNA_sample_sizes_by_cancer.csv
#           (from 01_run_DESeq2_analysis.R)
#
# OUTPUT  Data/TCGA_miR_raw_data/            raw GDC files
#         02_TCGA_miRNA/results_by_cancer/TCGA-<CODE>/
#           miRNA_raw_counts_<CODE>.csv          mature miRNA x sample
#           miRNA_NormalizedCount_<CODE>.csv     log2(normalized count + 1)
#           miRNA_DESeq2_results_<CODE>.csv      all tested miRNAs
#           miRNA_sample_sizes_<CODE>.csv        tumor / normal n
#         02_TCGA_miRNA/combined_results/
#           miRNA_DE_calls_all_cancers.csv       input of 06b
#           miRNA_sample_sizes_by_cancer.csv
#           Supplementary_Table1_sample_sizes.csv
#           sessionInfo_05_miRNA.txt
#
# METHOD NOTES (report these in the Methods section)
#   - Only reads assigned to mature miRNAs ("mature,MIMAT...") are used;
#     isoform counts are summed per MIMAT accession.
#   - miRNAs with a total count < 10 across all samples are removed.
#   - p values and BH-adjusted p values come from DESeq2 (Wald test);
#     log2 fold changes are shrunk with lfcShrink(type = "normal"),
#     as for the gene-level analysis (01).
#   - MIMAT accessions are converted to miRNA names with miRBaseConverter
#     (miRBase version set in MIRBASE_VERSION).
#
# REQUIREMENTS
#   R >= 4.0
#     install.packages("BiocManager")
#     BiocManager::install(c("TCGAbiolinks", "DESeq2", "miRBaseConverter"))
#     install.packages(c("dplyr", "tidyr", "readr"))
#   Internet connection for the download.
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/05_TCGA_miRNA_download_and_analysis.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(TCGAbiolinks)
library(DESeq2)
library(miRBaseConverter)
library(dplyr)
library(tidyr)
library(readr)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

# TRUE : download (or complete) the GDC files before analysis
# FALSE: use the files already present in Data/TCGA_miR_raw_data
DOWNLOAD_DATA <- TRUE

# Number of files requested from the GDC at a time
FILES_PER_CHUNK <- 10

# Low-count filter: minimum total count of a miRNA across all samples
MIN_TOTAL_COUNT <- 10

# Minimum number of tumor and of normal samples needed to run DESeq2
MIN_SAMPLES_PER_GROUP <- 2

# miRBase version used to convert MIMAT accessions to miRNA names
MIRBASE_VERSION <- "v21"

# TCGA cancer types, in the order used throughout the manuscript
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

# Full cancer type names (TCGA study names), for Supplementary Table 1
cancer_names <- c(
  COAD = "Colon adenocarcinoma",
  ESCA = "Esophageal carcinoma",
  BLCA = "Bladder urothelial carcinoma",
  BRCA = "Breast invasive carcinoma",
  LUAD = "Lung adenocarcinoma",
  LUSC = "Lung squamous cell carcinoma",
  KIRC = "Kidney renal clear cell carcinoma",
  LIHC = "Liver hepatocellular carcinoma",
  THCA = "Thyroid carcinoma",
  UCEC = "Uterine corpus endometrial carcinoma",
  GBM  = "Glioblastoma multiforme",
  STAD = "Stomach adenocarcinoma",
  PRAD = "Prostate adenocarcinoma"
)

# Cancer types to analyse. Default: all 13.
# To re-run one cancer type only, use for example:
#   selected_cancers <- c("PRAD")
# The combined table is still rebuilt from all 13 per-cancer result files.
selected_cancers <- names(cancer_projects)


# Paths
# -----------------------------------------------------------------------------

raw_data_dir <- file.path(project_dir, "Data", "TCGA_miR_raw_data")
results_dir  <- file.path(project_dir, "02_TCGA_miRNA", "results_by_cancer")
combined_dir <- file.path(project_dir, "02_TCGA_miRNA", "combined_results")

mrna_sizes_file <- file.path(project_dir, "01_TCGA_expression",
                             "combined_results",
                             "mRNA_sample_sizes_by_cancer.csv")

dir.create(raw_data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

if (!all(selected_cancers %in% names(cancer_projects))) {
  stop("One or more selected cancer codes are not valid.")
}


# Function: download and build the mature miRNA count matrix of one cancer
# -----------------------------------------------------------------------------
# TCGAbiolinks creates the project folder (e.g. TCGA-COAD) inside
# raw_data_dir, so GDCdownload() and GDCprepare() both receive raw_data_dir.

build_mature_mirna_counts <- function(project_id) {
  
  query <- GDCquery(
    project = project_id,
    data.category = "Transcriptome Profiling",
    data.type = "Isoform Expression Quantification",
    workflow.type = "BCGSC miRNA Profiling",
    experimental.strategy = "miRNA-Seq",
    sample.type = c("Primary Tumor", "Solid Tissue Normal")
  )
  
  if (DOWNLOAD_DATA) {
    GDCdownload(query, method = "api", directory = raw_data_dir,
                files.per.chunk = FILES_PER_CHUNK)
  }
  
  isoform_data <- as.data.frame(GDCprepare(query, directory = raw_data_dir))
  
  required_columns <- c("barcode", "miRNA_region", "read_count")
  missing_columns  <- setdiff(required_columns, names(isoform_data))
  
  if (length(missing_columns) > 0) {
    stop("Required columns missing for ", project_id, ": ",
         paste(missing_columns, collapse = ", "))
  }
  
  # Keep mature miRNA isoforms and sum their counts per MIMAT accession
  mature_counts <- isoform_data %>%
    filter(grepl("^mature,", miRNA_region), !is.na(barcode)) %>%
    transmute(
      MIMAT_ID   = sub("^mature,", "", miRNA_region),
      Barcode    = barcode,
      Read_Count = as.numeric(read_count)
    ) %>%
    filter(MIMAT_ID != "") %>%
    group_by(MIMAT_ID, Barcode) %>%
    summarise(Read_Count = sum(Read_Count, na.rm = TRUE), .groups = "drop")
  
  count_table <- mature_counts %>%
    pivot_wider(names_from = Barcode, values_from = Read_Count,
                values_fill = 0)
  
  count_matrix <- as.matrix(count_table[, -1, drop = FALSE])
  rownames(count_matrix) <- count_table$MIMAT_ID
  
  # DESeq2 requires non-negative integer counts
  round(count_matrix)
}


# Function: DESeq2 analysis of one cancer type
# -----------------------------------------------------------------------------

run_mirna_deseq2 <- function(cancer_code, project_id) {
  
  message("\nProcessing ", cancer_code, " (", project_id, ") ...")
  
  cancer_output_dir <- file.path(results_dir, project_id)
  dir.create(cancer_output_dir, recursive = TRUE, showWarnings = FALSE)
  
  count_matrix <- build_mature_mirna_counts(project_id)
  
  
  # Sample type from the barcode: 01 = primary tumor, 11 = solid tissue normal
  # ---------------------------------------------------------------------------
  
  sample_type_code <- substr(colnames(count_matrix), 14, 15)
  
  sample_metadata <- data.frame(
    Barcode = colnames(count_matrix),
    Sample_Type = case_when(
      sample_type_code == "01" ~ "Tumor",
      sample_type_code == "11" ~ "Normal",
      TRUE                     ~ NA_character_
    )
  ) %>%
    filter(!is.na(Sample_Type)) %>%
    mutate(Sample_Type = factor(Sample_Type, levels = c("Normal", "Tumor")))
  
  rownames(sample_metadata) <- sample_metadata$Barcode
  count_matrix <- count_matrix[, sample_metadata$Barcode, drop = FALSE]
  
  n_tumor  <- sum(sample_metadata$Sample_Type == "Tumor")
  n_normal <- sum(sample_metadata$Sample_Type == "Normal")
  
  message("Primary tumor samples: ", n_tumor)
  message("Normal samples       : ", n_normal)
  
  if (n_tumor < MIN_SAMPLES_PER_GROUP || n_normal < MIN_SAMPLES_PER_GROUP) {
    stop(cancer_code, " has fewer than ", MIN_SAMPLES_PER_GROUP,
         " tumor or normal samples.")
  }
  
  write.csv(
    data.frame(MIMAT_ID = rownames(count_matrix), count_matrix,
               check.names = FALSE),
    file = file.path(cancer_output_dir,
                     paste0("miRNA_raw_counts_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # DESeq2
  # ---------------------------------------------------------------------------
  
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = sample_metadata,
    design = ~ Sample_Type
  )
  
  dds <- dds[rowSums(counts(dds)) >= MIN_TOTAL_COUNT, ]
  
  dds <- DESeq(dds)
  
  # log2(normalized count + 1), used for the sample-level DICER1 analysis
  normalized_counts <- log2(1 + counts(dds, normalized = TRUE))
  
  write.csv(
    data.frame(MIMAT_ID = rownames(normalized_counts), normalized_counts,
               check.names = FALSE),
    file = file.path(cancer_output_dir,
                     paste0("miRNA_NormalizedCount_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  res_raw <- results(dds, contrast = c("Sample_Type", "Tumor", "Normal"))
  
  res_lfc <- as.data.frame(
    lfcShrink(
      dds,
      coef = "Sample_Type_Tumor_vs_Normal",
      res = res_raw,
      type = "normal"
    )
  )
  
  de_results <- data.frame(
    Cancer   = cancer_code,
    MIMAT_ID = rownames(res_lfc),
    baseMean = res_lfc$baseMean,
    log2FC   = res_lfc$log2FoldChange,
    lfcSE    = res_lfc$lfcSE,
    pvalue   = res_lfc$pvalue,
    padj     = res_lfc$padj
  )
  
  write.csv(
    de_results,
    file = file.path(cancer_output_dir,
                     paste0("miRNA_DESeq2_results_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  write.csv(
    data.frame(Cancer = cancer_code,
               miRNA_Tumor = n_tumor,
               miRNA_Normal = n_normal),
    file = file.path(cancer_output_dir,
                     paste0("miRNA_sample_sizes_", cancer_code, ".csv")),
    quote = FALSE,
    row.names = FALSE
  )
  
  message("Finished ", cancer_code)
}


# Run the selected cancer types
# -----------------------------------------------------------------------------

for (code in selected_cancers) {
  run_mirna_deseq2(code, cancer_projects[[code]])
}


# Combine the per-cancer results of ALL 13 cancer types found on disk
# -----------------------------------------------------------------------------
# The combined files are always rebuilt from the per-cancer files, so one
# cancer type can be re-run alone without losing the others.

read_per_cancer <- function(prefix) {
  files <- file.path(results_dir, cancer_projects,
                     paste0(prefix, names(cancer_projects), ".csv"))
  found <- file.exists(files)
  if (!all(found)) {
    warning("Not yet analysed: ",
            paste(names(cancer_projects)[!found], collapse = ", "))
  }
  bind_rows(lapply(files[found], read_csv, show_col_types = FALSE))
}

all_de    <- read_per_cancer("miRNA_DESeq2_results_")
mir_sizes <- read_per_cancer("miRNA_sample_sizes_")


# Convert MIMAT accessions to miRNA names
# -----------------------------------------------------------------------------

mimat_ids <- unique(all_de$MIMAT_ID)

name_map <- miRNA_AccessionToName(mimat_ids, targetVersion = MIRBASE_VERSION)
name_map <- setNames(name_map$TargetName, name_map$Accession)

all_de <- all_de %>%
  mutate(
    miRNA_name = unname(name_map[MIMAT_ID]),
    # 06b uses the "miRNA" column; fall back to the accession if no name
    miRNA = ifelse(is.na(miRNA_name), MIMAT_ID, miRNA_name)
  ) %>%
  select(Cancer, miRNA, MIMAT_ID, baseMean, log2FC, lfcSE, pvalue, padj)

n_unnamed <- sum(all_de$miRNA == all_de$MIMAT_ID)
if (n_unnamed > 0) {
  warning(n_unnamed, " rows have no miRNA name in miRBase ", MIRBASE_VERSION,
          "; their MIMAT accession is used instead.")
}

write_csv(all_de, file.path(combined_dir, "miRNA_DE_calls_all_cancers.csv"))


# Sample sizes and Supplementary Table 1
# -----------------------------------------------------------------------------

write_csv(mir_sizes, file.path(combined_dir, "miRNA_sample_sizes_by_cancer.csv"))

supp_table <- data.frame(
  Cancer_type  = unname(cancer_names[mir_sizes$Cancer]),
  Abbreviation = mir_sizes$Cancer,
  TCGA_project = unname(cancer_projects[mir_sizes$Cancer])
)

if (file.exists(mrna_sizes_file)) {
  mrna_sizes <- read_csv(mrna_sizes_file, show_col_types = FALSE) %>%
    select(Abbreviation, mRNA_Tumor = Tumor, mRNA_Normal = Normal)
  supp_table <- left_join(supp_table, mrna_sizes, by = "Abbreviation")
} else {
  warning("mRNA sample sizes not found (run 01 first); ",
          "Supplementary Table 1 will contain miRNA columns only.")
}

supp_table <- supp_table %>%
  left_join(rename(mir_sizes, Abbreviation = Cancer), by = "Abbreviation") %>%
  arrange(Cancer_type)

write_csv(supp_table,
          file.path(combined_dir, "Supplementary_Table1_sample_sizes.csv"))

writeLines(capture.output(sessionInfo()),
           file.path(combined_dir, "sessionInfo_05_miRNA.txt"))

message("\nDone.")
print(as.data.frame(supp_table), row.names = FALSE)