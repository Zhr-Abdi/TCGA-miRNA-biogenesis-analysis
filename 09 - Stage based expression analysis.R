# =============================================================================
# 09 - Stage-dependent expression of miRNA biogenesis genes
#      (Supplementary Fig. 4 and Supplementary Table)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   For each cancer type, compare the expression of the 16 pathway genes in
#   primary tumors across clinical stages I-IV (one-way ANOVA), and plot the
#   six major components.
#
# STAGE
#   Taken from the TCGA BCR Biotab clinical patient table. For each cancer
#   type the stage column with the most valid Stage I-IV values is used; the
#   column chosen is recorded in stage_analysis_log.csv. Sub-stages are
#   merged (e.g. IIA, IIB -> II). Cancer types without stage I-IV data
#   (e.g. GBM, PRAD) are skipped and reported in the log.
#
# STATISTICS
#   One-way ANOVA of log2(normalized count + 1) across stages, per cancer
#   type and gene. p values are BH-adjusted across all tests (16 genes x all
#   cancer types with stage data). Asterisks in the figure use the adjusted
#   p value: * padj < 0.05, ** < 0.01, *** < 0.001.
#
# INPUT   01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           NormalizedCount_<CODE>.csv   (01_run_DESeq2_analysis.R)
#         TCGA clinical data, downloaded from the GDC by this script
#
# OUTPUT  Data/GDCdata_clinical/          raw clinical files
#         01_TCGA_expression/combined_results/
#           stage_expression_all_cancers.csv
#           stage_analysis_log.csv
#           stage_patient_counts_all_cancers.csv
#           Supplementary_Table_stage_ANOVA.csv
#         Figures/01_TCGA_expression/
#           SupplFig4_stage_expression.{png,tiff,pdf}
#
# REQUIREMENTS
#   R >= 4.0, TCGAbiolinks (Bioconductor), dplyr (>= 1.1), tidyr, ggplot2
#   Internet connection for the clinical download.
#
# USAGE
#   Run from the project root directory, after 01_run_DESeq2_analysis.R:
#     Rscript "R scripts/09_stage_based_expression_analysis.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

cancers <- c("COAD", "ESCA", "BLCA", "BRCA", "LUAD", "LUSC", "KIRC",
             "LIHC", "THCA", "UCEC", "GBM", "STAD", "PRAD")

selected_genes <- c("DROSHA", "DGCR8", "DICER1", "TARBP2", "XPO1", "XPO5",
                    "AGO1", "AGO2", "AGO3", "AGO4", "TNRC6A", "PRKRA",
                    "GEMIN4", "DDX5", "DDX17", "DDX20")

# The six major components shown in the figure (the table keeps all 16)
plot_genes <- c("AGO2", "DICER1", "DROSHA", "TARBP2", "XPO1", "XPO5")

stage_levels <- c("I", "II", "III", "IV")

PADJ_CUT <- 0.05


# Paths
# -----------------------------------------------------------------------------

results_dir  <- file.path(project_dir, "01_TCGA_expression", "results_by_cancer")
table_dir    <- file.path(project_dir, "01_TCGA_expression", "combined_results")
figure_dir   <- file.path(project_dir, "Figures", "01_TCGA_expression")
clinical_dir <- file.path(project_dir, "Data", "GDCdata_clinical")

dir.create(table_dir,    recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(clinical_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(results_dir)) {
  stop("Folder not found:\n  ", results_dir,
       "\nRun 01_run_DESeq2_analysis.R first.")
}


# Helpers
# -----------------------------------------------------------------------------

# Map raw stage labels to I-IV (e.g. "Stage IIIB" -> "III"); others -> NA
clean_clinical_stage <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\[|\\]", "", x)
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- sub("^STAGE ", "", x)
  case_when(
    grepl("^IV[A-C0-9]*$",  x) ~ "IV",
    grepl("^III[A-C0-9]*$", x) ~ "III",
    grepl("^II[A-C0-9]*$",  x) ~ "II",
    grepl("^I[A-C0-9]*$",   x) ~ "I",
    TRUE                       ~ NA_character_
  )
}

p_to_star <- function(p) {
  case_when(
    is.na(p)   ~ "",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ ""
  )
}

# Stage column with the most valid Stage I-IV values
choose_stage_column <- function(clinical_patient) {
  candidates <- grep("stage", colnames(clinical_patient),
                     value = TRUE, ignore.case = TRUE)
  if (length(candidates) == 0) return(NULL)
  n_valid <- sapply(candidates, function(col) {
    sum(!is.na(clean_clinical_stage(clinical_patient[[col]])))
  })
  if (max(n_valid) == 0) return(NULL)
  names(which.max(n_valid))
}


# Clinical stage table for one cancer type
# -----------------------------------------------------------------------------

get_clinical_stage_table <- function(cancer) {
  
  message("\nClinical data: ", cancer)
  
  clinical_patient <- tryCatch({
    query <- GDCquery(
      project = paste0("TCGA-", cancer),
      data.category = "Clinical",
      data.type = "Clinical Supplement",
      data.format = "BCR Biotab"
    )
    GDCdownload(query, method = "api", directory = clinical_dir)
    clinical_all <- GDCprepare(query, directory = clinical_dir)
    clinical_all[[grep("clinical_patient", names(clinical_all),
                       value = TRUE)[1]]]
  }, error = function(e) {
    message("  Clinical data not available: ", conditionMessage(e))
    NULL
  })
  
  if (is.null(clinical_patient)) return(NULL)
  
  stage_col <- choose_stage_column(clinical_patient)
  
  if (is.null(stage_col)) {
    message("  No Stage I-IV values found for ", cancer)
    return(NULL)
  }
  
  message("  Stage column used: ", stage_col)
  
  clinical_patient %>%
    filter(grepl("^TCGA-", bcr_patient_barcode)) %>%
    transmute(
      Cancer              = cancer,
      bcr_patient_barcode = toupper(bcr_patient_barcode),
      stage_source_column = stage_col,
      stage               = clean_clinical_stage(.data[[stage_col]])
    ) %>%
    filter(!is.na(stage)) %>%
    distinct(bcr_patient_barcode, .keep_all = TRUE)
}


# Tumor expression of the 16 genes, merged with stage
# -----------------------------------------------------------------------------
# Primary tumors only (barcode positions 14-15 = "01"); several aliquots of
# one patient are averaged.

get_stage_expression <- function(cancer, clinical_stage_table) {
  
  normalized_file <- file.path(results_dir, paste0("TCGA-", cancer),
                               paste0("NormalizedCount_", cancer, ".csv"))
  
  if (!file.exists(normalized_file)) {
    message("  Normalized count file not found: ", normalized_file)
    return(NULL)
  }
  
  read.csv(normalized_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
    filter(Gene %in% selected_genes) %>%
    pivot_longer(-Gene, names_to = "Sample", values_to = "NormalizedCount") %>%
    filter(substr(Sample, 14, 15) == "01") %>%
    mutate(bcr_patient_barcode = substr(Sample, 1, 12)) %>%
    inner_join(clinical_stage_table, by = "bcr_patient_barcode") %>%
    group_by(Cancer, bcr_patient_barcode, Gene, stage, stage_source_column) %>%
    summarise(NormalizedCount = mean(NormalizedCount, na.rm = TRUE),
              .groups = "drop")
}


# Run all cancer types
# -----------------------------------------------------------------------------

all_stage_expression <- list()
analysis_log <- list()

for (cancer in cancers) {
  
  clinical_stage_table <- get_clinical_stage_table(cancer)
  
  stage_expression <- if (is.null(clinical_stage_table)) NULL else
    get_stage_expression(cancer, clinical_stage_table)
  
  included <- !is.null(stage_expression) && nrow(stage_expression) > 0
  
  if (included) all_stage_expression[[cancer]] <- stage_expression
  
  analysis_log[[cancer]] <- data.frame(
    Cancer = cancer,
    Status = if (included) "Included" else "Skipped: no stage I-IV data",
    Stage_source_column = if (is.null(clinical_stage_table)) NA else
      clinical_stage_table$stage_source_column[1],
    Matched_patients = if (included)
      n_distinct(stage_expression$bcr_patient_barcode) else 0
  )
}

stage_expression_all <- bind_rows(all_stage_expression) %>%
  mutate(
    Cancer = factor(Cancer, levels = cancers),
    Gene   = factor(Gene,   levels = selected_genes),
    stage  = factor(stage,  levels = stage_levels)
  ) %>%
  arrange(Cancer, Gene, stage, bcr_patient_barcode)

stage_analysis_log <- bind_rows(analysis_log)

if (nrow(stage_expression_all) == 0) {
  stop("No stage-expression data were generated.")
}

write.csv(stage_expression_all,
          file.path(table_dir, "stage_expression_all_cancers.csv"),
          row.names = FALSE, quote = FALSE)

write.csv(stage_analysis_log,
          file.path(table_dir, "stage_analysis_log.csv"),
          row.names = FALSE, quote = FALSE)

cat("\nStage analysis log:\n")
print(stage_analysis_log, row.names = FALSE)


# Patients per cancer type and stage
# -----------------------------------------------------------------------------

stage_patient_counts <- stage_expression_all %>%
  distinct(Cancer, bcr_patient_barcode, stage) %>%
  count(Cancer, stage, name = "n_patients", .drop = FALSE) %>%
  filter(Cancer %in% names(all_stage_expression))

write.csv(stage_patient_counts,
          file.path(table_dir, "stage_patient_counts_all_cancers.csv"),
          row.names = FALSE, quote = FALSE)


# One-way ANOVA per cancer type and gene
# -----------------------------------------------------------------------------

anova_p <- function(df) {
  df <- filter(df, !is.na(NormalizedCount), !is.na(stage))
  if (n_distinct(df$stage) < 2) return(NA_real_)
  tryCatch(summary(aov(NormalizedCount ~ stage, data = df))[[1]][["Pr(>F)"]][1],
           error = function(e) NA_real_)
}

anova_results <- stage_expression_all %>%
  group_by(Cancer, Gene) %>%
  summarise(
    n_patients = n_distinct(bcr_patient_barcode),
    n_stages   = n_distinct(stage),
    p_value    = anova_p(pick(NormalizedCount, stage)),
    .groups    = "drop"
  ) %>%
  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    p_signif = p_to_star(p_adj_BH)
  )

write.csv(anova_results,
          file.path(table_dir, "Supplementary_Table_stage_ANOVA.csv"),
          row.names = FALSE, quote = FALSE)

# Numbers quoted in the Results text
sig_major <- anova_results %>%
  filter(Gene %in% plot_genes, !is.na(p_adj_BH), p_adj_BH < PADJ_CUT)

cat("\n=== Stage-dependent changes among the six major components ===\n")
cat("Cancer types with stage data       :",
    n_distinct(anova_results$Cancer), "\n")
cat("Cancer types with >= 1 change      :",
    n_distinct(sig_major$Cancer), "\n")
print(sig_major %>% group_by(Cancer) %>%
        summarise(Genes = paste(Gene, collapse = ", "), .groups = "drop") %>%
        as.data.frame(), row.names = FALSE)


# Figure: six major components by stage, one panel per cancer type
# -----------------------------------------------------------------------------

plot_data <- stage_expression_all %>%
  filter(Gene %in% plot_genes) %>%
  mutate(Gene = factor(as.character(Gene), levels = plot_genes),
         Cancer = droplevels(Cancer))

anova_labels <- anova_results %>%
  filter(Gene %in% plot_genes, p_signif != "") %>%
  left_join(plot_data %>% group_by(Cancer, Gene) %>%
              summarise(y_pos = max(NormalizedCount, na.rm = TRUE) + 0.35,
                        .groups = "drop"),
            by = c("Cancer", "Gene")) %>%
  mutate(Gene = factor(as.character(Gene), levels = plot_genes),
         Cancer = factor(as.character(Cancer), levels = levels(plot_data$Cancer)))

p <- ggplot(plot_data, aes(x = Gene, y = NormalizedCount, fill = stage)) +
  geom_boxplot(outlier.size = 0.35, linewidth = 0.25) +
  geom_text(data = anova_labels, aes(x = Gene, y = y_pos, label = p_signif),
            inherit.aes = FALSE, size = 3.5, fontface = "bold") +
  facet_wrap(~ Cancer, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c("I" = "#20639B", "II" = "#ED553B",
                               "III" = "#F6D55C", "IV" = "#3CAEA3"),
                    drop = FALSE) +
  labs(y = "log2 normalized count", fill = "Stage") +
  theme_bw() +
  theme(
    strip.text       = element_text(size = 16, face = "bold", colour = "black"),
    axis.text.x      = element_text(size = 10, angle = 45, hjust = 1,
                                    colour = "black", face = "bold"),
    axis.text.y      = element_text(size = 9, colour = "black"),
    axis.title.y     = element_text(size = 16, colour = "black", face = "bold"),
    axis.title.x     = element_blank(),
    panel.border     = element_rect(color = "black", linewidth = 0.8),
    panel.grid.minor = element_blank(),
    legend.title     = element_text(size = 16, face = "bold"),
    legend.text      = element_text(size = 14, face = "bold")
  )

file_stem <- file.path(figure_dir, "SupplFig4_stage_expression")

ggsave(paste0(file_stem, ".png"), p, width = 12, height = 15, dpi = 600)
ggsave(paste0(file_stem, ".pdf"), p, width = 12, height = 15)
ggsave(paste0(file_stem, ".tiff"), p, width = 12, height = 15, dpi = 600,
       compression = "lzw")

message("\nDone.")