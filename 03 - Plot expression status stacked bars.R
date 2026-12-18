# =============================================================================
# 03 - Stacked bar plots of the expression status (Up / Down / ns) of
#      16 miRNA biogenesis genes across 13 TCGA cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Classify each gene in each cancer type as significantly up, significantly
#   down or not significant, and count:
#     A) per cancer type: how many of the 16 genes are Up / Down / ns
#     B) per gene: in how many of the 13 cancer types it is Up / Down / ns
#
# CLASSIFICATION
#   Up   : padj < 0.05 and log2FC > 0
#   Down : padj < 0.05 and log2FC < 0
#   ns   : everything else, including padj = NA
#   No effect-size cut-off is applied here (LOG2FC_CUT = 0), so these counts
#   are the padj-only counts reported in the manuscript.
#
# INPUT   01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           DESeq2_results_selected_16_genes_<CODE>.csv
#         (produced by 01_run_DESeq2_analysis.R)
#
# OUTPUT  01_TCGA_expression/combined_results/
#           expression_status_16_genes_13_cancers.csv
#           stacked_bar_input_by_cancer.csv
#           stacked_bar_input_by_gene.csv
#         Figures/01_TCGA_expression/
#           stacked_bar_expression_status_by_cancer.{pdf,png,tiff}
#           stacked_bar_expression_status_by_gene.{pdf,png,tiff}
#
# REQUIREMENTS
#   R >= 4.0, dplyr, tidyr, ggplot2
#     install.packages(c("dplyr", "tidyr", "ggplot2"))
#
# USAGE
#   Run from the project root directory, after 01_run_DESeq2_analysis.R:
#     Rscript "R scripts/03_plot_expression_status_stacked_bars.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(ggplot2)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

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

# Genes of interest
genes_of_interest <- c(
  "DROSHA", "DGCR8", "DICER1", "TARBP2",
  "XPO1", "XPO5",
  "AGO1", "AGO2", "AGO3", "AGO4",
  "TNRC6A", "PRKRA",
  "GEMIN4", "DDX5", "DDX17", "DDX20"
)

# Classification thresholds
PADJ_CUT   <- 0.05
LOG2FC_CUT <- 0

status_levels <- c("Down", "Up", "ns")

condition_colors <- c(
  "Down" = "#20639B",
  "Up"   = "#ED553B",
  "ns"   = "#FDB93B"
)

# Figure size (inches) and resolution
FIG_WIDTH  <- 8
FIG_HEIGHT <- 5
FIG_DPI    <- 300


# Paths
# -----------------------------------------------------------------------------

results_dir  <- file.path(project_dir, "01_TCGA_expression", "results_by_cancer")
combined_dir <- file.path(project_dir, "01_TCGA_expression", "combined_results")
figures_dir  <- file.path(project_dir, "Figures", "01_TCGA_expression")

dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir,  recursive = TRUE, showWarnings = FALSE)


# Read the 16-gene DESeq2 results of all cancer types
# -----------------------------------------------------------------------------

all_selected_results <- list()

for (cancer_code in names(cancer_projects)) {
  
  input_file <- file.path(
    results_dir,
    cancer_projects[[cancer_code]],
    paste0("DESeq2_results_selected_16_genes_", cancer_code, ".csv")
  )
  
  if (!file.exists(input_file)) {
    stop("File not found:\n  ", input_file,
         "\nRun 01_run_DESeq2_analysis.R first.")
  }
  
  all_selected_results[[cancer_code]] <- read.csv(input_file,
                                                  stringsAsFactors = FALSE)
}

all_selected_results <- bind_rows(all_selected_results)


# Classify expression status
# -----------------------------------------------------------------------------

expression_status_data <- all_selected_results %>%
  mutate(
    Cancer = factor(Cancer, levels = names(cancer_projects)),
    Gene   = factor(Gene,   levels = genes_of_interest),
    Condition = case_when(
      !is.na(padj) & padj < PADJ_CUT & log2FoldChange >  LOG2FC_CUT ~ "Up",
      !is.na(padj) & padj < PADJ_CUT & log2FoldChange < -LOG2FC_CUT ~ "Down",
      TRUE                                                          ~ "ns"
    ),
    Condition = factor(Condition, levels = status_levels)
  )

write.csv(
  expression_status_data,
  file = file.path(combined_dir, "expression_status_16_genes_13_cancers.csv"),
  row.names = FALSE,
  quote = FALSE
)


# Count expression status per cancer type and per gene
# -----------------------------------------------------------------------------

stacked_cancers <- expression_status_data %>%
  count(Cancer, Condition, name = "Count", .drop = FALSE)

stacked_genes <- expression_status_data %>%
  count(Gene, Condition, name = "Count", .drop = FALSE)

write.csv(
  rename(stacked_cancers, Number_of_genes = Count),
  file = file.path(combined_dir, "stacked_bar_input_by_cancer.csv"),
  row.names = FALSE,
  quote = FALSE
)

write.csv(
  rename(stacked_genes, Number_of_cancer_types = Count),
  file = file.path(combined_dir, "stacked_bar_input_by_gene.csv"),
  row.names = FALSE,
  quote = FALSE
)

# Print the per-gene counts (the numbers quoted in the Results text)
cat("\n--- Number of cancer types per gene (out of 13) ---\n")
print(
  stacked_genes %>%
    pivot_wider(names_from = Condition, values_from = Count) %>%
    as.data.frame()
)


# Plot function
# -----------------------------------------------------------------------------

plot_stacked <- function(data, x_var, y_label) {
  
  ggplot(data, aes(x = {{ x_var }}, y = Count, fill = Condition)) +
    geom_col(position = "stack", color = "white", linewidth = 0.3) +
    geom_text(
      aes(label = ifelse(Count > 0, Count, "")),
      position = position_stack(vjust = 0.5),
      size = 4.5,
      color = "black"
    ) +
    scale_fill_manual(values = condition_colors) +
    theme_bw() +
    theme(
      axis.text.x  = element_text(size = 12, angle = 45, hjust = 1,
                                  colour = "black", face = "bold"),
      axis.text.y  = element_text(size = 12, colour = "black", face = "bold"),
      axis.title.y = element_text(size = 14, colour = "black", face = "bold"),
      axis.title.x = element_blank(),
      legend.title = element_text(size = 12, face = "bold"),
      legend.text  = element_text(size = 11)
    ) +
    labs(y = y_label, fill = "Expression status")
}

save_all_formats <- function(plot_object, file_stem) {
  ggsave(paste0(file_stem, ".pdf"), plot_object,
         width = FIG_WIDTH, height = FIG_HEIGHT)
  ggsave(paste0(file_stem, ".png"), plot_object,
         width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIG_DPI)
  ggsave(paste0(file_stem, ".tiff"), plot_object,
         width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIG_DPI,
         compression = "lzw")
}


# Plot A: per cancer type
# -----------------------------------------------------------------------------

plot_cancer_wise <- plot_stacked(stacked_cancers, Cancer, "Number of genes")

save_all_formats(plot_cancer_wise,
                 file.path(figures_dir, "stacked_bar_expression_status_by_cancer"))


# Plot B: per gene
# -----------------------------------------------------------------------------

plot_gene_wise <- plot_stacked(stacked_genes, Gene, "Number of cancer types")

save_all_formats(plot_gene_wise,
                 file.path(figures_dir, "stacked_bar_expression_status_by_gene"))

message("\nDone.")
message("Figures: ", figures_dir)
