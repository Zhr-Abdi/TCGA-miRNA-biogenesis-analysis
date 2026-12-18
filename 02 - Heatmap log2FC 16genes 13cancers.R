# =============================================================================
# 02 - Clustered heatmap of log2 fold changes of 16 miRNA biogenesis genes
#      across 13 TCGA cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Combine the DESeq2 results of the 16 pathway genes from all cancer types
#   and draw a clustered heatmap of their log2 fold changes (tumor vs normal).
#   Colours show log2FC only; significance is not shown in this figure.
#
# INPUT   01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           DESeq2_results_selected_16_genes_<CODE>.csv
#         (produced by 01_run_DESeq2_analysis.R)
#
# OUTPUT  01_TCGA_expression/combined_results/
#           combined_DESeq2_results_selected_16_genes_all_cancers.csv
#           log2FC_matrix_16_genes_13_cancers.csv
#           heatmap_cluster_order.csv   gene and cancer order after clustering
#         Figures/01_TCGA_expression/
#           clustered_heatmap_log2FC_16_genes_13_cancers.{pdf,png,tiff}
#
# METHOD NOTES
#   Rows and columns are clustered with Euclidean distance and complete
#   linkage. The colour scale is symmetric around zero.
#
# REQUIREMENTS
#   R >= 4.0, dplyr, tidyr, tibble, pheatmap
#     install.packages(c("dplyr", "tidyr", "tibble", "pheatmap"))
#
# USAGE
#   Run from the project root directory, after 01_run_DESeq2_analysis.R:
#     Rscript "R scripts/02_heatmap_log2FC_16genes_13cancers.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)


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

# Clustering
CLUSTER_DISTANCE <- "euclidean"
CLUSTER_METHOD   <- "complete"

# Figure size (inches) and resolution
FIG_WIDTH  <- 10
FIG_HEIGHT <- 7
FIG_DPI    <- 300

# Colours: blue (down) - yellow (no change) - red (up)
heatmap_palette <- c("#258ADD", "#F7CB79", "#F80E54")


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

write.csv(
  all_selected_results,
  file = file.path(combined_dir,
                   "combined_DESeq2_results_selected_16_genes_all_cancers.csv"),
  row.names = FALSE,
  quote = FALSE
)


# log2FC matrix: rows = genes, columns = cancer types
# -----------------------------------------------------------------------------

heatmap_matrix <- all_selected_results %>%
  select(Cancer, Gene, log2FoldChange) %>%
  mutate(
    Gene   = factor(Gene,   levels = genes_of_interest),
    Cancer = factor(Cancer, levels = names(cancer_projects))
  ) %>%
  arrange(Gene, Cancer) %>%
  pivot_wider(names_from = Cancer, values_from = log2FoldChange) %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# Clustering cannot handle missing values
if (anyNA(heatmap_matrix)) {
  missing <- which(is.na(heatmap_matrix), arr.ind = TRUE)
  stop("Missing log2FC values for: ",
       paste(rownames(heatmap_matrix)[missing[, 1]],
             colnames(heatmap_matrix)[missing[, 2]],
             sep = " in ", collapse = "; "))
}

write.csv(
  data.frame(Gene = rownames(heatmap_matrix), heatmap_matrix,
             check.names = FALSE),
  file = file.path(combined_dir, "log2FC_matrix_16_genes_13_cancers.csv"),
  row.names = FALSE,
  quote = FALSE
)


# Colour scale, symmetric around zero
# -----------------------------------------------------------------------------

max_abs_log2fc <- max(abs(heatmap_matrix))

heatmap_breaks <- seq(-max_abs_log2fc, max_abs_log2fc, length.out = 101)
heatmap_colors <- colorRampPalette(heatmap_palette)(100)


# Draw the clustered heatmap
# -----------------------------------------------------------------------------

heatmap_plot <- pheatmap(
  heatmap_matrix,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize = 12,
  angle_col = 45,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = CLUSTER_DISTANCE,
  clustering_distance_cols = CLUSTER_DISTANCE,
  clustering_method = CLUSTER_METHOD,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  border_color = "grey70",
  main = "log2FC",
  silent = TRUE
)


# Save the gene and cancer order after clustering
# -----------------------------------------------------------------------------
# Use this table when describing the clusters in the Results text.

gene_order   <- heatmap_plot$tree_row$labels[heatmap_plot$tree_row$order]
cancer_order <- heatmap_plot$tree_col$labels[heatmap_plot$tree_col$order]

write.csv(
  data.frame(
    Position = seq_len(max(length(gene_order), length(cancer_order))),
    Gene     = c(gene_order,
                 rep(NA, max(0, length(cancer_order) - length(gene_order)))),
    Cancer   = c(cancer_order,
                 rep(NA, max(0, length(gene_order) - length(cancer_order))))
  ),
  file = file.path(combined_dir, "heatmap_cluster_order.csv"),
  row.names = FALSE,
  na = ""
)


# Save the figure as PDF, PNG and TIFF
# -----------------------------------------------------------------------------

file_stem <- file.path(figures_dir, "clustered_heatmap_log2FC_16_genes_13_cancers")

save_heatmap <- function(device_call) {
  device_call
  grid::grid.newpage()
  grid::grid.draw(heatmap_plot$gtable)
  invisible(dev.off())
}

save_heatmap(pdf(paste0(file_stem, ".pdf"),
                 width = FIG_WIDTH, height = FIG_HEIGHT))

save_heatmap(png(paste0(file_stem, ".png"),
                 width = FIG_WIDTH, height = FIG_HEIGHT,
                 units = "in", res = FIG_DPI))

save_heatmap(tiff(paste0(file_stem, ".tiff"),
                  width = FIG_WIDTH, height = FIG_HEIGHT,
                  units = "in", res = FIG_DPI, compression = "lzw"))

message("\nDone.")
message("Cancer order after clustering: ", paste(cancer_order, collapse = ", "))
message("Figure: ", file_stem, ".{pdf,png,tiff}")