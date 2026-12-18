# =============================================================================
# 04 - Faceted bar plots of log2 fold changes of 16 miRNA biogenesis genes
#      across 13 TCGA cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Show the log2 fold change (tumor vs normal) of every gene in every
#   cancer type in two layouts:
#     1) one panel per cancer type (x = genes)
#     2) one panel per gene        (x = cancer types)
#   and count, for each gene, the cancer types in which it is up- or
#   downregulated.
#
# HOW TO READ THE FIGURE
#   Asterisks : BH-adjusted p value from DESeq2
#               *** padj < 0.001   ** padj < 0.01   * padj < 0.05
#   Dashed lines at log2FC = +/-0.7 (effect-size cut-off)
#   Bars at full opacity : padj < 0.05 AND |log2FC| > 0.7
#   Semi-transparent bars: all others (not significant, or significant but
#                          |log2FC| <= 0.7)
#
# INPUT   01_TCGA_expression/results_by_cancer/TCGA-<CODE>/
#           DESeq2_results_selected_16_genes_<CODE>.csv
#         (produced by 01_run_DESeq2_analysis.R)
#
# OUTPUT  01_TCGA_expression/combined_results/
#           faceted_barplot_input_log2FC_padj.csv
#           DE_calls_16genes_13cancers.csv   Up/Down/NS call of each gene in
#                                            each cancer, under both rules
#         Figures/01_TCGA_expression/
#           faceted_barplot_log2FC_by_cancer.{pdf,png,tiff}
#           faceted_barplot_log2FC_by_gene.{pdf,png,tiff}
#
# REQUIREMENTS
#   R >= 4.0, dplyr, ggplot2
#     install.packages(c("dplyr", "ggplot2"))
#
# USAGE
#   Run from the project root directory, after 01_run_DESeq2_analysis.R:
#     Rscript "R scripts/04_plot_faceted_log2FC_barplots.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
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

# Genes of interest, in the order shown in the figure
genes_of_interest <- c(
  "AGO1", "AGO2", "AGO3", "AGO4",
  "DDX5", "DDX17", "DDX20",
  "DGCR8", "DROSHA", "DICER1",
  "GEMIN4", "PRKRA", "TNRC6A",
  "TARBP2", "XPO1", "XPO5"
)

# Thresholds (same as in the rest of the analysis)
PADJ_CUT <- 0.05   # significance (asterisks)
LFC_CUT  <- 0.7    # effect size (dashed lines, bar opacity)

# Bar opacity: robust calls at full opacity, all others semi-transparent
alpha_values <- c("FALSE" = 0.40, "TRUE" = 1)

# Colours
gene_colors <- c(
  "#25015F", "#45419A", "#4D90BD", "#51B3B3",
  "#16A087", "#3CBA94", "#6AE19D", "#E9C820",
  "#E98E2D", "#DC4B08", "#762D5A", "#AE155C",
  "#D63882", "#DF7AA9", "#F5AB90", "#B1ADA9"
)

cancer_colors <- c(
  "#25015F", "#45419A", "#4D90BD", "#51B3B3",
  "#16A087", "#3CBA94", "#6AE19D", "#E9C820",
  "#E98E2D", "#DC4B08", "#762D5A", "#AE155C",
  "#D63882"
)

# Figure size (inches) and resolution
FIG_WIDTH          <- 11
FIG_HEIGHT_CANCER  <- 10
FIG_HEIGHT_GENE    <- 13
FIG_DPI            <- 300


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


# Prepare plotting data
# -----------------------------------------------------------------------------

plot_data <- all_selected_results %>%
  transmute(
    Genes      = factor(Gene,   levels = genes_of_interest),
    CancerType = factor(Cancer, levels = names(cancer_projects)),
    log2FC     = log2FoldChange,
    padj       = padj
  ) %>%
  mutate(
    sig_label = case_when(
      is.na(padj)      ~ "",
      padj < 0.001     ~ "***",
      padj < 0.01      ~ "**",
      padj < PADJ_CUT  ~ "*",
      TRUE             ~ ""
    ),
    # Robust call: significant AND above the effect-size cut-off
    robust = !is.na(padj) & padj < PADJ_CUT &
      !is.na(log2FC) & abs(log2FC) > LFC_CUT,
    # Asterisks just above positive bars and just below negative bars
    label_position = ifelse(log2FC >= 0, log2FC + 0.10, log2FC - 0.17)
  )

write.csv(
  plot_data,
  file = file.path(combined_dir, "faceted_barplot_input_log2FC_padj.csv"),
  row.names = FALSE,
  quote = FALSE
)


# Up / Down calls per gene, under both rules
# -----------------------------------------------------------------------------
#   call_padj_only : padj < 0.05                    (counts in the Results text)
#   call_padj_lfc  : padj < 0.05 and |log2FC| > 0.7 (full-opacity bars)

de_calls <- plot_data %>%
  mutate(
    call_padj_only = case_when(
      is.na(padj)                     ~ "NA",
      padj < PADJ_CUT & log2FC > 0    ~ "UP",
      padj < PADJ_CUT & log2FC < 0    ~ "DOWN",
      TRUE                            ~ "NS"
    ),
    call_padj_lfc = case_when(
      is.na(padj)                     ~ "NA",
      robust & log2FC > 0             ~ "UP",
      robust & log2FC < 0             ~ "DOWN",
      TRUE                            ~ "NS"
    )
  )

write.csv(
  de_calls %>%
    select(Genes, CancerType, log2FC, padj, call_padj_only, call_padj_lfc),
  file = file.path(combined_dir, "DE_calls_16genes_13cancers.csv"),
  row.names = FALSE,
  quote = FALSE
)

gene_counts <- de_calls %>%
  group_by(Genes) %>%
  summarise(
    up_padj_only   = sum(call_padj_only == "UP"),
    down_padj_only = sum(call_padj_only == "DOWN"),
    up_padj_lfc    = sum(call_padj_lfc  == "UP"),
    down_padj_lfc  = sum(call_padj_lfc  == "DOWN"),
    .groups = "drop"
  )

cat("\n--- Number of cancer types called DE per gene (out of 13) ---\n")
print(as.data.frame(gene_counts))


# Shared plot elements
# -----------------------------------------------------------------------------

barplot_theme <- theme_bw() +
  theme(
    axis.text.y      = element_text(size = 12, colour = "black", face = "bold"),
    axis.title.x     = element_blank(),
    axis.title.y     = element_text(size = 15, colour = "black", face = "bold"),
    panel.border     = element_rect(color = "black", linewidth = 1),
    strip.background = element_rect(color = "black", fill = "lightgray",
                                    linewidth = 1, linetype = "solid"),
    legend.title     = element_text(size = 12, face = "bold"),
    legend.text      = element_text(size = 11)
  )

barplot_layers <- list(
  geom_col(aes(alpha = robust), width = 0.7, show.legend = TRUE),
  geom_text(aes(label = sig_label, y = label_position), size = 4),
  geom_hline(yintercept = 0, color = "black", linewidth = 0.6),
  geom_hline(yintercept = c(-LFC_CUT, LFC_CUT),
             linetype = "dashed", color = "grey40", linewidth = 0.4),
  scale_alpha_manual(values = alpha_values, guide = "none"),
  barplot_theme
)

save_all_formats <- function(plot_object, file_stem, height) {
  ggsave(paste0(file_stem, ".pdf"), plot_object,
         width = FIG_WIDTH, height = height)
  ggsave(paste0(file_stem, ".png"), plot_object,
         width = FIG_WIDTH, height = height, dpi = FIG_DPI)
  ggsave(paste0(file_stem, ".tiff"), plot_object,
         width = FIG_WIDTH, height = height, dpi = FIG_DPI,
         compression = "lzw")
}


# Plot 1: one panel per cancer type (x = genes)
# -----------------------------------------------------------------------------

plot_by_cancer <- ggplot(plot_data,
                         aes(x = Genes, y = log2FC, fill = CancerType)) +
  barplot_layers +
  facet_wrap(~ CancerType, nrow = 5, ncol = 3) +
  scale_fill_manual(values = cancer_colors) +
  theme(
    axis.text.x  = element_text(size = 6, angle = 45, hjust = 1,
                                colour = "black", face = "bold"),
    strip.text.x = element_text(size = 12, color = "black", face = "bold")
  ) +
  labs(y = "Log2FC", fill = "Cancer type")

save_all_formats(plot_by_cancer,
                 file.path(figures_dir, "faceted_barplot_log2FC_by_cancer"),
                 height = FIG_HEIGHT_CANCER)


# Plot 2: one panel per gene (x = cancer types)
# -----------------------------------------------------------------------------

plot_by_gene <- ggplot(plot_data,
                       aes(x = CancerType, y = log2FC, fill = Genes)) +
  barplot_layers +
  facet_wrap(~ Genes, nrow = 6, ncol = 3) +
  scale_fill_manual(values = gene_colors) +
  theme(
    axis.text.x  = element_text(size = 7, angle = 45, hjust = 1,
                                colour = "black", face = "bold"),
    strip.text.x = element_text(size = 12, color = "black",
                                face = "bold.italic")
  ) +
  labs(y = "Log2FC", fill = "Gene")

save_all_formats(plot_by_gene,
                 file.path(figures_dir, "faceted_barplot_log2FC_by_gene"),
                 height = FIG_HEIGHT_GENE)

message("\nDone.")
message("Figures: ", figures_dir)