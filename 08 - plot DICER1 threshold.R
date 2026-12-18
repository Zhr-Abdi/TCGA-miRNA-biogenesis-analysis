# =============================================================================
# 08 - Figure 3: DICER1 threshold behaviour
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Fig 3A: for each cancer type, DICER1 log2 fold change (tumor vs normal)
#           versus the within-tumor Spearman correlation between DICER1
#           expression and mature miRNA repertoire diversity (Shannon H).
#   Fig 3B: the same across-cancer statistic for each of the six major
#           pathway components, showing that only DICER1 behaves this way.
#
# STATISTIC
#   For each gene, across the 13 cancer types:
#     Spearman correlation between the gene's log2FC and its within-tumor rho.
#   A negative value means: the more the gene is downregulated, the more
#   strongly its expression predicts miRNA diversity within tumors.
#   p values are BH-adjusted across the six components.
#
# INPUT   07_DICER1_diversity/spearman_diversity_vs_expression.csv
#           columns: Cancer, Gene, n, rho, p, padj
#           (produced by 07_DICER1_miRNA_diversity.R)
#         01_TCGA_expression/combined_results/DE_calls_16genes_13cancers.csv
#           columns: Genes, CancerType, log2FC, padj, ...
#           (produced by 04_plot_faceted_log2FC_barplots.R)
#
# OUTPUT  07_DICER1_diversity/threshold_statistics.csv
#         Figures/07_DICER1_diversity/
#           Fig3A_DICER1_threshold.{png,tiff,pdf}
#           Fig3B_threshold_all_components.{png,tiff,pdf}
#
# REQUIREMENTS
#   R >= 4.0, dplyr, readr, ggplot2, ggrepel
#     install.packages(c("dplyr", "readr", "ggplot2", "ggrepel"))
#
# USAGE
#   Run from the project root directory, after scripts 04 and 07:
#     Rscript "R scripts/08_plot_DICER1_threshold.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

PADJ_CUT <- 0.05

# Appearance switches
SHOW_CONFIDENCE_BAND <- TRUE    # grey ribbon around the trend line
SHOW_STATS_BOX       <- FALSE   # rho / p annotation inside panel A
LABEL_ALL_CANCERS    <- TRUE    # FALSE labels only LABEL_CANCERS below

LABEL_CANCERS <- c("LIHC", "GBM", "THCA", "BLCA", "KIRC", "BRCA", "PRAD")

POINT_SIZE <- 4
LABEL_SIZE <- 3.4

# Colours
COL_SIG    <- "#C0392B"
COL_NOTSIG <- "grey80"
COL_LINE   <- "grey30"
COL_BAND   <- "grey85"


# Paths
# -----------------------------------------------------------------------------

cors_file <- file.path(project_dir, "07_DICER1_diversity",
                       "spearman_diversity_vs_expression.csv")

gene_de_file <- file.path(project_dir, "01_TCGA_expression",
                          "combined_results", "DE_calls_16genes_13cancers.csv")

out_dir <- file.path(project_dir, "07_DICER1_diversity")
fig_dir <- file.path(project_dir, "Figures", "07_DICER1_diversity")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

for (f in c(cors_file, gene_de_file)) {
  if (!file.exists(f)) {
    stop("Input file not found:\n  ", f,
         "\nRun 04_plot_faceted_log2FC_barplots.R and ",
         "07_DICER1_miRNA_diversity.R first.")
  }
}


# Read and join
# -----------------------------------------------------------------------------

cors <- read_csv(cors_file, show_col_types = FALSE)

gene_de <- read_csv(gene_de_file, show_col_types = FALSE) %>%
  select(Gene = Genes, Cancer = CancerType, tumor_log2FC = log2FC)

dat <- inner_join(cors, gene_de, by = c("Cancer", "Gene"))


# Threshold statistic for every pathway component
# -----------------------------------------------------------------------------

stats <- dat %>%
  group_by(Gene) %>%
  summarise(
    n_cancers   = n(),
    rho_of_rhos = cor(tumor_log2FC, rho, method = "spearman"),
    p           = cor.test(tumor_log2FC, rho, method = "spearman")$p.value,
    .groups     = "drop"
  ) %>%
  mutate(padj = p.adjust(p, method = "BH")) %>%
  arrange(rho_of_rhos)

cat("\n=== Threshold behaviour of each pathway component ===\n")
print(as.data.frame(stats))

write_csv(stats, file.path(out_dir, "threshold_statistics.csv"))

d1 <- filter(stats, Gene == "DICER1")

stats_label <- sprintf("Spearman rho = %.2f\np = %.4f\nBH-adjusted p = %.3f",
                       d1$rho_of_rhos, d1$p, d1$padj)


# Shared theme
# -----------------------------------------------------------------------------

fig_theme <- theme_bw(base_size = 11) +
  theme(
    axis.title       = element_text(face = "bold"),
    axis.text        = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", linewidth = 1),
    legend.position  = "top",
    legend.key.size  = grid::unit(0.9, "lines")
  )


# Fig 3A - DICER1
# -----------------------------------------------------------------------------

dic <- dat %>%
  filter(Gene == "DICER1") %>%
  mutate(
    sig = ifelse(!is.na(padj) & padj < PADJ_CUT,
                 "FDR < 0.05", "not significant"),
    lab = if (LABEL_ALL_CANCERS) Cancer
    else ifelse(Cancer %in% LABEL_CANCERS, Cancer, "")
  )

panel_a <- ggplot(dic, aes(x = tumor_log2FC, y = rho)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "grey55", linewidth = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x,
              se = SHOW_CONFIDENCE_BAND,
              colour = COL_LINE, fill = COL_BAND, linewidth = 0.6) +
  geom_point(aes(fill = sig), shape = 21, size = POINT_SIZE,
             colour = "black", stroke = 0.5) +
  geom_text_repel(aes(label = lab), size = LABEL_SIZE,
                  fontface = "bold", box.padding = 0.4,
                  min.segment.length = 0.2, seed = 1,
                  segment.colour = "grey65", segment.size = 0.3,
                  max.overlaps = 20) +
  scale_fill_manual(values = c("FDR < 0.05" = COL_SIG,
                               "not significant" = COL_NOTSIG),
                    name = NULL) +
  labs(
    x = expression(bold("DICER1 "*log[2]*" fold change (tumor vs normal)")),
    y = "Spearman rho: DICER1 vs miRNA repertoire diversity"
  ) +
  fig_theme

if (SHOW_STATS_BOX) {
  panel_a <- panel_a +
    annotate("label",
             x = min(dic$tumor_log2FC), y = max(dic$rho),
             label = stats_label, hjust = 0, vjust = 1,
             size = 3.3, label.size = 0.3, fill = "white")
}


# Fig 3B - all six major components
# -----------------------------------------------------------------------------

panel_b_data <- stats %>%
  mutate(
    Gene     = factor(Gene, levels = rev(Gene)),
    fill_grp = ifelse(padj < PADJ_CUT, "FDR < 0.05", "not significant")
  )

panel_b <- ggplot(panel_b_data,
                  aes(x = rho_of_rhos, y = Gene, fill = fill_grp)) +
  geom_col(width = 0.62, colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("FDR < 0.05" = COL_SIG,
                               "not significant" = COL_NOTSIG),
                    name = NULL) +
  labs(x = "Spearman rho: log2FC vs within-tumor rho", y = NULL) +
  fig_theme +
  theme(
    axis.text.y        = element_text(face = "bold", colour = "black"),
    panel.grid.major.y = element_blank()
  )


# Save
# -----------------------------------------------------------------------------

save_all_formats <- function(plot_object, file_stem, width, height) {
  ggsave(paste0(file_stem, ".png"), plot_object,
         width = width, height = height, units = "in",
         dpi = 600, bg = "white")
  ggsave(paste0(file_stem, ".tiff"), plot_object,
         width = width, height = height, units = "in",
         dpi = 600, compression = "lzw", bg = "white")
  ggsave(paste0(file_stem, ".pdf"), plot_object,
         width = width, height = height, units = "in",
         device = grDevices::cairo_pdf, bg = "white")
}

save_all_formats(panel_a, file.path(fig_dir, "Fig3A_DICER1_threshold"),
                 width = 6.5, height = 5.5)

save_all_formats(panel_b, file.path(fig_dir, "Fig3B_threshold_all_components"),
                 width = 6, height = 3.6)

message("\nDone.")
message("Figures   : ", fig_dir)
message("Statistics: ", file.path(out_dir, "threshold_statistics.csv"))