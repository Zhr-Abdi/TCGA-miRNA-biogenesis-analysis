# =============================================================================
# 06 - Figure 2: volcano plots of mature miRNA differential expression
#      across 13 TCGA cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   One panel per cancer type; each point is one mature miRNA. Counts of
#   upregulated and downregulated miRNAs are written on each panel, and a
#   binomial test asks whether upregulated miRNAs outnumber downregulated
#   ones (or the reverse) more than expected by chance (p = 0.5).
#
# CLASSIFICATION
#   Upregulated   : padj < 0.05 and log2FC >  0.7
#   Downregulated : padj < 0.05 and log2FC < -0.7
#   Cancer type   : up-predominant / down-predominant if the BH-adjusted
#                   binomial p < 0.05, otherwise balanced
#
# INPUT   02_TCGA_miRNA/combined_results/miRNA_DE_calls_all_cancers.csv
#           columns: Cancer, miRNA, log2FC, padj
#           (produced by 05_TCGA_miRNA_download_and_analysis.R)
#
# OUTPUT  Figures/02_TCGA_miRNA/Fig2_miRNA_volcano.{png,tiff,pdf}
#         02_TCGA_miRNA/combined_results/
#           Supplementary_Table_miRNA_up_down_binomial.csv
#
# REQUIREMENTS
#   R >= 4.0, dplyr, readr, ggplot2
#     install.packages(c("dplyr", "readr", "ggplot2"))
#
# USAGE
#   Run from the project root directory, after script 05:
#     Rscript "R scripts/06_plot_miRNA_volcano_Fig2.R"
#   The manuscript totals are printed at the end of every run.
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(ggplot2)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

# Differential expression thresholds
PADJ_CUT <- 0.05
LFC_CUT  <- 0.7

# Display caps: a few extreme miRNAs would otherwise compress all other
# points. Capped points are drawn at the panel edge; counts are unaffected.
LFC_DISPLAY_CAP   <- 8
YAXIS_DISPLAY_CAP <- 30

POINT_SIZE  <- 0.45
POINT_ALPHA <- 0.55
FACET_NCOL  <- 3

COL_UP   <- "#C0392B"
COL_DOWN <- "#2D9CDB"
COL_NS   <- "grey78"

# Cancer types, in the order used throughout the manuscript
cancer_order <- c("COAD", "ESCA", "BLCA", "BRCA", "LUAD", "LUSC", "KIRC",
                  "LIHC", "THCA", "UCEC", "GBM", "STAD", "PRAD")


# Paths
# -----------------------------------------------------------------------------

input_file <- file.path(project_dir, "02_TCGA_miRNA", "combined_results",
                        "miRNA_DE_calls_all_cancers.csv")
out_dir <- file.path(project_dir, "02_TCGA_miRNA", "combined_results")
fig_dir <- file.path(project_dir, "Figures", "02_TCGA_miRNA")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found:\n  ", input_file,
       "\nRun 05_TCGA_miRNA_download_and_analysis.R first.")
}


# Read and classify
# -----------------------------------------------------------------------------

mirna <- read_csv(input_file, show_col_types = FALSE) %>%
  filter(!is.na(padj), !is.na(log2FC), Cancer %in% cancer_order) %>%
  mutate(
    Cancer = factor(Cancer, levels = cancer_order),
    direction = case_when(
      padj < PADJ_CUT & log2FC >  LFC_CUT ~ "Upregulated",
      padj < PADJ_CUT & log2FC < -LFC_CUT ~ "Downregulated",
      TRUE                                ~ "Not significant"
    ),
    direction = factor(direction, levels = c("Upregulated", "Downregulated",
                                             "Not significant")),
    # Display coordinates (capped); the classification above uses raw values
    x_plot = pmax(pmin(log2FC, LFC_DISPLAY_CAP), -LFC_DISPLAY_CAP),
    y_plot = pmin(-log10(padj), YAXIS_DISPLAY_CAP)
  )


# Per-cancer counts and binomial test
# -----------------------------------------------------------------------------

counts <- mirna %>%
  group_by(Cancer) %>%
  summarise(
    n_tested = n(),
    n_up     = sum(direction == "Upregulated"),
    n_down   = sum(direction == "Downregulated"),
    .groups  = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    pct_up     = round(100 * n_up / (n_up + n_down), 1),
    binomial_p = binom.test(n_up, n_up + n_down, p = 0.5)$p.value
  ) %>%
  ungroup() %>%
  mutate(
    binomial_padj = p.adjust(binomial_p, method = "BH"),
    pattern = case_when(
      binomial_padj < PADJ_CUT & n_up > n_down ~ "Up-predominant",
      binomial_padj < PADJ_CUT & n_up < n_down ~ "Down-predominant",
      TRUE                                     ~ "Balanced"
    )
  )

write_csv(counts, file.path(out_dir,
                            "Supplementary_Table_miRNA_up_down_binomial.csv"))

print(as.data.frame(counts), digits = 3)


# Volcano plot
# -----------------------------------------------------------------------------

label_up <- transmute(counts, Cancer,
                      x = LFC_DISPLAY_CAP * 0.95, y = YAXIS_DISPLAY_CAP * 0.97,
                      lab = paste0("↑ ", n_up))

label_down <- transmute(counts, Cancer,
                        x = -LFC_DISPLAY_CAP * 0.95, y = YAXIS_DISPLAY_CAP * 0.97,
                        lab = paste0("↓ ", n_down))

volcano <- ggplot(mirna, aes(x = x_plot, y = y_plot, colour = direction)) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT),
             linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_hline(yintercept = -log10(PADJ_CUT),
             linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_point(size = POINT_SIZE, alpha = POINT_ALPHA, stroke = 0) +
  geom_text(data = label_up, aes(x = x, y = y, label = lab),
            inherit.aes = FALSE, hjust = 1, vjust = 1,
            size = 3, colour = COL_UP, fontface = "bold") +
  geom_text(data = label_down, aes(x = x, y = y, label = lab),
            inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 3, colour = COL_DOWN, fontface = "bold") +
  facet_wrap(~ Cancer, ncol = FACET_NCOL) +
  scale_colour_manual(values = c("Upregulated"     = COL_UP,
                                 "Downregulated"   = COL_DOWN,
                                 "Not significant" = COL_NS),
                      name = NULL) +
  scale_x_continuous(limits = c(-LFC_DISPLAY_CAP, LFC_DISPLAY_CAP),
                     breaks = seq(-LFC_DISPLAY_CAP, LFC_DISPLAY_CAP, by = 4)) +
  scale_y_continuous(limits = c(0, YAXIS_DISPLAY_CAP), expand = c(0.02, 0)) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    x = expression(log[2]*" fold change (tumor vs normal)"),
    y = expression(-log[10]*" adjusted "*italic(p))
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey92", colour = "black",
                                    linewidth = 0.4),
    strip.text       = element_text(face = "bold", size = 10, colour = "black"),
    axis.title       = element_text(face = "bold"),
    axis.text        = element_text(colour = "black", size = 8),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
    panel.border     = element_rect(colour = "black", linewidth = 0.5),
    panel.spacing    = grid::unit(0.5, "lines"),
    legend.position  = "top",
    legend.key.size  = grid::unit(0.8, "lines")
  )


# Save
# -----------------------------------------------------------------------------

file_stem <- file.path(fig_dir, "Fig2_miRNA_volcano")

ggsave(paste0(file_stem, ".png"), volcano, width = 8, height = 12,
       units = "in", dpi = 600, bg = "white")
ggsave(paste0(file_stem, ".tiff"), volcano, width = 8, height = 12,
       units = "in", dpi = 600, compression = "lzw", bg = "white")
ggsave(paste0(file_stem, ".pdf"), volcano, width = 8, height = 12,
       units = "in", device = grDevices::cairo_pdf, bg = "white")


# Manuscript totals
# -----------------------------------------------------------------------------

total_up   <- sum(counts$n_up)
total_down <- sum(counts$n_down)

cat("\n=== Manuscript totals ===\n")
cat("Upregulated  :", total_up, "\n")
cat("Downregulated:", total_down, "\n")
cat("Percent up   :", round(100 * total_up / (total_up + total_down), 1), "%\n")
cat("Pattern      :",
    paste(names(table(counts$pattern)), table(counts$pattern),
          sep = " = ", collapse = "; "), "\n")