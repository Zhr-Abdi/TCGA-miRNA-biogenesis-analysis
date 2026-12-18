# =============================================================================
# Figure 2A - Volcano plots of mature miRNA differential expression
#             across 13 TCGA cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Show the relative miRNA landscape of each cancer type. Each point is one
#   mature miRNA; the asymmetry of each cloud shows whether dysregulation in
#   that cancer is predominantly upward or downward.
#
# INPUT   02_TCGA_miRNA/combined_results/miRNA_DE_calls_all_cancers.csv
#           columns: Cancer, miRNA, log2FC, padj  (produced by
#           05_TCGA_miRNA_download_and_analysis.R)
#
# OUTPUT  Figures/02_TCGA_miRNA/Fig2A_miRNA_volcano.{png,tiff,pdf}
#         02_TCGA_miRNA/combined_results/Fig2A_volcano_counts.csv
#
# REQUIREMENTS
#   R >= 4.0, dplyr, ggplot2, readr
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/06b_miRNA_volcano_figure2.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(ggplot2)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

# Differential expression thresholds (identical to the rest of the analysis)
PADJ_CUT <- 0.05
LFC_CUT  <- 0.7

# Display caps. A small number of miRNAs have extreme values that would
# otherwise compress every other point into the centre of the panel.
# Capped points are drawn at the panel edge; counts are unaffected.
LFC_DISPLAY_CAP  <- 8
YAXIS_DISPLAY_CAP <- 30

# Point appearance
POINT_SIZE  <- 0.45
POINT_ALPHA <- 0.55

# Panel layout
FACET_NCOL <- 3

# Colours
COL_UP   <- "#C0392B"
COL_DOWN <- "#2D9CDB"
COL_NS   <- "grey78"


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


# Cancer types, in the order used throughout the manuscript
# -----------------------------------------------------------------------------

cancer_order <- c("COAD", "ESCA", "BLCA", "BRCA", "LUAD", "LUSC", "KIRC",
                  "LIHC", "THCA", "UCEC", "GBM", "STAD", "PRAD")


# Read and classify
# -----------------------------------------------------------------------------

mirna <- read_csv(input_file, show_col_types = FALSE)

mirna <- mirna %>%
  dplyr::filter(!is.na(padj), !is.na(log2FC), Cancer %in% cancer_order) %>%
  dplyr::mutate(
    Cancer = factor(Cancer, levels = cancer_order),
    direction = dplyr::case_when(
      padj < PADJ_CUT & log2FC >  LFC_CUT ~ "Upregulated",
      padj < PADJ_CUT & log2FC < -LFC_CUT ~ "Downregulated",
      TRUE                                ~ "Not significant"
    ),
    direction = factor(direction,
                       levels = c("Upregulated", "Downregulated",
                                  "Not significant")),
    # Display coordinates (capped); classification above uses raw values
    x_plot = pmax(pmin(log2FC, LFC_DISPLAY_CAP), -LFC_DISPLAY_CAP),
    y_plot = pmin(-log10(padj), YAXIS_DISPLAY_CAP)
  )

message("Loaded ", nrow(mirna), " miRNA-cancer pairs across ",
        dplyr::n_distinct(mirna$Cancer), " cancer types.")


# Per-cancer counts, annotated onto each panel
# -----------------------------------------------------------------------------

counts <- mirna %>%
  dplyr::group_by(Cancer) %>%
  dplyr::summarise(
    n_tested = dplyr::n(),
    n_up     = sum(direction == "Upregulated"),
    n_down   = sum(direction == "Downregulated"),
    .groups  = "drop"
  ) %>%
  dplyr::mutate(
    pct_up = round(100 * n_up / (n_up + n_down), 1)
  )

print(counts, n = Inf)

write_csv(counts, file.path(out_dir, "Fig2A_volcano_counts.csv"))

label_up <- counts %>%
  dplyr::transmute(Cancer,
                   x = LFC_DISPLAY_CAP * 0.95,
                   y = YAXIS_DISPLAY_CAP * 0.97,
                   lab = paste0("↑ ", n_up))

label_down <- counts %>%
  dplyr::transmute(Cancer,
                   x = -LFC_DISPLAY_CAP * 0.95,
                   y = YAXIS_DISPLAY_CAP * 0.97,
                   lab = paste0("↓ ", n_down))


# Volcano plot
# -----------------------------------------------------------------------------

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
  scale_colour_manual(
    values = c("Upregulated"     = COL_UP,
               "Downregulated"   = COL_DOWN,
               "Not significant" = COL_NS),
    name = NULL
  ) +
  scale_x_continuous(limits = c(-LFC_DISPLAY_CAP, LFC_DISPLAY_CAP),
                     breaks = seq(-LFC_DISPLAY_CAP, LFC_DISPLAY_CAP, by = 4)) +
  scale_y_continuous(limits = c(0, YAXIS_DISPLAY_CAP), expand = c(0.02, 0)) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    x = expression(log[2]*" fold change (tumour vs normal)"),
    y = expression(-log[10]*" adjusted "*italic(p))
  ) +
  theme_bw(base_size = 10) +
  theme(
    strip.background = element_rect(fill = "grey92", colour = "black",
                                    linewidth = 0.4),
    strip.text       = element_text(face = "bold", size = 10,
                                    colour = "black"),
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
save_all_formats(volcano,
                 file.path(fig_dir, "Fig2A_miRNA_volcano"),
                 width = 8, height = 12)
message("\nDone.")
message("Figure : ", file.path(fig_dir, "Fig2A_miRNA_volcano.*"))
message("Counts : ", file.path(out_dir, "Fig2A_volcano_counts.csv"))