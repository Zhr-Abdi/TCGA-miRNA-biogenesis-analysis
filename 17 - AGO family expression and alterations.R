# =============================================================================
# 17 - Expression and genomic alterations of the Argonaute family
#      (AGO1-AGO4) across 13 TCGA cancer types (Figure 7A-C)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PANELS
#   Fig 7A  Heatmap of log2 fold change (tumor vs normal) of AGO1-AGO4
#   Fig 7B  Overall alteration frequency of each AGO gene, split by
#           alteration type (total % above each bar)
#   Fig 7C  Hierarchical clustering of the AGO alteration profiles
#           (Bray-Curtis dissimilarity on frequencies of every
#           cancer type x alteration type combination; complete linkage)
#   Also saved (not in the figure): overall alteration frequency only.
#
# DEFINITIONS
#   Overall alteration frequency = total alteration count / total number
#   of TCGA samples across the 13 studies (each study counted once).
#
# INPUT   01_TCGA_expression/combined_results/faceted_barplot_input_log2FC_padj.csv
#           (04_plot_faceted_log2FC_barplots.R)
#         03_TCGA_mutation/combined_results/cbioportal_alteration_frequency_long.csv
#           (10_process_cbioportal_TCGA_alterations.R)
#
# OUTPUT  04_AGO_family_analysis/tables/
#           AGO_family_alteration_by_type.csv
#           AGO_family_bray_curtis_matrix.csv
#         Figures/04_AGO_family_analysis/
#           Fig7A_AGO_family_expression_heatmap.{png,pdf,tiff}
#           Fig7B_AGO_family_alteration_types.{png,pdf,tiff}
#           Fig7C_AGO_family_alteration_dendrogram.{png,pdf,tiff}
#           AGO_family_overall_alteration_frequency.{png,pdf,tiff}
#
# REQUIREMENTS
#   R >= 4.0, tidyverse, scales, ggdendro
#     install.packages(c("tidyverse", "scales", "ggdendro"))
#
# USAGE
#   Run from the project root directory, after scripts 04 and 10:
#     Rscript "R scripts/17_AGO_family_expression_and_alterations.R"
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(tidyverse)
library(scales)
library(ggdendro)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

ago_genes <- c("AGO1", "AGO2", "AGO3", "AGO4")

# Cancer order used in the heatmap (alphabetical)
cancer_order <- c("BLCA", "BRCA", "COAD", "ESCA", "GBM", "KIRC", "LIHC",
                  "LUAD", "LUSC", "PRAD", "STAD", "THCA", "UCEC")

alteration_colors_AGO <- c(
  "Amplification"        = "#C65349",
  "Deep deletion"        = "#C59AB0",
  "Point mutation"       = "#7195C4",
  "Multiple alterations" = "#D8A04A"
)

ago_bar_colors <- c("AGO2" = "#B44A45", "AGO1" = "#B9B9B9",
                    "AGO3" = "#B9B9B9", "AGO4" = "#B9B9B9")


# Paths
# -----------------------------------------------------------------------------

expression_file <- file.path(project_dir, "01_TCGA_expression",
                             "combined_results",
                             "faceted_barplot_input_log2FC_padj.csv")

alteration_file <- file.path(project_dir, "03_TCGA_mutation",
                             "combined_results",
                             "cbioportal_alteration_frequency_long.csv")

tables_dir  <- file.path(project_dir, "04_AGO_family_analysis", "tables")
figures_dir <- file.path(project_dir, "Figures", "04_AGO_family_analysis")

dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(expression_file)) {
  stop("Expression file not found:\n  ", expression_file,
       "\nRun 04_plot_faceted_log2FC_barplots.R first.")
}
if (!file.exists(alteration_file)) {
  stop("Alteration file not found:\n  ", alteration_file,
       "\nRun 10_process_cbioportal_TCGA_alterations.R first.")
}


# Helper: save a ggplot as PNG, PDF and TIFF
# -----------------------------------------------------------------------------

save_all_formats <- function(plot_object, file_stem, width, height) {
  ggsave(file.path(figures_dir, paste0(file_stem, ".png")), plot_object,
         width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(figures_dir, paste0(file_stem, ".pdf")), plot_object,
         width = width, height = height, bg = "white")
  ggsave(file.path(figures_dir, paste0(file_stem, ".tiff")), plot_object,
         width = width, height = height, dpi = 600, compression = "lzw",
         bg = "white")
}


# Read data
# -----------------------------------------------------------------------------

expression_data <- read_csv(expression_file, show_col_types = FALSE)
alteration_data <- read_csv(alteration_file, show_col_types = FALSE)


# =============================================================================
# Fig 7A - AGO family expression heatmap
# =============================================================================

ago_heatmap_data <- expression_data %>%
  filter(Genes %in% ago_genes) %>%
  select(Genes, CancerType, log2FC, padj) %>%
  mutate(
    CancerType   = factor(CancerType, levels = cancer_order),
    # Reverse order so that AGO1 appears at the top
    Genes        = factor(Genes, levels = rev(ago_genes)),
    log2FC_label = sprintf("%.1f", log2FC)
  )

# Symmetric colour scale
max_abs_log2FC <- ceiling(max(abs(ago_heatmap_data$log2FC), na.rm = TRUE) * 10) / 10

p_AGO_expression_heatmap <- ggplot(
  ago_heatmap_data, aes(x = CancerType, y = Genes, fill = log2FC)
) +
  geom_tile(color = "#808080", linewidth = 0.45) +
  geom_text(aes(label = log2FC_label), color = "black", size = 4.2) +
  scale_fill_gradient2(
    low = "#486A9E", mid = "#F7F7F7", high = "#C96860", midpoint = 0,
    limits = c(-max_abs_log2FC, max_abs_log2FC), oob = scales::squish,
    name = "Log2 fold change\n(Tumor vs Normal)"
  ) +
  scale_x_discrete(position = "top", drop = FALSE) +
  labs(x = NULL, y = NULL) +
  coord_fixed(ratio = 0.72) +
  theme_classic(base_size = 12) +
  theme(
    axis.line         = element_blank(),
    axis.ticks        = element_blank(),
    axis.text.x       = element_text(color = "black", face = "bold", size = 10),
    axis.text.y       = element_text(color = "black", face = "bold", size = 12),
    legend.position   = "bottom",
    legend.direction  = "horizontal",
    legend.title      = element_text(size = 11, hjust = 0.5),
    legend.text       = element_text(size = 9),
    plot.margin       = margin(t = 10, r = 15, b = 5, l = 10)
  ) +
  guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5,
                               barwidth = grid::unit(7, "cm"),
                               barheight = grid::unit(0.4, "cm")))

save_all_formats(p_AGO_expression_heatmap,
                 "Fig7A_AGO_family_expression_heatmap", 11, 4.8)


# =============================================================================
# Fig 7B - Alteration frequency of AGO genes by alteration type
# =============================================================================

# Total number of TCGA samples (each study counted once)
total_tcga_samples <- alteration_data %>%
  distinct(Cancer, Total_Samples) %>%
  summarise(n = sum(Total_Samples, na.rm = TRUE)) %>%
  pull(n)

ago_alteration_type_summary <- alteration_data %>%
  filter(Gene %in% ago_genes) %>%
  group_by(Gene, Alteration_Type) %>%
  summarise(Alteration_Count = sum(Alteration_Count, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(
    Alteration_Frequency = 100 * Alteration_Count / total_tcga_samples,
    Gene = factor(Gene, levels = c("AGO2", "AGO1", "AGO3", "AGO4")),
    Alteration_Type = factor(Alteration_Type,
                             levels = c("Amplification", "Deep deletion",
                                        "Point mutation",
                                        "Multiple alterations"))
  )

ago_total_alteration <- ago_alteration_type_summary %>%
  group_by(Gene) %>%
  summarise(Total_Frequency = sum(Alteration_Frequency, na.rm = TRUE),
            Total_Count     = sum(Alteration_Count, na.rm = TRUE),
            .groups = "drop")

write_csv(ago_alteration_type_summary,
          file.path(tables_dir, "AGO_family_alteration_by_type.csv"))

cat("\n=== Overall alteration frequency of AGO genes (%) ===\n")
print(as.data.frame(ago_total_alteration), digits = 3)

p_AGO_alteration_types <- ggplot(
  ago_alteration_type_summary,
  aes(x = Gene, y = Alteration_Frequency, fill = Alteration_Type)
) +
  geom_col(width = 0.62, color = "#555555", linewidth = 0.35) +
  geom_text(
    aes(label = ifelse(Alteration_Frequency >= 0.25,
                       paste0(sprintf("%.1f", Alteration_Frequency), "%"), "")),
    position = position_stack(vjust = 0.5), size = 3.8, fontface = "bold"
  ) +
  geom_text(
    data = ago_total_alteration,
    aes(x = Gene, y = Total_Frequency,
        label = paste0(sprintf("%.1f", Total_Frequency), "%")),
    inherit.aes = FALSE, vjust = -0.7, size = 4.2, fontface = "bold"
  ) +
  scale_fill_manual(values = alteration_colors_AGO, name = "Alteration type") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Alteration frequency (%)") +
  theme_bw(base_size = 12) +
  theme(
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(color = "black", face = "bold.italic", size = 12),
    axis.text.y      = element_text(color = "black", size = 10),
    axis.title.y     = element_text(face = "bold", size = 11),
    legend.title     = element_text(face = "bold", size = 10),
    legend.text      = element_text(size = 10)
  )

save_all_formats(p_AGO_alteration_types,
                 "Fig7B_AGO_family_alteration_types", 7.5, 5.5)


# Overall alteration frequency only (not in the figure)
# -----------------------------------------------------------------------------

p_AGO_alteration_frequency <- ggplot(
  ago_total_alteration, aes(x = Gene, y = Total_Frequency, fill = Gene)
) +
  geom_col(width = 0.62, color = "black", linewidth = 0.35) +
  geom_text(aes(label = paste0(round(Total_Frequency, 1), "%")),
            vjust = -0.6, size = 4.5, fontface = "bold") +
  scale_fill_manual(values = ago_bar_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Alteration frequency (%)") +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "none",
    axis.text.x      = element_text(face = "bold.italic", size = 11, color = "black"),
    axis.text.y      = element_text(size = 10, color = "black"),
    axis.title.y     = element_text(face = "bold", size = 11),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid       = element_blank()
  )

save_all_formats(p_AGO_alteration_frequency,
                 "AGO_family_overall_alteration_frequency", 6, 5)


# =============================================================================
# Fig 7C - Clustering of AGO alteration profiles
# =============================================================================

# Each gene = vector of alteration frequencies over all
# cancer type x alteration type combinations
ago_profile_matrix <- alteration_data %>%
  filter(Gene %in% ago_genes) %>%
  group_by(Gene, Cancer, Alteration_Type) %>%
  summarise(Alteration_Frequency = sum(Alteration_Frequency, na.rm = TRUE),
            .groups = "drop") %>%
  pivot_wider(names_from = c(Cancer, Alteration_Type),
              values_from = Alteration_Frequency,
              values_fill = 0, names_sep = "__") %>%
  column_to_rownames("Gene") %>%
  as.matrix()

# Bray-Curtis dissimilarity: sum|x - y| / sum(x + y)
bray_curtis <- function(x, y) {
  denominator <- sum(x + y)
  if (denominator == 0) return(0)
  sum(abs(x - y)) / denominator
}

gene_names  <- rownames(ago_profile_matrix)
bray_matrix <- outer(
  seq_along(gene_names), seq_along(gene_names),
  Vectorize(function(i, j) bray_curtis(ago_profile_matrix[i, ],
                                       ago_profile_matrix[j, ]))
)
dimnames(bray_matrix) <- list(gene_names, gene_names)

write_csv(as.data.frame(round(bray_matrix, 4)) %>% rownames_to_column("Gene"),
          file.path(tables_dir, "AGO_family_bray_curtis_matrix.csv"))

cat("\n=== Bray-Curtis dissimilarity between AGO alteration profiles ===\n")
print(round(bray_matrix, 3))

ago_hclust <- hclust(as.dist(bray_matrix), method = "complete")

# Dendrogram drawn horizontally: high dissimilarity left, 0 right
dendro_data_ago  <- dendro_data(ago_hclust, type = "rectangle")
segment_data_ago <- segment(dendro_data_ago) %>% mutate(y = -y, yend = -yend)

max_dissimilarity <- max(ago_hclust$height, na.rm = TRUE)

label_data_ago <- label(dendro_data_ago) %>%
  mutate(label_y = max_dissimilarity * 0.035)

dissimilarity_breaks <- pretty(c(0, max_dissimilarity), n = 4)
dissimilarity_breaks <- dissimilarity_breaks[
  dissimilarity_breaks >= 0 & dissimilarity_breaks <= max_dissimilarity
]

p_AGO_dendrogram <- ggplot() +
  geom_segment(data = segment_data_ago,
               aes(x = x, y = y, xend = xend, yend = yend),
               color = "black", linewidth = 0.75, lineend = "square") +
  geom_text(data = label_data_ago,
            aes(x = x, y = label_y, label = label),
            hjust = 0, color = "black", size = 4.8, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_y_continuous(
    limits = c(-max_dissimilarity * 1.03, max_dissimilarity * 0.17),
    breaks = -dissimilarity_breaks,
    labels = sprintf("%.1f", dissimilarity_breaks),
    expand = c(0, 0)
  ) +
  labs(title = "Dissimilarity based on alteration profiles",
       subtitle = "(Bray-Curtis, complete linkage)",
       x = NULL, y = "Dissimilarity") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    axis.line.y      = element_blank(),
    axis.text.x      = element_text(color = "black", size = 10.5),
    axis.ticks.x     = element_line(color = "black", linewidth = 0.5),
    axis.line.x      = element_line(color = "black", linewidth = 0.6),
    axis.title.x     = element_text(color = "black", face = "bold", size = 11.5,
                                    margin = margin(t = 10)),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 13,
                                    margin = margin(b = 3)),
    plot.subtitle    = element_text(hjust = 0.5, size = 11,
                                    margin = margin(b = 12)),
    plot.margin      = margin(t = 10, r = 55, b = 10, l = 12)
  )

save_all_formats(p_AGO_dendrogram,
                 "Fig7C_AGO_family_alteration_dendrogram", 6.5, 4.5)

message("\nDone. Figures: ", figures_dir)