# =============================================================================
# 12 - Plot TCGA alteration frequencies of miRNA biogenesis genes
#      (Supplementary Fig. 5A and further alteration figures)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PLOTS
#   1. Faceted alteration frequency of the six major components,
#      by cancer type and alteration type
#   2. Stacked bar plot of alteration counts per gene (% altered on top)
#   3. Pie chart of alteration-type proportions
#   4. Bray-Curtis dissimilarity between the alteration profiles of the six
#      major components (not a co-occurrence analysis)
#
# INPUT   03_TCGA_mutation/combined_results/cbioportal_alteration_frequency_long.csv
#         (produced by 10_process_cbioportal_TCGA_alterations.R)
#
# OUTPUT  Figures/03_TCGA_mutation/  and  03_TCGA_mutation/combined_results/
#
# REQUIREMENTS
#   R >= 4.0, tidyverse, pheatmap
#
# USAGE
#   Run from the project root directory, after script 10:
#     Rscript "R scripts/12_plot_TCGA_alteration_frequency.R"
# =============================================================================


required_packages <- c(
  "tidyverse",
  "pheatmap"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      paste0(
        "Package '",
        pkg,
        "' is required. Please install it first."
      )
    )
  }
}

library(tidyverse)
library(pheatmap)


# Define paths
#_________________________________________________________________

project_dir <- getwd()

processed_file <- file.path(
  project_dir,
  "03_TCGA_mutation",
  "combined_results",
  "cbioportal_alteration_frequency_long.csv"
)

tables_dir <- file.path(
  project_dir,
  "03_TCGA_mutation",
  "combined_results"
)

figures_dir <- file.path(
  project_dir,
  "Figures",
  "03_TCGA_mutation"
)

dir.create(
  tables_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Read processed data
#_________________________________________________________________

if (!file.exists(processed_file)) {
  stop(
    paste0(
      "Input file was not found:\n",
      processed_file
    )
  )
}

cbio_data <- readr::read_csv(
  processed_file,
  show_col_types = FALSE
)


# Check required columns
#_________________________________________________________________

required_columns <- c(
  "Gene",
  "Cancer",
  "Alteration_Type",
  "Alteration_Frequency",
  "Alteration_Count",
  "Total_Samples"
)

missing_columns <- setdiff(
  required_columns,
  colnames(cbio_data)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "The following required columns are missing: ",
      paste(missing_columns, collapse = ", ")
    )
  )
}


# Define plotting order
#_________________________________________________________________

gene_order <- c(
  "AGO1",
  "AGO2",
  "AGO3",
  "AGO4",
  "DDX17",
  "DDX20",
  "DDX5",
  "DGCR8",
  "DICER1",
  "DROSHA",
  "GEMIN4",
  "PRKRA",
  "TARBP2",
  "TNRC6A",
  "XPO1",
  "XPO5"
)

cancer_order <- c(
  "BLCA",
  "BRCA",
  "COAD",
  "ESCA",
  "GBM",
  "KIRC",
  "LIHC",
  "LUAD",
  "LUSC",
  "PRAD",
  "STAD",
  "THCA",
  "UCEC"
)

alteration_type_order <- c(
  "Amplification",
  "Deep deletion",
  "Multiple alterations",
  "Point mutation"
)


# Prepare data
#_________________________________________________________________

cbio_data <- cbio_data %>%
  mutate(
    Gene = stringr::str_trim(
      as.character(Gene)
    ),
    
    Cancer = stringr::str_trim(
      as.character(Cancer)
    ),
    
    Alteration_Type = stringr::str_trim(
      as.character(Alteration_Type)
    ),
    
    Alteration_Frequency = as.numeric(
      Alteration_Frequency
    ),
    
    Alteration_Count = as.numeric(
      Alteration_Count
    ),
    
    Total_Samples = as.numeric(
      Total_Samples
    )
  )


# Check unexpected categories
#_________________________________________________________________

unexpected_genes <- setdiff(
  unique(cbio_data$Gene),
  gene_order
)

unexpected_cancers <- setdiff(
  unique(cbio_data$Cancer),
  cancer_order
)

unexpected_alteration_types <- setdiff(
  unique(cbio_data$Alteration_Type),
  alteration_type_order
)

if (length(unexpected_genes) > 0) {
  warning(
    paste0(
      "Genes not included in gene_order: ",
      paste(unexpected_genes, collapse = ", ")
    )
  )
}

if (length(unexpected_cancers) > 0) {
  warning(
    paste0(
      "Cancer types not included in cancer_order: ",
      paste(unexpected_cancers, collapse = ", ")
    )
  )
}

if (length(unexpected_alteration_types) > 0) {
  warning(
    paste0(
      "Alteration types not included in alteration_type_order: ",
      paste(unexpected_alteration_types, collapse = ", ")
    )
  )
}


# Apply factor order
#_________________________________________________________________

cbio_data <- cbio_data %>%
  mutate(
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Cancer = factor(
      Cancer,
      levels = cancer_order
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_order
    )
  )


# Define plot colors
#_________________________________________________________________

alteration_colors <- c(
  "Amplification" = "#40B3A2",
  "Deep deletion" = "#F2C94C",
  "Multiple alterations" = "#2D9CDB",
  "Point mutation" = "#EB5757"
)

selected_gene_colors <- c(
  "AGO2" = "#40B3A2",
  "DICER1" = "#56C7D9",
  "DROSHA" = "#2D75B6",
  "TARBP2" = "#F05A3D",
  "XPO1" = "#F2D84B",
  "XPO5" = "#E8A0D8"
)


# ============================================================
# Helper function:
# Save ggplot in PNG, PDF, and TIFF
# ============================================================

save_ggplot_all_formats <- function(plot_object,
                                    file_stem,
                                    width,
                                    height,
                                    dpi = 300) {
  
  ggsave(
    filename = file.path(
      figures_dir,
      paste0(file_stem, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      figures_dir,
      paste0(file_stem, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      figures_dir,
      paste0(file_stem, ".tiff")
    ),
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi,
    device = "tiff",
    compression = "lzw",
    bg = "white"
  )
}


# Helper function for percentage labels
#_________________________________________________________________

format_percent_label <- function(x) {
  ifelse(
    abs(x - round(x)) < 0.05,
    paste0(round(x), "%"),
    paste0(round(x, 1), "%")
  )
}


# ============================================================
# Plot 1:
# Faceted alteration-frequency plot
# ============================================================

selected_genes_for_faceted_plot <- c(
  "AGO2",
  "DICER1",
  "DROSHA",
  "TARBP2",
  "XPO1",
  "XPO5"
)

faceted_data <- cbio_data %>%
  filter(
    Gene %in% selected_genes_for_faceted_plot,
    !is.na(Cancer),
    !is.na(Alteration_Type),
    !is.na(Alteration_Frequency)
  ) %>%
  mutate(
    Gene = factor(
      as.character(Gene),
      levels = rev(selected_genes_for_faceted_plot)
    ),
    
    Cancer = factor(
      as.character(Cancer),
      levels = cancer_order
    ),
    
    Alteration_Type = factor(
      as.character(Alteration_Type),
      levels = alteration_type_order
    )
  )


if (nrow(faceted_data) == 0) {
  stop(
    "No data were found for the selected genes in Plot 1."
  )
}


p_faceted <- ggplot(
  faceted_data,
  aes(
    x = Alteration_Frequency,
    y = Gene,
    fill = Gene
  )
) +
  geom_col(
    width = 0.75,
    color = "black",
    linewidth = 0.15
  ) +
  facet_grid(
    rows = vars(Cancer),
    cols = vars(Alteration_Type),
    scales = "free_x",
    switch = "y"
  ) +
  scale_fill_manual(
    values = selected_gene_colors,
    drop = FALSE
  ) +
  labs(
    x = "Alteration frequency",
    y = NULL,
    fill = "Gene"
  ) +
  theme_bw(
    base_size = 10
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      color = "black"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 8
    ),
    
    strip.placement = "outside",
    
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    
    axis.text.x = element_text(
      size = 7
    ),
    
    panel.grid.major = element_line(
      linewidth = 0.2,
      color = "grey85"
    ),
    
    panel.grid.minor = element_line(
      linewidth = 0.1,
      color = "grey92"
    ),
    
    panel.spacing = grid::unit(
      0.08,
      "lines"
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.text = element_text(
      face = "bold.italic"
    )
  )


save_ggplot_all_formats(
  plot_object = p_faceted,
  file_stem = "cbioportal_faceted_alteration_frequency",
  width = 8,
  height = 10
)


# ============================================================
# Plot 2:
# Stacked bar plot of alteration counts by gene
# ============================================================

total_tcga_samples <- cbio_data %>%
  filter(
    !is.na(Cancer),
    !is.na(Total_Samples)
  ) %>%
  distinct(
    Cancer,
    Total_Samples
  ) %>%
  summarise(
    Total_TCGA_Samples = sum(
      Total_Samples,
      na.rm = TRUE
    )
  ) %>%
  pull(
    Total_TCGA_Samples
  )


if (
  length(total_tcga_samples) == 0 ||
  !is.finite(total_tcga_samples) ||
  total_tcga_samples <= 0
) {
  stop(
    "The total number of TCGA samples could not be calculated."
  )
}


gene_count_data <- cbio_data %>%
  filter(
    !is.na(Gene),
    !is.na(Alteration_Type)
  ) %>%
  group_by(
    Gene,
    Alteration_Type
  ) %>%
  summarise(
    Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Gene = factor(
      as.character(Gene),
      levels = gene_order
    ),
    
    Alteration_Type = factor(
      as.character(Alteration_Type),
      levels = alteration_type_order
    )
  )


gene_label_data <- cbio_data %>%
  filter(
    !is.na(Gene)
  ) %>%
  group_by(
    Gene
  ) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    
    Overall_Percent = (
      100 *
        Total_Alteration_Count /
        total_tcga_samples
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    Gene = factor(
      as.character(Gene),
      levels = gene_order
    ),
    
    Percent_Label = format_percent_label(
      Overall_Percent
    )
  )


p_stacked_bar <- ggplot(
  gene_count_data,
  aes(
    x = Gene,
    y = Alteration_Count,
    fill = Alteration_Type
  )
) +
  geom_col(
    width = 0.8,
    color = "black",
    linewidth = 0.15
  ) +
  geom_text(
    data = gene_label_data,
    aes(
      x = Gene,
      y = Total_Alteration_Count,
      label = Percent_Label
    ),
    inherit.aes = FALSE,
    vjust = -0.4,
    size = 3,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = alteration_colors,
    drop = FALSE,
    name = "Alteration type"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +
  labs(
    title = "TCGA",
    x = NULL,
    y = "Number of alterations"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      face = "bold"
    ),
    
    axis.title.y = element_text(
      face = "bold"
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    panel.grid.minor = element_blank()
  )


save_ggplot_all_formats(
  plot_object = p_stacked_bar,
  file_stem = "cbioportal_gene_alteration_counts_stacked_bar",
  width = 8,
  height = 5
)


# ============================================================
# Plot 3:
# Pie chart of alteration-type proportions
# ============================================================

pie_data <- cbio_data %>%
  filter(
    !is.na(Alteration_Type)
  ) %>%
  group_by(
    Alteration_Type
  ) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Alteration_Type = factor(
      as.character(Alteration_Type),
      levels = alteration_type_order
    )
  ) %>%
  arrange(
    Alteration_Type
  ) %>%
  filter(
    Total_Alteration_Count > 0
  ) %>%
  mutate(
    Percent = (
      100 *
        Total_Alteration_Count /
        sum(Total_Alteration_Count)
    ),
    
    Label = format_percent_label(
      Percent
    ),
    
    fraction = (
      Total_Alteration_Count /
        sum(Total_Alteration_Count)
    ),
    
    ymax = cumsum(
      fraction
    ),
    
    ymin = lag(
      ymax,
      default = 0
    ),
    
    ymid = (
      ymin + ymax
    ) / 2
  )


p_pie <- ggplot(
  pie_data
) +
  geom_rect(
    aes(
      ymin = ymin,
      ymax = ymax,
      xmin = 0,
      xmax = 1,
      fill = Alteration_Type
    ),
    color = "black",
    linewidth = 0.3
  ) +
  coord_polar(
    theta = "y"
  ) +
  geom_label(
    aes(
      x = 1.18,
      y = ymid,
      label = Label,
      fill = Alteration_Type
    ),
    color = "black",
    fontface = "bold",
    size = 3.5,
    linewidth = 0.25,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = alteration_colors,
    drop = FALSE
  ) +
  xlim(
    0,
    1.35
  ) +
  theme_void(
    base_size = 11
  ) +
  theme(
    legend.position = "none",
    
    plot.margin = margin(
      10,
      10,
      10,
      10
    )
  )


save_ggplot_all_formats(
  plot_object = p_pie,
  file_stem = "cbioportal_alteration_type_pie_chart",
  width = 5,
  height = 5
)


# ============================================================
# Plot 4:
# Bray-Curtis gene-profile dissimilarity heatmap
#
# Every gene is represented by alteration frequencies for all:
#
#   Cancer × Alteration Type
#
# combinations.
#
# Interpretation:
#   0 = identical profiles
#   Higher value = more different profiles
#
# These values are Bray-Curtis dissimilarities, not log2FC.
# This is not a co-occurrence or mutual-exclusivity analysis.
# ============================================================

selected_genes_for_heatmap <- c(
  "DROSHA",
  "AGO2",
  "XPO5",
  "TARBP2",
  "XPO1",
  "DICER1"
)


# Extract heatmap data
#_________________________________________________________________

distance_raw_data <- cbio_data %>%
  filter(
    Gene %in% selected_genes_for_heatmap,
    !is.na(Gene),
    !is.na(Cancer),
    !is.na(Alteration_Type)
  ) %>%
  mutate(
    Gene = as.character(Gene),
    Cancer = as.character(Cancer),
    Alteration_Type = as.character(Alteration_Type)
  )


if (nrow(distance_raw_data) == 0) {
  stop(
    "No data were found for the selected heatmap genes."
  )
}


# Check explicit missing values
#_________________________________________________________________

if (any(is.na(distance_raw_data$Alteration_Frequency))) {
  stop(
    paste0(
      "Missing values were detected in Alteration_Frequency. ",
      "Check these values before calculating Bray-Curtis dissimilarity."
    )
  )
}


# Bray-Curtis requires non-negative values
#_________________________________________________________________

if (any(distance_raw_data$Alteration_Frequency < 0)) {
  stop(
    paste0(
      "Negative alteration frequencies were detected. ",
      "Bray-Curtis requires non-negative values."
    )
  )
}


# Summarise duplicated combinations
#_________________________________________________________________

distance_long_data <- distance_raw_data %>%
  group_by(
    Gene,
    Cancer,
    Alteration_Type
  ) %>%
  summarise(
    Alteration_Frequency = sum(
      Alteration_Frequency
    ),
    .groups = "drop"
  )


# Complete all Cancer × Alteration Type combinations
#_________________________________________________________________

distance_long_data <- distance_long_data %>%
  tidyr::complete(
    Gene = selected_genes_for_heatmap,
    Cancer = cancer_order,
    Alteration_Type = alteration_type_order,
    
    fill = list(
      Alteration_Frequency = 0
    )
  )


# Create a unique feature name
#_________________________________________________________________

distance_input <- distance_long_data %>%
  tidyr::unite(
    col = "Cancer_Alteration",
    Cancer,
    Alteration_Type,
    sep = "__",
    remove = TRUE
  ) %>%
  pivot_wider(
    id_cols = Gene,
    names_from = Cancer_Alteration,
    values_from = Alteration_Frequency,
    values_fill = 0
  ) %>%
  arrange(
    match(
      Gene,
      selected_genes_for_heatmap
    )
  )


# Create gene-by-feature matrix
#
# Rows:
#   genes
#
# Columns:
#   Cancer × Alteration Type combinations
#_________________________________________________________________

gene_profile_matrix <- distance_input %>%
  select(
    -Gene
  ) %>%
  as.matrix()

rownames(gene_profile_matrix) <- distance_input$Gene

storage.mode(gene_profile_matrix) <- "numeric"


# Validate gene-profile matrix
#_________________________________________________________________

if (any(!is.finite(gene_profile_matrix))) {
  stop(
    "The gene-profile matrix contains non-finite values."
  )
}

if (any(gene_profile_matrix < 0)) {
  stop(
    "The gene-profile matrix contains negative values."
  )
}


# Check for completely empty gene profiles
#_________________________________________________________________

empty_profiles <- rowSums(
  gene_profile_matrix
) == 0

if (any(empty_profiles)) {
  stop(
    paste0(
      "The following genes have completely empty profiles: ",
      paste(
        rownames(gene_profile_matrix)[empty_profiles],
        collapse = ", "
      )
    )
  )
}


# Save the input matrix
#_________________________________________________________________

gene_profile_table <- as.data.frame(
  gene_profile_matrix
) %>%
  tibble::rownames_to_column(
    "Gene"
  )

readr::write_csv(
  gene_profile_table,
  file.path(
    tables_dir,
    "cbioportal_gene_frequency_bray_curtis_input_matrix.csv"
  ),
  na = ""
)


# ============================================================
# Function:
# Calculate Bray-Curtis dissimilarity without vegan
#
# Formula:
#
#   sum(abs(x - y)) / sum(x + y)
#
# ============================================================

calculate_bray_curtis <- function(matrix_object) {
  
  if (!is.matrix(matrix_object)) {
    stop(
      "'matrix_object' must be a matrix."
    )
  }
  
  if (!is.numeric(matrix_object)) {
    stop(
      "'matrix_object' must contain numeric values."
    )
  }
  
  if (any(!is.finite(matrix_object))) {
    stop(
      "'matrix_object' contains non-finite values."
    )
  }
  
  if (any(matrix_object < 0)) {
    stop(
      "Bray-Curtis requires non-negative values."
    )
  }
  
  number_of_rows <- nrow(
    matrix_object
  )
  
  if (number_of_rows < 2) {
    stop(
      "At least two genes are required."
    )
  }
  
  bray_matrix <- matrix(
    0,
    nrow = number_of_rows,
    ncol = number_of_rows,
    dimnames = list(
      rownames(matrix_object),
      rownames(matrix_object)
    )
  )
  
  for (i in seq_len(number_of_rows - 1L)) {
    
    for (j in seq.int(i + 1L, number_of_rows)) {
      
      numerator <- sum(
        abs(
          matrix_object[i, ] -
            matrix_object[j, ]
        )
      )
      
      denominator <- sum(
        matrix_object[i, ] +
          matrix_object[j, ]
      )
      
      if (denominator <= 0) {
        stop(
          paste0(
            "Bray-Curtis could not be calculated for ",
            rownames(matrix_object)[i],
            " and ",
            rownames(matrix_object)[j],
            " because both profiles are empty."
          )
        )
      }
      
      bray_value <- numerator / denominator
      
      bray_matrix[i, j] <- bray_value
      bray_matrix[j, i] <- bray_value
    }
  }
  
  return(
    stats::as.dist(
      bray_matrix
    )
  )
}


# Calculate Bray-Curtis dissimilarity
#_________________________________________________________________

bray_distance <- calculate_bray_curtis(
  gene_profile_matrix
)


# Convert dissimilarity object to matrix
#_________________________________________________________________

distance_matrix <- as.matrix(
  bray_distance
)


# Save Bray-Curtis matrix
#_________________________________________________________________

distance_table <- as.data.frame(
  round(
    distance_matrix,
    digits = 4
  )
) %>%
  tibble::rownames_to_column(
    "Gene"
  )

readr::write_csv(
  distance_table,
  file.path(
    tables_dir,
    "cbioportal_gene_frequency_bray_curtis_dissimilarity_matrix.csv"
  ),
  na = ""
)


# ============================================================
# Red-to-blue heatmap colors
#
# The color scale uses the observed maximum value.
# Therefore, the highest observed Bray-Curtis value receives
# the strongest color.
#
# Red:
#   Lower dissimilarity and greater similarity
#
# White:
#   Intermediate dissimilarity
#
# Blue:
#   Higher dissimilarity and greater difference
# ============================================================

distance_color_codes <- c(
  "Minimum dissimilarity" = "#B2182B",
  "Low dissimilarity"     = "#EF8A62",
  "Medium dissimilarity"  = "#F7F7F7",
  "High dissimilarity"    = "#67A9CF",
  "Maximum dissimilarity" = "#2166AC"
)


# Calculate observed range for color-code table
#_________________________________________________________________

observed_minimum <- 0

observed_maximum <- max(
  distance_matrix,
  na.rm = TRUE
)

if (!is.finite(observed_maximum) || observed_maximum <= 0) {
  observed_maximum <- 1
}


# Save exact color codes
#_________________________________________________________________

distance_color_code_table <- tibble::tibble(
  Dissimilarity_Level = names(
    distance_color_codes
  ),
  
  Reference_Value = seq(
    from = observed_minimum,
    to = observed_maximum,
    length.out = length(distance_color_codes)
  ),
  
  Color_Code = unname(
    distance_color_codes
  )
)

readr::write_csv(
  distance_color_code_table,
  file.path(
    tables_dir,
    "cbioportal_bray_curtis_heatmap_color_codes.csv"
  )
)


# ============================================================
# Helper function:
# Save Bray-Curtis heatmap in PNG, PDF, and TIFF
# ============================================================

save_bray_heatmap_all_formats <- function(matrix_object,
                                          distance_object,
                                          file_stem,
                                          width = 6.5,
                                          height = 6,
                                          dpi = 300) {
  
  # Validate matrix
  #_________________________________________________________________
  
  if (!is.matrix(matrix_object)) {
    stop(
      "'matrix_object' must be a matrix."
    )
  }
  
  if (!is.numeric(matrix_object)) {
    stop(
      "'matrix_object' must contain numeric values."
    )
  }
  
  if (any(!is.finite(matrix_object))) {
    stop(
      "The Bray-Curtis matrix contains non-finite values."
    )
  }
  
  if (any(matrix_object < 0 | matrix_object > 1)) {
    stop(
      "Bray-Curtis values must be between zero and one."
    )
  }
  
  
  # Create a continuous red-to-blue diverging palette
  #_________________________________________________________________
  
  heatmap_colors <- grDevices::colorRampPalette(
    unname(distance_color_codes)
  )(100)
  
  
  # Use the observed range
  #
  # This produces more visible color differences than
  # using the full theoretical range of 0 to 1.
  #_________________________________________________________________
  
  min_value <- 0
  
  max_value <- max(
    matrix_object,
    na.rm = TRUE
  )
  
  if (!is.finite(max_value) || max_value <= 0) {
    max_value <- 1
  }
  
  
  # Define color intervals
  #_________________________________________________________________
  
  heatmap_breaks <- seq(
    from = min_value,
    to = max_value,
    length.out = length(heatmap_colors) + 1
  )
  
  
  # Define legend values
  #_________________________________________________________________
  
  legend_breaks <- seq(
    from = min_value,
    to = max_value,
    length.out = 5
  )
  
  legend_labels <- formatC(
    legend_breaks,
    format = "f",
    digits = 2
  )
  
  
  # Common heatmap settings
  #_________________________________________________________________
  
  heatmap_arguments <- list(
    mat = matrix_object,
    
    color = heatmap_colors,
    breaks = heatmap_breaks,
    
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    
    # Use the original Bray-Curtis dissimilarities
    clustering_distance_rows = distance_object,
    clustering_distance_cols = distance_object,
    
    clustering_method = "average",
    
    # Equal dimensions produce square cells
    cellwidth = 45,
    cellheight = 45,
    
    # Grey borders distinguish light cells
    border_color = "#A6A6A6",
    
    # Display Bray-Curtis values
    display_numbers = TRUE,
    number_format = "%.2f",
    number_color = "#151515",
    fontsize_number = 8,
    
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    
    angle_col = 45,
    
    legend = TRUE,
    legend_breaks = legend_breaks,
    legend_labels = legend_labels,
    
    # No heatmap title
    silent = FALSE
  )
  
  
  # Save PNG
  #_________________________________________________________________
  
  grDevices::png(
    filename = file.path(
      figures_dir,
      paste0(file_stem, ".png")
    ),
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  
  do.call(
    pheatmap::pheatmap,
    heatmap_arguments
  )
  
  grDevices::dev.off()
  
  
  # Save PDF
  #_________________________________________________________________
  
  grDevices::pdf(
    file = file.path(
      figures_dir,
      paste0(file_stem, ".pdf")
    ),
    width = width,
    height = height,
    bg = "white"
  )
  
  do.call(
    pheatmap::pheatmap,
    heatmap_arguments
  )
  
  grDevices::dev.off()
  
  
  # Save TIFF
  #_________________________________________________________________
  
  grDevices::tiff(
    filename = file.path(
      figures_dir,
      paste0(file_stem, ".tiff")
    ),
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw",
    bg = "white"
  )
  
  do.call(
    pheatmap::pheatmap,
    heatmap_arguments
  )
  
  grDevices::dev.off()
}


# Generate and save Bray-Curtis heatmap
#_________________________________________________________________

save_bray_heatmap_all_formats(
  matrix_object = distance_matrix,
  distance_object = bray_distance,
  file_stem = "cbioportal_gene_frequency_bray_curtis_dissimilarity_heatmap",
  width = 6.5,
  height = 6,
  dpi = 300
)