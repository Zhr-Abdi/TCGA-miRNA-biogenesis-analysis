# =============================================================================
# 14 - Alteration frequency of the miRNA biogenesis pathway in each
#      TCGA cancer type (stacked bar plot and Supplementary Table)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# INPUT   Data/cbioportal/TCGA_mutations_in_each_cancer.txt
#         (exported manually from cBioPortal for the 16-gene query; see README)
#
# OUTPUT  03_TCGA_mutation/combined_results/
#           TCGA_mutation_alteration_frequency_each_cancer.csv
#           TCGA_mutation_alteration_frequency_table.txt
#         Figures/03_TCGA_mutation/
#           TCGA_mutation_alteration_frequency_stacked_bar.{png,tiff,pdf}
#
# REQUIREMENTS
#   R >= 4.0, dplyr, tidyr, readr, ggplot2
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/14_TCGA_alterations_by_cancer.R"
# =============================================================================


library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)


# Define project and output directories
#_________________________________________________________________

project_dir <- getwd()

input_file <- file.path(
  project_dir,
  "Data",
  "cbioportal",
  "TCGA_mutations_in_each_cancer.txt"
)

figure_directory <- file.path(
  project_dir,
  "Figures",
  "03_TCGA_mutation"
)

table_directory <- file.path(
  project_dir,
  "03_TCGA_mutation",
  "combined_results"
)

dir.create(
  figure_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  table_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop(
    "Input file was not found:\n",
    input_file,
    "\nSet the working directory to the project root before running the script."
  )
}


# Define cancer labels and display order
#_________________________________________________________________

cancer_type_map <- c(
  "Bladder Urothelial Carcinoma (TCGA, Firehose Legacy)" = "BLCA",
  "Breast Invasive Carcinoma (TCGA, Firehose Legacy)" = "BRCA",
  "Colorectal Adenocarcinoma (TCGA, Firehose Legacy)" = "COAD",
  "Esophageal Carcinoma (TCGA, Firehose Legacy)" = "ESCA",
  "Glioblastoma Multiforme (TCGA, Firehose Legacy)" = "GBM",
  "Kidney Renal Clear Cell Carcinoma (TCGA, Firehose Legacy)" = "KIRC",
  "Liver Hepatocellular Carcinoma (TCGA, Firehose Legacy)" = "LIHC",
  "Lung Adenocarcinoma (TCGA, Firehose Legacy)" = "LUAD",
  "Lung Squamous Cell Carcinoma (TCGA, Firehose Legacy)" = "LUSC",
  "Prostate Adenocarcinoma (TCGA, Firehose Legacy)" = "PRAD",
  "Stomach Adenocarcinoma (TCGA, Firehose Legacy)" = "STAD",
  "Thyroid Carcinoma (TCGA, Firehose Legacy)" = "THCA",
  "Uterine Corpus Endometrial Carcinoma (TCGA, Firehose Legacy)" = "UCEC"
)

cancer_type_levels <- c(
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


# Map raw alteration labels to final labels
#_________________________________________________________________

alteration_type_map <- c(
  "amp" = "Amplification",
  "homdel" = "Deep deletion",
  "multiple" = "Multiple alterations",
  "mutated" = "Point mutation"
)

alteration_type_levels <- c(
  "Amplification",
  "Deep deletion",
  "Multiple alterations",
  "Point mutation"
)


# Define alteration colors
#_________________________________________________________________

alteration_colors <- c(
  "Amplification" = "#40B3A2",
  "Deep deletion" = "#F2C94C",
  "Multiple alterations" = "#2D9CDB",
  "Point mutation" = "#EB5757"
)


# Read and validate the raw cBioPortal table
#_________________________________________________________________

tcga_raw <- read_tsv(
  input_file,
  show_col_types = FALSE,
  trim_ws = TRUE
)

required_columns <- c(
  "Cancer Study",
  "Alteration Frequency",
  "Alteration Type",
  "Alteration Count"
)

missing_columns <- setdiff(
  required_columns,
  names(tcga_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "The following required columns are missing: ",
    paste(missing_columns, collapse = ", ")
  )
}

unknown_cancers <- setdiff(
  unique(tcga_raw$`Cancer Study`),
  names(cancer_type_map)
)

if (length(unknown_cancers) > 0) {
  stop(
    "The following cancer-study labels are not present in cancer_type_map: ",
    paste(unknown_cancers, collapse = "; ")
  )
}

unknown_alterations <- setdiff(
  unique(tolower(tcga_raw$`Alteration Type`)),
  names(alteration_type_map)
)

if (length(unknown_alterations) > 0) {
  stop(
    "The following alteration labels are not present in alteration_type_map: ",
    paste(unknown_alterations, collapse = ", ")
  )
}


# Convert the raw table to the final long-format table
#_________________________________________________________________

tcga_long <- tcga_raw %>%
  transmute(
    Cancer_Type = unname(
      cancer_type_map[`Cancer Study`]
    ),
    Alteration_Type = unname(
      alteration_type_map[tolower(`Alteration Type`)]
    ),
    Alteration_Frequency = as.numeric(
      `Alteration Frequency`
    ),
    Alteration_Count = as.integer(
      `Alteration Count`
    )
  ) %>%
  group_by(
    Cancer_Type,
    Alteration_Type
  ) %>%
  summarise(
    Alteration_Frequency = sum(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  complete(
    Cancer_Type = cancer_type_levels,
    Alteration_Type = alteration_type_levels,
    fill = list(
      Alteration_Frequency = 0,
      Alteration_Count = 0L
    )
  ) %>%
  mutate(
    Cancer_Type = factor(
      Cancer_Type,
      levels = cancer_type_levels
    ),
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_levels
    )
  ) %>%
  arrange(
    Cancer_Type,
    Alteration_Type
  )


# Save the final tables
# Supplementary Table S3
#_________________________________________________________________

tcga_table_for_export <- tcga_long %>%
  mutate(
    Cancer_Type = as.character(Cancer_Type),
    Alteration_Type = as.character(Alteration_Type)
  )

# Complete analysis-ready table; Alteration_Count is retained for traceability.
write_csv(
  tcga_table_for_export,
  file.path(
    table_directory,
    "TCGA_mutation_alteration_frequency_each_cancer.csv"
  )
)

# Three-column table matching the structure shown in the example image.
write_tsv(
  tcga_table_for_export %>%
    select(
      Cancer_Type,
      Alteration_Type,
      Alteration_Frequency
    ),
  file.path(
    table_directory,
    "TCGA_mutation_alteration_frequency_table.txt"
  )
)


# Create stacked bar plot of alteration frequency by cancer type
#_________________________________________________________________

format_percent_label <- function(x) {
  paste0(
    sub(
      "\\.0$",
      "",
      sprintf("%.1f", x)
    ),
    "%"
  )
}

tcga_label_data <- tcga_long %>%
  group_by(Cancer_Type) %>%
  summarise(
    Total_Alteration_Frequency = sum(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Percent_Label = format_percent_label(
      Total_Alteration_Frequency
    )
  )

p_tcga_stacked_bar <- ggplot(
  tcga_long,
  aes(
    x = Cancer_Type,
    y = Alteration_Frequency,
    fill = Alteration_Type
  )
) +
  geom_col(
    width = 0.8,
    color = "black",
    linewidth = 0.2
  ) +
  geom_text(
    data = tcga_label_data,
    aes(
      x = Cancer_Type,
      y = Total_Alteration_Frequency,
      label = Percent_Label
    ),
    inherit.aes = FALSE,
    vjust = -0.4,
    size = 3.2,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = alteration_colors,
    breaks = alteration_type_levels,
    drop = FALSE,
    name = "Alteration Type"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.12)
    )
  ) +
  labs(
    title = "TCGA",
    x = NULL,
    y = "Alteration Frequency (%)"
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


# Save a ggplot object as PNG, TIFF, and PDF
#_________________________________________________________________

save_ggplot_all_formats <- function(
    plot_object,
    file_stem,
    width,
    height,
    dpi = 600
) {
  ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".png")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".tiff")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    compression = "lzw",
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      figure_directory,
      paste0(file_stem, ".pdf")
    ),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )
}


# Save the stacked bar plot
#_________________________________________________________________

save_ggplot_all_formats(
  plot_object = p_tcga_stacked_bar,
  file_stem = "TCGA_mutation_alteration_frequency_stacked_bar",
  width = 9,
  height = 5.5
)