# =============================================================================
# 13 - Compare gene-level alteration frequencies between PCAWG and TCGA
#      (Supplementary Fig. 5C)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   TCGA cancer types are mapped to the ten comparable PCAWG cancer groups
#   (GBM has no PCAWG counterpart and is excluded). For each dataset, the
#   overall alteration frequency of each gene is
#     total alteration count / total number of samples (each study counted once).
#   The two gene-level profiles are compared with Pearson and Spearman
#   correlation and drawn as a back-to-back bar plot.
#   Note: PCAWG partly overlaps with TCGA, so the datasets are not independent.
#
# INPUT   03_TCGA_mutation/combined_results/cbioportal_alteration_frequency_long.csv
#         04_PCAWG_mutation/combined_results/pcawg_alteration_frequency_long.csv
#         (produced by scripts 10 and 11)
#
# OUTPUT  04_PCAWG_mutation/combined_results/
#           tcga_pcawg_gene_alteration_frequency_summary.csv
#           tcga_pcawg_concordance.csv               Pearson / Spearman
#           ... mapping and sample-size checks
#         Figures/04_PCAWG_mutation/
#           pcawg_tcga_back_to_back_gene_alteration_frequency.{png,pdf,tiff}
#
# REQUIREMENTS
#   R >= 4.0, tidyverse, ggh4x
#
# USAGE
#   Run from the project root directory, after scripts 10 and 11:
#     Rscript "R scripts/13_plot_PCAWG_TCGA_comparison.R"
# =============================================================================


required_packages <- c(
  "tidyverse",
  "ggh4x"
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
library(ggh4x)


# Define paths
#_________________________________________________________________

project_dir <- getwd()

pcawg_file <- file.path(
  project_dir,
  "04_PCAWG_mutation",
  "combined_results",
  "pcawg_alteration_frequency_long.csv"
)

tcga_file <- file.path(
  project_dir,
  "03_TCGA_mutation",
  "combined_results",
  "cbioportal_alteration_frequency_long.csv"
)

figures_dir <- file.path(
  project_dir,
  "Figures",
  "04_PCAWG_mutation"
)

tables_dir <- file.path(
  project_dir,
  "04_PCAWG_mutation",
  "combined_results"
)

dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  tables_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Check input files
#_________________________________________________________________

if (!file.exists(pcawg_file)) {
  stop(
    "PCAWG processed file was not found:\n",
    pcawg_file
  )
}

if (!file.exists(tcga_file)) {
  stop(
    "TCGA processed file was not found:\n",
    tcga_file
  )
}


# Define gene order
#_________________________________________________________________

gene_order <- c(
  "AGO1", "AGO2", "AGO3", "AGO4",
  "DDX17", "DDX20", "DDX5",
  "DGCR8", "DICER1", "DROSHA",
  "GEMIN4", "PRKRA", "TARBP2",
  "TNRC6A", "XPO1", "XPO5"
)


# Define comparable cancer groups
#_________________________________________________________________

selected_pcawg_cancers <- c(
  "Bladder Cancer",
  "Breast Cancer",
  "Colorectal Cancer",
  "Non-Small Cell Lung Cancer",
  "Uterine Endometrioid Carcinoma",
  "Hepatobiliary Cancer",
  "Esophagogastric Cancer",
  "Renal Cell Carcinoma",
  "Prostate Cancer",
  "Thyroid Cancer"
)


# Define alteration type order
#_________________________________________________________________

alteration_type_order <- c(
  "Amplification",
  "Deep deletion",
  "Multiple alterations",
  "Point mutation"
)


# Define study colors
#_________________________________________________________________

study_colors <- c(
  "PCAWG" = "#40B3A2",
  "TCGA" = "#F2C94C"
)


# Helper function to save ggplot in three formats
#_________________________________________________________________

save_ggplot_all_formats <- function(
    plot_object,
    file_stem,
    width,
    height,
    dpi = 300
) {
  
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


# Helper function for numeric labels
#_________________________________________________________________

format_number_label <- function(x) {
  
  ifelse(
    abs(x - round(x)) < 0.05,
    as.character(
      round(x)
    ),
    as.character(
      round(x, 1)
    )
  )
}


# Normalize alteration type names
#_________________________________________________________________

normalize_alteration_type <- function(x) {
  
  x_clean <- str_to_lower(
    str_trim(
      as.character(x)
    )
  )
  
  case_when(
    x_clean %in% c(
      "amp",
      "amplification"
    ) ~ "Amplification",
    
    x_clean %in% c(
      "homdel",
      "deep deletion",
      "deep_deletion"
    ) ~ "Deep deletion",
    
    x_clean %in% c(
      "multiple",
      "multiple alterations"
    ) ~ "Multiple alterations",
    
    x_clean %in% c(
      "mutated",
      "mutation",
      "point mutation",
      "point mutations"
    ) ~ "Point mutation",
    
    TRUE ~ as.character(x)
  )
}


# Standardize processed TCGA and PCAWG tables
#_________________________________________________________________

normalize_cbioportal_table <- function(
    df,
    dataset_name
) {
  
  names(df) <- names(df) %>%
    str_replace_all(
      "\\s+",
      "_"
    )
  
  cancer_col <- intersect(
    c(
      "Cancer",
      "Cancer_Type",
      "Cancer_Study"
    ),
    names(df)
  )
  
  if (length(cancer_col) == 0) {
    stop(
      "No cancer column was found in ",
      dataset_name,
      ". Expected one of: Cancer, Cancer_Type, Cancer_Study."
    )
  }
  
  required_cols <- c(
    "Gene",
    "Alteration_Frequency",
    "Alteration_Type",
    "Alteration_Count",
    "Total_Samples"
  )
  
  missing_cols <- setdiff(
    required_cols,
    names(df)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in ",
      dataset_name,
      " table: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  df %>%
    transmute(
      Dataset = dataset_name,
      
      Gene = as.character(
        .data[["Gene"]]
      ),
      
      Cancer_Label = as.character(
        .data[[cancer_col[1]]]
      ),
      
      Alteration_Type = normalize_alteration_type(
        .data[["Alteration_Type"]]
      ),
      
      Alteration_Frequency = parse_number(
        as.character(
          .data[["Alteration_Frequency"]]
        )
      ),
      
      Alteration_Count = parse_number(
        as.character(
          .data[["Alteration_Count"]]
        )
      ),
      
      Total_Samples = parse_number(
        as.character(
          .data[["Total_Samples"]]
        )
      )
    )
}


# Map TCGA cancers to PCAWG-comparable cancer groups
#_________________________________________________________________

map_tcga_to_common_cancer <- function(x) {
  
  x_clean <- str_to_lower(
    as.character(x)
  )
  
  case_when(
    str_detect(
      x_clean,
      "bladder|blca"
    ) ~ "Bladder Cancer",
    
    str_detect(
      x_clean,
      "breast|brca"
    ) ~ "Breast Cancer",
    
    str_detect(
      x_clean,
      "colon|colorectal|coad|read"
    ) ~ "Colorectal Cancer",
    
    str_detect(
      x_clean,
      paste0(
        "lung adenocarcinoma|lung squamous|",
        "non-small cell lung|luad|lusc"
      )
    ) ~ "Non-Small Cell Lung Cancer",
    
    str_detect(
      x_clean,
      "uterine|endometrioid|endometrial|ucec"
    ) ~ "Uterine Endometrioid Carcinoma",
    
    str_detect(
      x_clean,
      "liver|hepatocellular|hepatobiliary|lihc"
    ) ~ "Hepatobiliary Cancer",
    
    str_detect(
      x_clean,
      paste0(
        "esophageal|esophagus|gastric|stomach|",
        "esophagogastric|esca|stad"
      )
    ) ~ "Esophagogastric Cancer",
    
    str_detect(
      x_clean,
      "kidney|renal|kirc"
    ) ~ "Renal Cell Carcinoma",
    
    str_detect(
      x_clean,
      "prostate|prad"
    ) ~ "Prostate Cancer",
    
    str_detect(
      x_clean,
      "thyroid|thca"
    ) ~ "Thyroid Cancer",
    
    TRUE ~ NA_character_
  )
}


# Read processed data
#_________________________________________________________________

pcawg_raw <- readr::read_csv(
  pcawg_file,
  show_col_types = FALSE
)

tcga_raw <- readr::read_csv(
  tcga_file,
  show_col_types = FALSE
)


# Standardize processed data
#_________________________________________________________________

pcawg_data <- normalize_cbioportal_table(
  pcawg_raw,
  "PCAWG"
)

tcga_data <- normalize_cbioportal_table(
  tcga_raw,
  "TCGA"
)


# Check alteration type names
#_________________________________________________________________

unexpected_pcawg_types <- setdiff(
  unique(pcawg_data$Alteration_Type),
  alteration_type_order
)

unexpected_tcga_types <- setdiff(
  unique(tcga_data$Alteration_Type),
  alteration_type_order
)

if (length(unexpected_pcawg_types) > 0) {
  stop(
    "Unexpected PCAWG alteration types found: ",
    paste(
      unexpected_pcawg_types,
      collapse = ", "
    )
  )
}

if (length(unexpected_tcga_types) > 0) {
  stop(
    "Unexpected TCGA alteration types found: ",
    paste(
      unexpected_tcga_types,
      collapse = ", "
    )
  )
}


# Keep selected PCAWG cancers
#_________________________________________________________________

pcawg_common <- pcawg_data %>%
  filter(
    Gene %in% gene_order,
    Cancer_Label %in% selected_pcawg_cancers
  ) %>%
  mutate(
    Common_Cancer = Cancer_Label,
    
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Common_Cancer = factor(
      Common_Cancer,
      levels = selected_pcawg_cancers
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_order
    )
  )


# Map TCGA cancers to comparable cancer groups
#_________________________________________________________________

tcga_common <- tcga_data %>%
  filter(
    Gene %in% gene_order
  ) %>%
  mutate(
    Common_Cancer = map_tcga_to_common_cancer(
      Cancer_Label
    )
  ) %>%
  filter(
    !is.na(Common_Cancer),
    Common_Cancer %in% selected_pcawg_cancers
  ) %>%
  mutate(
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Common_Cancer = factor(
      Common_Cancer,
      levels = selected_pcawg_cancers
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_order
    )
  )


# Save TCGA-to-PCAWG cancer mapping check
#_________________________________________________________________

tcga_mapping_check <- tcga_data %>%
  distinct(
    Cancer_Label
  ) %>%
  mutate(
    Mapped_Common_Cancer =
      map_tcga_to_common_cancer(
        Cancer_Label
      ),
    
    Included_in_Comparison =
      !is.na(
        Mapped_Common_Cancer
      )
  ) %>%
  arrange(
    desc(
      Included_in_Comparison
    ),
    Cancer_Label
  )

write_csv(
  tcga_mapping_check,
  file.path(
    tables_dir,
    "tcga_to_pcawg_cancer_mapping_check.csv"
  )
)


# Combine common PCAWG and TCGA data
#_________________________________________________________________

combined_common <- bind_rows(
  pcawg_common,
  tcga_common
) %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c(
        "PCAWG",
        "TCGA"
      )
    ),
    
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Common_Cancer = factor(
      Common_Cancer,
      levels = selected_pcawg_cancers
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_order
    )
  )


# Check sample sizes
#_________________________________________________________________

sample_size_check <- combined_common %>%
  distinct(
    Dataset,
    Cancer_Label,
    Common_Cancer,
    Total_Samples
  ) %>%
  arrange(
    Dataset,
    Common_Cancer,
    Cancer_Label
  )

write_csv(
  sample_size_check,
  file.path(
    tables_dir,
    "tcga_pcawg_common_cancer_sample_size_check.csv"
  )
)

missing_sample_sizes <- sample_size_check %>%
  filter(
    is.na(Total_Samples)
  )

if (nrow(missing_sample_sizes) > 0) {
  
  print(
    missing_sample_sizes
  )
  
  stop(
    "Sample sizes are missing for one or more cancer studies."
  )
}


# Check whether each cancer study has one sample-size value
#_________________________________________________________________

inconsistent_sample_sizes <- combined_common %>%
  distinct(
    Dataset,
    Cancer_Label,
    Total_Samples
  ) %>%
  count(
    Dataset,
    Cancer_Label,
    name = "Number_of_Sample_Size_Values"
  ) %>%
  filter(
    Number_of_Sample_Size_Values > 1
  )

if (nrow(inconsistent_sample_sizes) > 0) {
  
  print(
    inconsistent_sample_sizes
  )
  
  stop(
    "At least one cancer study has more than one Total_Samples value."
  )
}


# Calculate total sample size for each dataset
#_________________________________________________________________

# Each cancer study appears in many rows because the data include
# multiple genes and alteration types.
#
# distinct() ensures that the sample size of each original cancer
# study is counted only once.

study_sample_sizes <- combined_common %>%
  distinct(
    Dataset,
    Cancer_Label,
    Total_Samples
  ) %>%
  group_by(
    Dataset
  ) %>%
  summarise(
    Total_Study_Samples = sum(
      Total_Samples,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

write_csv(
  study_sample_sizes,
  file.path(
    tables_dir,
    "tcga_pcawg_total_sample_sizes.csv"
  )
)


# Check total sample sizes
#_________________________________________________________________

missing_total_sample_sizes <- study_sample_sizes %>%
  filter(
    is.na(Total_Study_Samples) |
      Total_Study_Samples <= 0
  )

if (nrow(missing_total_sample_sizes) > 0) {
  
  print(
    missing_total_sample_sizes
  )
  
  stop(
    "The total sample size is missing or zero for one or more datasets."
  )
}


# Calculate gene alteration frequency for each dataset
#_________________________________________________________________

study_gene_summary <- combined_common %>%
  group_by(
    Dataset,
    Gene
  ) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(
    study_sample_sizes,
    by = "Dataset"
  ) %>%
  mutate(
    Overall_Alteration_Frequency =
      100 *
      Total_Alteration_Count /
      Total_Study_Samples
  ) %>%
  arrange(
    Dataset,
    Gene
  )

write_csv(
  study_gene_summary,
  file.path(
    tables_dir,
    "tcga_pcawg_gene_alteration_frequency_summary.csv"
  )
)



# Concordance of the gene-level profiles between PCAWG and TCGA
#_________________________________________________________________

concordance_wide <- study_gene_summary %>%
  select(Dataset, Gene, Overall_Alteration_Frequency) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = Overall_Alteration_Frequency
  )

pearson_test <- cor.test(
  concordance_wide$PCAWG,
  concordance_wide$TCGA,
  method = "pearson"
)

spearman_test <- suppressWarnings(
  cor.test(
    concordance_wide$PCAWG,
    concordance_wide$TCGA,
    method = "spearman"
  )
)

concordance <- tibble(
  Statistic = c("Pearson r", "Spearman rho"),
  Estimate  = c(unname(pearson_test$estimate), unname(spearman_test$estimate)),
  P_Value   = c(pearson_test$p.value, spearman_test$p.value),
  N_Genes   = nrow(concordance_wide)
)

write_csv(
  concordance,
  file.path(
    tables_dir,
    "tcga_pcawg_concordance.csv"
  )
)

cat("\n=== PCAWG vs TCGA gene-level concordance ===\n")
print(as.data.frame(concordance), digits = 3)


# ============================================================
# Back-to-back PCAWG vs TCGA gene alteration frequency plot
# ============================================================

comparison_plot_data <- study_gene_summary %>%
  mutate(
    Dataset = factor(
      Dataset,
      levels = c(
        "PCAWG",
        "TCGA"
      )
    ),
    
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Frequency_Label = format_number_label(
      Overall_Alteration_Frequency
    )
  )


# Define a common x-axis limit
#_________________________________________________________________

max_frequency <- max(
  comparison_plot_data$Overall_Alteration_Frequency,
  na.rm = TRUE
)

if (
  is.na(max_frequency) ||
  max_frequency <= 0
) {
  stop(
    "Maximum alteration frequency is missing or zero."
  )
}

axis_limit <- ceiling(
  (
    max_frequency *
      1.15
  ) / 5
) * 5

label_offset <- axis_limit * 0.025


# Define label positions
#_________________________________________________________________

comparison_plot_data <- comparison_plot_data %>%
  mutate(
    Label_X =
      Overall_Alteration_Frequency +
      label_offset,
    
    Label_Hjust = if_else(
      Dataset == "PCAWG",
      1,
      0
    )
  )


# Create comparison plot
#_________________________________________________________________

p_comparison <- ggplot(
  comparison_plot_data,
  aes(
    x = Overall_Alteration_Frequency,
    y = forcats::fct_rev(Gene),
    fill = Dataset
  )
) +
  geom_col(
    width = 0.75,
    color = "black",
    linewidth = 0.15
  ) +
  geom_text(
    aes(
      x = Label_X,
      label = Frequency_Label,
      hjust = Label_Hjust
    ),
    size = 3.5,
    color = "black",
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ Dataset,
    scales = "free_x",
    nrow = 1
  ) +
  ggh4x::facetted_pos_scales(
    x = list(
      scale_x_reverse(
        limits = c(
          axis_limit,
          0
        ),
        labels = function(x) {
          format_number_label(
            abs(x)
          )
        },
        expand = expansion(
          mult = c(
            0,
            0
          )
        )
      ),
      
      scale_x_continuous(
        limits = c(
          0,
          axis_limit
        ),
        labels = function(x) {
          format_number_label(
            abs(x)
          )
        },
        expand = expansion(
          mult = c(
            0,
            0
          )
        )
      )
    )
  ) +
  scale_fill_manual(
    values = study_colors,
    breaks = c(
      "PCAWG",
      "TCGA"
    ),
    drop = FALSE,
    name = "Study"
  ) +
  labs(
    x = "Alteration frequency (%)",
    y = NULL
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      color = "black"
    ),
    
    strip.text.x = element_text(
      size = 12,
      color = "black",
      face = "bold"
    ),
    
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 11,
      color = "black",
      face = "bold"
    ),
    
    axis.title.x = element_text(
      size = 14,
      color = "black",
      face = "bold"
    ),
    
    axis.title.y = element_blank(),
    
    legend.position = "right",
    
    legend.title = element_text(
      size = 13,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.spacing.x = grid::unit(
      1.2,
      "lines"
    ),
    
    plot.margin = margin(
      5,
      10,
      5,
      5
    )
  )


# Save comparison plot
#_________________________________________________________________

save_ggplot_all_formats(
  plot_object = p_comparison,
  file_stem =
    "pcawg_tcga_back_to_back_gene_alteration_frequency",
  width = 11.5,
  height = 6
)