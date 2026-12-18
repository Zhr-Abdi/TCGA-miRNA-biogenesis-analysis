# =============================================================================
# 11 - Process PCAWG alteration frequencies of 16 miRNA biogenesis genes
#      downloaded from cBioPortal, and plot them (Supplementary Fig. 5B)
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Same processing as script 10, for the PCAWG study. Only the ten PCAWG
#   cancer groups comparable to the TCGA cancer types are kept. Also draws
#   the PCAWG stacked bar plot (% altered per gene) and alteration-type pie
#   chart.
#
# INPUT   Data/cbioportal/PCAWG_alteration_frequency_by_gene/<GENE>.txt
#         Data/cbioportal/PCAWG_cancer_type_detailed_summary.txt
#         (exported manually from cBioPortal; see README)
#
# OUTPUT  04_PCAWG_mutation/combined_results/
#           pcawg_alteration_frequency_long.csv          input of script 13
#           ... summaries, sample sizes, excluded cancer types
#         Figures/04_PCAWG_mutation/
#           pcawg_gene_alteration_counts_stacked_bar.{png,pdf,tiff}
#           pcawg_alteration_type_pie_chart.{png,pdf,tiff}
#
# REQUIREMENTS
#   R >= 4.0, readr, dplyr, tidyr, stringr, purrr, tibble, ggplot2
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/11_process_cbioportal_PCAWG_alterations.R"
# =============================================================================


required_packages <- c(
  "readr",
  "dplyr",
  "tidyr",
  "stringr",
  "purrr",
  "tibble",
  "ggplot2"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop(
    "The following packages are required but not installed: ",
    paste(missing_packages, collapse = ", "),
    "\nPlease install them before running this script."
  )
}

library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)


# 2. Define input and output paths
#_________________________________________________________________

project_dir <- getwd()

input_dir <- file.path(
  project_dir,
  "Data",
  "cbioportal",
  "PCAWG_alteration_frequency_by_gene"
)

sample_size_file <- file.path(
  project_dir,
  "Data",
  "cbioportal",
  "PCAWG_cancer_type_detailed_summary.txt"
)

processed_dir <- file.path(
  project_dir,
  "04_PCAWG_mutation",
  "combined_results"
)

figures_dir <- file.path(
  project_dir,
  "Figures",
  "04_PCAWG_mutation"
)

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 3. Define genes and selected PCAWG cancer types
#_________________________________________________________________

genes_of_interest <- c(
  "DROSHA", "DGCR8", "DICER1", "TARBP2",
  "XPO1", "XPO5",
  "AGO1", "AGO2", "AGO3", "AGO4",
  "TNRC6A", "PRKRA", "GEMIN4",
  "DDX5", "DDX17", "DDX20"
)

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


# Define gene order for plotting
#_________________________________________________________________

gene_order <- c(
  "AGO1", "AGO2", "AGO3", "AGO4",
  "DDX17", "DDX20", "DDX5",
  "DGCR8", "DICER1", "DROSHA",
  "GEMIN4", "PRKRA", "TARBP2",
  "TNRC6A", "XPO1", "XPO5"
)


# Map selected PCAWG cancer groups to comparable TCGA cancers
#_________________________________________________________________

pcawg_tcga_mapping <- tibble(
  Cancer_Type = selected_pcawg_cancers,
  TCGA_Comparable_Cancer = c(
    "BLCA",
    "BRCA",
    "COAD",
    "LUAD/LUSC",
    "UCEC",
    "LIHC",
    "ESCA/STAD",
    "KIRC",
    "PRAD",
    "THCA"
  )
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


# 4. Map detailed cancer categories to selected PCAWG groups
#_________________________________________________________________

pcawg_detailed_cancer_map <- tribble(
  ~Cancer_Type_Detailed, ~Cancer_Type,
  
  # Bladder Cancer
  "Bladder Squamous Cell Carcinoma",
  "Bladder Cancer",
  
  # Breast Cancer
  "Breast Invasive Ductal Carcinoma",
  "Breast Cancer",
  
  "Invasive Breast Carcinoma",
  "Breast Cancer",
  
  "Breast Invasive Lobular Carcinoma",
  "Breast Cancer",
  
  "Breast Invasive Mixed Mucinous Carcinoma",
  "Breast Cancer",
  
  # Colorectal Cancer
  "Colorectal Adenocarcinoma",
  "Colorectal Cancer",
  
  "Mucinous Adenocarcinoma of the Colon and Rectum",
  "Colorectal Cancer",
  
  # Non-Small Cell Lung Cancer
  "Lung Squamous Cell Carcinoma",
  "Non-Small Cell Lung Cancer",
  
  "Lung Adenocarcinoma",
  "Non-Small Cell Lung Cancer",
  
  "Lung Adenocarcinoma In Situ",
  "Non-Small Cell Lung Cancer",
  
  "Ciliated Muconodular Papillary Tumor of the Lung",
  "Non-Small Cell Lung Cancer",
  
  # Uterine Endometrioid Carcinoma
  "Uterine Endometrioid Carcinoma",
  "Uterine Endometrioid Carcinoma",
  
  # Hepatobiliary Cancer
  "Hepatocellular carcinoma",
  "Hepatobiliary Cancer",
  
  "Cholangiocarcinoma",
  "Hepatobiliary Cancer",
  
  "Intracholecystic Papillary Neoplasm",
  "Hepatobiliary Cancer",
  
  "Fibrolamellar Carcinoma",
  "Hepatobiliary Cancer",
  
  # Esophagogastric Cancer
  "Esophageal Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Papillary Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Tubular Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Diffuse Type Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Intestinal Type Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  "Mucinous Stomach Adenocarcinoma",
  "Esophagogastric Cancer",
  
  # Renal Cell Carcinoma
  "Renal Clear Cell Carcinoma",
  "Renal Cell Carcinoma",
  
  "Chromophobe Renal Cell Carcinoma",
  "Renal Cell Carcinoma",
  
  "Papillary Renal Cell Carcinoma",
  "Renal Cell Carcinoma",
  
  # Prostate Cancer
  "Prostate Adenocarcinoma",
  "Prostate Cancer",
  
  # Thyroid Cancer
  "Papillary Thyroid Cancer",
  "Thyroid Cancer",
  
  "Follicular Thyroid Cancer",
  "Thyroid Cancer"
)


# 5. Check alteration-frequency input files
#_________________________________________________________________

input_files <- list.files(
  path = input_dir,
  pattern = "\\.txt$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(input_files) == 0) {
  stop(
    "No .txt files were found in: ",
    input_dir
  )
}

input_gene_names <- input_files %>%
  basename() %>%
  str_remove(regex("\\.txt$", ignore_case = TRUE)) %>%
  str_to_upper()

missing_gene_files <- setdiff(
  genes_of_interest,
  input_gene_names
)

unexpected_gene_files <- setdiff(
  input_gene_names,
  genes_of_interest
)

if (length(missing_gene_files) > 0) {
  stop(
    "The following expected gene files are missing:\n",
    paste(missing_gene_files, collapse = ", "),
    "\n\nExpected file format: GENE.txt, for example AGO2.txt."
  )
}

if (length(unexpected_gene_files) > 0) {
  stop(
    "The following unexpected file names were found:\n",
    paste(unexpected_gene_files, collapse = ", "),
    "\n\nPlease rename files cleanly as GENE.txt, ",
    "for example AGO2.txt, not AGO2(1).txt."
  )
}


# 6. Read and process one PCAWG alteration-frequency file
#_________________________________________________________________

read_pcawg_file <- function(file_path) {
  
  gene_name <- file_path %>%
    basename() %>%
    str_remove(regex("\\.txt$", ignore_case = TRUE)) %>%
    str_to_upper()
  
  df <- read_tsv(
    file = file_path,
    col_types = cols(.default = "c"),
    show_col_types = FALSE,
    trim_ws = TRUE
  )
  
  required_columns <- c(
    "Cancer Type",
    "Alteration Frequency",
    "Alteration Type",
    "Alteration Count"
  )
  
  missing_columns <- setdiff(
    required_columns,
    colnames(df)
  )
  
  if (length(missing_columns) > 0) {
    stop(
      "File ",
      basename(file_path),
      " is missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  df %>%
    transmute(
      Gene = gene_name,
      
      Cancer_Type = str_trim(
        as.character(`Cancer Type`)
      ),
      
      Alteration_Frequency = parse_number(
        as.character(`Alteration Frequency`)
      ),
      
      Alteration_Type_Raw = str_to_lower(
        str_trim(
          as.character(`Alteration Type`)
        )
      ),
      
      Alteration_Count = parse_number(
        as.character(`Alteration Count`)
      ),
      
      Source_File = basename(file_path)
    )
}


# 7. Combine all PCAWG gene files
#_________________________________________________________________

pcawg_raw <- map_dfr(
  input_files,
  read_pcawg_file
)


# Record all available PCAWG cancer types
#_________________________________________________________________

all_pcawg_cancer_types <- pcawg_raw %>%
  distinct(Cancer_Type) %>%
  arrange(Cancer_Type)


# Record excluded PCAWG cancer types
#_________________________________________________________________

excluded_cancer_types <- pcawg_raw %>%
  filter(
    !Cancer_Type %in% selected_pcawg_cancers
  ) %>%
  distinct(
    Gene,
    Cancer_Type
  ) %>%
  arrange(
    Cancer_Type,
    Gene
  )

excluded_cancer_type_summary <- excluded_cancer_types %>%
  count(
    Cancer_Type,
    name = "Number_of_Gene_Files"
  ) %>%
  arrange(Cancer_Type)

write_csv(
  excluded_cancer_type_summary,
  file.path(
    processed_dir,
    "pcawg_excluded_cancer_types.csv"
  )
)


# 8. Keep selected PCAWG cancer types
#_________________________________________________________________

pcawg_selected <- pcawg_raw %>%
  filter(
    Cancer_Type %in% selected_pcawg_cancers
  )


# Check alteration types
#_________________________________________________________________

unexpected_alteration_types <- setdiff(
  unique(pcawg_selected$Alteration_Type_Raw),
  names(alteration_type_map)
)

if (length(unexpected_alteration_types) > 0) {
  stop(
    "Unexpected alteration types were found:\n",
    paste(
      unexpected_alteration_types,
      collapse = ", "
    ),
    "\n\nPlease check the cBioPortal files before continuing."
  )
}


# Standardize alteration types
#_________________________________________________________________

pcawg_selected <- pcawg_selected %>%
  mutate(
    Alteration_Type = unname(
      alteration_type_map[Alteration_Type_Raw]
    )
  ) %>%
  select(
    Gene,
    Cancer_Type,
    Alteration_Type,
    Alteration_Frequency,
    Alteration_Count,
    Source_File
  )


# 9. Read actual sample sizes from cBioPortal summary
#_________________________________________________________________

if (!file.exists(sample_size_file)) {
  stop(
    "The PCAWG cBioPortal sample-size file was not found:\n",
    sample_size_file
  )
}

pcawg_sample_size_raw <- read_tsv(
  file = sample_size_file,
  col_types = cols(.default = "c"),
  show_col_types = FALSE,
  trim_ws = TRUE
)


# Check required sample-size columns
#_________________________________________________________________

required_sample_size_columns <- c(
  "Category",
  "Number of samples"
)

missing_sample_size_columns <- setdiff(
  required_sample_size_columns,
  colnames(pcawg_sample_size_raw)
)

if (length(missing_sample_size_columns) > 0) {
  stop(
    "The PCAWG sample-size summary file is missing these columns: ",
    paste(
      missing_sample_size_columns,
      collapse = ", "
    )
  )
}


# Standardize sample-size table
#_________________________________________________________________

pcawg_sample_size_standardized <- pcawg_sample_size_raw %>%
  transmute(
    Cancer_Type_Detailed = str_trim(
      as.character(Category)
    ),
    
    Number_of_Samples = parse_number(
      as.character(`Number of samples`)
    )
  ) %>%
  left_join(
    pcawg_detailed_cancer_map,
    by = "Cancer_Type_Detailed"
  )


# Record detailed cancer categories that were not selected
#_________________________________________________________________

pcawg_unmapped_detailed_categories <-
  pcawg_sample_size_standardized %>%
  filter(
    is.na(Cancer_Type),
    !is.na(Cancer_Type_Detailed),
    Cancer_Type_Detailed != "NA"
  ) %>%
  select(
    Cancer_Type_Detailed,
    Number_of_Samples
  ) %>%
  arrange(
    desc(Number_of_Samples),
    Cancer_Type_Detailed
  )


# Calculate actual sample size for each selected cancer group
#_________________________________________________________________

pcawg_sample_sizes <- pcawg_sample_size_standardized %>%
  filter(
    !is.na(Cancer_Type),
    Cancer_Type %in% selected_pcawg_cancers
  ) %>%
  group_by(Cancer_Type) %>%
  summarise(
    Total_Samples = sum(
      Number_of_Samples,
      na.rm = TRUE
    ),
    
    Number_of_Detailed_Categories = n(),
    
    .groups = "drop"
  ) %>%
  right_join(
    tibble(
      Cancer_Type = selected_pcawg_cancers
    ),
    by = "Cancer_Type"
  ) %>%
  left_join(
    pcawg_tcga_mapping,
    by = "Cancer_Type"
  ) %>%
  arrange(
    match(
      Cancer_Type,
      selected_pcawg_cancers
    )
  )


# Check sample-size completeness
#_________________________________________________________________

missing_sample_size_cancers <- pcawg_sample_sizes %>%
  filter(
    is.na(Total_Samples)
  )

if (nrow(missing_sample_size_cancers) > 0) {
  print(
    missing_sample_size_cancers
  )
  
  stop(
    "Sample sizes were not found for one or more selected PCAWG cancers."
  )
}

if (any(pcawg_sample_sizes$Total_Samples <= 0)) {
  stop(
    "At least one selected PCAWG cancer has a non-positive sample size."
  )
}


# Display imported sample sizes
#_________________________________________________________________

print(
  pcawg_sample_sizes %>%
    select(
      Cancer_Type,
      TCGA_Comparable_Cancer,
      Total_Samples,
      Number_of_Detailed_Categories
    )
)


# 10. Add missing zero rows
#_________________________________________________________________

all_expected_combinations <- expand_grid(
  Gene = genes_of_interest,
  Cancer_Type = selected_pcawg_cancers,
  Alteration_Type = alteration_type_levels
)

pcawg_long <- all_expected_combinations %>%
  left_join(
    pcawg_selected,
    by = c(
      "Gene",
      "Cancer_Type",
      "Alteration_Type"
    )
  ) %>%
  mutate(
    Alteration_Frequency = replace_na(
      Alteration_Frequency,
      0
    ),
    
    Alteration_Count = as.integer(
      replace_na(
        Alteration_Count,
        0
      )
    ),
    
    Source_File = replace_na(
      Source_File,
      "Added as zero during processing"
    ),
    
    Row_Status = if_else(
      Source_File == "Added as zero during processing",
      
      paste0(
        "Added zero row because absent from ",
        "raw cBioPortal file"
      ),
      
      "Observed in raw cBioPortal file"
    )
  ) %>%
  left_join(
    pcawg_sample_sizes %>%
      select(
        Cancer_Type,
        TCGA_Comparable_Cancer,
        Total_Samples
      ),
    by = "Cancer_Type"
  ) %>%
  mutate(
    Dataset = "PCAWG",
    
    Sample_Size_Source =
      paste0(
        "Directly imported from PCAWG ",
        "cBioPortal cancer-type summary"
      ),
    
    Gene = factor(
      Gene,
      levels = genes_of_interest
    ),
    
    Cancer_Type = factor(
      Cancer_Type,
      levels = selected_pcawg_cancers
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_levels
    )
  ) %>%
  arrange(
    Gene,
    Cancer_Type,
    Alteration_Type
  ) %>%
  select(
    Dataset,
    Gene,
    Cancer_Type,
    TCGA_Comparable_Cancer,
    Alteration_Type,
    Alteration_Frequency,
    Alteration_Count,
    Total_Samples,
    Sample_Size_Source,
    Source_File,
    Row_Status
  )


# 11. Create wide frequency table
#_________________________________________________________________

pcawg_wide_frequency <- pcawg_long %>%
  select(
    Gene,
    Cancer_Type,
    TCGA_Comparable_Cancer,
    Total_Samples,
    Alteration_Type,
    Alteration_Frequency
  ) %>%
  pivot_wider(
    names_from = Alteration_Type,
    values_from = Alteration_Frequency,
    values_fill = 0
  ) %>%
  arrange(
    Gene,
    Cancer_Type
  )


# 12. Create wide alteration-count table
#_________________________________________________________________

pcawg_wide_count <- pcawg_long %>%
  select(
    Gene,
    Cancer_Type,
    TCGA_Comparable_Cancer,
    Total_Samples,
    Alteration_Type,
    Alteration_Count
  ) %>%
  pivot_wider(
    names_from = Alteration_Type,
    values_from = Alteration_Count,
    values_fill = 0
  ) %>%
  arrange(
    Gene,
    Cancer_Type
  )


# 13. Create gene-by-cancer summary
#_________________________________________________________________

pcawg_gene_by_cancer_summary <- pcawg_long %>%
  group_by(
    Gene,
    Cancer_Type,
    TCGA_Comparable_Cancer
  ) %>%
  summarise(
    Total_Alteration_Frequency = sum(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    
    Total_Samples = first(
      Total_Samples
    ),
    
    .groups = "drop"
  )


# 14. Create gene summary
#_________________________________________________________________

pcawg_gene_summary <- pcawg_gene_by_cancer_summary %>%
  group_by(Gene) %>%
  summarise(
    Mean_Alteration_Frequency = mean(
      Total_Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Median_Alteration_Frequency = median(
      Total_Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Maximum_Alteration_Frequency = max(
      Total_Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Total_Alteration_Count = sum(
      Total_Alteration_Count,
      na.rm = TRUE
    ),
    
    Number_of_Cancer_Types = n_distinct(
      Cancer_Type
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    desc(Mean_Alteration_Frequency)
  )


# 15. Create alteration-type summary
#_________________________________________________________________

pcawg_alteration_type_summary <- pcawg_long %>%
  group_by(Alteration_Type) %>%
  summarise(
    Mean_Alteration_Frequency = mean(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Median_Alteration_Frequency = median(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Maximum_Alteration_Frequency = max(
      Alteration_Frequency,
      na.rm = TRUE
    ),
    
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  arrange(
    desc(Total_Alteration_Count)
  )


# 16. Save CSV outputs
#_________________________________________________________________

write_csv(
  pcawg_long,
  file.path(
    processed_dir,
    "pcawg_alteration_frequency_long.csv"
  )
)

write_csv(
  pcawg_wide_frequency,
  file.path(
    processed_dir,
    "pcawg_alteration_frequency_wide_frequency.csv"
  )
)

write_csv(
  pcawg_wide_count,
  file.path(
    processed_dir,
    "pcawg_alteration_frequency_wide_count.csv"
  )
)

write_csv(
  pcawg_gene_by_cancer_summary,
  file.path(
    processed_dir,
    "pcawg_gene_by_cancer_summary.csv"
  )
)

write_csv(
  pcawg_gene_summary,
  file.path(
    processed_dir,
    "pcawg_gene_summary.csv"
  )
)

write_csv(
  pcawg_alteration_type_summary,
  file.path(
    processed_dir,
    "pcawg_alteration_type_summary.csv"
  )
)

write_csv(
  pcawg_sample_sizes,
  file.path(
    processed_dir,
    "pcawg_sample_sizes.csv"
  )
)

write_csv(
  pcawg_unmapped_detailed_categories,
  file.path(
    processed_dir,
    "pcawg_unmapped_detailed_cancer_categories.csv"
  )
)


# 17. Helper function to save ggplot in three formats
#_________________________________________________________________

save_ggplot_all_formats <- function(
    plot_object,
    file_stem,
    width,
    height,
    dpi = 300
) {
  
  png_file <- file.path(
    figures_dir,
    paste0(file_stem, ".png")
  )
  
  pdf_file <- file.path(
    figures_dir,
    paste0(file_stem, ".pdf")
  )
  
  tiff_file <- file.path(
    figures_dir,
    paste0(file_stem, ".tiff")
  )
  
  ggsave(
    filename = png_file,
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  
  ggsave(
    filename = pdf_file,
    plot = plot_object,
    width = width,
    height = height,
    bg = "white"
  )
  
  ggsave(
    filename = tiff_file,
    plot = plot_object,
    width = width,
    height = height,
    dpi = dpi,
    device = "tiff",
    compression = "lzw",
    bg = "white"
  )
}


# 18. Helper function for percentage labels
#_________________________________________________________________

format_percent_label <- function(x) {
  
  ifelse(
    abs(x - round(x)) < 0.05,
    paste0(
      round(x),
      "%"
    ),
    paste0(
      round(x, 1),
      "%"
    )
  )
}


# ============================================================
# Plot 1:
# Stacked bar plot of alteration counts by gene
# ============================================================


# Calculate total sample number across selected PCAWG cancers
#_________________________________________________________________

total_pcawg_samples <- pcawg_long %>%
  distinct(
    Cancer_Type,
    Total_Samples
  ) %>%
  summarise(
    Total_PCAWG_Samples = sum(
      Total_Samples,
      na.rm = TRUE
    )
  ) %>%
  pull(
    Total_PCAWG_Samples
  )


# Prepare alteration counts by gene and alteration type
#_________________________________________________________________

gene_count_data <- pcawg_long %>%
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
      Gene,
      levels = gene_order
    ),
    
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_levels
    )
  )


# Calculate percentage labels for each gene
#_________________________________________________________________

gene_label_data <- pcawg_long %>%
  group_by(Gene) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    
    Overall_Percent =
      100 *
      Total_Alteration_Count /
      total_pcawg_samples,
    
    .groups = "drop"
  ) %>%
  mutate(
    Gene = factor(
      Gene,
      levels = gene_order
    ),
    
    Percent_Label = format_percent_label(
      Overall_Percent
    )
  )


# Create stacked bar plot
#_________________________________________________________________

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
    breaks = alteration_type_levels,
    drop = FALSE,
    name = "Alteration type"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0,
        0.15
      )
    )
  ) +
  labs(
    title = "PCAWG",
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


# Save stacked bar plot
#_________________________________________________________________

save_ggplot_all_formats(
  plot_object = p_stacked_bar,
  file_stem = "pcawg_gene_alteration_counts_stacked_bar",
  width = 8,
  height = 5
)


# ============================================================
# Plot 2:
# Pie chart of alteration-type proportions
# ============================================================


# Prepare pie-chart data
#_________________________________________________________________

pie_data <- pcawg_long %>%
  group_by(Alteration_Type) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Alteration_Type = factor(
      Alteration_Type,
      levels = alteration_type_levels
    )
  ) %>%
  arrange(
    Alteration_Type
  ) %>%
  filter(
    Total_Alteration_Count > 0
  ) %>%
  mutate(
    Percent =
      100 *
      Total_Alteration_Count /
      sum(Total_Alteration_Count),
    
    Label = format_percent_label(
      Percent
    ),
    
    fraction =
      Total_Alteration_Count /
      sum(Total_Alteration_Count),
    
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


# Create pie chart
#_________________________________________________________________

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
    label.size = 0.25,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = alteration_colors,
    breaks = alteration_type_levels,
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


# Save pie chart
#_________________________________________________________________

save_ggplot_all_formats(
  plot_object = p_pie,
  file_stem = "pcawg_alteration_type_pie_chart",
  width = 5,
  height = 5
)