# =============================================================================
# 10 - Process TCGA alteration frequencies of 16 miRNA biogenesis genes
#      downloaded from cBioPortal
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Read the per-gene alteration-frequency files exported from cBioPortal
#   (TCGA, Firehose Legacy studies), standardize cancer and alteration-type
#   labels, add sample sizes from the cBioPortal cancer-type summary, fill
#   absent combinations with zero, and write analysis-ready tables.
#
# INPUT   Data/cbioportal/TCGA_alteration_frequency_by_gene/<GENE>.txt
#         Data/cbioportal/TCGA_cancer_type_detailed_summary.txt
#         (exported manually from cBioPortal; see README)
#
# OUTPUT  03_TCGA_mutation/combined_results/
#           cbioportal_alteration_frequency_long.csv   input of scripts 12, 13
#           cbioportal_gene_summary.csv                 % altered per gene
#           cbioportal_alteration_type_summary.csv      share of each type
#           ... and wide tables, sample sizes, unmapped categories
#
# REQUIREMENTS
#   R >= 4.0, tidyverse
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/10_process_cbioportal_TCGA_alterations.R"
# =============================================================================


required_packages <- c("tidyverse")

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


# Define paths
#_________________________________________________________________

project_dir <- getwd()

raw_dir <- file.path(
  project_dir,
  "Data",
  "cbioportal",
  "TCGA_alteration_frequency_by_gene"
)

sample_size_file <- file.path(
  project_dir,
  "Data",
  "cbioportal",
  "TCGA_cancer_type_detailed_summary.txt"
)

processed_dir <- file.path(
  project_dir,
  "03_TCGA_mutation",
  "combined_results"
)

dir.create(raw_dir,recursive = TRUE,showWarnings = FALSE)
dir.create(processed_dir,recursive = TRUE,showWarnings = FALSE)


# Define genes, cancers, and alteration types
#_________________________________________________________________

genes <- c(
  "DROSHA", "DGCR8", "DICER1", "TARBP2",
  "XPO1", "XPO5",
  "AGO1", "AGO2", "AGO3", "AGO4",
  "TNRC6A", "PRKRA", "GEMIN4",
  "DDX5", "DDX17", "DDX20"
)

cancer_order <- c(
  "BLCA", "BRCA", "COAD", "ESCA", "GBM",
  "KIRC", "LIHC", "LUAD", "LUSC", "PRAD",
  "STAD", "THCA", "UCEC"
)

alteration_type_order <- c(
  "Amplification",
  "Deep deletion",
  "Multiple alterations",
  "Point mutation"
)


# Map cBioPortal cancer-study names to short cancer codes
#_________________________________________________________________

# Note:
# cBioPortal uses "Colorectal Adenocarcinoma (TCGA, Firehose Legacy)".
# Here it is labelled as COAD to match the manuscript figure label.
# The study includes both colon and rectal cancer samples.

cancer_map <- tibble::tribble(
  ~Cancer, ~Cancer_Study,
  "BLCA", "Bladder Urothelial Carcinoma (TCGA, Firehose Legacy)",
  "BRCA", "Breast Invasive Carcinoma (TCGA, Firehose Legacy)",
  "COAD", "Colorectal Adenocarcinoma (TCGA, Firehose Legacy)",
  "ESCA", "Esophageal Carcinoma (TCGA, Firehose Legacy)",
  "GBM",  "Glioblastoma Multiforme (TCGA, Firehose Legacy)",
  "KIRC", "Kidney Renal Clear Cell Carcinoma (TCGA, Firehose Legacy)",
  "LIHC", "Liver Hepatocellular Carcinoma (TCGA, Firehose Legacy)",
  "LUAD", "Lung Adenocarcinoma (TCGA, Firehose Legacy)",
  "LUSC", "Lung Squamous Cell Carcinoma (TCGA, Firehose Legacy)",
  "PRAD", "Prostate Adenocarcinoma (TCGA, Firehose Legacy)",
  "STAD", "Stomach Adenocarcinoma (TCGA, Firehose Legacy)",
  "THCA", "Thyroid Carcinoma (TCGA, Firehose Legacy)",
  "UCEC", "Uterine Corpus Endometrial Carcinoma (TCGA, Firehose Legacy)"
)


# Map cBioPortal alteration-type labels
#_________________________________________________________________

alteration_type_map <- tibble::tribble(
  ~Alteration_Type_Raw, ~Alteration_Type,
  "amp",      "Amplification",
  "homdel",   "Deep deletion",
  "multiple", "Multiple alterations",
  "mutated",  "Point mutation"
)


# Map detailed cBioPortal cancer types to the selected cancer groups
#_________________________________________________________________

# The cBioPortal sample-size summary contains detailed histological
# categories. Related histological subtypes are combined to obtain the
# total number of samples for each selected TCGA cancer group.

detailed_cancer_map <- tibble::tribble(
  ~Cancer_Type_Detailed, ~Cancer,
  
  # BLCA
  "Bladder Urothelial Carcinoma", "BLCA",
  
  # BRCA
  "Breast Invasive Ductal Carcinoma", "BRCA",
  "Breast Invasive Lobular Carcinoma", "BRCA",
  "Breast Mixed Ductal and Lobular Carcinoma", "BRCA",
  "Breast Invasive Mixed Mucinous Carcinoma", "BRCA",
  "Metaplastic Breast Cancer", "BRCA",
  "Breast", "BRCA",
  "Invasive Breast Carcinoma", "BRCA",
  "Paget Disease of the Nipple", "BRCA",
  "Malignant Phyllodes Tumor of the Breast", "BRCA",
  "Solid Papillary Carcinoma of the Breast", "BRCA",
  "Adenoid Cystic Breast Cancer", "BRCA",
  "Breast Invasive Carcinoma, NOS", "BRCA",
  
  # COAD
  "Colon Adenocarcinoma", "COAD",
  "Rectal Adenocarcinoma", "COAD",
  "Mucinous Adenocarcinoma of the Colon and Rectum", "COAD",
  "Colorectal Adenocarcinoma", "COAD",
  
  # ESCA
  "Esophageal Squamous Cell Carcinoma", "ESCA",
  "Esophageal Adenocarcinoma", "ESCA",
  
  # GBM
  "Glioblastoma Multiforme", "GBM",
  
  # KIRC
  "Renal Clear Cell Carcinoma", "KIRC",
  
  # LIHC
  "Hepatocellular Carcinoma", "LIHC",
  "Hepatocellular Carcinoma plus Intrahepatic Cholangiocarcinoma", "LIHC",
  "Fibrolamellar Carcinoma", "LIHC",
  "Liver Cancer, NOS", "LIHC",
  
  # LUAD
  "Lung Adenocarcinoma", "LUAD",
  
  # LUSC
  "Lung Squamous Cell Carcinoma", "LUSC",
  
  # PRAD
  "Prostate Adenocarcinoma", "PRAD",
  
  # STAD
  "Stomach Adenocarcinoma", "STAD",
  "Tubular Stomach Adenocarcinoma", "STAD",
  "Diffuse Type Stomach Adenocarcinoma", "STAD",
  "Mucinous Stomach Adenocarcinoma", "STAD",
  "Signet Ring Cell Carcinoma of the Stomach", "STAD",
  "Papillary Stomach Adenocarcinoma", "STAD",
  
  # THCA
  "Papillary Thyroid Cancer", "THCA",
  "Follicular Thyroid Cancer", "THCA",
  "Thyroid Cancer, NOS", "THCA",
  "Well-Differentiated Thyroid Cancer", "THCA",
  "Poorly Differentiated Thyroid Cancer", "THCA",
  
  # UCEC
  "Uterine Endometrioid Carcinoma", "UCEC",
  "Uterine Serous Carcinoma/Uterine Papillary Serous Carcinoma", "UCEC",
  "Endometrial Carcinoma", "UCEC"
)


# Read one raw cBioPortal alteration file
#_________________________________________________________________

read_cbioportal_file <- function(file_path) {
  
  gene_name <- tools::file_path_sans_ext(
    basename(file_path)
  )
  
  gene_name <- toupper(gene_name)
  
  file_ext <- tolower(
    tools::file_ext(file_path)
  )
  
  delimiter <- ifelse(
    file_ext == "csv",
    ",",
    "\t"
  )
  
  df <- readr::read_delim(
    file = file_path,
    delim = delimiter,
    show_col_types = FALSE,
    trim_ws = TRUE
  )
  
  expected_cols <- c(
    "Cancer Study",
    "Alteration Frequency",
    "Alteration Type",
    "Alteration Count"
  )
  
  missing_cols <- setdiff(
    expected_cols,
    colnames(df)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "The file ",
        basename(file_path),
        " is missing these required columns: ",
        paste(missing_cols, collapse = ", ")
      )
    )
  }
  
  df %>%
    transmute(
      Gene = gene_name,
      Cancer_Study = `Cancer Study`,
      Alteration_Frequency =
        as.numeric(`Alteration Frequency`),
      Alteration_Type_Raw =
        tolower(as.character(`Alteration Type`)),
      Alteration_Count =
        as.numeric(`Alteration Count`),
      Source_File = basename(file_path)
    )
}


# Read all raw gene-level alteration files
#_________________________________________________________________

raw_files <- list.files(
  path = raw_dir,
  pattern = "\\.(txt|csv)$",
  full.names = TRUE,
  ignore.case = TRUE
)

raw_files <- raw_files[
  !grepl(
    "^README",
    basename(raw_files),
    ignore.case = TRUE
  )
]

if (length(raw_files) == 0) {
  stop(
    paste0(
      "No .txt or .csv files were found in: ",
      raw_dir
    )
  )
}

raw_data <- purrr::map_dfr(
  raw_files,
  read_cbioportal_file
)


# Check expected gene files
#_________________________________________________________________

genes_found <- sort(
  unique(raw_data$Gene)
)

missing_genes <- setdiff(
  genes,
  genes_found
)

extra_genes <- setdiff(
  genes_found,
  genes
)

if (length(missing_genes) > 0) {
  warning(
    paste0(
      "These expected genes were not found as raw files: ",
      paste(missing_genes, collapse = ", ")
    )
  )
}

if (length(extra_genes) > 0) {
  warning(
    paste0(
      "These extra gene files were found but are not in ",
      "the predefined gene list: ",
      paste(extra_genes, collapse = ", ")
    )
  )
}


# Standardize cancer names and alteration types
#_________________________________________________________________

raw_joined <- raw_data %>%
  left_join(
    cancer_map,
    by = "Cancer_Study"
  ) %>%
  left_join(
    alteration_type_map,
    by = "Alteration_Type_Raw"
  )


# Check unmapped cancer studies
#_________________________________________________________________

unmapped_studies <- raw_joined %>%
  filter(is.na(Cancer)) %>%
  distinct(Cancer_Study)

if (nrow(unmapped_studies) > 0) {
  print(unmapped_studies)
  
  stop(
    paste0(
      "Some cancer studies were not mapped. ",
      "Please update cancer_map."
    )
  )
}


# Check unmapped alteration types
#_________________________________________________________________

unmapped_alterations <- raw_joined %>%
  filter(is.na(Alteration_Type)) %>%
  distinct(Alteration_Type_Raw)

if (nrow(unmapped_alterations) > 0) {
  print(unmapped_alterations)
  
  stop(
    paste0(
      "Some alteration types were not mapped. ",
      "Please update alteration_type_map."
    )
  )
}


# Retain selected genes and cancer studies
#_________________________________________________________________

raw_standardized <- raw_joined %>%
  filter(Gene %in% genes) %>%
  filter(Cancer %in% cancer_order)


# Read actual sample sizes from the cBioPortal summary file
#_________________________________________________________________

if (!file.exists(sample_size_file)) {
  stop(
    paste0(
      "The cBioPortal sample-size summary file was not found: ",
      sample_size_file
    )
  )
}

sample_size_raw <- readr::read_delim(
  file = sample_size_file,
  delim = "\t",
  show_col_types = FALSE,
  trim_ws = TRUE
)


# Check required columns in the sample-size summary
#_________________________________________________________________

expected_sample_size_cols <- c(
  "Category",
  "Number of samples"
)

missing_sample_size_cols <- setdiff(
  expected_sample_size_cols,
  colnames(sample_size_raw)
)

if (length(missing_sample_size_cols) > 0) {
  stop(
    paste0(
      "The sample-size summary file is missing these columns: ",
      paste(missing_sample_size_cols, collapse = ", ")
    )
  )
}


# Standardize detailed sample-size information
#_________________________________________________________________

sample_size_standardized <- sample_size_raw %>%
  transmute(
    Cancer_Type_Detailed = trimws(
      as.character(Category)
    ),
    Number_of_Samples = readr::parse_number(
      as.character(`Number of samples`)
    )
  ) %>%
  left_join(
    detailed_cancer_map,
    by = "Cancer_Type_Detailed"
  )


# Report detailed categories not used in the selected cancer groups
#_________________________________________________________________

unmapped_detailed_categories <- sample_size_standardized %>%
  filter(
    is.na(Cancer),
    !is.na(Cancer_Type_Detailed),
    Cancer_Type_Detailed != "NA"
  ) %>%
  select(
    Cancer_Type_Detailed,
    Number_of_Samples
  )

if (nrow(unmapped_detailed_categories) > 0) {
  message(
    paste0(
      "The following detailed categories were not assigned ",
      "to the selected cancer groups:"
    )
  )
  
  print(unmapped_detailed_categories)
}


# Calculate actual sample size for each selected cancer
#_________________________________________________________________

sample_sizes <- sample_size_standardized %>%
  filter(
    !is.na(Cancer),
    Cancer %in% cancer_order
  ) %>%
  group_by(Cancer) %>%
  summarise(
    Total_Samples = sum(
      Number_of_Samples,
      na.rm = TRUE
    ),
    Number_of_Detailed_Categories = n(),
    .groups = "drop"
  ) %>%
  left_join(
    cancer_map,
    by = "Cancer"
  ) %>%
  arrange(
    match(Cancer, cancer_order)
  )


# Check that all selected cancers have sample-size information
#_________________________________________________________________

missing_sample_size_cancers <- setdiff(
  cancer_order,
  sample_sizes$Cancer
)

if (length(missing_sample_size_cancers) > 0) {
  stop(
    paste0(
      "Sample sizes were not found for these cancers: ",
      paste(
        missing_sample_size_cancers,
        collapse = ", "
      )
    )
  )
}

if (any(is.na(sample_sizes$Total_Samples))) {
  stop(
    "At least one selected cancer has a missing sample size."
  )
}

if (any(sample_sizes$Total_Samples <= 0)) {
  stop(
    "At least one selected cancer has a non-positive sample size."
  )
}


# Display imported sample sizes
#_________________________________________________________________

print(
  sample_sizes %>%
    select(
      Cancer,
      Cancer_Study,
      Total_Samples,
      Number_of_Detailed_Categories
    )
)


# Create complete gene × cancer × alteration-type grid
#_________________________________________________________________

# This step adds missing zero rows.
# For example, if multiple alterations are absent from a raw
# cBioPortal file, they are added here as zero.

complete_grid <- tidyr::expand_grid(
  Gene = genes,
  Cancer = cancer_order,
  Alteration_Type = alteration_type_order
) %>%
  left_join(
    cancer_map,
    by = "Cancer"
  )


# Create processed long-format table
#_________________________________________________________________

processed_long <- complete_grid %>%
  left_join(
    raw_standardized %>%
      select(
        Gene,
        Cancer,
        Cancer_Study,
        Alteration_Type,
        Alteration_Frequency,
        Alteration_Count,
        Source_File
      ),
    by = c(
      "Gene",
      "Cancer",
      "Cancer_Study",
      "Alteration_Type"
    )
  ) %>%
  left_join(
    sample_sizes %>%
      select(
        Cancer,
        Cancer_Study,
        Total_Samples
      ),
    by = c(
      "Cancer",
      "Cancer_Study"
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
    ),
    Sample_Size_Source =
      "Directly imported from cBioPortal cancer-type summary",
    Source = "cBioPortal"
  ) %>%
  arrange(
    match(Gene, genes),
    match(Cancer, cancer_order),
    match(
      Alteration_Type,
      alteration_type_order
    )
  )


# Create wide frequency table
#_________________________________________________________________

processed_wide_frequency <- processed_long %>%
  select(
    Gene,
    Cancer,
    Cancer_Study,
    Total_Samples,
    Alteration_Type,
    Alteration_Frequency
  ) %>%
  pivot_wider(
    names_from = Alteration_Type,
    values_from = Alteration_Frequency
  ) %>%
  arrange(
    match(Gene, genes),
    match(Cancer, cancer_order)
  )


# Create wide alteration-count table
#_________________________________________________________________

processed_wide_count <- processed_long %>%
  select(
    Gene,
    Cancer,
    Cancer_Study,
    Total_Samples,
    Alteration_Type,
    Alteration_Count
  ) %>%
  pivot_wider(
    names_from = Alteration_Type,
    values_from = Alteration_Count
  ) %>%
  arrange(
    match(Gene, genes),
    match(Cancer, cancer_order)
  )


# Calculate total number of unique study samples
#_________________________________________________________________

total_tcga_samples <- sample_sizes %>%
  summarise(
    Total_TCGA_Samples = sum(
      Total_Samples,
      na.rm = TRUE
    )
  ) %>%
  pull(Total_TCGA_Samples)


# Create gene summary
#_________________________________________________________________

gene_summary <- processed_long %>%
  group_by(Gene) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    Total_TCGA_Samples = total_tcga_samples,
    Overall_Alteration_Frequency_Percent =
      100 *
      Total_Alteration_Count /
      Total_TCGA_Samples,
    .groups = "drop"
  ) %>%
  arrange(
    match(Gene, genes)
  )


# Create alteration-type summary
#_________________________________________________________________

alteration_type_summary <- processed_long %>%
  group_by(Alteration_Type) %>%
  summarise(
    Total_Alteration_Count = sum(
      Alteration_Count,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Percent_of_All_Alterations =
      100 *
      Total_Alteration_Count /
      sum(Total_Alteration_Count)
  ) %>%
  arrange(
    match(
      Alteration_Type,
      alteration_type_order
    )
  )


# Save processed long-format table
#_________________________________________________________________

readr::write_csv(
  processed_long,
  file.path(
    processed_dir,
    "cbioportal_alteration_frequency_long.csv"
  ),
  na = ""
)


# Save wide frequency table
#_________________________________________________________________

readr::write_csv(
  processed_wide_frequency,
  file.path(
    processed_dir,
    "cbioportal_alteration_frequency_wide_frequency.csv"
  ),
  na = ""
)


# Save wide alteration-count table
#_________________________________________________________________

readr::write_csv(
  processed_wide_count,
  file.path(
    processed_dir,
    "cbioportal_alteration_frequency_wide_count.csv"
  ),
  na = ""
)


# Save directly imported sample sizes
#_________________________________________________________________

readr::write_csv(
  sample_sizes,
  file.path(
    processed_dir,
    "cbioportal_tcga_sample_sizes.csv"
  ),
  na = ""
)


# Save gene summary
#_________________________________________________________________

readr::write_csv(
  gene_summary,
  file.path(
    processed_dir,
    "cbioportal_gene_summary.csv"
  ),
  na = ""
)


# Save alteration-type summary
#_________________________________________________________________

readr::write_csv(
  alteration_type_summary,
  file.path(
    processed_dir,
    "cbioportal_alteration_type_summary.csv"
  ),
  na = ""
)


# Save unmapped detailed cancer categories for documentation
#_________________________________________________________________

readr::write_csv(
  unmapped_detailed_categories,
  file.path(
    processed_dir,
    "cbioportal_unmapped_detailed_cancer_categories.csv"
  ),
  na = ""
)