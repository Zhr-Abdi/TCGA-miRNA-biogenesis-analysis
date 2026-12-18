# =============================================================================
# 00 - Download TCGA RNA-seq raw counts for 13 cancer types
#
# Part of: Pan-cancer analysis of the miRNA biogenesis pathway
#
# PURPOSE
#   Download the gene expression quantification files (STAR - Counts) of 13
#   TCGA projects from the NCI Genomic Data Commons (GDC). These files are
#   the input of 01_run_DESeq2_analysis.R.
#
# INPUT   None. The data are open access and are downloaded from the GDC
#         (no token required).
#
# OUTPUT  Data/TCGA_raw_data/          raw GDC files, one folder per project
#         Data/GDC_download_info.txt   download date, GDC data release and
#                                      R session information
#
# REQUIREMENTS
#   R >= 4.0, TCGAbiolinks (Bioconductor)
#     install.packages("BiocManager")
#     BiocManager::install("TCGAbiolinks")
#   Internet connection and enough free disk space (several thousand files,
#   a few MB each).
#
# USAGE
#   Run from the project root directory:
#     Rscript "R scripts/00_download_TCGA_data.R"
#   All paths are relative to the project root and every folder is created
#   by the script, so nothing has to exist beforehand.
# =============================================================================


# Libraries
# -----------------------------------------------------------------------------

library(TCGAbiolinks)


# Settings
# -----------------------------------------------------------------------------

project_dir <- getwd()

# TCGA cancer types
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

# Cancer types to download. Default: all 13.
selected_cancers <- names(cancer_projects)

# To download only one cancer type, use for example:
# selected_cancers <- c("PRAD")
# To download selected cancer types, use for example:
# selected_cancers <- c("COAD", "BRCA", "LIHC")

# Number of files requested from the GDC at a time. Small chunks make the
# download of large projects such as BRCA more robust on slow or unstable
# connections.
FILES_PER_CHUNK <- 50


# Paths
# -----------------------------------------------------------------------------

tcga_data_dir <- file.path(project_dir, "Data", "TCGA_raw_data")
info_file     <- file.path(project_dir, "Data", "GDC_download_info.txt")

dir.create(tcga_data_dir, recursive = TRUE, showWarnings = FALSE)

message("Project directory : ", project_dir)
message("Download directory: ", tcga_data_dir)


# Check selected cancer types
# -----------------------------------------------------------------------------

if (length(selected_cancers) == 0) {
  stop("No cancer type was selected. Please check selected_cancers.")
}

if (!all(selected_cancers %in% names(cancer_projects))) {
  stop("One or more selected cancer codes are not valid. ",
       "Use codes such as PRAD, COAD, BRCA.")
}


# Download TCGA data
# -----------------------------------------------------------------------------
# Files that are already present are not downloaded again, so the script can
# simply be re-run if the connection is interrupted.

for (cancer_code in selected_cancers) {
  
  project_id <- cancer_projects[[cancer_code]]
  
  message("Starting download for: ", project_id)
  
  query <- GDCquery(
    project = project_id,
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    experimental.strategy = "RNA-Seq"
  )
  
  GDCdownload(
    query,
    method = "api",
    directory = tcga_data_dir,
    files.per.chunk = FILES_PER_CHUNK
  )
  
  message("Finished download for: ", project_id)
}


# Record the GDC data release and the R session
# -----------------------------------------------------------------------------
# The GDC updates its data between releases, so the release used for the
# download is saved and should be reported together with the results.

gdc_info <- tryCatch(getGDCInfo(), error = function(e) NULL)

gdc_release <- gdc_info$data_release

if (is.null(gdc_release)) {
  gdc_release <- "not available"
}

writeLines(
  c(
    paste("Download date   :", format(Sys.Date())),
    paste("GDC data release:", gdc_release),
    paste("Cancer types    :", paste(selected_cancers, collapse = ", ")),
    "",
    capture.output(sessionInfo())
  ),
  con = info_file
)

message("\nDone.")
message("GDC data release: ", gdc_release)
message("Info file       : ", info_file)