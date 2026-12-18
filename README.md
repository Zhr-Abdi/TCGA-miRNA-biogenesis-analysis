# Pan-cancer analysis of the microRNA biogenesis pathway

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21544317.svg)](https://doi.org/10.5281/zenodo.21544317)

R code and input data for the analyses reported in:

> Abdi Z. et al. Pan-cancer analysis of the microRNA biogenesis pathway:
> limitation of microRNA diversity by depleted DICER1 and contrasting roles
> of TARBP2. (submitted)

## Contents

The numbered R scripts reproduce the analyses and figures of the manuscript,
from the download of the TCGA data to the final plots. Run them in order; each
reads the outputs of the earlier ones.

**Gene expression**
- `00 - Download TCGA data.R` — downloads gene expression and clinical data
  for the 13 TCGA cancer types from the GDC
- `01 - Run DESeq2 analysis.R` — differential expression, tumor vs normal
- `02 - Heatmap log2FC 16genes 13cancers.R`
- `03 - Plot expression status stacked bars.R`
- `04 - Plot faceted log2FC barplots.R`
- `09 - Stage based expression analysis.R` — expression by clinical stage

**Mature miRNAs and DICER1**
- `05 - TCGA miRNA download and analysis.R` — miRNA counts and differential
  expression, tumor vs normal
- `06 - Plot miRNA volcano Fig2.R`
- `06_plot_miRNA_landscape.R`
- `07 - DICER1 miRNA diversity.R` — DICER1 expression against the diversity of
  the miRNA pool, within tumors
- `08 - plot DICER1 threshold.R`

**Somatic alterations**
- `10 - Process cbioportal TCGA alterations.R`
- `11 - Process cbioportal PCAWG alterations.R`
- `12 - Plot TCGA alteration frequency.R` — per-gene frequencies and the
  Bray–Curtis dissimilarity between alteration profiles
- `13 - Plot PCAWG TCGA comparison.R`
- `14 - TCGA alterations by cancer.R`

**Copy number and expression**
- `15 - Plot expression alteration integration.R`
- `16 - CNV expression correlation.R`

**AGO family and 8q24**
- `17 - AGO family expression and alterations.R`
- `18 - AGO2 neighbor coamplification.R`
- `19 - AGO2 MYC coamplification.R`

## Data

`data/raw/cbioportal/` holds the alteration frequencies per gene, as exported
from cBioPortal, for the TCGA Firehose Legacy studies (13 cancer types, 7,017
profiled samples) and for PCAWG.

Expression data are not stored here. Scripts 00 and 05 retrieve them from the
GDC; the downloaded files and the large result tables are excluded by
`.gitignore`, and running the scripts recreates them.

Putative driver mutations are the OncoKB and Cancer Hotspots annotations
provided by cBioPortal.

## Requirements

R (>= 4.2) and the following packages: TCGAbiolinks, SummarizedExperiment,
DESeq2, org.Hs.eg.db, AnnotationDbi, cBioPortalData, miRBaseConverter,
tidyverse, pheatmap, patchwork, cowplot, ggrepel, ggh4x, vegan, openxlsx.
Bioconductor packages are installed with `BiocManager::install()`.

## Citation and archive

If you use this code, please cite the paper above. A fixed snapshot of this
repository is archived on Zenodo and is the version underlying the published
analyses:

> Abdi Z., Moradi S. Pan-cancer analysis of the microRNA biogenesis pathway.
> Zenodo. https://doi.org/10.5281/zenodo.21544317

The DOI above always resolves to the latest archived version.

## Contact

Zahra Abdi — University of Tehran
Abdi.zhr26@gmail.com
Sharif Moradi — Royan Institute, Tehran, Iran
sh.moradi@royan-rc.ac.ir
