# DSAD vs EOAD: pseudobulk reanalysis of GSE284141
# CBIO-7102. Run from the project folder with `pixi run reproduce`.
# --------------------------------------------------------------------------
# 00  Setup: packages, seed, paths
# --------------------------------------------------------------------------
# Packages come from the Pixi environment (pixi.toml). The raw data are
# downloaded and checked by scripts/download_data.R before this runs.

library(Seurat)
library(edgeR)
library(ggplot2)
library(readxl)

set.seed(1)

# Raw data, read-only
GEO  <- "data/raw/geo"
SUPP <- "data/raw/supplementary"
BULK <- "data/raw/bulk"
PROT_META <- "metadata/sample_metadata.csv"

# Results
OUT <- "results"
DE  <- file.path(OUT, "de")                  # pseudobulk + edgeR outputs
QCR <- file.path(OUT, "qc")                  # QC tables
FIG <- file.path(DE, "figures")              # paper-style figures
folder <- file.path(OUT, "proteomics")       # the proteomics sections write here
for (p_ in c(OUT, DE, QCR, FIG, file.path(folder, "figures"),
             file.path(folder, "results")))
  dir.create(p_, recursive = TRUE, showWarnings = FALSE)


