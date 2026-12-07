# =============================================================================
# 00_install_packages.R
# Run this ONCE before anything else. It installs every package the project
# needs. It can take 10-20 minutes the first time.
# =============================================================================

# Give each download up to 20 minutes. R's default of 60 seconds is too short
# for large Bioconductor packages on a slow connection, and downloads fail with
# "download of package ... failed".
options(timeout = 1200)

cran_pkgs <- c(
  "BiocManager", # installs Bioconductor packages
  "ggplot2",     # plots
  "ggrepel",     # non-overlapping text labels on plots
  "pheatmap",    # heatmaps
  "dplyr",       # data wrangling
  "tidyr",       # reshaping tables
  "glmnet",      # penalised regression (the classifier)
  "pROC",        # ROC curves and AUC
  "knitr",       # tables in the report
  "rmarkdown",   # needed by Quarto to render the report
  "renv"         # records package versions for reproducibility
)

bioc_pkgs <- c(
  "DESeq2",        # differential expression for count data
  "limma",         # linear models; voom and camera
  "edgeR",         # filtering and normalisation helpers
  "apeglm",        # log-fold-change shrinkage
  "AnnotationDbi", # gene annotation lookups
  "org.Hs.eg.db",  # human gene annotation (Entrez IDs -> GO terms)
  "GO.db"          # names of GO terms
)

missing_cran <- cran_pkgs[!cran_pkgs %in% rownames(installed.packages())]
if (length(missing_cran) > 0) install.packages(missing_cran)

missing_bioc <- bioc_pkgs[!bioc_pkgs %in% rownames(installed.packages())]
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

# Check that everything loads
all_pkgs <- c(cran_pkgs, bioc_pkgs)
ok <- vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)
if (all(ok)) {
  message("All packages installed.")
} else {
  message("These packages failed to install: ",
          paste(all_pkgs[!ok], collapse = ", "))
}
