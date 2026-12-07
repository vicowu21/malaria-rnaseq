# =============================================================================
# config.R
# Settings shared by every script: the dataset ID, folder names, download
# links, colours and the random seed. Each script starts with source("R/config.R").
# =============================================================================

GEO_ACC <- "GSE156791"

DATA_DIR <- "data"     # downloaded raw files (not edited by hand)
RES_DIR  <- "results"  # tables and saved R objects produced by the scripts
FIG_DIR  <- "figures"  # every plot, saved as PNG

for (d in c(DATA_DIR, RES_DIR, FIG_DIR)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# NCBI re-processes human RNA-seq data in GEO and publishes raw counts for each
# series. These are the links behind the "Download RNA-seq counts" button.
URLS <- list(
  counts = paste0(
    "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=",
    GEO_ACC, "&format=file&file=", GEO_ACC, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"
  ),
  annot = paste0(
    "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts",
    "&file=Human.GRCh38.p13.annot.tsv.gz"
  ),
  # The series matrix holds the sample information (titles, accessions)
  matrix = paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/", GEO_ACC,
    "/matrix/", GEO_ACC, "_series_matrix.txt.gz"
  )
)

FILES <- list(
  counts = file.path(DATA_DIR, paste0(GEO_ACC, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")),
  annot  = file.path(DATA_DIR, "Human.GRCh38.p13.annot.tsv.gz"),
  matrix = file.path(DATA_DIR, paste0(GEO_ACC, "_series_matrix.txt.gz"))
)

# Significance thresholds used throughout
PADJ_CUTOFF <- 0.05  # false discovery rate
LFC_CUTOFF  <- 1     # |log2 fold change| > 1 means more than a 2-fold change

# Colours: same meaning in every figure
COL_STATUS <- c(Uninfected = "#4C78A8", Infected = "#E45756")

SEED <- 2026
set.seed(SEED)

suppressPackageStartupMessages(library(ggplot2))
theme_set(theme_bw(base_size = 12))

save_fig <- function(plot, name, width = 7, height = 5) {
  ggsave(file.path(FIG_DIR, name), plot, width = width, height = height, dpi = 300)
}
