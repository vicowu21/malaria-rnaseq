# =============================================================================
# 02_prepare_data.R
# Turns the three downloaded files into clean objects:
#   - a count matrix (genes x samples) whose columns match the sample table
#   - a sample table with child ID and infection status
#   - a gene annotation table (Entrez ID -> gene symbol)
# Then it keeps only complete pairs and removes genes with too few reads.
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(edgeR)
  library(dplyr)
})

# ---- 1. Counts ---------------------------------------------------------------
# Rows are NCBI Entrez gene IDs, columns are GEO sample IDs (GSM...).
counts <- read.delim(FILES$counts, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"
message("Raw count matrix: ", nrow(counts), " genes x ", ncol(counts), " samples")

# ---- 2. Sample information from the series matrix ---------------------------
# The series matrix is a text file. Lines starting with "!Sample_" hold one
# value per sample, separated by tabs.
matrix_lines <- readLines(gzfile(FILES$matrix))

get_sample_field <- function(tag) {
  line <- grep(paste0("^", tag, "\t"), matrix_lines, value = TRUE)[1]
  if (is.na(line)) stop("Field not found in series matrix: ", tag)
  values <- strsplit(line, "\t")[[1]][-1]  # drop the tag itself
  gsub('"', "", values)
}

samples <- data.frame(
  gsm   = get_sample_field("!Sample_geo_accession"),
  title = get_sample_field("!Sample_title"),
  stringsAsFactors = FALSE
)

# Titles look like "PAG007_NonInf Malaria Before Infection mRNA Year2 Sample"
# or "PAG007_Inf Malaria Symptomatic stage mRNA Year2 Sample".
# The part before the first "_" is the child; NonInf/Inf is the status.
# NonInf is checked first because "NonInf" also contains the letters "Inf".
samples$child <- sub("_.*", "", samples$title)
samples$status <- ifelse(grepl("_NonInf", samples$title), "Uninfected",
                  ifelse(grepl("_Inf", samples$title), "Infected", NA))

if (anyNA(samples$status)) {
  print(samples[is.na(samples$status), ])
  stop("Some sample titles could not be parsed. Check the titles above.")
}

# ---- 3. Keep samples that have counts, then complete pairs only -------------
# NCBI could not re-process every sample in this series, so some samples in
# the sample table have no column in the count matrix. Those are removed
# first; any child left with only one sample is then removed in the next step.
no_counts <- setdiff(samples$gsm, colnames(counts))
if (length(no_counts) > 0) {
  message(length(no_counts), " samples have no counts in the NCBI matrix and are removed: ",
          paste(no_counts, collapse = ", "))
}
samples_listed <- nrow(samples)
samples <- samples[samples$gsm %in% colnames(counts), ]

pair_table <- table(samples$child, samples$status)
complete_children <- rownames(pair_table)[
  pair_table[, "Uninfected"] == 1 & pair_table[, "Infected"] == 1
]
dropped <- setdiff(unique(samples$child), complete_children)
if (length(dropped) > 0) {
  message("Dropping children without exactly one sample per status: ",
          paste(dropped, collapse = ", "))
}

samples <- samples |>
  filter(child %in% complete_children) |>
  arrange(child, status)

# Factors: the first level is the reference, so fold changes are
# Infected relative to Uninfected.
samples$status <- factor(samples$status, levels = c("Uninfected", "Infected"))
samples$child  <- factor(samples$child)
rownames(samples) <- samples$gsm

# ---- 4. Line up count columns with sample rows -------------------------------
missing <- setdiff(samples$gsm, colnames(counts))
if (length(missing) > 0) stop("Samples missing from count matrix: ", paste(missing, collapse = ", "))
counts <- counts[, samples$gsm]
stopifnot(identical(colnames(counts), rownames(samples)))

message("Analysis set: ", nlevels(samples$child), " children, ",
        ncol(counts), " samples")

# ---- 5. Gene annotation -------------------------------------------------------
annot <- read.delim(FILES$annot, quote = "", comment.char = "",
                    stringsAsFactors = FALSE)
annot <- annot[, intersect(c("GeneID", "Symbol", "Description", "GeneType"),
                           colnames(annot))]
annot$GeneID <- as.character(annot$GeneID)
rownames(annot) <- annot$GeneID

# ---- 6. Remove genes with too few reads --------------------------------------
# filterByExpr keeps genes with enough reads in at least as many samples as
# the smallest group. Genes that are almost always zero carry no information
# and would only add to the multiple-testing burden.
library_sizes <- colSums(counts)
keep <- filterByExpr(counts, group = samples$status)
counts_filtered <- counts[keep, ]
message("Genes kept after filtering: ", nrow(counts_filtered),
        " of ", nrow(counts))

# ---- 7. Save -----------------------------------------------------------------
prepared <- list(
  counts_all      = counts,
  counts          = counts_filtered,
  samples         = samples,
  annot           = annot,
  library_sizes   = library_sizes
)
saveRDS(prepared, file.path(RES_DIR, "prepared_data.rds"))

data_summary <- data.frame(
  item  = c("Samples listed in GEO", "Samples without NCBI counts (removed)",
            "Children (complete pairs)", "Samples analysed", "Genes in NCBI count matrix",
            "Genes after filtering", "Median reads per sample (millions)"),
  value = c(samples_listed, length(no_counts), nlevels(samples$child), ncol(counts),
            nrow(counts), nrow(counts_filtered), round(median(library_sizes) / 1e6, 1))
)
write.csv(data_summary, file.path(RES_DIR, "data_summary.csv"), row.names = FALSE)
print(data_summary)
