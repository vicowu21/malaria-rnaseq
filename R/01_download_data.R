# =============================================================================
# 01_download_data.R
# Downloads the three input files from NCBI GEO into data/.
# A file that is already there is kept only if it looks complete; a broken or
# partial download is deleted and fetched again, so rerunning is safe.
# =============================================================================

source("R/config.R")

options(timeout = 900)  # allow up to 15 minutes per file on a slow connection

# Smallest believable size for each file (bytes). The GEO download page lists
# about 1.9 MB for the counts, 4.2 MB for the annotation, 4.5 KB for the matrix.
MIN_BYTES <- c(counts = 1e6, annot = 3e6, matrix = 2e3)

looks_complete <- function(path, min_bytes) {
  if (!file.exists(path) || file.size(path) < min_bytes) return(FALSE)
  magic <- readBin(path, "raw", n = 2)          # every .gz file starts with 1f 8b
  if (!identical(magic, as.raw(c(0x1f, 0x8b)))) return(FALSE)
  ok <- tryCatch({ readLines(gzfile(path), n = 2); TRUE }, error = function(e) FALSE)
  ok
}

for (f in names(FILES)) {
  if (looks_complete(FILES[[f]], MIN_BYTES[[f]])) {
    message("Already downloaded: ", FILES[[f]])
    next
  }
  if (file.exists(FILES[[f]])) {
    message("Existing file looks incomplete, downloading again: ", FILES[[f]])
    file.remove(FILES[[f]])
  }
  message("Downloading ", f, " ...")
  download.file(URLS[[f]], destfile = FILES[[f]], mode = "wb")
  if (!looks_complete(FILES[[f]], MIN_BYTES[[f]])) {
    stop("Download of ", f, " is incomplete (", round(file.size(FILES[[f]]) / 1e6, 2),
         " MB). Check your connection and run this script again.")
  }
}

# Quick check: print the size of each file in MB
sizes <- round(file.size(unlist(FILES)) / 1e6, 2)
print(data.frame(file = unlist(FILES), size_MB = sizes, row.names = NULL))
