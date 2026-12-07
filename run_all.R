# =============================================================================
# run_all.R
# Runs the whole analysis from start to finish.
# Open the project in RStudio (malaria-rnaseq.Rproj) so the working directory
# is the project folder, then run:  source("run_all.R")
# Run R/00_install_packages.R once before the first run.
# =============================================================================

steps <- c(
  "R/01_download_data.R",
  "R/02_prepare_data.R",
  "R/03_quality_control.R",
  "R/04_differential_expression_deseq2.R",
  "R/05_method_comparison_limma_voom.R",
  "R/06_pathway_enrichment.R",
  "R/07_classifier.R"
)

for (s in steps) {
  message("\n==================== ", s, " ====================")
  if (s == "R/06_pathway_enrichment.R" &&
      !all(sapply(c("AnnotationDbi", "org.Hs.eg.db", "GO.db"), requireNamespace, quietly = TRUE))) {
    message("Skipping pathway step: AnnotationDbi, org.Hs.eg.db or GO.db is not installed yet.")
    next
  }
  t0 <- Sys.time()
  source(s, echo = FALSE)
  message("Finished in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
}

writeLines(capture.output(sessionInfo()), "results/session_info.txt")
message("\nAll steps done. Render the report with:  quarto::quarto_render('report.qmd')",
        "\nor click Render in RStudio with report.qmd open.")
