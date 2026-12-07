# =============================================================================
# 06_pathway_enrichment.R
# Asks which biological processes change, not just which single genes.
#
# Method: limma's camera test on Gene Ontology "biological process" gene sets.
# For each set of genes (for example "neutrophil degranulation"), camera tests
# whether those genes as a group move up or down more than other genes.
# It uses every gene, not only the significant ones, and it corrects for the
# fact that genes in the same pathway tend to be correlated, which simpler
# tests ignore (this is what makes it "competitive" and well-calibrated).
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(limma)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
  library(dplyr)
})

lv_obj <- readRDS(file.path(RES_DIR, "limma_voom_objects.rds"))
v      <- lv_obj$v
design <- lv_obj$design

# ---- 1. Build GO biological-process gene sets ---------------------------------
# GOALL includes each gene's direct GO terms plus all parent terms.
go_map <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = rownames(v), keytype = "ENTREZID",
  columns = c("GOALL", "ONTOLOGYALL")
))
go_map <- go_map[!is.na(go_map$GOALL) & go_map$ONTOLOGYALL == "BP", ]
go_map <- distinct(go_map, ENTREZID, GOALL)

go_sets <- split(go_map$ENTREZID, go_map$GOALL)
set_sizes <- lengths(go_sets)
# Very small sets are noisy; very large ones are too vague to interpret
go_sets <- go_sets[set_sizes >= 15 & set_sizes <= 500]
message("GO biological-process sets tested: ", length(go_sets))

# ---- 2. camera test ----------------------------------------------------------
index <- ids2indices(go_sets, rownames(v))
cam <- camera(v, index, design, contrast = "statusInfected")

cam$go_id <- rownames(cam)
cam$term  <- suppressMessages(AnnotationDbi::mapIds(
  GO.db, keys = cam$go_id, keytype = "GOID", column = "TERM"))
cam <- cam[, c("go_id", "term", "NGenes", "Direction", "PValue", "FDR")]
write.csv(cam, file.path(RES_DIR, "pathways_go_camera.csv"), row.names = FALSE)

# ---- 3. Plot the strongest sets in each direction -----------------------------
# Many GO terms overlap heavily, so the top of the list can repeat one theme.
top_up   <- head(cam[cam$Direction == "Up"   & cam$FDR < PADJ_CUTOFF, ], 15)
top_down <- head(cam[cam$Direction == "Down" & cam$FDR < PADJ_CUTOFF, ], 15)
top <- rbind(top_up, top_down)

if (nrow(top) > 0) {
  top$signed <- ifelse(top$Direction == "Up", 1, -1) * -log10(top$FDR)
  top$label  <- ifelse(nchar(top$term) > 60, paste0(substr(top$term, 1, 57), "..."), top$term)
  top$label  <- factor(top$label, levels = unique(top$label[order(top$signed)]))
  top$Direction <- factor(top$Direction, levels = c("Up", "Down"))

  p_go <- ggplot(top, aes(signed, label, fill = Direction)) +
    geom_col() +
    scale_fill_manual(values = c(Up = "#E45756", Down = "#4C78A8")) +
    labs(x = "-log10 FDR (signed by direction)", y = NULL, fill = NULL,
         title = "GO biological processes changing with malaria",
         subtitle = "camera competitive gene-set test, paired design")
  save_fig(p_go, "pathways_go_camera.png", width = 10, height = 8)
}

go_summary <- data.frame(
  measure = c("GO sets tested", paste0("Sets up (FDR < ", PADJ_CUTOFF, ")"),
              paste0("Sets down (FDR < ", PADJ_CUTOFF, ")")),
  value = c(nrow(cam), sum(cam$Direction == "Up" & cam$FDR < PADJ_CUTOFF),
            sum(cam$Direction == "Down" & cam$FDR < PADJ_CUTOFF))
)
write.csv(go_summary, file.path(RES_DIR, "pathways_summary.csv"), row.names = FALSE)
print(go_summary)
print(head(cam[, c("term", "NGenes", "Direction", "FDR")], 20))
