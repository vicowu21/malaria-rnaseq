# =============================================================================
# 03_quality_control.R
# Looks at the data before any testing:
#   1. Sequencing depth per sample
#   2. PCA: do samples separate by infection status? by child?
#   3. Sample-to-sample distances (looking for outliers)
#   4. Blood cell-type marker scores. Whole blood is a mix of cell types, and
#      infection changes that mix. This step checks how much.
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(pheatmap)
  library(dplyr)
  library(tidyr)
})

prepared <- readRDS(file.path(RES_DIR, "prepared_data.rds"))
counts   <- prepared$counts
samples  <- prepared$samples
annot    <- prepared$annot

# ---- 1. Sequencing depth -----------------------------------------------------
depth <- data.frame(
  sample = colnames(prepared$counts_all),
  million_reads = colSums(prepared$counts_all) / 1e6,
  status = samples$status
)
depth$sample <- factor(depth$sample, levels = depth$sample[order(depth$million_reads)])

p_depth <- ggplot(depth, aes(sample, million_reads, fill = status)) +
  geom_col() +
  scale_fill_manual(values = COL_STATUS) +
  labs(x = "Sample", y = "Reads assigned to genes (millions)", fill = NULL,
       title = "Sequencing depth per sample") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
save_fig(p_depth, "qc_library_sizes.png", width = 8, height = 4)

# ---- 2. Variance-stabilised data ----------------------------------------------
# Raw counts are dominated by a few very high genes, and their variance grows
# with the mean. The variance-stabilising transformation (VST) puts genes on a
# comparable log-like scale so that distances and PCA are meaningful.
dds <- DESeqDataSetFromMatrix(counts, colData = samples, design = ~ child + status)
vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)

# ---- 3. PCA ------------------------------------------------------------------
run_pca <- function(mat, n_top = 500) {
  top <- head(order(apply(mat, 1, var), decreasing = TRUE), n_top)
  pca <- prcomp(t(mat[top, ]))
  var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], samples)
  list(df = df, var = var_explained)
}

plot_pca <- function(pca, title) {
  ggplot(pca$df, aes(PC1, PC2)) +
    geom_line(aes(group = child), colour = "grey75", linewidth = 0.4) +  # links each child's two samples
    geom_point(aes(colour = status), size = 2.5) +
    scale_colour_manual(values = COL_STATUS) +
    labs(x = paste0("PC1 (", pca$var[1], "%)"),
         y = paste0("PC2 (", pca$var[2], "%)"),
         colour = NULL, title = title,
         subtitle = "Grey lines join the two samples from the same child")
}

pca_raw <- run_pca(vst_mat)
save_fig(plot_pca(pca_raw, "PCA of the 500 most variable genes"), "qc_pca.png")

# Same PCA after removing the differences between children. This shows the
# infection effect the paired analysis will test, without the person-to-person
# noise on top.
vst_no_child <- removeBatchEffect(vst_mat, batch = samples$child,
                                  design = model.matrix(~ status, samples))
pca_adj <- run_pca(vst_no_child)
save_fig(plot_pca(pca_adj, "PCA after removing child-to-child differences"),
         "qc_pca_child_removed.png")

# How much of PC1 is explained by infection status vs child?
pc_df <- pca_raw$df
pc1_status <- summary(lm(PC1 ~ status, pc_df))$r.squared
pc1_child  <- summary(lm(PC1 ~ child,  pc_df))$r.squared

# ---- 4. Sample-to-sample distances -------------------------------------------
dist_mat <- as.matrix(dist(t(vst_mat)))
ann_col  <- data.frame(Status = samples$status, row.names = rownames(samples))
png(file.path(FIG_DIR, "qc_sample_distances.png"), width = 8, height = 7,
    units = "in", res = 300)
pheatmap(dist_mat,
         annotation_col = ann_col, annotation_row = ann_col,
         annotation_colors = list(Status = COL_STATUS),
         show_rownames = FALSE, show_colnames = FALSE,
         color = colorRampPalette(c("#08306B", "#6BAED6", "white"))(100),
         main = "Euclidean distance between samples (VST)")
dev.off()

# Flag possible outliers: mean distance to other samples more than 3 SD above average
mean_dist <- rowMeans(dist_mat)
z_dist <- (mean_dist - mean(mean_dist)) / sd(mean_dist)
outliers <- names(z_dist)[z_dist > 3]

# ---- 5. Cell-type marker scores -----------------------------------------------
# Standard marker genes for the main white blood cell types. For each sample,
# the score is the average z-score of that cell type's markers. It is a rough
# proxy for how much of that cell type is in the blood sample, not an exact
# proportion.
markers <- list(
  Neutrophils = c("FCGR3B", "CXCR2", "CSF3R", "FPR1", "MNDA", "CMTM2"),
  Monocytes   = c("CD14", "LYZ", "CSF1R", "FCN1", "VCAN"),
  T_cells     = c("CD3D", "CD3E", "CD3G", "CD2", "CD5", "CD6"),
  B_cells     = c("CD19", "MS4A1", "CD79A", "CD79B", "BANK1"),
  NK_cells    = c("GNLY", "NKG7", "KLRD1", "KLRF1", "PRF1")
)

symbol_of <- annot[rownames(vst_mat), "Symbol"]
scaled <- t(scale(t(vst_mat)))  # z-score each gene across samples

cell_scores <- sapply(markers, function(genes) {
  rows <- which(symbol_of %in% genes)
  if (length(rows) < 2) return(rep(NA_real_, ncol(scaled)))
  colMeans(scaled[rows, , drop = FALSE])
})
rownames(cell_scores) <- colnames(vst_mat)
markers_found <- sapply(markers, function(g) sum(g %in% symbol_of))

scores_long <- data.frame(cell_scores, samples[, c("child", "status")]) |>
  pivot_longer(names(markers), names_to = "cell_type", values_to = "score")

p_cells <- ggplot(scores_long, aes(status, score)) +
  geom_line(aes(group = child), colour = "grey80", linewidth = 0.3) +
  geom_point(aes(colour = status), size = 1.5) +
  geom_boxplot(aes(fill = status), alpha = 0.3, outlier.shape = NA, width = 0.5) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_colour_manual(values = COL_STATUS) +
  scale_fill_manual(values = COL_STATUS) +
  labs(x = NULL, y = "Marker score (mean z-score)",
       title = "Blood cell-type marker scores before and during infection") +
  theme(legend.position = "none")
save_fig(p_cells, "qc_cell_type_scores.png", width = 11, height = 4)

# Paired test per cell type: does the score change within children?
cell_tests <- lapply(names(markers), function(ct) {
  wide <- data.frame(child = samples$child, status = samples$status,
                     score = cell_scores[, ct]) |>
    pivot_wider(names_from = status, values_from = score)
  diff <- wide$Infected - wide$Uninfected
  test <- wilcox.test(wide$Infected, wide$Uninfected, paired = TRUE, exact = FALSE)
  data.frame(cell_type = ct, markers_found = markers_found[[ct]],
             median_change = round(median(diff), 2),
             children_increased = sum(diff > 0), n_children = length(diff),
             p_value = signif(test$p.value, 3))
})
cell_tests <- do.call(rbind, cell_tests)
cell_tests$p_adj <- signif(p.adjust(cell_tests$p_value, "BH"), 3)
write.csv(cell_tests, file.path(RES_DIR, "cell_type_score_tests.csv"), row.names = FALSE)
print(cell_tests)

# ---- 6. Save -----------------------------------------------------------------
qc_summary <- data.frame(
  item = c("PC1 variance explained (%)", "PC2 variance explained (%)",
           "R-squared of PC1 on infection status", "R-squared of PC1 on child",
           "Possible outlier samples"),
  value = c(pca_raw$var[1], pca_raw$var[2], round(pc1_status, 2),
            round(pc1_child, 2),
            ifelse(length(outliers) == 0, "none", paste(outliers, collapse = ", ")))
)
write.csv(qc_summary, file.path(RES_DIR, "qc_summary.csv"), row.names = FALSE)
print(qc_summary)

saveRDS(list(vst = vst_mat, cell_scores = cell_scores),
        file.path(RES_DIR, "qc_objects.rds"))
