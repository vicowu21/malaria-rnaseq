# =============================================================================
# 04_differential_expression_deseq2.R
# Main analysis: which genes change in a child's blood when they develop
# symptomatic malaria, compared with the same child before infection?
#
# Design: ~ child + status
#   - "child" absorbs every difference between children (genetics, age, sex...)
#   - "status" is then tested within children: a paired comparison.
#
# Also runs a sensitivity analysis that adjusts for blood cell-type scores,
# to see how much of the signal is a change in the cell mix of the blood.
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(pheatmap)
  library(ggrepel)
  library(dplyr)
})

prepared <- readRDS(file.path(RES_DIR, "prepared_data.rds"))
qc       <- readRDS(file.path(RES_DIR, "qc_objects.rds"))
counts   <- prepared$counts
samples  <- prepared$samples
annot    <- prepared$annot

COEF <- "status_Infected_vs_Uninfected"

# ---- 1. Fit the paired model -------------------------------------------------
dds <- DESeqDataSetFromMatrix(counts, colData = samples, design = ~ child + status)
dds <- DESeq(dds)
stopifnot(COEF %in% resultsNames(dds))

res <- results(dds, name = COEF, alpha = PADJ_CUTOFF)

# Shrink log2 fold changes. Genes with few reads can show large fold changes
# just by chance; shrinkage pulls those towards zero, which makes ranking and
# plotting more reliable. The p-values are not changed.
shrink_type <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
res_shrunk <- lfcShrink(dds, coef = COEF, type = shrink_type, quiet = TRUE)

# ---- 2. Results table --------------------------------------------------------
de <- data.frame(
  gene_id     = rownames(res),
  symbol      = annot[rownames(res), "Symbol"],
  base_mean   = res$baseMean,
  log2FC      = res$log2FoldChange,
  log2FC_shrunk = res_shrunk$log2FoldChange,
  lfcSE       = res$lfcSE,
  stat        = res$stat,
  pvalue      = res$pvalue,
  padj        = res$padj
)
de$symbol[is.na(de$symbol) | de$symbol == ""] <- de$gene_id[is.na(de$symbol) | de$symbol == ""]
de$direction <- with(de, ifelse(!is.na(padj) & padj < PADJ_CUTOFF & log2FC_shrunk >  LFC_CUTOFF, "Up",
                         ifelse(!is.na(padj) & padj < PADJ_CUTOFF & log2FC_shrunk < -LFC_CUTOFF, "Down",
                                "Other")))
de <- de[order(de$padj), ]
write.csv(de, file.path(RES_DIR, "deseq2_results.csv"), row.names = FALSE)

de_summary <- data.frame(
  measure = c("Genes tested",
              paste0("Significant at FDR < ", PADJ_CUTOFF, " (any fold change)"),
              paste0("Up (FDR < ", PADJ_CUTOFF, ", log2FC > ", LFC_CUTOFF, ")"),
              paste0("Down (FDR < ", PADJ_CUTOFF, ", log2FC < -", LFC_CUTOFF, ")"),
              "Fold-change shrinkage method"),
  value = c(nrow(de), sum(de$padj < PADJ_CUTOFF, na.rm = TRUE),
            sum(de$direction == "Up"), sum(de$direction == "Down"), shrink_type)
)
write.csv(de_summary, file.path(RES_DIR, "deseq2_summary.csv"), row.names = FALSE)
print(de_summary)

# ---- 3. Diagnostic: p-value histogram ----------------------------------------
# A healthy result has a flat background with a peak near zero. A hump in the
# middle or a peak near 1 suggests a problem with the model.
p_hist <- ggplot(de[!is.na(de$pvalue), ], aes(pvalue)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "grey55", colour = "white") +
  labs(x = "Raw p-value", y = "Number of genes", title = "Distribution of p-values")
save_fig(p_hist, "de_pvalue_histogram.png", width = 6, height = 4)

# ---- 4. Volcano plot ---------------------------------------------------------
volc <- de[!is.na(de$padj), ]
# Very strong genes can have padj so small it rounds to 0, which would give an
# infinite value. Cap at 1e-300 so they still appear at the top of the plot.
volc$neg_log10_padj <- -log10(pmax(volc$padj, 1e-300))
# Label named genes; skip uncharacterised "LOC..." entries, which mean little to a reader
named <- volc$direction != "Other" & !grepl("^LOC[0-9]", volc$symbol)
label_genes <- head(volc[named, ], 20)

p_volcano <- ggplot(volc, aes(log2FC_shrunk, neg_log10_padj)) +
  geom_point(aes(colour = direction), size = 0.8, alpha = 0.7) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", colour = "grey50") +
  geom_text_repel(data = label_genes, aes(label = symbol), size = 3, max.overlaps = 30) +
  scale_colour_manual(values = c(Up = "#E45756", Down = "#4C78A8", `Other` = "grey75")) +
  labs(x = "log2 fold change (infected vs before infection, shrunk)",
       y = "-log10 adjusted p-value", colour = NULL,
       caption = "Other = not significant, or significant but changed less than two-fold",
       title = "Genes changing with symptomatic malaria")
save_fig(p_volcano, "de_volcano.png", width = 8, height = 6)

# ---- 5. MA plot --------------------------------------------------------------
p_ma <- ggplot(de, aes(log10(base_mean + 1), log2FC_shrunk)) +
  geom_point(aes(colour = direction), size = 0.6, alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey40") +
  scale_colour_manual(values = c(Up = "#E45756", Down = "#4C78A8", `Other` = "grey75")) +
  labs(x = "log10 mean normalised count", y = "log2 fold change (shrunk)",
       colour = NULL, title = "MA plot")
save_fig(p_ma, "de_ma_plot.png", width = 7, height = 5)

# ---- 6. Heatmap of the top 50 genes ------------------------------------------
# Child-to-child differences are removed first so the colours show the
# within-child change.
vst_no_child <- removeBatchEffect(qc$vst, batch = samples$child,
                                  design = model.matrix(~ status, samples))
top50 <- head(de$gene_id[!is.na(de$padj)], 50)
heat <- vst_no_child[top50, order(samples$status)]
rownames(heat) <- de$symbol[match(top50, de$gene_id)]
ann_col <- data.frame(Status = samples$status, row.names = rownames(samples))

png(file.path(FIG_DIR, "de_heatmap_top50.png"), width = 9, height = 10, units = "in", res = 300)
pheatmap(heat, scale = "row", cluster_cols = FALSE,
         annotation_col = ann_col, annotation_colors = list(Status = COL_STATUS),
         show_colnames = FALSE, fontsize_row = 7,
         color = colorRampPalette(c("#4C78A8", "white", "#E45756"))(100),
         main = "Top 50 genes by adjusted p-value (row z-scores)")
dev.off()

# ---- 7. Sensitivity analysis: adjust for cell-type scores --------------------
# If infection raises neutrophils and lowers lymphocytes in the blood, genes
# expressed by those cells will look "differentially expressed" even if no
# single cell changed its behaviour. Adding the cell scores as covariates asks:
# which genes change beyond what the shift in cell mix explains?
# Caveat: the scores come from the same data, so this is a rough adjustment.
cs <- qc$cell_scores
samples_adj <- samples
samples_adj$neutro <- as.numeric(scale(cs[rownames(samples), "Neutrophils"]))
samples_adj$tcell  <- as.numeric(scale(cs[rownames(samples), "T_cells"]))

dds_adj <- DESeqDataSetFromMatrix(counts, colData = samples_adj,
                                  design = ~ child + neutro + tcell + status)
dds_adj <- DESeq(dds_adj, quiet = TRUE)
res_adj <- results(dds_adj, name = COEF, alpha = PADJ_CUTOFF)

sig_main <- de$gene_id[!is.na(de$padj) & de$padj < PADJ_CUTOFF]
sig_adj  <- rownames(res_adj)[!is.na(res_adj$padj) & res_adj$padj < PADJ_CUTOFF]

sens <- data.frame(
  measure = c("Significant genes, main model",
              "Significant genes, cell-score-adjusted model",
              "Significant in both",
              "Percent of main-model genes still significant after adjustment",
              "Correlation of log2 fold changes (main vs adjusted)"),
  value = c(length(sig_main), length(sig_adj), length(intersect(sig_main, sig_adj)),
            round(100 * length(intersect(sig_main, sig_adj)) / max(1, length(sig_main)), 1),
            round(cor(res$log2FoldChange, res_adj[rownames(res), "log2FoldChange"],
                      use = "complete.obs"), 3))
)
write.csv(sens, file.path(RES_DIR, "deseq2_cell_adjusted_summary.csv"), row.names = FALSE)

de_adj <- data.frame(gene_id = rownames(res_adj),
                     symbol = annot[rownames(res_adj), "Symbol"],
                     log2FC = res_adj$log2FoldChange, pvalue = res_adj$pvalue,
                     padj = res_adj$padj)
write.csv(de_adj[order(de_adj$padj), ], file.path(RES_DIR, "deseq2_results_cell_adjusted.csv"),
          row.names = FALSE)
print(sens)

saveRDS(list(dds = dds, de = de), file.path(RES_DIR, "deseq2_objects.rds"))
