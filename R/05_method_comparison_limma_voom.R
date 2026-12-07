# =============================================================================
# 05_method_comparison_limma_voom.R
# Repeats the paired analysis with a different statistical method (limma-voom)
# and compares it with DESeq2.
#
# DESeq2 models counts directly with a negative binomial distribution.
# limma-voom log-transforms the counts, estimates how variance depends on the
# mean, and uses weighted linear models. If both methods agree, the findings
# do not depend on one modelling choice.
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(dplyr)
})

prepared <- readRDS(file.path(RES_DIR, "prepared_data.rds"))
counts   <- prepared$counts
samples  <- prepared$samples
annot    <- prepared$annot
de       <- read.csv(file.path(RES_DIR, "deseq2_results.csv"),
                     colClasses = c(gene_id = "character"))

# ---- 1. limma-voom with the same paired design -------------------------------
dge <- DGEList(counts)
dge <- calcNormFactors(dge)  # TMM normalisation
design <- model.matrix(~ child + status, data = samples)

png(file.path(FIG_DIR, "limma_voom_mean_variance.png"), width = 7, height = 5,
    units = "in", res = 300)
v <- voom(dge, design, plot = TRUE)
dev.off()

fit <- eBayes(lmFit(v, design))
tt <- topTable(fit, coef = "statusInfected", number = Inf, sort.by = "none")

lv <- data.frame(gene_id = rownames(tt),
                 symbol = annot[rownames(tt), "Symbol"],
                 log2FC = tt$logFC, t = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val)
write.csv(lv[order(lv$padj), ], file.path(RES_DIR, "limma_voom_results.csv"), row.names = FALSE)
saveRDS(list(v = v, design = design), file.path(RES_DIR, "limma_voom_objects.rds"))

# ---- 2. Compare with DESeq2 --------------------------------------------------
both <- inner_join(de[, c("gene_id", "symbol", "log2FC", "padj")],
                   lv[, c("gene_id", "log2FC", "padj")],
                   by = "gene_id", suffix = c("_deseq2", "_limma"))

sig_d <- with(both, !is.na(padj_deseq2) & padj_deseq2 < PADJ_CUTOFF)
sig_l <- with(both, !is.na(padj_limma)  & padj_limma  < PADJ_CUTOFF)

both$agreement <- ifelse(sig_d & sig_l, "Both",
                  ifelse(sig_d, "DESeq2 only",
                  ifelse(sig_l, "limma-voom only", "Neither")))

r_fc <- cor(both$log2FC_deseq2, both$log2FC_limma, use = "complete.obs")
same_sign <- mean(sign(both$log2FC_deseq2[sig_d & sig_l]) ==
                  sign(both$log2FC_limma[sig_d & sig_l]))

p_cmp <- ggplot(both, aes(log2FC_deseq2, log2FC_limma)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
  geom_point(aes(colour = agreement), size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = c(Both = "#7B3294", `DESeq2 only` = "#E45756",
                                 `limma-voom only` = "#4C78A8", Neither = "grey80")) +
  labs(x = "log2 fold change, DESeq2", y = "log2 fold change, limma-voom",
       colour = paste0("Significant (FDR < ", PADJ_CUTOFF, ")"),
       title = "DESeq2 and limma-voom give similar fold changes",
       subtitle = paste0("Pearson r = ", round(r_fc, 3)))
save_fig(p_cmp, "method_comparison_fold_changes.png", width = 8, height = 6)

cmp <- data.frame(
  measure = c("Significant in DESeq2", "Significant in limma-voom",
              "Significant in both",
              "Jaccard index (overlap / union)",
              "Correlation of log2 fold changes",
              "Shared significant genes with the same direction (%)"),
  value = c(sum(sig_d), sum(sig_l), sum(sig_d & sig_l),
            round(sum(sig_d & sig_l) / max(1, sum(sig_d | sig_l)), 3),
            round(r_fc, 3), round(100 * same_sign, 1))
)
write.csv(cmp, file.path(RES_DIR, "method_comparison_summary.csv"), row.names = FALSE)
print(cmp)
