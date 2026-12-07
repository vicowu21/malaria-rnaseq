# =============================================================================
# 07_classifier.R
# Can a small set of genes tell an infected blood sample from an uninfected
# one? This step builds a penalised logistic regression (elastic net) and
# estimates its accuracy honestly.
#
# Two traps this script avoids, both common in published work:
#   1. Pair leakage. Each child gives two samples. If one sample is in the
#      training data and the other in the test data, the model can partly
#      recognise the child rather than the infection. So cross-validation
#      folds are made of whole children.
#   2. Selection leakage. Choosing genes using all samples (including the test
#      samples) and then testing on those samples inflates accuracy. So gene
#      selection happens inside each training fold only.
# The script also runs the "leaky" version deliberately to show how much it
# would overstate performance.
# =============================================================================

source("R/config.R")
suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
  library(dplyr)
})

prepared <- readRDS(file.path(RES_DIR, "prepared_data.rds"))
qc       <- readRDS(file.path(RES_DIR, "qc_objects.rds"))
de       <- read.csv(file.path(RES_DIR, "deseq2_results.csv"),
                     colClasses = c(gene_id = "character"))
samples  <- prepared$samples
annot    <- prepared$annot

X <- t(qc$vst)                                 # samples x genes
y <- as.integer(samples$status == "Infected")  # 1 = infected, 0 = uninfected
child <- samples$child

N_OUTER   <- 6     # outer folds (about 6 children per fold)
N_INNER   <- 5     # inner folds used to choose the penalty
N_REPEATS <- 5     # repeat the whole cross-validation with different splits
N_GENES   <- 1000  # genes kept per training fold (most variable)
ALPHA     <- 0.5   # elastic net: halfway between lasso (1) and ridge (0)

# Assign whole children to folds
child_folds <- function(child_ids, k, seed) {
  set.seed(seed)
  kids <- unique(as.character(child_ids))
  fold_of_kid <- sample(rep(seq_len(k), length.out = length(kids)))
  names(fold_of_kid) <- kids
  unname(fold_of_kid[as.character(child_ids)])
}

top_variable <- function(Xtrain, n) {
  head(order(apply(Xtrain, 2, var), decreasing = TRUE), n)
}

# ---- 1. Honest estimate: nested, child-grouped cross-validation -------------
run_honest_cv <- function(seed) {
  outer <- child_folds(child, N_OUTER, seed)
  prob <- numeric(length(y))
  for (k in seq_len(N_OUTER)) {
    train <- outer != k
    test  <- outer == k
    genes <- top_variable(X[train, ], N_GENES)          # chosen from training data only
    inner <- child_folds(child[train], N_INNER, seed + k)
    fit <- cv.glmnet(X[train, genes], y[train], family = "binomial",
                     alpha = ALPHA, foldid = inner, type.measure = "deviance")
    prob[test] <- predict(fit, X[test, genes, drop = FALSE],
                          s = "lambda.1se", type = "response")[, 1]
  }
  prob
}

honest_probs <- lapply(seq_len(N_REPEATS), function(r) run_honest_cv(SEED + 100 * r))
honest_auc <- sapply(honest_probs, function(p) as.numeric(auc(roc(y, p, quiet = TRUE))))
honest_acc <- sapply(honest_probs, function(p) mean((p > 0.5) == y))

# ---- 2. Leaky estimate, for comparison only ----------------------------------
# Genes picked using the DESeq2 results from ALL samples, folds made of
# individual samples (so a child's two samples can be split across folds).
run_leaky_cv <- function(seed) {
  set.seed(seed)
  folds <- sample(rep(seq_len(N_OUTER), length.out = length(y)))
  leaky_genes <- match(head(de$gene_id[!is.na(de$padj)], N_GENES), colnames(X))
  prob <- numeric(length(y))
  for (k in seq_len(N_OUTER)) {
    train <- folds != k
    fit <- cv.glmnet(X[train, leaky_genes], y[train], family = "binomial",
                     alpha = ALPHA, nfolds = N_INNER)
    prob[!train] <- predict(fit, X[!train, leaky_genes, drop = FALSE],
                            s = "lambda.1se", type = "response")[, 1]
  }
  prob
}
leaky_probs <- lapply(seq_len(N_REPEATS), function(r) run_leaky_cv(SEED + 100 * r))
leaky_auc <- sapply(leaky_probs, function(p) as.numeric(auc(roc(y, p, quiet = TRUE))))

# ---- 3. ROC curve for the first honest repeat --------------------------------
roc1 <- roc(y, honest_probs[[1]], quiet = TRUE)
ci1  <- ci.auc(roc1)
roc_df <- data.frame(fpr = 1 - roc1$specificities, tpr = roc1$sensitivities)
roc_df <- roc_df[order(roc_df$fpr, roc_df$tpr), ]

p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_step(colour = "#7B3294", linewidth = 1) +
  coord_equal() +
  labs(x = "False positive rate (1 - specificity)", y = "True positive rate (sensitivity)",
       title = "Classifier performance on held-out children",
       subtitle = sprintf("AUC = %.3f (95%% CI %.3f-%.3f), nested child-grouped CV",
                          ci1[2], ci1[1], ci1[3]))
save_fig(p_roc, "classifier_roc.png", width = 6, height = 6)

# ---- 4. Final model on all samples, for interpretation -----------------------
# Performance is reported from step 1. This model is only for seeing which
# genes the classifier relies on.
genes_all <- top_variable(X, N_GENES)
final_fit <- cv.glmnet(X[, genes_all], y, family = "binomial", alpha = ALPHA,
                       foldid = child_folds(child, N_INNER, SEED), type.measure = "deviance")
coefs <- as.matrix(coef(final_fit, s = "lambda.1se"))[-1, 1]
coefs <- coefs[coefs != 0]

if (length(coefs) > 0) {
  sig_df <- data.frame(gene_id = names(coefs),
                       symbol = annot[names(coefs), "Symbol"],
                       coefficient = unname(coefs))
  sig_df$symbol[is.na(sig_df$symbol)] <- sig_df$gene_id[is.na(sig_df$symbol)]
  sig_df <- sig_df[order(-abs(sig_df$coefficient)), ]
  write.csv(sig_df, file.path(RES_DIR, "classifier_signature_genes.csv"), row.names = FALSE)

  plot_df <- head(sig_df, 30)
  plot_df$symbol <- factor(plot_df$symbol, levels = plot_df$symbol[order(plot_df$coefficient)])
  p_coef <- ggplot(plot_df, aes(coefficient, symbol, fill = coefficient > 0)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#E45756", `FALSE` = "#4C78A8"),
                      labels = c(`TRUE` = "Higher in infection", `FALSE` = "Lower in infection")) +
    labs(x = "Elastic-net coefficient", y = NULL, fill = NULL,
         title = "Genes used by the final classifier")
  save_fig(p_coef, "classifier_coefficients.png", width = 7, height = 7)
}

# ---- 5. Summary --------------------------------------------------------------
clf <- data.frame(
  measure = c("Honest AUC, mean over repeats", "Honest AUC, SD over repeats",
              "Honest accuracy at 0.5 threshold, mean",
              "Leaky AUC, mean (for comparison only)",
              "Genes in final model"),
  value = c(round(mean(honest_auc), 3), round(sd(honest_auc), 3),
            round(mean(honest_acc), 3), round(mean(leaky_auc), 3), length(coefs))
)
write.csv(clf, file.path(RES_DIR, "classifier_summary.csv"), row.names = FALSE)
print(clf)
