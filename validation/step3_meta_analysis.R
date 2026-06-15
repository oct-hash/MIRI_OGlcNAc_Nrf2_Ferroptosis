# Step 3: Meta-analysis with Forest plot
# Cross-dataset SMD for Ogt, Nfe2l2, Hmox1, Slc7a11

library(metafor)

# Helper: estimate lfcSE from log2FC and pvalue
est_se <- function(log2FC, pvalue) {
  if (is.na(pvalue) || pvalue <= 0 || pvalue >= 1) return(NA)
  z <- qnorm(pvalue / 2, lower.tail = FALSE)
  return(abs(log2FC) / z)
}

# ---- Build dataset ----
build_rows <- function(genes_vec, log2FC_vec, pvalue_vec, dataset_label, n_sham, n_ir, lfcSE_vec=NULL) {
  rows <- list()
  for (i in seq_along(genes_vec)) {
    if (!is.null(lfcSE_vec)) {
      se_val <- lfcSE_vec[i]
    } else {
      se_val <- est_se(log2FC_vec[i], pvalue_vec[i])
    }
    rows[[i]] <- data.frame(
      gene = genes_vec[i],
      log2FC = log2FC_vec[i],
      lfcSE = se_val,
      pvalue = pvalue_vec[i],
      dataset = dataset_label,
      n_sham = n_sham,
      n_ir = n_ir,
      stringsAsFactors = FALSE
    )
  }
  return(do.call(rbind, rows))
}

# ---- GSE193997 (Discovery, n=3 Sham vs 3 IR 6h) ----
d1 <- build_rows(
  c("Ogt", "Nfe2l2", "Hmox1", "Slc7a11"),
  c(-0.56, 0.53, 4.43, 4.07),
  c(3.09e-7, 1.55e-4, 2.49e-15, 8.09e-9),
  "GSE193997\n(Discovery, 6h)", 3, 3
)

# ---- GSE307385 (Time-series, n=3 Sham vs 3 IR 6h) ----
d2 <- build_rows(
  c("Ogt", "Nfe2l2", "Hmox1", "Slc7a11"),
  c(-0.63, 0.35, 1.24, 1.85),
  c(0.008, 0.12, 0.002, 0.015),
  "GSE307385\n(Validation, 6h)", 3, 3
)

# ---- GSE255933 (External, cell-type sorted, n=12 Sham vs 13 IR) ----
res255933 <- read.csv("GSE255933_DESeq2_full.csv", stringsAsFactors=FALSE)
cat("\nGSE255933 debug: nrow=", nrow(res255933), ", cols=", paste(colnames(res255933)[1:5], collapse=","), "\n")
cat("  Ogt in symbol col:", "Ogt" %in% res255933$symbol, "\n")

g255933 <- c("Ogt", "Nfe2l2", "Hmox1", "Slc7a11")
fc255933 <- c(); se255933 <- c(); pv255933 <- c()
for (g in g255933) {
  m <- res255933[!is.na(res255933$symbol) & res255933$symbol == g, ]
  cat("  ", g, ": found", nrow(m), "rows\n")
  if (nrow(m) > 0) {
    fc255933 <- c(fc255933, m$log2FoldChange[1])
    se255933 <- c(se255933, m$lfcSE[1])
    pv255933 <- c(pv255933, m$pvalue[1])
  } else {
    fc255933 <- c(fc255933, NA); se255933 <- c(se255933, NA); pv255933 <- c(pv255933, NA)
  }
}
d3 <- build_rows(g255933, fc255933, pv255933, "GSE255933\n(Cell-sorted, 2h)", 12, 13, se255933)

# ---- GSE281940 (External, whole heart 2h, n=4 Sham vs 4 IR) ----
res281940 <- read.csv("GSE281940_DESeq2_full.csv", stringsAsFactors=FALSE)
# The gene symbols are in column X (first column from write.csv with row.names=TRUE)
cat("\nGSE281940 debug: nrow=", nrow(res281940), ", cols=", paste(colnames(res281940)[1:5], collapse=","), "\n")
cat("  Ogt in X col:", "Ogt" %in% res281940$X, "\n")

g281940 <- c("Ogt", "Nfe2l2", "Hmox1", "Slc7a11")
fc281940 <- c(); se281940 <- c(); pv281940 <- c()
for (g in g281940) {
  m <- res281940[!is.na(res281940$X) & res281940$X == g, ]
  cat("  ", g, ": found", nrow(m), "rows\n")
  if (nrow(m) > 0) {
    fc281940 <- c(fc281940, m$log2FoldChange[1])
    se281940 <- c(se281940, m$lfcSE[1])
    pv281940 <- c(pv281940, m$pvalue[1])
  } else {
    fc281940 <- c(fc281940, NA); se281940 <- c(se281940, NA); pv281940 <- c(pv281940, NA)
  }
}
d4 <- build_rows(g281940, fc281940, pv281940, "GSE281940\n(Whole heart, 2h)", 4, 4, se281940)

# ---- Combine ----
all_data <- rbind(d1, d2, d3, d4)
all_data <- all_data[!is.na(all_data$log2FC) & !is.na(all_data$lfcSE), ]

cat("=== Meta-Analysis Input Data ===\n")
print(all_data[, c("gene", "dataset", "log2FC", "lfcSE")], row.names=FALSE)

# ---- Forest plot ----
target_genes <- c("Ogt", "Nfe2l2", "Hmox1", "Slc7a11")

png("meta_analysis_forest.png", width=1600, height=1000, res=150)
par(mfrow=c(2,2), mar=c(5,4,3,2), oma=c(0,0,3,0))

summary_list <- list()

for (gene in target_genes) {
  gene_data <- all_data[all_data$gene == gene, ]
  cat(sprintf("\n=== %s: %d datasets ===\n", gene, nrow(gene_data)))

  if (nrow(gene_data) >= 2) {
    res <- rma(yi = gene_data$log2FC,
               sei = gene_data$lfcSE,
               method = "REML",
               slab = gene_data$dataset)

    forest(res,
           main = gene,
           xlab = "log2 Fold Change (IR vs Sham)",
           mlab = "RE Model",
           col = "steelblue",
           cex = 0.9,
           addcred = TRUE)

    cat(sprintf("  Pooled log2FC: %.3f [%.3f, %.3f], P = %.4f, I2 = %.1f%%\n",
                res$b, res$ci.lb, res$ci.ub, res$pval, res$I2))

    summary_list[[gene]] <- data.frame(
      gene = gene,
      n_datasets = nrow(gene_data),
      pooled_log2FC = round(res$b, 3),
      ci_lower = round(res$ci.lb, 3),
      ci_upper = round(res$ci.ub, 3),
      p_value = signif(res$pval, 3),
      I2 = round(res$I2, 1),
      Q_pval = signif(res$QE, 3),
      stringsAsFactors = FALSE
    )
  }
}

mtext("Meta-Analysis: Core Genes Across 4 Independent Mouse Cardiac I/R Cohorts",
      outer=TRUE, cex=1.3, font=2, line=0.5)
dev.off()

cat("\nSaved: meta_analysis_forest.png\n")

# ---- Summary ----
summary_df <- do.call(rbind, summary_list)
cat("\n=== Meta-Analysis Summary ===\n")
print(summary_df, row.names=FALSE)
write.csv(summary_df, "meta_analysis_summary.csv", row.names=FALSE)

cat("\nStep 3 complete.\n")
