# Step 2: GSE281940 DESeq2 analysis - Sham vs IR 2hr
# External validation dataset #2

library(DESeq2)

# Read count matrix
counts_raw <- read.csv("GSE281940_counts.csv.gz", header=TRUE)
cat("Raw matrix:", nrow(counts_raw), "transcripts x", ncol(counts_raw), "columns\n")
cat("Columns:", paste(colnames(counts_raw), collapse=", "), "\n")

# Aggregate to gene-level by summing transcript counts
gene_col <- counts_raw$Gene_ID
count_cols <- counts_raw[, 3:ncol(counts_raw)]  # Skip Transcript_ID and Gene_ID
counts_gene <- aggregate(count_cols, by=list(gene=gene_col), FUN=sum)
rownames(counts_gene) <- counts_gene$gene
counts_gene$gene <- NULL
cat("Gene-level:", nrow(counts_gene), "genes\n")

# Select Sham and IR columns only (exclude IR_ML264)
sham_cols <- grep("^Sham_", colnames(counts_gene), value=TRUE)
ir_cols <- grep("^IR_[0-9]", colnames(counts_gene), value=TRUE)  # IR_1..IR_4, not IR_ML264
counts_sub <- counts_gene[, c(sham_cols, ir_cols)]
counts_sub <- as.data.frame(lapply(counts_sub, as.integer))
rownames(counts_sub) <- rownames(counts_gene)
cat("Selected:", ncol(counts_sub), "samples (", length(sham_cols), "Sham +", length(ir_cols), "IR)\n")

# Metadata
condition <- factor(c(rep("Sham", length(sham_cols)), rep("IR", length(ir_cols))), levels=c("Sham","IR"))
coldata <- data.frame(condition=condition, row.names=colnames(counts_sub))

# DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = counts_sub,
  colData = coldata,
  design = ~ condition
)

# Filter low-expressed genes
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("After filtering:", nrow(dds), "genes\n")

# Run DESeq2
dds <- DESeq(dds)
res <- results(dds, name="condition_IR_vs_Sham", alpha=0.05)
summary(res)

# Add gene symbols
res$symbol <- rownames(res)

# Extract 22-gene panel
target_genes <- c(
  "Ogt", "Oga", "Gfpt1", "Gfpt2", "Gale", "Ugdh",
  "Nfe2l2", "Keap1", "Sqstm1", "Mafg", "Mafk", "Bach1",
  "Slc7a11", "Gpx4", "Hmox1", "Gclc", "Gclm", "G6pdx",
  "Nqo1", "Txnrd1", "Fth1", "Prdx1",
  "Gsk3a", "Gsk3b"
)

results_list <- list()
for (gene in target_genes) {
  if (gene %in% rownames(res)) {
    idx <- which(rownames(res) == gene)
    results_list[[gene]] <- data.frame(
      gene = gene,
      log2FC = res$log2FoldChange[idx[1]],
      padj = res$padj[idx[1]],
      pvalue = res$pvalue[idx[1]],
      baseMean = res$baseMean[idx[1]],
      stringsAsFactors = FALSE
    )
  } else {
    results_list[[gene]] <- data.frame(
      gene = gene, log2FC = NA, padj = NA, pvalue = NA, baseMean = NA,
      stringsAsFactors = FALSE
    )
  }
}

panel_df <- do.call(rbind, results_list)
panel_df <- panel_df[order(panel_df$log2FC, decreasing=TRUE), ]

cat("\n=== 22-Gene Panel Results (GSE281940) ===\n")
print(panel_df, row.names=FALSE)

detected <- sum(!is.na(panel_df$log2FC))
sig <- sum(panel_df$padj < 0.05, na.rm=TRUE)
cat(sprintf("\nDetected: %d/%d, Significant (padj<0.05): %d\n", detected, length(target_genes), sig))

# Save
write.csv(as.data.frame(res), "GSE281940_DESeq2_full.csv", row.names=TRUE)
write.csv(panel_df, "GSE281940_22gene_panel.csv", row.names=FALSE)

cat("\nSaved: GSE281940_DESeq2_full.csv, GSE281940_22gene_panel.csv\n")
cat("Step 2 complete.\n")
