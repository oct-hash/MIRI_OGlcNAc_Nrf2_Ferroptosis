# Step 1: GSE255933 DESeq2 analysis - Sham vs Control IR
# External validation for O-GlcNAc/Nrf2/ferroptosis gene panel

library(DESeq2)
library(org.Mm.eg.db)

# Read count matrix
counts <- read.table("GSE255933_count_matrix.txt.gz", header=TRUE, row.names=1, check.names=FALSE)
cat("Count matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")

# Extract Sham and Control_IR samples only (exclude EMPA_IR)
sham_cols <- grep("SHAM", colnames(counts), value=TRUE)
ir_cols <- grep("Control_IR", colnames(counts), value=TRUE)
selected <- c(sham_cols, ir_cols)
counts_sub <- counts[, selected]
cat("Selected samples:", ncol(counts_sub), "\n")
cat("  SHAM:", length(sham_cols), "\n")
cat("  Control_IR:", length(ir_cols), "\n")

# Convert to integer matrix
counts_sub <- as.data.frame(lapply(counts_sub, as.integer))
rownames(counts_sub) <- rownames(counts)

# Build metadata
cell_type <- sapply(strsplit(colnames(counts_sub), "_"), function(x) {
  if (x[1] == "Sorted") return("Fibroblast")
  if (x[1] == "Endothelial") return("Endothelial")
  return("Cardiomyocyte")
})
condition <- ifelse(grepl("SHAM", colnames(counts_sub)), "Sham", "IR")

coldata <- data.frame(
  cell_type = factor(cell_type),
  condition = factor(condition, levels=c("Sham","IR")),
  row.names = colnames(counts_sub)
)
print(table(coldata$cell_type, coldata$condition))

# DESeq2 with cell_type + condition
dds <- DESeqDataSetFromMatrix(
  countData = counts_sub,
  colData = coldata,
  design = ~ cell_type + condition
)

# Filter low-expressed genes
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep, ]
cat("After filtering:", nrow(dds), "genes\n")

# Run DESeq2
dds <- DESeq(dds)
res <- results(dds, name="condition_IR_vs_Sham", alpha=0.05)
summary(res)

# Map ENSEMBL to gene symbol
ensembl_ids <- sub("\\..*", "", rownames(res))

gene_symbols <- mapIds(
  org.Mm.eg.db,
  keys = ensembl_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

res$symbol <- gene_symbols
res$ensembl <- ensembl_ids

# Extract 22-gene panel
target_genes <- c(
  "Ogt", "Oga", "Gfpt1", "Gfpt2", "Gale", "Ugdh",
  "Nfe2l2", "Keap1", "Sqstm1", "Mafg", "Mafk", "Bach1",
  "Slc7a11", "Gpx4", "Hmox1", "Gclc", "Gclm", "G6pdx",
  "Nqo1", "Txnrd1", "Fth1", "Prdx1",
  "Gsk3a", "Gsk3b"
)

# Map to ENSEMBL IDs
target_ensembl <- mapIds(
  org.Mm.eg.db,
  keys = target_genes,
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)

# Create results table
results_list <- list()
for (i in seq_along(target_genes)) {
  gene <- target_genes[i]
  eid <- target_ensembl[gene]
  if (!is.na(eid) && eid %in% ensembl_ids) {
    idx <- which(ensembl_ids == eid)
    if (length(idx) > 0) {
      results_list[[gene]] <- data.frame(
        gene = gene,
        log2FC = res$log2FoldChange[idx[1]],
        padj = res$padj[idx[1]],
        pvalue = res$pvalue[idx[1]],
        baseMean = res$baseMean[idx[1]],
        stringsAsFactors = FALSE
      )
    }
  }
}

panel_df <- do.call(rbind, results_list)
panel_df <- panel_df[order(panel_df$log2FC, decreasing=TRUE), ]

cat("\n=== 22-Gene Panel Results (GSE255933) ===\n")
print(panel_df, row.names=FALSE)

# Count detected and significant
detected <- sum(!is.na(panel_df$log2FC))
sig <- sum(panel_df$padj < 0.05, na.rm=TRUE)
cat(sprintf("\nDetected: %d/%d, Significant (padj<0.05): %d\n", detected, length(target_genes), sig))

# Save results
write.csv(as.data.frame(res), "GSE255933_DESeq2_full.csv", row.names=TRUE)
write.csv(panel_df, "GSE255933_22gene_panel.csv", row.names=FALSE)

cat("\nSaved: GSE255933_DESeq2_full.csv, GSE255933_22gene_panel.csv\n")
cat("Step 1 complete.\n")
