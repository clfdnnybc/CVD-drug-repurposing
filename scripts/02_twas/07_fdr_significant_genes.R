# =============================================================================
# 02 TWAS | q-value FDR across all tissue-trait tests
# -----------------------------------------------------------------------------
# Purpose : Storey q-value correction; significant set at q < 0.05.
# Inputs  : df_combined.rds
# Outputs : df_significant.rds; 947 unique genes
# Paper   : Methods 2.1; Results 3.1
# Origin  : author's original analysis script (output/R/pre.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Assume your data frame is named df_combined
# Inspect the data overview
dim(df_combined)
names(df_combined)

# 1. Remove genes in the MHC region (if needed)
# Load the MHC gene list (you need to prepare a file containing MHC-region genes)
# load(file.path(DATA, "chr6MHC.RData"))  # Assumed to contain a chr6 data frame
# mhcgene <- intersect(chr6$gene_id, df_combined$gene)
# df_combined <- df_combined[!(df_combined$gene %in% mhcgene), ]

# 2. Skip the pred_perf_pval filter (because the data are all NA)
# Use the raw data directly
df_filtered <- df_combined
cat("Skipping the pred_perf_pval filter; using the raw data directly\n")
cat("Data dimensions:", dim(df_filtered), "\n")

# 3. Apply FDR correction to the association p-values
METAXCAN_FDR_CUTOFF <- 0.05

# Remove NA values from pvalue
df_filtered <- df_filtered[!is.na(df_filtered$pvalue), ]
cat("Rows remaining after removing pvalue NA:", nrow(df_filtered), "\n")

library(qvalue)
qobj <- qvalue(df_filtered$pvalue, fdr.level = METAXCAN_FDR_CUTOFF)
df_filtered$pva.qval <- qobj$qvalues
df_filtered$isSignificant <- qobj$significant

# Check the number of significant genes
cat("\nNumber of significant genes:", sum(df_filtered$isSignificant), "\n")
table(df_filtered$isSignificant)

# Create the data frame of significant genes
df_sig <- df_filtered[df_filtered$isSignificant, ]

# Check the dimensions
cat("\nSignificant-gene data frame dimensions:", dim(df_sig), "\n")

if(nrow(df_sig) > 0) {
  # Count significant genes per trait and tissue
  sig_table <- table(df_sig[, c("tissue", "trait")])
  print(sig_table[1:min(10, nrow(sig_table)), 1:min(5, ncol(sig_table))])
} else {
  cat("No significant genes\n")
}
