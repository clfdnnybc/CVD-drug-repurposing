# =============================================================================
# 03 Post-GWAS | Gene x trait x tissue significance heatmap
# -----------------------------------------------------------------------------
# Purpose : Number of significant tissue-trait records per gene.
# Inputs  : df_significant.rds
# Outputs : gene-trait heatmap
# Paper   : Results 3.1; Fig. 2C
# Origin  : author's original analysis script (output/R/hot_ud_im.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

library(dplyr)
library(pheatmap)

top_genes <- df_sig %>%
  group_by(trait) %>%
  arrange(desc(abs(zscore))) %>%
  slice_head(n = 5) %>%
  pull(gene) %>%
  unique()

dir_mat_continuous <- df_sig %>%
  filter(gene %in% top_genes) %>%
  group_by(gene, trait) %>%
  summarise(mean_z = mean(zscore, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = trait, values_from = mean_z, values_fill = 0)

mat <- as.matrix(dir_mat_continuous[, -1])
rownames(mat) <- dir_mat_continuous$gene

# Use only simplified types as column labels
col_labels <- simplified_type[colnames(mat)]

gradient_colors <- colorRampPalette(c("blue", "white", "red"))(100)

pheatmap(mat,
         color = gradient_colors,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         labels_col = col_labels,
         main = "Regulation Strength (mean Z-score) for Top Genes per Trait",
         filename = file.path(DERIVED, "gene_trait_zscore_heatmap.pdf"),
         width = 12,
         height = 8,
         fontsize_row = 8,
         fontsize_col = 8,
         angle_col = 45)

# Save PNG
pheatmap(mat,
         color = gradient_colors,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         labels_col = col_labels,
         main = "Regulation Strength (mean Z-score) for Top Genes per Trait",
         filename = file.path(DERIVED, "plots/gene_trait_zscore_heatmap.png"),
         width = 12,
         height = 8,
         fontsize_row = 8,
         fontsize_col = 8,
         angle_col = 45,
)
