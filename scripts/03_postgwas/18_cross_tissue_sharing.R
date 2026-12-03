# =============================================================================
# 03 Post-GWAS | Tissue sharing and pleiotropy of TWAS genes
# -----------------------------------------------------------------------------
# Purpose : Count tissues per gene and traits per gene.
# Inputs  : df_significant.rds
# Outputs : Additional file 2 (S8)
# Paper   : Results 3.2
# Origin  : author's original analysis script (twas_downstream/8_cross_tissue/run.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2)})
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "03_postgwas", "cross_tissue")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

df <- readRDS(DF_COMBINED); setDT(df)
df_sig <- df[abs(zscore) > 3, .(n_tissues = uniqueN(tissue), n_traits = uniqueN(trait),
                                max_absz = max(abs(zscore))), by = gene_name]
rm(df); gc()

N_tiss <- 49
df_sig[, share_pct := round(100 * n_tissues / N_tiss, 1)]
fwrite(df_sig[order(-n_tissues)], file.path(OUT, "gene_tissue_sharing.csv"))

cat("[tissue sharing] significant genes (|z|>3):", nrow(df_sig), "\n")
cat("  significant in only 1 tissue (tissue-specific):", sum(df_sig$n_tissues == 1), "\n")
cat("  significant in ≥20 tissues (cross-tissue pleiotropy):", sum(df_sig$n_tissues >= 20), "\n\n")

cat("=== Top20 genes shared across most tissues (pleiotropic genes) ===\n")
print(df_sig[order(-n_tissues)][1:20, .(gene_name, n_tissues, n_traits, max_absz = round(max_absz, 2))])

# Figure: tissue-sharing distribution
p1 <- ggplot(df_sig, aes(x = n_tissues)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  labs(title = "Tissue-sharing distribution of TWAS significant genes (49 tissues)",
       x = "Number of significant tissues", y = "Number of genes") +
  theme_minimal(base_size = 11, base_family = FAM)
cairo_pdf(file.path(OUT, "hist_tissue_sharing.pdf"), width = 8, height = 5, family = FAM)
print(p1); dev.off()

# Figure: bar chart of the Top30 pleiotropic genes (using the strongest effect size for better discrimination)
top30 <- df_sig[order(-max_absz)][1:30]
top30[, gene_name := factor(gene_name, levels = rev(gene_name))]
p2 <- ggplot(top30, aes(x = gene_name, y = max_absz)) +
  geom_col(fill = "#E41A1C", width = 0.7) +
  coord_flip() +
  labs(title = "Top30 pleiotropic genes by max |z|", x = "", y = "Max |z-score|") +
  theme_minimal(base_size = 10, base_family = FAM)
cairo_pdf(file.path(OUT, "barplot_pleiotropic_top30.pdf"), width = 7, height = 8, family = FAM)
print(p2); dev.off()

cat("\nDone! Output in", OUT, "\n")
