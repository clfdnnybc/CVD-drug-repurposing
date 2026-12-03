# =============================================================================
# 08 Figures | Fig. 2A - trait clustering dendrogram
# -----------------------------------------------------------------------------
# Purpose : Ward.D2 on Jaccard distance.
# Inputs  : Jaccard matrix
# Outputs : Fig. 2A
# Paper   : Fig. 2A
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig2A.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# =====================================================================
# Fig 2A —— trait similarity clustering tree (Jaccard distance + Ward.D2, horizontal dendrogram)
# Output: manuscript_assets/Fig2A_trait_clustering.pdf
# Run: Rscript make_Fig2A.R
# =====================================================================
suppressMessages({library(data.table); library(vegan)})

FAM <- FONT_FAMILY                       # Helvetica equivalent
FIG <- file.path(FIGURES, "panels")

# ---- Significant genes (|Z| > 2) ----
df <- readRDS(DF_COMBINED); setDT(df)
df_sig <- unique(df[abs(zscore) > 2, .(trait, gene)])
rm(df); gc()

# ---- Simplified trait names ----
tc <- fread(TRAIT_CATEGORIES, sep = "|")
simplified_type <- setNames(tc$simplified_type, tc$name)

# ---- Jaccard distance + Ward.D2 ----
trait_gene_mat <- table(df_sig$trait, df_sig$gene) > 0
dist_mat <- vegdist(trait_gene_mat, method = "jaccard")
hc <- hclust(dist_mat, method = "ward.D2")
hc$labels <- simplified_type[hc$labels]
cat("Number of clustered traits:", length(hc$labels), "\n")

# ---- Plot: horizontal, no title, no axes, right-side whitespace for long labels ----
dend <- as.dendrogram(hc)
cairo_pdf(file.path(FIG, "Fig2A_trait_clustering.pdf"),
          width = 9.2, height = 8, family = FAM)
par(mar = c(0.6, 0.2, 0.3, 24), family = FAM)
plot(dend, horiz = TRUE, main = "", axes = FALSE, cex = 1.9, xlab = "", ylab = "")
dev.off()
cat("saved:", file.path(FIG, "Fig2A_trait_clustering.pdf"), "\n")
