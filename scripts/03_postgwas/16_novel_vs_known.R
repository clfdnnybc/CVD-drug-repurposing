# =============================================================================
# 03 Post-GWAS | Novel versus known cardiovascular drug targets
# -----------------------------------------------------------------------------
# Purpose : Intersect |Z| > 4 genes with targets of ATC class C drugs.
# Inputs  : df_significant.rds; ChEMBL ATC + targets
# Outputs : Table S2
# Paper   : Results 3.2
# Origin  : author's original analysis script (twas_downstream/6_novel_vs_known/run.R)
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
OUT <- file.path(RESULTS, "03_postgwas", "novel_vs_known")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. TWAS significant genes (|z|>4, union across traits) ============
df <- readRDS(DF_COMBINED); setDT(df)
df_sig <- unique(df[abs(zscore) > 4, .(gene_name, trait)][
  , .(n_traits = uniqueN(trait)), by = gene_name][order(-n_traits)])
rm(df); gc()
cat("[1] TWAS significant genes (|z|>4):", nrow(df_sig), "\n")

# ============ 2. Known cardiovascular gene set (ChEMBL cardiovascular drug targets + classic CV genes) ============
# Use targets of ChEMBL cardiovascular drugs as the "known druggable" set
atc <- fread(CHEMBL_ATC)
chembl <- fread(CHEMBL_TARGETS)
# inchi_key → target for cardiovascular drugs (ATC class C)
cv_keys <- unique(atc[level1 == "C", inchi_key])
cv_targets <- unique(chembl[inchi_key %in% cv_keys, gene_target])

# Map entrez → symbol (using LINCS gene_info)
gene_info <- fread(LINCS_GENE_INFO)
entrez2sym <- setNames(gene_info$pr_gene_symbol, as.character(gene_info$pr_gene_id))
cv_syms <- unique(entrez2sym[as.character(cv_targets)])
cv_syms <- cv_syms[!is.na(cv_syms)]
cat("[2] known cardiovascular drug targets (genes):", length(cv_syms), "\n")

# ============ 3. Classify: known vs novel ============
df_sig[, is_known := gene_name %in% cv_syms]
cat("[3] novel (not among known cardiovascular drug targets):", sum(!df_sig$is_known),
    " known:", sum(df_sig$is_known), "\n")

fwrite(df_sig, file.path(OUT, "novel_vs_known.csv"))

# Novel gene list (top 20 by number of traits)
novel <- df_sig[is_known == FALSE]
cat("\n=== Top20 novel genes (candidate new targets) by number of traits ===\n")
print(novel[1:20])

# ============ 4. Figure ============
tab <- df_sig[, .(n = .N), by = is_known]
tab[, label := ifelse(is_known, "Known CV drug target", "Novel candidate gene")]
p <- ggplot(tab, aes(x = label, y = n, fill = label)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = paste0(n, " (", round(100*n/sum(n),1), "%)")), vjust = -0.4, size = 5, family = FAM) +
  scale_fill_manual(values = c("Known CV drug target" = "#377EB8", "Novel candidate gene" = "#E41A1C")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "TWAS disease genes (|z|>4): known CV drug targets vs. novel candidates",
       x = "", y = "Number of genes") +
  theme_minimal(base_size = 13, base_family = FAM) + theme(legend.position = "none")
cairo_pdf(file.path(OUT, "barplot_novel_vs_known.pdf"), width = 7, height = 5, family = FAM)
print(p); dev.off()

cat("\nDone! Output in", OUT, "\n")
