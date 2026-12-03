# =============================================================================
# 04 Genetic validation | Overlap between TWAS genes and MAGMA / SMR evidence
# -----------------------------------------------------------------------------
# Purpose : How much of the TWAS gene list is independently supported by the
#           gene-level MAGMA test and by SMR + HEIDI? MAGMA and SMR were run on
#           ieu-a-7 only (GWAS16), so the CHD subset is the fair comparison.
# Inputs  : df_combined.rds; MAGMA step2.genes.out; SMR liver/artery outputs
# Outputs : results/04_genetic_validation/overlap_summary.csv
# Paper   : Results 3.4 — 175 / 198 = 88.4%; 9.5x enrichment; OR 74.1,
#           P = 7.8e-149
# Origin  : author's original analysis script (new_analyses/twas_postgwas_overlap.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(qvalue)})

OUT <- file.path(RESULTS, "04_genetic_validation")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 1. TWAS gene sets ------------------------------------------------------
df <- readRDS(DF_COMBINED); setDT(df)
df[, qval := qvalue(pvalue, fdr.level = 0.05)$qvalues]
cat("rows:", nrow(df), "\n")

sig_all <- unique(df[qval < 0.05, gene_name])
cat("TWAS-implicated genes (q < 0.05, any trait):", length(sig_all), "\n")

sig16 <- unique(df[trait == "GWAS16" & qval < 0.05, gene_name])
cat("TWAS genes for ieu-a-7 (GWAS16):", length(sig16), "\n")

summary_rows <- list()

# ---- 2. MAGMA ---------------------------------------------------------------
mg <- fread(file.path(OUT, "magma", "step2.genes.out"))
setnames(mg, c("GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P"))
mg_bonf <- 0.05 / nrow(mg)

mg_test <- mg[GENE %in% sig16]
cat("\n[MAGMA] genes tested:", nrow(mg), " Bonferroni:", signif(mg_bonf, 3), "\n")
cat("  ieu-a-7 TWAS genes present in MAGMA:", nrow(mg_test), "/", length(sig16), "\n")
cat("  p < 0.05:", sum(mg_test$P < 0.05),
    sprintf("(%.1f%%)", 100 * mean(mg_test$P < 0.05)), "\n")
cat("  Bonferroni-significant:", sum(mg_test$P < mg_bonf), "\n")

bg <- mean(mg[!(GENE %in% sig16)]$P < 0.05)
cat(sprintf("  background rate p < 0.05: %.1f%%  -> enrichment %.2fx\n",
            100 * bg, mean(mg_test$P < 0.05) / bg))

ft <- fisher.test(matrix(c(sum(mg_test$P < 0.05),
                           nrow(mg_test) - sum(mg_test$P < 0.05),
                           sum(mg[!(GENE %in% sig16)]$P < 0.05),
                           nrow(mg[!(GENE %in% sig16)]) -
                             sum(mg[!(GENE %in% sig16)]$P < 0.05)), 2))
cat("  Fisher OR =", round(ft$estimate, 2), " p =", signif(ft$p.value, 3), "\n")

summary_rows[[length(summary_rows) + 1]] <- data.table(
  analysis = "MAGMA",
  n_tested = nrow(mg_test),
  n_supported = sum(mg_test$P < 0.05),
  pct_supported = round(100 * mean(mg_test$P < 0.05), 1),
  background_pct = round(100 * bg, 1),
  fold_enrichment = round(mean(mg_test$P < 0.05) / bg, 2),
  fisher_or = round(as.numeric(ft$estimate), 2),
  fisher_p = signif(ft$p.value, 3))

# ---- 3. SMR ---------------------------------------------------------------
smr <- rbind(
  fread(file.path(OUT, "smr", "liver_CHD_full.smr"))[, tissue := "Liver"],
  fread(file.path(OUT, "smr", "artery_CHD_full.smr"))[, tissue := "Artery"])
smr[, pass := p_SMR < 0.05 & (is.na(p_HEIDI) | p_HEIDI > 0.01)]

cat("\n[SMR]\n")
for (tt in c("Liver", "Artery")) {
  s   <- smr[tissue == tt]
  s16 <- s[Gene %in% sig16]
  cat(sprintf("  %s: %d genes tested; ieu-a-7 TWAS genes present: %d/%d; SMR+HEIDI pass: %d (%.1f%%)",
              tt, nrow(s), nrow(s16), length(sig16), sum(s16$pass), 100 * mean(s16$pass)))
  bgr <- mean(s[!(Gene %in% sig16)]$pass)
  cat(sprintf("; background %.1f%% -> %.2fx\n", 100 * bgr, mean(s16$pass) / bgr))

  summary_rows[[length(summary_rows) + 1]] <- data.table(
    analysis = paste0("SMR (", tt, ")"),
    n_tested = nrow(s16),
    n_supported = sum(s16$pass),
    pct_supported = round(100 * mean(s16$pass), 1),
    background_pct = round(100 * bgr, 1),
    fold_enrichment = round(mean(s16$pass) / bgr, 2),
    fisher_or = NA_real_,
    fisher_p = NA_real_)
}

# ---- 4. Union of evidence --------------------------------------------------
mg_sig  <- mg[P < 0.05, GENE]
smr_sig <- unique(smr[pass == TRUE, Gene])
any_sig <- union(mg_sig, smr_sig)
cat("\nGenes supported by MAGMA or SMR (p < 0.05):", length(any_sig), "\n")
cat("of which in the 947 TWAS list:", length(intersect(any_sig, sig_all)), "\n")

fwrite(rbindlist(summary_rows, fill = TRUE), file.path(OUT, "overlap_summary.csv"))
cat("\nSaved:", file.path(OUT, "overlap_summary.csv"), "\n")
