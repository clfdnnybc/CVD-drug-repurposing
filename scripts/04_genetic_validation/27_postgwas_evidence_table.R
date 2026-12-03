# =============================================================================
# 04 Genetic validation | Combine coloc / SMR / MAGMA evidence
# -----------------------------------------------------------------------------
# Purpose : Build the per-gene evidence table.
# Inputs  : coloc, SMR, MAGMA outputs
# Outputs : Table S10
# Paper   : Results 3.4
# Origin  : author's original analysis script (new_analyses/postgwas_evidence_table.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Combine coloc + SMR + MAGMA evidence for the genes tested in all three.
suppressMessages(library(data.table))
dir <- file.path(RESULTS, "07_validation", "new_analyses")

smr <- rbind(
  fread(file.path(dir, "smr/liver_CHD_full.smr"))[, tissue := "Liver"],
  fread(file.path(dir, "smr/artery_CHD_full.smr"))[, tissue := "Artery_Tibial"],
  use.names = TRUE)

coloc <- rbind(
  fread(file.path(dir, "coloc_liver_results.csv"))[, tissue := "Liver"],
  fread(file.path(dir, "coloc_artery_results.csv"))[, tissue := "Artery_Tibial"],
  use.names = TRUE)

magma <- fread(file.path(dir, "magma/step2.genes.out"))
setnames(magma, c("GENE","CHR","START","STOP","NSNPS","NPARAM","N","ZSTAT","P"))

genes <- unique(coloc$gene)

out <- rbindlist(lapply(genes, function(g) {
  s <- smr[Gene == g]
  best <- if (nrow(s)) s[which.min(p_SMR)] else NULL
  c1   <- coloc[gene == g][which.max(PP.H4)]
  m    <- magma[GENE == g]
  data.table(
    gene = g,
    coloc_max_PP.H4 = round(c1$PP.H4, 4),
    coloc_tissue    = c1$tissue,
    coloc_lead_snp  = c1$top_snp,
    SMR_p           = if (!is.null(best)) signif(best$p_SMR, 3) else NA_real_,
    SMR_tissue      = if (!is.null(best)) best$tissue else NA_character_,
    SMR_lead_snp    = if (!is.null(best)) best$topSNP else NA_character_,
    SMR_HEIDI_p     = if (!is.null(best)) signif(best$p_HEIDI, 3) else NA_real_,
    MAGMA_p         = if (nrow(m)) signif(m$P[1], 3) else NA_real_,
    MAGMA_Z         = if (nrow(m)) round(m$ZSTAT[1], 2) else NA_real_
  )
}))

# number of supporting lines of evidence
# SMR counts only when the SMR test is significant AND HEIDI does not reject
out[, SMR_pass := !is.na(SMR_p) & SMR_p < 0.05 &
                   (is.na(SMR_HEIDI_p) | SMR_HEIDI_p > 0.01)]
out[, n_evidence := as.integer(!is.na(coloc_max_PP.H4) & coloc_max_PP.H4 > 0.8) +
                      as.integer(SMR_pass) +
                      as.integer(!is.na(MAGMA_p) & MAGMA_p < 0.05)]
setorder(out, -n_evidence, coloc_max_PP.H4)

fwrite(out, file.path(dir, "TableS18_postGWAS_evidence.csv"))
print(out, nrows = 40)
