# =============================================================================
# 04 Genetic validation | Summarise SMR/HEIDI results
# -----------------------------------------------------------------------------
# Purpose : Filter HEIDI >= 0.05 and SMR FDR < 0.05.
# Inputs  : SMR output
# Outputs : Table S10 (SMR columns)
# Paper   : Results 3.4
# Origin  : author's original analysis script (new_analyses/smr/summarize_smr.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Summarise SMR results (SMR + HEIDI) for ieu-a-7 CHD in liver and artery.
# Usage: Rscript summarize_smr.R
suppressMessages(library(data.table))

dir <- file.path(RESULTS, "04_genetic_validation", "smr")
files <- list(
  liver       = file.path(dir, "liver_CHD_full.smr"),
  artery      = file.path(dir, "artery_CHD_full.smr"),
  liver_relax = file.path(dir, "liver_CHD_relaxed.smr"),
  liver_finn  = file.path(dir, "liver_finn_CHD.smr"),
  artery_finn = file.path(dir, "artery_finn_CHD.smr")
)

res <- rbindlist(lapply(names(files), function(nm) {
  f <- files[[nm]]
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  d[, tissue := nm]
  d
}), fill = TRUE)
if (is.null(res) || nrow(res) == 0) stop("no SMR output found")

# standard SMR reporting: Bonferroni over probes tested, HEIDI p > 0.01
res[, n_probe_tissue := .N, by = tissue]
res[, bonf := 0.05 / n_probe_tissue]
res[, sig_smr := p_SMR < bonf]
res[, heidi_pass := p_HEIDI > 0.01]
res[, strong := sig_smr & heidi_pass]

fwrite(res, file.path(dir, "SMR_all_results.csv"))

summ <- res[, .(probes_tested = .N,
                pSMR_005 = sum(p_SMR < 0.05),
                pSMR_bonf = sum(sig_smr),
                bonferroni_smr_heidi = sum(strong),
                bonferroni_threshold = unique(bonf)), by = tissue]
fwrite(summ, file.path(dir, "SMR_summary.csv"))

sig <- res[strong == TRUE][order(tissue, p_SMR)]
fwrite(sig[, .(tissue, Gene, probeID, topSNP, b_SMR, se_SMR, p_SMR, p_HEIDI,
               nsnp_HEIDI, p_GWAS, p_eQTL)], file.path(dir, "SMR_significant.csv"))

cat("\n== summary ==\n"); print(summ)
cat("\n== Bonferroni-significant with HEIDI pass ==\n")
print(sig[, .(tissue, Gene, topSNP, p_SMR = signif(p_SMR, 3),
              p_HEIDI = signif(p_HEIDI, 3), nsnp_HEIDI)], nrows = 100)

# candidate drug targets and CVD genes of interest
tg <- c("HMGCR","PPARG","ESR1","FKBP1A","RARG","PIK3CG","HDAC2",
        "PCSK9","LPA","SORT1","CELSR2","PSRC1","APOB","LDLR","CETP",
        "LPL","APOC3","ABCA1","LIPC","ANGPTL3","CDKN2B","PHACTR1","ABO")
cat("\n== candidate / CVD genes in SMR output ==\n")
print(res[Gene %in% tg, .(tissue, Gene, topSNP, b_SMR = signif(b_SMR, 3),
                          p_SMR = signif(p_SMR, 3), p_HEIDI = signif(p_HEIDI, 3),
                          nsnp_HEIDI)][order(Gene, tissue)], nrows = 100)
