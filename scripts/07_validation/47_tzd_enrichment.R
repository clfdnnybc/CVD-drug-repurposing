# =============================================================================
# 07 Validation | Thiazolidinedione enrichment in the PPARG screen
# -----------------------------------------------------------------------------
# Purpose : Mann-Whitney test of TZD ranks.
# Inputs  : virtual screening ranking
# Outputs : P = 0.026
# Paper   : Results 3.7
# Origin  : author's original analysis script (new_analyses/vscreen/tzd_enrichment.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# TZD enrichment in the PPARG virtual screen.
# Rank all docked compounds by Vina affinity (more negative = better) and ask
# where the four thiazolidinediones fall.
suppressMessages(library(data.table))

d <- fread(file.path(RESULTS, "07_validation", "vscreen", "vs_pparg_results.csv"))
d <- d[status == "ok" & affinity != ""]
d[, affinity := as.numeric(affinity)]
d <- d[!is.na(affinity)]
setorder(d, affinity)
d[, rank := seq_len(.N)]
d[, pct := 100 * rank / .N]

tzd <- c("TROGLITAZONE", "ROSIGLITAZONE", "PIOGLITAZONE", "CIGLITAZONE")
sub <- d[name %in% tzd]
cat("compounds docked:", nrow(d), "\n")
print(sub[, .(name, affinity, rank, pct = round(pct, 1))])

# Mann-Whitney: are TZDs better (more negative) than the rest?
if (nrow(sub) >= 2) {
  w <- wilcox.test(sub$affinity, d[!(name %in% tzd)]$affinity,
                   alternative = "less", exact = FALSE)
  cat(sprintf("\nMann-Whitney (TZD more negative): W = %.1f, p = %.4g\n",
              w$statistic, w$p.value))
}

# What fraction of the library scores better than the best TZD?
best <- min(sub$affinity)
cat(sprintf("library compounds with affinity < %.2f: %d (%.1f%%)\n",
            best, sum(d$affinity < best), 100 * mean(d$affinity < best)))

fwrite(d[, .(chembl_id, name, affinity, rank, pct = round(pct, 2))],
       file.path(RESULTS, "07_validation", "vscreen", "vs_pparg_ranked.csv"),
       sep = "\t")
