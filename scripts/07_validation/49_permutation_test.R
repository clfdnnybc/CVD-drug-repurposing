# =============================================================================
# 07 Validation | Layer-1 permutation test (negative)
# -----------------------------------------------------------------------------
# Purpose : Label-permutation null for the reversal score; not used in the paper.
# Inputs  : df_combined; LINCS
# Outputs : negative result
# Paper   : not reported
# Origin  : author's original analysis script (new_analyses/perm_layer1_rerun.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Layer-1 permutation test (re-run): shuffle the sig_id ↔ compound labels to see whether compound ranking is driven by chance
suppressMessages({library(data.table)})
OUT <- file.path(RESULTS, "07_validation", "new_analyses")
D <- file.path(file.path(RESULTS, "05_drug_reversal", "ranking"), "per_tissue_top100")
NPERM <- 10000
set.seed(20261121)

fs <- list.files(D, pattern="_top100[.]csv$", full.names=TRUE)
r <- rbindlist(lapply(fs, function(f){ x<-fread(f, select=c("trait","drug")); x[, tissue:=sub("_top100[.]csv$","",basename(f))]; x }))
cat("slots:", nrow(r), "\n")
sig <- fread(LINCS_SIG_MAP, select=c("sig_id","pert_iname","pert_type"))
sig <- sig[pert_type=="trt_cp"]
r <- merge(r, sig[, .(drug=sig_id, pert_iname)], by="drug", all.x=TRUE)
r <- r[!is.na(pert_iname)]
cat("trt_cp slots:", nrow(r), " sigs:", uniqueN(r$drug), " compounds:", uniqueN(r$pert_iname), "\n")

# Number of occurrences of each sig (weight)
w <- r[, .N, by=drug]
setorder(w, drug)
comp_of_sig <- r[, .(pert_iname=pert_iname[1]), by=drug]
setorder(comp_of_sig, drug)
stopifnot(identical(w$drug, comp_of_sig$drug))
wv <- w$N; lab <- comp_of_sig$pert_iname

compounds <- sort(unique(lab))
lab_idx <- match(lab, compounds)
obs <- as.integer(rowsum(wv, lab_idx, reorder=TRUE)[,1])

cnt <- integer(length(compounds)); nge <- integer(length(compounds))
t0 <- Sys.time()
for (b in seq_len(NPERM)) {
  perm <- lab_idx[sample.int(length(lab_idx))]
  null <- rowsum(wv, perm, reorder=TRUE)[,1]
  cnt <- cnt + null
  nge <- nge + (null >= obs)
  if (b %% 1000 == 0) cat(sprintf("  perm %d/%d  (%.1f min)\n", b, NPERM,
      as.numeric(difftime(Sys.time(), t0, units="mins"))))
}
res <- data.table(compound=compounds, observed=obs,
                  null_mean=cnt/NPERM, p_emp=(1+nge)/(1+NPERM))
res[, fdr := p.adjust(p_emp, method="BH")]
setorder(res, p_emp, -observed)
fwrite(res, file.path(OUT, "perm_layer1_results.csv"))
cat("\n=== Top 10 most significant ===\n"); print(head(res, 10))
cat(sprintf("\nFDR<0.05: %d / %d ; nominal p<0.05: %d\n",
            sum(res$fdr<0.05), nrow(res), sum(res$p_emp<0.05)))
