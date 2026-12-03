# =============================================================================
# 04 Genetic validation | Two-sample MR for prioritised drug targets
# -----------------------------------------------------------------------------
# Purpose : cis-pQTL instruments, LD clumping, IVW / Egger / weighted median.
# Inputs  : pQTL summary statistics; outcome GWAS
# Outputs : Table S9a-c; Fig. 4A
# Paper   : Results 3.4; Fig. 4A
# Origin  : author's original analysis script (twas_downstream/11_mr/run_MR_ld_clump.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(MendelianRandomization); library(ggplot2)})
FAM <- FONT_FAMILY   # Helvetica-compatible
BASE <- file.path(RESULTS, "04_genetic_validation", "mr")
OUT  <- file.path(BASE, "MR_multicohort")

# ============ Read independent instruments after LD clumping ============
inst <- fread(file.path(BASE, "ld_clump_instruments.csv"))
cat("[instruments] genes:", uniqueN(inst$gene), " independent SNPs:", nrow(inst), "\n")

# ============ Outcome GWAS (Nikpay primary + FinnGen replication) ============
outcomes <- c(
  "ieu-a-7"       = "CHD (CARDIoGRAM/Nikpay)",
  "finn-b-I9_IHD" = "IHD (FinnGen)"
)
gwas_list <- lapply(names(outcomes), function(s) {
  d <- fread(file.path(BASE, "harmonized", paste0(s, "_hg38.txt.gz")))
  d[, .(panel_variant_id, effect_allele, non_effect_allele, effect_size, standard_error)]
})
names(gwas_list) <- names(outcomes)

res_all <- list(); detail_all <- list()

for (study in names(outcomes)) {
  gwas <- gwas_list[[study]]
  for (g in unique(inst$gene)) {
    gi <- inst[gene == g]
    m <- merge(gi, gwas, by.x = "vid", by.y = "panel_variant_id")
    if (nrow(m) == 0) next
    # Align alleles to the pQTL effectAllele
    m[, al := fifelse(effectAllele == effect_allele, 1L,
               fifelse(effectAllele == non_effect_allele, -1L, NA_integer_))]
    m <- m[!is.na(al)]
    if (nrow(m) == 0) next
    m[, beta_out := effect_size * al]
    m[, se_out := standard_error]
    # Remove palindromic SNPs
    m[, pal := (effectAllele=="A"&otherAllele=="T")|(effectAllele=="T"&otherAllele=="A")|
               (effectAllele=="C"&otherAllele=="G")|(effectAllele=="G"&otherAllele=="C")]
    m <- m[!(pal & abs(ImpMAF-0.5) < 0.05)]
    if (nrow(m) < 1) next

    n <- nrow(m)
    # Wald ratio for each SNP
    m[, wald := beta_out / Beta]
    m[, wald_se := abs(se_out / Beta)]
    lead <- m[order(Pval)][1]
    # F statistic
    Fstat <- mean(m$Beta^2 / m$SE^2)

    ivw_est <- ivw_se <- ivw_p <- NA
    egger_p <- egger_int_p <- NA
    wmed_p <- NA; loo_min_p <- NA
    mi <- mr_input(bx=m$Beta, bxse=m$SE, by=m$beta_out, byse=m$se_out)
    if (n >= 2) {
      iv <- tryCatch(mr_ivw(mi), error=function(e) NULL)
      if (!is.null(iv)) { ivw_est <- iv@Estimate; ivw_se <- iv@StdError; ivw_p <- iv@Pvalue }
      if (n >= 3) {
        eg <- tryCatch(mr_egger(mi), error=function(e) NULL)
        wm <- tryCatch(mr_median(mi), error=function(e) NULL)
        if (!is.null(eg)) { egger_p <- eg@Pvalue.Est; egger_int_p <- eg@Pvalue.Int }
        if (!is.null(wm)) wmed_p <- wm@Pvalue
        # leave-one-out: remove each SNP in turn and rerun IVW
        loo_p <- sapply(seq_len(n), function(k) {
          mi_k <- mr_input(bx=m$Beta[-k], bxse=m$SE[-k], by=m$beta_out[-k], byse=m$se_out[-k])
          iv_k <- tryCatch(mr_ivw(mi_k), error=function(e) NULL)
          if (is.null(iv_k)) NA_real_ else iv_k@Pvalue
        })
        loo_min_p <- min(loo_p, na.rm=TRUE)
      }
    }

    # Final estimate uses IVW (n>=2); otherwise single-SNP Wald
    if (n >= 2 && !is.na(ivw_est)) {
      est <- ivw_est; se <- ivw_se; pv <- ivw_p
    } else {
      est <- lead$wald; se <- lead$wald_se; pv <- 2*pnorm(-abs(lead$wald/lead$wald_se))
    }

    detail_all[[paste(study,g)]] <- m[, .(gene=g, vid, effectAllele, Beta, SE, Pval, beta_out, se_out, wald, wald_se)]

    res_all[[paste(study,g)]] <- data.table(
      outcome=outcomes[[study]], gene=g, n_instrument=n, Fstat=round(Fstat,0),
      beta=est, se=se, pval=pv, OR=exp(est),
      OR_low=exp(est-1.96*se), OR_high=exp(est+1.96*se),
      ivw_p=ivw_p, egger_p=egger_p, egger_int_p=egger_int_p,
      wmedian_p=wmed_p, loo_min_p=loo_min_p)
  }
  cat("done:", outcomes[[study]], "\n")
}

res <- rbindlist(res_all)
fwrite(res, file.path(OUT, "MR_ld_clump_results.csv"))
fwrite(rbindlist(detail_all, fill=TRUE), file.path(OUT, "MR_ld_clump_instruments_detail.csv"))

cat("\n========== MR results after LD clumping (with full sensitivity) ==========\n")
print(res[, .(outcome, gene, n_instrument, Fstat, OR=round(OR,3),
              CI=paste0("(",round(OR_low,2),"-",round(OR_high,2),")"),
              ivw_p=signif(ivw_p,2), egger_int_p=signif(egger_int_p,2),
              wmedian_p=signif(wmedian_p,2), loo_min_p=signif(loo_min_p,2))])

# ============ Forest plot (primary outcome Nikpay) ============
main <- res[outcome == "CHD (CARDIoGRAM/Nikpay)"]
if (nrow(main) > 0) {
  fp <- copy(main)[order(beta)]
  fp[, gene := factor(gene, levels=gene)]
  fp[, sig := ifelse(pval < 0.05, "p<0.05", "n.s.")]
  p <- ggplot(fp, aes(x=OR, y=gene, color=sig)) +
    geom_vline(xintercept=1, linetype="dashed", color="grey40") +
    geom_errorbar(aes(xmin=OR_low, xmax=OR_high), width=0.2, orientation="y",
                  linewidth=0.8) +
    geom_point(size=4) + scale_x_log10() +
    scale_color_manual(values=c("p<0.05"="firebrick","n.s."="grey60")) +
    labs(x="OR per 1 SD increase in protein level (log scale)", y="", color="") +
    theme_minimal(base_size=14, base_family=FAM) +
    theme(legend.position="top",
          legend.text=element_text(size=13),
          legend.margin=margin(0,0,0,0),
          legend.box.spacing=unit(2,"pt"),
          legend.key.spacing.x=unit(4,"pt"),
          axis.text.y=element_text(size=13),
          axis.text.x=element_text(size=12),
          axis.title.x=element_text(size=13),
          panel.grid.minor=element_blank(),
          plot.margin=margin(4,8,4,4))
  cairo_pdf(file.path(OUT, "forest_CHD_Nikpay.pdf"), width=7.0, height=2.9, family=FAM)
  print(p); dev.off()
}
cat("\nDone!\n")
