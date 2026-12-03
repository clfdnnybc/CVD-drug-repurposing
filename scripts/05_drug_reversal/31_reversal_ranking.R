# =============================================================================
# 05 Drug reversal | Aggregate the reversal ranking
# -----------------------------------------------------------------------------
# Purpose : Count top-100 appearances across 1862 tissue-trait combinations.
# Inputs  : per-tissue top-100 tables
# Outputs : Fig. 5A, 5B; Table S11
# Paper   : Results 3.5; Fig. 5A-B
# Origin  : author's original analysis script (drug_downstream/0_reversal_ranking/run.R)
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
FAM <- FONT_FAMILY   # same source as Helvetica, crisper for English labels
OUT <- file.path(RESULTS, "05_drug_reversal", "ranking")

# ============ 1. Read the raw reversal ranking output (direct product of main.R) ============
files <- list.files(file.path(OUT, "per_tissue_top100"), pattern = "_top100[.]csv$", full.names = TRUE)
rank <- rbindlist(lapply(files, function(f) {
  dt <- fread(f); dt[, tissue := gsub("_top100[.]csv$", "", basename(f))]; dt
}), use.names = TRUE, fill = TRUE)
cat("[1] Raw ranking output:", nrow(rank), "rows (top100 per tissue×trait)\n")
cat("    Tissues:", uniqueN(rank$tissue), " Traits:", uniqueN(rank$trait), "\n")

# ============ 2. Figure 1: correlation score distribution (raw matrix values) ============
melt_dt <- melt(rank[, .(pearson, spearman)], measure.vars = c("pearson","spearman"),
                variable.name = "method", value.name = "cor")
p1 <- ggplot(melt_dt, aes(x = cor, fill = method)) +
  geom_histogram(bins = 80, alpha = 0.6, position = "identity") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  scale_fill_manual(values = c("pearson" = "#377EB8", "spearman" = "#E41A1C"),
                    labels = c("Pearson", "Spearman")) +
  labs(x = "Correlation coefficient", y = "Count", fill = "Method") +
  theme_minimal(base_size = 14, base_family = FAM) +
  theme(legend.position = "top",
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 13),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        axis.text = element_text(size = 13),
        axis.title = element_text(size = 13),
        plot.margin = margin(4, 8, 4, 4))
cairo_pdf(file.path(OUT, "fig1_correlation_distribution.pdf"), width = 8.0, height = 3.4, family = FAM)
print(p1); dev.off()

# ============ 3. Drug ranking (by top100 appearance count) ============
sig_info <- fread(LINCS_SIG_MAP,
                  select = c("sig_id","pert_iname","pert_type"))
rank2 <- merge(rank, sig_info, by.x = "drug", by.y = "sig_id", all.x = TRUE)
cp <- rank2[pert_type == "trt_cp"]
cat("[2] Compound (trt_cp) records:", nrow(cp), " unique drugs:", uniqueN(cp$pert_iname), "\n")

drug_rank <- cp[, .(n_top100 = .N,
                    n_tissues = uniqueN(tissue),
                    n_traits = uniqueN(trait),
                    mean_avg_rank = mean(avg_rank)), by = pert_iname][order(-n_top100)]
fwrite(drug_rank, file.path(OUT, "drug_ranking_summary.csv"))

# ============ 4. Figure 2: Top30 drugs (raw ranking) ============
top30 <- drug_rank[1:30]
top30[, pert_iname := factor(pert_iname, levels = rev(pert_iname))]
p2 <- ggplot(top30, aes(x = pert_iname, y = n_top100)) +
  geom_col(fill = "#E41A1C", width = 0.7) +
  geom_text(aes(label = n_top100), hjust = -0.2, size = 3, family = FAM) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "", y = "Number of top-100 appearances") +
  theme_minimal(base_size = 12, base_family = FAM) +
  theme(axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 11),
        axis.title.x = element_text(size = 11),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 6, 4, 4))
cairo_pdf(file.path(OUT, "fig2_top30_drugs.pdf"), width = 4.2, height = 6.4, family = FAM)
print(p2); dev.off()

cat("\n=== Raw ranking Top10 ===\n")
print(head(drug_rank[, .(pert_iname, n_top100, n_tissues, n_traits,
                         mean_avg_rank = round(mean_avg_rank,1))], 10))
cat("\nDone! Output in", OUT, "\n")
