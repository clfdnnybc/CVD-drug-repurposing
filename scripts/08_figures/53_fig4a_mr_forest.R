# =============================================================================
# 08 Figures | Fig. 4A - MR forest plot
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : MR results
# Outputs : Fig. 4A
# Paper   : Fig. 4A
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig4A.R)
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
# Fig 4A —— pQTL Mendelian randomization forest plot (primary outcome: CHD, Nikpay)
# Input: 04_genetic_validation/mr/MR_ld_clump_results.csv
# Output: manuscript_assets/Fig4A_MR_forest.pdf (also refreshes the same-named file in the analysis directory)
# Run: Rscript make_Fig4A.R
# =====================================================================
suppressMessages({library(data.table); library(ggplot2)})

FAM <- FONT_FAMILY
FIG <- file.path(FIGURES, "panels")
OUT <- file.path(file.path(RESULTS, "04_genetic_validation", "mr"), "MR_multicohort")

res <- fread(file.path(OUT, "MR_ld_clump_results.csv"))
main <- res[outcome == "CHD (CARDIoGRAM/Nikpay)"]
fp <- copy(main)[order(beta)]
fp[, gene := factor(gene, levels = gene)]
fp[, sig := ifelse(pval < 0.05, "p<0.05", "n.s.")]

p <- ggplot(fp, aes(x = OR, y = gene, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(xmin = OR_low, xmax = OR_high), width = 0.2,
                orientation = "y", linewidth = 0.8) +
  geom_point(size = 4) + scale_x_log10() +
  scale_color_manual(values = c("p<0.05" = "firebrick", "n.s." = "grey60")) +
  labs(x = "OR per 1 SD increase in protein level (log scale)", y = "", color = "") +
  theme_minimal(base_size = 14, base_family = FAM) +
  theme(legend.position = "top",
        legend.text = element_text(size = 13),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        legend.key.spacing.x = unit(4, "pt"),
        axis.text.y = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 8, 4, 4))

for (f in c(file.path(OUT, "forest_CHD_Nikpay.pdf"), file.path(FIG, "Fig4A_MR_forest.pdf"))) {
  cairo_pdf(f, width = 7.0, height = 2.9, family = FAM)
  print(p); dev.off()
  cat("saved:", f, "\n")
}
