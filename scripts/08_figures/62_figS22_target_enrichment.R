# =============================================================================
# 08 Figures | Figure S22 - target enrichment among TWAS genes
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : candidate targets; TWAS genes
# Outputs : Additional file 2: Figure S22
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS22_target_enrichment.R)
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
OUT <- file.path(RESULTS, "figures", "supplementary_figures")
FAM <- FONT_FAMILY
d <- data.table(
  grp = factor(c("All genes\n(genome)", "All LINCS compounds\n(targets)", "Top-200 candidates\n(targets)"),
               levels = c("All genes\n(genome)", "All LINCS compounds\n(targets)", "Top-200 candidates\n(targets)")),
  pct = c(6.6, 8.2, 8.5))
p <- ggplot(d, aes(grp, pct, fill = grp)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.45, size = 3, family = FAM) +
  scale_fill_manual(values = c("#B4544A", "#8C8C8C", "#C9C4BD")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16)), limits = c(0, 10)) +
  labs(x = NULL, y = "% of targets that are disease genes (|Z|>3)") +
  theme_classic(base_size = 9, base_family = FAM) +
  theme(axis.line = element_line(linewidth = 0.4),
        axis.ticks = element_line(linewidth = 0.4),
        axis.text.x = element_text(size = 8, colour = "grey15"),
        axis.text.y = element_text(size = 8, colour = "grey15"),
        axis.title.y = element_text(size = 8.5),
        plot.margin = margin(6, 6, 6, 6))
cairo_pdf(file.path(OUT, "FigS22_target_disease_gene_enrichment.pdf"), width = 4.2, height = 3.4)
print(p); dev.off()
cat("ok\n")
