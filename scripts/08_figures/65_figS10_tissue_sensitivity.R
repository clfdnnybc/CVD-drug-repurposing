# =============================================================================
# 08 Figures | Figure S10 - stability of the ranking across tissue scopes
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : reversal ranking
# Outputs : Additional file 2: Figure S10
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_Fig_tissue_sensitivity.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Percentile rank of the 11 candidates under three tissue scopes (heatmap).
suppressMessages({library(data.table); library(ggplot2)})
D <- file.path(RESULTS, "07_validation", "new_analyses")

d <- fread(file.path(D, "TableS17_tissue_sensitivity_candidates.csv"))
summ <- fread(file.path(D, "TableS17_tissue_sensitivity_summary.csv"))
DEN  <- setNames(summ$n_compounds, c("1","2","3"))
long <- melt(d, id.vars = "compound",
             measure.vars = c("rank_all49","rank_cv12","rank_h5"),
             variable.name = "scope_i", value.name = "rank")
long[, variable := match(scope_i, c("rank_all49","rank_cv12","rank_h5"))]
long[, scope := factor(variable, levels = 1:3,
                       labels = c("All 49 tissues", "12 CV tissues", "Heart + artery"))]
long[, ntot := as.integer(DEN[as.character(variable)])]
long[, pct := 100 * rank / ntot]
long[, lab := tools::toTitleCase(compound)]
long[, lab := factor(lab, levels = rev(tools::toTitleCase(d[order(rank_all49)]$compound)))]
long[, txt := ifelse(pct < 0.1, sprintf("%.2f", pct), sprintf("%.1f", pct))]

p <- ggplot(long, aes(x = scope, y = lab, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), size = 2.4, family = "Nimbus Sans", colour = "grey10") +
  scale_fill_gradientn(colours = c("#2C5F8A", "#7FA8C4", "#E8E3D6", "#E0A08A", "#B4544A"),
                       trans = "log10", na.value = "grey90",
                       name = "Percentile\nrank (%)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9, base_family = "Nimbus Sans") +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(size = 8, colour = "grey15"),
        axis.text.y = element_text(size = 8, colour = "grey15"),
        legend.title = element_text(size = 7.5),
        legend.text = element_text(size = 7),
        legend.key.height = unit(0.55, "lines"),
        plot.margin = margin(4, 4, 4, 4))

cairo_pdf(file.path(D, "Fig_tissue_sensitivity.pdf"), width = 4.0, height = 2.9)
print(p); dev.off()
png(file.path(D, "Fig_tissue_sensitivity.png"), width = 4.0, height = 2.9,
    units = "in", res = 300)
print(p); dev.off()
cat("ok\n")
