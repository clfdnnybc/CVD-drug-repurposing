# =============================================================================
# 08 Figures | Docking affinity heatmap
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : docking results
# Outputs : figure S15/S16 support
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/dock_heatmap.R)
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
FAM <- FONT_FAMILY
d <- fread(file.path(file.path(RESULTS, "07_validation", "docking"), "final_docking.tsv"))
d[, drug := factor(drug, levels = d[order(affinity_kcal)]$drug)]
p <- ggplot(d, aes(x = target, y = drug, fill = affinity_kcal)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", affinity_kcal)), size = 4.2, family = FAM) +
  scale_fill_gradient(low = "#a50f15", high = "#f7f7f7", name = "Binding energy\n(kcal/mol)") +
  labs(x = "", y = "") +
  theme_minimal(base_size = 13, base_family = FAM) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        panel.grid = element_blank())
cairo_pdf("FigX_docking_heatmap.pdf", width = 7.2, height = 4.4, family = FAM)
print(p); dev.off()
cat("saved\n")
