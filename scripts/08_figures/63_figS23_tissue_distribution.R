# =============================================================================
# 08 Figures | Figure S23 - tissue distribution in the top-100 ranking
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : reversal ranking
# Outputs : Additional file 2: Figure S23
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS23_tissue_distribution.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Supplementary Fig. S23 - tissue distribution of candidate drugs in the
# reversal ranking. Unified heatmap style (no title, 45-degree x labels,
# no pure-white cells, light neutral for zero).
suppressMessages({library(data.table); library(ggplot2)})
OUT <- file.path(RESULTS, "figures", "supplementary_figures")
TOP <- file.path(RESULTS, "05_drug_reversal", "top100_per_tissue")
FAM <- FONT_FAMILY

cv <- fread(CV_TISSUES)$tissue
map <- fread(LINCS_SIG_MAP, select = c(1,3,4),
             col.names = c("sig","drug","ptype"))
map <- unique(map[!is.na(drug) & drug != "" & ptype == "trt_cp"])

cnt <- rbindlist(lapply(cv, function(tis) {
  d <- fread(file.path(TOP, paste0(tis, "_top100.csv")))
  d <- merge(d, map, by.x = "drug", by.y = "sig", all.x = FALSE)
  d[, .(n = .N, tot = 38*100), by = .(drug = drug.y)][, tissue := tis]
}))
cnt[, frac := n / tot]
# tissue specificity: share of a drug's top-100 entries falling in one tissue
spec <- cnt[, .(maxfrac = max(frac), total = sum(frac)), by = drug][order(-maxfrac)]
top <- head(spec$drug, 25)

m <- cnt[drug %in% top]
mm <- dcast(m, drug ~ tissue, value.var = "n", fill = 0)
mm <- mm[match(top, drug)]

long <- melt(mm, id.vars = "drug", variable.name = "tissue", value.name = "n")
long[, drug   := factor(drug, levels = rev(top))]
long[, tissue := factor(gsub("_", " ", tissue), levels = gsub("_", " ", cv))]

p <- ggplot(long, aes(tissue, drug, fill = n)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  scale_fill_gradient(low = "#FFF6E5", high = "#8C2F2F",
                      na.value = "#C9C9C9",
                      breaks = c(0, 5, 10, 15, 20),
                      name = "Top-100\nentries") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = FAM) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey15"),
        axis.text.y = element_text(size = 7, colour = "grey15"),
        legend.title = element_text(size = 7),
        legend.text  = element_text(size = 6.5),
        legend.key.height = unit(0.5, "lines"),
        plot.margin = margin(4, 4, 4, 4))

cairo_pdf(file.path(OUT, "FigS23_drug_tissue_distribution.pdf"),
          width = 5.8, height = 5.0)
print(p); dev.off()
cat("ok\n")
