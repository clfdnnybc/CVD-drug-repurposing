# =============================================================================
# 08 Figures | Figure S24 - tissue-specific reversal signal (NES)
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : DTSEA results
# Outputs : Additional file 2: Figure S24
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS25_tissue_NES.R (numbering before the S7 deletion))
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Supplementary Fig. S25 - tissue-specific reversal signal (DTSEA NES).
# Unified heatmap style: no title, 45-degree x labels, continuous palette,
# no pure-white cells, light neutral for missing entries, thin grid lines.
suppressMessages({library(data.table); library(ggplot2)})
OUT <- file.path(RESULTS, "figures", "supplementary_figures")
FAM <- FONT_FAMILY

cv <- fread(CV_TISSUES)$tissue
d  <- fread(DTSEA_COMBINED,
            select = c("drug_id", "NES", "tissue"))
d  <- d[tissue %in% cv & is.finite(NES)]
m  <- d[, .(nes = mean(NES, na.rm = TRUE)), by = .(drug_id, tissue)]
sdv <- m[, .(s = sd(nes), n = .N), by = drug_id][n >= 8][order(-s)]
top <- head(sdv$drug_id, 25)

mm <- dcast(m[drug_id %in% top], drug_id ~ tissue, value.var = "nes")
ord <- sdv[drug_id %in% top][match(mm$drug_id, drug_id)][order(-s)]$drug_id
mm  <- mm[match(ord, drug_id)]

long <- melt(mm, id.vars = "drug_id", variable.name = "tissue", value.name = "nes")
long[, drug_id := factor(drug_id, levels = rev(ord))]
long[, tissue  := factor(gsub("_", " ", tissue), levels = gsub("_", " ", cv))]

rng <- range(long$nes, na.rm = TRUE)
p <- ggplot(long, aes(tissue, drug_id, fill = nes)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  scale_fill_gradientn(colours = c("#2166AC","#92C5DE","#FFF3C4","#F4A582","#B2182B"),
                       values = scales::rescale(c(rng[1], (rng[1]+0)/2, 0, (0+rng[2])/2, rng[2]), from = rng), na.value = "#BDBDBD",
                       name = "NES\n(grey: not ranked)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = FAM) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey15"),
        axis.text.y = element_text(size = 7, colour = "grey15"),
        legend.title = element_text(size = 7),
        legend.text  = element_text(size = 6.5),
        legend.key.height = unit(0.5, "lines"),
        plot.margin = margin(4, 4, 4, 4))

cairo_pdf(file.path(OUT, "FigS25_drug_tissue_NES.pdf"), width = 5.6, height = 4.6)
print(p); dev.off()
cat("ok\n")
