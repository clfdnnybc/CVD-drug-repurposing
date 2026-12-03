# =============================================================================
# 08 Figures | Figure S20 - correlation of drug NES between tissues
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : DTSEA results
# Outputs : Additional file 2: Figure S20
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS20_tissue_correlation.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Supplementary Fig. S20 - correlation of drug NES between cardiovascular tissues.
suppressMessages({library(data.table); library(ggplot2)})
OUT <- file.path(RESULTS, "figures", "supplementary_figures")
FAM <- FONT_FAMILY

cv <- fread(CV_TISSUES)$tissue
d  <- fread(DTSEA_COMBINED,
            select = c("drug_id","NES","tissue"))
d  <- d[tissue %in% cv & is.finite(NES)]
m  <- d[, .(nes = mean(NES, na.rm = TRUE)), by = .(drug_id, tissue)]
w  <- dcast(m, drug_id ~ tissue, value.var = "nes")
mat <- as.matrix(w[, -1]); rownames(mat) <- w$drug_id
mat <- mat[complete.cases(mat), , drop = FALSE]
C <- cor(mat, use = "pairwise.complete.obs")
hc <- hclust(as.dist(1 - C)); ord <- hc$order
C <- C[ord, ord]

long <- as.data.table(as.table(C))
setnames(long, c("t1","t2","r"))
long[, t1 := factor(gsub("_"," ",t1), levels = gsub("_"," ",rownames(C)))]
long[, t2 := factor(gsub("_"," ",t2), levels = gsub("_"," ",colnames(C)))]

p <- ggplot(long, aes(t1, t2, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  scale_fill_gradientn(colours = c("#2166AC","#92C5DE","#FFF3C4","#F4A582","#B2182B"),
                       values = scales::rescale(c(min(C), (min(C)+median(C))/2, median(C), (median(C)+max(C))/2, max(C)), from = c(min(C), max(C))),
                       limits = c(min(C), max(C)),
                       name = "Pearson r") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = FAM) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey15"),
        axis.text.y = element_text(size = 7, colour = "grey15"),
        legend.title = element_text(size = 7),
        legend.text  = element_text(size = 6.5),
        legend.key.height = unit(0.5, "lines"),
        plot.margin = margin(4, 4, 4, 4))

cairo_pdf(file.path(OUT, "FigS20_DTSEA_tissue_correlation.pdf"),
          width = 5.2, height = 4.6)
print(p); dev.off()
cat("ok\n")
