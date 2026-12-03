# =============================================================================
# 08 Figures | Figure S19 - tissue specificity of DTSEA NES
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : DTSEA results
# Outputs : Additional file 2: Figure S19
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS19_tissue_specificity.R)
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
cv <- fread(CV_TISSUES)$tissue
d  <- fread(DTSEA_COMBINED,
            select=c("drug_id","NES","tissue"))
d  <- d[tissue %in% cv & is.finite(NES)]
m  <- d[, .(nes=mean(NES,na.rm=TRUE)), by=.(drug_id,tissue)]
cnt <- m[, .(n=.N), by=drug_id]
mn  <- merge(m[, .(mu=mean(nes)), by=drug_id], cnt, by="drug_id")[n>=10][order(-mu)]
top <- head(mn$drug_id, 34)
mm <- dcast(m[drug_id %in% top], drug_id ~ tissue, value.var="nes")
ord <- mn[drug_id %in% top][match(mm$drug_id, drug_id)][order(-mu)]$drug_id
long <- melt(mm, id.vars="drug_id", variable.name="tissue", value.name="nes")
long[, drug := factor(drug_id, levels=rev(ord))]
long[, tissue := factor(gsub("_"," ",tissue), levels=gsub("_"," ",cv))]
rng <- range(long$nes, na.rm = TRUE)
p <- ggplot(long, aes(tissue, drug, fill=nes)) +
  geom_tile(colour="white", linewidth=0.3) +
  scale_fill_gradientn(colours=c("#2166AC","#92C5DE","#FFF3C4","#F4A582","#B2182B"),
                       values=scales::rescale(c(rng[1], (rng[1]+0)/2, 0, (0+rng[2])/2, rng[2]), from=rng), na.value="#BDBDBD", name="NES\n(grey: not ranked)") +
  labs(x=NULL, y=NULL) +
  theme_minimal(base_size=8, base_family=FAM) +
  theme(panel.grid=element_blank(),
        axis.text.x=element_text(angle=45, hjust=1, size=7, colour="grey15"),
        axis.text.y=element_text(size=6.5, colour="grey15"),
        legend.title=element_text(size=7), legend.text=element_text(size=6.5),
        legend.key.height=unit(0.5,"lines"), plot.margin=margin(4,4,4,4))
cairo_pdf(file.path(OUT,"FigS19_DTSEA_tissue_specificity.pdf"), width=5.6, height=5.6)
print(p); dev.off(); cat("ok\n")
