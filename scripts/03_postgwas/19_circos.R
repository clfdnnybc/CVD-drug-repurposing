# =============================================================================
# 03 Post-GWAS | Chromosomal distribution of disease genes (circos)
# -----------------------------------------------------------------------------
# Purpose : Circos plot of gene positions and trait links.
# Inputs  : df_significant.rds
# Outputs : circos figure
# Paper   : Results 3.2
# Origin  : author's original analysis script (twas_downstream/9_circos/regen_circos.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(circlize)})
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "03_postgwas", "circos")

d <- fread(file.path(OUT, "circos_gene_positions.csv"))
d[, chr := as.integer(gsub("X","23", CHRLOCCHR))]
d <- d[chr >= 1 & chr <= 22]

# GRCh38 chromosome lengths (bp)
chr_len <- c("1"=248956422,"2"=242193529,"3"=198295559,"4"=190214555,"5"=181538259,
             "6"=170805979,"7"=159345973,"8"=145138636,"9"=138394717,"10"=133797422,
             "11"=135086622,"12"=133275309,"13"=114364328,"14"=107043718,"15"=101991189,
             "16"=90338345,"17"=83257441,"18"=80373285,"19"=58617616,"20"=64444167,
             "21"=46709983,"22"=50818468)

# Trait colours (default palette)
traits <- unique(d$trait)
cols <- setNames(rainbow(length(traits)), traits)

cairo_pdf(file.path(OUT, "circos_twas_genes.pdf"), width=10, height=10, family=FAM)
circos.clear()
circos.par("track.height" = 0.1, cell.padding = c(0,0,0,0))
circos.initialize(factors = names(chr_len), xlim = cbind(rep(0,22), as.numeric(chr_len)))

# Chromosome track
circos.track(ylim = c(0,1), bg.border = "grey80",
  panel.fun = function(x, y) {
    chr <- CELL_META$sector.index
    circos.text(CELL_META$xcenter, CELL_META$ycenter, chr, cex=0.6,
                facing="clockwise", niceFacing=TRUE)
  })

# Gene position points
for (i in seq_len(nrow(d))) {
  circos.points(x = d$CHRLOC[i], y = 0.5, sector.index = as.character(d$chr[i]),
                col = cols[d$trait[i]], pch = 16, cex = 0.5)
}

legend("bottomleft", legend=names(cols), col=cols, pch=16, cex=0.55, ncol=2, bty="n")
title("Chromosomal distribution of top 150 TWAS significant genes (color = strongest associated trait)")
circos.clear()
dev.off()
cat("Done\n")
