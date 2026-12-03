# =============================================================================
# 08 Figures | Fig. 2 composite panel
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : Fig. 2 panels
# Outputs : Fig. 2
# Paper   : Fig. 2
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig2_combined.R)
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
# Combined Fig 2 —— A(clustering tree) + B(Cytoscape trait network) + C(gene-trait heatmap)
# Note: panels are assembled as 400 dpi bitmaps (grid.raster); the page is uniformly 511 pt wide,
#       consistent with the other combined versions.
# Output: manuscript_assets/combined/Fig2_combined.pdf
# Run: Rscript make_Fig2_combined.R
# =====================================================================
suppressMessages({library(png); library(grid)})
FAM <- "Helvetica"
FIG <- file.path(FIGURES, "panels")
COMB <- file.path(FIGURES, "combined")

read_pdf <- function(f, dpi = 300) {
  pfx <- tempfile()
  system2("pdftoppm", c("-r", dpi, "-png", "-singlefile", shQuote(f), shQuote(pfx)),
          stdout = FALSE, stderr = FALSE)
  png::readPNG(paste0(pfx, ".png"))
}

crop_white <- function(img, tol = 250/255) {
  d <- dim(img)
  g <- if (length(d) == 3) (img[, , 1] + img[, , 2] + img[, , 3]) / 3 else img
  m <- g < tol
  rows <- which(rowSums(m) > 0); cols <- which(colSums(m) > 0)
  if (!length(rows) || !length(cols)) return(img)
  r1 <- rows[1]; r2 <- rows[length(rows)]
  c1 <- cols[1]; c2 <- cols[length(cols)]
  if (length(d) == 3) img[r1:r2, c1:c2, , drop = FALSE] else img[r1:r2, c1:c2, drop = FALSE]
}

A <- crop_white(read_pdf(file.path(FIG, "Fig2A_trait_clustering.pdf")))
B <- crop_white(read_pdf(file.path(RESULTS, "figures", "TraitNetwork.pdf"), dpi = 600))
C <- crop_white(png::readPNG(file.path(FIG, "Fig2C_gene_trait_heatmap.png")))

W <- 511; mar <- 6; gap <- 10; lbl <- 13; gut <- 5
aA <- dim(A)[1] / dim(A)[2]
aB <- dim(B)[1] / dim(B)[2]
aC <- dim(C)[1] / dim(C)[2]

# B spans the full row in height, width proportional; A takes the remaining width
h_row <- 205
gap_ab <- 8
wB <- h_row / aB
wA <- (W - 2 * mar) - gap_ab - wB
hA <- wA * aA
if (hA > h_row) { hA <- h_row; wA <- hA / aA; wB <- (W - 2*mar) - gap_ab - wA }

wC <- W - 2 * mar
h_bot <- wC * aC
h_bot_max <- 272
if (h_bot > h_bot_max) { h_bot <- h_bot_max; wC <- h_bot / aC }

H <- mar + lbl + gut + h_row + gap + lbl + gut + h_bot + mar

cairo_pdf(file.path(COMB, "Fig2_combined.pdf"),
          width = W / 72, height = H / 72, family = FAM)
grid.newpage()
pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))

yA <- H - mar - lbl - gut - h_row / 2
grid.text("A", x = unit(mar, "pt"), y = unit(H - mar, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
grid.raster(A, x = unit(mar + wA / 2, "pt"), y = unit(yA, "pt"),
            width = unit(wA, "pt"), interpolate = TRUE)

xB <- W - mar - wB / 2
grid.text("B", x = unit(W - mar - wB, "pt"), y = unit(H - mar, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
grid.raster(B, x = unit(xB, "pt"), y = unit(yA, "pt"),
            width = unit(wB, "pt"), interpolate = TRUE)

yC_top <- yA - h_row / 2 - gap
grid.text("C", x = unit(mar, "pt"), y = unit(yC_top, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
grid.raster(C, x = unit(W / 2, "pt"), y = unit(mar + h_bot / 2, "pt"),
            width = unit(wC, "pt"), interpolate = TRUE)

dev.off()
cat(sprintf("saved %.0f x %.0f pt | A %.0fx%.0f B %.0fx%.0f C %.0fx%.0f\n",
            W, H, wA, hA, wB, h_row, wC, h_bot))
