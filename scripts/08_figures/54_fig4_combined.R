# =============================================================================
# 08 Figures | Fig. 4 composite panel
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : Fig. 4 panels
# Outputs : Fig. 4
# Paper   : Fig. 4
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig4_combined.R)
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
# Combined Fig 4 —— A(MR forest plot) + B(target tissue-expression heatmap)
# Output: manuscript_assets/combined/Fig4_combined.pdf
# Run: Rscript make_Fig4_combined.R
# =====================================================================
suppressMessages({library(png); library(grid)})
FAM <- "Helvetica"
FIG <- file.path(FIGURES, "panels")
COMB <- file.path(FIGURES, "combined")

read_pdf <- function(f, dpi = 400) {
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
  if (length(d) == 3) img[r1:r2, c1:c2, , drop = FALSE] else img[r1:r2, c1:c2, , drop = FALSE]
}

A <- crop_white(read_pdf(file.path(FIG, "Fig4A_MR_forest.pdf")))
B <- crop_white(read_pdf(file.path(FIG, "Fig4B_tissue_expression.pdf")))

aA <- dim(A)[1] / dim(A)[2]
aB <- dim(B)[1] / dim(B)[2]

W <- 511; mar <- 6; lbl <- 13; gut <- 4
wA <- W - 2 * mar
hA <- wA * aA
wB <- W - 2 * mar
hB <- wB * aB
gap <- 12

H <- mar + lbl + gut + hA + gap + lbl + gut + hB + mar

cairo_pdf(file.path(COMB, "Fig4_combined.pdf"),
          width = W / 72, height = H / 72, family = FAM)
grid.newpage()
pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))

yA_top <- H - mar
grid.text("A", x = unit(mar, "pt"), y = unit(yA_top, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
yA <- yA_top - lbl - gut - hA / 2
grid.raster(A, x = unit(W / 2, "pt"), y = unit(yA, "pt"),
            width = unit(wA, "pt"), interpolate = TRUE)

yB_top <- yA - hA / 2 - gap
grid.text("B", x = unit(mar, "pt"), y = unit(yB_top, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
yB <- yB_top - lbl - gut - hB / 2
grid.raster(B, x = unit(W / 2, "pt"), y = unit(yB, "pt"),
            width = unit(wB, "pt"), interpolate = TRUE)

dev.off()
cat(sprintf("saved %.0f x %.0f pt | A %.0fx%.0f  B %.0fx%.0f\n", W, H, wA, hA, wB, hB))
