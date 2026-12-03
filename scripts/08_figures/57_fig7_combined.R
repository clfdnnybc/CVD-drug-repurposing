# =============================================================================
# 08 Figures | Fig. 7 composite panel
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : Fig. 7 panels
# Outputs : Fig. 7
# Paper   : Fig. 7
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig7_combined.R)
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
# Combined Fig 7 —— A(CTD cross-validation) top row; B(DTSEA-refined candidates) bottom row, full width
# Output: manuscript_assets/combined/Fig7_combined.pdf
# Run: Rscript make_Fig7_combined.R
# =====================================================================
suppressMessages({library(png); library(grid)})

FAM  <- "Helvetica"
FIG  <- file.path(ROOT, "manuscript")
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

A <- crop_white(read_pdf(file.path(FIG, "Fig7A_CTD_validation.pdf")))
B <- crop_white(read_pdf(file.path(FIG, "Fig7B_two_stage_ranking.pdf")))

aA <- dim(A)[1] / dim(A)[2]
aB <- dim(B)[1] / dim(B)[2]

W <- 511; mar <- 6; lbl <- 13; gut <- 4; gap <- 12
wFull <- W - 2 * mar
LAYOUT <- Sys.getenv("LAYOUT", "stack")        # stack = top/bottom rows; side = left/right columns

if (LAYOUT == "side") {
  # ---------- Side by side: widths allocated by the given ratio (A is less informative, default only 40%) ----------
  fracB <- as.numeric(Sys.getenv("FRAC_B", "0.60"))
  avail <- wFull - gap
  wB <- avail * fracB
  wA <- avail - wB
  hRow <- max(wA * aA, wB * aB)
  H <- mar + lbl + gut + hRow + mar
  out <- file.path(COMB, "Fig7_combined_horizontal.pdf")

  cairo_pdf(out, width = W / 72, height = H / 72, family = FAM)
  grid.newpage()
  pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))
  yTop <- H - mar
  grid.text("A", x = unit(mar, "pt"), y = unit(yTop, "pt"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
  grid.text("B", x = unit(mar + wA + gap, "pt"), y = unit(yTop, "pt"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
  yTopPanel <- yTop - lbl - gut
  hA <- wA * aA
  hB <- wB * aB
  hMax <- max(hA, hB)
  # Both blocks are vertically centered within the row so a short A does not leave a large blank area at lower left
  grid.raster(A, x = unit(mar + wA / 2, "pt"), y = unit(yTopPanel - hMax / 2, "pt"),
              width = unit(wA, "pt"), interpolate = TRUE)
  grid.raster(B, x = unit(mar + wA + gap + wB / 2, "pt"), y = unit(yTopPanel - hMax / 2, "pt"),
              width = unit(wB, "pt"), interpolate = TRUE)
  dev.off()
  cat(sprintf("saved %s  %.0f x %.0f pt | A %.0fx%.0f  B %.0fx%.0f\n",
              basename(out), W, H, wA, hRow, wB, hRow))
} else {
  # ---------- Top/bottom rows (default) ----------
  hA <- wFull * aA
  hB <- wFull * aB
  H <- mar + lbl + gut + hA + gap + lbl + gut + hB + mar

  cairo_pdf(file.path(COMB, "Fig7_combined.pdf"), width = W / 72, height = H / 72, family = FAM)
  grid.newpage()
  pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))

  yTop <- H - mar
  grid.text("A", x = unit(mar, "pt"), y = unit(yTop, "pt"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
  yA <- yTop - lbl - gut - hA / 2
  grid.raster(A, x = unit(W / 2, "pt"), y = unit(yA, "pt"),
              width = unit(wFull, "pt"), interpolate = TRUE)

  yBTop <- yA - hA / 2 - gap
  grid.text("B", x = unit(mar, "pt"), y = unit(yBTop, "pt"), just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
  grid.raster(B, x = unit(W / 2, "pt"), y = unit(mar + hB / 2, "pt"),
              width = unit(wFull, "pt"), interpolate = TRUE)

  dev.off()
  cat(sprintf("saved Fig7_combined.pdf  %.0f x %.0f pt | A %.0fx%.0f  B %.0fx%.0f\n",
              W, H, wFull, hA, wFull, hB))
}
