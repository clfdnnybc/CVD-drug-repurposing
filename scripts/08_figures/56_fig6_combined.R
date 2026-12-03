# =============================================================================
# 08 Figures | Fig. 6 composite panel
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : Fig. 6 panels
# Outputs : Fig. 6
# Paper   : Fig. 6
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig6_combined.R)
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
# Combined Fig 6 —— A(ATC category distribution) + B(presence/absence of cardiovascular indication) top row;
#                  C(target-pathway enrichment) bottom row, full width
# Output: manuscript_assets/combined/Fig6_combined.pdf
# Run: Rscript make_Fig6_combined.R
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

A <- crop_white(read_pdf(file.path(FIG, "Fig6A_ATC_enrichment.pdf")))
B <- crop_white(read_pdf(file.path(FIG, "Fig6B_indication_stratification.pdf")))
C <- crop_white(read_pdf(file.path(FIG, "Fig6C_target_pathways.pdf")))

aA <- dim(A)[1] / dim(A)[2]
aB <- dim(B)[1] / dim(B)[2]
aC <- dim(C)[1] / dim(C)[2]

W <- 511; mar <- 6; lbl <- 13; gut <- 4; gap <- 12; gapab <- 10

wFull <- W - 2 * mar
# Top row: A and B equal height, widths proportional
hTop <- (wFull - gapab) / (1 / aA + 1 / aB)
wA <- hTop / aA
wB <- hTop / aB
# Bottom row: C full width
wC <- wFull
hBot <- wC * aC

H <- mar + lbl + gut + hTop + gap + lbl + gut + hBot + mar

cairo_pdf(file.path(COMB, "Fig6_combined.pdf"), width = W / 72, height = H / 72, family = FAM)
grid.newpage()
pushViewport(viewport(width = unit(W, "pt"), height = unit(H, "pt")))

yTop <- H - mar
grid.text("A", x = unit(mar, "pt"), y = unit(yTop, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
grid.text("B", x = unit(mar + wA + gapab, "pt"), y = unit(yTop, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
yMid <- yTop - lbl - gut - hTop / 2
grid.raster(A, x = unit(mar + wA / 2, "pt"), y = unit(yMid, "pt"),
            width = unit(wA, "pt"), interpolate = TRUE)
grid.raster(B, x = unit(mar + wA + gapab + wB / 2, "pt"), y = unit(yMid, "pt"),
            width = unit(wB, "pt"), interpolate = TRUE)

yBotTop <- yMid - hTop / 2 - gap
grid.text("C", x = unit(mar, "pt"), y = unit(yBotTop, "pt"), just = c("left", "top"),
          gp = gpar(fontface = "bold", fontsize = 12, fontfamily = FAM))
grid.raster(C, x = unit(W / 2, "pt"), y = unit(mar + hBot / 2, "pt"),
            width = unit(wC, "pt"), interpolate = TRUE)

dev.off()
cat(sprintf("saved %.0f x %.0f pt | A %.0fx%.0f  B %.0fx%.0f  C %.0fx%.0f\n",
            W, H, wA, hTop, wB, hTop, wC, hBot))
