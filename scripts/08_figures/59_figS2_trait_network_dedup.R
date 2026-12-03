# =============================================================================
# 08 Figures | Figure S2 - trait network before/after GWAS de-duplication
# -----------------------------------------------------------------------------
# Purpose : Repulsion layout with labels inside nodes.
# Inputs  : trait network tables
# Outputs : Additional file 2: Figure S2
# Paper   : Additional file 2
# Origin  : author's original analysis script (new_analyses/make_FigS2_dedup.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Supplementary Fig. S2 - trait network robustness to GWAS de-duplication.
# Style follows main-text Fig. 3A (inches-based radii, rigid repulsion,
# device sized to content, no titles).
suppressMessages({library(data.table); library(qvalue); library(igraph)})

OUT <- file.path(RESULTS, "figures", "supplementary_figures")
TAB <- file.path(RESULTS, "tables", "supplementary")
FAM <- FONT_FAMILY; CEX <- 0.55

t1  <- fread(file.path(TAB, "TableS1_GWAS38_full.csv"))
cls <- fread(GWAS_MANIFEST)
short <- setNames(cls$simplified_type, cls$GWAS)
nr <- t1[in_nonredundant_set == "yes"]$name

df <- readRDS(DF_COMBINED); setDT(df)
df[, qv := qvalue(pvalue, fdr.level = 0.05)$qvalues]
sig  <- df[qv < 0.05]
nrec <- sig[, .N, by = trait]

shorten <- function(x) {
  x <- ifelse(x %in% names(short), short[x], x)
  x <- gsub(" \\(no excl\\)", "", x)
  x <- gsub("Hypertensive renal", "HTN renal", x)
  x <- gsub("Hypertensive", "HTN", x)
  x <- gsub("Atherosclerotic (secondary)", "Atheroscl. 2nd", x, fixed = TRUE)
  x <- gsub("Mother heart (Ben)", "Mother-B", x, fixed = TRUE)
  x <- gsub("Father heart (Ben)", "Father-B", x, fixed = TRUE)
  x <- gsub("Sibling heart (Ben)", "Sibling-B", x, fixed = TRUE)
  x
}

build <- function(keep) {
  keep <- intersect(nrec[N >= 50]$trait, keep)
  g <- unique(sig[trait %in% keep, .(trait, gene = gene_name)])
  S <- split(g$gene, g$trait); tr <- names(S); m <- length(tr)
  ed <- data.table(from = character(), to = character())
  for (i in 1:(m-1)) for (j in (i+1):m) {
    v <- length(intersect(S[[i]], S[[j]])) / length(union(S[[i]], S[[j]]))
    if (v >= 0.10) ed <- rbind(ed, data.table(from = tr[i], to = tr[j]))
  }
  g2 <- graph_from_data_frame(ed, vertices = data.table(name = tr), directed = FALSE)
  set.seed(11); L <- layout_with_fr(g2, niter = 3000)
  L <- L / max(abs(L))
  lab <- shorten(tr)
  dup <- duplicated(lab) | duplicated(lab, fromLast = TRUE)
  full <- ifelse(tr %in% names(short), short[tr], tr)
  lab[dup] <- full[dup]                   # traits with duplicate names after shortening fall back to the full trait name
  list(g = g2, P = L, lab = lab,
       comp = components(g2)$membership)
}
A <- build(unique(nrec[N >= 50]$trait))
B <- build(nr)

## measure label widths in inches on a scratch device
tmp <- tempfile(fileext = ".pdf")
cairo_pdf(tmp, width = 7, height = 7, pointsize = 12, family = FAM)
par(mar = c(0,0,0,0), ps = 12, family = FAM)
plot.new(); plot.window(xlim = c(0,7), ylim = c(0,7), asp = 1)
wA <- strwidth(A$lab, cex = CEX, units = "user")
wB <- strwidth(B$lab, cex = CEX, units = "user")
dev.off(); unlink(tmp)

prep <- function(obj, w, span) {
  P <- obj$P * span
  r_txt <- w/2 + 0.035
  deg <- degree(obj$g)
  r_deg <- 0.08 + (deg - min(deg)) / max(1, max(deg)-min(deg)) * 0.10
  RAD <- pmax(r_txt, r_deg)
  n <- nrow(P)
  for (it in 1:3000) {
    worst <- 0
    for (i in 1:(n-1)) for (j in (i+1):n) {
      dx <- P[j,1]-P[i,1]; dy <- P[j,2]-P[i,2]; d <- sqrt(dx^2+dy^2)
      need <- RAD[i]+RAD[j]+0.10
      if (d >= need) next
      if (d < 1e-6) { dx <- runif(1,-1,1); dy <- runif(1,-1,1); d <- sqrt(dx^2+dy^2) }
      ov <- (need-d)/2; ux <- dx/d; uy <- dy/d
      P[i,] <- P[i,] - c(ux,uy)*ov; P[j,] <- P[j,] + c(ux,uy)*ov
      worst <- max(worst, need-d)
    }
    if (worst < 1e-3) break
  }
  P[,1] <- P[,1]-mean(P[,1]); P[,2] <- P[,2]-mean(P[,2])
  mx <- max(RAD) + 0.06
  list(P = P, RAD = RAD, comp = obj$comp,
       xr = range(P[,1]) + c(-mx, mx), yr = range(P[,2]) + c(-mx, mx))
}

pa <- prep(A, wA, 4.6)
pb <- prep(B, wB, 3.6)

Wpx <- max(diff(pa$xr), diff(pb$xr))
Hpx <- diff(pa$yr) + diff(pb$yr) + 0.30

COMP <- hcl(h = seq(15, 375, length = 5)[1:4], c = 40, l = 87)
GAP <- 0.22
hA <- diff(pa$yr); hB <- diff(pb$yr)
yA0 <- hB + GAP          # bottom of panel a
yB0 <- 0                 # bottom of panel b

cairo_pdf(file.path(OUT, "FigS2_GWAS_dedup_robustness.pdf"),
          width = Wpx, height = hA + hB + GAP, pointsize = 12, family = FAM)
par(mar = c(0,0,0,0), ps = 12, family = FAM)
plot.new(); plot.window(xlim = c(0, Wpx), ylim = c(0, hA + hB + GAP), asp = 1)

draw <- function(obj, p, y0, tag, dx) {
  P <- p$P; P[,1] <- P[,1] - p$xr[1] + dx; P[,2] <- P[,2] - p$yr[1] + y0
  el <- as_edgelist(obj$g, names = FALSE)
  segments(P[el[,1],1], P[el[,1],2], P[el[,2],1], P[el[,2],2],
           col = "grey80", lwd = 1.0)
  cols <- COMP[as.integer(factor(p$comp))]
  symbols(P[,1], P[,2], circles = p$RAD, inches = FALSE, add = TRUE,
          bg = cols, fg = "grey35", lwd = 0.8)
  text(P[,1], P[,2], obj$lab, cex = CEX, family = FAM, col = "grey10")
  text(dx, y0 + diff(p$yr) - 0.02, tag, cex = 1.05, font = 2, family = FAM, adj = c(0, 1))
}

draw(B, pb, yB0, "b", (Wpx - diff(pb$xr))/2)
draw(A, pa, yA0, "a", (Wpx - diff(pa$xr))/2)
dev.off()
cat("saved\n")
