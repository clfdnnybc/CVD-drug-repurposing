# =============================================================================
# 03 Post-GWAS | Export the trait network for Cytoscape
# -----------------------------------------------------------------------------
# Purpose : Node geometry, colour and size pre-computed for manual layout.
# Inputs  : trait network tables
# Outputs : trait_network.xgmml
# Paper   : Fig. 2B
# Origin  : author's original analysis script (output/R/export_network_xgmml.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# ============================================================
# Export the trait shared-gene network as XGMML (Cytoscape native format)
# — concentric-circle layout coordinates, node size, node colour and edge weight are all precomputed and written
#    opening it in Cytoscape gives the finished layout, with no plugin and no Layout run required
#
# Run:
#   conda run -n RRR Rscript ~/Desktop/output/R/export_network_xgmml.R
#
# Output: ~/Desktop/output/trait_network.xgmml
#
# Concentric-circle rule: higher degree is closer to the centre, lower degree to the outer rings
# ============================================================

suppressMessages(library(data.table))
source(file.path(ROOT, "config", "simplified_labels.R"))

# ---------------- Parameters ----------------
JAC_THRESHOLD <- 0.10   # edge threshold (0.10 = 148 edges; 0.05 = 230 edges)
MAX_CHARS     <- 12     # [display] maximum characters per label line (balanced wrapping)

# --- Display size: follows the font ---
LABEL_PT      <- 30     # must match Cytoscape's Label Font Size
PAD_X         <- 52     # horizontal padding (a 30pt font needs more width)
LINE_H        <- 39     # line height scales with font size
PAD_Y         <- 32     # vertical padding

# --- Layout parameters: fixed at the previous version's values so node coordinates stay identical ---
LAYOUT_PT     <- 12     # font size used by the previous layout
L_PAD_X       <- 18     # horizontal margin from the previous version
L_MAX_CHARS   <- 18     # wrap width from the previous version (greedy algorithm); do not change or coordinates will shift
RING_STEP     <- 340    # radius difference between adjacent rings (increase after enlarging the font to avoid overlap)
RING_FILL     <- 0.72   # fraction of ring circumference used
NODE_GAP      <- 46     # minimum spacing between adjacent nodes on the same ring

COL_LOW       <- c(245, 205, 120)   # low-degree colour (255,247,188 → darkened)
COL_HIGH      <- c(200,  60,  55)   # high-degree colour (179,0,0 → lightened)
OUTDIR        <- DERIVED
# --------------------------------------

PX_PER_PT <- 96 / 72

pairs <- fread(file.path(OUTDIR, "trait_network_all_pairs.csv"))
nodes <- fread(file.path(OUTDIR, "trait_network_jaccard_nodes.txt"))
pairs[, `:=`(source = simplified_type[source], target = simplified_type[target])]

# ---- Edges ----
edges <- pairs[jaccard >= JAC_THRESHOLD]
cat(sprintf("[edges] Jaccard >= %.2f : %d edges\n", JAC_THRESHOLD, nrow(edges)))

# ---- degree ----
deg <- rbind(edges[, .(node = source)], edges[, .(node = target)])[, .N, by = node]
setnames(deg, "N", "degree")
nodes[, degree := deg$degree[match(node, deg$node)]]
nodes[is.na(degree), degree := 0L]
setorder(nodes, -degree)

# ---- Label wrapping ----
# Balanced wrapping: break at word boundaries so that the longest line is as short as possible
# First find a solution with the fewest lines where no line exceeds maxc; if none exists, minimise the longest line
wrap_label <- function(s, maxc = MAX_CHARS) {
  words <- strsplit(s, " ", fixed = TRUE)[[1]]
  n <- length(words)
  if (n == 1 || nchar(s) <= maxc) return(s)
  cands <- list()
  for (L in 2:n) {
    comb <- combn(n - 1, L - 1)
    for (c in seq_len(ncol(comb))) {
      cuts  <- c(0, comb[, c], n)
      lines <- sapply(seq_len(L), function(i)
        paste(words[(cuts[i] + 1):cuts[i + 1]], collapse = " "))
      cands[[length(cands) + 1]] <- list(L = L, lines = lines, mx = max(nchar(lines)))
    }
  }
  ok <- Filter(function(x) x$mx <= maxc, cands)
  if (length(ok) > 0) {
    ok <- ok[order(sapply(ok, function(x) x$L), sapply(ok, function(x) x$mx))]
    return(paste(ok[[1]]$lines, collapse = "\n"))
  }
  cands <- cands[order(sapply(cands, function(x) x$mx))]
  paste(cands[[1]]$lines, collapse = "\n")
}
# Previous version's greedy wrapping (used only for layout, so coordinates match the previous version)
wrap_greedy <- function(s, maxc) {
  if (nchar(s) <= maxc) return(s)
  words <- strsplit(s, " ", fixed = TRUE)[[1]]
  lines <- character(0); cur <- ""
  for (w in words) {
    cand <- if (cur == "") w else paste(cur, w)
    if (nchar(cand) <= maxc) cur <- cand else { lines <- c(lines, cur); cur <- w }
  }
  lines <- c(lines, cur)
  if (length(lines) == 2 && nchar(lines[2]) <= 4 && grepl(" ", lines[1])) {
    w1 <- strsplit(lines[1], " ", fixed = TRUE)[[1]]
    lines <- c(paste(w1[-length(w1)], collapse = " "), paste(w1[length(w1)], lines[2]))
  }
  paste(lines, collapse = "\n")
}
longest_line <- function(x) {
  ln <- strsplit(x, "\n", fixed = TRUE)[[1]]; ln[which.max(nchar(ln))]
}

nodes[, lab_layout := sapply(node, wrap_greedy, maxc = L_MAX_CHARS)]   # for layout
nodes[, label      := sapply(node, wrap_label)]                        # for display
nodes[, n_lines    := sapply(strsplit(label, "\n", fixed = TRUE), length)]

measure <- function(strings, pt) {   # given text and font size, return width in pixels
  f <- tempfile(fileext = ".pdf")
  pdf(f, width = 10, height = 10, pointsize = pt)
  on.exit({ dev.off(); unlink(f) })
  strwidth(strings, units = "inches", cex = 1, font = 1) * 72 * PX_PER_PT
}

# Layout width: previous font size + previous wrapping → ring assignment and coordinates stay identical
nodes[, w_layout := pmax(round(measure(sapply(label, longest_line), LABEL_PT) + PAD_X), 45)]

# Display width/height: current font size + new wrapping
nodes[, node_width  := pmax(round(measure(sapply(label, longest_line), LABEL_PT) + PAD_X), 45)]
nodes[, node_height := n_lines * LINE_H + PAD_Y]

# ============================================================
# Concentric-circle layout: fill ring by ring in descending degree order
# ============================================================
rem <- copy(nodes)[, idx := .I]
ring_id <- integer(0); ring_ang <- numeric(0); r <- 0L; done <- 0L
while (nrow(rem) > 0) {
  R <- if (r == 0L) 0 else r * RING_STEP
  if (R == 0) {
    take <- 1L                                        # place 1 node at the centre (highest degree)
  } else {
    circ <- 2 * pi * R * RING_FILL
    used <- 0; take <- 0L
    for (i in seq_len(nrow(rem))) {
      w <- rem$w_layout[i] + NODE_GAP      # ring assignment uses layout width, so coordinates are unaffected by display font size
      if (used + w > circ) break
      used <- used + w; take <- take + 1L
    }
    take <- max(take, 1L)
  }
  chunk <- rem[seq_len(take)]
  # evenly distribute by angle around the ring (the centre ring has only 1 point)
  ang <- if (take == 1L) 0 else seq(-pi / 2, -pi / 2 + 2 * pi, length.out = take + 1)[-(take + 1)]
  ring_id  <- c(ring_id, rep(r, take))
  ring_ang <- c(ring_ang, ang)
  done <- done + take
  rem <- rem[-seq_len(take)]
  r <- r + 1L
}
nodes[, `:=`(ring_id = ring_id, ang = ring_ang)]
nodes[, `:=`(x = ring_id * RING_STEP * cos(ang),
             y = ring_id * RING_STEP * sin(ang))]
# Shift into positive coordinates
nodes[, `:=`(x = x - min(x) + 200, y = y - min(y) + 200)]

cat(sprintf("[layout] concentric circles: %d rings, canvas %.0f x %.0f px\n",
            max(nodes$ring_id) + 1, max(nodes$x) + 200, max(nodes$y) + 200))
cat("[layout] nodes per ring:", paste(table(nodes$ring_id), collapse = " / "), "\n")
cat("[layout] centre node:", nodes[ring_id == 0]$node, "\n")

# ---- Colour: degree → light yellow to dark red ----
dmin <- min(nodes$degree); dmax <- max(nodes$degree)
nodes[, t := if (dmax > dmin) (degree - dmin) / (dmax - dmin) else 0]
nodes[, fill := rgb(COL_LOW[1]  + t * (COL_HIGH[1]  - COL_LOW[1]),
                    COL_LOW[2]  + t * (COL_HIGH[2]  - COL_LOW[2]),
                    COL_LOW[3]  + t * (COL_HIGH[3]  - COL_LOW[3]), maxColorValue = 255)]

# ============================================================
# Write XGMML
# ============================================================
esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE);  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}
nodes[, nid := as.character(.I)]
edge_out <- merge(edges, nodes[, .(source = node, sid = nid)], by = "source")
edge_out <- merge(edge_out, nodes[, .(target = node, tid = nid)], by = "target")

con <- file(file.path(OUTDIR, "trait_network.xgmml"), "w", encoding = "UTF-8")
W <- function(...) cat(..., "\n", sep = "", file = con)
W('<?xml version="1.0" encoding="UTF-8"?>')
W('<graph id="TraitNetwork" label="TraitNetwork" directed="0" ',
  'xmlns="http://www.cs.rpi.edu/XGMML" ',
  'xmlns:dc="http://purl.org/dc/elements/1.1/" ',
  'xmlns:xlink="http://www.w3.org/1999/xlink" ',
  'xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" ',
  'xmlns:cy="http://www.cytoscape.org">')
W('  <att name="networkMetadata"><rdf:RDF><rdf:Description rdf:about="http://www.cytoscape.org/"/></rdf:RDF></att>')

for (i in seq_len(nrow(nodes))) {
  W(sprintf('  <node id="%s" label="%s">', nodes$nid[i], esc(nodes$label[i])))
  W(sprintf('    <att name="name" value="%s" type="string"/>', esc(nodes$node[i])))
  W(sprintf('    <att name="degree" value="%d" type="integer"/>', nodes$degree[i]))
  W(sprintf('    <att name="total_genes" value="%d" type="integer"/>', nodes$total_genes[i]))
  W(sprintf('    <att name="ring" value="%d" type="integer"/>', nodes$ring_id[i]))
  W(sprintf('    <graphics x="%.1f" y="%.1f" w="%.1f" h="%.1f" type="round_rectangle" fill="%s" outline="#4D4D4D" width="1.0"/>',
            nodes$x[i], nodes$y[i], nodes$node_width[i], nodes$node_height[i], nodes$fill[i]))
  W('  </node>')
}
for (i in seq_len(nrow(edge_out))) {
  W(sprintf('  <edge id="e%d" label="%.3f" source="%s" target="%s">',
            i, edge_out$jaccard[i], edge_out$sid[i], edge_out$tid[i]))
  W(sprintf('    <att name="weight" value="%.4f" type="real"/>', edge_out$jaccard[i]))
  W(sprintf('    <att name="shared_genes" value="%d" type="integer"/>', edge_out$shared_genes[i]))
  W('    <graphics width="1.0" fill="#999999" cy:bend="0.3"/>')
  W('  </edge>')
}
W('</graph>'); close(con)

cat("\nDone:", file.path(OUTDIR, "trait_network.xgmml"), "\n\n")
cat("=== Ring distribution ===\n")
print(nodes[, .(nodes = .N, degree_range = paste(range(degree), collapse = "-")), by = ring_id][order(ring_id)])
cat("\n=== Centre and inner ring ===\n")
print(nodes[ring_id <= 1, .(node, degree, ring_id, node_width)])
cat("\nNode attributes: name, degree, total_genes, ring\n")
cat("Edge attributes:   weight (Jaccard), shared_genes\n")
