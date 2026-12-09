# =============================================================================
# 03 Post-GWAS | Export the Fig. S2 trait networks for Cytoscape (XGMML)
# -----------------------------------------------------------------------------
# Purpose : Same geometry rules as Fig. 2B — concentric rings by degree,
#           node boxes sized from label width, fill ramped by degree, edge
#           weight = Jaccard. Opens in Cytoscape already laid out.
# Inputs  : df_combined.rds; Table S1; trait categories
# Outputs : results/networks/FigS2a_trait_network_all.xgmml   (29 traits)
#           results/networks/FigS2b_trait_network_dedup.xgmml (18 traits)
# Paper   : Additional file 2: Figure S2
# Origin  : adapted from output/R/export_network_xgmml.R (Fig. 2B export)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(qvalue)})


OUT <- file.path(RESULTS, "networks"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

TAB <- file.path(TABLES, "supplementary")
JAC_THRESHOLD <- 0.10
MAX_CHARS <- 12
LABEL_PT <- 30; PAD_X <- 52; LINE_H <- 39; PAD_Y <- 32
L_MAX_CHARS <- 18; RING_STEP <- 340; RING_FILL <- 0.72; NODE_GAP <- 46
COL_LOW  <- c(245, 205, 120); COL_HIGH <- c(200, 60, 55)
PX_PER_PT <- 96 / 72

t1  <- fread(file.path(TAB, "TableS1_GWAS38_full.csv"))
cls <- fread(TRAIT_CATEGORIES)
short <- setNames(cls$simplified_type, cls$name)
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
  ed <- data.table(from = character(), to = character(), jaccard = numeric(), shared = integer())
  for (i in seq_len(m-1)) for (j in (i+1):m) {
    inter <- length(intersect(S[[i]], S[[j]])); uni <- length(union(S[[i]], S[[j]]))
    v <- inter / uni
    if (v >= JAC_THRESHOLD) ed <- rbind(ed, data.table(from = tr[i], to = tr[j], jaccard = v, shared = inter))
  }
  nodes <- data.table(node = tr,
                      n_genes = vapply(S, length, integer(1)))
  nodes[, lab := ifelse(node %in% names(short), short[node], node)]
  deg <- rbind(ed[, .(node = from)], ed[, .(node = to)])[, .N, by = node]
  nodes[, degree := deg$N[match(node, deg$node)]][is.na(degree), degree := 0L]
  setorder(nodes, -degree)
  # 连通分量
  par <- setNames(seq_len(nrow(nodes)), nodes$node)
  find <- function(x) { while (par[x] != x) x <- par[x]; x }
  for (k in seq_len(nrow(ed))) {
    a <- find(par[ed$from[k]]); b <- find(par[ed$to[k]])
    if (a != b) par[a] <- b
  }
  comp <- vapply(nodes$node, function(x) find(par[x]), numeric(1))
  nodes[, component := as.integer(factor(comp))]
  list(edges = ed, nodes = nodes)
}

wrap_greedy <- function(s, maxc) {
  if (nchar(s) <= maxc) return(s)
  words <- strsplit(s, " ", fixed = TRUE)[[1]]
  lines <- character(0); cur <- ""
  for (w in words) {
    cand <- if (cur == "") w else paste(cur, w)
    if (nchar(cand) <= maxc) cur <- cand else { lines <- c(lines, cur); cur <- w }
  }
  lines <- c(lines, cur)
  paste(lines, collapse = "\n")
}

wrap_label <- function(s, maxc = MAX_CHARS) {
  words <- strsplit(s, " ", fixed = TRUE)[[1]]
  n <- length(words)
  if (n == 1 || nchar(s) <= maxc) return(s)
  cands <- list()
  for (L in 2:n) {
    comb <- combn(n - 1, L - 1)
    for (c in seq_len(ncol(comb))) {
      cuts <- c(0, comb[, c], n)
      lines <- sapply(seq_len(L), function(i) paste(words[(cuts[i] + 1):cuts[i + 1]], collapse = " "))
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

longest_line <- function(x) { ln <- strsplit(x, "\n", fixed = TRUE)[[1]]; ln[which.max(nchar(ln))] }
measure <- function(strings, pt) {
  f <- tempfile(fileext = ".pdf"); pdf(f, width = 10, height = 10, pointsize = pt)
  on.exit({ dev.off(); unlink(f) })
  strwidth(strings, units = "inches", cex = 1, font = 1) * 72 * PX_PER_PT
}
esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE);  x <- gsub('"', "&quot;", x, fixed = TRUE); x
}

export_xgmml <- function(obj, filename, title) {
  nodes <- copy(obj$nodes); edges <- copy(obj$edges)
  nodes[, label := sapply(lab, wrap_label)]
  nodes[, n_lines := sapply(strsplit(label, "\n", fixed = TRUE), length)]
  nodes[, w_layout := pmax(round(measure(sapply(label, longest_line), LABEL_PT) + PAD_X), 45)]
  nodes[, node_width := w_layout]
  nodes[, node_height := n_lines * LINE_H + PAD_Y]

  rem <- copy(nodes)[, idx := .I]
  ring_id <- integer(0); ring_ang <- numeric(0); r <- 0L
  while (nrow(rem) > 0) {
    R <- if (r == 0L) 0 else r * RING_STEP
    if (R == 0) take <- 1L else {
      circ <- 2 * pi * R * RING_FILL; used <- 0; take <- 0L
      for (i in seq_len(nrow(rem))) {
        w <- rem$w_layout[i] + NODE_GAP
        if (used + w > circ) break
        used <- used + w; take <- take + 1L
      }
      take <- max(take, 1L)
    }
    ang <- if (take == 1L) 0 else seq(-pi/2, -pi/2 + 2*pi, length.out = take + 1)[-(take + 1)]
    ring_id <- c(ring_id, rep(r, take)); ring_ang <- c(ring_ang, ang)
    rem <- rem[-seq_len(take)]; r <- r + 1L
  }
  nodes[, `:=`(ring_id = ring_id, ang = ring_ang)]
  nodes[, `:=`(x = ring_id * RING_STEP * cos(ang), y = ring_id * RING_STEP * sin(ang))]
  nodes[, `:=`(x = x - min(x) + 200, y = y - min(y) + 200)]

  dmin <- min(nodes$degree); dmax <- max(nodes$degree)
  nodes[, t := if (dmax > dmin) (degree - dmin)/(dmax - dmin) else 0]
  nodes[, fill := rgb(COL_LOW[1] + t*(COL_HIGH[1]-COL_LOW[1]),
                      COL_LOW[2] + t*(COL_HIGH[2]-COL_LOW[2]),
                      COL_LOW[3] + t*(COL_HIGH[3]-COL_LOW[3]), maxColorValue = 255)]
  nodes[, nid := as.character(.I)]

  eo <- merge(edges, nodes[, .(from = node, sid = nid)], by = "from")
  eo <- merge(eo, nodes[, .(to = node, tid = nid)], by = "to")

  con <- file(filename, "w", encoding = "UTF-8")
  W <- function(...) cat(..., "\n", sep = "", file = con)
  W('<?xml version="1.0" encoding="UTF-8"?>')
  W('<graph id="', title, '" label="', title, '" directed="0" ',
    'xmlns="http://www.cs.rpi.edu/XGMML" ',
    'xmlns:dc="http://purl.org/dc/elements/1.1/" ',
    'xmlns:xlink="http://www.w3.org/1999/xlink" ',
    'xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" ',
    'xmlns:cy="http://www.cytoscape.org">')
  W('  <att name="networkMetadata"><rdf:RDF><rdf:Description rdf:about="http://www.cytoscape.org/"/></rdf:RDF></att>')
  for (i in seq_len(nrow(nodes))) {
    W(sprintf('  <node id="%s" label="%s">', nodes$nid[i], esc(nodes$label[i])))
    W(sprintf('    <att name="name" value="%s" type="string"/>', esc(nodes$lab[i])))
    W(sprintf('    <att name="gwas_id" value="%s" type="string"/>', esc(nodes$node[i])))
    W(sprintf('    <att name="degree" value="%d" type="integer"/>', nodes$degree[i]))
    W(sprintf('    <att name="n_genes" value="%d" type="integer"/>', nodes$n_genes[i]))
    W(sprintf('    <att name="component" value="%d" type="integer"/>', nodes$component[i]))
    W(sprintf('    <att name="ring" value="%d" type="integer"/>', nodes$ring_id[i]))
    W(sprintf('    <graphics x="%.1f" y="%.1f" w="%.1f" h="%.1f" type="round_rectangle" fill="%s" outline="#4D4D4D" width="1.0"/>',
              nodes$x[i], nodes$y[i], nodes$node_width[i], nodes$node_height[i], nodes$fill[i]))
    W('  </node>')
  }
  for (i in seq_len(nrow(eo))) {
    W(sprintf('  <edge id="e%d" label="%.3f" source="%s" target="%s">',
              i, eo$jaccard[i], eo$sid[i], eo$tid[i]))
    W(sprintf('    <att name="weight" value="%.4f" type="real"/>', eo$jaccard[i]))
    W(sprintf('    <att name="shared_genes" value="%d" type="integer"/>', eo$shared[i]))
    W('    <graphics width="1.0" fill="#999999" cy:bend="0.3"/>')
    W('  </edge>')
  }
  W('</graph>'); close(con)
  cat(sprintf("%s: %d 节点 / %d 边 / %d 个分量\n", basename(filename),
              nrow(nodes), nrow(eo), uniqueN(nodes$component)))
}

A <- build(unique(nrec[N >= 50]$trait))
B <- build(nr)
export_xgmml(A, file.path(OUT, "FigS2a_trait_network_all.xgmml"), "TraitNetwork_S2a_all38")
export_xgmml(B, file.path(OUT, "FigS2b_trait_network_dedup.xgmml"), "TraitNetwork_S2b_dedup")
