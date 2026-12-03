# =============================================================================
# 03 Post-GWAS | STRING PPI network, modules and hub genes
# -----------------------------------------------------------------------------
# Purpose : Network construction at combined score >= 700; module detection.
# Inputs  : df_significant.rds (|Z| > 4); STRING v12
# Outputs : hub genes (Table S4), modules (Table S3), Fig. 3A
# Paper   : Results 3.2; Fig. 3A
# Origin  : author's original analysis script (twas_downstream/5_ppi_network/run.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(igraph)})
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "03_postgwas", "ppi_network")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. STRING PPI (combined_score>=700, largest connected component) ============
ppi <- fread(STRING_LINKS)
ppi <- ppi[combined_score >= 700]
g <- graph_from_data_frame(ppi[, .(from = protein1, to = protein2)], directed = FALSE)
g <- simplify(g, remove.loops = TRUE, remove.multiple = TRUE)
g <- induced_subgraph(g, V(g)[components(g)$membership == which.max(components(g)$csize)])
cat("[1] PPI network:", vcount(g), "nodes", ecount(g), "edges\n")

# ============ 2. TWAS disease genes (|z|>4, mapped to STRING) ============
df <- readRDS(DF_COMBINED); setDT(df)
ens2entrez <- fread(ENS2ENTREZ)
entrez_map <- setNames(as.character(ens2entrez$entrezgene_id), ens2entrez$ensembl_gene_id)
df[, entrez := entrez_map[sub("\\..*$", "", gene)]]
df_sig <- unique(df[abs(zscore) > 4 & !is.na(entrez), .(entrez, gene_name)])
rm(df); gc()

aliases <- fread(STRING_ALIASES)
setnames(aliases, "#string_protein_id", "string_protein_id")
map_entrez_string <- unique(aliases[grepl("entrez", source, ignore.case = TRUE),
                                   .(entrez_id = as.character(alias), string_protein_id)])
e2s <- setNames(map_entrez_string$string_protein_id, map_entrez_string$entrez_id)
e2s <- e2s[!duplicated(names(e2s))]
df_sig[, string := e2s[as.character(entrez)]]
df_sig <- df_sig[!is.na(string) & string %in% V(g)$name]
cat("[2] disease genes (|z|>4) mapped to PPI:", nrow(df_sig), "\n")

# ============ 3. Disease-gene induced subnetwork + modules ============
sub <- induced_subgraph(g, unique(df_sig$string))
sub <- induced_subgraph(sub, V(sub)[components(sub)$membership == which.max(components(sub)$csize)])
cat("[3] disease-gene PPI subnetwork:", vcount(sub), "nodes", ecount(sub), "edges\n")

set.seed(42)
comm <- cluster_louvain(sub)
V(sub)$module <- membership(comm)
deg <- degree(sub)
bet <- betweenness(sub, normalized = TRUE)

mod_size <- table(V(sub)$module)
cat("modules:", length(mod_size), " largest module size:", max(mod_size), "\n")

# ============ 4. hub genes (degree + betweenness centrality) ============
hub <- data.table(string = V(sub)$name, degree = deg, betweenness = bet, module = V(sub)$module)
hub <- merge(hub, df_sig[, .(string, gene_name, entrez)], by = "string", all.x = TRUE)
hub[, hub_score := rank(-degree) + rank(-betweenness)]
hub <- hub[order(hub_score)]
fwrite(hub, file.path(OUT, "hub_gene_table.csv"))

# Module annotation (top genes per module)
mod_genes <- hub[, .(top_genes = paste(head(gene_name[order(-degree)], 10), collapse = ", "),
                     size = .N), by = module][order(-size)]
fwrite(mod_genes, file.path(OUT, "module_summary.csv"))

cat("\n=== Top20 hub genes (degree + betweenness) ===\n")
print(hub[1:20, .(gene_name, degree, betweenness = round(betweenness, 3), module)])

cat("\n=== Top 6 modules and their representative genes ===\n")
print(mod_genes[1:6, .(module, size, top_genes)])

# ============ 5. Figure: Top50 hub gene subnetwork ============
top50 <- hub[1:50, string]
hub_net <- induced_subgraph(sub, top50)
ord <- match(V(hub_net)$name, hub$string)
V(hub_net)$deg <- hub$degree[ord]
V(hub_net)$module <- hub$module[ord]
V(hub_net)$name <- hub$gene_name[ord]

# Layout: FR → pull each connected component's centroid toward the global centroid → rigidly push components apart to remove overlap
# (topology is unchanged; components previously scattered in the corners are pulled in to avoid large blank areas)
set.seed(30)
S <- layout_with_fr(hub_net, niter = 2000)
S <- sweep(S, 2, colMeans(S))
S <- S / max(abs(S))

cm_ <- components(hub_net); memb <- cm_$membership; ucomp <- sort(unique(memb))
cen <- do.call(rbind, lapply(ucomp, function(k) colMeans(S[memb == k, , drop = FALSE])))
T0 <- 0.08                                   # centroid contraction factor
for (j in seq_along(ucomp)) {
  idx <- memb == ucomp[j]
  S[idx, ] <- sweep(S[idx, , drop = FALSE], 2, cen[j, ]) + T0 * cen[j, ]
}
DMIN <- 0.26                                 # minimum node spacing between components
for (iter in 1:600) {
  moved <- FALSE
  for (a in 1:(length(ucomp) - 1)) for (b in (a + 1):length(ucomp)) {
    ia <- which(memb == ucomp[a]); ib <- which(memb == ucomp[b])
    D <- as.matrix(dist(S[c(ia, ib), ]))
    sub_ <- D[seq_along(ia), length(ia) + seq_along(ib), drop = FALSE]
    if (min(sub_) >= DMIN) next
    w <- which(sub_ == min(sub_), arr.ind = TRUE)[1, ]
    u <- S[ia[w[1]], ] - S[ib[w[2]], ]
    d <- sqrt(sum(u^2)); if (d < 1e-9) { u <- c(1, 0); d <- 1e-9 }
    push <- (DMIN - d) / 2 + 1e-4; u <- u / d
    S[ia, ] <- sweep(S[ia, , drop = FALSE], 2, u * push, "+")
    S[ib, ] <- sweep(S[ib, , drop = FALSE], 2, u * push, "-")
    moved <- TRUE
  }
  if (!moved) break
}

S <- sweep(S, 2, colMeans(S))

# ===== Manual drawing: derive node radius from gene-name width so the text fits inside the circle =====
CEX <- 0.56                                   # baseline 12pt → 6.7pt
W0  <- 7.4
deg_v <- V(hub_net)$deg
gene  <- V(hub_net)$name
N     <- vcount(hub_net)

# Measure each gene name's width on a temporary device (1 user unit = 1 inch)
tmp <- tempfile(fileext = ".pdf")
cairo_pdf(tmp, width = W0, height = W0, pointsize = 12, family = "Nimbus Sans")
par(mar = c(0, 0, 0, 0), ps = 12, family = "Nimbus Sans")
plot.new(); plot.window(xlim = c(0, W0), ylim = c(0, W0), asp = 1)
txw <- strwidth(gene, cex = CEX, units = "user")
dev.off(); unlink(tmp)

r_txt <- txw / 2 + 0.035
r_deg <- 0.15 + (deg_v - min(deg_v)) / (max(deg_v) - min(deg_v)) * 0.17
RAD   <- pmax(r_txt, r_deg)
GAP   <- 0.14      # gap between adjacent circles so edges remain visible
ECOL  <- "grey40"
ELWD  <- 1.4

P <- S * ((W0 * 0.72) / max(diff(range(S[, 1])), diff(range(S[, 2]))))

# Remove overlap
for (it in 1:3000) {
  worst <- 0
  for (i in 1:(N - 1)) for (j in (i + 1):N) {
    dx <- P[j, 1] - P[i, 1]; dy <- P[j, 2] - P[i, 2]
    d <- sqrt(dx^2 + dy^2); need <- RAD[i] + RAD[j] + GAP
    if (d >= need) next
    if (d < 1e-6) { dx <- runif(1, -1, 1); dy <- runif(1, -1, 1); d <- sqrt(dx^2 + dy^2) }
    ov <- (need - d) / 2; ux <- dx / d; uy <- dy / d
    P[i, ] <- P[i, ] - c(ux, uy) * ov
    P[j, ] <- P[j, ] + c(ux, uy) * ov
    worst <- max(worst, need - d)
  }
  if (worst < 1e-3) break
}

mx <- max(RAD) + 0.08
xr <- range(P[, 1]) + c(-mx, mx)
yr <- range(P[, 2]) + c(-mx, mx)

# Light qualitative palette (HCL, lightness fixed at 86) so black text is readable on every background
pal  <- hcl(h = seq(15, 375, length = 14)[1:13], c = 55, l = 86)
vcol <- pal[V(hub_net)$module]

cairo_pdf(file.path(OUT, "hub_gene_network.pdf"),
          width = diff(xr), height = diff(yr), pointsize = 12, family = "Nimbus Sans")
par(mar = c(0, 0, 0, 0), ps = 12, family = "Nimbus Sans")
plot.new(); plot.window(xlim = xr, ylim = yr, asp = 1)

el <- as_edgelist(hub_net, names = FALSE)
segments(P[el[, 1], 1], P[el[, 1], 2], P[el[, 2], 1], P[el[, 2], 2],
         col = ECOL, lwd = ELWD)
symbols(P[, 1], P[, 2], circles = RAD, inches = FALSE, add = TRUE,
        bg = vcol, fg = "grey25", lwd = 1.0)
text(P[, 1], P[, 2], gene, cex = CEX, col = "black", font = 1)
dev.off()

cat("\nDone! Output in", OUT, "\n")
