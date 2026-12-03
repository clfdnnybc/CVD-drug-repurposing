# =============================================================================
# 06 Drug downstream | Drug-target-pathway network
# -----------------------------------------------------------------------------
# Purpose : Bipartite network for the top candidates.
# Inputs  : candidate drugs; targets
# Outputs : network figure
# Paper   : Results 3.6
# Origin  : author's original analysis script (drug_downstream/2/b)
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
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "06_drug_downstream", "target_pathway_network")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ Data ============
drug_set <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
chembl <- fread(CHEMBL_TARGETS)
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])
lk <- fread(KEGG_LINK, header = FALSE)
lk[, PATH := sub("path:hsa", "", V1)][, ENTREZID := sub("hsa:", "", V2)]
kn <- fread(KEGG_NAMES)
kn[, PATH := sub("^hsa", "", V1)][, pathway := gsub(" - Homo.*$", "", V2)]

# ============ Select 15 cardiovascular-related pathways (taken by pathway name from kn, to avoid the CSV leading-zero problem) ============
cv_paths <- c("Lipid and atherosclerosis", "Fluid shear stress and atherosclerosis",
              "Vascular smooth muscle contraction", "Adrenergic signaling in cardiomyocytes",
              "Diabetic cardiomyopathy", "Hypertrophic cardiomyopathy",
              "Calcium signaling pathway", "cGMP-PKG signaling pathway",
              "Apelin signaling pathway", "MAPK signaling pathway",
              "PI3K-Akt signaling pathway", "cAMP signaling pathway",
              "Platelet activation", "Renin secretion", "Insulin signaling pathway")
sel <- kn[pathway %in% cv_paths, .(PATH, pathway)]
cat("Selected cardiovascular-related pathways:", nrow(sel), "\n")

# ============ Pathway gene sets ============
path_list <- split(lk$ENTREZID, lk$PATH)
path_list <- path_list[sel$PATH]

# ============ top20 drugs → targets ============
top20 <- drug_set[1:20]
top20_key <- pi2key[pert_iname %in% top20$pert_iname]
top20_tgt <- merge(top20_key, chembl, by = "inchi_key", allow.cartesian = TRUE)[
  , .(pert_iname, target = gene_target)]
top20_tgt <- unique(top20_tgt)

# ============ Build the drug × pathway shared-target matrix ============
edge_list <- rbindlist(lapply(sel$PATH, function(p) {
  pg <- path_list[[p]]
  d2p <- top20_tgt[target %in% pg, .(n_shared = .N), by = pert_iname]
  if (nrow(d2p) == 0) return(NULL)
  data.table(pathway = sel[PATH == p, pathway], d2p)
}), fill = TRUE)

mat_wide <- dcast(edge_list, pert_iname ~ pathway, value.var = "n_shared", fill = 0)
mat <- as.matrix(mat_wide[, -1]); rownames(mat) <- mat_wide$pert_iname
mat <- mat[rowSums(mat) > 0, colSums(mat) > 0, drop = FALSE]
cat("Network: ", nrow(mat), "drugs × ", ncol(mat), "pathways\n")

# Save the edge table (drug → pathway, shared target count)
fwrite(edge_list, file.path(OUT, "drug_pathway_edges.csv"))
# Save the three-layer drug→target→pathway edge table
fwrite(top20_tgt, file.path(OUT, "drug_target_edges.csv"))

# ============ Chord diagram (prune nodes + abbreviate pathway names to avoid label overlap) ============
# Keep only "drugs connected to ≥2 pathways" and "pathways connected to ≥2 drugs"
mat_chord <- mat[rowSums(mat > 0) >= 2, colSums(mat > 0) >= 2, drop = FALSE]
if (nrow(mat_chord) > 8) {
  keep_rows <- names(sort(rowSums(mat_chord > 0), decreasing = TRUE)[1:8])
  mat_chord <- mat_chord[keep_rows, , drop = FALSE]
}
# Pathway name abbreviations
path_abbr <- c(
  "Lipid and atherosclerosis" = "Lipid/atherosclerosis",
  "Fluid shear stress and atherosclerosis" = "Shear stress",
  "Vascular smooth muscle contraction" = "Vascular SM contraction",
  "Adrenergic signaling in cardiomyocytes" = "Adrenergic signaling",
  "Diabetic cardiomyopathy" = "Diabetic CM",
  "Hypertrophic cardiomyopathy" = "Hypertrophic CM",
  "Calcium signaling pathway" = "Calcium signaling",
  "cGMP-PKG signaling pathway" = "cGMP-PKG",
  "Apelin signaling pathway" = "Apelin",
  "MAPK signaling pathway" = "MAPK",
  "PI3K-Akt signaling pathway" = "PI3K-Akt",
  "cAMP signaling pathway" = "cAMP",
  "Platelet activation" = "Platelet",
  "Renin secretion" = "Renin",
  "Insulin signaling pathway" = "Insulin"
)
colnames(mat_chord) <- path_abbr[colnames(mat_chord)]
cat("Chord diagram nodes: ", nrow(mat_chord), "drugs × ", ncol(mat_chord), "pathways\n")

# Sankey diagram (networkD3 HTML): left = drugs, right = pathways, flow width = shared target count, labels on both sides
suppressMessages(library(networkD3))
drugs <- rownames(mat_chord)
paths <- colnames(mat_chord)
nodes <- data.frame(name = c(drugs, paths),
                    group = c(rep("Drug", length(drugs)), rep("Pathway", length(paths))))
e <- as.data.table(which(mat_chord > 0, arr.ind = TRUE))
setnames(e, c("drug_i", "path_i"))
links <- data.frame(
  source = e$drug_i - 1,
  target = length(drugs) + e$path_i - 1,
  value = mat_chord[cbind(e$drug_i, e$path_i)],
  group = "Drug"
)
s <- sankeyNetwork(
  Links = links, Nodes = nodes, Source = "source", Target = "target",
  Value = "value", NodeID = "name", NodeGroup = "group", LinkGroup = "group",
  fontSize = 16, nodeWidth = 25, nodePadding = 12, sinksRight = TRUE,
  colourScale = htmlwidgets::JS('d3.scaleOrdinal().domain(["Drug","Pathway"]).range(["#E41A1C","#377EB8"])')
)
# Move labels outside the nodes (left-column labels to the left of the bars, right-column labels to the right of the bars)
s <- htmlwidgets::onRender(s, '
function(el, x) {
  d3.select(el).selectAll("svg g.node").each(function() {
    var g = d3.select(this);
    var rect = g.select("rect");
    var text = g.select("text");
    if (rect.empty() || text.empty()) return;
    var rw = parseFloat(rect.attr("width"));
    var tx = parseFloat(text.attr("x"));
    if (tx > 0) {
      text.attr("x", -8).attr("text-anchor", "end");
    } else {
      text.attr("x", rw + 8).attr("text-anchor", "start");
    }
  });
}
')
htmlwidgets::saveWidget(s, file.path(OUT, "drug_pathway_sankey.html"), selfcontained = TRUE)
cat("Sankey diagram saved as drug_pathway_sankey.html\n")

# ============ Heatmap (easier to read, x-axis labels rotated 45 degrees) ============
suppressMessages(library(pheatmap))
pheatmap(log1p(mat), cluster_rows = TRUE, cluster_cols = TRUE,
         main = "Top candidates x cardiovascular pathways (shared targets, log1p)",
         color = colorRampPalette(c("white", "#FB8072", "#E41A1C"))(50),
         filename = file.path(OUT, "heatmap_drug_target_pathway.pdf"),
         width = 12, height = 8, fontsize = 8, fontsize_col = 7, angle_col = 45)

cat("\nDone! Output in", OUT, "\n")
