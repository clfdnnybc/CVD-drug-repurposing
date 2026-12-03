# =============================================================================
# 03 Post-GWAS | Build the trait-pathway-gene-tissue-drug Sankey data
# -----------------------------------------------------------------------------
# Purpose : Aggregate the five layers for the alluvial plot.
# Inputs  : df_significant.rds; KEGG
# Outputs : sankey layer tables; Fig. 8
# Paper   : Results 3.7; Fig. 8
# Origin  : author's original analysis script (twas_downstream/10_.../regen_sankey.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(networkD3)})
OUT <- file.path(RESULTS, "03_postgwas", "sankey")

# Read edge table
links <- fread(file.path(OUT, "sankey_links.csv"))
links[, src_layer := sub(":.*", "", source)]
links[, tgt_layer := sub(":.*", "", target)]
links[, src_name := sub("^[^:]*:", "", source)]
links[, tgt_name := sub("^[^:]*:", "", target)]

# Entrez -> gene symbol
gi <- fread(LINCS_GENE_INFO)
e2s <- setNames(gi$pr_gene_symbol, as.character(gi$pr_gene_id))
links[src_layer=="Gene" & !is.na(e2s[src_name]), src_name := e2s[src_name]]
links[tgt_layer=="Gene" & !is.na(e2s[tgt_name]), tgt_name := e2s[tgt_name]]

cv12 <- fread(CV_TISSUES)$tissue

# 4. Tissue→Drug: keep only the 12 CV tissues, top 8 drugs per tissue
td <- links[src_layer == "Tissue" & tgt_layer == "Drug" & src_name %in% cv12]
td <- td[, head(.SD[order(-value)], 8), by = src_name]

# 3. Gene→Tissue: keep only the 12 CV tissues
gt <- links[src_layer == "Gene" & tgt_layer == "Tissue" & tgt_name %in% cv12]

# 2. Path→Gene: keep only edges connected to the genes above
kept_genes <- unique(gt$src_name)
pg <- links[src_layer == "Path" & tgt_layer == "Gene" & tgt_name %in% kept_genes]

# 1. Trait→Path: keep only edges connected to the pathways above
kept_paths <- unique(pg$src_name)
tp <- links[src_layer == "Trait" & tgt_layer == "Path" & tgt_name %in% kept_paths]

filt <- rbind(tp, pg, gt, td)
cat("nodes after filtering: Trait", uniqueN(tp$src_name), "Path", uniqueN(tp$tgt_name),
    "Gene", uniqueN(pg$tgt_name), "Tissue", uniqueN(gt$tgt_name),
    "Drug", uniqueN(td$tgt_name), "\n")

# Build nodes (in layer order)
node_names <- c(unique(tp$src_name), unique(tp$tgt_name), unique(pg$tgt_name),
                unique(gt$tgt_name), unique(td$tgt_name))
node_layer <- c(rep("Trait", uniqueN(tp$src_name)), rep("Pathway", uniqueN(tp$tgt_name)),
                rep("Gene", uniqueN(pg$tgt_name)), rep("Tissue", uniqueN(gt$tgt_name)),
                rep("Drug", uniqueN(td$tgt_name)))
nodes <- data.frame(name = node_names, group = node_layer)

name2idx <- setNames(seq_along(node_names) - 1, node_names)

make_edges <- function(dt) {
  data.frame(source = name2idx[dt$src_name], target = name2idx[dt$tgt_name],
             value = dt$value, group = sub(":.*", "", dt$source))
}
edges <- rbind(make_edges(tp), make_edges(pg), make_edges(gt), make_edges(td))

# Five-layer colours
pal <- 'd3.scaleOrdinal().domain(["Trait","Pathway","Gene","Tissue","Drug"])
        .range(["#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd"])'

s <- sankeyNetwork(
  Links = edges, Nodes = nodes, Source = "source", Target = "target",
  Value = "value", NodeID = "name", NodeGroup = "group", LinkGroup = "group",
  fontSize = 11, nodeWidth = 18, nodePadding = 8, sinksRight = TRUE,
  colourScale = htmlwidgets::JS(pal)
)
# Move labels outside the nodes (leftmost column labels to the left of the bar, rightmost to the right)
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
htmlwidgets::saveWidget(s, file.path(OUT, "sankey.html"), selfcontained = TRUE)
cat("Done! Filtered Sankey diagram saved\n")
