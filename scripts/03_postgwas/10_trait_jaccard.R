# =============================================================================
# 03 Post-GWAS | Pairwise trait Jaccard matrix
# -----------------------------------------------------------------------------
# Purpose : Shared-gene coefficients used for clustering and network edges.
# Inputs  : df_significant.rds
# Outputs : Jaccard matrix; trait clustering
# Paper   : Results 3.1; Fig. 2A
# Origin  : author's original analysis script (output/R/share_jaccard.R)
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
# Trait shared-gene network — edge-filtered version (for Cytoscape import)
# Differences from share.R:
#   1) edge weights now use the Jaccard coefficient (normalized, independent of trait gene count)
#   2) threshold filtering removes the complete graph caused by "any two traits sharing genes"
#   3) node attributes add degree (for node size mapping)
# Depends on: df_sig and simplified_type already in the environment (see simplified_labels.R)
# ============================================================

# ---------- Parameters: edit only here ----------
JAC_THRESHOLD <- 0.10   # recommended 0.10; use 0.20 for a sparser graph, 0.05 for a denser one
MIN_GENES     <- 50     # a trait needs at least this many significant genes to be included
OUTDIR        <- DERIVED
# ------------------------------------

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# 1. Select traits
trait_gene_count <- table(df_sig$trait)
selected_traits  <- names(trait_gene_count[trait_gene_count >= MIN_GENES])
n_traits         <- length(selected_traits)
cat("[1] traits included:", n_traits, "\n")

# 2. Gene set for each trait
gene_sets <- lapply(selected_traits, function(t) unique(df_sig$gene[df_sig$trait == t]))
names(gene_sets) <- selected_traits

# 3. Pairwise Jaccard + shared gene counts
res <- rbindlist(lapply(1:(n_traits - 1), function(i) {
  rbindlist(lapply((i + 1):n_traits, function(j) {
    gi <- gene_sets[[i]]; gj <- gene_sets[[j]]
    inter <- length(intersect(gi, gj))
    uni   <- length(union(gi, gj))
    data.table(source      = selected_traits[i],
               target      = selected_traits[j],
               jaccard     = if (uni > 0) inter / uni else 0,
               shared_genes = inter)
  }))
}))
cat("[2] total trait pairs:", nrow(res),
    " with shared genes:", sum(res$shared_genes > 0),
    sprintf("(%.1f%%)\n", 100 * mean(res$shared_genes > 0)))

# 4. Threshold filtering
edges <- res[jaccard >= JAC_THRESHOLD]
cat(sprintf("[3] Jaccard >= %.2f kept edges: %d (%.1f%%)\n",
            JAC_THRESHOLD, nrow(edges), 100 * nrow(edges) / nrow(res)))

# 5. Map to readable names (as in the original share.R)
edges[, source_name := simplified_type[source]]
edges[, target_name := simplified_type[target]]

# 6. Export edge table (readable names for Cytoscape; keep a GWAS id column for later use)
edge_out <- edges[, .(source = source_name,
                      target = target_name,
                      weight = round(jaccard, 4),
                      shared_genes,
                      source_id = source,
                      target_id = target)]
setorder(edge_out, -weight)
write.table(edge_out, file.path(OUTDIR, "trait_network_jaccard.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("[4] wrote edge table:", file.path(OUTDIR, "trait_network_jaccard.txt"), "\n")

# 7. Node attributes (including degree, for node size mapping)
all_nodes <- data.table(
  node        = simplified_type[selected_traits],
  node_id     = selected_traits,
  total_genes = as.vector(trait_gene_count[selected_traits])
)
deg_dt <- rbind(edges[, .(node = source_name)],
                edges[, .(node = target_name)])[, .(degree = .N), by = node]
node_out <- merge(all_nodes, deg_dt, by = "node", all.x = TRUE)
node_out[is.na(degree), degree := 0L]
setorder(node_out, -degree)
write.table(node_out, file.path(OUTDIR, "trait_network_jaccard_nodes.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("[5] wrote node attributes:", file.path(OUTDIR, "trait_network_jaccard_nodes.txt"), "\n")

# 8. Additional CSV for checking in Excel
fwrite(res[order(-jaccard)], file.path(OUTDIR, "trait_network_all_pairs.csv"))

# 9. Print the 15 closest pairs (ready to cite in the manuscript)
cat("\n=== Top 15 trait pairs by Jaccard ===\n")
print(res[order(-jaccard)][1:15, .(source = simplified_type[source],
                                   target = simplified_type[target],
                                   jaccard = round(jaccard, 3),
                                   shared_genes)])

cat("\n=== Isolated nodes (no edges at threshold ", JAC_THRESHOLD, ") ===\n")
cat(paste(setdiff(node_out$node, deg_dt$node), collapse = ", "), "\n")
