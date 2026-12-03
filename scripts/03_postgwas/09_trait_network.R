# =============================================================================
# 03 Post-GWAS | Trait-trait network from shared TWAS genes
# -----------------------------------------------------------------------------
# Purpose : Jaccard similarity between traits; edge threshold 0.10.
# Inputs  : df_significant.rds
# Outputs : trait_network edge/node tables
# Paper   : Results 3.1; Fig. 2B
# Origin  : author's original analysis script (output/R/build_trait_network.R)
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
# Trait shared-gene network — one-shot build (from raw data to Cytoscape input files)
#
# Usage:
#   conda run -n RRR Rscript ~/Desktop/output/R/build_trait_network.R
#
# Outputs (3 files, all under ~/Desktop/output/):
#   trait_network_jaccard.txt        edge table  ← import into Cytoscape
#   trait_network_jaccard_nodes.txt  node table ← import into Cytoscape (merge into network)
#   trait_network_all_pairs.csv      all pairs (for verification)
# ============================================================

suppressMessages({library(data.table); library(qvalue)})

# ---------- Parameters ----------
FDR_CUTOFF   <- 0.05   # significance threshold
MIN_GENES    <- 50     # a trait needs at least this many significant genes to enter the network
JAC_THRESHOLD <- 0.10  # edge filter threshold (Jaccard); set to 0 to use shared gene count only
OUTDIR       <- DERIVED
DF_RDS       <- DF_COMBINED
# -------------------------

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# ===== Step 1: read S-PrediXcan results, define significant genes by FDR =====
df <- readRDS(DF_RDS); setDT(df)
df <- df[!is.na(pvalue)]
qobj <- qvalue(df$pvalue, fdr.level = FDR_CUTOFF)
df[, isSignificant := qobj$significant]
df_sig <- df[isSignificant == TRUE]
cat(sprintf("[1] FDR<%.2f significant records: %d, unique genes: %d\n",
            FDR_CUTOFF, nrow(df_sig), uniqueN(df_sig$gene)))

# ===== Step 2: trait name mapping (GWAS1..38 → readable names) =====
source(file.path(ROOT, "config", "simplified_labels.R"))

# ===== Step 3: select traits =====
trait_gene_count <- table(df_sig$trait)
selected_traits  <- names(trait_gene_count[trait_gene_count >= MIN_GENES])
n_traits         <- length(selected_traits)
cat(sprintf("[2] traits included: %d (significant genes >= %d)\n", n_traits, MIN_GENES))
cat("    excluded:", paste(setdiff(names(trait_gene_count), selected_traits), collapse=", "), "\n")

gene_sets <- lapply(selected_traits, function(t) unique(df_sig$gene[df_sig$trait == t]))
names(gene_sets) <- selected_traits

# ===== Step 4: compute pairwise shared gene counts + Jaccard =====
res <- rbindlist(lapply(1:(n_traits - 1), function(i) {
  rbindlist(lapply((i + 1):n_traits, function(j) {
    gi <- gene_sets[[i]]; gj <- gene_sets[[j]]
    inter <- length(intersect(gi, gj)); uni <- length(union(gi, gj))
    data.table(source = selected_traits[i], target = selected_traits[j],
               shared_genes = inter,
               jaccard = if (uni > 0) inter / uni else 0)
  }))
}))
cat(sprintf("[3] total pairs %d, with shared genes %d (%.1f%%)\n",
            nrow(res), sum(res$shared_genes > 0), 100 * mean(res$shared_genes > 0)))

# ===== Step 5: filter + map to readable names =====
edges <- res[jaccard >= JAC_THRESHOLD]
cat(sprintf("[4] Jaccard >= %.2f kept edges %d (%.1f%%)\n",
            JAC_THRESHOLD, nrow(edges), 100 * nrow(edges) / nrow(res)))
edges[, `:=`(source_name = simplified_type[source], target_name = simplified_type[target])]

# ===== Step 6: export =====
edge_out <- edges[order(-jaccard),
                  .(source = source_name, target = target_name,
                    weight = round(jaccard, 4),        # used for edge width
                    shared_genes,                      # shared gene count (the quantity of interest)
                    source_id = source, target_id = target)]
write.table(edge_out, file.path(OUTDIR, "trait_network_jaccard.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

node_out <- data.table(node = simplified_type[selected_traits],
                       node_id = selected_traits,
                       total_genes = as.vector(trait_gene_count[selected_traits]))
deg <- rbind(edges[, .(node = source_name)], edges[, .(node = target_name)])[, .(degree = .N), by = node]
node_out <- merge(node_out, deg, by = "node", all.x = TRUE)
node_out[is.na(degree), degree := 0L]
setorder(node_out, -degree)
write.table(node_out, file.path(OUTDIR, "trait_network_jaccard_nodes.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

fwrite(res[order(-shared_genes)], file.path(OUTDIR, "trait_network_all_pairs.csv"))

cat("\n[5] Output:\n",
    "   edge table   ", file.path(OUTDIR, "trait_network_jaccard.txt"), "\n",
    "   node table ", file.path(OUTDIR, "trait_network_jaccard_nodes.txt"), "\n",
    "   all pairs ", file.path(OUTDIR, "trait_network_all_pairs.csv"), "\n")

cat("\n=== Top 10 pairs by shared gene count (ready to cite in the main text) ===\n")
print(res[order(-shared_genes)][1:10,
      .(trait_A = simplified_type[source], trait_B = simplified_type[target],
        shared_genes = shared_genes, Jaccard = round(jaccard, 3))])
cat("\n=== Nodes with highest degree ===\n")
print(node_out[1:8])
