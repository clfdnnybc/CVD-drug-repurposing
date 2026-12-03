# =============================================================================
# 06 Drug downstream | Drug target set enrichment analysis (DTSEA)
# -----------------------------------------------------------------------------
# Purpose : Network propagation of disease genes through drug targets.
# Inputs  : disease genes; STRING PPI; drug targets
# Outputs : NES per drug and tissue
# Paper   : Methods 2.7; Results 3.6
# Origin  : author's original analysis script (drug_downstream/1_DTSEA)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# ============================================================================
# DTSEA batch analysis (all tissues × all diseases)
# Analyze upregulated genes (UP) and downregulated genes (DOWN) separately
# UP: z-score > 0 (genes upregulated in disease)
# DOWN: z-score < 0 (genes downregulated in disease, i.e. the protective gene set)
# ============================================================================

library(DTSEA)
library(data.table)
library(igraph)

# ---------- 1. Load data ----------

df_combined <- readRDS(DF_COMBINED)
# PPI network
ppi <- fread(STRING_LINKS)
ppi_high <- ppi[combined_score >= 700, ]
g <- graph_from_data_frame(ppi_high[, .(from = protein1, to = protein2)], directed = FALSE)

# Drug targets (original Entrez ID version)
drug_target_raw <- fread(DGIDB_TARGETS)

# sig_info
sig_info <- fread(LINCS_SIG_MAP, select = c("sig_id", "pert_iname"))
setnames(sig_info, c("sig_id", "pert_iname"))

# ---------- 2. Build the Entrez → STRING mapping ----------
aliases <- fread(STRING_ALIASES)
setnames(aliases, "#string_protein_id", "string_protein_id")
map_entrez_string <- aliases[
  grepl("entrez", source, ignore.case = TRUE),
  .(string_protein_id, entrez_id = as.character(alias))
]
map_entrez_string <- unique(map_entrez_string)

# ---------- 3. Preprocess drug_target: convert targets from Entrez to STRING ID ----------
map_entrez_unique <- unique(map_entrez_string[, .(entrez_id, string_protein_id)])
map_entrez_unique[, entrez_id := as.character(entrez_id)]

drug_target <- copy(drug_target_raw)
drug_target[, gene_target_entrez := as.character(gene_target)]
drug_target <- merge(drug_target, map_entrez_unique,
                     by.x = "gene_target_entrez", by.y = "entrez_id", all.x = FALSE)
drug_target[, gene_target := string_protein_id]
drug_target[, gene_target_entrez := NULL]
drug_target <- unique(drug_target)

# ---------- 4. Prepare the combination list ----------
all_tissues <- unique(df_combined$tissue)
all_traits <- unique(df_combined$trait)

total <- length(all_tissues) * length(all_traits)
cat("Total combinations:", total, "\n")

# ---------- 5. Output directories ----------
output_dir_up <- file.path(DERIVED, "drug/DTSEA_results_UP")      # upregulated gene results
output_dir_down <- file.path(DERIVED, "drug/DTSEA_results_DOWN")  # downregulated gene results
dir.create(output_dir_up, showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir_down, showWarnings = FALSE, recursive = TRUE)

# ---------- 6. Define the function to extract disease genes ----------
get_disease_genes <- function(tissue, trait, direction = "all") {
  # direction: "all", "up" (zscore > 0), "down" (zscore < 0)
  
  sub <- df_combined[df_combined$tissue == tissue & df_combined$trait == trait, ]
  if (nrow(sub) == 0) return(NULL)
  
  sig_genes <- sub[sub$pvalue < 0.05, ]
  if (nrow(sig_genes) < 5) return(NULL)
  
  if (direction == "up") {
    sig_genes <- sig_genes[sig_genes$zscore > 0, ]
  } else if (direction == "down") {
    sig_genes <- sig_genes[sig_genes$zscore < 0, ]
  }
  
  if (nrow(sig_genes) < 5) return(NULL)
  
  # Extract genes and map them to Entrez ID
  genes <- sig_genes$gene
  genes_entrez <- entrez_map[gsub("\\..*$", "", genes)]
  genes_entrez <- genes_entrez[!is.na(genes_entrez)]
  if (length(genes_entrez) < 5) return(NULL)
  
  # Map to STRING protein IDs
  genes_string <- map_entrez_string[
    entrez_id %in% as.character(genes_entrez),
    string_protein_id
  ]
  genes_string <- unique(genes_string)
  genes_in_network <- intersect(genes_string, V(g)$name)
  
  if (length(genes_in_network) < 5) return(NULL)
  
  return(genes_in_network)
}

# ---------- 7. Function to run DTSEA ----------
run_dtsea_for_direction <- function(tissue, trait, direction, output_dir) {
  safe_tissue <- gsub(" ", "_", tissue)
  out_file <- file.path(output_dir, paste0(safe_tissue, "_", trait, "_", direction, "_DGIdb.csv"))
  
  # Resume from checkpoint
  if (file.exists(out_file) && file.size(out_file) > 100) {
    return(list(status = "skipped", file = out_file))
  }
  
  # Get disease genes
  disease_genes <- get_disease_genes(tissue, trait, direction)
  if (is.null(disease_genes)) {
    return(list(status = "no_genes", message = "No significant genes"))
  }
  
  # Read top100
  top100_file <- paste0(file.path(file.path(RESULTS, "05_drug_reversal", "top100_per_tissue"), ""),
                        safe_tissue, "_top100.csv")
  if (!file.exists(top100_file)) {
    return(list(status = "no_top100", message = "Top100 file not found"))
  }
  top100 <- fread(top100_file, showProgress = FALSE)
  
  # Merge drug names and targets
  top100_annot <- merge(top100, sig_info, by.x = "drug", by.y = "sig_id", all.x = TRUE)
  top100_targets <- merge(top100_annot, drug_target,
                          by.x = "pert_iname", by.y = "drug_id", all.x = FALSE)
  if (nrow(top100_targets) == 0) {
    return(list(status = "no_targets", message = "No drug targets"))
  }
  
  drugs_for_dtsea <- unique(top100_targets[, .(drug_id = pert_iname, gene_target = gene_target)])
  
  # Run DTSEA
  result <- tryCatch({
    DTSEA(
      network = g,
      disease = disease_genes,
      drugs = drugs_for_dtsea,
      rwr.pt = 0,
      nPermSimple = 500,
      gseaParam = 1,
      verbose = FALSE
    )
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(result) || nrow(result) == 0) {
    return(list(status = "dtsea_empty", message = "DTSEA returned empty"))
  }
  
  # Post-processing
  if (!is.data.table(result)) setDT(result)
  if (!"padj" %in% names(result) && "pval" %in% names(result)) {
    result[, padj := p.adjust(pval, method = "BH")]
  }
  result[, leadingEdge_str := sapply(leadingEdge, paste, collapse = ";")]
  result[, leadingEdge := NULL]
  
  # Save
  fwrite(result, out_file)
  
  sig <- result[NES > 0 & padj < 0.05, ]
  if (nrow(sig) > 0) {
    sig_file <- gsub("\\.csv$", "_significant.csv", out_file)
    fwrite(sig, sig_file)
  }
  
  return(list(
    status = "success",
    file = out_file,
    n_drugs = nrow(result),
    n_sig = nrow(sig)
  ))
}

# ---------- 8. Main loop ----------
cat("\n========== Starting batch analysis ==========\n")
cat("Analysis directions: UP (upregulated genes) and DOWN (downregulated genes, protective gene set)\n\n")

# Statistics
summary_all <- data.table()

for (i in seq_along(all_tissues)) {
  tissue <- all_tissues[i]
  for (j in seq_along(all_traits)) {
    trait <- all_traits[j]
    combo_idx <- (i - 1) * length(all_traits) + j
    
    # ---- 8.1 Analyze UP genes ----
    cat(sprintf("[%d/%d] %s - %s (UP)\n", combo_idx, total, tissue, trait))
    res_up <- run_dtsea_for_direction(tissue, trait, "UP", output_dir_up)
    
    # ---- 8.2 Analyze DOWN genes ----
    cat(sprintf("[%d/%d] %s - %s (DOWN)\n", combo_idx, total, tissue, trait))
    res_down <- run_dtsea_for_direction(tissue, trait, "DOWN", output_dir_down)
    
    # ---- 8.3 Record ----
    summary_all <- rbind(summary_all, data.table(
      tissue = tissue,
      trait = trait,
      up_status = res_up$status,
      up_n_drugs = ifelse(res_up$status == "success", res_up$n_drugs, NA),
      up_n_sig = ifelse(res_up$status == "success", res_up$n_sig, NA),
      down_status = res_down$status,
      down_n_drugs = ifelse(res_down$status == "success", res_down$n_drugs, NA),
      down_n_sig = ifelse(res_down$status == "success", res_down$n_sig, NA)
    ))
  }
}

# ---------- 9. Save summary ----------
fwrite(summary_all, file.path(DERIVED, "drug/DTSEA_summary_both_directions.csv"))

cat("\n========== Analysis complete ==========\n")
cat("UP results saved in:", output_dir_up, "\n")
cat("DOWN results saved in:", output_dir_down, "\n")
cat("Summary file:", file.path(DERIVED, "DTSEA_summary_both_directions.csv"), "\n")

# ---------- 10. Print statistics ----------
cat("\n========== Summary statistics ==========\n")
summary_stats <- summary_all[, .(
  up_success = sum(up_status == "success", na.rm = TRUE),
  up_skipped = sum(up_status == "skipped", na.rm = TRUE),
  up_failed = sum(!up_status %in% c("success", "skipped"), na.rm = TRUE),
  down_success = sum(down_status == "success", na.rm = TRUE),
  down_skipped = sum(down_status == "skipped", na.rm = TRUE),
  down_failed = sum(!down_status %in% c("success", "skipped"), na.rm = TRUE)
)]

print(summary_stats)

# ---------- 11. Compare the number of significant drugs, UP vs DOWN ----------
cat("\n========== Significant drug count comparison, UP vs DOWN ==========\n")
comparison <- summary_all[up_status == "success" & down_status == "success", 
                          .(tissue, trait, up_n_sig, down_n_sig)]
comparison[, diff := down_n_sig - up_n_sig]
comparison_sorted <- comparison[order(-diff), ]

cat("Top 10 tissue-disease combinations (most extra significant drugs in DOWN vs UP):\n")
print(head(comparison_sorted, 10))

cat("\nTop 10 tissue-disease combinations (most extra significant drugs in UP vs DOWN):\n")
print(head(comparison_sorted[order(diff), ], 10))

fwrite(comparison_sorted, file.path(DERIVED, "drug/DTSEA_UP_vs_DOWN_comparison.csv"))
cat("\nComparison results saved in:", file.path(DERIVED, "DTSEA_UP_vs_DOWN_comparison.csv"), "\n")
