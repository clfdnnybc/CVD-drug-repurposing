# =============================================================================
# 05 Drug reversal | Reversal scoring: Pearson + Spearman, mean rank
# -----------------------------------------------------------------------------
# Purpose : Per tissue and trait, rank all compounds and keep the top 100.
# Inputs  : lincs_splits; df_combined
# Outputs : per-tissue top-100 tables
# Paper   : Methods 2.6; Results 3.5
# Origin  : author's original analysis script (output/drug/main.R)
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
# Drug-disease correlation analysis (two-method fusion: Pearson + Spearman)
# Streaming: keep only the top100 for each GWAS at a time, memory friendly
# ============================================================================

library(reticulate)
library(data.table)
library(dplyr)

np <- import("numpy")
# ---- Load Landmark genes globally (executed once at script start) ----
gene_info <- fread(LINCS_GENE_INFO)
landmark_entrez <- as.character(gene_info[pr_is_lm == 1, pr_gene_id])

# ----------------------------------------------------------------------------
# Simplified trait labels
# ----------------------------------------------------------------------------
simplified_type <- c(
  "GWAS1" = "Pulmonary", "GWAS2" = "CHD", "GWAS3" = "Hypertensive",
  "GWAS4" = "Hypertensive_no_excl", "GWAS5" = "Hypertensive_renal",
  "GWAS6" = "Hypertensive_renal_no_excl", "GWAS7" = "IHD",
  "GWAS8" = "Ischemic", "GWAS9" = "Pulmonary_circ",
  "GWAS10" = "Rheumatic", "GWAS11" = "Secondary_right",
  "GWAS12" = "Secondary_right_no_excl", "GWAS13" = "Valvular",
  "GWAS14" = "Valvular_no_excl", "GWAS15" = "CHD_Peden",
  "GWAS16" = "CHD_Nikpay", "GWAS17" = "CHD_Schunkert",
  "GWAS18" = "CHD_Deloukas", "GWAS19" = "Father_heart",
  "GWAS20" = "Mother_heart", "GWAS21" = "Sibling_heart",
  "GWAS22" = "Chronic_IHD", "GWAS23" = "Mother_heart_Ben",
  "GWAS24" = "Sibling_heart_Ben", "GWAS25" = "Other_chronic_IHD",
  "GWAS26" = "Atherosclerotic", "GWAS27" = "Father_heart_Ben",
  "GWAS28" = "Family_history", "GWAS29" = "Unspecified_IHD",
  "GWAS30" = "Atherosclerotic_secondary", "GWAS31" = "Unspecified_IHD_secondary",
  "GWAS32" = "CHD_event", "GWAS33" = "CHD_event_no_revasc",
  "GWAS34" = "IHD_wide", "GWAS35" = "IHD_AFR",
  "GWAS36" = "IHD_CSA", "GWAS37" = "Chronic_IHD_AFR",
  "GWAS38" = "Chronic_IHD_CSA"
)

# ----------------------------------------------------------------------------
# Helper function 1: extract the GWAS Z-score matrix
# ----------------------------------------------------------------------------
get_gwas_matrix <- function(tissue_name, df_combined, traits, gene_order_path, entrez_map) {
  gene_order <- readLines(gene_order_path)
  n_genes <- length(gene_order)
  n_traits <- length(traits)
  Z <- matrix(0, nrow = n_genes, ncol = n_traits)
  rownames(Z) <- gene_order
  colnames(Z) <- traits
  
  for (j in seq_along(traits)) {
    tr <- traits[j]
    sub <- df_combined[df_combined$trait == tr & df_combined$tissue == tissue_name, ]
    if (nrow(sub) == 0) next
    
    ensembl <- gsub("\\..*$", "", sub$gene)
    entrez <- entrez_map[ensembl]
    valid <- !is.na(entrez) & entrez %in% gene_order
    if (!any(valid)) next
    
    zscores <- sub$zscore[valid]
    entrez_valid <- entrez[valid]
    avg_z <- tapply(zscores, entrez_valid, mean)
    Z[as.character(names(avg_z)), j] <- avg_z
  }
  return(Z)
}

# ----------------------------------------------------------------------------
# Core change: process_chunk (drop the Extreme method, keep only Pearson + Spearman)
# ----------------------------------------------------------------------------

# ---- fixed version of process_chunk ----
process_chunk <- function(chunk_npy, chunk_id_txt, Z_gwas, gene_order,
                          landmark_ids = landmark_entrez,
                          min_genes = 30) {
  X <- as.matrix(np$load(chunk_npy))
  colnames(X) <- gene_order
  drug_ids <- readLines(chunk_id_txt)
  n_drugs <- nrow(X)
  n_gwas <- ncol(Z_gwas)
  
  # Pre-determine which genes are landmarks
  idx_lm <- which(gene_order %in% landmark_ids)
  cat("  Landmark genes:", length(idx_lm), "\n")
  
  X_lm <- X[, idx_lm, drop = FALSE]
  Z_lm <- Z_gwas[idx_lm, , drop = FALSE]
  
  pearson_mat  <- matrix(NA, nrow = n_drugs, ncol = n_gwas)
  spearman_mat <- matrix(NA, nrow = n_drugs, ncol = n_gwas)
  
  # For each trait separately, filter to the gene subset with |Z| > 2, then compute the correlation
  for (j in 1:n_gwas) {
    idx_sig <- which(abs(Z_lm[, j]) > 2)
    if (length(idx_sig) < min_genes) {
      # Too few genes; relax the threshold to |Z| > 1.5
      idx_sig <- which(abs(Z_lm[, j]) > 1.5)
    }
    if (length(idx_sig) < min_genes) next
    
    X_sub <- X_lm[, idx_sig, drop = FALSE]
    z_sub <- Z_lm[idx_sig, j, drop = FALSE]
    
    pearson_mat[, j]  <- cor(t(X_sub), as.vector(z_sub),
                             method = "pearson", use = "pairwise.complete.obs")
    spearman_mat[, j] <- cor(t(X_sub), as.vector(z_sub),
                             method = "spearman", use = "pairwise.complete.obs")
  }
  
  dt <- data.table(
    drug   = rep(drug_ids, each = n_gwas),
    trait  = rep(colnames(Z_gwas), times = n_drugs),
    pearson  = as.vector(pearson_mat),
    spearman = as.vector(spearman_mat)
  )
  # Drop trait × drug combinations with no signal
  dt <- dt[!is.na(pearson)]
  return(dt)
}

# ----------------------------------------------------------------------------
# Core change: update_top100 (compute the mean rank using only the two methods)
# ----------------------------------------------------------------------------
update_top100 <- function(current_top, new_chunk_dt, top_n = 100) {
  combined <- rbindlist(list(current_top, new_chunk_dt), use.names = TRUE, fill = TRUE)
  
  # Rank Pearson and Spearman separately
  combined[, rank_p := rank(pearson, ties.method = "min"), by = trait]
  combined[, rank_s := rank(spearman, ties.method = "min"), by = trait]
  combined[, avg_rank := (rank_p + rank_s) / 2]  # mean rank of the two methods
  
  setorder(combined, trait, avg_rank)
  combined <- combined[, head(.SD, top_n), by = trait]
  combined[, c("rank_p", "rank_s") := NULL]
  return(combined)
}

# ----------------------------------------------------------------------------
# Process a single tissue
# ----------------------------------------------------------------------------
process_tissue <- function(tissue_name, df_combined, traits, gene_order_path,
                           chunk_dir, top_n = 100) {
  cat("Processing tissue:", tissue_name, "\n")
  
  # Read the gene order (only once)
  gene_order <- readLines(gene_order_path)
  
  Z_gwas <- get_gwas_matrix(tissue_name, df_combined, traits, gene_order_path, entrez_map)
  
  chunk_files <- list.files(chunk_dir, pattern = "\\.npy$", full.names = TRUE)
  id_files <- list.files(chunk_dir, pattern = "_ids\\.txt$", full.names = TRUE)
  idx <- order(as.numeric(gsub(".*chunk_|.npy", "", basename(chunk_files))))
  chunk_files <- chunk_files[idx]
  id_files <- id_files[idx]
  
  current_top <- data.table(
    drug = character(),
    trait = character(),
    pearson = numeric(),
    spearman = numeric()
  )[0,]
  
  for (i in seq_along(chunk_files)) {
    cat("  Processing chunk", i, "/", length(chunk_files), "\n")
    res_chunk <- process_chunk(chunk_files[i], id_files[i], Z_gwas, gene_order)  # pass in gene_order
    current_top <- update_top100(current_top, res_chunk, top_n)
    rm(res_chunk); gc()
  }
  
  setorder(current_top, trait, avg_rank)
  current_top[, trait := simplified_type[trait]]
  return(current_top)
}

# ==================== Main workflow ====================

# Path settings
drug_split_dir <- LINCS_SPLITS
gene_order_file <- file.path(drug_split_dir, "gene_ids.txt")

# ★★★ Use a new directory to avoid overwriting old results ★★★
output_dir <- file.path(RESULTS, "05_drug_reversal", "top100_per_tissue")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Load the Ensembl → Entrez mapping
ensembl_to_entrez <- read.csv(ENS2ENTREZ, stringsAsFactors = FALSE)
entrez_map <- setNames(ensembl_to_entrez$entrezgene_id, ensembl_to_entrez$ensembl_gene_id)

# Assume df_combined is already in the global environment
traits <- unique(df_combined$trait)
tissues <- unique(df_combined$tissue)

# Optional: test on the first 3 tissues (run all only after confirming the change is correct)
# tissues <- tissues[1:3]

for (i in seq_along(tissues)) {
  tiss <- tissues[i]
  out_file <- file.path(output_dir, paste0(gsub(" ", "_", tiss), "_top100.csv"))
  
  if (file.exists(out_file)) {
    cat(sprintf("\n[%d/%d] Skipping %s (output already exists)\n", i, length(tissues), tiss))
    next
  }
  
  cat(sprintf("\n[%d/%d] Starting tissue: %s\n", i, length(tissues), tiss))
  res <- process_tissue(
    tissue_name = tiss,
    df_combined = df_combined,
    traits = traits,
    gene_order_path = gene_order_file,
    chunk_dir = drug_split_dir,
    top_n = 100
  )
  fwrite(res, out_file)
  cat(sprintf("[%d/%d] Saved: %s\n", i, length(tissues), out_file))
}

cat("\nAll done! Results saved in:", output_dir, "\n")
