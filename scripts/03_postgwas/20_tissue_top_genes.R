# =============================================================================
# 03 Post-GWAS | Top 50 genes per GTEx tissue
# -----------------------------------------------------------------------------
# Purpose : Tissue-specific prioritisation with prior-evidence annotation.
# Inputs  : df_significant.rds; Open Targets; PubMed
# Outputs : Table S7a-c; Table 2
# Paper   : Results 3.3; Table 2
# Origin  : author's original analysis script (twas_downstream/13_tissue_top_genes/run.R)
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
# Top50 significant genes for 12 cardiovascular-related tissues
# Logic: for each gene take the maximum |z| across 38 traits and select the top 50 in descending order
#       (larger |z| = stronger association with cardiovascular disease)
# ============================================================
suppressMessages({library(data.table)})
OUT <- file.path(RESULTS, "03_postgwas", "tissue_top_genes")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# The 12 requested tissues (display name → underscored name in the data)
WANT <- c(
  "Heart - Atrial Appendage"        = "Heart_Atrial_Appendage",
  "Heart - Left Ventricle"          = "Heart_Left_Ventricle",
  "Artery - Aorta"                  = "Artery_Aorta",
  "Artery - Coronary"               = "Artery_Coronary",
  "Artery - Tibial"                 = "Artery_Tibial",
  "Whole Blood"                     = "Whole_Blood",
  "Adipose - Subcutaneous"          = "Adipose_Subcutaneous",
  "Adipose - Visceral (Omentum)"    = "Adipose_Visceral_Omentum",
  "Liver"                           = "Liver",
  "Adrenal Gland"                   = "Adrenal_Gland",
  "Pancreas"                        = "Pancreas",
  "Thyroid"                         = "Thyroid"
)

source(file.path(ROOT, "config", "simplified_labels.R"))
df <- readRDS(DF_COMBINED); setDT(df)
df <- df[tissue %in% WANT]
cat("records included:", nrow(df), "\n")

# Per tissue × gene: maximum |z|, corresponding trait, and number of traits significant (|z|>3)
res <- df[, {
  az <- abs(zscore)
  i  <- which.max(az)
  .(max_abs_z = az[i],
    top_trait = trait[i],
    direction = ifelse(zscore[i] > 0, "up", "down"),
    n_traits_z3 = sum(az > 3),
    n_traits_z4 = sum(az > 4))
}, by = .(tissue, gene, gene_name)]

res <- res[!is.na(max_abs_z)]
setorder(res, tissue, -max_abs_z, na.last = TRUE)
top50 <- res[, head(.SD, 50), by = tissue]
top50[, rank := seq_len(.N), by = tissue]
top50[, tissue_display := names(WANT)[match(tissue, WANT)]]
top50[, top_trait_name := simplified_type[top_trait]]

fwrite(top50, file.path(OUT, "top50_genes_all_tissues.csv"))
cat("wrote top50_genes_all_tissues.csv\n\n")

# Print per tissue
for (t in WANT) {
  d <- top50[tissue == t]
  cat(sprintf("\n==================== %s (%d genes) ====================\n", names(WANT)[which(WANT == t)], nrow(d)))
  for (i in seq_len(nrow(d))) {
    cat(sprintf("%3d. %-12s |z|=%.2f  %-14s %-4s  traits |z|>3: %d\n",
                d$rank[i], d$gene_name[i], d$max_abs_z[i],
                d$top_trait_name[i], d$direction[i], d$n_traits_z3[i]))
  }
}
