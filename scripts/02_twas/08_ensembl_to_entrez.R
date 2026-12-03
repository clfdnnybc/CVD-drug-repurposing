# =============================================================================
# 02 TWAS | Map Ensembl gene IDs to Entrez
# -----------------------------------------------------------------------------
# Purpose : biomaRt lookup used by all downstream gene-level analyses.
# Inputs  : df_combined.rds
# Outputs : ensembl_to_entrez.csv
# Paper   : Methods 2.1
# Origin  : author's original analysis script (output/drug/id.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Install and load biomaRt
if (!require("biomaRt")) install.packages("biomaRt")
library(biomaRt)

# Connect to the Ensembl database
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

# Retrieve all Ensembl IDs present in your GWAS data (strip version numbers)
ensembl_ids <- unique(gsub("\\..*$", "", df_combined$gene))

# Query the corresponding Entrez IDs
mapping <- getBM(attributes = c("ensembl_gene_id", "entrezgene_id"),
                 filters = "ensembl_gene_id",
                 values = ensembl_ids,
                 mart = ensembl)

# Remove rows where the Entrez ID is NA or empty
mapping <- mapping[!is.na(mapping$entrezgene_id) & mapping$entrezgene_id != "", ]

# Save to a local file so it can be loaded directly later
write.csv(mapping, ENS2ENTREZ, row.names = FALSE)
