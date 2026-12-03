# =============================================================================
# 05 Drug reversal | Map LINCS compounds to ChEMBL targets
# -----------------------------------------------------------------------------
# Purpose : InChIKey matching against ChEMBL 37; gene symbol mapping.
# Inputs  : LINCS pert_info; chembl_37.db
# Outputs : drug-target map
# Paper   : Methods 2.6
# Origin  : author's original analysis script (output/drug/inter.R)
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
# Build the drug-target mapping from ChEMBL SQLite (revised version)
# Dependencies: pert_info.txt (LINCS drug information), chembl_37.db
# ============================================================================

library(data.table)
library(dplyr)
library(RSQLite)
library(DBI)
library(org.Hs.eg.db)
library(AnnotationDbi)

# ---------- 1. Connect to ChEMBL database ----------
chembl_db_path <- CHEMBL_DB
if (!file.exists(chembl_db_path)) stop("ChEMBL database file not found!")
con <- dbConnect(SQLite(), dbname = chembl_db_path)

# ---------- 2. Standardization function (same as before) ----------
standardize_name <- function(name) {
  name <- tolower(trimws(name))
  name <- gsub("[[:punct:]]", " ", name)
  name <- gsub("\\s+", " ", name)
  name <- gsub("^brd-", "", name)
  name <- gsub("\\s*\\(.*\\)$", "", name)
  name <- gsub("\\s*\\[.*\\]$", "", name)
  name <- trimws(name)
  return(name)
}

# ---------- 3. Load LINCS pert_info ----------
pert_info <- fread(file.path(DERIVED, "drug/dtsea/GSE92742_Broad_LINCS_pert_info.txt"))
# Keep only small-molecule compounds, and drop those without a PubChem CID or standard_inchi_key
pert_info <- pert_info[pert_type == "trt_cp" & pubchem_cid != "-666" & inchi_key != "-666", ]
pert_info[, pert_iname_std := standardize_name(pert_iname)]
# Note: the column is named "inchi_key" in pert_info, and its value is the full key
pert_info[, inchi_key_full := inchi_key]

# Deduplicate (by inchi_key)
pert_info <- unique(pert_info, by = "inchi_key_full")

cat("Total unique drugs in pert_info (trt_cp):", nrow(pert_info), "\n")

# ---------- 4. Match compound_structures using standard_inchi_key ----------
# Query in batches
inchi_keys <- unique(pert_info$inchi_key_full)
batch_size <- 500
all_molregnos <- list()

for (i in seq(1, length(inchi_keys), by = batch_size)) {
  batch <- inchi_keys[i:min(i+batch_size-1, length(inchi_keys))]
  inchi_list <- paste0("'", batch, "'", collapse = ",")
  sql <- sprintf("
    SELECT molregno, standard_inchi_key 
    FROM compound_structures
    WHERE standard_inchi_key IN (%s)
  ", inchi_list)
  res <- dbGetQuery(con, sql)
  if (nrow(res) > 0) {
    all_molregnos[[length(all_molregnos)+1]] <- as.data.table(res)
  }
  cat("Processed inchi_key batch", i, "of", length(inchi_keys), "\n")
}

molregno_map <- rbindlist(all_molregnos, fill = TRUE)
cat("Matched", nrow(molregno_map), "inchi_keys to molregnos\n")

# Merge into pert_info (keep only the matched rows)
pert_info <- merge(pert_info, molregno_map, 
                   by.x = "inchi_key_full", 
                   by.y = "standard_inchi_key", 
                   all.x = FALSE)
pert_info <- pert_info[!is.na(molregno)]
cat("Drugs with molregno after matching:", nrow(pert_info), "\n")

# ---------- 5. Query drug-target relationships ----------
# Use the drug_mechanism table, joined via molregno
molregnos <- unique(pert_info$molregno)
batch_size <- 500
all_targets <- list()

for (i in seq(1, length(molregnos), by = batch_size)) {
  batch <- molregnos[i:min(i+batch_size-1, length(molregnos))]
  molregno_list <- paste(batch, collapse = ",")
  
  # Query: drug_mechanism → target_dictionary → target_components → component_sequences
  sql <- sprintf("
    SELECT 
      dm.molregno,
      dm.tid,
      dm.action_type,
      td.pref_name AS target_name,
      td.target_type,
      cs.accession,
      cs.component_id
    FROM drug_mechanism dm
    JOIN target_dictionary td ON dm.tid = td.tid
    LEFT JOIN target_components tc ON td.tid = tc.tid
    LEFT JOIN component_sequences cs ON tc.component_id = cs.component_id
    WHERE dm.molregno IN (%s)
  ", molregno_list)
  
  res <- dbGetQuery(con, sql)
  if (nrow(res) > 0) {
    all_targets[[length(all_targets)+1]] <- as.data.table(res)
  }
  cat("Processed molregno batch", i, "of", length(molregnos), "\n")
}

drug_mechanism_targets <- rbindlist(all_targets, fill = TRUE)
cat("Drug targets from drug_mechanism:", nrow(drug_mechanism_targets), "records\n")

# ---------- 6. Get Entrez IDs from component_sequences accessions ----------
# First build a molregno → pert_iname mapping
molregno_to_drug <- unique(pert_info[, .(molregno, pert_iname, pert_id)])

# Merge
target_merged <- merge(drug_mechanism_targets, molregno_to_drug, by = "molregno", all.x = TRUE)

# Filter out rows without an accession (i.e. no gene information)
target_merged <- target_merged[!is.na(accession)]

cat("Records with accession:", nrow(target_merged), "\n")

# Map UniProt IDs (accession) to Entrez IDs using org.Hs.eg.db
# Note: org.Hs.eg.db supports UNIPROT as a keytype
unique_accessions <- unique(target_merged$accession)

entrez_ids <- mapIds(
  org.Hs.eg.db,
  keys = unique_accessions,
  column = "ENTREZID",
  keytype = "UNIPROT",
  multiVals = "first"
)

# Build the mapping table
uniprot_to_entrez <- data.table(
  accession = names(entrez_ids),
  entrez_id = as.character(entrez_ids)
)
uniprot_to_entrez <- uniprot_to_entrez[!is.na(entrez_id)]

# Merge into target_merged
target_merged <- merge(target_merged, uniprot_to_entrez, by = "accession", all.x = FALSE)
target_merged <- target_merged[!is.na(entrez_id)]

cat("Records with Entrez ID:", nrow(target_merged), "\n")

# ---------- 7. Build the final long-format drug-target table ----------
drug_target <- unique(target_merged[, .(
  drug_id = pert_iname,
  gene_target = entrez_id
)])

cat("\nFinal drug-target pairs:", nrow(drug_target), "\n")
cat("Unique drugs:", uniqueN(drug_target$drug_id), "\n")
cat("Unique targets:", uniqueN(drug_target$gene_target), "\n")

# ---------- 8. Save results ----------
fwrite(drug_target, file.path(DERIVED, "drug/drug_targets_chembl.csv"))

# ---------- 9. Diagnostics: matching status against the top100 drugs ----------
top100 <- fread(file.path(DERIVED, "drug_top100_per_tissue_4methods_serial/Liver_top100.csv"))
sig_info <- fread(LINCS_SIG_MAP, select = c("sig_id", "pert_iname"))
setnames(sig_info, c("sig_id", "pert_iname"))
top100_annot <- merge(top100, sig_info, by.x = "drug", by.y = "sig_id", all.x = TRUE)
top100_annot[, pert_iname_std := standardize_name(pert_iname)]

# Match
matched <- merge(top100_annot, drug_target, by.x = "pert_iname", by.y = "drug_id", all.x = FALSE)
cat("\nTop100 drugs matched with targets:", uniqueN(matched$drug), "\n")
cat("Top100 drug-target pairs:", nrow(matched), "\n")

# Unmatched drugs
no_target <- top100_annot[!pert_iname %in% unique(drug_target$drug_id), .(drug, pert_iname)]
cat("Top100 drugs WITHOUT targets:", nrow(no_target), "\n")
if (nrow(no_target) > 0) {
  print(head(no_target, 10))
}

# ---------- 10. Close the database connection ----------
dbDisconnect(con)

cat("\nDone.\n")
