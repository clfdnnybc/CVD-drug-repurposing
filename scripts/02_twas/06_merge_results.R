# =============================================================================
# 02 TWAS | Merge S-PrediXcan outputs into one table
# -----------------------------------------------------------------------------
# Purpose : Combine 1862 CSVs, attach trait and tissue labels.
# Inputs  : spredixcan/eqtl/*.csv; gwastable.txt
# Outputs : df_combined.rds (38 x 49 x 22,345)
# Paper   : Methods 2.1
# Origin  : author's original analysis script (output/R/mergexcan.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Load required packages
library(dplyr)       # Data manipulation
library(purrr)       # Loop processing
library(readr)       # Fast reading of CSV and TSV

# ==================== Set paths ====================
spredixcan_dir <- file.path(file.path(DERIVED, "spredixcan", "eqtl"), "")
mapping_file   <- GWAS_MANIFEST   # Set to the text-file path

# ==================== Read the mapping table (text file) ====================
# Use read_tsv to read the tab-separated file; it handles spaces in column names automatically
mapping <- read_tsv(mapping_file, show_col_types = FALSE)

# Inspect the column names to confirm the actual names
# print(names(mapping))

# Rename according to the actual column names (assumed to be 'name' and 'OpenGwas id')
mapping <- mapping %>%
  rename(
    custom_name = name,                # Custom-name column
    opengwas_id = `OpenGwas id`        # Note the backticks, because the column name contains a space
  ) %>%
  select(custom_name, opengwas_id)

# Convert to a named vector for fast lookup
id2name <- setNames(mapping$custom_name, mapping$opengwas_id)

# ==================== Retrieve all SPrediXcan files ====================
file_list <- list.files(spredixcan_dir, pattern = "__PM__.*\\.csv$", full.names = TRUE)
cat("Found", length(file_list), "SPrediXcan result files\n")

# ==================== Define a function to parse filenames ====================
parse_filename <- function(filename) {
  # Filename format: {gwas_id}__PM__{tissue}.csv
  base <- basename(filename)
  # Extract using a regular expression
  parts <- stringr::str_match(base, "^(.*?)__PM__(.*?)\\.csv$")
  gwas_id <- parts[1, 2]
  tissue  <- parts[1, 3]
  return(list(gwas_id = gwas_id, tissue = tissue))
}

# ==================== Loop over files, read and merge ====================
df_combined <- file_list %>%
  map_dfr(function(f) {
    info <- parse_filename(f)
    gwas_id <- info$gwas_id
    tissue  <- info$tissue
    
    if (!gwas_id %in% names(id2name)) {
      warning("No custom name found for OpenGWAS ID '", gwas_id, "'; using the OpenGWAS ID instead. File: ", f)
      trait <- gwas_id
    } else {
      trait <- id2name[gwas_id]
    }
    
    df <- read_csv(f, show_col_types = FALSE)
    
    df <- df %>%
      mutate(
        tissue = tissue,
        trait = trait,
        .after = last_col()
      )
    
    return(df)
  })

# ==================== Inspect the results ====================
cat("Merge complete! Total rows: ", nrow(df_combined), "\n")
cat("Column names: ", paste(names(df_combined), collapse = ", "), "\n")

# Save the merged data frame
save(df_combined, file = file.path(DERIVED, "spredixcan_combined.RData"))
# Optionally save as CSV (note that it may be very large)
# write_csv(df_combined, file.path(DERIVED, "spredixcan_combined.csv"))

# =============================================================================
