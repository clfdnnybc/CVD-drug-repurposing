# =============================================================================
# Project configuration — sourced by every R script in this repository
# -----------------------------------------------------------------------------
# All scripts assume they are run from the repository root:
#
#     cd CVD-drug-repurposing
#     Rscript scripts/03_postgwas/13_ppi_network.R
#
# To keep large input files outside the repository, set CVD_ROOT (project root)
# and optionally CVD_DATA (external data root):
#
#     export CVD_ROOT=/path/to/CVD-drug-repurposing
#     export CVD_DATA=/path/to/bulk_data
#
# See data/README.md for what each external file is and where to obtain it.
# =============================================================================

ROOT    <- normalizePath(Sys.getenv("CVD_ROOT", "."), mustWork = FALSE)
DATA    <- normalizePath(Sys.getenv("CVD_DATA", file.path(ROOT, "data")), mustWork = FALSE)
EXT     <- file.path(DATA, "external")     # downloaded third-party resources
DERIVED <- file.path(DATA, "derived")      # intermediate objects built here
RESULTS <- file.path(ROOT, "results")
TABLES  <- file.path(RESULTS, "tables")
FIGURES <- file.path(RESULTS, "figures")

for (d in c(DERIVED, TABLES, FIGURES, file.path(RESULTS, "logs"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ---- Study-level inputs -----------------------------------------------------
GWAS_MANIFEST    <- file.path(DATA, "gwas_manifest.tsv")      # 38 CVD GWAS
TRAIT_CATEGORIES <- file.path(DATA, "trait_categories.csv")   # simplified labels
TISSUE_NAMES     <- file.path(DATA, "tissue_names.csv")       # GTEx tissue labels
CV_TISSUES       <- file.path(DATA, "cv_tissues_12.csv")      # 12 CVD-relevant tissues

# ---- TWAS pipeline ----------------------------------------------------------
METAXCAN_DIR     <- Sys.getenv("METAXCAN_DIR", file.path(DATA, "tools", "MetaXcan"))
MODEL_DIR        <- file.path(EXT, "GTEx_v8", "models", "eqtl", "mashr")
GTEX_TPM         <- file.path(EXT, "GTEx_v8", "GTEx_v8_gene_median_tpm.gct.gz")

DF_COMBINED      <- file.path(DERIVED, "df_combined.rds")     # 38 x 49 x 22,345
DF_SIG           <- file.path(DERIVED, "df_significant.rds")  # q < 0.05 subset
ENS2ENTREZ       <- file.path(DERIVED, "ensembl_to_entrez.csv")

# ---- LINCS / drug reversal --------------------------------------------------
LINCS_GCTX       <- file.path(EXT, "LINCS", "GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx")
LINCS_GENE_INFO  <- file.path(EXT, "LINCS", "GSE92742_Broad_LINCS_gene_info.txt")
LINCS_PERT_INFO  <- file.path(EXT, "LINCS", "GSE92742_Broad_LINCS_pert_info.txt")
LINCS_SIG_MAP    <- file.path(EXT, "LINCS", "mapping.txt")
LINCS_SPLITS     <- file.path(DERIVED, "lincs_splits")

# ---- Drug annotation --------------------------------------------------------
CHEMBL_DB         <- file.path(EXT, "chembl", "chembl_37.db")
CHEMBL_TARGETS    <- file.path(DERIVED, "chembl_activities_target.csv")
CHEMBL_ATC        <- file.path(DERIVED, "chembl_inchikey_atc.csv")
CHEMBL_INDICATION <- file.path(DERIVED, "chembl_inchikey_indication.csv")
CHEMBL_MECHANISM  <- file.path(DERIVED, "chembl_inchikey_mechanism.csv")
DGIDB_TARGETS     <- file.path(DERIVED, "drug_targets_dgidb_enhanced.csv")
DTSEA_COMBINED    <- file.path(DERIVED, "dtsea_all_results_combined.csv")
DTSEA_TOP200      <- file.path(DERIVED, "drug_mean_nes_top200.csv")

# ---- Network / enrichment resources ----------------------------------------
STRING_ALIASES <- file.path(EXT, "STRING", "9606.protein.aliases.v12.0.txt")
STRING_LINKS   <- file.path(EXT, "STRING", "9606.protein.physical.links.v12.0.txt")
KEGG_LINK      <- file.path(EXT, "KEGG", "kegg_link_hsa_pathway.txt")
KEGG_NAMES     <- file.path(EXT, "KEGG", "kegg_pathway_names.txt")
HALLMARK_GMT   <- file.path(EXT, "MSigDB", "h.all.v2023.2.Hs.symbols.gmt")

# ---- Independent validation ------------------------------------------------
CTD_CHEM_DIS  <- file.path(EXT, "CTD", "CTD_chemicals_diseases.tsv")
CTD_CHEM_GENE <- file.path(EXT, "CTD", "CTD_chem_gene_ixns.tsv")

# ---- Shared plotting defaults ----------------------------------------------
FONT_FAMILY <- "Nimbus Sans"   # Helvetica metric-compatible; use cairo_pdf
