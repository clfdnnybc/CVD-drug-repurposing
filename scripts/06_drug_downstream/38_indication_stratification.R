# =============================================================================
# 06 Drug downstream | Existing indications of candidate drugs
# -----------------------------------------------------------------------------
# Purpose : Flag cardiovascular indications in ChEMBL.
# Inputs  : candidate drugs; ChEMBL indication
# Outputs : Fig. 6B; Table S15
# Paper   : Results 3.6; Fig. 6B
# Origin  : author's original analysis script (drug_downstream/5)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2)})
FAM <- FONT_FAMILY   # same source as Helvetica
OUT <- file.path(RESULTS, "06_drug_downstream", "indication")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ Data ============
comb <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
comb[, drug_id := pert_iname]
comb[, final_rank := .I]
comb[, mean_NES := 0]   # no DTSEA values yet at the reversal ranking stage
ind <- fread(CHEMBL_INDICATION)
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])
norm <- function(x) gsub("[ -]+", "-", tolower(trimws(x)))

# ChEMBL molecule name -> standard InChIKey (molecules with >=1 drug_indication),
# used as a fallback when a LINCS InChIKey differs from the ChEMBL one in the
# stereochemistry block (e.g. sirolimus, tretinoin)
CHEMBL_NAME_MAP <- Sys.getenv("CHEMBL_NAME_MAP",
                              "$DATA/derived/chembl_name_to_inchikey.csv")
CHEMBL_NAME_MAP <- gsub("\\$DATA", DATA, CHEMBL_NAME_MAP)
name_map <- fread(CHEMBL_NAME_MAP)

# top100 candidate drugs (composite ranking)
top100 <- comb[final_rank <= 100]
top100[, dn := norm(drug_id)]
top100_key <- pi2key[pert_iname %in% top100$drug_id]

# ============ Indication matching ============
d <- merge(top100_key, ind, by = "inchi_key", allow.cartesian = TRUE)

# Cardiovascular-related MeSH keywords
cv_kw <- c("heart", "cardiac", "cardiomyopathy", "myocardial", "coronary", "angina",
           "arrhythmia", "atrial fibrillation", "ventricular", "hypertension",
           "atherosclerosis", "stroke", "cerebrovascular", "thrombosis", "embolism",
           "vascular", "pulmonary hypertension", "infarction", "isch?emia",
           "heart failure", "valvular", "peripheral arterial")
d[, is_cv := grepl(paste(cv_kw, collapse = "|"), mesh_heading, ignore.case = TRUE)]

# Summarize indications per drug
summarise_ind <- function(x, bycol) {
  x[, .(indications = paste(unique(mesh_heading), collapse = " | "),
        cv_inds = paste(unique(mesh_heading[is_cv == TRUE]), collapse = " | "),
        has_cv = any(is_cv),
        max_phase = max(max_phase_for_ind, na.rm = TRUE),
        max_phase_cv = if (any(is_cv)) max(max_phase_for_ind[is_cv == TRUE], na.rm = TRUE) else NA_real_),
    by = bycol]
}
drug_ind <- summarise_ind(d, "pert_iname")

# Merge back into the candidate list
top100[, dn2 := norm(drug_id)]
drug_ind[, dn2 := norm(pert_iname)]
cand <- merge(top100, drug_ind, by = "dn2", all.x = TRUE)

# ---- fallback: name -> ChEMBL InChIKey -> indication -----------------------
cand_missing <- cand[is.na(indications), dn2]
if (length(cand_missing) > 0) {
  fb_key <- unique(name_map[norm_name %in% cand_missing, .(dn2 = norm_name, inchi_key)])
  fb <- merge(fb_key, ind, by = "inchi_key", allow.cartesian = TRUE)
  fb[, is_cv := grepl(paste(cv_kw, collapse = "|"), mesh_heading, ignore.case = TRUE)]
  fb_ind <- summarise_ind(fb, "dn2")

  cand <- merge(cand, fb_ind, by = "dn2", all.x = TRUE, suffixes = c("", ".fb"))
  cand[, `:=`(
    indications  = fifelse(is.na(indications),  indications.fb,  indications),
    cv_inds      = fifelse(is.na(cv_inds),      cv_inds.fb,      cv_inds),
    has_cv       = fifelse(is.na(has_cv),       has_cv.fb,       has_cv),
    max_phase    = fifelse(is.na(max_phase),    max_phase.fb,    max_phase),
    max_phase_cv = fifelse(is.na(max_phase_cv), max_phase_cv.fb, max_phase_cv))]
  cand[, c("indications.fb", "cv_inds.fb", "has_cv.fb", "max_phase.fb", "max_phase_cv.fb") := NULL]
}
cand[is.na(has_cv), has_cv := FALSE]
cand[, dn2 := NULL][, dn := NULL]

# Output
fwrite(cand, file.path(OUT, "repurposing_candidates.csv"))
cat("[Candidate list] top100 drugs with an indication record:", sum(!is.na(cand$indications)), "/100\n")
cat("  With a cardiovascular indication:", sum(cand$has_cv, na.rm = TRUE), "\n")
cat("  Without a cardiovascular indication (potential repurposing):", sum(!cand$has_cv & !is.na(cand$indications), na.rm = TRUE), "\n\n")

cat("=== Top30 candidate drugs and their known indications ===\n")
print(cand[1:30, .(final_rank, drug_id, mean_NES = round(mean_NES, 2),
                   has_cv, cv_inds = substr(cv_inds, 1, 50),
                   indications = substr(indications, 1, 40))])

# ============ Figure: proportion with/without a cardiovascular indication ============
known_ind <- cand[!is.na(indications)]
tab <- known_ind[, .(n = .N), by = has_cv]
tab[, label := ifelse(has_cv, "With cardiovascular\nindication (validation)", "Without cardiovascular\nindication (repurposing)")]
p <- ggplot(tab, aes(x = label, y = n, fill = label)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n), vjust = -0.5, size = 6) +
  scale_fill_manual(values = c("TRUE" = "#377EB8", "FALSE" = "#E41A1C")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "", y = "Number of drugs") +
  theme_minimal(base_size = 15, base_family = FAM) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.y = element_text(size = 13),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 6, 4, 4))
cairo_pdf(file.path(OUT, "barplot_cv_indication.pdf"), width = 5.6, height = 4.2, family = FAM)
print(p); dev.off()

cat("\nDone! Output in", OUT, "\n")
