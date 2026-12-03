# =============================================================================
# 06 Drug downstream | Three-dimensional consensus ranking
# -----------------------------------------------------------------------------
# Purpose : Combine reversal, DTSEA and CTD evidence into 11 final candidates.
# Inputs  : reversal, DTSEA, CTD results
# Outputs : Fig. 7B; Table 3; Table S18
# Paper   : Results 3.7; Fig. 7B; Table 3
# Origin  : author's original analysis script (drug_downstream/7)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2); library(scales); library(DBI); library(RSQLite)})
FAM <- FONT_FAMILY   # same source as Helvetica
OUT <- file.path(RESULTS, "06_drug_downstream", "consensus")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. Read the two-stage final list ============
fin <- fread(file.path(OUT, "candidate_final_ranking_2stage.csv"))
setorder(fin, -mean_NES)   # ensure descending order by DTSEA NES
fin[, final_rank := .I]

# ============ 1b. Indications: re-match the whole ChEMBL 37 database by drug name/synonym ============
# The old version used chembl_inchikey_indication.csv (exact InChIKey matching); compounds with inconsistent stereochemistry
# would be missed, yielding many NAs; here we switch to name matching, covering molecule_dictionary + molecule_synonyms.
DB <- CHEMBL_DB
con <- dbConnect(SQLite(), DB)
md <- as.data.table(dbGetQuery(con, "SELECT molregno, chembl_id, pref_name FROM molecule_dictionary"))
ms <- as.data.table(dbGetQuery(con, "SELECT molregno, synonyms   FROM molecule_synonyms"))
di <- as.data.table(dbGetQuery(con, "SELECT molregno, mesh_heading, max_phase_for_ind FROM drug_indication"))
dbDisconnect(con)

norm <- function(x) gsub("[^a-z0-9]", "", tolower(trimws(x)))
md[, npref := norm(pref_name)]
ms[, nsyn  := norm(synonyms)]

fin[, cand := norm(pert_iname)]
cn <- fin$cand

hits <- rbindlist(list(
  md[npref %in% cn, .(molregno, cand = npref)],
  ms[nsyn  %in% cn, .(molregno, cand = nsyn)]
), use.names = TRUE, fill = TRUE)
hits <- unique(hits)

ind <- unique(merge(hits, di, by = "molregno", allow.cartesian = TRUE))
cv_kw <- c("heart", "cardiac", "cardiomyopathy", "myocardial", "coronary", "angina",
           "arrhythmia", "atrial fibrillation", "ventricular", "hypertension",
           "atherosclerosis", "stroke", "cerebrovascular", "thrombosis", "embolism",
           "cardiovascular", "peripheral arterial", "peripheral vascular", "vascular disease",
           "pulmonary hypertension", "infarction", "ischaemia", "ischemia",
           "heart failure", "valvular")
ind[, is_cv := grepl(paste(cv_kw, collapse = "|"), mesh_heading, ignore.case = TRUE)]

agg <- ind[, .(n_indications  = uniqueN(mesh_heading),
               n_cv           = uniqueN(mesh_heading[is_cv]),
               cv_indications = paste(sort(unique(mesh_heading[is_cv])), collapse = "; "),
               cv_max_phase   = suppressWarnings(max(max_phase_for_ind[is_cv], na.rm = TRUE)),
               n_cv_approved  = uniqueN(mesh_heading[is_cv & max_phase_for_ind == 4])),
            by = cand]
agg[!is.finite(cv_max_phase), cv_max_phase := NA]

# Non-cardiovascular indications: after term cleaning, take the top 3 by highest phase
noncv <- ind[is_cv == FALSE & !is.na(mesh_heading)]
setorder(noncv, cand, -max_phase_for_ind, mesh_heading)   # ensure head(3) picks the highest phase
generic <- c("Neoplasms", "Aging", "Inflammation", "Eye Diseases",
             "Heart Diseases", "Cardiovascular Diseases", "Signs and Symptoms")
qual <- c("Male", "Female", "Child", "Adolescent", "Adult", "Infant", "Aged")
simplify_terms <- function(t) {
  t <- setdiff(unique(t), generic)
  if (!length(t)) return(character(0))
  parts <- strsplit(t, ",")
  # Drop sub-terms made up only of sex/age qualifiers (e.g. "Breast Neoplasms, Male"), provided the parent term is also present
  is_qual <- vapply(seq_along(t), function(i) {
    p <- trimws(parts[[i]])
    length(p) > 1 && trimws(tail(p, 1)) %in% qual &&
      paste(trimws(head(p, -1)), collapse = ",") %in% t
  }, logical(1))
  t <- t[!is_qual]
  # Within a family keep only the most specific term ("Leukemia" gives way to "Leukemia, Promyelocytic, Acute")
  t[!vapply(t, function(x) any(startsWith(t, paste0(x, ","))), logical(1))]
}
agg_nc <- noncv[, .(ind_terms = list(head(simplify_terms(mesh_heading), 3)),
                    max_non_cv_phase = suppressWarnings(max(max_phase_for_ind, na.rm = TRUE))),
                by = cand]
agg_nc[!is.finite(max_non_cv_phase), max_non_cv_phase := NA]

fin <- merge(fin, agg,    by = "cand", all.x = TRUE)
fin <- merge(fin, agg_nc, by = "cand", all.x = TRUE)
fin[is.na(n_cv), n_cv := 0L][is.na(n_cv_approved), n_cv_approved := 0L]
fin[is.na(n_indications), n_indications := 0L]
fin[, has_any_cv      := n_cv > 0]
fin[, has_approved_cv := n_cv_approved > 0]
setorder(fin, final_rank)

# Drug display name (first letter capitalized)
cap <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
fin[, label := cap(pert_iname)]

cat(sprintf("=== Final %d candidate drugs ===\n", nrow(fin)))
print(fin[, .(final_rank, pert_iname, n_top100, n_therapeutic, mean_NES = round(mean_NES, 3),
              n_cv, cv_max_phase, has_approved_cv)])
cat("\nWith any cardiovascular record:", sum(fin$has_any_cv), "/", nrow(fin),
    "  with an approved cardiovascular indication:", sum(fin$has_approved_cv), "/", nrow(fin),
    "  no indication record at all:", sum(fin$n_indications == 0), "/", nrow(fin), "\n")

# ============ 2. Figure 1: horizontal bar chart of DTSEA NES (refined ranking results) ============
fin[, label := factor(label, levels = rev(fin$label))]
cv_lab <- if (max(fin$cv_max_phase, na.rm = TRUE) < 4)
  "Cardiovascular indication investigated (phase ≤3)" else
  "Cardiovascular indication investigated"
fin[, repurpose := ifelse(has_any_cv, cv_lab, "No cardiovascular indication recorded")]

p1 <- ggplot(fin, aes(x = mean_NES, y = label, fill = repurpose)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text(aes(x = ifelse(mean_NES < 0, 0.06, mean_NES + 0.01),
                label = sprintf("rev=%d  CTD=%d", n_top100, n_therapeutic)),
            hjust = 0, size = 3.6, family = FAM, color = "grey25") +
  scale_fill_manual(values = setNames(c("#377EB8", "#E41A1C"),
                                      c("No cardiovascular indication recorded", cv_lab))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.28))) +
  labs(x = "Mean DTSEA NES (network target-set enrichment)", y = "",
       fill = "") +
  theme_minimal(base_size = 13, base_family = FAM) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(legend.position = "top",
        legend.text = element_text(size = 11),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 12),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 6, 4, 4))
cairo_pdf(file.path(OUT, "barplot_final_ranking.pdf"), width = 7.2, height = 5.4, family = FAM)
print(p1); dev.off()

# ============ 3. Figure 2: evidence matrix heatmap (candidate drugs × 3 dimensions) ============
# Three dimensions: reversal top20%, CTD evidence, DTSEA NES top20%
fin[, vote_rev := TRUE]                          # already passed at stage 1
fin[, vote_ctd := TRUE]                          # already passed at stage 1
# Whether DTSEA NES is in the top20% (among the 127 drugs with an NES)
nes_all <- fread(DTSEA_TOP200)
topN <- ceiling(0.2 * nrow(nes_all))
thr <- sort(nes_all$mean_NES, decreasing = TRUE)[topN]
fin[, vote_nes := mean_NES >= thr]

mat <- melt(fin[, .(label, vote_rev, vote_ctd, vote_nes)],
            id.vars = "label", variable.name = "dim", value.name = "hit")
mat[, dim := factor(dim, levels = c("vote_rev", "vote_ctd", "vote_nes"),
                    labels = c("Reversal rank\n(top 20%)", "CTD evidence\n(present)", "DTSEA NES\n(top 20%)"))]
mat[, label := factor(label, levels = rev(levels(fin$label)))]

p2 <- ggplot(mat, aes(x = dim, y = label, fill = hit)) +
  geom_tile(color = "white", linewidth = 1.2) +
  scale_fill_manual(values = c("TRUE" = "#2C7BB6", "FALSE" = "grey90"), na.value = "grey90") +
  labs(title = paste0("Evidence matrix for the ", nrow(fin), " final candidates"),
       x = "", y = "", fill = "Passed") +
  theme_minimal(base_size = 11, base_family = FAM) +
  theme(axis.text.x = element_text(size = 9),
        legend.position = "none",
        panel.grid = element_blank())
cairo_pdf(file.path(OUT, "heatmap_evidence_matrix.pdf"), width = 5.5, height = 6.5, family = FAM)
print(p2); dev.off()

# ============ 4. Table 2 data ============
fin[, known_ind := vapply(ind_terms, function(t) {
  if (length(t) == 0) "None recorded" else paste(t, collapse = "; ")
}, character(1))]

tab2 <- fin[, .(Rank = final_rank,
                `Candidate drug` = pert_iname,
                `Reversal count` = n_top100,
                `CTD therapeutic records` = n_therapeutic,
                `Mean DTSEA NES` = round(mean_NES, 3),
                `Known indication` = known_ind,
                `CV indication (highest phase)` = ifelse(is.na(cv_max_phase), "—",
                                                         as.character(cv_max_phase)))]
fwrite(tab2, file.path(OUT, "table2_final_candidates.csv"))

# ============ 5. Sync panels to the paper figure directory ============
# The combined version is produced by manuscript_assets/scripts/make_Fig7_combined.R; this script only syncs the files
FIG  <- file.path(ROOT, "manuscript")
file.copy(file.path(OUT, "barplot_final_ranking.pdf"),  file.path(FIG, "Fig7B_two_stage_ranking.pdf"), overwrite = TRUE)
file.copy(file.path(OUT, "table2_final_candidates.csv"), file.path(FIG, "Table3_final_candidates.csv"), overwrite = TRUE)

cat("\nWritten:\n  barplot_final_ranking.pdf\n  heatmap_evidence_matrix.pdf\n  table2_final_candidates.csv\n  (combined version: manuscript_assets/scripts/make_Fig7_combined.R)\n")
