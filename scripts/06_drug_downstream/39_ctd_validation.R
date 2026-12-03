# =============================================================================
# 06 Drug downstream | CTD cross-validation of the reversal ranking
# -----------------------------------------------------------------------------
# Purpose : Fisher enrichment of cardiovascular therapeutic evidence.
# Inputs  : CTD chemicals-diseases
# Outputs : OR 1.76, P = 0.003; Fig. 7A; Table S17
# Paper   : Results 3.7; Fig. 7A
# Origin  : author's original analysis script (drug_downstream/6)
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
OUT <- file.path(RESULTS, "06_drug_downstream", "ctd_validation")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. Read CTD chemical-disease associations ============
message("[1] Reading CTD chemical-disease associations...")
ctd <- fread(cmd = paste("grep -v '^#'", shQuote(CTD_CHEM_DIS)),
             sep = "\t", header = FALSE)
setnames(ctd, c("chem","chem_id","casrn","disease","disease_id",
                "evidence","inf_gene","inf_score","omim","pmid"))
cat("   CTD records:", nrow(ctd), "\n")

# ============ 2. Filter cardiovascular-related diseases ============
cv_kw <- paste(c("myocardial","coronary","hypertens","heart failure","atheroscler",
                 "cardiomyopath","arrhythmi","cardiovascular","stroke","angina",
                 "ischemi","valvular","aortic","thrombosis","embolism","hyperlipidemi",
                 "dyslipidemi","atrial fibrillation","cardiac","vascular"), collapse = "|")
ctd[, is_cv := grepl(cv_kw, disease, ignore.case = TRUE)]
cat("   CTD cardiovascular-related records:", sum(ctd$is_cv), "\n")

# ============ 3. Read candidate drugs (reversal ranking top200) ============
drugs <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
top200 <- drugs[1:200, .(pert_iname, n_top100)]
top200[, name_lc := tolower(trimws(pert_iname))]
cat("[2] Reversal top200 candidate drugs:", nrow(top200), "\n")

# ============ 4. Matching ============
ctd[, chem_lc := tolower(trimws(chem))]
ctd_cv <- ctd[is_cv == TRUE, .(chem_lc, disease, disease_id, evidence)]
matched <- merge(top200, ctd_cv, by.x = "name_lc", by.y = "chem_lc", allow.cartesian = TRUE)
n_matched_drug <- uniqueN(matched$pert_iname)
cat("[3] Match rate: of the top200,", n_matched_drug, "drugs have a cardiovascular association in CTD",
    sprintf("(%.1f%%)\n", 100*n_matched_drug/200))

# Three-tier classification: therapeutic > marker/mechanism > none
matched[, is_therapeutic := grepl("therapeutic", evidence, ignore.case = TRUE)]
drug_class <- matched[, .(n_cv_disease = uniqueN(disease_id),
                          n_therapeutic = sum(is_therapeutic, na.rm = TRUE)),
                      by = pert_iname]
drug_class[, has_therapeutic := n_therapeutic > 0]

# Add drugs that were not matched
unmatched <- top200[!(pert_iname %in% drug_class$pert_iname), .(pert_iname)]
unmatched[, `:=`(n_cv_disease = 0L, n_therapeutic = 0L, has_therapeutic = FALSE)]
drug_class <- rbind(drug_class, unmatched, fill = TRUE)
drug_class <- merge(top200[, .(pert_iname, n_top100)], drug_class, by = "pert_iname")
drug_class <- drug_class[order(-n_therapeutic, -n_cv_disease)]

drug_class[, tier := fifelse(has_therapeutic, "Therapeutic evidence (repurposing support)",
                      fifelse(n_cv_disease > 0, "Marker/mechanism only", "No CV association"))]
fwrite(drug_class, file.path(OUT, "candidate_CTD_cv_association.csv"))

cat("\n=== Three-tier classification of candidate drugs ===\n")
print(drug_class[, .N, by = tier])
cat("\n=== Top20 candidate drugs with therapeutic cardiovascular evidence ===\n")
print(head(drug_class[has_therapeutic == TRUE, .(pert_iname, n_cv_disease, n_therapeutic)], 20))

# ============ 5. Background comparison (top200 vs all drugs) ============
# Use the cardiovascular therapeutic proportion among all CTD chemicals as the background
ctd_cv_chem <- unique(ctd[is_cv == TRUE, .(chem_lc, is_therapeutic = grepl("therapeutic", evidence, ignore.case = TRUE))])
bg <- ctd_cv_chem[, .(is_therapeutic = any(is_therapeutic)), by = chem_lc]
n_bg <- nrow(bg); n_bg_thera <- sum(bg$is_therapeutic)

n_top_thera <- sum(drug_class$has_therapeutic)
# Fisher test
fisher_mat <- matrix(c(n_top_thera, 200 - n_top_thera,
                       n_bg_thera, n_bg - n_bg_thera), nrow = 2)
ft <- fisher.test(fisher_mat, alternative = "greater")
cat(sprintf("\n[Enrichment test] top200 with therapeutic CV evidence: %d/200 (%.1f%%); background (all CTD): %d/%d (%.1f%%)\n",
            n_top_thera, 100*n_top_thera/200, n_bg_thera, n_bg, 100*n_bg_thera/n_bg))
cat(sprintf("   Fisher OR=%.2f, p=%.3g\n", ft$estimate, ft$p.value))

# ============ 6. Figure ============
plot_dt <- drug_class[, .N, by = tier]
plot_dt[, tier := factor(tier, levels = c("Therapeutic evidence (repurposing support)",
                                          "Marker/mechanism only", "No CV association"))]
p <- ggplot(plot_dt, aes(x = tier, y = N, fill = tier)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = N), vjust = -0.5, size = 5.5, family = FAM) +
  scale_fill_manual(values = c("Therapeutic evidence (repurposing support)" = "#E41A1C",
                               "Marker/mechanism only" = "#377EB8",
                               "No CV association" = "grey75")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_x_discrete(labels = c("Therapeutic evidence (repurposing support)" = "Therapeutic\nevidence",
                              "Marker/mechanism only" = "Marker/\nmechanism",
                              "No CV association" = "No CV\nassociation")) +
  labs(x = "", y = "Number of drugs") +
  theme_minimal(base_size = 15, base_family = FAM) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 14),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 6, 4, 4))
cairo_pdf(file.path(OUT, "barplot_CTD_cv_evidence.pdf"), width = 5.0, height = 3.0, family = FAM)
print(p); dev.off()

cat("\nDone! Output in", OUT, "\n")
