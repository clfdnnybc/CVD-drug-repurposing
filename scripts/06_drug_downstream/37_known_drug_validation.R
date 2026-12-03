# =============================================================================
# 06 Drug downstream | Position of established cardiovascular drugs
# -----------------------------------------------------------------------------
# Purpose : Positive-control ranking of 38 known drugs.
# Inputs  : reversal ranking; ATC
# Outputs : Fig. 5C; Table S12
# Paper   : Results 3.5; Fig. 5C
# Origin  : author's original analysis script (drug_downstream/4)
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
FAM <- FONT_FAMILY   # same source as Helvetica, crisper for English labels
OUT <- file.path(RESULTS, "06_drug_downstream", "known_drug_validation")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

drug_set <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
N <- nrow(drug_set)

# List of known cardiovascular drugs (in 8 classes)
known <- data.table(
  drug = c("simvastatin","atorvastatin","lovastatin","pravastatin","rosuvastatin","fluvastatin","pitavastatin",
           "ramipril","enalapril","lisinopril","captopril","perindopril",
           "losartan","valsartan","irbesartan","telmisartan","candesartan","olmesartan",
           "metoprolol","carvedilol","bisoprolol","propranolol","atenolol","nebivolol",
           "amlodipine","nifedipine","diltiazem","verapamil",
           "amiodarone","digoxin","flecainide","sotalol",
           "furosemide","hydrochlorothiazide","spironolactone",
           "warfarin","clopidogrel","apixaban","rivaroxaban",
           "fenofibrate","ezetimibe"),
  class = c(rep("Statin",7), rep("ACEI",5), rep("ARB",6), rep("Beta-blocker",6), rep("CCB",4),
            rep("Antiarrhythmic",4), rep("Diuretic",3), rep("Anticoagulant",4), rep("Other lipid-lowering",2))
)

norm <- function(x) gsub("[ -]+", "-", tolower(trimws(x)))
drug_set[, dn := norm(pert_iname)]
drug_set[, rank_pos := frank(-n_top100, ties.method = "average")]  # compute the rank on the full set
known[, dn := norm(drug)]
m <- merge(known, drug_set[, .(pert_iname, dn, n_top100, n_tissues, n_traits, avg_rank, rank_pos)],
           by = "dn", all.x = TRUE)
m[, pct := 100 * rank_pos / N]

found <- m[!is.na(n_top100)]
missed <- m[is.na(n_top100)]
cat(sprintf("Known cardiovascular drugs: matched %d/%d (not in any top100: %d)\n",
            nrow(found), nrow(m), nrow(missed)))
if (nrow(missed) > 0) cat("  Not matched:", paste(missed$drug, collapse = ", "), "\n\n")

found <- found[order(pct)]
fwrite(found, file.path(OUT, "known_cv_drug_ranking.csv"))

cat("Position of known cardiovascular drugs in the reversal ranking (percentile; smaller = higher rank):\n")
print(found[, .(drug, class, n_top100, n_tissues, avg_rank = round(avg_rank, 1),
                pct = round(pct, 1))])

# ============ Figure: percentile bar plot ============
found[, drug := factor(drug, levels = rev(found$drug))]
p <- ggplot(found, aes(x = drug, y = pct, fill = class)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_y_reverse(limits = c(100, 0)) +
  scale_fill_manual(values = hcl(h = seq(15, 375, length = 10)[1:9], c = 45, l = 62)) +
  labs(x = "", y = "Rank percentile (%)", fill = "Drug class") +
  theme_minimal(base_size = 12, base_family = FAM) +
  theme(legend.position = c(0.26, 0.87),      # top-left is empty space (these drugs have percentiles near 0), so put the legend there
        legend.background = element_rect(fill = "white", color = NA),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10),
        legend.key.size = unit(0.4, "cm"),
        legend.spacing.y = unit(1, "pt"),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 11),
        axis.title.x = element_text(size = 11),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 4, 4, 4))
cairo_pdf(file.path(OUT, "known_cv_drug_ranking.pdf"), width = 4.9, height = 6.4, family = FAM)
print(p); dev.off()

cat("\nDone! Output in", OUT, "\n")
