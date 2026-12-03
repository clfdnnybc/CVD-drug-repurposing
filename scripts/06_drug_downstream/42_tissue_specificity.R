# =============================================================================
# 06 Drug downstream | Tissue specificity of candidate drugs
# -----------------------------------------------------------------------------
# Purpose : Negative result: no tissue-restricted candidate.
# Inputs  : reversal ranking
# Outputs : Additional file 2 (S24)
# Paper   : Results 3.6
# Origin  : author's original analysis script (drug_downstream/8/b)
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
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "06_drug_downstream", "tissue_specificity")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ Read the reversal ranking (49 tissues × 38 traits top100) ============
files <- list.files(file.path(RESULTS, "05_drug_reversal", "top100_per_tissue"),
                    pattern = "_top100[.]csv$", full.names = TRUE)
top100 <- rbindlist(lapply(files, function(f) {
  dt <- fread(f); dt[, tissue := gsub("_top100[.]csv$", "", basename(f))]; dt
}), use.names = TRUE, fill = TRUE)
sig_info <- fread(LINCS_SIG_MAP,
                  select = c("sig_id", "pert_iname", "pert_type"))
top100 <- merge(top100, sig_info, by.x = "drug", by.y = "sig_id", all.x = TRUE)
cp <- top100[pert_type == "trt_cp"]
cat("[1] top100 records:", nrow(cp), "\n")

drugs <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
top200 <- drugs[1:200, pert_iname]

# ============ Ranking performance of each candidate drug across the 12 CV tissues ============
cv12 <- fread(CV_TISSUES)$tissue
sub <- cp[pert_iname %in% top200 & tissue %in% cv12]
# Per drug × tissue: count of top100 entries (>0 means it ranks high in that tissue)
dt <- sub[, .(n_entry = .N), by = .(drug = pert_iname, tissue)]
dt_wide <- dcast(dt, drug ~ tissue, value.var = "n_entry", fill = 0)
for (t in cv12) if (!(t %in% names(dt_wide))) dt_wide[, (t) := 0]
mat <- as.matrix(dt_wide[, -1]); rownames(mat) <- dt_wide$drug

# Tissue specificity: in how many CV tissues it enters the top100 (few = tissue-specific) + the max tissue
n_cv_tissue <- rowSums(mat > 0)
max_tissue <- colnames(mat)[max.col(mat, ties.method = "first")]
max_entry <- apply(mat, 1, max)
spec <- data.table(drug = rownames(mat), n_cv_tissue = n_cv_tissue,
                   max_tissue = max_tissue, max_entry = max_entry)
spec <- merge(spec, drugs[, .(pert_iname, n_top100)], by.x = "drug", by.y = "pert_iname")
setorder(spec, n_cv_tissue, -max_entry)

fwrite(spec, file.path(OUT, "candidate_tissue_specificity.csv"))
cat("\n[2] Distribution of candidate drugs across CV tissues:\n")
print(table(spec$n_cv_tissue))
cat("\n=== Tissue-specific candidate drugs (enter the top100 in only 1-2 CV tissues) ===\n")
print(head(spec[n_cv_tissue <= 2, .(drug, n_cv_tissue, max_tissue, max_entry, n_top100)], 15))

# ============ Figure: heatmap of candidate drugs × CV tissues ranking ============
# Take the 25 most tissue-specific drugs
top_spec <- head(spec[drug %in% rownames(mat)], 25)$drug
hm <- melt(as.data.table(mat[top_spec, , drop = FALSE], keep.rownames = "drug"),
           id.vars = "drug", variable.name = "tissue", value.name = "n_entry")
hm[, drug := factor(drug, levels = rev(top_spec))]
hm[, tissue := factor(tissue, levels = cv12)]
p <- ggplot(hm, aes(x = tissue, y = drug, fill = n_entry)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "white", high = "darkred", name = "Top100 entries") +
  labs(title = "Tissue distribution of candidate drugs in the reversal ranking",
       subtitle = "Number of top-100 entries per cardiovascular tissue (top 25 tissue-specific candidates)",
       x = "", y = "Drug") +
  theme_minimal(base_size = 9, base_family = FAM) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 6))
cairo_pdf(file.path(OUT, "heatmap_drug_tissue_distribution.pdf"), width = 10, height = 8, family = FAM)
print(p); dev.off()

cat("\nDone! Output in", OUT, "\n")
