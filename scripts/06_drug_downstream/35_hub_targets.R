# =============================================================================
# 06 Drug downstream | Shared hub targets of the top candidates
# -----------------------------------------------------------------------------
# Purpose : Rank targets by the number of candidates engaging them.
# Inputs  : candidate drugs; targets
# Outputs : Additional file 2 (S13)
# Paper   : Results 3.6
# Origin  : author's original analysis script (drug_downstream/2/c)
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
OUT <- file.path(RESULTS, "06_drug_downstream", "hub_targets")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

drug_set <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
chembl <- fread(CHEMBL_TARGETS)
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])

# Gene symbol mapping
gene_info <- fread(LINCS_GENE_INFO)
sym <- setNames(gene_info$pr_gene_symbol, as.character(gene_info$pr_gene_id))

# top200 drugs → targets
top200 <- drug_set[1:200]
top200_key <- pi2key[pert_iname %in% top200$pert_iname]
top200_tgt <- unique(merge(top200_key, chembl, by = "inchi_key", allow.cartesian = TRUE)[
  , .(pert_iname, gene_target)])

# 1) Target degree (how many top200 drugs hit it in common)
deg <- top200_tgt[, .(n_drugs = uniqueN(pert_iname)), by = gene_target][order(-n_drugs)]
deg[, symbol := sym[as.character(gene_target)]]
fwrite(deg, file.path(OUT, "hub_target_degree.csv"))
cat("[Hub targets] top200 drugs share", uniqueN(top200_tgt$gene_target), "targets, Top20 hub targets:\n")
print(deg[1:20, .(symbol, gene_target, n_drugs)])

# 2) Distribution of the target count per drug
drug_n <- top200_tgt[, .(n_targets = uniqueN(gene_target)), by = pert_iname][order(-n_targets)]
fwrite(drug_n, file.path(OUT, "drug_target_count.csv"))
cat("\n[Drug target count] median:", median(drug_n$n_targets), " mean:", round(mean(drug_n$n_targets), 1),
    " single-target drugs (≤2):", sum(drug_n$n_targets <= 2), "/", nrow(drug_n),
    " (", round(100*sum(drug_n$n_targets<=2)/nrow(drug_n), 1), "%)\n")

# ============ Figure: Top30 hub targets ============
top30 <- deg[1:30]
top30[, symbol := factor(symbol, levels = rev(symbol))]
p1 <- ggplot(top30, aes(x = symbol, y = n_drugs)) +
  geom_col(fill = "#E41A1C", width = 0.7) +
  coord_flip() +
  labs(title = "Shared hub targets of Top200 candidates",
       x = "", y = "Number of drugs targeting") +
  theme_minimal(base_size = 11, base_family = FAM)
cairo_pdf(file.path(OUT, "barplot_hub_targets.pdf"), width = 8, height = 8, family = FAM)
print(p1); dev.off()

# ============ Figure: histogram of the target count distribution per drug ============
p2 <- ggplot(drug_n, aes(x = n_targets)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "white") +
  scale_x_log10() +
  labs(title = "Target count distribution of Top200 drugs (log10 x-axis)", x = "Targets per drug", y = "Number of drugs") +
  theme_minimal(base_size = 11, base_family = FAM)
cairo_pdf(file.path(OUT, "hist_target_count.pdf"), width = 8, height = 5, family = FAM)
print(p2); dev.off()

cat("\nDone! Output in", OUT, "\n")
