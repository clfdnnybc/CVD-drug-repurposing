# =============================================================================
# 06 Drug downstream | Do candidate targets enrich disease genes?
# -----------------------------------------------------------------------------
# Purpose : Negative result: 1.05x, P = 0.34.
# Inputs  : candidate targets; TWAS genes
# Outputs : Table S19
# Paper   : Results 3.6 (limitation)
# Origin  : author's original analysis script (drug_downstream/8/a)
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
OUT <- file.path(RESULTS, "06_drug_downstream", "target_disease")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. TWAS disease genes (|z| > 4, high-confidence set, union across tissues) ============
# Note: the main-text disease-gene definition is |Z| > 3 (9,397 genes); this
# supplementary analysis uses the stricter |Z| > 4 set. See docs/known_gaps.md.
message("[1] Reading TWAS disease genes...")
df <- readRDS(DF_COMBINED); setDT(df)
ens2entrez <- fread(ENS2ENTREZ)
entrez_map <- setNames(as.character(ens2entrez$entrezgene_id), ens2entrez$ensembl_gene_id)
df[, entrez := entrez_map[sub("\\..*$", "", gene)]]
disease_genes <- unique(df[abs(zscore) > 4 & !is.na(entrez), entrez])
all_genes <- unique(df[!is.na(entrez), entrez])
rm(df); gc()
cat("   Disease genes (|z|>4):", length(disease_genes), " background genes:", length(all_genes), "\n")

# ============ 2. Candidate drugs → targets ============
drugs <- fread(file.path(file.path(RESULTS, "06_drug_downstream", "target_pathways"), "reversal_drug_set.csv"))
top200 <- drugs[1:200, pert_iname]
chembl <- fread(CHEMBL_TARGETS)
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])

top_key <- pi2key[pert_iname %in% top200]
top_tgt <- unique(chembl[inchi_key %in% top_key$inchi_key, gene_target])
cat("[2] top200 candidate drug targets:", length(top_tgt), "\n")

# Background: targets of all LINCS compounds
all_key <- pi2key
all_tgt <- unique(chembl[inchi_key %in% all_key$inchi_key, gene_target])
cat("    Background (all compounds) targets:", length(all_tgt), "\n")

# ============ 3. Hypergeometric enrichment ============
q <- intersect(as.character(top_tgt), all_genes)
bg <- intersect(as.character(all_tgt), all_genes)
M <- length(bg)                       # number of background targets
K <- length(intersect(bg, disease_genes))  # number of disease genes among background targets
n <- length(q)                        # number of candidate drug targets
x <- length(intersect(q, disease_genes))   # number of disease genes among candidate drug targets

pv <- phyper(x - 1, K, M - K, n, lower.tail = FALSE)
cat(sprintf("\n[3] Hypergeometric enrichment: %d candidate drug targets, of which %d are disease genes (%.1f%%)\n", n, x, 100*x/n))
cat(sprintf("    Background (all drug targets): %d targets, %d disease genes (%.1f%%)\n", M, K, 100*K/M))
cat(sprintf("    Fold enrichment: %.2fx, p = %.3g\n", (x/n)/(K/M), pv))

# Control 2: vs the whole-genome background
M2 <- length(all_genes); K2 <- length(intersect(all_genes, disease_genes))
pv2 <- phyper(x - 1, K2, M2 - K2, n, lower.tail = FALSE)
cat(sprintf("    Background (whole genome): %d genes, %d disease genes (%.1f%%)\n", M2, K2, 100*K2/M2))
cat(sprintf("    Fold enrichment: %.2fx, p = %.3g\n", (x/n)/(K2/M2), pv2))

# ============ 4. Details of overlapping genes ============
overlap_genes <- intersect(q, disease_genes)
overlap_dt <- data.table(entrez = overlap_genes)
gene_info <- fread(LINCS_GENE_INFO)
sym <- setNames(gene_info$pr_gene_symbol, as.character(gene_info$pr_gene_id))
overlap_dt[, symbol := sym[as.character(entrez)]]
overlap_dt[, entrez := as.character(entrez)]
chembl[, gene_target := as.character(gene_target)]
# Which candidate drugs target these genes
drug_of_gene <- chembl[gene_target %in% overlap_genes & inchi_key %in% top_key$inchi_key]
drug_of_gene <- merge(drug_of_gene, pi2key, by = "inchi_key")
overlap_dt <- merge(overlap_dt, drug_of_gene[, .(n_drugs = uniqueN(pert_iname),
                                                 drugs = paste(head(unique(pert_iname), 5), collapse=", ")),
                                             by = .(gene_target)],
                    by.x = "entrez", by.y = "gene_target", all.x = TRUE)
setorder(overlap_dt, -n_drugs)
fwrite(overlap_dt, file.path(OUT, "overlap_genes_drug_targets.csv"))
cat("\n=== Candidate drug targets ∩ disease genes Top15 (targeted by the most candidate drugs) ===\n")
print(head(overlap_dt[!is.na(n_drugs), .(symbol, n_drugs, drugs)], 15))

# ============ 5. Figure ============
plot_dt <- data.table(
  group = c("Top200 candidates\n(targets)", "All LINCS compounds\n(targets)", "All genes\n(genome)"),
  pct = c(100*x/n, 100*K/M, 100*K2/M2)
)
p <- ggplot(plot_dt, aes(x = group, y = pct, fill = group)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.5, size = 4.5, family = FAM) +
  scale_fill_manual(values = c("#E41A1C", "grey70", "grey85")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Candidate drug targets are enriched for TWAS disease genes",
       subtitle = sprintf("vs. all drug targets: %.2fx (p=%.2g);  vs. genome: %.2fx (p=%.2g)",
                          (x/n)/(K/M), pv, (x/n)/(K2/M2), pv2),
       x = "", y = "% of targets that are disease genes (|Z|>3)") +
  theme_minimal(base_size = 11, base_family = FAM) + theme(legend.position = "none")
cairo_pdf(file.path(OUT, "barplot_target_disease_gene_enrichment.pdf"), width = 8, height = 5, family = FAM)
print(p); dev.off()

# Save statistics
fwrite(data.table(metric = c("n_candidate_targets","n_candidate_targets_in_disease",
                             "pct_candidate","n_bg_targets","n_bg_targets_in_disease",
                             "pct_bg","enrichment_fold","pvalue"),
                  value = c(n, x, 100*x/n, M, K, 100*K/M, (x/n)/(K/M), pv)),
       file.path(OUT, "enrichment_stats.csv"))

cat("\nDone! Output in", OUT, "\n")
