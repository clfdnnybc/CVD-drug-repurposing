# =============================================================================
# 03 Post-GWAS | Druggable fraction of disease genes
# -----------------------------------------------------------------------------
# Purpose : Intersect disease genes with ChEMBL targets (pChEMBL >= 6).
# Inputs  : df_significant.rds; ChEMBL targets
# Outputs : 2,087 / 9,397 = 22.2%; 110 known CV targets -> 94.7% novel
# Paper   : Results 3.2; Fig. 3C
# Origin  : author's original analysis script (twas_downstream/7_druggability/run.R)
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
OUT <- file.path(RESULTS, "03_postgwas", "druggability")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. TWAS significant genes (|z|>3, union across tissues) ============
df <- readRDS(DF_COMBINED); setDT(df)
ens2entrez <- fread(ENS2ENTREZ)
entrez_map <- setNames(as.character(ens2entrez$entrezgene_id), ens2entrez$ensembl_gene_id)
df[, entrez := entrez_map[sub("\\..*$", "", gene)]]

df_sig <- unique(df[abs(zscore) > 3 & !is.na(entrez), .(trait, entrez, gene_name)])
rm(df); gc()
cat("[1] significant gene (|z|>3) records:", nrow(df_sig), " unique genes:", uniqueN(df_sig$entrez), "\n")

# ============ 2. Druggable gene set (targets with active compounds in ChEMBL) ============
chembl <- fread(CHEMBL_TARGETS)
druggable <- unique(as.character(chembl$gene_target))
cat("[2] ChEMBL druggable targets (entrez):", length(druggable), "\n")

# ============ 3. Overlap ============
df_sig[, is_druggable := entrez %in% druggable]

# Per-trait statistics
trait_sum <- df_sig[, .(n_disease_genes = uniqueN(entrez),
                        n_druggable = uniqueN(entrez[is_druggable == TRUE])), by = trait]
trait_sum[, frac := round(100 * n_druggable / n_disease_genes, 1)]
trait_sum <- trait_sum[order(-n_druggable)]
fwrite(trait_sum, file.path(OUT, "druggable_per_trait.csv"))

cat("\n=== Druggable fraction of disease genes per trait (sorted by druggable count) ===\n")
print(trait_sum[, .(trait, n_disease_genes, n_druggable, frac)])

# ============ 4. Summary statistics ============
total_disease <- uniqueN(df_sig$entrez)
total_druggable_overlap <- uniqueN(df_sig$entrez[df_sig$is_druggable])
cat(sprintf("\n[summary] union of all 38 traits: %d disease genes, of which %d are druggable (%.1f%%)\n",
            total_disease, total_druggable_overlap,
            100 * total_druggable_overlap / total_disease))

# Druggable disease gene list (number of traits in which each appears)
druggable_genes <- df_sig[is_druggable == TRUE, .(n_traits = uniqueN(trait)), by = .(gene_name, entrez)][order(-n_traits)]
fwrite(druggable_genes, file.path(OUT, "druggable_disease_genes.csv"))
cat("total druggable disease genes:", nrow(druggable_genes), "; most frequent across traits:\n")
print(druggable_genes[1:20])

# ============ 5. Figures ============
p1 <- ggplot(trait_sum, aes(x = reorder(trait, n_druggable), y = n_druggable)) +
  geom_col(fill = "#E41A1C", width = 0.7) +
  coord_flip() +
  labs(title = "Druggable disease genes per trait (|z|>3, intersect ChEMBL targets)",
       x = "Trait", y = "Number of druggable disease genes") +
  theme_minimal(base_size = 10, base_family = FAM)
cairo_pdf(file.path(OUT, "barplot_druggable_per_trait.pdf"), width = 8, height = 9, family = FAM)
print(p1); dev.off()

# Summary pie chart: disease genes, druggable vs non-druggable
sum_dt <- data.table(category = c("Druggable", "Non-druggable"),
                     n = c(total_druggable_overlap, total_disease - total_druggable_overlap))
p2 <- ggplot(sum_dt, aes(x = "", y = n, fill = category)) +
  geom_col(width = 1) + coord_polar("y") +
  geom_text(aes(label = paste0(category, "\n", n, " (", round(100*n/sum(n),1), "%)")),
            position = position_stack(vjust = 0.5), size = 4.5, family = FAM) +
  scale_fill_manual(values = c("Druggable" = "#E41A1C", "Non-druggable" = "grey85")) +
  labs(title = "Druggable proportion of TWAS disease genes (|z|>3, 38 traits)") +
  theme_void(base_size = 12, base_family = FAM) + theme(legend.position = "none")
cairo_pdf(file.path(OUT, "pie_druggable_proportion.pdf"), width = 6, height = 6, family = FAM)
print(p2); dev.off()

cat("\nDone! Output in", OUT, "\n")
