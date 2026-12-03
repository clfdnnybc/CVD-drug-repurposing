# =============================================================================
# 06 Drug downstream | KEGG enrichment of candidate drug targets
# -----------------------------------------------------------------------------
# Purpose : Target-pathway annotation of the top candidates.
# Inputs  : candidate drugs; target map; KEGG
# Outputs : Fig. 6C; Table S11
# Paper   : Results 3.6; Fig. 6C
# Origin  : author's original analysis script (drug_downstream/2/a)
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
OUT <- file.path(RESULTS, "06_drug_downstream", "target_pathways")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. Read the Pearson+Spearman ranking top100 (original definition) ============
files <- list.files(file.path(RESULTS, "05_drug_reversal", "top100_per_tissue"),
                    pattern = "_top100[.]csv$", full.names = TRUE)
top100 <- rbindlist(lapply(files, function(f) {
  dt <- fread(f)
  dt[, tissue := gsub("_top100[.]csv$", "", basename(f))]
  dt
}), use.names = TRUE, fill = TRUE)
cat("[1] top100 records:", nrow(top100), " Tissues:", uniqueN(top100$tissue),
    " Traits:", uniqueN(top100$trait), "\n")

# ============ 2. sig_id → drug name + type, keep only compounds (trt_cp) ============
sig_info <- fread(LINCS_SIG_MAP,
                  select = c("sig_id", "pert_iname", "pert_type"))
top100 <- merge(top100, sig_info, by.x = "drug", by.y = "sig_id", all.x = TRUE)
top100_cp <- top100[pert_type == "trt_cp"]
cat("[2] Compound (trt_cp) records:", nrow(top100_cp),
    " unique drugs:", uniqueN(top100_cp$pert_iname), "\n")

# ============ 3. Aggregate the drug set (by top100 appearance count) ============
drug_set <- top100_cp[, .(n_top100 = .N,
                          n_tissues = uniqueN(tissue),
                          n_traits = uniqueN(trait),
                          avg_rank = mean(avg_rank)), by = pert_iname][order(-n_top100)]
fwrite(drug_set, file.path(OUT, "reversal_drug_set.csv"))
cat("[3] Drug set has", nrow(drug_set), "drugs, Top10:\n")
print(drug_set[1:10, .(pert_iname, n_top100, n_tissues, n_traits, avg_rank = round(avg_rank, 1))])

# ============ 4. Target mapping: pert_iname → inchi_key → gene_target(entrez) ============
pert <- fread(LINCS_PERT_INFO)
pert <- pert[pert_type == "trt_cp" & inchi_key != "-666" & !is.na(inchi_key)]
pi2key <- unique(pert[, .(pert_iname, inchi_key)])
chembl <- fread(CHEMBL_TARGETS)

top_drugs <- drug_set[1:200, pert_iname]
top_key <- pi2key[pert_iname %in% top_drugs]
top_t <- unique(chembl[inchi_key %in% top_key$inchi_key, gene_target])
cat("[4] top200 drugs → matched inchi_key:", uniqueN(top_key$inchi_key),
    " → targets (entrez):", length(top_t), "\n")

# ============ 5. KEGG annotation ============
lk <- fread(KEGG_LINK, header = FALSE)
lk[, PATH := sub("path:hsa", "", V1)][, ENTREZID := sub("hsa:", "", V2)]
kn <- fread(KEGG_NAMES)
kn[, PATH := sub("^hsa", "", V1)][, pathway := gsub(" - Homo.*$", "", V2)]
path_list <- split(lk$ENTREZID, lk$PATH)
path_list <- path_list[names(path_list) %in% kn$PATH]
k_genes <- sapply(path_list, function(x) length(unique(x)))
bg <- unique(lk$ENTREZID); N <- length(bg)
cat("[5] KEGG pathways:", length(path_list), " background genes:", N, "\n")

# ============ 6. Hypergeometric enrichment (ORA) ============
q <- intersect(as.character(top_t), bg)
m <- length(q)
x <- sapply(path_list, function(pg) length(intersect(q, pg)))
keep <- x > 0
pv <- phyper(x[keep] - 1, k_genes[keep], N - k_genes[keep], m, lower.tail = FALSE)
res <- data.table(PATH = names(path_list)[keep], x_hit = x[keep], m = m,
                  k_genes = k_genes[keep], gene_ratio = x[keep] / m, pvalue = pv)
res[, padj := p.adjust(pvalue, method = "BH")]
res <- merge(res, kn[, .(PATH, pathway)], by = "PATH")[order(padj)]
fwrite(res, file.path(OUT, "target_pathway_enrichment.csv"))
cat("[6] Significant pathways (padj<0.05):", sum(res$padj < 0.05), "pathways, Top15:\n")
print(res[padj < 0.05][1:min(15, .N), .(pathway, x_hit, m, gene_ratio = round(gene_ratio, 3),
                                          padj = signif(padj, 2))])

# ============ 7. Figures ============
sig15 <- res[padj < 0.05][1:min(15, .N)]
sig15[, pathway := factor(pathway, levels = rev(pathway))]

p_dot <- ggplot(sig15, aes(x = gene_ratio, y = pathway, size = x_hit, color = padj)) +
  geom_point() +
  scale_color_gradient(low = "firebrick", high = "steelblue",
                       labels = function(x) formatC(x, format = "e", digits = 1)) +
  labs(x = "Gene Ratio", y = "", size = "Hit count", color = "padj") +
  theme_minimal(base_size = 13, base_family = FAM) +
  theme(axis.text.y = element_text(size = 11),
        axis.text.x = element_text(size = 11),
        axis.title.x = element_text(size = 12),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 11),
        panel.grid.minor = element_blank(),
        plot.margin = margin(4, 4, 4, 4))
cairo_pdf(file.path(OUT, "dotplot_target_pathway.pdf"), width = 8.5, height = 5.6, family = FAM)
print(p_dot); dev.off()

sig20 <- res[padj < 0.05][1:min(20, .N)]
sig20[, pathway := factor(pathway, levels = pathway[order(-x_hit)])]
p_bar <- ggplot(sig20, aes(x = pathway, y = x_hit, fill = -log10(padj))) +
  geom_col() +
  scale_fill_gradient(low = "steelblue", high = "firebrick") +
  labs(title = "Pathway enrichment of top drug targets (hit count)", x = "", y = "Number of target hits", fill = "-log10(padj)") +
  theme_minimal(base_size = 11, base_family = FAM) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
cairo_pdf(file.path(OUT, "barplot_target_pathway.pdf"), width = 11, height = 6, family = FAM)
print(p_bar); dev.off()

cat("\nDone! Output in", OUT, "\n")
