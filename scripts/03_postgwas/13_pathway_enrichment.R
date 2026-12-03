# =============================================================================
# 03 Post-GWAS | KEGG / GO / Hallmark enrichment of disease genes
# -----------------------------------------------------------------------------
# Purpose : Hypergeometric enrichment with BH correction.
# Inputs  : df_significant.rds; KEGG, GO, MSigDB gene sets
# Outputs : enrichment tables (Table S5a/b)
# Paper   : Results 3.2; Fig. 3B
# Origin  : author's original analysis script (twas_downstream/4_pathway_enrichment/run_GO_Hallmark.R)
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
suppressMessages({library(org.Hs.eg.db); library(GO.db); library(AnnotationDbi)})
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "03_postgwas", "pathway_enrichment")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============ 1. TWAS significant genes (|z|>3, global union) ============
df <- readRDS(DF_COMBINED); setDT(df)
ens2entrez <- fread(ENS2ENTREZ)
entrez_map <- setNames(as.character(ens2entrez$entrezgene_id), ens2entrez$ensembl_gene_id)
df[, entrez := entrez_map[sub("\\..*$", "", gene)]]
df_sig <- unique(df[abs(zscore) > 3 & !is.na(entrez), .(entrez, gene_name)])
rm(df); gc()
query_e <- unique(df_sig$entrez); query_s <- unique(df_sig$gene_name)
cat("[1] significant genes (|z|>3):", length(query_e), "\n")

# ============ 2. GO BP enrichment ============
go2eg <- as.list(org.Hs.egGO2ALLEGS)
go_ids <- names(go2eg)
go_info <- AnnotationDbi::select(GO.db, keys = go_ids, columns = c("TERM", "ONTOLOGY"),
                                 keytype = "GOID")
go_info <- as.data.table(go_info)[ONTOLOGY == "BP"]
bp_go2eg <- go2eg[go_info$GOID]
bg_go <- unique(unlist(bp_go2eg, use.names = FALSE))
k_go <- sapply(bp_go2eg, function(x) length(unique(x)))
q_go <- intersect(query_e, bg_go); m_go <- length(q_go)
x_go <- sapply(bp_go2eg, function(pg) length(intersect(q_go, pg)))
keep_go <- x_go > 0
pv_go <- phyper(x_go[keep_go] - 1, k_go[keep_go], length(bg_go) - k_go[keep_go], m_go, lower.tail = FALSE)
res_go <- data.table(GOID = names(bp_go2eg)[keep_go], x_hit = x_go[keep_go], m = m_go,
                     k = k_go[keep_go], pvalue = pv_go)
res_go[, padj := p.adjust(pvalue, method = "BH")]
res_go <- merge(res_go, go_info[, .(GOID, TERM)], by = "GOID")[order(padj)]
fwrite(res_go, file.path(OUT, "GO_BP_enrichment.csv"))
cat("[GO BP] significant:", sum(res_go$padj < 0.05), "terms, Top15:\n")
print(res_go[padj < 0.05][1:min(15, .N), .(TERM, x_hit, m, padj = signif(padj, 2))])

# ============ 3. Hallmark enrichment ============
gmt <- readLines(HALLMARK_GMT)
hall <- lapply(gmt, function(line) {
  f <- strsplit(line, "\t")[[1]]
  list(name = gsub("HALLMARK_", "", f[1]), genes = f[-c(1, 2)])
})
names(hall) <- sapply(hall, function(h) h$name)
bg_h <- unique(unlist(lapply(hall, function(h) h$genes)))
k_h <- sapply(hall, function(h) length(h$genes))
q_h <- intersect(query_s, bg_h); m_h <- length(q_h)
x_h <- sapply(hall, function(h) length(intersect(q_h, h$genes)))
keep_h <- x_h > 0
pv_h <- phyper(x_h[keep_h] - 1, k_h[keep_h], length(bg_h) - k_h[keep_h], m_h, lower.tail = FALSE)
res_h <- data.table(hallmark = names(hall)[keep_h], x_hit = x_h[keep_h], m = m_h,
                    k = k_h[keep_h], pvalue = pv_h)
res_h[, padj := p.adjust(pvalue, method = "BH")][order(padj)]
fwrite(res_h, file.path(OUT, "Hallmark_enrichment.csv"))
cat("\n[Hallmark] significant:", sum(res_h$padj < 0.05), "terms (out of 50):\n")
print(res_h[padj < 0.05][, .(hallmark, x_hit, m, padj = signif(padj, 2))])

# ============ 4. Figures ============
sig_h <- res_h[padj < 0.05][1:min(20, .N)]
if (nrow(sig_h) > 0) {
  sig_h[, hallmark := factor(hallmark, levels = rev(hallmark))]
  p <- ggplot(sig_h, aes(x = x_hit / m, y = hallmark, size = x_hit, color = padj)) +
    geom_point() +
    scale_color_gradient(low = "firebrick", high = "steelblue") +
    labs(title = "Hallmark enrichment of TWAS disease genes", x = "Gene Ratio", y = "",
         size = "Hit count", color = "padj") +
    theme_minimal(base_size = 11, base_family = FAM) +
    theme(axis.text.y = element_text(size = 9))
  cairo_pdf(file.path(OUT, "dotplot_Hallmark.pdf"), width = 9, height = 6.5, family = FAM)
  print(p); dev.off()
}

sig_go <- res_go[padj < 0.05][1:min(15, .N)]
if (nrow(sig_go) > 0) {
  sig_go[, TERM := factor(TERM, levels = rev(TERM))]
  p2 <- ggplot(sig_go, aes(x = x_hit / m, y = TERM, size = x_hit, color = padj)) +
    geom_point() +
    scale_color_gradient(low = "firebrick", high = "steelblue") +
    labs(title = "GO BP enrichment of TWAS disease genes", x = "Gene Ratio", y = "",
         size = "Hit count", color = "padj") +
    theme_minimal(base_size = 11, base_family = FAM) +
    theme(axis.text.y = element_text(size = 8))
  cairo_pdf(file.path(OUT, "dotplot_GO_BP.pdf"), width = 9, height = 6, family = FAM)
  print(p2); dev.off()
}

cat("\nDone! Output in", OUT, "\n")
