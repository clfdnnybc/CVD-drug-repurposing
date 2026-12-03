# =============================================================================
# 03 Post-GWAS | KEGG dot plots at trait and tissue level
# -----------------------------------------------------------------------------
# Purpose : Render the enrichment results.
# Inputs  : enrichment tables
# Outputs : Fig. 3B; Additional file 2 (S4, S5)
# Paper   : Results 3.2
# Origin  : author's original analysis script (twas_downstream/4_pathway_enrichment/regen_dotplots.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2); library(grid)})
FAM <- FONT_FAMILY   # Helvetica-compatible; English labels look crisper
OUT <- file.path(RESULTS, "03_postgwas", "pathway_enrichment")

make_dotplot <- function(infile, outfile, group_col, title, topn = 12, max_path = 22,
                         w = 12, h = 7, base_sz = 10, ax_sz = 8, leg_sz = 10,
                         tight = FALSE) {
  d <- fread(infile)
  setnames(d, group_col, "grp")
  d <- d[order(padj)]
  # Take the top N pathways per group (by padj, without filtering on significance, so the plot has content)
  d <- d[, head(.SD, topn), by = grp]
  top_paths <- d[, .(min_padj = min(padj)), by = pathway][order(min_padj)][1:max_path, pathway]
  d <- d[pathway %in% top_paths]
  d[, pathway := factor(pathway, levels = rev(sort(unique(pathway))))]
  d[, grp := factor(grp, levels = sort(unique(grp)))]
  p <- ggplot(d, aes(x = grp, y = pathway, size = x_hit, color = padj)) +
    geom_point() +
    scale_color_gradient(low = "firebrick", high = "steelblue", trans = "log10") +
    labs(title = title, x = "", y = "", size = "Gene count", color = "padj") +
    theme_minimal(base_size = base_sz, base_family = FAM) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = ax_sz),
          axis.text.y = element_text(size = ax_sz))
  if (tight) p <- p + theme(legend.text = element_text(size = leg_sz),
                            legend.title = element_text(size = leg_sz),
                            legend.key.size = unit(0.45, "cm"),
                            legend.box.spacing = unit(8, "pt"),
                            plot.margin = margin(3, 6, 3, 3))
  cairo_pdf(file.path(OUT, outfile), width = w, height = h, family = FAM)
  print(p); dev.off()
  cat("  OK:", outfile, "\n")
}

# Fig. 3B: remove the in-panel title, enlarge fonts, tighten the layout (all other styling unchanged)
make_dotplot(file.path(OUT, "KEGG_trait.csv"),
             "dotplot_trait_pathways.pdf", "trait",
             title = NULL, tight = TRUE,
             w = 10.2, h = 5.5, base_sz = 12, ax_sz = 11, leg_sz = 10.5)

make_dotplot(file.path(OUT, "KEGG_tissue.csv"),
             "dotplot_tissue_pathways.pdf", "tissue",
             "KEGG pathway enrichment per cardiovascular tissue (top pathways by padj)")
make_dotplot(file.path(OUT, "KEGG_tissue_49.csv"),
             "dotplot_tissue_49.pdf", "tissue",
             "KEGG pathway enrichment per tissue, all 49 (top pathways by padj)")
cat("Done\n")
