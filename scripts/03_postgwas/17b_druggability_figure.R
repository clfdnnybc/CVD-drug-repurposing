# =============================================================================
# 03 Post-GWAS | Druggability of the disease-gene set (Fig. 3C)
# -----------------------------------------------------------------------------
# Purpose : Two pie panels — (A) druggable vs non-druggable disease genes,
#           (B) genes with no current CV drug target vs known CV drug targets.
# Inputs  : df_combined.rds; ensembl_to_entrez.csv; ChEMBL targets + ATC
# Outputs : results/03_postgwas/druggability/Fig3C_druggability.pdf
# Paper   : Results 3.2 — 2,087 / 9,397 = 22.2% druggable; 94.7% without a
#           known cardiovascular drug target
# Origin  : author's original analysis script (manuscript_assets/make_Fig3C.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
FAM <- FONT_FAMILY
OUT <- file.path(RESULTS, "03_postgwas", "druggability")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Entrez-level gene sets ---------------------------------------------
df <- readRDS(DF_COMBINED); setDT(df)
e2g <- fread(ENS2ENTREZ)
m <- setNames(as.character(e2g$entrezgene_id), e2g$ensembl_gene_id)
df[, entrez := unname(m[sub("[.].*$", "", gene)])]

chembl   <- fread(CHEMBL_TARGETS)
druggable <- unique(as.character(chembl$gene_target))
atc      <- fread(CHEMBL_ATC)
cv_t     <- unique(chembl[inchi_key %in% unique(atc[level1 == "C", inchi_key]), gene_target])

disease_genes    <- unique(df[abs(zscore) > 3 & !is.na(entrez), entrez])
druggable_genes  <- disease_genes[disease_genes %in% druggable]
known            <- sum(druggable_genes %in% as.character(cv_t))

# ---- 2. Panel A: druggable fraction of disease genes ------------------------
A <- data.table(category = c("Druggable", "Non-druggable"),
                n = c(length(druggable_genes), length(disease_genes) - length(druggable_genes)))
A[, pct := 100 * n / sum(n)]

pA <- ggplot(A, aes(x = "", y = n, fill = category)) +
  geom_col(width = 1) + coord_polar("y", start = 0) +
  geom_text(aes(label = sprintf("%s\n%d (%.1f%%)", category, n, pct)),
            position = position_stack(vjust = 0.5), size = 4, family = FAM) +
  scale_fill_manual(values = c("Druggable" = "#E4572E", "Non-druggable" = "grey80")) +
  labs(title = "Disease genes", subtitle = "|Z| > 3") +
  theme_void(base_size = 12, base_family = FAM) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10))

# ---- 3. Panel B: known vs novel among druggable genes -----------------------
B <- data.table(category = c("No current CV indication", "Existing CV drug target"),
                n = c(length(druggable_genes) - known, known))
B[, pct := 100 * n / sum(n)]

pB <- ggplot(B, aes(x = "", y = n, fill = category)) +
  geom_col(width = 1) + coord_polar("y", start = 0) +
  geom_text(aes(label = sprintf("%s\n%d (%.1f%%)", category, n, pct)),
            position = position_stack(vjust = 0.5), size = 4, family = FAM) +
  scale_fill_manual(values = c("No current CV indication" = "#4C78A8",
                               "Existing CV drug target" = "#F58518")) +
  labs(title = "Druggable disease genes", subtitle = sprintf("n = %d", length(druggable_genes))) +
  theme_void(base_size = 12, base_family = FAM) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10))

p <- pA + pB
cairo_pdf(file.path(OUT, "Fig3C_druggability.pdf"), width = 10, height = 5, family = FAM)
print(p); dev.off()

cat("Saved Fig3C_druggability.pdf\n")
cat(sprintf("A: druggable %d/%d (%.1f%%)\n",
            length(druggable_genes), length(disease_genes),
            100 * length(druggable_genes) / length(disease_genes)))
cat(sprintf("B: novel %d/%d (%.1f%%), known %d (%.1f%%)\n",
            length(druggable_genes) - known, length(druggable_genes),
            100 * (length(druggable_genes) - known) / length(druggable_genes),
            known, 100 * known / length(druggable_genes)))
