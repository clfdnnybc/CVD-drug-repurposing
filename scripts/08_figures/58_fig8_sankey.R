# =============================================================================
# 08 Figures | Fig. 8 - trait-pathway-gene-tissue-drug Sankey
# -----------------------------------------------------------------------------
# Purpose : 
# Inputs  : sankey layer tables
# Outputs : Fig. 8
# Paper   : Fig. 8
# Origin  : author's original analysis script (new_analyses/sankey/make_sankey_main.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Build the five edge tables for the main-text Sankey.
#   disease -> pathway -> gene -> tissue -> drug
suppressMessages({
  library(data.table); library(qvalue)
  library(AnnotationDbi); library(org.Hs.eg.db)
})

OUT  <- file.path(RESULTS, "08_figures", "sankey")
TOP  <- file.path(RESULTS, "05_drug_reversal", "top100_per_tissue")
NEW  <- file.path(RESULTS, "07_validation", "new_analyses")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

TISSUES <- c("Liver","Artery_Aorta","Artery_Coronary","Artery_Tibial","Heart_Left_Ventricle")
CAND <- c("sirolimus","tretinoin","vorinostat","curcumin","lovastatin","genistein",
          "estradiol","wortmannin","troglitazone","daunorubicin","sulforaphane")

## ---------- tissue -> drug ----------
map <- fread(LINCS_SIG_MAP, select = c(1,3),
             col.names = c("sig","drug"))
map <- unique(map[!is.na(drug) & drug != ""])

td <- rbindlist(lapply(TISSUES, function(tis) {
  d <- fread(file.path(TOP, paste0(tis, "_top100.csv")))
  d <- merge(d, map, by.x = "drug", by.y = "sig", all.x = FALSE)
  d[drug.y %in% CAND, .(n = .N), by = .(drug = drug.y)][, tissue := tis]
}))
td[, drug := factor(drug, levels = CAND)][!is.na(drug)]
cat("== tissue-drug ==\n"); print(dcast(td, drug ~ tissue, value.var = "n", fill = 0))

## ---------- TWAS genes ----------
df <- readRDS(DF_COMBINED); setDT(df)
df[, qval := qvalue(pvalue, fdr.level = 0.05)$qvalues]

cls <- fread(GWAS_MANIFEST)
grp <- function(x) {
  x <- tolower(x)
  ifelse(grepl("^chd", x), "CHD",
  ifelse(grepl("hypertensive", x), "Hypertensive",
  ifelse(grepl("atherosclerotic", x), "Atherosclerotic",
  ifelse(x == "ischemic", "Ischemic",
  ifelse(grepl("ihd", x), "IHD", NA)))))
}
cls[, group := grp(simplified_type)]
gm <- setNames(cls$group, cls$GWAS); gm <- gm[!is.na(gm)]
df[, group := gm[trait]]

sig <- unique(df[qval < 0.05 & !is.na(group) & tissue %in% TISSUES,
                 .(gene = gene_name, group, tissue)])
cat("\nTWAS significant rows:", nrow(sig), " genes:", uniqueN(sig$gene), "\n")

## ---------- KEGG ----------
kg  <- fread(file.path(NEW, "kegg_gene_pathway.txt"), header = FALSE,
             col.names = c("pathway","gene"))
kpn <- fread(file.path(NEW, "kegg_pathway_names.txt"), header = FALSE,
             col.names = c("pathway","name"))
kg[, pathway := sub("^path:", "", pathway)]
kg[, entrez  := sub("^hsa:", "", gene)]
sym <- suppressMessages(mapIds(org.Hs.eg.db, unique(kg$entrez), "SYMBOL",
                               "ENTREZID", multiVals = "first"))
kg[, symbol := unname(sym[entrez])]
kg <- unique(kg[!is.na(symbol), .(pathway, symbol)])
kg <- merge(kg, kpn, by = "pathway", all.x = TRUE)
kg[, pname := sub(" - Homo sapiens.*$", "", name)]
kg[, pname := gsub("_", " ", pname)]
fwrite(kg, file.path(OUT, "kegg_symbol_sets.csv"))

## ---------- pathway selection (hypergeometric, best group) ----------
UNIVERSE <- intersect(unique(df[!is.na(gene_name), gene_name]), unique(kg$symbol))
sigG <- unique(sig[, .(gene, group)])
pu <- unique(kg[, .(pathway, pname, symbol)])[, .(Np = .N), by = .(pathway, pname)]
pu[, Np := pmin(Np, length(UNIVERSE))]

hit <- unique(merge(sigG, kg[, .(pathway, gene = symbol)], by = "gene"))
kdt <- hit[, .(k = .N), by = .(group, pathway)]

base <- data.table(expand.grid(group = unique(sigG$group),
                               pathway = pu$pathway, stringsAsFactors = FALSE))
base <- merge(base, pu, by = "pathway")
base <- merge(base, sigG[, .(Ng = .N), by = group], by = "group")
base <- merge(base, kdt, by = c("group","pathway"), all.x = TRUE)
base[is.na(k), k := 0]
base[, p := phyper(k - 1, Np, length(UNIVERSE) - Np, Ng, lower.tail = FALSE)]
best <- base[, .(p_min = min(p), k_any = sum(k), Np = Np[1]),
             by = .(pathway, pname)][order(p_min)]
best <- best[k_any >= 3 & Np >= 10]
top_path <- head(best, 10)
cat("\n== top pathways (by enrichment) ==\n"); print(top_path)

kg  <- kg[pathway %in% top_path$pathway & symbol %in% sig$gene]
p2g <- unique(kg[, .(pathway, gene = symbol)])

## ---------- gene selection ----------
PRIOR <- c("CELSR2","PSRC1","PHACTR1","ABO","IL6R","MRAS","ATP2B1","NBEAL1",
           "LPA","APOB","PCSK9","CDKN2B")
gr  <- merge(p2g, sig[, .(gene, tissue)], by = "gene", allow.cartesian = TRUE)
gr  <- gr[, .(n_tissue = uniqueN(tissue)), by = gene][order(-n_tissue)]
KEEP <- union(intersect(PRIOR, p2g$gene), head(gr$gene, 12))
cat("\nkept genes:", paste(KEEP, collapse = ", "), "\n")

p2g <- p2g[gene %in% KEEP]
d2p <- unique(merge(p2g, sig[gene %in% KEEP, .(gene, group)], by = "gene",
                    allow.cartesian = TRUE)[, .(group, pathway)])
g2t <- unique(sig[gene %in% KEEP, .(gene, tissue)])

fwrite(d2p, file.path(OUT, "edges_disease_pathway.csv"))
fwrite(p2g, file.path(OUT, "edges_pathway_gene.csv"))
fwrite(g2t, file.path(OUT, "edges_gene_tissue.csv"))
fwrite(td,  file.path(OUT, "edges_tissue_drug.csv"))
cat("\nedge counts:", nrow(d2p), nrow(p2g), nrow(g2t), nrow(td), "\n")
