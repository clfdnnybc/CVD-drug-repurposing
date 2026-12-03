# =============================================================================
# 04 Genetic validation | Colocalisation of eQTL and CVD GWAS signals
# -----------------------------------------------------------------------------
# Purpose : coloc.abf with PP.H0-H4; liver and artery scopes.
# Inputs  : GTEx eQTL; CVD GWAS
# Outputs : Table S10 (PP.H4)
# Paper   : Results 3.4
# Origin  : author's original analysis script (manuscript_assets/new_analyses/run_coloc.R)
# =============================================================================

# ---- project configuration --------------------------------------------------
if (!exists("ROOT")) {
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..", "..")) else normalizePath(".")
  rm(.a, .f)
}
source(file.path(ROOT, "config", "config.R"))

# Colocalization (coloc.abf) —— GTEx v8 eQTL vs CHD GWAS (ieu-a-7, Nikpay)
suppressMessages({library(data.table); library(coloc)})
OUT <- file.path(RESULTS, "04_genetic_validation", "coloc")
EQ  <- file.path(OUT, "eqtl")
GWAS <- file.path(RESULTS, "04_genetic_validation", "mr", "harmonized", "ieu-a-7_hg38.txt.gz")

genes <- data.table(
  symbol = c("APOB","PCSK9","APOC3","LPA","SORT1","LDLR","CETP","LPL","CDKN2B","PHACTR1"),
  ensembl= c("ENSG00000084674","ENSG00000169174","ENSG00000110245","ENSG00000198670",
             "ENSG00000134243","ENSG00000130164","ENSG00000187021","ENSG00000175445",
             "ENSG00000147883","ENSG00000112137"))
WIN <- 500000

gwas <- fread(GWAS, select=c("variant_id","chromosome","position","effect_allele",
                             "non_effect_allele","frequency","effect_size",
                             "standard_error","sample_size","pvalue"))
setnames(gwas, c("snp","chr","pos","ea","nea","maf","beta","se","N","pval"))
gwas[, chr := sub("^chr","",chr)]

run_one <- function(eqtl_file, tag) {
  cat("\n=== Reading", basename(eqtl_file), "===\n")
  e <- fread(eqtl_file, select=c("molecular_trait_id","chromosome","position",
                                 "ref","alt","maf","beta","se","pvalue","rsid"))
  setnames(e, c("gene","chr","pos","ref","alt","maf","beta","se","pval","snp"))
  e[, chr := sub("^chr","",chr)]
  res <- list()
  for (i in seq_len(nrow(genes))) {
    g <- genes$ensembl[i]; sym <- genes$symbol[i]
    ee <- e[gene == g]
    if (nrow(ee) < 10) { cat("  skipping", sym, "(no eQTL data)\n"); next }
    reg <- range(ee$pos)
    gg <- gwas[chr == ee$chr[1] & pos >= reg[1]-WIN & pos <= reg[2]+WIN]
    m <- merge(ee, gg, by="snp", suffixes=c(".e",".g"))
    if (nrow(m) < 50) { cat("  skipping", sym, "(few overlapping SNPs:", nrow(m), ")\n"); next }
    # Align alleles
    m[, flip := ea != alt]
    m[flip == TRUE, beta.g := -beta.g]
    d1 <- list(snp=m$snp, beta=m$beta.e, varbeta=m$se.e^2, MAF=m$maf.e,
               N=as.integer(median(m$N, na.rm=TRUE)), type="quant")
    d2 <- list(snp=m$snp, beta=m$beta.g, varbeta=m$se.g^2, MAF=m$maf.g,
               N=as.integer(median(m$N, na.rm=TRUE)), type="cc", s=60801/184305)
    out <- tryCatch(coloc.abf(d1, d2, p12=1e-5), error=function(x) NULL)
    if (is.null(out)) next
    s <- out$summary
    res[[sym]] <- data.table(tissue=tag, gene=sym, n_snp=s[["nsnps"]],
      PP.H0=s[["PP.H0.abf"]], PP.H1=s[["PP.H1.abf"]], PP.H2=s[["PP.H2.abf"]],
      PP.H3=s[["PP.H3.abf"]], PP.H4=s[["PP.H4.abf"]],
      top_snp=rownames(out$results)[which.max(out$results$SNP.PP.H4)])
    cat(sprintf("  %-8s SNPs=%-5d PP.H4=%.3f\n", sym, s[["nsnps"]], s[["PP.H4.abf"]]))
  }
  rbindlist(res)
}

all <- list()
if (file.exists(file.path(EQ,"liver.v8.all.tsv.gz")))
  all[["liver"]] <- run_one(file.path(EQ,"liver.v8.all.tsv.gz"), "Liver")
if (file.exists(file.path(EQ,"artery_tibial.v8.all.tsv.gz")))
  all[["artery"]] <- run_one(file.path(EQ,"artery_tibial.v8.all.tsv.gz"), "Artery_Tibial")
if (length(all)) {
  res <- rbindlist(all)
  fwrite(res, file.path(OUT, "coloc_results.csv"))
  cat("\n=== Summary ===\n"); print(res[order(-PP.H4)])
}
