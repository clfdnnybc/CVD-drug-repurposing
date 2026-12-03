#!/usr/bin/env bash
# =============================================================================
# 04 Genetic validation | MAGMA gene-level analysis
# -----------------------------------------------------------------------------
# Purpose : MAGMA v1.10 with 1000G EUR reference.
# Inputs  : GWAS summary statistics
# Outputs : 18,286 genes tested; 53 Bonferroni-significant
# Paper   : Results 3.4
# Origin  : author's original analysis script (new_analyses/magma/run_magma.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# MAGMA gene-based association for ieu-a-7 (CHD, Nikpay) using the 1000G EUR panel.
# Requires: magma v1.10 in PATH or MAGMA=..., g1000_eur.{bed,bim,fam},
#           refgene_hg19.protein.gene.loc (built from UCSC refGene hg19, NM_ only),
#           ieu-a-7.magma.pval (SNP P N)
set -euo pipefail
cd "$(dirname "$0")"

MAGMA=${MAGMA:-$DATA/tools/magma}
BFILE=${BFILE:-$DATA/g1000_eur/g1000_eur}

# 1) map SNPs to genes (window: 5 kb upstream, 1 kb downstream of each gene)
if [ ! -f step1.genes.annot ]; then
  "$MAGMA" --annotate window=5,1 \
      --snp-loc "${BFILE}.bim" \
      --gene-loc refgene_hg19.protein.gene.loc \
      --out step1
fi

# 2) gene-based test (SNP-wise mean model, LD from the 1000G EUR panel)
"$MAGMA" --bfile "$BFILE" \
    --pval ieu-a-7.magma.pval ncol=N \
    --gene-annot step1.genes.annot \
    --out step2

# 3) tidy output
awk 'NR==1{print "GENE\tCHR\tSTART\tSTOP\tNSNPS\tNPARAM\tN\tZSTAT\tP"; next}
     {print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7"\t"$8"\t"$9}' step2.genes.out \
  > MAGMA_gene_results.tsv

echo "done: MAGMA_gene_results.tsv ($(($(wc -l < MAGMA_gene_results.tsv)-1)) genes)"
