#!/usr/bin/env bash
# =============================================================================
# 01 GWAS | Convert OpenGWAS VCF to gwas_parsing input and harmonise to hg38
# -----------------------------------------------------------------------------
# Purpose : Turn each OpenGWAS dataset into the column layout required by the
#           summary-gwas-imputation pipeline, then lift over to hg38.
# Inputs  : $DERIVED/opengwas_raw/*.vcf.gz; data/gwas_manifest.tsv
# Outputs : $DERIVED/converted_opengwas/<study>_for_imputation.txt.gz
#           $DERIVED/harmonized_gwas/<study>_hg38.txt.gz
# Paper   : Methods 2.1; Additional file 1: Table S1
# Origin  : consolidated from three ad-hoc scripts in output/impute/
#           (cvt.sh, zhuanhuan.sh, zhuan_da.sh), 2025-2026
#
# NOTE  The original batch scripts hard-coded sample sizes in shell arrays that
#       were shifted by one row relative to the study list. Here the sample
#       size and case count are read directly from data/gwas_manifest.tsv,
#       which is the table reported in the paper (Table 1 / Table S1).
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

RAW="$DERIVED/opengwas_raw"
CONVERTED="$DERIVED/converted_opengwas"
HARMONIZED="$DERIVED/harmonized_gwas"
mkdir -p "$CONVERTED" "$HARMONIZED"

REF_META="$EXT/1000G/variant_metadata.txt.gz"
CHAIN="$EXT/liftover/hg19ToHg38.over.chain.gz"

while IFS=$'\t' read -r trait dataset category author year n_control n_case link; do
  [ "$trait" = "trait" ] && continue
  in_vcf="$RAW/${dataset}.vcf.gz"
  conv="$CONVERTED/${dataset}_for_imputation.txt.gz"
  harm="$HARMONIZED/${dataset}_hg38.txt.gz"

  if [ ! -s "$in_vcf" ]; then
    echo "missing input: $in_vcf" >&2
    continue
  fi

  total=$(( n_control + n_case ))
  echo "== $trait ($dataset): n = $total, cases = $n_case"

  if [ ! -s "$conv" ]; then
    # OpenGWAS VCF -> flat table with the columns gwas_parsing expects
    zcat "$in_vcf" \
      | awk 'BEGIN{OFS="\t"} /^##/ {next}
             /^#CHROM/ {print "markername","effect_allele","noneffect_allele",
                               "beta","p_dgc","chr","bp_hg19","effect_allele_freq"; next}
             {print $3,$4,$5,$8,$12,$1,$2,$7}' \
      | gzip -c > "$conv"
  fi

  if [ ! -s "$harm" ]; then
    python "$GWAS_TOOLS/gwas_parsing.py" \
      -gwas_file "$conv" \
      -liftover "$CHAIN" \
      -snp_reference_metadata "$REF_META" METADATA \
      -output_column_map markername variant_id \
      -output_column_map noneffect_allele non_effect_allele \
      -output_column_map effect_allele effect_allele \
      -output_column_map beta effect_size \
      -output_column_map p_dgc pvalue \
      -output_column_map chr chromosome \
      --chromosome_format \
      -output_column_map bp_hg19 position \
      -output_column_map effect_allele_freq frequency \
      --insert_value sample_size "$total" \
      --insert_value n_cases "$n_case" \
      -output_order variant_id panel_variant_id chromosome position effect_allele non_effect_allele frequency pvalue zscore effect_size standard_error sample_size n_cases \
      -output "$harm"
  fi
done < "$DATA/gwas_manifest.tsv"

echo "harmonised: $(ls "$HARMONIZED"/*.txt.gz | wc -l) datasets"
