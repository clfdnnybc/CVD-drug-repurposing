#!/usr/bin/env bash
# =============================================================================
# 04 Genetic validation | SMR + HEIDI replication
# -----------------------------------------------------------------------------
# Purpose : SMR v1.3.1 on eQTL summary data.
# Inputs  : eQTL .besd; GWAS
# Outputs : SMR results
# Paper   : Results 3.4
# Origin  : author's original analysis script (new_analyses/smr/run_replication.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# SMR replication in an independent CHD GWAS (FinnGen I9_IHD, n = 216,817)
set -euo pipefail
cd "$(dirname "$0")"
S=${SMR:-$DATA/tools/smr-1.3.1-linux-x86_64/smr}
BF=${BFILE:-$DATA/g1000_eur/g1000_eur}
BESD=$DATA/GTEx_V8_full
for t in Liver Artery_Tibial; do
  tag=$(echo "$t" | tr 'A-Z' 'a-z')
  case "$t" in
    Liver) snps=liver_full.snps; out=liver_finn_CHD ;;
    Artery_Tibial) snps=artery_full.snps; out=artery_finn_CHD ;;
  esac
  "$S" --bfile "$BF" --extract-snp "$snps" \
       --gwas-summary finn-b-I9_IHD.ma \
       --beqtl-summary "$BESD/$t/$t" \
       --peqtl-smr 5e-8 --peqtl-heidi 1e-5 --thread-num 4 \
       --out "$out" > "run_${out}.log" 2>&1
  echo "done $out"
done
