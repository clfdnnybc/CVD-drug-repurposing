#!/usr/bin/env bash
# =============================================================================
# 01 GWAS | Download the 38 cardiovascular GWAS from OpenGWAS
# -----------------------------------------------------------------------------
# Purpose : Fetch the full summary statistics for every dataset in
#           data/gwas_manifest.tsv from the OpenGWAS API.
# Inputs  : data/gwas_manifest.tsv; OPENGWAS_TOKEN
# Outputs : $DERIVED/opengwas_raw/<dataset>.vcf.gz
# Paper   : Methods 2.1; Table 1; Additional file 1: Table S1
# Origin  : reconstructed — the original download commands were not archived
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

: "${OPENGWAS_TOKEN:?Set OPENGWAS_TOKEN to your OpenGWAS API token}"
OUT="$DERIVED/opengwas_raw"
mkdir -p "$OUT"

tail -n +2 "$DATA/gwas_manifest.tsv" | cut -f2 | while read -r id; do
  target="$OUT/${id}.vcf.gz"
  [ -s "$target" ] && { echo "skip $id"; continue; }
  echo "downloading $id"
  curl -sS --fail \
    -H "Authorization: Bearer $OPENGWAS_TOKEN" \
    "https://api.opengwas.io/api/gwas/download/${id}?format=vcf" \
    -o "$target"
done

echo "downloaded $(ls "$OUT"/*.vcf.gz | wc -l) datasets"
