#!/usr/bin/env bash
# =============================================================================
# Shell counterpart of config/config.R — source this from every .sh script
# -----------------------------------------------------------------------------
#   ROOT      repository root
#   DATA      data root (override with CVD_DATA)
#   EXT       third-party downloads
#   DERIVED   intermediate files
#   RESULTS   outputs
# =============================================================================

set -euo pipefail

ROOT="${CVD_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
DATA="${CVD_DATA:-$ROOT/data}"
EXT="$DATA/external"
DERIVED="$DATA/derived"
RESULTS="$ROOT/results"

mkdir -p "$DERIVED" "$RESULTS/tables" "$RESULTS/figures" "$RESULTS/logs"

# ---- External resources -----------------------------------------------------
METAXCAN_DIR="${METAXCAN_DIR:-$DATA/tools/MetaXcan}"
GWAS_TOOLS="${GWAS_TOOLS:-$DATA/tools/summary-gwas-imputation/src}"
MODEL_DIR="$EXT/GTEx_v8/models/eqtl/mashr"
PLINK_DIR="${PLINK_DIR:-$DATA/tools/plink}"
SMR_BIN="${SMR_BIN:-$DATA/tools/smr}"

export ROOT DATA EXT DERIVED RESULTS MODEL_DIR METAXCAN_DIR GWAS_TOOLS
