#!/usr/bin/env bash
# =============================================================================
# 08 Figures | Fig. 1 - study workflow (graphviz)
# -----------------------------------------------------------------------------
# Purpose : Render the study-design flow chart with graphviz.
# Inputs  : fig1_workflow.dot
# Outputs : Fig. 1
# Paper   : Fig. 1
# Origin  : author's original analysis script (manuscript_assets/scripts/make_Fig1.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

# =====================================================================
# Fig 1 —— study workflow diagram (graphviz)
# Source file: scripts/workflow_final.dot (edit the workflow/text here)
# Output: manuscript_assets/Fig1_study_workflow.pdf
# Note: the font is hard-coded to fontname="Nimbus Sans" in the .dot (Helvetica equivalent)
# =====================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FIG="$(dirname "$HERE")"

dot -Tpdf "$HERE/fig1_workflow.dot" -o "$RESULTS/figures/Fig1_study_workflow.pdf"
echo "saved: $FIG/Fig1_study_workflow.pdf"
