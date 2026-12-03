#!/usr/bin/env bash
# =============================================================================
# Run the full pipeline (or one stage)
# -----------------------------------------------------------------------------
# usage:
#   bash scripts/run_all.sh            # every stage, in order
#   bash scripts/run_all.sh 03         # only stage 03
#
# Long stages (02 TWAS, 05 reversal) take many hours and need the bulk data
# described in data/README.md. Every script is idempotent: existing outputs are
# skipped or overwritten, never corrupted.
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/config/paths.sh"

R="${R_BIN:-Rscript}"
PY="${PY_BIN:-python3}"
ONLY="${1:-all}"

run() { echo ">>> $*"; "$@"; }

stage01() {
  bash "$ROOT/scripts/01_gwas/01_download_gwas.sh"
  bash "$ROOT/scripts/01_gwas/02_convert_and_harmonize.sh"
  bash "$ROOT/scripts/01_gwas/03_impute_summary_stats.sh"
}
stage02() {
  bash "$ROOT/scripts/02_twas/04_run_spredixcan.sh"
  bash "$ROOT/scripts/02_twas/05_run_smultixcan.sh"
  run "$R" "$ROOT/scripts/02_twas/06_merge_results.R"
  run "$R" "$ROOT/scripts/02_twas/07_fdr_significant_genes.R"
  run "$R" "$ROOT/scripts/02_twas/08_ensembl_to_entrez.R"
}
stage03() {
  for s in 09_trait_network 10_trait_jaccard 11_export_trait_network 12_tissue_gene_heatmap \
           13_pathway_enrichment 14_pathway_dotplots 15_ppi_network 16_novel_vs_known \
           17_druggability 17b_druggability_figure 18_cross_tissue_sharing 19_circos \
           20_tissue_top_genes 21_sankey_data; do
    run "$R" "$ROOT/scripts/03_postgwas/$s.R"
  done
}
stage04() {
  run "$R" "$ROOT/scripts/04_genetic_validation/22_mendelian_randomization.R"
  run "$R" "$ROOT/scripts/04_genetic_validation/23_colocalization.R"
  bash "$ROOT/scripts/04_genetic_validation/24_smr.sh"
  run "$R" "$ROOT/scripts/04_genetic_validation/25_smr_summary.R"
  bash "$ROOT/scripts/04_genetic_validation/26_magma.sh"
  run "$R" "$ROOT/scripts/04_genetic_validation/27_postgwas_evidence_table.R"
  run "$R" "$ROOT/scripts/04_genetic_validation/27b_twas_postgwas_overlap.R"
}
stage05() {
  run "$R" "$ROOT/scripts/05_drug_reversal/28_drug_target_map.R"
  run "$PY" "$ROOT/scripts/05_drug_reversal/29_split_lincs_matrix.py"
  run "$R" "$ROOT/scripts/05_drug_reversal/30_reversal_scoring.R"
  run "$R" "$ROOT/scripts/05_drug_reversal/31_reversal_ranking.R"
}
stage06() {
  for s in 32_dtsea 33_candidate_target_pathways 34_target_pathway_network 35_hub_targets \
           36_atc_enrichment 37_known_drug_validation 38_indication_stratification \
           39_ctd_validation 40_consensus_ranking 41_target_disease_mapping 42_tissue_specificity; do
    run "$R" "$ROOT/scripts/06_drug_downstream/$s.R"
  done
}
stage07() {
  run "$PY" "$ROOT/scripts/07_validation/43_faers.py"
  bash "$ROOT/scripts/07_validation/44_docking.sh"
  run "$PY" "$ROOT/scripts/07_validation/45_redocking_rmsd.py"
  run "$PY" "$ROOT/scripts/07_validation/46_virtual_screening.py"
  run "$R"  "$ROOT/scripts/07_validation/47_tzd_enrichment.R"
  run "$PY" "$ROOT/scripts/07_validation/48_geo_validation.py"
  run "$R"  "$ROOT/scripts/07_validation/49_permutation_test.R"
}
stage08() {
  bash "$ROOT/scripts/08_figures/67_fig1_workflow.sh"
  for s in 50_fig2a_trait_clustering 51_fig2_combined 52_fig3_combined 53_fig4a_mr_forest \
           54_fig4_combined 55_fig5_combined 56_fig6_combined 57_fig7_combined 58_fig8_sankey; do
    run "$R" "$ROOT/scripts/08_figures/$s.R"
  done
}

case "$ONLY" in
  all) for s in 01 02 03 04 05 06 07 08; do "stage$s"; done ;;
  01|02|03|04|05|06|07|08) "stage$ONLY" ;;
  *) echo "unknown stage: $ONLY" >&2; exit 1 ;;
esac

echo "done."
