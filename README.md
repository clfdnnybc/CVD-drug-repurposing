# A genetics-anchored framework for cardiovascular drug repurposing

Analysis code for the manuscript *"A genetics-anchored multi-evidence framework integrating
multi-tissue transcriptome-wide association, functional annotation and transcriptional
reversal for cardiovascular drug repurposing"* (submitted to *Journal of Translational Medicine*).

The pipeline integrates 38 cardiovascular GWAS, 49 GTEx v8 tissues, LINCS L1000 transcriptional
profiles, Mendelian randomization / colocalisation / SMR / MAGMA, and three independent validation
layers (CTD, FAERS, molecular docking) into a single reproducible workflow.

---

## Study design

```
38 CVD GWAS (OpenGWAS)
        │  harmonise → liftover hg38 → summary-statistic imputation
        ▼
S-PrediXcan / S-MultiXcan  (49 GTEx v8 MASHR tissues)      →  947 genes at q < 0.05
        │
        ├── trait–trait network, clustering, PPI modules, KEGG, druggability
        ├── tissue prioritisation (top 50 genes per tissue)
        │
        ├── genetic validation: two-sample MR · colocalisation · SMR/HEIDI · MAGMA
        ▼
LINCS L1000 reversal scoring (Pearson + Spearman, mean rank)  →  13,241 compounds ranked
        │
        ├── DTSEA (network target-set enrichment)
        ├── ATC class enrichment · known-drug positive control · indication stratification
        ├── CTD cross-validation
        ▼
three-dimensional consensus  →  11 final candidates
        │
        └── independent validation: FAERS disproportionality · molecular docking · PPARγ virtual screen
```

---

## Repository layout

```
CVD-drug-repurposing/
├── config/            config.R, paths.sh, paths.py — every path in one place
├── data/              small study-level inputs (manifest, tissue lists)
│   └── external/      large third-party downloads (not tracked — see data/README.md)
│   └── derived/       intermediate objects built by the pipeline (not tracked)
├── scripts/
│   ├── 01_gwas/                  download, convert, harmonise, impute
│   ├── 02_twas/                  S-PrediXcan, S-MultiXcan, merge, FDR
│   ├── 03_postgwas/              network, enrichment, PPI, druggability, tissue prioritisation
│   ├── 04_genetic_validation/    MR, colocalisation, SMR, MAGMA
│   ├── 05_drug_reversal/         LINCS target map, chunking, reversal scoring
│   ├── 06_drug_downstream/       DTSEA, ATC, CTD, indication, consensus ranking
│   ├── 07_validation/            FAERS, docking, virtual screening, negative controls
│   ├── 08_figures/               main and supplementary figures
│   └── 09_manuscript/            figure assembly and JTM formatting
├── results/
│   ├── tables/                   final tables (Table 1–3, Additional file 1)
│   └── figures/                  final figures (Fig. 1–8, Additional file 2)
└── docs/                         pipeline notes, data sources, result-to-manuscript map
```

---

## Quick start

```bash
git clone <repository-url>
cd CVD-drug-repurposing

# 1. environments (see env/ for pinned versions)
conda env create -f env/environment.yml
conda activate cvd-repurposing

# 2. point the pipeline at the bulk data (downloaded separately — data/README.md)
export CVD_DATA=/path/to/bulk_data

# 3. run a stage
Rscript scripts/03_postgwas/15_ppi_network.R
bash   scripts/02_twas/04_run_spredixcan.sh
```

All scripts read their paths from `config/config.R`, `config/paths.sh` or `config/paths.py`.
Run them from the repository root; outputs land in `results/<stage>/`.

**Conventions** — code, comments and console output are entirely in English; figure text uses
Nimbus Sans (`FONT_FAMILY` in `config/config.R`) and every script is idempotent, so a stage can
be re-run without deleting its outputs first.

---

## Script index

| # | Script | Produces | Paper item |
|---|--------|----------|------------|
| 01 | `01_gwas/01_download_gwas.sh` | raw OpenGWAS files | Methods 2.1 |
| 02 | `01_gwas/02_convert_and_harmonize.sh` | hg38-harmonised summary statistics | Methods 2.1 |
| 03 | `01_gwas/03_impute_summary_stats.sh` | imputed summary statistics | Methods 2.1 |
| 04 | `02_twas/04_run_spredixcan.sh` | 1,862 tissue–trait association tables | Methods 2.1 |
| 05 | `02_twas/05_run_smultixcan.sh` | cross-tissue joint association | Methods 2.1 |
| 06 | `02_twas/06_merge_results.R` | `df_combined.rds` (38 × 49 × 22,345) | Methods 2.1 |
| 07 | `02_twas/07_fdr_significant_genes.R` | 947 genes at q < 0.05 | Results 3.1 |
| 08 | `02_twas/08_ensembl_to_entrez.R` | Ensembl → Entrez map | Methods 2.1 |
| 09 | `03_postgwas/09_trait_network.R` | trait–trait network (148 edges, 29 traits) | Fig. 2B |
| 10 | `03_postgwas/10_trait_jaccard.R` | Jaccard matrix and clustering | Fig. 2A |
| 11 | `03_postgwas/11_export_trait_network.R` | Cytoscape geometry | Fig. 2B |
| 12 | `03_postgwas/12_tissue_gene_heatmap.R` | gene × trait heatmap | Fig. 2C |
| 13 | `03_postgwas/13_pathway_enrichment.R` | KEGG / GO / Hallmark enrichment | Table S5a-b |
| 14 | `03_postgwas/14_pathway_dotplots.R` | enrichment dot plots | Fig. 3B |
| 15 | `03_postgwas/15_ppi_network.R` | PPI modules and hub genes | Fig. 3A; Tables S3-S4 |
| 16 | `03_postgwas/16_novel_vs_known.R` | novel vs known targets | Table S2 |
| 17 | `03_postgwas/17_druggability.R` | 2,087 / 9,397 druggable (22.2%) | Results 3.2 |
| 17b | `03_postgwas/17b_druggability_figure.R` | druggable pie panel (Fig. 3C) | Results 3.2 |
| 18 | `03_postgwas/18_cross_tissue_sharing.R` | tissue sharing per gene | Fig. S8 |
| 19 | `03_postgwas/19_circos.R` | chromosomal distribution | Results 3.2 |
| 20 | `03_postgwas/20_tissue_top_genes.R` | top 50 genes per tissue | Table 2; Table S7 |
| 21 | `03_postgwas/21_sankey_data.R` | five-layer Sankey data | Fig. 8 |
| 22 | `04_genetic_validation/22_mendelian_randomization.R` | two-sample MR | Fig. 4A; Table S9 |
| 23 | `04_genetic_validation/23_colocalization.R` | coloc PP.H4 | Table S10 |
| 24 | `04_genetic_validation/24_smr.sh` | SMR + HEIDI | Table S10 |
| 25 | `04_genetic_validation/25_smr_summary.R` | SMR summary | Table S10 |
| 26 | `04_genetic_validation/26_magma.sh` | MAGMA gene-level test (53 genes) | Results 3.4 |
| 27 | `04_genetic_validation/27_postgwas_evidence_table.R` | combined evidence table | Table S10 |
| 27b | `04_genetic_validation/27b_twas_postgwas_overlap.R` | TWAS ∩ MAGMA/SMR enrichment (88.4%) | Results 3.4 |
| 28 | `05_drug_reversal/28_drug_target_map.R` | LINCS → ChEMBL target map | Methods 2.6 |
| 29 | `05_drug_reversal/29_split_lincs_matrix.py` | chunked LINCS matrix | Methods 2.6 |
| 30 | `05_drug_reversal/30_reversal_scoring.R` | top-100 ranking per tissue × trait | Results 3.5 |
| 31 | `05_drug_reversal/31_reversal_ranking.R` | aggregated ranking | Fig. 5A-B; Table S11 |
| 32 | `06_drug_downstream/32_dtsea.R` | DTSEA normalised enrichment scores | Fig. S18-S21 |
| 33 | `06_drug_downstream/33_candidate_target_pathways.R` | target–pathway enrichment | Fig. 6C |
| 34 | `06_drug_downstream/34_target_pathway_network.R` | drug–target–pathway network | Results 3.6 |
| 35 | `06_drug_downstream/35_hub_targets.R` | shared hub targets | Fig. S13 |
| 36 | `06_drug_downstream/36_atc_enrichment.R` | ATC class enrichment | Fig. 6A; Table S14 |
| 37 | `06_drug_downstream/37_known_drug_validation.R` | known-drug positive control | Fig. 5C; Table S12 |
| 38 | `06_drug_downstream/38_indication_stratification.R` | indication status | Fig. 6B; Table S15 |
| 39 | `06_drug_downstream/39_ctd_validation.R` | CTD enrichment (OR 1.76) | Fig. 7A; Table S17 |
| 40 | `06_drug_downstream/40_consensus_ranking.R` | 11 final candidates | Fig. 7B; Table 3 |
| 41 | `06_drug_downstream/41_target_disease_mapping.R` | target–disease overlap (negative) | Table S19 |
| 42 | `06_drug_downstream/42_tissue_specificity.R` | tissue specificity (negative) | Fig. S24 |
| 43 | `07_validation/43_faers.py` | FAERS ROR | Results 3.7 |
| 44 | `07_validation/44_docking.sh` | AutoDock Vina docking | Table S16a |
| 45 | `07_validation/45_redocking_rmsd.py` | re-docking RMSD | Table S16b |
| 46 | `07_validation/46_virtual_screening.py` | PPARγ virtual screen | Fig. S16 |
| 47 | `07_validation/47_tzd_enrichment.R` | TZD enrichment (P = 0.026) | Results 3.7 |
| 48 | `07_validation/48_geo_validation.py` | GEO reversal (negative) | not reported |
| 49 | `07_validation/49_permutation_test.R` | permutation null (negative) | not reported |
| 48, 50-58, 67 | `08_figures/` | Fig. 1-8 | Figures |
| 59-66 | `08_figures/` | Figures S2, S10, S19, S20, S22-S24 | Additional file 2 |
| 70-73 | `09_manuscript/` | figure assembly, additional files, JTM formatting | Submission |

Full mapping of every reported number to its source file: **[docs/results_to_manuscript.md](docs/results_to_manuscript.md)**.

---

## Key results reproduced by this repository

| Result | Value | Source |
|---|---|---|
| GWAS × tissue association tests | 38 × 49 = 1,862 | `results/` |
| TWAS-implicated genes (q < 0.05) | 947 | `02_twas/07` |
| Druggable disease genes | 2,087 / 9,397 = 22.2% | `03_postgwas/17` |
| Genes without a known CV drug target | 94.7% (110 known targets) | `03_postgwas/17` |
| Trait network | 29 traits, 148 edges, 4 components (22/3/2/2) | `03_postgwas/09` |
| MAGMA | 18,286 genes tested, 53 Bonferroni-significant | `04_genetic_validation/26` |
| Colocalisation | PHACTR1 PP.H4 = 1.000 (rs9349379) | `04_genetic_validation/23` |
| Reversal ranking | vorinostat 568, wortmannin 364, sirolimus 205 top-100 hits (13,241 of 19,811 compounds ranked) | `05_drug_reversal/31` |
| CTD cross-validation | OR = 1.76, P = 0.003 | `06_drug_downstream/39` |
| Final candidates | 11 (sirolimus, tretinoin, vorinostat, curcumin, …) | `06_drug_downstream/40` |
| Docking | 5/7 re-docking passes; −6.78 to −10.27 kcal/mol | `07_validation/44-45` |
| PPARγ virtual screen | 2,345 compounds, TZD enrichment P = 0.026 | `07_validation/46-47` |
| FAERS | vorinostat / torsade de pointes ROR = 42.9 (30.6-60.3, n = 34) | `07_validation/43` |

---

## Data availability

Large inputs (GTEx models, LINCS Level 5 matrix, ChEMBL database, CTD, STRING, 1000 Genomes)
are not stored in this repository. **[data/README.md](data/README.md)** lists every file, its
version, and where to obtain it. Derived tables supporting the manuscript are in
`results/tables/` and correspond to Additional file 1; figures are in `results/figures/`.

---

## Reproducibility notes

- All R figures use `cairo_pdf` with the Helvetica-compatible **Nimbus Sans** font.
- Random seeds are fixed where any stochastic step is involved (clustering, enrichment).
- Two analyses are **not** included as positive results: the GEO expression-signature reversal
  (all 11 candidates fell within the background) and the label-permutation null for the reversal
  score. Both scripts are kept for transparency (`07_validation/48-49`).
- Known gaps and unresolved numbers are documented in **[docs/known_gaps.md](docs/known_gaps.md)**.

---

## Citation

```bibtex
@article{<key>,
  title   = {A genetics-anchored multi-evidence framework integrating multi-tissue
             transcriptome-wide association, functional annotation and transcriptional
             reversal for cardiovascular drug repurposing},
  author  = {<author list>},
  journal = {Journal of Translational Medicine},
  year    = {2026}
}
```

## Licence

MIT — see [LICENSE](LICENSE). Third-party data remain under their original licences.
