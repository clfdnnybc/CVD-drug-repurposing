# Results

## tables/

| File | Content | Paper item |
|---|---|---|
| `table1_gwas_datasets.tsv` | 38 cardiovascular GWAS | Table 1 |
| `table2_tissue_top10.csv` | top genes per cardiovascular tissue | Table 2 |
| `table3_final_candidates.csv` | 11 final candidates | Table 3 |
| `supplementary/TableS1…S19*.csv` | Additional file 1, one file per sheet | Tables S1–S19 |

The `supplementary/` files are exactly the source tables that were packaged into
`Additional_file_1.xlsx`. Sheet order follows the order of first citation in the manuscript.

## figures/

| Directory | Content |
|---|---|
| `submission/Fig1.pdf … Fig8.pdf` | final main-text figures, cropped to ≤ 170 × 225 mm at ≥ 300 dpi |
| `supplementary_figures/` | Additional file 2, Figures S1–S24 |

Regenerating the main figures: `scripts/08_figures/` (panels) then
`scripts/09_manuscript/70_build_main_figure_collection.py` (single PDF with legends).

## Table numbering

Tables S5a/b, S6a/b, S7a–c, S9a–c and S16a–c share a sheet name with a letter suffix. The
numbering follows the manuscript, not the file system order.
