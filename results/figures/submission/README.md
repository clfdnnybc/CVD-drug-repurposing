# Final submission figures (JTM specification)

Format: JTM/BMC — width ≤ 170 mm (full column), height ≤ 225 mm including the legend area;
all surrounding whitespace has been cropped.

| File | Size | Scale | Note |
|---|---|---|---|
| Fig1.pdf | 170 × 69 mm | 1.00 | Study workflow, redrawn on a 170 mm canvas (font sizes 20/16/21 pt), not rescaled |
| Fig2.pdf | 170 × 178 mm | 0.97 | Contains Cytoscape panel B (bitmap, ~350 dpi) |
| Fig3.pdf | 164 × 225 mm | 0.93 | Height-limited, laid out at 225 mm |
| Fig4.pdf | 170 × 208 mm | 0.97 | |
| Fig5.pdf | 170 × 210 mm | 0.97 | |
| Fig6.pdf | 170 × 179 mm | 0.97 | |
| Fig7.pdf | 170 × 87 mm | 0.95 | Horizontal layout: panels A and B side by side; the portrait version needs 225 mm and scale 0.91 |
| Fig8.pdf | 158 × 211 mm | native | Sankey diagram, re-rendered on a 170 mm canvas, not rescaled |

## Processing

- Fig 1–7: `gs` bounding box → crop whitespace → uniform scale to ≤ 170 × 225 mm
- Fig 8: rendered directly from R on a 170 mm canvas → crop + 2 mm margin

Reproduce with `scripts/09_manuscript/72_prepare_submission_figures.py` (Fig 1–7) and
`scripts/08_figures/58_fig8_sankey.R` (Fig 8).
