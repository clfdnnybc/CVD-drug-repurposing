# Known gaps and open discrepancies

Everything below is either (a) a step that cannot be re-executed from the archived code, or
(b) a number where the manuscript and the archived output do not agree. Items in (b) need an
author decision before submission.

---

## A. Manuscript ↔ archived output discrepancies

### A1. SMR gene count in artery tissue — **RESOLVED 2026-12-08**

The manuscript now reads "seven in artery" and lists the seven genes, matching
`TableS10_postGWAS_evidence.csv`. The original note is kept below for the record.

| | Value |
|---|---|
| Manuscript, Results 3.4 | "SMR with HEIDI retained four genes in liver … and **nine in artery**, including PHACTR1, NBEAL1, MRAS, ATP2B1 and IL6R" |
| `results/tables/supplementary/TableS10_postGWAS_evidence.csv` | 4 liver + **7 artery** = 11 genes with `SMR_pass = TRUE` |
| Re-derived 2025-12-03 from `smr/artery_CHD_full.smr` | 7 genes: ATP2B1, ICA1L, IL6R, MORF4L1, MRAS, NBEAL1, PHACTR1 |

The two additional genes are **ABO** (HEIDI P = 2.6e-3) and **CELSR2** (HEIDI P = 2.4e-3):
they appear only if the HEIDI threshold is relaxed from 0.01 to <= 1e-3. Both are the liver
lipid-signal genes, and their artery HEIDI values indicate heterogeneity — exactly what the
HEIDI filter is designed to exclude. Note the text is internally inconsistent as well: the liver
count of 4 corresponds to HEIDI > 0.01, whereas releasing liver to the same threshold as the
"nine" would give 5 (adding LPA, HEIDI P = 7.7e-3). Probe counts (2,473 liver; 8,036 artery)
*do* match.

**Options** change "nine" → "seven" and name all seven, or identify the two genes from an
earlier SMR run and add them to Table S10.

---

### A2. Re-docking RMSD for the two failures — **RESOLVED 2026-12-08**

The manuscript now reports the top-scoring-pose values (5.38 Å and 8.33 Å),
matching `TableS16b_redocking_validation.csv`. The selection-on-outcome issue
described below is no longer present in the text.

| Target | Manuscript text | `TableS16b_redocking_validation.csv` |
|---|---|---|
| PPARγ | 2.96 Å | 5.38 Å |
| FKBP12 | 7.48 Å | 8.33 Å |

The 7.48 Å value *is* traceable: `dock/retry_fkbp12.log` records a 10-pose retry with a 30 Å box
and exhaustiveness 32, whose best pose (pose 8) gives 7.48 Å. The table reports the first-pose
value from the standard run (8.33 Å).

For PPARγ, 2.96 Å **is** traceable after all: `dock/out/retry_PPARG_m9.pdbqt` is the ninth
pose of a nine-pose retry (box enlarged, exhaustiveness raised), and its coordinate RMSD is
exactly 2.96 Å. Both values in the text are therefore the **best RMSD over all poses of a retry
run** (PPARγ pose 9 of 9; FKBP12 pose 8 of 10), whereas Table S16b reports **pose 1 of the
standard run** (5.38 and 8.33 Å).

Reporting the best-over-poses RMSD rather than the top-scoring pose is a selection on the
outcome: Vina ranks poses by binding energy, so pose 9 is the ninth-best-scoring pose. The
standard re-docking metric is the RMSD of the top-ranked pose.

**Options** (i) change the text to 5.38 Å / 8.33 Å — the top-scoring pose, which is the
defensible metric and matches Table S16b; or (ii) keep 2.96 / 7.48 but describe the criterion
explicitly ("lowest RMSD across all poses of a 9- and 10-pose retry"), which invites the
selection-bias objection. Option (i) is recommended.

---

### A3. Disease-gene threshold in the target–disease enrichment (Table S19) — **code comment vs code**

`scripts/06_drug_downstream/41_target_disease_mapping.R` selects disease genes with
`abs(zscore) > 4`, while every other analysis in the paper defines the disease-gene set as
`|Z| > 3` (9,397 genes). The archived output (1.05×, P = 0.34) was therefore computed on the
stricter high-confidence set. The comment has been aligned with the code and the discrepancy
flagged in the script; whether Table S19 should be recomputed on `|Z| > 3` is an author decision.
Table S19 is also never described in the Methods and never cited in the main text.

---

### A4. Cardiovascular indication status of the 11 candidates — **RESOLVED 2026-12-17**

Root cause: the InChIKey join in `38_indication_stratification.R` failed for 12 of the
top-100 candidates whose LINCS InChIKey differs from the ChEMBL one in the stereochemistry
block (same connectivity block), e.g. sirolimus (LINCS `QFJCIRLUMZQUOT-DENUVPQMSA-N` vs
ChEMBL `QFJCIRLUMZQUOT-HPLJOQBZSA-N`), and vorinostat is absent from the LINCS pert_info
file. Those candidates therefore had `has_cv = FALSE` and no indications in Table S15,
while Table 3 (matched by name) was correct.

Fix: added a name-based fallback (LINCS `pert_iname` -> ChEMBL `pref_name` ->
`chembl_name_to_inchikey.csv`, built by `38a_build_chembl_name_map.py`), regenerated
Table S15 and Fig. 6B, and added `max_phase_cv` (highest phase among cardiovascular
indications) next to `max_phase` (all indications) so that Table 3 and Table S15 agree.
Corrected numbers: 48 of 100 candidates have a ChEMBL indication record (was 30), 12 have
a cardiovascular indication (was 8), so 88% (was 92%) lack one. Manuscript text updated
accordingly (Results and Fig. 6 legend). The original note is kept below for the record.

The main text says "seven of the 11 lacked any recorded cardiovascular indication", which is
consistent with Table 3 (4 compounds carry one: sirolimus phase 3, genistein phase 2,
lovastatin phase 4, estradiol phase 3).

`TableS15_candidate_indications.csv` disagrees for two of them:

| compound | Table 3 | Table S15 |
|---|---|---|
| sirolimus | CV indication, phase 3 | `has_cv = FALSE`, blank |
| estradiol | CV indication, phase 3 | CV indication, phase 4 |

Under Table S15 only 3 of the 11 carry a CV indication, which would make the count eight, not
seven. **Author decision**: re-query ChEMBL for sirolimus and estradiol under one definition and
regenerate both tables from the same query.

---

### A5. Figure 5C denominator

The legend says "36 of 41 queried", the main text says "38 established cardiovascular drugs …
thirty-six of the 38". Both numbers can be true (41 queried, 38 present in LINCS, 36 with a
top-100 hit) but the legend omits the middle step. Suggested legend wording: "ranking percentile
of the 36 established cardiovascular drugs with at least one top-100 occurrence, out of 41
queried".


---

## B. Steps that require a manual or external step

### B1. Fig. 2B (trait network) — Cytoscape

`03_postgwas/11_export_trait_network.R` writes node coordinates, sizes and colours to
`trait_network.xgmml`. The final panel was opened in Cytoscape, node boxes were resized to fit
30 pt labels, and the panel was exported manually. There is no headless command that reproduces
the exact layout; the repository reproduces the network *content* (148 edges, 29 nodes,
four components) but not the rendered panel.

### B2. Fig. 2C (gene–trait heatmap)

`03_postgwas/12_tissue_gene_heatmap.R` is the original pipeline script. The published panel was
made from an ad-hoc modified copy (fontsize_row 15, fontsize_col 16, angle_col 45, no title,
20 × 12 in) that was never saved. Re-running `12_` produces a related but not identical heatmap.
Rebuilding the exact panel requires re-setting those four parameters.

### B3. Supplementary figures that were re-drawn by hand

Several supplementary panels were re-drawn during revision after their generating scripts were
lost (S3–S6, S8, S9, S11–S14, S17, S18, S21). The re-drawn versions are in
`results/figures/supplementary_figures/`, but only S2, S10, S19, S20, S22, S23 and S24 have
archived generating code (`08_figures/59-66`). The remaining panels cannot be regenerated
from this repository.

---

## C. Inputs that are not tracked

| Input | Size | Consequence |
|---|---|---|
| `df_combined.rds` | ~2.2 GB | every post-GWAS script reads it; rebuild from Stage 02 |
| LINCS Level 5 `.gctx` | ~100 GB | only required for Stage 05 (`29_split_lincs_matrix.py`) |
| `lincs_splits/*.npy` | ~20 GB | derived; rebuild with script 29 |
| GTEx MASHR models | ~15 GB | required for Stage 02 |
| ChEMBL 37 SQLite | ~4 GB | required for `28_drug_target_map.R` |

Download locations and versions: `data/README.md`.

---

## D. Superseded files in the original working directory

These files exist on the author's machine but must **not** be used; they are kept out of the
repository on purpose.

| File | Why superseded |
|---|---|
| `output/all_drug_ranking_full.csv` | four-method ranking including a Kolmogorov–Smirnov score; the paper uses the two-method (Pearson + Spearman) ranking |
| `output/known_drugs_ranking.csv` | same four-method ranking |
| `trait_jaccard_matrix.csv` from the original `twas_downstream/2_trait_network/` | computed on a different gene set; does not reproduce Fig. 2B |
| `output/drug_top100_per_tissue_4methods_serial/` | superseded by `drug_top100_per_tissue_2methods/` |
| `output/impute/{cvt,zhuanhuan,zhuan_da}.sh` | consolidated into `01_gwas/02_convert_and_harmonize.sh`; the originals had sample-size arrays misaligned with the study list |

---

## E. Deliberate negative results (kept, not reported)

| Analysis | Result | Script |
|---|---|---|
| GEO expression-signature reversal | all 11 candidates within the background distribution | `07_validation/48_geo_validation.py` |
| Label-permutation null for the reversal score | no signal beyond chance | `07_validation/49_permutation_test.R` |
| Candidate-target enrichment among disease genes | 1.05×, P = 0.34 | `06_drug_downstream/41` |
| Tissue-restricted candidates | none | `06_drug_downstream/42` |

---

## F. Reconstructed scripts

`01_gwas/01_download_gwas.sh` and `01_gwas/02_convert_and_harmonize.sh` were rewritten from the
harness of the original ad-hoc shell scripts; the exact download calls were not archived.
They are functionally equivalent to the commands that produced the inputs, but they have not
been re-executed end-to-end from scratch.
