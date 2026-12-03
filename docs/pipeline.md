# Pipeline notes

Stage-by-stage description of what each script does, the parameters that matter, and the
intermediate files it produces. Numbers in brackets are the values reported in the paper.

---

## Stage 01 — GWAS curation and imputation

**Input** 38 cardiovascular phenotypes from OpenGWAS (FinnGen R9, UK Biobank Neale/Ben/PanUKB,
CARDIoGRAMplusC4D, Peden, Nikpay, Schunkert, Deloukas).

**01_download_gwas.sh** pulls VCFs through the OpenGWAS API. **02_convert_and_harmonize.sh**
converts to the column layout required by `gwas_parsing.py`, lifts hg19 → hg38 against the
1000 Genomes EUR reference, and inserts `sample_size` and `n_cases` **read from
`data/gwas_manifest.tsv`** (the earlier shell scripts kept these in parallel arrays that had
drifted out of order relative to the study list).

**03_impute_summary_stats.sh** runs the summary-gwas-imputation workflow (Michigan Imputation
Server-style pipeline) to impute unobserved variants.

**Duplicate groups** D1–D11 (Table S1) are defined in Methods 2.1; the non-redundant set
(25 datasets) keeps one representative per group.

---

## Stage 02 — TWAS

**04_run_spredixcan.sh** runs `SPrediXcan.py` for 38 GWAS × 49 GTEx v8 MASHR tissues
(`--model_db_snp_key varID --keep_non_rsid --additional_output`) → **1,862 output tables**.

**06_merge_results.R** concatenates them, attaching trait labels from `gwas_manifest.tsv`
and tissue names, into `df_combined.rds` (22,345 genes × 1,862 tissue–trait combinations).

**07_fdr_significant_genes.R** applies the Storey q-value (`qvalue::qvalue`,
`fdr.level = 0.05`) over all tissue–trait tests → **947 unique genes**.

Gene-level thresholds used downstream:

| Analysis | Threshold |
|---|---|
| Enrichment, druggability, network | \|Z\| > 3 (10,401 gene–tissue records; 9,397 Entrez-mappable) |
| PPI, novel-vs-known | \|Z\| > 4 (1,332 genes) |
| Trait network inclusion | ≥ 50 significant tissue–trait records per trait → 29 traits |

---

## Stage 03 — Post-GWAS characterisation

**09_trait_network.R / 10_trait_jaccard.R** — pairwise Jaccard coefficient between the
significant gene sets of two traits; edges at Jaccard ≥ 0.10.
Result: 29 traits, **148 edges, four components (22 / 3 / 2 / 2)**.
Sensitivity: 0.05 → 230 edges / 4 components; 0.15 → 94 edges / 5 components.
GWA de-duplication: 18 traits, **54 edges, components 13 / 2 / 2 / 1**.

**11_export_trait_network.R** writes node geometry for Cytoscape; Fig. 2B is a manual
Cytoscape export from that file (see `docs/known_gaps.md`).

**12_tissue_gene_heatmap.R** — gene × trait × tissue heatmap (Fig. 2C).

**13/14 — pathway enrichment** — hypergeometric test with Benjamini–Hochberg correction;
KEGG (primary), GO BP and MSigDB Hallmark (secondary). Top terms: cholesterol metabolism,
efferocytosis, cadherin signalling.

**15_ppi_network.R** — STRING v12 physical links, combined score ≥ 700, on the |Z| > 4 set;
Louvain modules and degree/betweenness hubs (APOE, APOB).

**16_novel_vs_known.R** — |Z| > 4 genes against targets of ATC class C drugs → Table S2.

**17_druggability.R** — disease genes ∩ ChEMBL targets (pChEMBL ≥ 6):
**2,087 / 9,397 = 22.2%**; of these, **110** are targets of established cardiovascular drugs,
i.e. **94.7%** have no known cardiovascular drug target.

**18_cross_tissue_sharing.R** — tissues per gene; 28% tissue-specific, 13% pleiotropic.

**20_tissue_top_genes.R** — top 50 genes by |Z| in each of the 49 tissues, annotated with
Open Targets and a PubMed literature search → Table 2 and Table S7a–c.

**21_sankey_data.R** — aggregates trait → pathway → gene → tissue → drug counts for Fig. 8.

---

## Stage 04 — Genetic validation

**22_mendelian_randomization.R** — two-sample MR with cis-pQTL instruments, LD clumping
(r² < 0.001 vs 1000G EUR), IVW as primary estimate plus MR-Egger, weighted median and
leave-one-out. F-statistics reported per instrument (Table S9a–c; Fig. 4A).

**23_colocalization.R** — `coloc.abf`, default priors (p1 = p2 = 1e-4, p12 = 1e-5),
case–control trait with s = 60,801 / 184,305.
Key results: SORT1/CELSR2/PSRC1 in liver **PP.H4 = 0.998** (rs12740374);
PHACTR1 in artery **PP.H4 = 1.000** (rs9349379).

**24_smr.sh / 25_smr_summary.R** — SMR v1.3.1 against GTEx v8 BESD, 1000G EUR reference,
cis-eQTL P < 5e-8, **HEIDI P > 0.01**. Liver: 2,473 probes tested, **4 genes retained**
(SORT1, PSRC1, CELSR2, ABO). Artery: 8,036 probes tested, **7 genes retained**
(PHACTR1, NBEAL1, MRAS, ATP2B1, IL6R, MORF4L1, ICA1L) — see `known_gaps.md` for the
manuscript's "nine" count.

**26_magma.sh** — MAGMA v1.10, 5 kb upstream / 1 kb downstream annotation, 1000G EUR LD.
**18,286 genes tested, 53 Bonferroni-significant (P < 2.73e-6)**.

**27_postgwas_evidence_table.R** — combines coloc, SMR and MAGMA per gene → Table S10.

---

## Stage 05 — Drug reversal

**28_drug_target_map.R** — standardises compound names, matches LINCS InChIKeys to ChEMBL 37
`compound_structures`, then to `drug_mechanism` / `target_dictionary` gene symbols.

**29_split_lincs_matrix.py** — splits the 473,647 × 12,328 MODZ matrix into 5,000-signature
chunks for streaming.

**30_reversal_scoring.R** — per tissue, builds the GWAS Z-score vector mapped to the 978
Landmark genes, keeps genes with |Z| > 2 (relaxing to 1.5 if fewer than 30), and computes
Pearson and Spearman correlation for every signature. Ranks are averaged, and the top 100
per tissue–trait combination are retained.

**31_reversal_ranking.R** — counts top-100 appearances across all 1,862 combinations.
**13,241 compounds** have at least one occurrence (out of **19,811** trt_cp compounds in the
Level 5 matrix). Top compounds: vorinostat 568, wortmannin 364, sirolimus 205, curcumin 142,
estradiol 133, genistein 119, sulforaphane 88, lovastatin 81, tretinoin 80, daunorubicin 73,
troglitazone 73.

> The `ks`-based four-method ranking in the legacy `all_drug_ranking_full.csv` is **superseded**;
> the paper uses the two-method (Pearson + Spearman) ranking only.

---

## Stage 06 — Drug downstream

**32_dtsea.R** — DTSEA: disease genes propagated over the STRING PPI network, scored against
each drug's target set; normalised enrichment score (NES) per drug and tissue.

**36_atc_enrichment.R** — Fisher test of ATC level-1 classes among top-200 candidates vs all
LINCS compounds. Signal is in **class L (antitumour/immunomodulatory), OR ≈ 5, P_adj = 5e-4**,
not class C — the basis of the repurposing argument.

**37_known_drug_validation.R** — 38 established cardiovascular drugs as a positive control;
36 have at least one top-100 occurrence, 22 (61.1%) in the top 10%.

**39_ctd_validation.R** — CTD therapeutic evidence: 35 / 200 candidates (17.5%) vs 10.7%
background, **Fisher OR = 1.76, P = 0.003**.

**40_consensus_ranking.R** — three independent dimensions (reversal count, DTSEA NES, CTD
therapeutic records; pairwise correlation < 0.2) → **11 final candidates**, Table 3 / Table S18.

**41/42** — two deliberate negative controls: candidate targets are **not** enriched for
disease genes (1.05×, P = 0.34), and no candidate is tissue-restricted. Both are reported as
limitations.

---

## Stage 07 — Independent validation

**43_faers.py** — openFDA `drug/event` queries, ROR with 95% CI.
vorinostat / torsade de pointes: **34 reports, ROR 42.9 (30.6-60.3)**.

**44_docking.sh** — AutoDock Vina 1.2, receptor from PDB (protein ATOM records only), pocket
centre = centroid of the co-crystal ligand, ligand from PubChem 3D SDF with obabel/meeko.
Eight drug–target pairs, **−6.78 to −10.27 kcal/mol**.

**45_redocking_rmsd.py** — heavy-atom RMSD between the top pose and the crystal pose;
**5 / 7 pass at < 2 Å** (PPARγ 2.96 Å and FKBP12 7.48 Å fail).

**46_virtual_screening.py** — 2,473 approved drugs docked into the PPARγ LBD after salt
stripping and InChIKey de-duplication → **2,345 parents (94.8%)**.

**47_tzd_enrichment.R** — one-sided Mann–Whitney of the three thiazolidinediones vs the rest;
**P = 0.026** (troglitazone rank 127, rosiglitazone 419, pioglitazone 700 of 2,345).

**48/49** — negative analyses kept for transparency: GEO expression-signature reversal and the
label-permutation null. Neither is reported as a positive finding.

---

## Stage 08 — Figures

All main figures are generated by `08_figures/`; `09_manuscript/` assembles them into a single
PDF and builds the two additional files in the format required by *Journal of Translational
Medicine* (figures one page each with legends; tables one sheet each with a title row and a
frozen header row).
