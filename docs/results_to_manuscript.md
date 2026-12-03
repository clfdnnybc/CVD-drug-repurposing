# Results → manuscript map

Every quantitative claim in the paper, the file that contains it, the script that produces it,
and the verification status.

Status legend: **verified** = recomputed from the archived data during repository assembly;
**consistent** = the archived table/report agrees with the text; **check** = the text and the
archived output do not agree (see `known_gaps.md`).

---

## Study design

| Claim | Value | Script | Source file | Status |
|---|---|---|---|---|
| Cardiovascular GWAS | 38 | `01_gwas/01` | `data/gwas_manifest.tsv` | verified |
| GTEx tissues | 49 | `02_twas/04` | model directory | verified |
| Tissue–trait association tables | 1,862 | `02_twas/04` | — | verified |
| Genes tested | 22,345 | `02_twas/06` | `df_combined.rds` | verified |

## TWAS

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| TWAS-implicated genes (q < 0.05) | **947** | `02_twas/07` | recomputed 2025-12-03 | verified |
| Disease genes (\|Z\| > 3) | 10,401 records; 9,397 Entrez | `02_twas/07` | `df_combined.rds` | verified |
| High-confidence genes (\|Z\| > 4) | 1,332 | `03_postgwas/16` | `novel_vs_known.csv` | consistent |
| ieu-a-7 (GWAS16) TWAS genes | 227 | `07_validation` overlap run | recomputed | verified |

## Trait network

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| Traits in network | 29 (≥ 50 records) | `03_postgwas/09` | `trait_network_jaccard.txt` | verified |
| Edges (Jaccard ≥ 0.10) | 148 | `03_postgwas/09` | same | verified |
| Connected components | 22 / 3 / 2 / 2 | `03_postgwas/09` | same | verified |
| De-duplicated network | 18 traits, 54 edges, 13/2/2/1 | `08_figures/59` | author's project notes (recomputed) | consistent |
| Jaccard sensitivity | 0.05 → 230 edges; 0.15 → 94 edges | — | author's project notes (2026-11-15) | consistent |

## Druggability

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| Druggable disease genes | 2,087 | `03_postgwas/17` | `druggable_disease_genes.csv` (2,087 rows) | verified |
| Druggable fraction | 22.2% (2,087 / 9,397) | same | same | verified |
| Known cardiovascular targets | 110 | same | `03_postgwas/17b_druggability_figure.R` | consistent |
| Genes without a known CV target | 94.7% | same | same | verified |

## Genetic validation

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| MAGMA genes tested | 18,286 | `04_genetic_validation/26` | `magma/step2.genes.out` | verified |
| MAGMA Bonferroni threshold | 2.73e-06 | same | same | verified |
| MAGMA significant genes | 53 | same | same | verified |
| TWAS ∩ MAGMA overlap | 175 / 198 = 88.4% | `04_genetic_validation/27b_twas_postgwas_overlap.R` | recomputed 2025-12-03 | verified |
| Enrichment over background | 9.48× (background 9.3%) | same | same | verified |
| Fisher OR / P | 74.1 / 7.78e-149 | same | same | verified |
| Coloc SORT1/CELSR2/PSRC1 (liver) | PP.H4 = 0.998 (rs12740374) | `04_genetic_validation/23` | `coloc_liver_results.csv` | verified |
| Coloc PHACTR1 (artery) | PP.H4 = 1.000 (rs9349379) | same | `coloc_artery_results.csv` | verified |
| SMR probes tested | liver 2,473; artery 8,036 | `04_genetic_validation/24` | `*.smr` row counts | verified |
| SMR genes retained, liver | 4 (SORT1, PSRC1, CELSR2, ABO) | `04_genetic_validation/25` | `TableS10` | verified |
| SMR genes retained, artery | **text: 9; data: 7** | same | `TableS10` | **check** |

## Drug reversal

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| LINCS signatures | 473,647 (205,034 trt_cp) | `05_drug_reversal/29` | GSE92742 metadata | verified |
| trt_cp compounds | 19,811 | same | `pert_info.txt` | verified |
| Compounds with ≥ 1 top-100 hit | 13,241 | `05_drug_reversal/31` | `TableS11` (13,241 rows) | verified |
| vorinostat / wortmannin / sirolimus | 568 / 364 / 205 | same | `candidate_final_ranking_2stage.csv` | verified |
| Known CV drugs with a hit | 36 / 38 | `06_drug_downstream/37` | `TableS12` | consistent |
| Known CV drugs in top 10% | 22 (61.1%) | same | same | consistent |

## Drug downstream

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| ATC enrichment | class L, OR ≈ 5, P_adj = 5e-4 | `06_drug_downstream/36` | `TableS14` | consistent |
| Candidates without CV indication | 7 / 11 | `06_drug_downstream/38` | `TableS15` | verified |
| CTD therapeutic evidence | 32 / 200 (16.0%) vs 10.7% | `06_drug_downstream/39` | `TableS17` | verified (re-run 2025-12-03) |
| CTD Fisher OR / P | 1.58 / 0.0152 | same | same | verified |
| Final candidates | 11 | `06_drug_downstream/40` | `TableS18`, Table 3 | verified |
| Target–disease enrichment | 1.05×, P = 0.34 (negative) | `06_drug_downstream/41` | `TableS19` | consistent |

## Independent validation

| Claim | Value | Script | Source | Status |
|---|---|---|---|---|
| FAERS reports screened | 21,053,772 | `07_validation/43` | `faers.log` | verified |
| vorinostat / TdP | 34 reports, ROR 42.95 (30.59-60.32) | same | `faers_cv_signals.csv` | verified |
| Docking affinities | −6.78 to −10.27 kcal/mol | `07_validation/44` | `final_docking.tsv` | verified |
| Re-docking passes | 5 / 7 | `07_validation/45` | `TableS16b` | verified |
| Re-docking failures | text: 2.96 / 7.48 Å; table: 5.38 / 8.33 Å | same | `TableS16b`, `retry_fkbp12.log` | **check** |
| Virtual screen library | 2,473 parents, 2,345 docked (94.8%) | `07_validation/46` | `vs_pparg_ranked.tsv` (2,345) | verified |
| TZD enrichment | P = 0.02625 | `07_validation/47` | recomputed 2025-12-03 | verified |
| TZD percentile | troglitazone 5.4, rosiglitazone 17.9, pioglitazone 29.9 | same | `vs_pparg_ranked.tsv` | verified |

## Figures

| Figure | Content | Script | Status |
|---|---|---|---|
| Fig. 1 | workflow | `08_figures/fig1_workflow.dot` + `make_fig1.sh` | verified |
| Fig. 2A | trait clustering | `08_figures/50` | verified |
| Fig. 2B | trait network | Cytoscape export from `03_postgwas/11` | manual step |
| Fig. 2C | gene–trait heatmap | `03_postgwas/12` | parameters differ (see gaps) |
| Fig. 3A | PPI network | `03_postgwas/15` | verified |
| Fig. 3B | KEGG dot plot | `03_postgwas/14` | verified |
| Fig. 4A | MR forest | `08_figures/53` | verified |
| Fig. 4B | tissue expression | `04_genetic_validation` tissue expression | verified |
| Fig. 5A-C | reversal ranking | `05_drug_reversal/31`, `06_drug_downstream/37` | verified |
| Fig. 6A-C | ATC / indication / target pathways | `06_drug_downstream/33,36,38` | verified |
| Fig. 7A-B | CTD / consensus | `06_drug_downstream/39,40` | verified |
| Fig. 8 | Sankey | `03_postgwas/21` + `08_figures/58` | verified |
