# Data sources

Nothing under `data/external/` or `data/derived/` is tracked by git. This page lists every
input, the version used, and how to obtain it.

Set `CVD_DATA` to the directory that contains `external/` and `derived/`:

```bash
export CVD_DATA=/path/to/bulk_data
```

---

## 1. Inputs tracked in the repository

| File | Content |
|---|---|
| `gwas_manifest.tsv` | The 38 cardiovascular GWAS: trait label, OpenGWAS ID, phenotype, author, year, case/control counts, URL. Backs Table 1 and Table S1. |
| `trait_categories.csv` | Simplified trait labels used in every figure. |
| `tissue_names.csv` | GTEx tissue display names. |
| `cv_tissues_12.csv` | The 12 cardiovascular-relevant tissues (`AS, AV, AG, AAo, AC, AT, HAA, HLV, Liv, Pan, Thy, WB`). |

---

## 2. External resources (`data/external/`)

| Resource | Version | Files expected | Source |
|---|---|---|---|
| GTEx v8 MASHR eQTL models | v8 | `GTEx_v8/models/eqtl/mashr/mashr_<Tissue>.db` + `.txt.gz` covariance | https://predictdb.org (GTEx v8, MASHR) |
| GTEx median TPM | v8 | `GTEx_v8/GTEx_v8_gene_median_tpm.gct.gz` | https://gtexportal.org/home/downloads/adult-gtex/bulk-tex |
| LINCS L1000 Level 5 | GSE92742 | `LINCS/GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742 |
| LINCS gene / perturbagen info | GSE92742 | `GSE92742_Broad_LINCS_gene_info.txt`, `GSE92742_Broad_LINCS_pert_info.txt`, `mapping.txt` | same GSE92742 supplementary files |
| ChEMBL | 37 | `chembl/chembl_37.db` (SQLite) | https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/ |
| STRING | v12.0 | `STRING/9606.protein.aliases.v12.0.txt`, `9606.protein.physical.links.v12.0.txt` | https://string-db.org/cgi/download |
| 1000 Genomes EUR | phase 3 | `1000G/g1000_eur.{bed,bim,fam}`, `variant_metadata.txt.gz` | https://ctg.cncr.nl/software/MAGMA/ref_data |
| Liftover chain | hg19→hg38 | `liftover/hg19ToHg38.over.chain.gz` | https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/ |
| GTEx v8 BESD (SMR) | v8 | `GTEx_v8_BESD/<Tissue>/<Tissue>.{besd,esi,epi}` | https://yanglab.westlake.edu.cn/software/smr/#DataResource |
| MAGMA reference | v1.10 | `refgene_hg19.protein.gene.loc` | https://ctg.cncr.nl/software/MAGMA |
| CTD | 2024 | `CTD/CTD_chemicals_diseases.tsv`, `CTD/CTD_chem_gene_ixns.tsv` | https://ctdbase.org/downloads/ |
| MSigDB Hallmark | v2023.2 | `MSigDB/h.all.v2023.2.Hs.symbols.gmt` | https://www.gsea-msigdb.org |
| KEGG | release 2023 | `KEGG/kegg_link_hsa_pathway.txt`, `kegg_pathway_names.txt` | https://www.genome.jp/kegg/ |
| Open Targets Platform | 23.12 | prior cardiovascular evidence for tissue-prioritised genes | https://platform.opentargets.org |
| PDB structures | — | `1ERE, 4LXZ, 1FAP, 1T7R, 1HWK, 2PRG, 4DM8, 5G5J` | https://www.rcsb.org |
| FAERS | via openFDA | queried through `https://api.fda.gov/drug/event.json` | https://open.fda.gov |

---

## 3. Derived objects (`data/derived/`)

| File | Built by | Size (approx.) |
|---|---|---|
| `df_combined.rds` | `02_twas/06_merge_results.R` | ~1.1 GB |
| `df_significant.rds` | `02_twas/07_fdr_significant_genes.R` | ~200 MB |
| `ensembl_to_entrez.csv` | `02_twas/08_ensembl_to_entrez.R` | < 1 MB |
| `lincs_splits/drug_chunk_*.npy` | `05_drug_reversal/29_split_lincs_matrix.py` | ~20 GB |
| `chembl_activities_target.csv` | `05_drug_reversal/28_drug_target_map.R` | ~20 MB |
| `dtsea_all_results_combined.csv` | `06_drug_downstream/32_dtsea.R` | ~50 MB |
| `dtsea_merged_results/*.csv` | `06_drug_downstream/32_dtsea.R` | ~10 MB |

`data/derived/` is reproducible from the scripts; `data/external/` is not and must be downloaded.

---

## 4. GWAS identifiers

The 38 datasets are listed in `gwas_manifest.tsv`. Their duplicate groups (D1–D11) and the
non-redundant subset (25 datasets) follow the curation described in Methods 2.1 and are also
recorded in Table S1.
