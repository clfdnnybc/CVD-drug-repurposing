"""Project paths for the Python scripts — counterpart of config/config.R.

Import from any script with:

    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "config"))
    from paths import ROOT, DATA, EXT, DERIVED, RESULTS
"""

import os

ROOT = os.path.abspath(os.environ.get("CVD_ROOT", os.path.join(os.path.dirname(__file__), "..")))
DATA = os.path.abspath(os.environ.get("CVD_DATA", os.path.join(ROOT, "data")))
EXT = os.path.join(DATA, "external")
DERIVED = os.path.join(DATA, "derived")
RESULTS = os.path.join(ROOT, "results")
TABLES = os.path.join(RESULTS, "tables")
FIGURES = os.path.join(RESULTS, "figures")
LOGS = os.path.join(RESULTS, "logs")

# External resources
LINCS_GCTX = os.path.join(EXT, "LINCS", "GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx")
LINCS_GENE_INFO = os.path.join(EXT, "LINCS", "GSE92742_Broad_LINCS_gene_info.txt")
LINCS_PERT_INFO = os.path.join(EXT, "LINCS", "GSE92742_Broad_LINCS_pert_info.txt")
LINCS_SIG_MAP = os.path.join(EXT, "LINCS", "mapping.txt")
LINCS_SPLITS = os.path.join(DERIVED, "lincs_splits")
CHEMBL_DB = os.path.join(EXT, "chembl", "chembl_37.db")
STRING_ALIASES = os.path.join(EXT, "STRING", "9606.protein.aliases.v12.0.txt")
STRING_LINKS = os.path.join(EXT, "STRING", "9606.protein.physical.links.v12.0.txt")
CTD_CHEM_DIS = os.path.join(EXT, "CTD", "CTD_chemicals_diseases.tsv")
CTD_CHEM_GENE = os.path.join(EXT, "CTD", "CTD_chem_gene_ixns.tsv")
GTEX_TPM = os.path.join(EXT, "GTEx_v8", "GTEx_v8_gene_median_tpm.gct.gz")

# Docking tools live in a dedicated conda environment (see env/environment.yml)
DOCK_ENV = os.environ.get("DOCK_ENV", os.path.expanduser("~/miniconda3/envs/dock"))
VINA = os.path.join(DOCK_ENV, "bin", "vina")
OBABEL = os.path.join(DOCK_ENV, "bin", "obabel")
PYTHON = os.path.join(DOCK_ENV, "bin", "python")

# Derived
DF_COMBINED = os.path.join(DERIVED, "df_combined.rds")
ENS2ENTREZ = os.path.join(DERIVED, "ensembl_to_entrez.csv")

for _d in (DERIVED, TABLES, FIGURES, LOGS):
    os.makedirs(_d, exist_ok=True)
