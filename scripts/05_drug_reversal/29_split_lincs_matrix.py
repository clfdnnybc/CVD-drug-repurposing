#!/usr/bin/env python3
""" 05 Drug reversal | Split the LINCS Level 5 matrix into chunks

Purpose : Chunk the 473,647 x 12,328 MODZ matrix for streaming.
Inputs  : GSE92742 Level 5 gctx
Outputs : lincs_splits/*.npy + id files
Paper   : Methods 2.6
Origin  : author's original analysis script (output/drug/split.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

import h5py
import numpy as np
import os
from tqdm import tqdm

file_path = LINCS_GCTX
output_dir = LINCS_SPLITS
os.makedirs(output_dir, exist_ok=True)

# Number of drugs (rows) contained in each sub-file
chunk_size = 5000   # adjustable; 3000-10000 recommended, to keep the total number of files between 50 and 150

with h5py.File(file_path, 'r') as f:
    matrix = f['0/DATA/0/matrix']
    n_drugs, n_genes = matrix.shape  # (473647, 12328)
    print(f"Matrix shape: {n_drugs} drugs × {n_genes} genes")

    # Read gene IDs (/0/META/ROW/id)
    gene_ids_raw = f['0/META/ROW/id'][:]
    if gene_ids_raw.dtype.kind in ('S', 'U'):
        gene_ids = [x.decode('utf-8') for x in gene_ids_raw]
    else:
        gene_ids = [str(x) for x in gene_ids_raw]
    print("Gene ID examples (first 5):", gene_ids[:5])

    # Read drug IDs (/0/META/COL/id)
    drug_ids_raw = f['0/META/COL/id'][:]
    if drug_ids_raw.dtype.kind in ('S', 'U'):
        drug_ids = [x.decode('utf-8') for x in drug_ids_raw]
    else:
        drug_ids = [str(x) for x in drug_ids_raw]
    print("Drug ID examples (first 5):", drug_ids[:5])

    # Save in chunks (split along rows)
    n_chunks = (n_drugs + chunk_size - 1) // chunk_size
    print(f"Will split into {n_chunks} files, at most {chunk_size} drugs per chunk")

    for i in tqdm(range(n_chunks)):
        start = i * chunk_size
        end = min((i+1) * chunk_size, n_drugs)
        # Read a data block (row slice)
        block_data = matrix[start:end, :]   # shape: (actual number of drugs, n_genes)
        out_file = os.path.join(output_dir, f"drug_chunk_{i+1:04d}.npy")
        np.save(out_file, block_data)
        # Also save the drug ID subset for this chunk, for later matching
        drug_ids_subset = drug_ids[start:end]
        txt_file = os.path.join(output_dir, f"drug_chunk_{i+1:04d}_ids.txt")
        with open(txt_file, "w") as f_id:
            f_id.write("\n".join(drug_ids_subset))

    # Save the full gene list for GWAS matching
    with open(os.path.join(output_dir, "gene_ids.txt"), "w") as f_gene:
        f_gene.write("\n".join(gene_ids))

print("Splitting complete!")
