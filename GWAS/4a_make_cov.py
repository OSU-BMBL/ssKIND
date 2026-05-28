#!/usr/bin/env python3
"""
Generate covariate file for scDRS (log total counts per cell).
scDRS cov format: cell barcode as index, covariates as columns.
"""

import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc

GWAS_DIR  = "<BASE_DIR>/GWAS"
ATLAS_H5AD = f"{GWAS_DIR}/intermediate/adata_with_meta.h5ad"  # created by 4b_prep_adata.py
COV_FILE  = f"{GWAS_DIR}/intermediate/cov_file.tsv"

os.makedirs(f"{GWAS_DIR}/intermediate", exist_ok=True)

print("Loading h5ad to build covariate file...")
adata = sc.read_h5ad(ATLAS_H5AD)
print(f"  Shape: {adata.shape}")

cov_df = pd.DataFrame(index=adata.obs_names)
if "total_counts" in adata.obs.columns:
    cov_df["log_n_counts"] = np.log1p(adata.obs["total_counts"].values)
    print("  Using obs['total_counts']")
else:
    counts = np.asarray(adata.X.sum(axis=1)).flatten()
    cov_df["log_n_counts"] = np.log1p(counts)
    print("  Computed from adata.X.sum(axis=1)")

# scDRS cov file: first column is 'index' (cell barcodes), rest are covariates
cov_df.index.name = "index"
cov_df.to_csv(COV_FILE, sep="\t")
print(f"Saved covariate file: {COV_FILE}  ({len(cov_df)} cells)")
print(cov_df.describe())
