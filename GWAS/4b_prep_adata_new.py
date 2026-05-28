#!/usr/bin/env python3
"""
Prepare the new large h5ad (12M cells, already normalized) for scDRS.
- Loads scanvi_adata_counts_n40_s1.2_md0.5_clean.h5ad
- Ensures var_names are gene symbols (moves var['gene_symbols'] to var_names if needed)
- Merges Google Sheet metadata
- Writes cov_file.tsv (log total counts covariate)
- Saves intermediate/adata_with_meta_new.h5ad

Run on HPC (hugemem): needs ~500GB RAM for 12M cells.
"""

import os
import gc
import pandas as pd
import scanpy as sc
import numpy as np

GWAS_DIR = "<BASE_DIR>/GWAS"
ATLAS_H5AD = ("<BASE_DIR>/single_cell/ATLAS_Human/ATLAS_Results/"
              "scanvi_run_2025-12-21_14-06-40/results/scanvi_adata_counts_n40_s1.2_md0.5_clean.h5ad")
OUT_H5AD   = f"{GWAS_DIR}/intermediate/adata_with_meta_new.h5ad"
COV_FILE   = f"{GWAS_DIR}/intermediate/cov_file_new.tsv"
META_CACHE = f"{GWAS_DIR}/intermediate/meta_cache.csv"

os.makedirs(f"{GWAS_DIR}/intermediate", exist_ok=True)

# ---- 1. Load metadata ----
if os.path.exists(META_CACHE):
    print(f"Loading metadata from cache: {META_CACHE}")
    meta = pd.read_csv(META_CACHE)
else:
    print("Fetching metadata from Google Sheet...")
    sheet_id = "1d3GcedHmIl6b_IjxPMwwHBzQogQSLqU7hKl5mMtC_Xs"
    csv_url = (f"https://docs.google.com/spreadsheets/d/{sheet_id}"
               "/gviz/tq?tqx=out:csv&sheet=scRNAseq%20data%20for%20ssKIND")
    meta = pd.read_csv(csv_url)
    meta.to_csv(META_CACHE, index=False)
    print(f"Cached to: {META_CACHE}")

keep_cols = ["Dataset_id", "Disease_consistent", "brain_region_level3", "Sex", "Age_bin_clean"]
available = [c for c in keep_cols if c in meta.columns]
meta = meta[available].drop_duplicates("Dataset_id")
print(f"Metadata: {len(meta)} datasets, cols: {list(meta.columns)}")

# ---- 2. Load h5ad ----
print(f"\nLoading h5ad: {ATLAS_H5AD}")
print("(This may take several minutes for 12M cells)")
adata = sc.read_h5ad(ATLAS_H5AD)
print(f"  Shape: {adata.shape}")
print(f"  Obs columns: {list(adata.obs.columns)}")
print(f"  Var columns: {list(adata.var.columns)}")
print(f"  Obsm keys: {list(adata.obsm.keys())}")

# ---- 3. Fix var_names: ensure they are gene symbols ----
# The new h5ad stores symbols in var['gene_symbols'] column
if "gene_symbols" in adata.var.columns:
    print("\nSetting var_names from var['gene_symbols']")
    adata.var_names = adata.var["gene_symbols"].values
    adata.var_names_make_unique()
    print(f"  Example var_names: {list(adata.var_names[:5])}")
else:
    print(f"  var_names already set: {list(adata.var_names[:5])}")

# ---- 4. Merge metadata ----
print("\nMerging metadata...")
obs_with_meta = (
    adata.obs
    .reset_index()
    .rename(columns={"index": "_cell_id"})
    .merge(meta, on="Dataset_id", how="left")
    .set_index("_cell_id")
)
obs_with_meta.index.name = None
adata.obs = obs_with_meta

n_merged = adata.obs["brain_region_level3"].notna().sum()
print(f"  Merged: {n_merged:,}/{adata.n_obs:,} cells have brain_region metadata")

# ---- 5. Write covariate file (log total counts) ----
print("\nWriting covariate file...")
if "log1p_total_counts" in adata.obs.columns:
    log_counts = adata.obs["log1p_total_counts"]
elif "total_counts" in adata.obs.columns:
    log_counts = np.log1p(adata.obs["total_counts"])
else:
    # Compute from X (already normalized, but we can use sum as proxy)
    print("  Computing log total counts from X...")
    import scipy.sparse as sp
    if sp.issparse(adata.X):
        total = np.array(adata.X.sum(axis=1)).ravel()
    else:
        total = adata.X.sum(axis=1)
    log_counts = pd.Series(np.log1p(total), index=adata.obs_names)

cov_df = pd.DataFrame({"log_n_counts": log_counts}, index=adata.obs_names)
cov_df.index.name = "index"
cov_df.to_csv(COV_FILE, sep="\t")
print(f"  Saved: {COV_FILE}  ({len(cov_df):,} cells)")

# ---- 6. Save h5ad ----
print(f"\nSaving to: {OUT_H5AD}")
adata.write_h5ad(OUT_H5AD)
print(f"Done. Shape: {adata.shape}")
print(f"Obs columns: {list(adata.obs.columns)}")
