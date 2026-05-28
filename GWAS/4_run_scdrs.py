#!/usr/bin/env python3
"""
Run scDRS scoring on Human Atlas single-cell data.
Computes per-cell disease relevance scores using MAGMA-derived gene sets.

Usage: python 4_run_scdrs.py --disease ALS
"""

import os
import sys
import argparse
import numpy as np
import pandas as pd
import scanpy as sc
import scdrs

GWAS_DIR = "<BASE_DIR>/GWAS"
ATLAS_H5AD = "<BASE_DIR>/single_cell/ATLAS_Human/ATLAS_Results/scanvi_run_2025-12-21_14-06-40/results/scanvi_adata_subset.h5ad"
SHEET_URL = "https://docs.google.com/spreadsheets/d/1d3GcedHmIl6b_IjxPMwwHBzQogQSLqU7hKl5mMtC_Xs/edit"

sys.path.append("<BASE_DIR>/single_cell/data_precessing")
from read_google_sheet_simple import read_google_sheet_simple


def load_metadata():
    """Load metadata from Google Sheet with caching."""
    cache_file = f"{GWAS_DIR}/intermediate/meta_cache.csv"
    if os.path.exists(cache_file):
        print("Loading metadata from cache...")
        meta = pd.read_csv(cache_file)
    else:
        print("Fetching metadata from Google Sheet...")
        meta = read_google_sheet_simple(SHEET_URL, "scRNAseq data for ssKIND")
        if meta is not None:
            os.makedirs(f"{GWAS_DIR}/intermediate", exist_ok=True)
            meta.to_csv(cache_file, index=False)
        else:
            raise RuntimeError("Failed to fetch metadata from Google Sheet")

    keep = ["Dataset_id", "Disease_consistent", "brain_region_level3", "Sex", "Age_bin_clean"]
    available = [c for c in keep if c in meta.columns]
    meta = meta[available].drop_duplicates("Dataset_id")
    print(f"Metadata: {len(meta)} datasets, columns: {list(meta.columns)}")
    return meta


def load_adata(meta):
    """Load h5ad and merge metadata."""
    print(f"Loading h5ad: {ATLAS_H5AD}")
    adata = sc.read_h5ad(ATLAS_H5AD)
    print(f"  Shape: {adata.shape}")
    print(f"  Obs columns: {list(adata.obs.columns)}")

    # Merge metadata
    adata.obs = adata.obs.reset_index().merge(
        meta, on="Dataset_id", how="left"
    ).set_index(adata.obs.index.name or "index")

    # Check merge
    n_merged = adata.obs["brain_region_level3"].notna().sum()
    print(f"  Metadata merged: {n_merged:,}/{adata.n_obs:,} cells with brain_region_level3")

    return adata


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--disease", default="ALS")
    parser.add_argument("--n-ctrl", type=int, default=1000,
                        help="Number of control gene sets for permutation testing")
    args = parser.parse_args()

    disease = args.disease
    gs_file = f"{GWAS_DIR}/gs_files/{disease}.gs"
    out_dir = f"{GWAS_DIR}/intermediate/{disease}"
    os.makedirs(out_dir, exist_ok=True)

    print(f"=== scDRS scoring for {disease} ===")

    # Check gs file exists
    if not os.path.exists(gs_file):
        raise FileNotFoundError(
            f"Gene set file not found: {gs_file}\n"
            "Please run 3_run_magma.sh first"
        )

    # Load gene set
    print(f"\nLoading gene set: {gs_file}")
    gs_dict = scdrs.util.load_gs(gs_file)
    print(f"  Traits: {list(gs_dict.keys())}")
    for trait, (genes, weights) in gs_dict.items():
        print(f"  {trait}: {len(genes)} genes")

    # Load metadata
    print("\nLoading metadata...")
    meta = load_metadata()

    # Load adata
    print("\nLoading single-cell data...")
    adata = load_adata(meta)

    # Use raw counts if available, else use X
    if adata.raw is not None:
        print("Using adata.raw for scDRS")
        adata_use = adata.raw.to_adata()
        adata_use.obsm = adata.obsm
        adata_use.obs = adata.obs
    else:
        print("Using adata.X for scDRS (no raw layer found)")
        adata_use = adata

    # Build covariate matrix (n_counts as covariate to control for library size)
    print("\nBuilding covariates...")
    cov_df = pd.DataFrame(index=adata_use.obs_names)
    if "total_counts" in adata_use.obs.columns:
        cov_df["log_n_counts"] = np.log1p(adata_use.obs["total_counts"].values)
    else:
        cov_df["log_n_counts"] = np.log1p(np.asarray(adata_use.X.sum(axis=1)).flatten())

    # Preprocess for scDRS
    print("\nPreprocessing for scDRS...")
    scdrs.preprocess(adata_use, cov=cov_df, n_mean_bin=20, n_var_bin=20, copy=False)

    # Compute scDRS scores
    print(f"\nComputing scDRS scores (n_ctrl={args.n_ctrl})...")
    score_dict = scdrs.score_cell(
        data=adata_use,
        gene_list=list(gs_dict[disease][0]),
        gene_weight=list(gs_dict[disease][1]),
        ctrl_match_key="mean_var",
        n_ctrl=args.n_ctrl,
        weight_opt="vs",
        return_ctrl_raw_score=False,
        return_ctrl_norm_score=True,
        verbose=True,
    )

    # score_dict contains per-trait DataFrames with columns:
    # raw_score, norm_score, mc_pval, pval, nlog10_pval, zscore
    score_df = score_dict  # already a DataFrame for single trait

    # Add metadata to scores
    score_df = score_df.join(
        adata_use.obs[["cell_type", "brain_region_level3", "Disease_consistent"]],
        how="left"
    )

    # Save
    score_file = f"{out_dir}/{disease}_scdrs_scores.csv"
    score_df.to_csv(score_file)
    print(f"\nSaved scores: {score_file}")
    print(f"  Shape: {score_df.shape}")
    print(f"  Score stats:\n{score_df['norm_score'].describe()}")

    # Also save adata.obsm UMAP coordinates + scores for plotting
    if "X_umap" in adata.obsm:
        umap_df = pd.DataFrame(
            adata.obsm["X_umap"],
            index=adata.obs_names,
            columns=["UMAP1", "UMAP2"]
        )
        umap_df[f"{disease}_norm_score"] = score_df["norm_score"]
        umap_df[f"{disease}_zscore"] = score_df["zscore"]
        umap_df[f"{disease}_pval"] = score_df["pval"]
        umap_df = umap_df.join(
            adata.obs[["cell_type", "brain_region_level3", "Disease_consistent"]]
        )
        umap_file = f"{out_dir}/{disease}_umap_scores.csv"
        umap_df.to_csv(umap_file)
        print(f"Saved UMAP+scores: {umap_file}")

    print(f"\n=== Done: {disease} scDRS complete ===")


if __name__ == "__main__":
    main()
