#!/usr/bin/env python3
"""
Post-process scDRS output:
- Read .score.gz files from scDRS compute-score
- Merge with cell metadata (cell_type, brain_region, UMAP coords)
- Save combined CSV for plotting notebook

Usage: python 4c_postprocess.py --disease ALS
"""

import os
import argparse
import numpy as np
import pandas as pd
import scanpy as sc

GWAS_DIR = "<BASE_DIR>/GWAS"
ADATA_WITH_META = f"{GWAS_DIR}/intermediate/adata_with_meta.h5ad"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--disease", default="ALS")
    args = parser.parse_args()

    disease = args.disease
    score_dir = f"{GWAS_DIR}/intermediate/{disease}"

    print(f"=== Post-processing scDRS output for {disease} ===")

    # Read scDRS score file: <trait>.score.gz
    # Format: cell_id, raw_score, norm_score, mc_pval, pval, nlog10_pval, zscore, ...
    score_file = f"{score_dir}/{disease}.score.gz"
    if not os.path.exists(score_file):
        raise FileNotFoundError(
            f"Score file not found: {score_file}\n"
            "Run scDRS compute-score first."
        )

    print(f"Reading scores: {score_file}")
    score_df = pd.read_csv(score_file, sep="\t", index_col=0)
    print(f"  Shape: {score_df.shape}")
    print(f"  Columns: {list(score_df.columns)}")

    # Load adata for metadata and UMAP
    print(f"\nLoading adata: {ADATA_WITH_META}")
    adata = sc.read_h5ad(ADATA_WITH_META)

    # Merge metadata
    meta_cols = ["cell_type", "brain_region_level3", "Disease_consistent"]
    available_meta = [c for c in meta_cols if c in adata.obs.columns]
    meta_df = adata.obs[available_meta].copy()

    combined = score_df.join(meta_df, how="left")

    # Add UMAP coordinates
    if "X_umap" in adata.obsm:
        umap = pd.DataFrame(
            adata.obsm["X_umap"],
            index=adata.obs_names,
            columns=["UMAP1", "UMAP2"]
        )
        combined = combined.join(umap, how="left")
        print(f"  UMAP coordinates added")

    # Summary
    print(f"\nFinal combined shape: {combined.shape}")
    print(f"Score stats (norm_score):\n{combined['norm_score'].describe()}")
    n_sig = (combined["pval"] < 0.05).sum()
    print(f"Significant cells (pval<0.05): {n_sig:,} / {len(combined):,} ({100*n_sig/len(combined):.1f}%)")

    # Save
    out_file = f"{score_dir}/{disease}_combined.csv"
    combined.to_csv(out_file)
    print(f"\nSaved: {out_file}")


if __name__ == "__main__":
    main()
