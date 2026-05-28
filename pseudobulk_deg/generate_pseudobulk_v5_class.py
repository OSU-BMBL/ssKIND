#!/usr/bin/env python3
"""
Step 1 V5-class: Pseudobulk aggregation — raw counts SUM, broad neuron classes.

Same as generate_pseudobulk_v4.py but aggregates by BROAD cell-type class
(Excitatory Neurons / Inhibitory Neurons) using the mapping in
celltype_global_config.yaml (human_cell_type_class section).

Only these two classes are computed; all other cell types are dropped.

Outputs:
  results/pseudobulk_expr_v5_class.parquet
  results/pseudobulk_meta_v5_class.parquet
  results/pseudobulk_nnonzero_v5_class.parquet

Step 2 (R): run edgeR DEG with the same run_limma_deg_v5_class.R script, pointing to
the _class parquet files.
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import yaml

warnings.filterwarnings("ignore")

TARGET_DISEASES  = ["AD", "ALS", "HD", "MS", "PD", "FTD"]
HEALTHY_LABEL    = "Healthy"
TARGET_CLASSES   = {"Excitatory Neurons", "Inhibitory Neurons"}

HGNC_URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
)

DEFAULT_CONFIG = (
    "<BASE_DIR>/celltype_global_config.yaml"
)


def _parse_args():
    p = argparse.ArgumentParser(
        description="Pseudobulk V5-class: broad neuron class aggregation"
    )
    p.add_argument(
        "--h5ad",
        default=(
            "<BASE_DIR>/single_cell/ATLAS_Human/"
            "ATLAS_Results/scanvi_run_2025-12-21_14-06-40/results/adata_raw_counts.h5ad"
        ),
    )
    p.add_argument("--sample-col",    default="Dataset_id")
    p.add_argument("--cell-type-col", default="cell_type")
    p.add_argument("--min-cells",     type=int, default=20)
    p.add_argument("--out-expr",      default="results/pseudobulk_expr_v5_class.parquet")
    p.add_argument("--out-meta",      default="results/pseudobulk_meta_v5_class.parquet")
    p.add_argument("--out-nz",        default="results/pseudobulk_nnonzero_v5_class.parquet")
    p.add_argument(
        "--pc-gene-cache",
        default="data/protein_coding_genes.txt",
    )
    p.add_argument("--celltype-config", default=DEFAULT_CONFIG)
    p.add_argument(
        "--sheet-url",
        default=(
            "https://docs.google.com/spreadsheets/d/"
            "1d3GcedHmIl6b_IjxPMwwHBzQogQSLqU7hKl5mMtC_Xs/edit?usp=sharing"
        ),
    )
    p.add_argument("--sheet-name",       default="scRNAseq_data_for_ssKIND")
    p.add_argument("--sheet-cache",      default="google_sheet_cache/ssKIND_scRNAseq_data.csv")
    p.add_argument(
        "--sheet-module-dir",
        default="<BASE_DIR>/single_cell/data_precessing",
    )
    return p.parse_args()


# ── Cell-type class mapping ───────────────────────────────────────────────────

def load_class_mapping(config_path: str) -> dict:
    """Load human_cell_type_class from celltype_global_config.yaml.
    Returns {cell_type: class_label} keeping only TARGET_CLASSES entries.
    """
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    mapping = cfg.get("human_cell_type_class", {})
    # Keep only mappings that resolve to a target class (drop None / other classes)
    filtered = {
        ct: cls
        for ct, cls in mapping.items()
        if cls in TARGET_CLASSES
    }
    print(f"  ✓ Class mapping loaded: {len(filtered)} cell types → "
          f"{sorted(set(filtered.values()))}")
    return filtered


# ── Protein-coding gene list ──────────────────────────────────────────────────

def load_protein_coding_genes(cache_path: str) -> set:
    cache = Path(cache_path)
    cache.parent.mkdir(parents=True, exist_ok=True)

    if cache.exists():
        print(f"  ✓ Loading protein-coding genes from cache: {cache}")
        genes = set(pd.read_csv(cache, header=None)[0].astype(str).tolist())
        print(f"  ✓ {len(genes):,} protein-coding genes")
        return genes

    print("  Downloading HGNC complete set...")
    import urllib.request
    tmp = cache.with_suffix(".tmp")
    urllib.request.urlretrieve(HGNC_URL, tmp)
    hgnc = pd.read_csv(tmp, sep="\t", low_memory=False)
    pc   = hgnc[hgnc["locus_type"] == "gene with protein product"]["symbol"].dropna()
    pc   = pc.astype(str).unique()
    print(f"  Protein-coding genes: {len(pc):,}")
    pd.Series(pc).to_csv(cache, index=False, header=False)
    tmp.unlink(missing_ok=True)
    print(f"  ✓ Cached to: {cache}")
    return set(pc.tolist())


# ── Metadata ──────────────────────────────────────────────────────────────────

def load_metadata(sheet_url, sheet_name, sheet_cache, module_dir):
    cache_path = Path(sheet_cache)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    sys.path.append(module_dir)
    from read_google_sheet_simple import read_google_sheet_to_csv
    meta = read_google_sheet_to_csv(sheet_url, sheet_name, str(cache_path))
    if "Dataset_id" not in meta.columns:
        raise RuntimeError(f"Google Sheet missing Dataset_id. Got: {list(meta.columns[:8])}")
    print(f"  ✓ Google Sheet: {len(meta)} rows")
    return meta


# ── Aggregation ───────────────────────────────────────────────────────────────

def create_pseudobulk_sum(adata, sample_col, class_col, min_cells=20):
    print(f"\n{'='*70}")
    print("Pseudobulk aggregation (raw counts SUM, broad neuron classes)")
    print(f"  Grouping by: [{sample_col}] × [{class_col}]")
    print(f"{'='*70}")

    X = adata.X
    if hasattr(X, "to_memory"):
        X = X.to_memory()
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    if not sp.isspmatrix_csr(X):
        X = X.tocsr()

    # Verify integer-like (raw counts)
    sample_vals = np.array(X[:100, :10].todense()).flatten()
    frac_int    = np.mean(sample_vals == np.round(sample_vals))
    if frac_int < 0.9:
        print(f"  ⚠ WARNING: only {frac_int:.1%} values are integers — may not be raw counts!")
    else:
        print(f"  ✓ Confirmed integer counts ({frac_int:.1%} integer)")

    density = X.nnz / (X.shape[0] * X.shape[1])
    print(f"  X: {X.shape}, nnz={X.nnz:,}, density={density:.3%}")

    meta_cols = [
        "Disease_consistent", "source_Studies", "Sex", "Age_bin_clean", "Pubmed_id",
        "brain_region_level1", "brain_region_level2", "brain_region_level3",
    ]
    obs_df = adata.obs[[sample_col, class_col]].copy()
    for col in meta_cols:
        if col in adata.obs.columns:
            obs_df[col] = adata.obs[col].values
    obs_df = obs_df.reset_index(drop=True)

    groups = obs_df.groupby([sample_col, class_col], sort=True)
    total  = len(groups)
    print(f"  Total potential units: {total}")

    pseudobulk_data = []
    nnonzero_data   = []
    sample_metadata = []
    skipped = 0

    for i, ((sample_id, cell_class), grp) in enumerate(groups, 1):
        n_cells = len(grp)
        if n_cells < min_cells:
            skipped += 1
            continue

        idx       = grp.index.values
        X_sub     = X[idx, :]
        sum_expr  = np.asarray(X_sub.sum(axis=0),     dtype=np.int32).flatten()
        n_nonzero = np.asarray((X_sub > 0).sum(axis=0), dtype=np.int32).flatten()

        pb_id     = f"{sample_id}||{cell_class}"
        meta_dict = {
            "Pseudobulk_id": pb_id,
            "Sample_id":     sample_id,
            "cell_type":     cell_class,   # keep column name 'cell_type' for R compat
            "n_cells":       n_cells,
        }
        first_row = grp.iloc[0]
        for col in meta_cols:
            if col in grp.columns:
                meta_dict[col] = first_row[col]

        pseudobulk_data.append(sum_expr)
        nnonzero_data.append(n_nonzero)
        sample_metadata.append(meta_dict)

        if i % 200 == 0 or i == total:
            print(f"  Progress: {i}/{total}", end="\r")

    print()
    print(f"  ✓ Done: {len(pseudobulk_data)} units (skipped {skipped} low-cell)")

    pb_ids  = [m["Pseudobulk_id"] for m in sample_metadata]
    expr_df = pd.DataFrame(
        np.array(pseudobulk_data, dtype=np.int32).T,
        index=adata.var_names,
        columns=pb_ids,
    )
    nz_df = pd.DataFrame(
        np.array(nnonzero_data, dtype=np.int32).T,
        index=adata.var_names,
        columns=pb_ids,
    )
    meta_df = pd.DataFrame(sample_metadata).set_index("Pseudobulk_id")
    return expr_df, nz_df, meta_df


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    args = _parse_args()

    print(f"\n{'='*70}")
    print("Step 1 V5-class: Pseudobulk aggregation (Excitatory / Inhibitory Neurons)")
    print(f"{'='*70}")
    print(f"  h5ad          : {args.h5ad}")
    print(f"  celltype-config: {args.celltype_config}")
    print(f"  min-cells     : {args.min_cells}")
    print(f"  out-expr      : {args.out_expr}")
    print(f"  out-meta      : {args.out_meta}")

    Path(args.out_expr).parent.mkdir(parents=True, exist_ok=True)

    # [1] Cell-type class mapping
    print(f"\n[1/6] Loading cell-type class mapping...")
    class_map = load_class_mapping(args.celltype_config)

    # [2] Protein-coding gene list
    print(f"\n[2/6] Loading protein-coding gene list...")
    pc_genes = load_protein_coding_genes(args.pc_gene_cache)

    # [3] Load h5ad
    print(f"\n[3/6] Loading h5ad...")
    adata = sc.read_h5ad(args.h5ad, backed="r")
    print(f"  Shape: {adata.shape}")

    # [4] Merge Google Sheet metadata
    print(f"\n[4/6] Merging Google Sheet metadata...")
    meta_sheet = load_metadata(
        args.sheet_url, args.sheet_name,
        args.sheet_cache, args.sheet_module_dir,
    )
    meta_sheet = (
        meta_sheet
        .drop_duplicates(subset=[args.sample_col])
        .set_index(args.sample_col)
    )
    cols_to_merge = [
        "Disease_consistent", "source_Studies", "Sex", "Age_bin_clean", "Pubmed_id",
        "brain_region_level1", "brain_region_level2", "brain_region_level3",
    ]
    for col in cols_to_merge:
        if col in meta_sheet.columns:
            mapped = adata.obs[args.sample_col].map(meta_sheet[col])
            if col in adata.obs.columns:
                adata.obs[col] = adata.obs[col].where(mapped.isna(), mapped)
            else:
                adata.obs[col] = mapped
    print(f"  ✓ Merged: {[c for c in cols_to_merge if c in meta_sheet.columns]}")

    # [5] Filter cells: disease + map cell_type to broad class + load to memory
    print(f"\n[5/6] Filtering cells & mapping to broad classes...")
    obs        = adata.obs
    disease_pattern = "|".join(TARGET_DISEASES)
    keep_disease = (
        obs[args.cell_type_col].notna()
        & obs["Disease_consistent"].notna()
        & (
            obs["Disease_consistent"].str.contains(disease_pattern, na=False)
            | (obs["Disease_consistent"] == HEALTHY_LABEL)
        )
    )
    # Map cell types to broad class; keep only TARGET_CLASSES
    cell_class_series = obs[args.cell_type_col].map(class_map)
    keep_class = cell_class_series.isin(TARGET_CLASSES)
    keep_mask  = keep_disease & keep_class

    print(f"  Cells passing disease filter  : {keep_disease.sum():,}")
    print(f"  Cells with mapped class        : {keep_class.sum():,}")
    print(f"  Cells after combined filter    : {keep_mask.sum():,}")

    # Load to memory before adding new column (backed AnnData can't assign obs cols)
    adata = adata[keep_mask.values].to_memory()

    # Add broad class column
    adata.obs["cell_type_class"] = adata.obs[args.cell_type_col].map(class_map).values
    print(f"  Class distribution:\n"
          f"{adata.obs['cell_type_class'].value_counts().to_string()}")

    # Filter genes to protein-coding
    genes_keep = [g for g in adata.var_names if g in pc_genes]
    adata      = adata[:, genes_keep]
    print(f"  ✓ Genes after protein-coding filter: {adata.shape[1]:,}")

    # [6] Pseudobulk SUM aggregation
    print(f"\n[6/6] Pseudobulk SUM aggregation (by broad class)...")
    expr_df, nz_df, meta_df = create_pseudobulk_sum(
        adata,
        sample_col=args.sample_col,
        class_col="cell_type_class",
        min_cells=args.min_cells,
    )

    print(f"\n  expr_df : {expr_df.shape}  (genes × pseudobulk_units)")
    print(f"  nz_df   : {nz_df.shape}   (n_nonzero cells per gene per unit)")
    print(f"  meta_df : {meta_df.shape}")
    print(f"  Class distribution:\n{meta_df['cell_type'].value_counts().to_string()}")
    print(f"  Disease distribution:\n{meta_df['Disease_consistent'].value_counts().to_string()}")

    # Save
    print(f"\nSaving...")

    def save_df(df, path):
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        df.reset_index().to_parquet(path)
        print(f"  ✓ {path}  ({p.stat().st_size/1e6:.1f} MB)")

    save_df(expr_df, args.out_expr)
    save_df(nz_df,   args.out_nz)
    save_df(meta_df, args.out_meta)

    print(f"\n{'='*70}")
    print("Step 1 V5-class complete.")
    print("Next: Rscript run_limma_deg_v5_class.R  (point to _v5_class parquet files)")
    print(f"{'='*70}")


if __name__ == "__main__":
    main()
