#!/bin/bash
# Run scDRS compute-score via CLI
# Usage: bash 4_run_scdrs.sh ALS
# Or submit via sbatch: sbatch 4_submit_scdrs.sh ALS

DISEASE=${1:-ALS}
GWAS_DIR="<BASE_DIR>/GWAS"
ATLAS_H5AD="<BASE_DIR>/single_cell/ATLAS_Human/ATLAS_Results/scanvi_run_2025-12-21_14-06-40/results/scanvi_adata_subset.h5ad"
SCDRS="$HOME/miniconda3/envs/ssKIND/bin/scdrs"
PYTHON="$HOME/miniconda3/envs/ssKIND/bin/python"

GS_FILE="$GWAS_DIR/gs_files/${DISEASE}.gs"
OUT_DIR="$GWAS_DIR/intermediate/${DISEASE}"
COV_FILE="$GWAS_DIR/intermediate/cov_file.tsv"

mkdir -p "$OUT_DIR"

echo "=== scDRS compute-score for $DISEASE ==="

if [ ! -f "$GS_FILE" ]; then
    echo "ERROR: Gene set file not found: $GS_FILE"
    echo "Please run: bash 3_run_magma.sh $DISEASE"
    exit 1
fi

# ---- Step 0: Generate covariate file (log total counts) ----
echo ""
echo "--- Step 0: Generate covariate file ---"
$PYTHON "$GWAS_DIR/4a_make_cov.py"

# ---- Step 1: Merge metadata into h5ad (once, save as temp file) ----
echo ""
echo "--- Step 1: Prepare h5ad with metadata ---"
ADATA_WITH_META="$GWAS_DIR/intermediate/adata_with_meta.h5ad"
if [ ! -f "$ADATA_WITH_META" ]; then
    $PYTHON "$GWAS_DIR/4b_prep_adata.py"
else
    echo "  $ADATA_WITH_META already exists, skipping prep"
fi

# ---- Step 2: Run scDRS compute-score ----
echo ""
echo "--- Step 2: scDRS compute-score ---"
$SCDRS compute-score \
    "$ADATA_WITH_META" \
    "hsapiens" \
    "$GS_FILE" \
    "hsapiens" \
    "$OUT_DIR" \
    --cov-file "$COV_FILE" \
    --ctrl-match-opt mean_var \
    --weight-opt vs \
    --flag-filter-data True \
    --flag-raw-count True \
    --n-ctrl 1000

echo ""
echo "=== scDRS complete for $DISEASE ==="
ls -lh "$OUT_DIR/"

# ---- Step 3: Post-process: merge with metadata for plotting ----
echo ""
echo "--- Step 3: Post-process scores for plotting ---"
$PYTHON "$GWAS_DIR/4c_postprocess.py" --disease "$DISEASE"
