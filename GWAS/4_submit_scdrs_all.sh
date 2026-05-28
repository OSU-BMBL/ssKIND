#!/usr/bin/bash
#SBATCH --account=<YOUR_SLURM_ACCOUNT>
#SBATCH --time=24:00:00
#SBATCH --job-name=scdrs_all
#SBATCH --nodes=1
#SBATCH --mem=1500G
#SBATCH --partition=hugemem
#SBATCH --output=logs/scdrs_all_%j.out
#SBATCH --error=logs/scdrs_all_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL

mkdir -p logs
cd <BASE_DIR>/GWAS

GWAS_DIR="<BASE_DIR>/GWAS"
SCDRS="$HOME/miniconda3/envs/ssKIND/bin/scdrs"
PYTHON="$HOME/miniconda3/envs/ssKIND/bin/python"

ADATA_WITH_META="$GWAS_DIR/intermediate/adata_with_meta.h5ad"
COV_FILE="$GWAS_DIR/intermediate/cov_file.tsv"
GS_FILE="$GWAS_DIR/gs_files/ALL4.gs"   # ALS + AD + PD + HD
OUT_DIR="$GWAS_DIR/intermediate/ALL4"

mkdir -p "$OUT_DIR"

echo "=== scDRS for ALS + AD + PD + HD (combined run) ==="
date

# ---- Step 1: h5ad with metadata (random 400K from adata_raw_counts.h5ad) ----
echo ""
echo "--- Step 1: h5ad with metadata (raw counts, random 400K) ---"
$PYTHON "$GWAS_DIR/4b_prep_adata.py"

# ---- Step 2: covariate file (from adata_with_meta.h5ad) ----
echo ""
echo "--- Step 2: covariate file ---"
$PYTHON "$GWAS_DIR/4a_make_cov.py"

# ---- Step 2: scDRS compute-score (all 4 diseases in one call) ----
echo ""
echo "--- Step 3: scDRS compute-score (ALS + AD + PD + HD) ---"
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
echo "--- scDRS output ---"
ls -lh "$OUT_DIR/"

# ---- Step 3: post-process each disease ----
echo ""
echo "--- Step 3: post-process ---"
for DISEASE in ALS AD PD HD; do
    echo "  Post-processing $DISEASE..."
    mkdir -p "$GWAS_DIR/intermediate/$DISEASE"
    cp "$OUT_DIR/${DISEASE}.score.gz"      "$GWAS_DIR/intermediate/$DISEASE/" 2>/dev/null || true
    cp "$OUT_DIR/${DISEASE}.full_score.gz" "$GWAS_DIR/intermediate/$DISEASE/" 2>/dev/null || true
    $PYTHON "$GWAS_DIR/4c_postprocess.py" --disease "$DISEASE"
done

echo ""
echo "=== ALL DONE ==="
date
