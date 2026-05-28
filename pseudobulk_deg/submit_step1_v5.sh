#!/usr/bin/bash
#SBATCH --account=<YOUR_SLURM_ACCOUNT>
#SBATCH --time=4:00:00
#SBATCH --job-name=pb_step1_v5
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1500G
#SBATCH --partition=hugemem
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/pb_step1_v5_%j.out
#SBATCH --error=logs/pb_step1_v5_%j.err

set -euo pipefail

SCRIPT_DIR="<BASE_DIR>/Human_case/pseudobulk"
cd "${SCRIPT_DIR}"
mkdir -p logs results

echo "==================================================================="
echo "Step 1 V5: Pseudobulk aggregation (fine cell types)"
echo "==================================================================="
echo "Start: $(date)"

~/miniconda3/envs/ssKIND/bin/python generate_pseudobulk_v5.py \
    --min-cells 20 \
    --out-expr results/pseudobulk_expr_v5.parquet \
    --out-meta results/pseudobulk_meta_v5.parquet \
    --out-nz   results/pseudobulk_nnonzero_v5.parquet

echo "Done: $(date)"
echo "==================================================================="
