#!/usr/bin/bash
#SBATCH --account=<YOUR_SLURM_ACCOUNT>
#SBATCH --time=2:00:00
#SBATCH --job-name=pb_step1_v5_class
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=1500G
#SBATCH --partition=hugemem
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/pb_step1_v5_class_%j.out
#SBATCH --error=logs/pb_step1_v5_class_%j.err

set -euo pipefail

SCRIPT_DIR="<BASE_DIR>/Human_case/pseudobulk"
cd "${SCRIPT_DIR}"
mkdir -p logs results

echo "==================================================================="
echo "Step 1 V5-class: Pseudobulk aggregation (Excitatory / Inhibitory)"
echo "==================================================================="
echo "Start: $(date)"

~/miniconda3/envs/ssKIND/bin/python generate_pseudobulk_v5_class.py \
    --min-cells 20 \
    --out-expr results/pseudobulk_expr_v5_class.parquet \
    --out-meta results/pseudobulk_meta_v5_class.parquet \
    --out-nz   results/pseudobulk_nnonzero_v5_class.parquet

echo "Done: $(date)"
echo "==================================================================="
