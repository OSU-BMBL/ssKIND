#!/usr/bin/bash
#SBATCH --account=<YOUR_SLURM_ACCOUNT>
#SBATCH --time=12:00:00
#SBATCH --job-name=pb_step2_v5_class
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --partition=batch
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/pb_step2_v5_class_%j.out
#SBATCH --error=logs/pb_step2_v5_class_%j.err

set -euo pipefail

SCRIPT_DIR="<BASE_DIR>/Human_case/pseudobulk"
cd "${SCRIPT_DIR}"
mkdir -p logs results

echo "==================================================================="
echo "Step 2 V5-class: limma + SVA DEG (Excitatory/Inhibitory, MIN_N_FOR_SVA=20)"
echo "==================================================================="
echo "Start: $(date)"

~/miniconda3/envs/ssKIND_R/bin/Rscript run_limma_deg_v5_class.R \
    results/pseudobulk_expr_v5_class.parquet \
    results/pseudobulk_meta_v5_class.parquet \
    results/deg_limma_v5_class.csv \
    AD,ALS,HD,MS,PD,FTD \
    brain_region_level3 \
    results/pseudobulk_nnonzero_v5_class.parquet

echo "Done: $(date)"
echo "Output: results/deg_limma_v5_class.csv"
echo "Per-condition: results/per_disease_region_celltype_deg_limma_v5_class/"
echo "==================================================================="
