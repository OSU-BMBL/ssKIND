#!/bin/bash
# Run MAGMA pipeline: annotation -> gene analysis -> scDRS .gs file
# Usage: bash 3_run_magma.sh ALS

DISEASE=${1:-ALS}
GWAS_DIR="<BASE_DIR>/GWAS"
MAGMA="$GWAS_DIR/tools/magma"
REF_DIR="$GWAS_DIR/tools/ref_data"
OUT_DIR="$GWAS_DIR/magma_output/$DISEASE"
PYTHON="$HOME/miniconda3/envs/ssKIND/bin/python"
SCDRS="$HOME/miniconda3/envs/ssKIND/bin/scdrs"

mkdir -p "$OUT_DIR"

# Sample sizes (total N for MAGMA)
declare -A N_TOTAL
N_TOTAL[ALS]=152268   # 29612 cases + 122656 controls
N_TOTAL[AD]=487511    # 39106 + 46828 + 401577
N_TOTAL[PD]=482730    # 15056 + 18618 + 449056
N_TOTAL[MS]=41505     # 14802 + 26703
N_TOTAL[FTD]=12928    # 3526 + 9402
N_TOTAL[HD]=4435

N=${N_TOTAL[$DISEASE]}
if [ -z "$N" ]; then
    echo "ERROR: Unknown disease '$DISEASE'"
    exit 1
fi

echo "=== MAGMA pipeline for $DISEASE (N=$N) ==="

# ---- Step 0: Prepare MAGMA input ----
echo ""
echo "--- Step 0: Preparing input from GWAS sumstats ---"
$PYTHON "$GWAS_DIR/2_prep_magma_input.py" --disease "$DISEASE"

SNP_PVAL_FILE="$OUT_DIR/${DISEASE}_magma_input.tsv"
SNP_LOC_FILE="$OUT_DIR/${DISEASE}_snp_loc.tsv"
GENE_LOC="$REF_DIR/NCBI38.gene.loc"   # Build 38 (GRCh38)
REF_BFILE="$REF_DIR/g1000_eur"
OUT_PREFIX="$OUT_DIR/${DISEASE}"

if [ ! -f "$SNP_PVAL_FILE" ]; then
    echo "ERROR: MAGMA input not found: $SNP_PVAL_FILE"
    exit 1
fi

# ---- Step 1: Annotate SNPs to genes (10 kb window) ----
echo ""
echo "--- Step 1: SNP annotation ---"
$MAGMA \
    --annotate window=10 \
    --snp-loc "$SNP_LOC_FILE" \
    --gene-loc "$GENE_LOC" \
    --out "$OUT_PREFIX"

echo "Annotation: ${OUT_PREFIX}.genes.annot"

# ---- Step 2: Gene analysis ----
echo ""
echo "--- Step 2: Gene analysis ---"
$MAGMA \
    --bfile "$REF_BFILE" \
    --gene-annot "${OUT_PREFIX}.genes.annot" \
    --pval "$SNP_PVAL_FILE" use=SNP,P N="$N" \
    --gene-model snp-wise=mean \
    --out "$OUT_PREFIX"

echo "Gene analysis: ${OUT_PREFIX}.genes.out"

# ---- Step 3: Convert MAGMA output to scDRS munge-gs input ----
# munge-gs expects: GENE <Disease1> <Disease2> ... (wide TSV, p-values)
echo ""
echo "--- Step 3: Convert MAGMA -> scDRS p-value file ---"
PVAL_TSV="$GWAS_DIR/gs_files/${DISEASE}_pval.tsv"

$PYTHON - << 'PYEOF'
import sys, os
import pandas as pd

disease = os.environ.get('DISEASE', sys.argv[1] if len(sys.argv) > 1 else 'ALS')
gwas_dir = '<BASE_DIR>/GWAS'
genes_out = f'{gwas_dir}/magma_output/{disease}/{disease}.genes.out'
pval_tsv = f'{gwas_dir}/gs_files/{disease}_pval.tsv'

os.makedirs(f'{gwas_dir}/gs_files', exist_ok=True)

df = pd.read_csv(genes_out, delim_whitespace=True, comment='#')
print(f'MAGMA output columns: {list(df.columns)}')
print(f'Total genes: {len(df)}')

# MAGMA .genes.out columns include: GENE, NSNPS, NPARAM, N, ZSTAT, P
gene_col = 'GENE' if 'GENE' in df.columns else df.columns[0]
p_col = 'P' if 'P' in df.columns else [c for c in df.columns if c in ['P','PVALUE','P_VALUE']][0]

out = df[[gene_col, p_col]].rename(columns={gene_col: 'GENE', p_col: disease})
out = out.dropna(subset=['GENE', disease])
out.to_csv(pval_tsv, sep='\t', index=False)
print(f'Saved p-value file: {pval_tsv}  ({len(out)} genes)')
PYEOF

export DISEASE="$DISEASE"
$PYTHON - << PYEOF2
import os, pandas as pd
disease = os.environ['DISEASE']
gwas_dir = '<BASE_DIR>/GWAS'
os.makedirs(f'{gwas_dir}/gs_files', exist_ok=True)

# Load Entrez -> Symbol mapping from NCBI38 gene loc file
gene_loc = pd.read_csv(f'{gwas_dir}/tools/ref_data/NCBI38.gene.loc',
                        sep='\t', header=None,
                        names=['entrez','chr','start','stop','strand','symbol'])
entrez2symbol = dict(zip(gene_loc['entrez'].astype(str), gene_loc['symbol']))
print(f'Loaded {len(entrez2symbol)} Entrez->Symbol mappings')

# Load MAGMA output
genes_out = f'{gwas_dir}/magma_output/{disease}/{disease}.genes.out'
df = pd.read_csv(genes_out, sep=r'\s+', comment='#')
print(f'MAGMA output: {len(df)} genes')

# Convert Entrez IDs to gene symbols
df['symbol'] = df['GENE'].astype(str).map(entrez2symbol)
n_mapped = df['symbol'].notna().sum()
print(f'Mapped {n_mapped}/{len(df)} Entrez IDs to gene symbols')

# Save symbol-based p-value file
pval_tsv = f'{gwas_dir}/gs_files/{disease}_pval_symbol.tsv'
out = df[df['symbol'].notna()][['symbol','P']].rename(columns={'symbol':'GENE','P':disease})
out.to_csv(pval_tsv, sep='\t', index=False)
print(f'Saved: {pval_tsv}')

print('Top 10 genes:')
print(df[df['symbol'].notna()].nsmallest(10,'P')[['symbol','ZSTAT','P']].to_string(index=False))
PYEOF2

# ---- Step 4: Run scdrs munge-gs to create .gs file ----
echo ""
echo "--- Step 4: scdrs munge-gs ---"
$SCDRS munge-gs \
    "$GWAS_DIR/gs_files/${DISEASE}.gs" \
    --pval-file "$GWAS_DIR/gs_files/${DISEASE}_pval_symbol.tsv" \
    --weight zscore \
    --n-max 1000 \
    --n-min 100

echo ""
echo "=== MAGMA pipeline complete for $DISEASE ==="
echo "Gene stats:  ${OUT_PREFIX}.genes.out"
echo "p-val TSV:   $GWAS_DIR/gs_files/${DISEASE}_pval.tsv"
echo "scDRS gs:    $GWAS_DIR/gs_files/${DISEASE}.gs"

echo ""
echo "--- Top 10 genes by MAGMA p-value ---"
$PYTHON -c "
import pandas as pd, os
disease = '${DISEASE}'
df = pd.read_csv(f'<BASE_DIR>/GWAS/magma_output/{disease}/{disease}.genes.out',
                 delim_whitespace=True, comment='#')
print(df.nsmallest(10, 'P')[['GENE','NSNPS','ZSTAT','P']].to_string(index=False))
"
