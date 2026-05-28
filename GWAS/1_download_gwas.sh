#!/bin/bash
# Download GWAS summary statistics from EBI GWAS Catalog
# ALS: GCST90027164 (van Rheenen 2021, Nat Genet, PMID 34873335)

set -e
GWAS_DIR="<BASE_DIR>/GWAS"
SS_DIR="$GWAS_DIR/gwas_sumstats"

echo "=== Downloading ALS GWAS summary statistics ==="
echo "Source: EBI GWAS Catalog GCST90027164"
echo "Study:  van Rheenen 2021, Nat Genet, PMID 34873335"
echo "Sample: 29,612 cases + 122,656 controls"
echo ""

ALS_FTP="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027164"

# List available files first
echo "=== Listing files at FTP path ==="
wget -q --spider --recursive --no-parent -l1 "$ALS_FTP/" 2>&1 | grep -oP 'https?://\S+' | grep GCST90027164 || true

# Download the harmonised directory (standard format)
echo ""
echo "=== Downloading harmonised sumstats ==="
cd "$SS_DIR"

# Try harmonised format first (preferred for MAGMA)
wget -q -r -np -nH --cut-dirs=8 -A "*.tsv.gz,*.txt.gz,*.vcf.gz" \
    "$ALS_FTP/harmonised/" \
    -P "$SS_DIR/ALS_GCST90027164/" 2>/dev/null || true

# Fallback: download whatever is available
if [ -z "$(ls $SS_DIR/ALS_GCST90027164/ 2>/dev/null)" ]; then
    echo "Trying direct download..."
    wget -q -r -np -nH --cut-dirs=8 \
        "$ALS_FTP/" \
        -P "$SS_DIR/ALS_GCST90027164/" \
        --reject "*.html,index*" 2>/dev/null || true
fi

echo ""
echo "=== Downloaded files ==="
find "$SS_DIR/ALS_GCST90027164/" -type f 2>/dev/null | head -20 || echo "No files found - check FTP path manually"

echo ""
echo "Done. If download failed, manually check: $ALS_FTP"
