#!/bin/bash
# Setup: install scDRS and download MAGMA + reference files
# Run this ONCE before the pipeline

set -e
GWAS_DIR="<BASE_DIR>/GWAS"
TOOLS_DIR="$GWAS_DIR/tools"
REF_DIR="$TOOLS_DIR/ref_data"
PYTHON="$HOME/miniconda3/envs/ssKIND/bin/python"

echo "=== Step 1: Install scDRS ==="
$PYTHON -m pip install scdrs --quiet
$PYTHON -c "import scdrs; print('scDRS version:', scdrs.__version__)"

echo ""
echo "=== Step 2: Download MAGMA binary (Linux static) ==="
cd "$TOOLS_DIR"
if [ ! -f "$TOOLS_DIR/magma" ]; then
    wget -q "https://ctg.cncr.nl/software/MAGMA/prog/magma_v1.10_static.zip" -O magma_static.zip
    unzip -q magma_static.zip
    chmod +x magma
    echo "MAGMA downloaded: $(./magma --version 2>&1 | head -1)"
else
    echo "MAGMA already exists, skipping"
fi

echo ""
echo "=== Step 3: Download gene location file (NCBI build 37 / hg19) ==="
cd "$REF_DIR"
if [ ! -f "$REF_DIR/NCBI37.3.gene.loc" ]; then
    wget -q "https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI37.3.gene.loc.zip" -O NCBI37.3.gene.loc.zip
    unzip -q NCBI37.3.gene.loc.zip
    echo "Gene loc file: $(wc -l NCBI37.3.gene.loc) lines"
else
    echo "Gene loc file already exists, skipping"
fi

echo ""
echo "=== Step 4: Download 1000 Genomes EUR reference panel (hg19) ==="
if [ ! -f "$REF_DIR/g1000_eur.bed" ]; then
    wget -q "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_eur.zip" -O g1000_eur.zip
    unzip -q g1000_eur.zip
    echo "1000G EUR reference downloaded"
else
    echo "1000G EUR reference already exists, skipping"
fi

echo ""
echo "=== Setup complete ==="
echo "MAGMA binary: $TOOLS_DIR/magma"
echo "Gene location: $REF_DIR/NCBI37.3.gene.loc"
echo "1000G reference: $REF_DIR/g1000_eur"
