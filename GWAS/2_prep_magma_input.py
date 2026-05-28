#!/usr/bin/env python3
"""
Prepare GWAS sumstats for MAGMA input.
Reads harmonised GWAS Catalog file, extracts SNP/CHR/BP/P columns,
writes MAGMA-compatible format.

Usage: python 2_prep_magma_input.py --disease ALS
"""

import os
import gzip
import glob
import argparse
import pandas as pd

GWAS_DIR = "<BASE_DIR>/GWAS"

DISEASE_CONFIG = {
    "ALS": {
        "ss_file": f"{GWAS_DIR}/gwas_sumstats/ALS_GCST90027164/ALS_GRCh38_harmonised.h.tsv.gz",
        "n_total": 152268,   # 29612 cases + 122656 controls
        "pmid": "34873335",
        "build": "GRCh38",
    },
    "AD": {
        "ss_file": f"{GWAS_DIR}/gwas_sumstats/AD_GCST90027158/AD_GRCh38_harmonised.h.tsv.gz",
        "n_total": 487511,   # 39106 cases + 46828 proxy + 401577 controls (Bellenguez 2022)
        "pmid": "35379992",
        "build": "GRCh38",
    },
    "HD": {
        "ss_file": f"{GWAS_DIR}/gwas_sumstats/HD_GCST90565349/GCST90565349.tsv",
        "n_total": 4435,     # GeM-HD Consortium (Lee et al. 2019, PMID 29750799)
        "pmid": "29750799",
        "build": "GRCh38",
        "no_rsid": True,     # HD file has no rsID; will create CHR:BP synthetic IDs
    },
    "PD": {
        "ss_file": f"{GWAS_DIR}/gwas_sumstats/PD_GCST009325/PD_GRCh38_harmonised.h.tsv.gz",
        "n_total": 482730,   # 15056 + 18618 proxy + 449056 controls (Nalls 2019)
        "pmid": "31701892",
        "build": "GRCh38",
    },
}

# GWAS Catalog harmonised column names
COL_MAP_HARMONISED = {
    "hm_rsid": "SNP",
    "hm_chrom": "CHR",
    "hm_pos": "BP",
    "p_value": "P",
}

# Alternative raw format column names
COL_MAP_RAW = {
    "variant_id": "SNP",
    "chromosome": "CHR",
    "base_pair_location": "BP",
    "p_value": "P",
    "SNP": "SNP",
    "CHR": "CHR",
    "BP": "BP",
    "P": "P",
}


def find_sumstats_file(ss_dir):
    """Find the main sumstats file in directory."""
    for pattern in ["*.tsv.gz", "*.txt.gz", "*.tsv", "*.txt", "*.vcf.gz"]:
        files = glob.glob(os.path.join(ss_dir, "**", pattern), recursive=True)
        # Skip MD5/index files
        files = [f for f in files if not any(x in f for x in ["md5", "README", "index"])]
        if files:
            # Prefer harmonised files
            harm = [f for f in files if "harmonised" in f or "harm" in f.lower()]
            return harm[0] if harm else files[0]
    return None


def read_sumstats(filepath):
    """Read sumstats file, handling .gz compression."""
    print(f"Reading: {os.path.basename(filepath)}")

    # Detect separator
    opener = gzip.open if filepath.endswith('.gz') else open
    with opener(filepath, 'rt') as f:
        header = f.readline()
    sep = '\t' if '\t' in header else ' '

    df = pd.read_csv(filepath, sep=sep, low_memory=False, comment='#')
    print(f"  Shape: {df.shape}")
    print(f"  Columns: {list(df.columns[:10])}")
    return df


def standardize_columns(df):
    """Map GWAS Catalog column names to MAGMA-required names."""
    col_lower = {c.lower(): c for c in df.columns}

    rename = {}
    for src_variants, dst in [
        (["hm_rsid", "snp", "rsid", "variant_id", "markname", "snpid"], "SNP"),
        (["hm_chrom", "chr", "chromosome", "chrom"], "CHR"),
        (["hm_pos", "bp", "base_pair_location", "pos", "position"], "BP"),
        (["p_value", "p", "pval", "p-value", "p_val", "pvalue"], "P"),
    ]:
        for src in src_variants:
            if src in col_lower:
                rename[col_lower[src]] = dst
                break

    df = df.rename(columns=rename)

    missing = [c for c in ["SNP", "CHR", "BP", "P"] if c not in df.columns]
    if missing:
        print(f"WARNING: Missing columns: {missing}")
        print(f"Available columns: {list(df.columns)}")

    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--disease", default="ALS", choices=list(DISEASE_CONFIG.keys()),
                        help="Disease to process: " + ", ".join(DISEASE_CONFIG.keys()))
    args = parser.parse_args()

    cfg = DISEASE_CONFIG[args.disease]
    out_dir = f"{GWAS_DIR}/magma_output/{args.disease}"
    os.makedirs(out_dir, exist_ok=True)

    print(f"=== Preparing MAGMA input for {args.disease} ===")
    print(f"PMID: {cfg['pmid']}, N={cfg['n_total']:,}")

    # Get sumstats file
    ss_file = cfg["ss_file"]
    if not os.path.exists(ss_file):
        print(f"ERROR: Sumstats file not found: {ss_file}")
        return

    # Read and standardize
    df = read_sumstats(ss_file)
    df = standardize_columns(df)

    # Keep required columns (SNP may be absent for some studies)
    required = ["SNP", "CHR", "BP", "P"]
    available = [c for c in required if c in df.columns]
    df = df[available].copy()

    # Remove invalid p-values
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df = df[df["P"].between(0, 1, inclusive="both")].copy()
    df = df[df["P"] > 0].copy()  # MAGMA can't handle p=0

    # Fix CHR: convert float to int (e.g. 9.0 -> 9)
    if "CHR" in df.columns:
        df["CHR"] = pd.to_numeric(df["CHR"], errors="coerce")
        df = df[df["CHR"].notna()].copy()
        df["CHR"] = df["CHR"].astype(int)

    # Fix BP: convert float to int
    if "BP" in df.columns:
        df["BP"] = pd.to_numeric(df["BP"], errors="coerce")
        df = df[df["BP"].notna()].copy()
        df["BP"] = df["BP"].astype(int)

    # For studies without rsIDs (e.g. HD): create synthetic CHR:BP IDs
    if "SNP" not in df.columns:
        if "CHR" in df.columns and "BP" in df.columns:
            df["SNP"] = df["CHR"].astype(str) + ":" + df["BP"].astype(str)
            print(f"  No rsID column found — created synthetic SNP IDs from CHR:BP")
        else:
            print("ERROR: No SNP ID column and no CHR/BP to create synthetic IDs.")
            return

    # Drop rows still missing SNP or P
    df = df.dropna(subset=["SNP", "P"])

    # Remove duplicate SNPs (keep min p-value)
    df = df.sort_values("P").drop_duplicates("SNP", keep="first")

    print(f"\nAfter QC: {len(df):,} SNPs")
    print(df.head())

    # Save MAGMA-format file: SNP P [N]
    out_file = f"{out_dir}/{args.disease}_magma_input.tsv"
    df[["SNP", "P"]].to_csv(out_file, sep="\t", index=False)
    print(f"\nSaved: {out_file}")

    # Save SNP location file for annotation step (needs CHR, BP)
    if "CHR" in df.columns and "BP" in df.columns:
        loc_file = f"{out_dir}/{args.disease}_snp_loc.tsv"
        df[["SNP", "CHR", "BP"]].to_csv(loc_file, sep="\t", index=False, header=False)
        print(f"Saved SNP locations: {loc_file}")

    print(f"\nN total for MAGMA: {cfg['n_total']:,}")
    print("Ready for MAGMA annotation step.")


if __name__ == "__main__":
    main()
