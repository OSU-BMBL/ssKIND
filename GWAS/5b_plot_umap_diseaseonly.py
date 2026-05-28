#!/usr/bin/env python3
"""
Regenerate Fig 4A UMAPs using only cells from disease-matched donors.
e.g., ALS UMAP only uses cells where Disease_consistent == 'ALS'

Output: figures/fig4a_umap_{disease}_diseaseonly.{pdf,png,svg}
"""

import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from scipy import stats

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Liberation Sans', 'Arial', 'DejaVu Sans']
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['axes.grid'] = False

GWAS_DIR = '<BASE_DIR>/GWAS'
FIG_DIR = f'{GWAS_DIR}/figures'
os.makedirs(FIG_DIR, exist_ok=True)

DISEASES = ['ALS', 'AD', 'PD', 'HD']


def save_fig(fig, name):
    for ext in ['pdf', 'png', 'svg']:
        path = f'{FIG_DIR}/{name}.{ext}'
        fig.savefig(path, dpi=200, bbox_inches='tight')
    print(f'  Saved: {FIG_DIR}/{name}.{{pdf,png,svg}}')


for disease in DISEASES:
    csv = f'{GWAS_DIR}/intermediate/{disease}/{disease}_combined.csv'
    df_all = pd.read_csv(csv, index_col=0)

    df_bg = df_all.dropna(subset=['UMAP1', 'UMAP2'])
    df = df_all[df_all['Disease_consistent'] == disease].dropna(subset=['UMAP1', 'UMAP2']).copy()
    print(f'{disease}: {len(df):,} disease cells / {len(df_bg):,} background')

    z = stats.zscore(df['norm_score'].values)
    vmax = np.percentile(np.abs(z), 99)
    order = np.argsort(z)

    fig, ax = plt.subplots(figsize=(5.5, 4.5))

    # Grey background: all cells
    ax.scatter(
        df_bg['UMAP1'].values, df_bg['UMAP2'].values,
        c='#d3d3d3', s=0.15, alpha=0.4, linewidths=0,
        rasterized=True
    )

    # Foreground: disease-only cells, colored by scDRS z-score
    sc = ax.scatter(
        df['UMAP1'].values[order],
        df['UMAP2'].values[order],
        c=z[order],
        cmap='RdBu_r',
        vmin=-vmax, vmax=vmax,
        s=1.5, alpha=0.8, linewidths=0,
        rasterized=True
    )
    cb = plt.colorbar(sc, ax=ax, shrink=0.7)
    cb.set_label('scDRS z-score', fontsize=8)
    ax.set_title(f'{disease} susceptibility\n(scDRS, {disease} donors only, n={len(df):,})', fontsize=10)
    ax.set_xlabel('UMAP1', fontsize=9)
    ax.set_ylabel('UMAP2', fontsize=9)
    ax.set_aspect('equal')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()
    save_fig(fig, f'fig4a_umap_{disease}_diseaseonly')
    plt.close()

print('\nDone.')
