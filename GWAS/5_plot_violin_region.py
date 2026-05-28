#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Liberation Sans', 'Arial', 'DejaVu Sans']
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

GWAS_DIR = '<BASE_DIR>/GWAS'
FIG_DIR  = f'{GWAS_DIR}/figures'
os.makedirs(FIG_DIR, exist_ok=True)

DISEASES = ['ALS', 'AD', 'PD', 'HD']
DISEASE_COLORS = {'ALS': '#9A0F03', 'AD': '#AACCAA', 'PD': '#F8766D', 'HD': '#055864'}
MIN_CELLS = 50

EXCLUDE_REGIONS = ['Mixed', 'Frontal Lobe']

def save_fig(fig, name):
    for ext in ['pdf', 'png', 'svg']:
        fig.savefig(f'{FIG_DIR}/{name}.{ext}', dpi=150, bbox_inches='tight')
    print(f'Saved: {FIG_DIR}/{name}.{{pdf,png,svg}}')

def add_region_pvals(ax, df, region_order, y_col='zscore'):
    """One-sample Wilcoxon (alternative='greater') vs 0 per region, Bonferroni corrected."""
    pvals = []
    for region in region_order:
        vals = df.loc[df['brain_region_level3'] == region, y_col].dropna().values
        if len(vals) < 10:
            pvals.append(1.0)
        else:
            try:
                _, p = wilcoxon(vals, alternative='greater')
            except Exception:
                pvals.append(1.0)
                continue
            pvals.append(p)

    _, pvals_corr, _, _ = multipletests(pvals, method='bonferroni')

    ylim = ax.get_ylim()
    margin = (ylim[1] - ylim[0]) * 0.03

    annotated_tops = []
    for i, (region, p_corr) in enumerate(zip(region_order, pvals_corr)):
        if p_corr < 0.001:
            star = '***'
        elif p_corr < 0.01:
            star = '**'
        elif p_corr < 0.05:
            star = '*'
        else:
            annotated_tops.append(ylim[1])
            continue
        vals = df.loc[df['brain_region_level3'] == region, y_col].dropna().values
        y_pos = np.percentile(vals, 99) + margin
        ax.text(i, y_pos, star, ha='center', va='bottom', fontsize=9,
                fontweight='bold', color='#333333')
        annotated_tops.append(y_pos)

    # expand y-axis so stars are visible
    new_top = max(annotated_tops) + margin * 3
    ax.set_ylim(bottom=ylim[0], top=max(new_top, ylim[1]))


def get_disease_df(disease, cell_type=None):
    """Load scores, filter to disease-specific cells and heatmap regions."""
    df = pd.read_csv(f'{GWAS_DIR}/intermediate/{disease}/{disease}_combined.csv', index_col=0)
    df = df[df['Disease_consistent'] == disease].copy()
    if cell_type:
        df = df[df['cell_type'] == cell_type]
    df['zscore'] = (df['norm_score'] - df['norm_score'].mean()) / df['norm_score'].std()
    # exclude Mixed and other non-specific regions
    df = df[~df['brain_region_level3'].isin(EXCLUDE_REGIONS)]
    # keep regions with enough cells
    region_counts = df['brain_region_level3'].value_counts()
    valid_regions = region_counts[region_counts >= MIN_CELLS].index
    df = df[df['brain_region_level3'].isin(valid_regions)]
    # sort by median zscore descending
    region_order = (df.groupby('brain_region_level3')['zscore']
                    .median().sort_values(ascending=False).index.tolist())
    region_order = [r for r in region_order if r in valid_regions]
    df['brain_region_level3'] = pd.Categorical(df['brain_region_level3'],
                                                categories=region_order, ordered=True)
    return df, region_order

# ---- Violin 1: All cell types, all diseases in one figure, x=Region --------
frames = []
for d in DISEASES:
    df, _ = get_disease_df(d)
    if len(df) > 0:
        df['disease'] = d
        frames.append(df)
df_all_ct = pd.concat(frames, ignore_index=True)

# collect all regions present, sort by total cell count
region_counts = df_all_ct.groupby('brain_region_level3').size().sort_values(ascending=False)
all_regions = region_counts.index.tolist()
df_all_ct['brain_region_level3'] = pd.Categorical(
    df_all_ct['brain_region_level3'], categories=all_regions, ordered=True)

fig, ax = plt.subplots(figsize=(max(4, len(all_regions) * 0.35 + 2), 5))
sns.violinplot(data=df_all_ct, x='brain_region_level3', y='zscore',
               hue='disease', hue_order=[d for d in DISEASES if d in df_all_ct['disease'].unique()],
               palette=DISEASE_COLORS, inner='box', cut=2,
               density_norm='width', linewidth=0.6, width=0.4, ax=ax)
ax.axhline(0, color='#333', lw=0.7, ls='--')
ax.set_ylabel('scDRS z-score', fontsize=9)
ax.set_xlabel('Brain region', fontsize=9)
ax.set_title('scDRS enrichment by brain region (all cell types)', fontsize=11)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.tick_params(axis='x', labelsize=8, rotation=40)
ax.tick_params(axis='y', labelsize=8)
ax.legend(title='Disease', bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=8)
plt.tight_layout()
save_fig(fig, 'fig_violin_region_allct')
plt.close()

# ---- Violin 2: All cell types, one figure per disease ----------------------
for d in DISEASES:
    df, region_order = get_disease_df(d)
    print(f'{d} all cells: {len(df):,} cells, regions: {region_order}')
    if len(df) == 0 or len(region_order) == 0:
        print(f'  Skipping {d}: no data')
        continue
    fig, ax = plt.subplots(figsize=(max(2.5, len(region_order) * 0.3 + 1.2), 4))
    sns.violinplot(data=df, x='brain_region_level3', y='zscore',
                   color=DISEASE_COLORS[d], inner='box', cut=2,
                   density_norm='width', linewidth=0.8, width=0.4, ax=ax)
    ax.axhline(0, color='#333', lw=0.7, ls='--')
    ax.set_title(f'{d} — All cell types', fontsize=13, fontweight='bold', color=DISEASE_COLORS[d])
    ax.set_ylabel('scDRS z-score', fontsize=9)
    ax.set_xlabel('Brain region', fontsize=9)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(axis='x', labelsize=8, rotation=30)
    ax.tick_params(axis='y', labelsize=8)
    add_region_pvals(ax, df, region_order)
    ax.text(0.99, 0.01, 'Wilcoxon vs 0, Bonferroni', transform=ax.transAxes,
            fontsize=6, color='#888888', ha='right', va='bottom')
    plt.tight_layout()
    save_fig(fig, f'fig_violin_region_allct_{d}')
    plt.close()

# ---- Violin 3: Microglia only, one figure per disease ----------------------
for d in DISEASES:
    df, region_order = get_disease_df(d, cell_type='Microglia')
    print(f'{d} Microglia: {len(df):,} cells, regions: {region_order}')
    if len(df) == 0 or len(region_order) == 0:
        print(f'  Skipping {d}: no Microglia data')
        continue
    fig, ax = plt.subplots(figsize=(max(2.5, len(region_order) * 0.3 + 1.2), 4))
    sns.violinplot(data=df, x='brain_region_level3', y='zscore',
                   color=DISEASE_COLORS[d], inner='box', cut=2,
                   density_norm='width', linewidth=0.8, width=0.4, ax=ax)
    ax.axhline(0, color='#333', lw=0.7, ls='--')
    ax.set_title(f'{d} — Microglia', fontsize=13, fontweight='bold', color=DISEASE_COLORS[d])
    ax.set_ylabel('scDRS z-score', fontsize=9)
    ax.set_xlabel('Brain region', fontsize=9)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(axis='x', labelsize=8, rotation=30)
    ax.tick_params(axis='y', labelsize=8)
    add_region_pvals(ax, df, region_order)
    ax.text(0.99, 0.01, 'Wilcoxon vs 0, Bonferroni', transform=ax.transAxes,
            fontsize=6, color='#888888', ha='right', va='bottom')
    plt.tight_layout()
    save_fig(fig, f'fig_violin_region_microglia_{d}')
    plt.close()
