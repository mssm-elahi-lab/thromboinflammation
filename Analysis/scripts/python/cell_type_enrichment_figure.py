#!/usr/bin/env python3
"""
Cell-Type Hypergeometric Enrichment Figure
=============================================================
Generates a publication-quality bar chart showing fold enrichment of
validated mediators in each cell type from the Wälchli scRNA-seq atlas.

Input:  Results/scrnaseq/data/DE_results/Hypergeometric_Enrichment_Results.csv
Output: Extended Data Figure - Cell Type Hypergeometric Enrichment (.png, .svg)
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
import numpy as np

# PATHS
BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
CSV_PATH = os.path.join(BASE_DIR, 'Results', 'scrnaseq', 'data', 'DE_results',
                        'Hypergeometric_Enrichment_Results.csv')
FIGURE_DIR = os.path.join(BASE_DIR, 'Results', 'Figures', 'Supplementary')
TABLE_DIR = os.path.join(BASE_DIR, 'Results', 'Tables', 'Supplementary')
os.makedirs(FIGURE_DIR, exist_ok=True)

# COLORS (project palette)
TEAL = '#00c697'        # Mediator / significant
LIGHT_GRAY = '#E8E8E8'  # Low significance

# LOAD & CLEAN DATA
df = pd.read_csv(CSV_PATH)

# Drop unnamed numeric clusters (artifact of Seurat clustering)
df = df[~df['cell_type'].str.match(r'^\d+$')].copy()

# Drop rows with NA fold enrichment
df = df.dropna(subset=['fold_enrichment'])

# Sort by fold enrichment ascending (so highest is at top of horizontal bar chart)
df = df.sort_values('fold_enrichment', ascending=True).reset_index(drop=True)

# -log10(p-value) for color mapping
df['neg_log10_p'] = -np.log10(df['p_value'].clip(lower=1e-300))

# Significance cutoff in -log10 space
p_cutoff = -np.log10(0.05)  # ~1.301

# FIGURE
fig, ax = plt.subplots(figsize=(6.0, 3.8))

# Colormap: light gray → teal, scaled to data range
vmin = 0
vmax = max(df['neg_log10_p'].max(), p_cutoff + 0.5)  # ensure cutoff is visible

# Custom colormap from light gray to teal
cmap = mcolors.LinearSegmentedColormap.from_list(
    'gray_teal', [LIGHT_GRAY, TEAL], N=256
)
norm = mcolors.Normalize(vmin=vmin, vmax=vmax)

bar_colors = [cmap(norm(v)) for v in df['neg_log10_p']]

bars = ax.barh(
    y=range(len(df)),
    width=df['fold_enrichment'],
    color=bar_colors,
    edgecolor='white',
    linewidth=0.5,
    height=0.7,
    zorder=3
)

# Chance line
ax.axvline(x=1.0, color='#333333', linestyle='--', linewidth=0.8, zorder=2, alpha=0.7)

# Cell type labels on y-axis
ax.set_yticks(range(len(df)))
ax.set_yticklabels(df['cell_type'], fontsize=9)

# Axis formatting
ax.set_xlabel('Fold Enrichment', fontsize=10, fontweight='bold')
ax.set_xlim(0, df['fold_enrichment'].max() + 0.5)
ax.xaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(0.25))

# Title
ax.set_title(
    'Hypergeometric Enrichment of Validated Mediators\nby Cell Type (Wälchli et al.)',
    fontsize=10, fontweight='bold', pad=10
)

# Colorbar
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, pad=0.03, aspect=25, shrink=0.85)
cbar.set_label('$-\log_{10}$(p-value)', fontsize=9, labelpad=8)
cbar.ax.tick_params(labelsize=7.5)

# Mark p = 0.05 cutoff on colorbar
cbar.ax.axhline(y=p_cutoff, color='black', linewidth=0.9, linestyle='-')

# Spine cleanup
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_linewidth(0.5)
ax.spines['bottom'].set_linewidth(0.5)
ax.tick_params(axis='both', which='both', length=3, width=0.5, labelsize=8)
ax.grid(axis='x', alpha=0.15, linewidth=0.5, zorder=1)

plt.tight_layout()

# SAVE
fname_base = 'Extended Data Figure - Cell Type Hypergeometric Enrichment'
for ext in ['png', 'svg']:
    fpath = os.path.join(FIGURE_DIR, f'{fname_base}.{ext}')
    fig.savefig(fpath, dpi=600, bbox_inches='tight', facecolor='white')
    print(f'Saved: {fpath}')

plt.close()

# ADD ENRICHMENT SHEET TO SUPPLEMENTARY TABLE 24
TABLE24_PATH = os.path.join(TABLE_DIR,
                            'Supplementary Table 24 - Cell Type Differential Expression.xlsx')

# Read all existing sheets
existing_sheets = pd.read_excel(TABLE24_PATH, sheet_name=None)

# Prepare enrichment data (reuse the already-cleaned df)
enrichment_for_table = df[['cell_type', 'fold_enrichment', 'mediator_rate_pct',
                           'p_value', 'p_adj']].sort_values('fold_enrichment',
                                                             ascending=False).copy()
enrichment_for_table.columns = ['cell_type', 'fold_enrichment',
                                'mediator_rate_pct', 'p_value_nominal',
                                'p_value_fdr']

# Write all sheets back plus the new one
with pd.ExcelWriter(TABLE24_PATH, engine='openpyxl') as writer:
    for sheet_name, sheet_df in existing_sheets.items():
        sheet_df.to_excel(writer, sheet_name=sheet_name, index=False)
    enrichment_for_table.to_excel(writer, sheet_name='Hypergeometric_Enrichment',
                                  index=False)

print(f'Updated: {TABLE24_PATH}')
print('  -> Added sheet: Hypergeometric_Enrichment')
print('\nDone.')
