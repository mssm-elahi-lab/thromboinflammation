# SOMAMER QUALITY ANALYSIS
# Functions to analyze and display why some SOMAmers are good/poor surrogates

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


def analyze_somamer_quality(ucsf_combined, somamer_mapping, print_results=True):
    """
    Analyze SOMAmer quality by comparing correlations with ELISA targets.
    Shows why GAP43/NRGN SOMAmers are good and SNAP25/pTau are poor.
    """
    
    results = []
    
    for somamer_id, info in somamer_mapping.items():
        somamer_name = info['name']
        elisa_col = info['elisa']
        
        # Check if columns exist
        if somamer_id not in ucsf_combined.columns or elisa_col not in ucsf_combined.columns:
            continue
        
        # Get valid data
        valid_data = ucsf_combined[[elisa_col, somamer_id]].dropna()
        
        if len(valid_data) < 10:
            continue
        
        # Calculate correlations (both raw and log-transformed)
        x_raw = valid_data[somamer_id]
        y_raw = valid_data[elisa_col]
        
        x_log = np.log1p(x_raw)
        y_log = np.log1p(y_raw)
        
        # Pearson correlation
        r_raw, p_raw = stats.pearsonr(x_raw, y_raw)
        r_log, p_log = stats.pearsonr(x_log, y_log)
        
        # Spearman correlation (rank-based, robust to outliers)
        rho, p_spearman = stats.spearmanr(x_raw, y_raw)
        
        # R² values
        r2_raw = r_raw ** 2
        r2_log = r_log ** 2
        
        # Quality classification
        if r2_log >= 0.60:
            quality = "EXCELLENT"
            color = "green"
        elif r2_log >= 0.40:
            quality = "GOOD"
            color = "lightgreen"
        elif r2_log >= 0.20:
            quality = "MODERATE"
            color = "yellow"
        else:
            quality = "POOR"
            color = "red"
        
        results.append({
            'SOMAmer_ID': somamer_id,
            'SOMAmer_Name': somamer_name,
            'ELISA_Target': elisa_col,
            'Pearson_r_raw': r_raw,
            'Pearson_r_log': r_log,
            'Spearman_rho': rho,
            'R²_raw': r2_raw,
            'R²_log': r2_log,
            'Variance_Explained_%': r2_log * 100,
            'p_value': p_log,
            'n_samples': len(valid_data),
            'Quality': quality,
            'Color': color
        })
    
    quality_df = pd.DataFrame(results)
    quality_df = quality_df.sort_values('R²_log', ascending=False)
    
    if print_results:
        print("\n" + "="*80)
        print("SOMAMER QUALITY ANALYSIS")
        print("Why GAP43/NRGN are GOOD and SNAP25/pTau SOMAmers are POOR")
        print("="*80)
        
        # Group by quality
        for quality_level in ['EXCELLENT', 'GOOD', 'MODERATE', 'POOR']:
            subset = quality_df[quality_df['Quality'] == quality_level]
            if len(subset) > 0:
                print(f"\n{quality_level} SURROGATES:")
                print("-" * 80)
                for _, row in subset.iterrows():
                    print(f"\n{row['SOMAmer_Name']} ({row['SOMAmer_ID']}) → {row['ELISA_Target']}:")
                    print(f"  Pearson r (log) = {row['Pearson_r_log']:.3f}")
                    print(f"  R² = {row['R²_log']:.3f} ({row['Variance_Explained_%']:.1f}% variance explained)")
                    print(f"  Spearman ρ = {row['Spearman_rho']:.3f}")
                    print(f"  p-value = {row['p_value']:.2e}")
                    print(f"  n = {row['n_samples']} samples")
        
        print("\n" + "="*80)
        print("INTERPRETATION")
        print("="*80)
        print("\nDIRECT MEASUREMENTS (EXCELLENT/GOOD):")
        print("  • GAP43 and NG36 SOMAmers directly measure their target proteins")
        print("  • High R² values (>60%) indicate strong concordance with ELISA")
        print("  • These can be used confidently for cross-platform validation")
        
        print("\nSURROGATE MARKERS (MODERATE/POOR):")
        print("  • STMN1/MAPT for pTau and SHANK3/SNAP25 for SNAP25 are indirect markers")
        print("  • Lower R² values (<40%) indicate they capture different biology")
        print("  • STMN1 is biologically related to tau but not identical")
        print("  • SHANK3 is synaptic but not the same as SNAP25")
        print("  • These require sensitivity analysis to validate their use")
        
        print("\n" + "="*80)
    
    return quality_df


def plot_somamer_quality_comparison(ucsf_combined, somamer_mapping, 
                                    save=False, output_dir=None):
    """
    Create scatter plots comparing good vs poor SOMAmers.
    """
    
    # Analyze quality first
    quality_df = analyze_somamer_quality(ucsf_combined, somamer_mapping, print_results=False)
    
    # Create figure
    n_somamers = len(quality_df)
    n_cols = 3
    n_rows = int(np.ceil(n_somamers / n_cols))
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 6, n_rows * 5))
    axes = axes.flatten() if n_somamers > 1 else [axes]
    
    for idx, (_, row) in enumerate(quality_df.iterrows()):
        ax = axes[idx]
        
        somamer_id = row['SOMAmer_ID']
        elisa_col = row['ELISA_Target']
        
        # Get data
        valid_data = ucsf_combined[[elisa_col, somamer_id]].dropna()
        x = np.log1p(valid_data[somamer_id])
        y = np.log1p(valid_data[elisa_col])
        
        # Scatter plot
        ax.scatter(x, y, alpha=0.6, s=50, color=row['Color'], edgecolors='black', linewidth=0.5)
        
        # Add regression line
        slope, intercept = np.polyfit(x, y, 1)
        x_line = np.linspace(x.min(), x.max(), 100)
        y_line = slope * x_line + intercept
        ax.plot(x_line, y_line, 'r--', linewidth=2, label='Linear fit')
        
        # Labels and title
        ax.set_xlabel(f'log({row["SOMAmer_Name"]} SOMAmer)', fontsize=12)
        ax.set_ylabel(f'log({elisa_col})', fontsize=12)
        ax.set_title(f'{row["SOMAmer_Name"]}: R² = {row["R²_log"]:.3f} ({row["Quality"]})', 
                    fontsize=14, fontweight='bold')
        
        # Add stats text
        stats_text = f'r = {row["Pearson_r_log"]:.3f}\np = {row["p_value"]:.2e}\nn = {row["n_samples"]}'
        ax.text(0.05, 0.95, stats_text, transform=ax.transAxes, 
               fontsize=10, verticalalignment='top',
               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        
        ax.grid(True, alpha=0.3)
    
    # Hide unused subplots
    for idx in range(n_somamers, len(axes)):
        axes[idx].axis('off')
    
    plt.tight_layout()
    
    # Save if requested
    if save and output_dir:
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        svg_path = output_path / "SOMAmer_Quality_Comparison.svg"
        png_path = output_path / "SOMAmer_Quality_Comparison.png"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        
        print(f"\nSaved: {svg_path}")
        print(f"Saved: {png_path}")
    
    return fig


def create_quality_summary_table(quality_df, save=False, output_dir=None):
    """
    Create formatted summary table of SOMAmer quality.
    """
    
    # Select and rename columns for display
    display_df = quality_df[[
        'SOMAmer_Name', 'SOMAmer_ID', 'ELISA_Target', 
        'Pearson_r_log', 'R²_log', 'Variance_Explained_%', 
        'p_value', 'n_samples', 'Quality'
    ]].copy()
    
    display_df.columns = [
        'SOMAmer', 'SeqID', 'ELISA Target',
        'Pearson r', 'R²', 'Variance (%)',
        'p-value', 'N', 'Quality'
    ]
    
    # Create styled table
    styled = display_df.style
    
    # Format numbers
    styled = styled.format({
        'Pearson r': '{:.3f}',
        'R²': '{:.3f}',
        'Variance (%)': '{:.1f}',
        'p-value': '{:.2e}'
    })
    
    # Color code by quality
    def color_quality(row):
        colors = {
            'EXCELLENT': 'background-color: #90EE90',
            'GOOD': 'background-color: #BFEFBF',
            'MODERATE': 'background-color: #FFFFE0',
            'POOR': 'background-color: #FFB6C1'
        }
        color = colors.get(row['Quality'], '')
        return [color] * len(row)
    
    styled = styled.apply(color_quality, axis=1)
    
    # Set caption
    styled = styled.set_caption("SOMAmer Quality Assessment: Direct vs Surrogate Markers")
    
    # Save if requested
    if save and output_dir:
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        csv_path = output_path / "SOMAmer_Quality_Summary.csv"
        display_df.to_csv(csv_path, index=False)
        print(f"\nSaved: {csv_path}")
    
    return styled


def format_r2_table_for_manuscript(r2_df):
    """
    Format R² table for publication (for sensitivity analysis results).
    """
    
    # Select key columns
    display_df = r2_df[[
        'Surrogate_Pair', 'SOMAmer_ID', 'ELISA_Target',
        'Pearson_r', 'R²', 'Variance_Explained_%',
        'p_value', 'n_samples', 'Bootstrap_Mean_r', 'Bootstrap_SD'
    ]].copy()
    
    # Rename for clarity
    display_df.columns = [
        'Surrogate Pair', 'SOMAmer ID', 'ELISA Target',
        'Pearson r', 'R²', 'Variance Explained (%)',
        'p-value', 'N', 'Bootstrap r (mean)', 'Bootstrap r (SD)'
    ]
    
    # Create styled table
    styled = display_df.style
    
    # Format numbers
    styled = styled.format({
        'Pearson r': '{:.3f}',
        'R²': '{:.3f}',
        'Variance Explained (%)': '{:.1f}',
        'p-value': '{:.2e}',
        'Bootstrap r (mean)': '{:.3f}',
        'Bootstrap r (SD)': '{:.3f}'
    })
    
    # Highlight high R² values
    def highlight_r2(val):
        if val >= 0.50:
            return 'background-color: #90EE90; font-weight: bold'
        elif val >= 0.30:
            return 'background-color: #BFEFBF'
        elif val >= 0.20:
            return 'background-color: #FFFFE0'
        else:
            return 'background-color: #FFB6C1'
    
    styled = styled.applymap(highlight_r2, subset=['R²'])
    
    # Set caption
    styled = styled.set_caption(
        "Table: R² Analysis for Surrogate Markers (STMN1 → pTau, SHANK3 → SNAP25)"
    )
    
    # Set table properties
    styled = styled.set_properties(**{
        'text-align': 'center',
        'font-size': '11pt',
        'border': '1px solid black'
    })
    
    # Set header properties
    styled = styled.set_table_styles([
        {'selector': 'th', 'props': [
            ('background-color', '#4CAF50'),
            ('color', 'white'),
            ('font-weight', 'bold'),
            ('text-align', 'center'),
            ('border', '1px solid black')
        ]},
        {'selector': 'caption', 'props': [
            ('font-size', '14pt'),
            ('font-weight', 'bold'),
            ('margin-bottom', '10px'),
            ('text-align', 'left')
        ]}
    ])
    
    return styled
