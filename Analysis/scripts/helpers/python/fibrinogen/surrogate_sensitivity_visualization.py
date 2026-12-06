# SURROGATE SENSITIVITY VISUALIZATION MODULE
# 2-Column Subplot Layout: Histogram + KDE

import math
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]


def plot_surrogate_sensitivity(sensitivity_results, output_dir=None, 
                               figsize_per_row=5, save_figures=True, show_plot=True,
                               figure_number=None):
    """
    Create 2-column visualization of surrogate sensitivity analysis.
    """
    
    # Count unique SOMAmer-ELISA pairs
    num_pairs = len(sensitivity_results)
    
    # Create 2-column layout: Column 1 = Histogram, Column 2 = KDE
    n_rows = num_pairs
    n_cols = 2  # Fixed: 2 columns per row
    
    # Create figure with 2 columns per pair (wider for legends outside)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(18, n_rows*figsize_per_row))
    
    # Handle single pair case
    if n_rows == 1:
        axes = axes.reshape(1, -1)
    
    # Summary results
    summary_data = []
    
    # Track max density for y-axis scaling
    max_density_overall = 0
    
    # For each SOMAmer-ELISA pair, create histogram + KDE plots
    for i, (unique_key, results) in enumerate(sensitivity_results.items()):
        if i >= n_rows:
            break
        
        # Get axes for this pair
        ax_hist = axes[i, 0]  # Column 1: Histogram
        ax_kde = axes[i, 1]   # Column 2: KDE
        
        # Calculate statistics
        chosen_mean = np.mean(results['chosen_correlations'])
        random_mean = np.mean(results['random_correlations'])
        chosen_std = np.std(results['chosen_correlations'])
        random_std = np.std(results['random_correlations'])
        
        # Perform statistical test (Mann-Whitney for non-parametric comparison)
        u_stat, p_value = stats.mannwhitneyu(
            results['chosen_correlations'], 
            results['random_correlations'],
            alternative='greater'  # Test if chosen is greater than random
        )
        
        # Get names for titles
        somamer_name = results['somamer_name']
        target_elisa = results['target_elisa']
        
        # COLUMN 1: HISTOGRAM PLOT
        
        # Plot random distribution (gray, lower opacity)
        sns.histplot(results['random_correlations'], ax=ax_hist, color='gray', 
                    alpha=0.5, label='Random SOMAmers', kde=False, bins=50)
        
        # Plot chosen distribution (blue, higher opacity, fewer bins for visibility)
        sns.histplot(results['chosen_correlations'], ax=ax_hist, color='blue', 
                    alpha=0.8, label='Chosen SOMAmer', kde=False, 
                    bins=15, linewidth=2, edgecolor='darkblue')
        
        # Add vertical lines for means
        ax_hist.axvline(chosen_mean, color='blue', linestyle='--', linewidth=2.5,
                       label=f'Chosen μ={chosen_mean:.3f}')
        ax_hist.axvline(random_mean, color='gray', linestyle='--', linewidth=2.5,
                       label=f'Random μ={random_mean:.3f}')
        
        # Labels and title for histogram
        ax_hist.set_xlabel('Absolute Correlation', fontsize=12, fontweight='bold')
        ax_hist.set_ylabel('Frequency', fontsize=12, fontweight='bold')
        ax_hist.set_title(f"{somamer_name} → {target_elisa}\nHistogram", 
                         fontsize=13, fontweight='bold')
        ax_hist.legend(fontsize=10, loc='upper left', bbox_to_anchor=(1.02, 1), 
                      borderaxespad=0, frameon=True, fancybox=True, shadow=True)
        ax_hist.grid(True, alpha=0.3, linestyle='--')
        
        # COLUMN 2: KDE PLOT
        
        # Plot KDE for random (gray) and track max density
        kde_random = sns.kdeplot(results['random_correlations'], ax=ax_kde, color='gray', 
                   linewidth=3, label='Random SOMAmers', fill=True, alpha=0.3)
        
        # Plot KDE for chosen (blue, thicker line) and track max density
        kde_chosen = sns.kdeplot(results['chosen_correlations'], ax=ax_kde, color='blue', 
                   linewidth=4, label='Chosen SOMAmer', fill=True, alpha=0.4)
        
        # Get current y-axis limits to track maximum
        current_ylim = ax_kde.get_ylim()
        max_density_overall = max(max_density_overall, current_ylim[1])
        
        # Add vertical lines for means
        ax_kde.axvline(chosen_mean, color='blue', linestyle='--', linewidth=2.5,
                      label=f'Chosen μ={chosen_mean:.3f}')
        ax_kde.axvline(random_mean, color='gray', linestyle='--', linewidth=2.5,
                      label=f'Random μ={random_mean:.3f}')
        
        # Add shaded confidence intervals (±1 SD)
        ax_kde.axvspan(chosen_mean - chosen_std, chosen_mean + chosen_std, 
                      alpha=0.2, color='blue', label=f'Chosen ±1 SD')
        ax_kde.axvspan(random_mean - random_std, random_mean + random_std, 
                      alpha=0.2, color='gray', label=f'Random ±1 SD')
        
        # Labels and title for KDE
        ax_kde.set_xlabel('Absolute Correlation', fontsize=12, fontweight='bold')
        ax_kde.set_ylabel('Density', fontsize=12, fontweight='bold')
        ax_kde.set_title(f"{somamer_name} → {target_elisa}\nKDE (p={p_value:.2e})", 
                        fontsize=13, fontweight='bold')
        ax_kde.legend(fontsize=10, loc='upper left', bbox_to_anchor=(1.02, 1), 
                     borderaxespad=0, frameon=True, fancybox=True, shadow=True)
        ax_kde.grid(True, alpha=0.3, linestyle='--')
        
        # Add statistics text box to KDE plot (moved to avoid legend)
        stats_text = (f"Effect Size: {(chosen_mean - random_mean) / random_std:.2f}\n"
                     f"Chosen: {chosen_mean:.3f} ± {chosen_std:.3f}\n"
                     f"Random: {random_mean:.3f} ± {random_std:.3f}")
        ax_kde.text(0.02, 0.97, stats_text,
                   transform=ax_kde.transAxes, fontsize=10,
                   verticalalignment='top', horizontalalignment='left',
                   bbox=dict(boxstyle='round', facecolor='white', alpha=0.9, 
                            edgecolor='black', linewidth=1))
        
        # Add to summary
        summary_data.append({
            'SOMAmer': somamer_name,
            'SOMAmer_ID': results['somamer_id'],
            'Target_ELISA': target_elisa,
            'Chosen_Corr_Mean': f"{chosen_mean:.3f}",
            'Chosen_Corr_SD': f"{chosen_std:.3f}",
            'Random_Corr_Mean': f"{random_mean:.3f}",
            'Random_Corr_SD': f"{random_std:.3f}",
            'p_value': p_value,
            'Effect_Size': (chosen_mean - random_mean) / random_std,
            'Significant': 'Yes' if p_value < 0.05 else 'No'
        })
    
    # Set consistent y-axis limits for all KDE plots to show full distributions
    # Add 10% padding to max density
    y_max = max_density_overall * 1.1
    for i in range(n_rows):
        axes[i, 1].set_ylim(0, y_max)
    
    # Adjust layout to accommodate legends outside plot area
    plt.tight_layout(rect=[0, 0, 0.85, 1])
    
    # Save figures if requested
    if save_figures:
        # Set default output directory if not provided
        if output_dir is None:
            output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
        else:
            output_path = Path(output_dir)
        
        output_path.mkdir(parents=True, exist_ok=True)
        
        # Generate filename with optional numbering
        if figure_number:
            fig_prefix = f"Extended Data Figure {figure_number}"
        else:
            fig_prefix = "Extended Data Figure"
        
        svg_path = output_path / f"{fig_prefix} - B-H - Surrogate Sensitivity Analysis.svg"
        png_path = output_path / f"{fig_prefix} - B-H - Surrogate Sensitivity Analysis.png"
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        print("\nFigures saved:")
        print(f"   - {svg_path}")
        print(f"   - {png_path}")
    
    # Show plot if requested
    if show_plot:
        plt.show()
    
    return summary_data, fig
