import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Rectangle
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

def PlotMediationHeatmap(
    df_dict,
    validation_results_dict,
    save_path,
    seqid_to_target=None,
    figsize=(16, 20),
    cmap='blue_yellow',
    vmin=None,
    vmax=None,
    show_colorbar=True,
    mark_invalidated=True,
    sort_by_discovery=True
):
    """
    Create a heatmap of indirect effect sizes across cohorts with validation markers.
    """
    
    # Get protein dictionary
    if seqid_to_target is None:
        try:
            from helper_mediation_validation import LoadDictionary
            seqid_to_target = LoadDictionary()
        except:
            seqid_to_target = {}
    
    # Get cohort names
    cohort_names = list(df_dict.keys())
    discovery_cohort = cohort_names[0]
    validation_cohorts = cohort_names[1:]
    
    # Get common proteins
    common_proteins = set(df_dict[discovery_cohort].index)
    for cohort_df in df_dict.values():
        common_proteins &= set(cohort_df.index)
    common_proteins = sorted(common_proteins)
    
    # Create matrix for indirect effects
    effect_matrix = pd.DataFrame(index=common_proteins, columns=cohort_names)
    
    for cohort_name, cohort_df in df_dict.items():
        for protein in common_proteins:
            if protein in cohort_df.index:
                effect_matrix.at[protein, cohort_name] = cohort_df.at[protein, 'Indirect_Effect']
    
    # Convert to numeric
    effect_matrix = effect_matrix.astype(float)
    
    # Sort by discovery effect magnitude if requested
    if sort_by_discovery:
        discovery_effects = effect_matrix[discovery_cohort].abs()
        effect_matrix = effect_matrix.loc[discovery_effects.sort_values(ascending=True).index]
    
    # Map proteins to gene names (after sorting)
    protein_to_gene = {p: seqid_to_target.get(p, p) for p in effect_matrix.index}
    gene_labels = [protein_to_gene[p] for p in effect_matrix.index]
    effect_matrix.index = gene_labels
    
    # Get validation status for each protein (check if ANY cohort invalidated it)
    protein_validation_status = {}  # gene_name -> bool (True if any invalidated)
    for val_cohort in validation_cohorts:
        comparison_key = f"{discovery_cohort}_vs_{val_cohort}"
        if comparison_key in validation_results_dict:
            val_results = validation_results_dict[comparison_key]
            for _, row in val_results.iterrows():
                protein = row['Protein']
                gene_name = protein_to_gene.get(protein, seqid_to_target.get(protein, protein))
                category = row['Validation_Category']
                # Mark as invalidated if not "Complete" validation
                if category != 'Complete':
                    protein_validation_status[gene_name] = True
                elif gene_name not in protein_validation_status:
                    protein_validation_status[gene_name] = False
    
    # Set color limits if not provided
    if vmin is None or vmax is None:
        max_abs = effect_matrix.abs().max().max()
        vmin = -max_abs
        vmax = max_abs
    
    # Create custom blue-yellow colormap (matching RNA-seq analysis)
    # Blue (#5DADE2) -> White -> Yellow (#F4D03F)
    if cmap == 'blue_yellow':
        colors = ['#5DADE2', 'white', '#F4D03F']
        n_bins = 100
        cmap = LinearSegmentedColormap.from_list('blue_yellow', colors, N=n_bins)
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create heatmap
    sns.heatmap(
        effect_matrix,
        cmap=cmap,
        center=0,
        vmin=vmin,
        vmax=vmax,
        cbar=show_colorbar,
        cbar_kws={'label': 'Indirect Effect', 'shrink': 0.8},
        linewidths=0.5,
        linecolor='lightgray',
        ax=ax,
        square=False,
        xticklabels=True,
        yticklabels=True
    )
    
    # Color y-axis labels: validated=bold black, invalidated=light red with low opacity
    if mark_invalidated:
        yticklabels = ax.get_yticklabels()
        for idx, label in enumerate(yticklabels):
            gene_name = label.get_text()
            if protein_validation_status.get(gene_name, False):
                # Invalidated: non-bold light red with low opacity
                label.set_color('red')
                label.set_alpha(0.4)  # Light opacity
                label.set_fontweight('normal')
            else:
                # Validated: bold black
                label.set_color('black')
                label.set_fontweight('bold')
    
    # Styling
    ax.set_xlabel('Cohort', fontsize=18, fontweight='bold')
    ax.set_ylabel('Protein', fontsize=18, fontweight='bold')
    ax.set_title('Mediation Analysis: Indirect Effect Sizes Across Cohorts', 
                 fontsize=20, fontweight='bold', pad=20)
    
    # Rotate x-axis labels for better readability
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=16)
    
    # Add legend for red text
    if mark_invalidated:
        legend_elements = [
            mpatches.Patch(facecolor='white', edgecolor='black', label='Validated (black text)'),
            mpatches.Patch(facecolor='red', edgecolor='black', label='Invalidated (red text)')
        ]
        ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.15, 1), 
                 frameon=True, fontsize=12, title='Validation Status')
    
    plt.tight_layout()
    
    # Save figure
    import os
    output_dir = os.path.dirname(save_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
    fig.savefig(f'{save_path}.svg', bbox_inches='tight')
    
    return fig
