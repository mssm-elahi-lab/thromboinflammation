# Improved PCA Analysis with Better Visualizations and DE-based Protein Groups

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import numpy as np
from helper_regression import *
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()
# IMPROVED PCA LOADINGS VISUALIZATION

def plot_pca_loadings_improved(loadings_series, explained_variance, pc_name, 
                             figsize=(12, 8), top_n=None, color_positive='steelblue', 
                             color_negative='lightcoral'):
    """
    Create an improved PCA loadings plot with better formatting and annotations
    """
    
    # If top_n specified, get the most extreme loadings
    if top_n:
        n_each = top_n // 2
        top_positive = loadings_series.tail(n_each)
        top_negative = loadings_series.head(n_each)
        loadings_to_plot = pd.concat([top_negative, top_positive])
    else:
        loadings_to_plot = loadings_series

    display(loadings_to_plot)
    # Create colors based on positive/negative values
    colors = [color_positive if v > 0 else color_negative for v in loadings_to_plot]
    
    # Create the plot
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create horizontal bar plot
    bars = ax.barh(range(len(loadings_to_plot)), loadings_to_plot.values, color=colors)
    
    # Customize the plot
    ax.set_yticks(range(len(loadings_to_plot)))
    ax.set_yticklabels(loadings_to_plot.index, fontsize=10)
    ax.set_xlabel('Loading Value', fontsize=14)
    ax.set_title(f'{pc_name} Loadings\nExplained Variance = {explained_variance:.1f}%', 
                fontsize=16, pad=20)
    
    # Add vertical line at x=0
    ax.axvline(x=0, color='black', linestyle='-', alpha=0.3, linewidth=0.8)
        
    # Add legend
    legend_elements = [plt.Rectangle((0,0),1,1, facecolor=color_positive, label='Positive'),
                      plt.Rectangle((0,0),1,1, facecolor=color_negative, label='Negative')]
    ax.legend(handles=legend_elements, loc='lower right')
    
    # Improve layout
    plt.tight_layout()
    
    return fig, ax

# DEFINE CELL TYPE-SPECIFIC PROTEIN GROUPS FROM DE RESULTS

def get_proteins_for_cell_type(cell_type, de_results_df, target_to_seqid_dict, available_proteins):
    """
    Get proteins for a specific cell type from DE results
    """
    # Filter DE results for this cell type
    cell_type_genes = de_results_df[
        (de_results_df['cluster'] == cell_type) & 
        (de_results_df['p_val_adj'] < 0.05)
    ]['gene'].tolist()
    
    # Convert to sequence IDs using the mapping
    seqids = [target_to_seqid_dict.get(gene, gene) for gene in cell_type_genes]
    
    # Filter to only include proteins available in our dataset
    available_seqids = [seqid for seqid in seqids if seqid in available_proteins]
    
    return available_seqids

# RUN PCA FOR EACH CELL TYPE GROUP

def run_cell_type_pca(protein_group, group_name, df, n_components=2):
    """
    Run PCA for a specific cell type protein group
    """
    if len(protein_group) < 3:
        print(f"Skipping {group_name}: insufficient proteins ({len(protein_group)})")
        return None, None, None
    
    print(f"\nRunning PCA for {group_name} ({len(protein_group)} proteins)")
    
    # Run PCA
    X_group = df[protein_group].dropna()
    if len(X_group) < 10:
        print(f"Skipping {group_name}: insufficient samples ({len(X_group)})")
        return None, None, None
        
    X_scaled = StandardScaler().fit_transform(X_group)
    pca = PCA(n_components=n_components)
    pcs = pca.fit_transform(X_scaled)
    
    # Store PC scores
    for i in range(n_components):
        df.loc[X_group.index, f'{group_name}_PC{i+1}'] = pcs[:, i]
    
    return pca, X_group.index, pcs

# REGRESSION ANALYSIS FUNCTION

def analyze_cell_type_associations(group_name = None, pca_result = None, clinical_outcomes = None, imaging_outcomes = None, df = None):
    """
    Run regression analysis for a cell type group's PC scores
    """
    
    # Define PC variables
    pc_vars = [f'{group_name}_PC1', f'{group_name}_PC2']
    outcome_vars = clinical_outcomes + imaging_outcomes
    
    # Create comparisons
    comparisons = create_comparisons(
        x_vars=pc_vars,
        y_vars=outcome_vars,
        adjustment_vars=['Age', 'Female']
    )
    
    # Run regressions
    print(df.shape)
    results, summary_table = run_multiple_regressions(df, comparisons)
    
    # Filter significant results
    significant_results = summary_table[summary_table['p_value_x'] < 0.05].sort_values('p_value_x')    
    return results, summary_table, significant_results

# VISUALIZATION FUNCTION FOR CELL TYPE ASSOCIATIONS
def plot_cell_type_associations(group_name, association_data, df, max_plots=6):
    """
    Create visualization for top associations of a cell type group
    using plot_multiple_regressions.
    """
    significant_results = association_data['significant']
    
    if significant_results.empty:
        print(f"No significant associations found for {group_name}")
        return
    
    # select top hits
    top_results = significant_results.head(min(max_plots, len(significant_results)))
    n_plots = len(top_results)
    
    # layout
    n_cols = min(3, n_plots)
    n_rows = (n_plots + n_cols - 1) // n_cols
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(8*n_cols, 6*n_rows))
    
    # flatten axes array
    if n_plots == 1:
        axes = [axes]
    else:
        axes = axes.flatten()
    
    # build specs for run_multiple_regressions & plot
    comparison_specs = []
    for ax, (_, row) in zip(axes, top_results.iterrows()):
        comparison_specs.append({
            'x_var':         row['x_column'],
            'y_var':         row['y_column'],
            'logtransformX': False,
            'logtransformY': False,
            'ax':            ax
        })
    
    # run all regressions
    results_list, summary_table = run_multiple_regressions(df, comparison_specs)
    
    # plot them in one shot
    fig = plot_multiple_regressions(
        df,
        results_list,
        comparison_specs,
        plot_adjusted=True,
        scatter=False,
        analysis='Mediator',
        figsize=(8*n_cols, 6*n_rows)
    )
    
    # set individual titles
    for spec in comparison_specs:
        spec['ax'].set_title(f"{spec['x_var']} → {spec['y_var']}", fontsize=12)
    
    # overall title + cleanup
    plt.suptitle(f"Top {group_name} PC Associations", fontsize=16, y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(f'../../Results/pathways/figures/main_figures/Figure 4 - D - {group_name}_PC_Associations.png',
                dpi=600, bbox_inches='tight')
    plt.show()
    return summary_table
