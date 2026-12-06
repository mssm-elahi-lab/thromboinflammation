"""
Cluster Visualization Helper Functions

This module provides functions for:
1. UMAP visualization with cluster coloring
2. Hierarchical clustering heatmaps with custom colormaps
3. Pathway enrichment visualization panels
4. Combined multi-panel figures

Author: Thromboinflammation Analysis Pipeline
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import gseapy as gp
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


# Custom blue-yellow colormap (matching RNA-seq analysis)
BLUE_YELLOW_COLORS = ['#5DADE2', 'white', '#F4D03F']
BLUE_YELLOW_CMAP = LinearSegmentedColormap.from_list('blue_yellow', BLUE_YELLOW_COLORS, N=100)

# Functional cluster colors
CLUSTER_COLORS = {
    'Vascular': '#E74C3C',      # Red
    'Inflammatory': '#3498DB',   # Blue  
    'Synaptic': '#2ECC71',       # Green
    'Unassigned': '#95A5A6',     # Gray
    -1: '#95A5A6',               # Noise (gray)
    0: '#E74C3C',                # Cluster 0
    1: '#3498DB',                # Cluster 1
    2: '#2ECC71',                # Cluster 2
    3: '#9B59B6',                # Cluster 3
    4: '#F39C12',                # Cluster 4
}


def get_cluster_color(cluster_id, functional_label=None):
    """Get color for a cluster based on ID or functional label."""
    if functional_label and functional_label in CLUSTER_COLORS:
        return CLUSTER_COLORS[functional_label]
    return CLUSTER_COLORS.get(cluster_id, '#95A5A6')


def plot_umap_clusters(
    cluster_df: pd.DataFrame,
    color_by: str = 'Cluster',
    title: str = 'UMAP Clustering of Validated Mediators',
    figsize: Tuple[int, int] = (12, 10),
    show_labels: bool = True,
    label_fontsize: int = 7,
    ax: Optional[plt.Axes] = None,
    save_path: Optional[str] = None
) -> plt.Figure:
    """
    Plot UMAP embedding with cluster coloring.
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.get_figure()
    
    # Get unique clusters
    unique_clusters = sorted(cluster_df[color_by].unique())
    
    for cluster_id in unique_clusters:
        mask = cluster_df[color_by] == cluster_id
        color = get_cluster_color(cluster_id)
        
        # Handle noise points (-1)
        label = f"Noise (n={mask.sum()})" if cluster_id == -1 else f"Cluster {cluster_id} (n={mask.sum()})"
        
        ax.scatter(
            cluster_df.loc[mask, 'UMAP1'],
            cluster_df.loc[mask, 'UMAP2'],
            c=color,
            label=label,
            s=100,
            alpha=0.8,
            edgecolors='white',
            linewidth=0.5
        )
    
    # Add gene labels
    if show_labels:
        for _, row in cluster_df.iterrows():
            ax.annotate(
                row['Gene_Symbol'],
                (row['UMAP1'], row['UMAP2']),
                fontsize=label_fontsize,
                alpha=0.8,
                ha='center',
                va='bottom',
                xytext=(0, 5),
                textcoords='offset points'
            )
    
    ax.set_xlabel('UMAP1', fontsize=12, fontweight='bold')
    ax.set_ylabel('UMAP2', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend(loc='upper right', fontsize=10)
    ax.set_facecolor('#f8f9fa')
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    if save_path:
        fig.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
        fig.savefig(f'{save_path}.svg', bbox_inches='tight')
    
    return fig


def plot_cluster_heatmap(
    corr_matrix: pd.DataFrame,
    cluster_df: pd.DataFrame,
    seq_to_gene: Dict[str, str],
    title: str = 'Spearman Correlation Matrix',
    figsize: Tuple[int, int] = (14, 12),
    cmap: str = 'blue_yellow',
    save_path: Optional[str] = None
) -> plt.Figure:
    """
    Plot correlation heatmap with hierarchical clustering.
    """
    # Use custom colormap if specified
    if cmap == 'blue_yellow':
        colormap = BLUE_YELLOW_CMAP
    else:
        colormap = cmap
    
    # Get gene labels
    gene_labels = [seq_to_gene.get(seq_id, seq_id) for seq_id in corr_matrix.columns]
    
    # Create clustermap with hierarchical clustering
    g = sns.clustermap(
        corr_matrix,
        xticklabels=gene_labels,
        yticklabels=gene_labels,
        cmap=colormap,
        center=0,
        vmin=-1, vmax=1,
        figsize=figsize,
        dendrogram_ratio=(0.15, 0.15),
        cbar_pos=(0.02, 0.8, 0.03, 0.15),
        method='ward',
        metric='euclidean'
    )
    
    g.ax_heatmap.set_title(title, fontsize=14, fontweight='bold', pad=20)
    g.ax_heatmap.tick_params(axis='x', rotation=90, labelsize=6)
    g.ax_heatmap.tick_params(axis='y', labelsize=6)
    
    if save_path:
        g.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
        g.savefig(f'{save_path}.svg', bbox_inches='tight')
    
    return g.fig


def run_pathway_enrichment(
    gene_list: List[str],
    libraries: List[str] = None,
    alpha: float = 0.05
) -> pd.DataFrame:
    """
    Run pathway enrichment analysis using gseapy/Enrichr.
    """
    if libraries is None:
        libraries = [
            'GO_Biological_Process_2025',
            'GO_Cellular_Component_2025',
            'GO_Molecular_Function_2025',
            'Reactome_Pathways_2024',
            'WikiPathways_2024_Human'
        ]
    
    # Clean gene list
    gene_list_clean = [str(g) for g in gene_list if g and str(g) != 'nan']
    
    if len(gene_list_clean) < 2:
        return pd.DataFrame()
    
    try:
        enr = gp.enrichr(
            gene_list=gene_list_clean,
            gene_sets=libraries,
            organism='human',
            outdir=None,
            cutoff=1.0
        )
        
        results = enr.results.copy()
        results['-log10(P)'] = -np.log10(results['P-value'].clip(lower=1e-300))
        results['-log10(AdjP)'] = -np.log10(results['Adjusted P-value'].clip(lower=1e-300))
        
        return results
        
    except Exception as e:
        print(f"Error in enrichment: {e}")
        return pd.DataFrame()


def classify_pathway_function(term: str) -> str:
    """
    Classify a pathway term into functional category.
    """
    term_lower = term.lower()
    
    VASCULAR_KEYWORDS = [
        'vascular', 'endothel', 'angiogen', 'vessel', 'blood', 'coagul',
        'fibrin', 'notch', 'smooth muscle', 'pericyte', 'barrier',
        'extracel', 'matrix', 'adhesion', 'integrin', 'cadherin', 'collagen'
    ]
    
    INFLAMMATORY_KEYWORDS = [
        'inflam', 'immune', 'cytokine', 'chemokine', 'microglia', 'macrophage',
        'lysosom', 'phagocyt', 'complement', 'interleukin', 'TNF', 'NF-kB',
        'toll', 'pattern recognition', 'innate', 'adaptive', 'fibrosis'
    ]
    
    SYNAPTIC_KEYWORDS = [
        'synap', 'neuron', 'axon', 'dendrit', 'vesicle', 'neurotrans',
        'glutamat', 'GABA', 'dopamin', 'serotonin', 'acetylchol',
        'postsynap', 'presynap', 'neural', 'brain', 'oligodendro'
    ]
    
    vascular_score = sum(1 for kw in VASCULAR_KEYWORDS if kw in term_lower)
    inflammatory_score = sum(1 for kw in INFLAMMATORY_KEYWORDS if kw in term_lower)
    synaptic_score = sum(1 for kw in SYNAPTIC_KEYWORDS if kw in term_lower)
    
    max_score = max(vascular_score, inflammatory_score, synaptic_score)
    
    if max_score == 0:
        return 'Other'
    elif vascular_score == max_score:
        return 'Vascular'
    elif inflammatory_score == max_score:
        return 'Inflammatory'
    else:
        return 'Synaptic'


def assign_functional_labels(
    cluster_df: pd.DataFrame,
    enrichment_results: Dict[int, pd.DataFrame],
    alpha: float = 0.05
) -> Tuple[pd.DataFrame, Dict[int, str]]:
    """
    Assign functional labels to clusters based on pathway enrichment.
    """
    cluster_function_scores = {}
    
    for cluster_id, enr_df in enrichment_results.items():
        if cluster_id == -1:  # Skip noise
            continue
            
        if enr_df.empty:
            cluster_function_scores[cluster_id] = {'Vascular': 0, 'Inflammatory': 0, 'Synaptic': 0, 'Other': 0}
            continue
        
        # Filter significant pathways
        sig_df = enr_df[enr_df['Adjusted P-value'] < alpha]
        
        if sig_df.empty:
            cluster_function_scores[cluster_id] = {'Vascular': 0, 'Inflammatory': 0, 'Synaptic': 0, 'Other': 0}
            continue
        
        # Classify pathways and weight by -log10(p-value)
        sig_df = sig_df.copy()
        sig_df['Functional_Category'] = sig_df['Term'].apply(classify_pathway_function)
        
        scores = sig_df.groupby('Functional_Category')['-log10(AdjP)'].sum().to_dict()
        cluster_function_scores[cluster_id] = {
            'Vascular': scores.get('Vascular', 0),
            'Inflammatory': scores.get('Inflammatory', 0),
            'Synaptic': scores.get('Synaptic', 0),
            'Other': scores.get('Other', 0)
        }
    
    # Assign labels based on dominant category
    cluster_to_function = {}
    for cluster_id, scores in cluster_function_scores.items():
        functional_scores = {k: v for k, v in scores.items() if k != 'Other'}
        
        if not functional_scores or max(functional_scores.values()) == 0:
            cluster_to_function[cluster_id] = 'Unassigned'
        else:
            cluster_to_function[cluster_id] = max(functional_scores, key=functional_scores.get)
    
    # Handle noise cluster
    cluster_to_function[-1] = 'Unassigned'
    
    # Add to DataFrame
    cluster_df = cluster_df.copy()
    cluster_df['Functional_Cluster'] = cluster_df['Cluster'].map(cluster_to_function)
    
    return cluster_df, cluster_to_function


def plot_pathway_enrichment_panel(
    enrichment_df: pd.DataFrame,
    cluster_name: str,
    top_n: int = 15,
    ax: Optional[plt.Axes] = None,
    figsize: Tuple[int, int] = (10, 8)
) -> Optional[plt.Axes]:
    """
    Create dotplot for pathway enrichment results.
    """
    if enrichment_df.empty:
        return None
    
    # Filter significant and get top
    sig_results = enrichment_df[enrichment_df['Adjusted P-value'] < 0.05]
    if sig_results.empty:
        sig_results = enrichment_df
    
    top_results = sig_results.nsmallest(top_n, 'Adjusted P-value').copy()
    
    if top_results.empty:
        return None
    
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    
    # Parse gene counts
    top_results['Gene_Count'] = top_results['Overlap'].apply(
        lambda x: int(x.split('/')[0]) if '/' in str(x) else 1
    )
    
    # Clean term names
    top_results['Clean_Term'] = top_results['Term'].apply(
        lambda x: x[:50] + '...' if len(x) > 50 else x
    )
    
    # Sort by -log10(p-value)
    top_results = top_results.sort_values('-log10(AdjP)', ascending=True)
    
    # Create dotplot
    scatter = ax.scatter(
        top_results['-log10(AdjP)'],
        range(len(top_results)),
        c=top_results['Gene_Count'],
        s=top_results['Gene_Count'] * 30,
        cmap='Purples',
        alpha=0.8,
        edgecolors='black',
        linewidth=0.5
    )
    
    ax.set_yticks(range(len(top_results)))
    ax.set_yticklabels(top_results['Clean_Term'], fontsize=8)
    ax.set_xlabel('-log10(Adjusted P-value)', fontsize=10, fontweight='bold')
    ax.set_title(cluster_name, fontsize=12, fontweight='bold')
    ax.axvline(x=-np.log10(0.05), color='red', linestyle='--', alpha=0.5)
    
    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax, shrink=0.5)
    cbar.set_label('Gene Count', fontsize=9)
    
    return ax


def create_cluster_figure(
    cluster_df: pd.DataFrame,
    corr_matrix: pd.DataFrame,
    enrichment_results: Dict[int, pd.DataFrame],
    seq_to_gene: Dict[str, str],
    cluster_to_function: Dict[int, str],
    output_dir: str,
    figure_prefix: str = 'Figure 4'
) -> None:
    """
    Create complete multi-panel cluster figure.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Panel A: UMAP with functional labels
    fig_umap = plot_umap_clusters(
        cluster_df,
        color_by='Functional_Cluster' if 'Functional_Cluster' in cluster_df.columns else 'Cluster',
        title='Functional Clustering of Validated Mediators\n(HDBSCAN)',
        save_path=str(output_dir / f'{figure_prefix} - A - Functional Clustering')
    )
    plt.close(fig_umap)
    
    # Panel B: Hierarchical heatmap
    fig_heatmap = plot_cluster_heatmap(
        corr_matrix,
        cluster_df,
        seq_to_gene,
        title='Spearman Correlation Matrix - Validated Mediators',
        save_path=str(output_dir / f'{figure_prefix} - B - Correlation Heatmap')
    )
    plt.close(fig_heatmap)
    
    # Panel C: Pathway enrichment per cluster
    n_clusters = len([c for c in cluster_df['Cluster'].unique() if c >= 0])
    
    if n_clusters > 0 and enrichment_results:
        fig, axes = plt.subplots(1, n_clusters, figsize=(8 * n_clusters, 10))
        if n_clusters == 1:
            axes = [axes]
        
        for idx, cluster_id in enumerate(sorted([c for c in cluster_df['Cluster'].unique() if c >= 0])):
            if cluster_id in enrichment_results:
                func_label = cluster_to_function.get(cluster_id, f'Cluster {cluster_id}')
                plot_pathway_enrichment_panel(
                    enrichment_results[cluster_id],
                    f"{func_label} (Cluster {cluster_id})",
                    ax=axes[idx]
                )
        
        plt.suptitle('Pathway Enrichment by Functional Cluster', fontsize=14, fontweight='bold', y=1.02)
        plt.tight_layout()
        
        fig.savefig(output_dir / f'{figure_prefix} - C - Pathway Enrichment.png', dpi=600, bbox_inches='tight')
        fig.savefig(output_dir / f'{figure_prefix} - C - Pathway Enrichment.svg', bbox_inches='tight')
        plt.close(fig)
    
    print(f"Figures saved to {output_dir}")
