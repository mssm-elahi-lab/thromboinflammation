"""
Helper functions for integrating hierarchical clustering results into mediation visualizations.

"Functionally-themed clusters are described but not shown in figures/tables. 
Need empirically-derived clustering methodology."

This module loads clustering results from R analysis (Mediator_Functional_Clustering.Rmd)
and integrates them into Python mediation visualizations.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Rectangle
import os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


def LoadClusterAssignments(cluster_file_path=None):
    """
    Load hierarchical cluster assignments from R analysis.
    """
    if cluster_file_path is None:
        # Default path relative to repository root
        cluster_file_path = '../../../Results/Tables/GNPC/mediator_cluster_assignments.csv'
    
    # Load cluster assignments
    cluster_df = pd.read_csv(cluster_file_path)
    
    # Create dictionaries for easy lookup
    cluster_dict = dict(zip(cluster_df['SeqID'], cluster_df['Cluster_Final']))
    gene_to_cluster = dict(zip(cluster_df['Gene'], cluster_df['Cluster_Final']))
    
    return cluster_df, cluster_dict, gene_to_cluster


def LoadClusterEnrichment(enrichment_file_path=None, top_n=5):
    """
    Load pathway enrichment results for each cluster.
    """
    if enrichment_file_path is None:
        enrichment_file_path = '../../../Results/Tables/GNPC/cluster_enrichment_top.xlsx'
    
    try:
        enrichment_df = pd.read_excel(enrichment_file_path)
        
        # Extract cluster number from Module column (e.g., "Module_1" -> 1)
        enrichment_df['Cluster'] = enrichment_df['Module'].str.extract(r'(\d+)').astype(int)
        
        # Get top pathways per cluster
        top_enrichment = enrichment_df.groupby('Cluster').head(top_n)
        
        # Assign functional labels based on top pathways
        cluster_functions = {}
        for cluster_id in enrichment_df['Cluster'].unique():
            cluster_pathways = enrichment_df[enrichment_df['Cluster'] == cluster_id]
            pathway_text = ' '.join(cluster_pathways['Term'].head(3).str.lower())
            
            # Determine function based on pathway keywords
            if 'vascular' in pathway_text or 'angiogen' in pathway_text or 'endothel' in pathway_text:
                func_label = 'Vascular/Angiogenesis'
            elif 'immune' in pathway_text or 'inflammat' in pathway_text or 'cytokine' in pathway_text:
                func_label = 'Immune/Inflammatory'
            elif 'coagulation' in pathway_text or 'platelet' in pathway_text or 'hemostasis' in pathway_text:
                func_label = 'Coagulation/Hemostasis'
            elif 'metabol' in pathway_text or 'glycol' in pathway_text:
                func_label = 'Metabolic'
            elif 'signal' in pathway_text or 'receptor' in pathway_text:
                func_label = 'Cell Signaling'
            elif 'adhesion' in pathway_text or 'migration' in pathway_text or 'extracellular' in pathway_text:
                func_label = 'Cell Adhesion/ECM'
            else:
                func_label = 'Mixed Function'
            
            cluster_functions[cluster_id] = func_label
        
        return top_enrichment, cluster_functions
    
    except FileNotFoundError:
        print(f"Warning: Enrichment file not found at {enrichment_file_path}")
        return None, {}


def AnnotateWithClusters(df_dict, cluster_dict):
    """
    Add cluster annotations to mediation result DataFrames.
    """
    df_dict_annotated = {}
    
    for cohort_name, df in df_dict.items():
        df_copy = df.copy()
        
        # Add cluster column
        df_copy['Cluster'] = df_copy.index.map(cluster_dict)
        
        # Fill missing clusters with 0 (unstable/unassigned)
        df_copy['Cluster'] = df_copy['Cluster'].fillna(0).astype(int)
        
        df_dict_annotated[cohort_name] = df_copy
    
    return df_dict_annotated


def PlotClusterSummary(cluster_df, cluster_functions=None, save_path=None, figsize=(12, 8)):
    """
    Create summary visualization of cluster assignments.
    """
    fig, axes = plt.subplots(2, 2, figsize=figsize)
    
    # Color palette for clusters
    cluster_colors = {1: '#E41A1C', 2: '#377EB8', 3: '#4DAF4A', 4: '#984EA3'}
    
    # 1. Cluster sizes
    ax1 = axes[0, 0]
    cluster_sizes = cluster_df['Cluster_Final'].value_counts().sort_index()
    cluster_sizes = cluster_sizes[cluster_sizes.index > 0]  # Exclude cluster 0 (unstable)
    
    bars = ax1.bar(
        [f'Module {i}' for i in cluster_sizes.index],
        cluster_sizes.values,
        color=[cluster_colors.get(i, 'gray') for i in cluster_sizes.index],
        edgecolor='black',
        linewidth=1.5
    )
    
    # Add value labels
    for bar in bars:
        height = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width()/2., height,
                f'{int(height)}',
                ha='center', va='bottom', fontsize=12, fontweight='bold')
    
    ax1.set_ylabel('Number of Proteins', fontsize=12, fontweight='bold')
    ax1.set_title('Cluster Sizes', fontsize=14, fontweight='bold')
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    
    # 2. Stability score distribution
    ax2 = axes[0, 1]
    stability_bins = [0, 0.5, 0.75, 1.0]
    stability_labels = ['Low\n(<0.5)', 'Moderate\n(0.5-0.75)', 'High\n(>0.75)']
    stability_counts = pd.cut(cluster_df['Stability_Score'], bins=stability_bins, 
                              labels=stability_labels, include_lowest=True).value_counts()
    
    bars2 = ax2.bar(
        stability_counts.index,
        stability_counts.values,
        color='#00c697',
        edgecolor='black',
        linewidth=1.5
    )
    
    for bar in bars2:
        height = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width()/2., height,
                f'{int(height)}',
                ha='center', va='bottom', fontsize=12, fontweight='bold')
    
    ax2.set_ylabel('Number of Proteins', fontsize=12, fontweight='bold')
    ax2.set_title('Cluster Stability Across Cohorts', fontsize=14, fontweight='bold')
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    
    # 3. UMAP with clusters
    ax3 = axes[1, 0]
    for cluster_id in sorted(cluster_df['Cluster_Final'].unique()):
        if cluster_id == 0:
            continue
        cluster_data = cluster_df[cluster_df['Cluster_Final'] == cluster_id]
        ax3.scatter(
            cluster_data['UMAP1'],
            cluster_data['UMAP2'],
            c=cluster_colors.get(cluster_id, 'gray'),
            label=f'Module {cluster_id}',
            s=100,
            alpha=0.7,
            edgecolors='black',
            linewidth=1
        )
    
    ax3.set_xlabel('UMAP 1', fontsize=12, fontweight='bold')
    ax3.set_ylabel('UMAP 2', fontsize=12, fontweight='bold')
    ax3.set_title('UMAP Projection by Cluster', fontsize=14, fontweight='bold')
    ax3.legend(frameon=False, fontsize=10)
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    
    # 4. Functional annotations (if provided)
    ax4 = axes[1, 1]
    if cluster_functions:
        func_text = []
        for cluster_id in sorted([k for k in cluster_functions.keys() if k > 0]):
            func_text.append(f"Module {cluster_id}: {cluster_functions[cluster_id]}")
        
        ax4.text(0.1, 0.9, '\n\n'.join(func_text), 
                transform=ax4.transAxes,
                fontsize=11,
                verticalalignment='top',
                fontfamily='monospace',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
        ax4.set_title('Functional Annotations', fontsize=14, fontweight='bold')
    else:
        ax4.text(0.5, 0.5, 'No enrichment data available', 
                transform=ax4.transAxes,
                ha='center', va='center', fontsize=12)
    
    ax4.axis('off')
    
    plt.tight_layout()
    
    # Save if path provided
    if save_path:
        output_dir = os.path.dirname(save_path)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir, exist_ok=True)
        
        fig.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
        fig.savefig(f'{save_path}.svg', bbox_inches='tight')
        print(f"Saved: {save_path}.png")
        print(f"Saved: {save_path}.svg")
    
    return fig


def GenerateClusterSupplementaryTable(cluster_df, enrichment_df=None, output_path=None):
    """
    Generate comprehensive supplementary table with cluster assignments and enrichment.
    """
    # Create base table
    supp_table = cluster_df[['SeqID', 'Gene', 'Cluster_Final', 'Stability_Score']].copy()
    supp_table = supp_table.rename(columns={
        'SeqID': 'SOMAmer_SeqID',
        'Gene': 'Gene_Symbol',
        'Cluster_Final': 'Functional_Module',
        'Stability_Score': 'Cross_Cohort_Stability'
    })
    
    # Add functional annotations if enrichment available
    if enrichment_df is not None:
        # Get top pathway per cluster
        top_pathways = enrichment_df.groupby('Cluster').first()['Term'].to_dict()
        supp_table['Top_Enriched_Pathway'] = supp_table['Functional_Module'].map(top_pathways)
    
    # Sort by cluster then gene name
    supp_table = supp_table.sort_values(['Functional_Module', 'Gene_Symbol'])
    
    # Save if path provided
    if output_path:
        output_dir = os.path.dirname(output_path)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir, exist_ok=True)
        
        supp_table.to_excel(output_path, index=False)
        print(f"Saved: {output_path}")
    
    return supp_table


def AddClusterAnnotationToHeatmap(ax, protein_order, cluster_dict, seqid_to_target):
    """
    Add cluster color bars to the side of a heatmap.
    """
    cluster_colors = {0: '#CCCCCC', 1: '#E41A1C', 2: '#377EB8', 3: '#4DAF4A', 4: '#984EA3'}
    
    # Get cluster for each protein
    clusters = [cluster_dict.get(pid, 0) for pid in protein_order]
    
    # Add color bar on the left side
    for i, (pid, cluster) in enumerate(zip(protein_order, clusters)):
        color = cluster_colors.get(cluster, '#CCCCCC')
        rect = Rectangle(
            (-0.5, i - 0.5), 0.3, 1,
            facecolor=color,
            edgecolor='black',
            linewidth=0.5,
            transform=ax.transData,
            clip_on=False
        )
        ax.add_patch(rect)
    
    # Add legend
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=cluster_colors[1], edgecolor='black', label='Module 1'),
        Patch(facecolor=cluster_colors[2], edgecolor='black', label='Module 2'),
        Patch(facecolor=cluster_colors[3], edgecolor='black', label='Module 3'),
        Patch(facecolor=cluster_colors[4], edgecolor='black', label='Module 4')
    ]
    
    ax.legend(
        handles=legend_elements,
        loc='upper left',
        bbox_to_anchor=(1.05, 1),
        frameon=True,
        title='Functional\nModule',
        title_fontsize=10,
        fontsize=9
    )
