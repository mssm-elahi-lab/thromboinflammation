"""
Cross-Cohort Cluster Validation Helper Functions

This module provides functions for:
1. Validating cluster assignments across cohorts
2. Computing cluster concordance metrics (ARI, NMI)
3. Aligning cluster labels between cohorts
4. Visualizing cluster stability

Author: Thromboinflammation Analysis Pipeline
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from scipy.optimize import linear_sum_assignment
from typing import Dict, List, Tuple, Optional
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


def align_cluster_labels(
    reference_labels: np.ndarray,
    target_labels: np.ndarray
) -> Tuple[np.ndarray, Dict[int, int]]:
    """
    Align cluster labels from target to reference using Hungarian algorithm.
    
    This finds the optimal mapping between cluster labels to maximize
    agreement between the two clusterings.
    """
    # Get unique labels (excluding noise -1)
    ref_unique = set(reference_labels) - {-1}
    tgt_unique = set(target_labels) - {-1}
    
    if not ref_unique or not tgt_unique:
        return target_labels.copy(), {}
    
    # Create contingency matrix
    max_label = max(max(ref_unique), max(tgt_unique)) + 1
    contingency = np.zeros((max_label, max_label))
    
    for ref, tgt in zip(reference_labels, target_labels):
        if ref >= 0 and tgt >= 0:
            contingency[ref, tgt] += 1
    
    # Use Hungarian algorithm to find optimal assignment
    # We want to maximize overlap, so negate for minimization
    row_ind, col_ind = linear_sum_assignment(-contingency)
    
    # Create mapping
    label_mapping = {}
    for r, c in zip(row_ind, col_ind):
        if c in tgt_unique:
            label_mapping[c] = r
    
    # Apply mapping
    aligned_labels = target_labels.copy()
    for old_label, new_label in label_mapping.items():
        aligned_labels[target_labels == old_label] = new_label
    
    return aligned_labels, label_mapping


def compute_cluster_concordance(
    labels1: np.ndarray,
    labels2: np.ndarray,
    exclude_noise: bool = True
) -> Dict[str, float]:
    """
    Compute concordance metrics between two clusterings.
    """
    if exclude_noise:
        mask = (labels1 >= 0) & (labels2 >= 0)
        l1 = labels1[mask]
        l2 = labels2[mask]
    else:
        l1 = labels1
        l2 = labels2
    
    if len(l1) == 0:
        return {'ARI': np.nan, 'NMI': np.nan, 'Percent_Agreement': np.nan}
    
    ari = adjusted_rand_score(l1, l2)
    nmi = normalized_mutual_info_score(l1, l2)
    
    # Align labels and compute percent agreement
    aligned_l2, _ = align_cluster_labels(l1, l2)
    percent_agreement = (l1 == aligned_l2).mean() * 100
    
    return {
        'ARI': ari,
        'NMI': nmi,
        'Percent_Agreement': percent_agreement
    }


def validate_clusters_across_cohorts(
    discovery_cluster_df: pd.DataFrame,
    validation_datasets: Dict[str, pd.DataFrame],
    validated_seq_ids: List[str],
    seq_to_gene: Dict[str, str],
    clustering_func,
    clustering_kwargs: Dict = None
) -> Dict[str, Dict]:
    """
    Validate cluster assignments across multiple cohorts.
    """
    if clustering_kwargs is None:
        clustering_kwargs = {}
    
    validation_results = {}
    
    for cohort_name, expr_df in validation_datasets.items():
        print(f"\nValidating on {cohort_name}...")
        
        # Filter to available mediators
        available = [seq_id for seq_id in validated_seq_ids if seq_id in expr_df.columns]
        
        if len(available) < 10:
            print(f"  Skipping {cohort_name}: only {len(available)} mediators available")
            continue
        
        # Subset expression
        mediator_expr = expr_df[available].copy()
        
        # Get gene symbols
        protein_ids = available
        gene_symbols = [seq_to_gene.get(seq_id, seq_id) for seq_id in available]
        
        # Run clustering
        try:
            val_cluster_df, _, _, _ = clustering_func(
                mediator_expr,
                protein_ids,
                gene_symbols,
                **clustering_kwargs
            )
        except Exception as e:
            print(f"  Error clustering {cohort_name}: {e}")
            continue
        
        # Merge with discovery to compare
        merged = discovery_cluster_df[['SOMAmer_ID', 'Cluster']].merge(
            val_cluster_df[['SOMAmer_ID', 'Cluster']],
            on='SOMAmer_ID',
            how='inner',
            suffixes=('_Discovery', f'_{cohort_name}')
        )
        
        if len(merged) < 5:
            print(f"  Skipping {cohort_name}: only {len(merged)} common proteins")
            continue
        
        # Compute concordance
        discovery_labels = merged['Cluster_Discovery'].values
        validation_labels = merged[f'Cluster_{cohort_name}'].values
        
        metrics = compute_cluster_concordance(discovery_labels, validation_labels)
        
        # Align labels
        aligned_labels, label_mapping = align_cluster_labels(discovery_labels, validation_labels)
        
        # Find proteins that changed clusters
        changed_mask = discovery_labels != aligned_labels
        changed_proteins = merged.loc[changed_mask, 'SOMAmer_ID'].tolist()
        
        validation_results[cohort_name] = {
            'cluster_df': val_cluster_df,
            'merged_df': merged,
            'metrics': metrics,
            'label_mapping': label_mapping,
            'aligned_labels': aligned_labels,
            'changed_proteins': changed_proteins,
            'n_proteins': len(merged),
            'n_changed': len(changed_proteins)
        }
        
        print(f"  {cohort_name}: ARI={metrics['ARI']:.3f}, NMI={metrics['NMI']:.3f}, "
              f"Agreement={metrics['Percent_Agreement']:.1f}%")
        print(f"  {len(changed_proteins)} proteins changed clusters")
    
    return validation_results


def plot_cluster_stability(
    discovery_cluster_df: pd.DataFrame,
    validation_results: Dict[str, Dict],
    seq_to_gene: Dict[str, str],
    output_dir: str,
    figure_prefix: str = 'Extended Data Figure 7'
) -> None:
    """
    Create visualization of cluster stability across cohorts.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    n_cohorts = len(validation_results)
    if n_cohorts == 0:
        print("No validation results to plot")
        return
    
    # Create summary figure
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    
    # Panel A: Concordance metrics bar chart
    cohort_names = list(validation_results.keys())
    ari_values = [validation_results[c]['metrics']['ARI'] for c in cohort_names]
    nmi_values = [validation_results[c]['metrics']['NMI'] for c in cohort_names]
    
    x = np.arange(len(cohort_names))
    width = 0.35
    
    axes[0].bar(x - width/2, ari_values, width, label='ARI', color='#3498DB')
    axes[0].bar(x + width/2, nmi_values, width, label='NMI', color='#E74C3C')
    axes[0].set_ylabel('Score', fontsize=12, fontweight='bold')
    axes[0].set_xlabel('Validation Cohort', fontsize=12, fontweight='bold')
    axes[0].set_title('Cluster Concordance Metrics', fontsize=14, fontweight='bold')
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(cohort_names, rotation=45, ha='right')
    axes[0].legend()
    axes[0].set_ylim(0, 1)
    axes[0].axhline(y=0.5, color='gray', linestyle='--', alpha=0.5, label='Random')
    
    # Panel B: Percent agreement
    agreement_values = [validation_results[c]['metrics']['Percent_Agreement'] for c in cohort_names]
    
    axes[1].bar(cohort_names, agreement_values, color='#2ECC71')
    axes[1].set_ylabel('Percent Agreement (%)', fontsize=12, fontweight='bold')
    axes[1].set_xlabel('Validation Cohort', fontsize=12, fontweight='bold')
    axes[1].set_title('Cluster Assignment Agreement', fontsize=14, fontweight='bold')
    axes[1].set_xticklabels(cohort_names, rotation=45, ha='right')
    axes[1].set_ylim(0, 100)
    
    plt.tight_layout()
    
    fig.savefig(output_dir / f'{figure_prefix} - D - Cluster Stability.png', dpi=600, bbox_inches='tight')
    fig.savefig(output_dir / f'{figure_prefix} - D - Cluster Stability.svg', bbox_inches='tight')
    plt.close(fig)
    
    # Create cross-tabulation heatmaps for each validation cohort
    for cohort_name, results in validation_results.items():
        merged = results['merged_df']
        
        fig, ax = plt.subplots(figsize=(8, 6))
        
        crosstab = pd.crosstab(
            merged['Cluster_Discovery'],
            merged[f'Cluster_{cohort_name}'],
            margins=True,
            margins_name='Total'
        )
        
        sns.heatmap(
            crosstab.iloc[:-1, :-1],  # Exclude margins for heatmap
            annot=True,
            fmt='d',
            cmap='Blues',
            ax=ax
        )
        
        ax.set_xlabel(f'{cohort_name} Cluster', fontsize=12, fontweight='bold')
        ax.set_ylabel('Discovery Cluster', fontsize=12, fontweight='bold')
        ax.set_title(f'Cluster Cross-tabulation: Discovery vs {cohort_name}\n'
                     f'ARI={results["metrics"]["ARI"]:.3f}, NMI={results["metrics"]["NMI"]:.3f}',
                     fontsize=12, fontweight='bold')
        
        plt.tight_layout()
        
        fig.savefig(output_dir / f'{figure_prefix} - E - Crosstab {cohort_name}.png', dpi=600, bbox_inches='tight')
        fig.savefig(output_dir / f'{figure_prefix} - E - Crosstab {cohort_name}.svg', bbox_inches='tight')
        plt.close(fig)
    
    print(f"Stability figures saved to {output_dir}")


def create_stability_summary_table(
    discovery_cluster_df: pd.DataFrame,
    validation_results: Dict[str, Dict],
    seq_to_gene: Dict[str, str],
    output_path: str
) -> pd.DataFrame:
    """
    Create summary table of cluster stability across cohorts.
    """
    # Start with discovery assignments
    stability_df = discovery_cluster_df[['SOMAmer_ID', 'Gene_Symbol', 'Cluster']].copy()
    stability_df = stability_df.rename(columns={'Cluster': 'Discovery_Cluster'})
    
    # Add functional label if available
    if 'Functional_Cluster' in discovery_cluster_df.columns:
        stability_df['Functional_Label'] = discovery_cluster_df['Functional_Cluster']
    
    # Add validation cohort assignments
    for cohort_name, results in validation_results.items():
        val_df = results['cluster_df'][['SOMAmer_ID', 'Cluster']].copy()
        val_df = val_df.rename(columns={'Cluster': f'{cohort_name}_Cluster'})
        
        stability_df = stability_df.merge(val_df, on='SOMAmer_ID', how='left')
    
    # Calculate stability score (proportion of cohorts with same cluster)
    cluster_cols = [c for c in stability_df.columns if c.endswith('_Cluster') and c != 'Discovery_Cluster']
    
    if cluster_cols:
        def calc_stability(row):
            discovery = row['Discovery_Cluster']
            matches = sum(1 for col in cluster_cols if row[col] == discovery)
            return matches / len(cluster_cols) if cluster_cols else 1.0
        
        stability_df['Stability_Score'] = stability_df.apply(calc_stability, axis=1)
    
    # Sort by stability score
    if 'Stability_Score' in stability_df.columns:
        stability_df = stability_df.sort_values('Stability_Score', ascending=False)
    
    # Save
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    stability_df.to_csv(str(output_path).replace('.xlsx', '.csv'), index=False)
    stability_df.to_excel(output_path, index=False)
    
    print(f"Stability table saved to {output_path}")
    
    return stability_df
