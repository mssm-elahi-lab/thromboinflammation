"""
Consensus Clustering Helper Functions for Multi-Cohort Analysis

This module provides functions for:
1. Running independent clustering on multiple cohorts
2. Building co-association matrices from multiple clustering runs
3. Deriving consensus cluster assignments
4. Computing stability scores based on cross-cohort agreement

The consensus approach avoids single-cohort bias by giving equal weight
to all cohorts when determining final cluster assignments.

Author: Thromboinflammation Analysis Pipeline
"""

import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from typing import Tuple, Dict, List, Optional, Callable
import warnings


def cluster_single_cohort(
    expr_df: pd.DataFrame,
    protein_ids: List[str],
    clustering_func: Callable,
    clustering_kwargs: Dict
) -> np.ndarray:
    """
    Run clustering on a single cohort and return cluster labels.
    """
    # Filter to available proteins
    available = [p for p in protein_ids if p in expr_df.columns]
    filtered_expr = expr_df[available].copy()
    
    # Create gene symbols (use protein IDs as placeholders)
    gene_symbols = available
    
    # Run clustering
    result = clustering_func(
        filtered_expr,
        available,
        gene_symbols,
        **clustering_kwargs
    )
    
    # Extract labels (first return value is cluster_df)
    if isinstance(result, tuple):
        cluster_df = result[0]
    else:
        cluster_df = result
    
    # Create full label array with -1 for missing proteins
    labels = np.full(len(protein_ids), -1, dtype=int)
    for i, pid in enumerate(protein_ids):
        if pid in available:
            idx = available.index(pid)
            labels[i] = cluster_df.iloc[idx]['Cluster']
    
    return labels


def cluster_single_cohort_hierarchical(
    expr_df: pd.DataFrame,
    protein_ids: List[str],
    n_clusters: int = 4,
    correlation_method: str = 'spearman',
    linkage_method: str = 'average'
) -> np.ndarray:
    """
    Run hierarchical clustering on a single cohort using correlation distance.
    
    This approach directly clusters on the correlation distance matrix,
    which is more stable and interpretable than HDBSCAN for small datasets.
    """
    # Filter to available proteins
    available = [p for p in protein_ids if p in expr_df.columns]
    filtered_expr = expr_df[available].copy()
    
    # Compute correlation matrix
    corr_matrix = filtered_expr.corr(method=correlation_method)
    
    # Convert to distance matrix
    dist_matrix = 1 - corr_matrix.values
    np.fill_diagonal(dist_matrix, 0)
    dist_matrix = (dist_matrix + dist_matrix.T) / 2
    
    # Convert to condensed form for linkage
    condensed_dist = squareform(dist_matrix)
    
    # Hierarchical clustering
    Z = linkage(condensed_dist, method=linkage_method)
    
    # Cut tree to get desired number of clusters
    cluster_labels = fcluster(Z, n_clusters, criterion='maxclust') - 1  # 0-indexed
    
    # Create full label array with -1 for missing proteins
    labels = np.full(len(protein_ids), -1, dtype=int)
    for i, pid in enumerate(protein_ids):
        if pid in available:
            idx = available.index(pid)
            labels[i] = cluster_labels[idx]
    
    return labels


def build_coassociation_matrix(
    all_labels: Dict[str, np.ndarray],
    protein_ids: List[str]
) -> pd.DataFrame:
    """
    Build a co-association matrix from multiple clustering runs.
    
    The co-association matrix entry (i,j) represents the proportion of
    cohorts where proteins i and j were assigned to the same cluster.
    """
    n_proteins = len(protein_ids)
    coassoc = np.zeros((n_proteins, n_proteins))
    counts = np.zeros((n_proteins, n_proteins))
    
    for cohort_name, labels in all_labels.items():
        for i in range(n_proteins):
            for j in range(n_proteins):
                # Only count if both proteins have valid assignments
                if labels[i] >= 0 and labels[j] >= 0:
                    counts[i, j] += 1
                    if labels[i] == labels[j]:
                        coassoc[i, j] += 1
    
    # Normalize by number of valid comparisons
    with np.errstate(divide='ignore', invalid='ignore'):
        coassoc_normalized = np.where(counts > 0, coassoc / counts, 0)
    
    # Ensure diagonal is 1
    np.fill_diagonal(coassoc_normalized, 1.0)
    
    return pd.DataFrame(
        coassoc_normalized,
        index=protein_ids,
        columns=protein_ids
    )


def consensus_clustering_from_coassociation(
    coassoc_matrix: pd.DataFrame,
    n_clusters: int = 3,
    method: str = 'average'
) -> np.ndarray:
    """
    Derive consensus clusters from co-association matrix using hierarchical clustering.
    """
    # Convert similarity to distance
    dist_matrix = 1 - coassoc_matrix.values
    
    # Ensure diagonal is 0 and matrix is symmetric
    np.fill_diagonal(dist_matrix, 0)
    dist_matrix = (dist_matrix + dist_matrix.T) / 2
    
    # Convert to condensed form for linkage
    condensed_dist = squareform(dist_matrix)
    
    # Hierarchical clustering
    Z = linkage(condensed_dist, method=method)
    
    # Cut tree to get desired number of clusters
    labels = fcluster(Z, n_clusters, criterion='maxclust') - 1  # 0-indexed
    
    return labels


def compute_consensus_stability_scores(
    consensus_labels: np.ndarray,
    coassoc_matrix: pd.DataFrame
) -> np.ndarray:
    """
    Compute stability scores based on how well each protein fits its consensus cluster.
    
    The stability score for protein i is the average co-association with other
    proteins in the same consensus cluster.
    """
    n_proteins = len(consensus_labels)
    stability_scores = np.zeros(n_proteins)
    
    for i in range(n_proteins):
        cluster_i = consensus_labels[i]
        # Find other proteins in same cluster
        same_cluster = np.where(consensus_labels == cluster_i)[0]
        same_cluster = same_cluster[same_cluster != i]  # Exclude self
        
        if len(same_cluster) > 0:
            # Average co-association with cluster members
            stability_scores[i] = coassoc_matrix.values[i, same_cluster].mean()
        else:
            stability_scores[i] = 1.0  # Singleton cluster
    
    return stability_scores


def run_consensus_clustering_hierarchical(
    cohort_datasets: Dict[str, pd.DataFrame],
    protein_ids: List[str],
    gene_symbols: List[str],
    n_clusters: int = 4,
    correlation_method: str = 'spearman',
    linkage_method: str = 'average',
    min_cohorts: int = 2
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, np.ndarray]]:
    """
    Run consensus clustering across multiple cohorts using hierarchical clustering.
    
    This approach uses hierarchical clustering on correlation distance matrices,
    which produces more stable and granular clusters than HDBSCAN for small datasets.
    """
    print("Running hierarchical consensus clustering across cohorts...")
    print("=" * 60)
    
    # Step 1: Run hierarchical clustering independently on each cohort
    cohort_labels = {}
    for cohort_name, expr_df in cohort_datasets.items():
        print(f"\nClustering {cohort_name}...")
        try:
            labels = cluster_single_cohort_hierarchical(
                expr_df,
                protein_ids,
                n_clusters=n_clusters,
                correlation_method=correlation_method,
                linkage_method=linkage_method
            )
            cohort_labels[cohort_name] = labels
            n_valid = (labels >= 0).sum()
            n_clusters_found = len(set(labels[labels >= 0]))
            print(f"  {n_valid}/{len(protein_ids)} proteins clustered into {n_clusters_found} clusters")
        except Exception as e:
            print(f"  Error clustering {cohort_name}: {e}")
            continue
    
    if len(cohort_labels) < min_cohorts:
        raise ValueError(f"Only {len(cohort_labels)} cohorts clustered successfully, need at least {min_cohorts}")
    
    # Step 2: Build co-association matrix
    print("\nBuilding co-association matrix...")
    coassoc_matrix = build_coassociation_matrix(cohort_labels, protein_ids)
    
    # Step 3: Derive consensus clusters from co-association matrix
    print(f"Deriving consensus clusters (target: {n_clusters})...")
    consensus_labels = consensus_clustering_from_coassociation(
        coassoc_matrix,
        n_clusters=n_clusters,
        method=linkage_method
    )
    
    # Step 4: Compute stability scores
    stability_scores = compute_consensus_stability_scores(consensus_labels, coassoc_matrix)
    
    # Step 5: Create consensus DataFrame
    consensus_df = pd.DataFrame({
        'SOMAmer_ID': protein_ids,
        'Gene_Symbol': gene_symbols,
        'Consensus_Cluster': consensus_labels,
        'Stability_Score': stability_scores
    })
    
    # Add per-cohort cluster assignments
    for cohort_name, labels in cohort_labels.items():
        consensus_df[f'{cohort_name}_Cluster'] = labels
    
    # Print summary
    print("\n" + "=" * 60)
    print("CONSENSUS CLUSTERING SUMMARY")
    print("=" * 60)
    print(f"Cohorts used: {list(cohort_labels.keys())}")
    print(f"Proteins clustered: {len(protein_ids)}")
    print(f"Consensus clusters: {len(set(consensus_labels))}")
    print(f"\nCluster distribution:")
    for c in sorted(set(consensus_labels)):
        n = (consensus_labels == c).sum()
        avg_stability = stability_scores[consensus_labels == c].mean()
        print(f"  Cluster {c}: {n} proteins (avg stability: {avg_stability:.3f})")
    
    return consensus_df, coassoc_matrix, cohort_labels


def run_consensus_clustering(
    cohort_datasets: Dict[str, pd.DataFrame],
    protein_ids: List[str],
    gene_symbols: List[str],
    clustering_func: Callable,
    clustering_kwargs: Dict,
    n_clusters: int = 3,
    linkage_method: str = 'average',
    min_cohorts: int = 2
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, np.ndarray]]:
    """
    Run consensus clustering across multiple cohorts.
    """
    print("Running consensus clustering across cohorts...")
    print("=" * 60)
    
    # Step 1: Run clustering independently on each cohort
    cohort_labels = {}
    for cohort_name, expr_df in cohort_datasets.items():
        print(f"\nClustering {cohort_name}...")
        try:
            labels = cluster_single_cohort(
                expr_df,
                protein_ids,
                clustering_func,
                clustering_kwargs
            )
            cohort_labels[cohort_name] = labels
            n_valid = (labels >= 0).sum()
            n_clusters_found = len(set(labels[labels >= 0]))
            print(f"  {n_valid}/{len(protein_ids)} proteins clustered into {n_clusters_found} clusters")
        except Exception as e:
            print(f"  Error clustering {cohort_name}: {e}")
            continue
    
    if len(cohort_labels) < min_cohorts:
        raise ValueError(f"Only {len(cohort_labels)} cohorts clustered successfully, need at least {min_cohorts}")
    
    # Step 2: Build co-association matrix
    print("\nBuilding co-association matrix...")
    coassoc_matrix = build_coassociation_matrix(cohort_labels, protein_ids)
    
    # Step 3: Derive consensus clusters
    print(f"Deriving consensus clusters (target: {n_clusters})...")
    consensus_labels = consensus_clustering_from_coassociation(
        coassoc_matrix,
        n_clusters=n_clusters,
        method=linkage_method
    )
    
    # Step 4: Compute stability scores
    stability_scores = compute_consensus_stability_scores(consensus_labels, coassoc_matrix)
    
    # Step 5: Create consensus DataFrame
    consensus_df = pd.DataFrame({
        'SOMAmer_ID': protein_ids,
        'Gene_Symbol': gene_symbols,
        'Consensus_Cluster': consensus_labels,
        'Stability_Score': stability_scores
    })
    
    # Add per-cohort cluster assignments
    for cohort_name, labels in cohort_labels.items():
        consensus_df[f'{cohort_name}_Cluster'] = labels
    
    # Print summary
    print("\n" + "=" * 60)
    print("CONSENSUS CLUSTERING SUMMARY")
    print("=" * 60)
    print(f"Cohorts used: {list(cohort_labels.keys())}")
    print(f"Proteins clustered: {len(protein_ids)}")
    print(f"Consensus clusters: {len(set(consensus_labels))}")
    print(f"\nCluster distribution:")
    for c in sorted(set(consensus_labels)):
        n = (consensus_labels == c).sum()
        avg_stability = stability_scores[consensus_labels == c].mean()
        print(f"  Cluster {c}: {n} proteins (avg stability: {avg_stability:.3f})")
    
    return consensus_df, coassoc_matrix, cohort_labels


def compute_consensus_agreement_metrics(
    cohort_labels: Dict[str, np.ndarray],
    consensus_labels: np.ndarray
) -> pd.DataFrame:
    """
    Compute agreement metrics between each cohort and the consensus.
    """
    metrics = []
    
    for cohort_name, labels in cohort_labels.items():
        # Filter to proteins with valid assignments in both
        valid_mask = labels >= 0
        
        if valid_mask.sum() == 0:
            continue
        
        cohort_valid = labels[valid_mask]
        consensus_valid = consensus_labels[valid_mask]
        
        # Compute metrics
        ari = adjusted_rand_score(consensus_valid, cohort_valid)
        nmi = normalized_mutual_info_score(consensus_valid, cohort_valid)
        
        # Compute agreement (requires aligning labels first)
        # Use simple agreement based on cluster structure
        agreement = compute_pairwise_agreement(consensus_valid, cohort_valid)
        
        metrics.append({
            'Cohort': cohort_name,
            'ARI': ari,
            'NMI': nmi,
            'Agreement': agreement,
            'N_Proteins': valid_mask.sum()
        })
    
    return pd.DataFrame(metrics)


def compute_pairwise_agreement(labels1: np.ndarray, labels2: np.ndarray) -> float:
    """
    Compute pairwise agreement between two clusterings.
    
    Agreement is the proportion of protein pairs that are either:
    - In the same cluster in both clusterings, or
    - In different clusters in both clusterings
    """
    n = len(labels1)
    if n < 2:
        return 1.0
    
    agree = 0
    total = 0
    
    for i in range(n):
        for j in range(i + 1, n):
            same_in_1 = labels1[i] == labels1[j]
            same_in_2 = labels2[i] == labels2[j]
            if same_in_1 == same_in_2:
                agree += 1
            total += 1
    
    return agree / total if total > 0 else 1.0


def identify_unstable_proteins(
    consensus_df: pd.DataFrame,
    stability_threshold: float = 0.5
) -> pd.DataFrame:
    """
    Identify proteins with low stability scores (inconsistent clustering).
    """
    unstable_mask = consensus_df['Stability_Score'] < stability_threshold
    return consensus_df[unstable_mask].copy()
