"""
HDBSCAN Clustering Helper Functions for Mediator Functional Clustering

This module provides functions for:
1. Computing correlation-based distance matrices
2. Running UMAP dimensionality reduction
3. Running HDBSCAN clustering
4. Computing cluster stability scores

Author: Thromboinflammation Analysis Pipeline
"""

import pandas as pd
import numpy as np
import umap
import hdbscan
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score, silhouette_samples
from sklearn.decomposition import PCA
from typing import Tuple, Dict, List, Optional


def compute_correlation_distance(
    expr_df: pd.DataFrame,
    method: str = 'spearman'
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compute correlation matrix and distance matrix from expression data.
    """
    # Compute correlation matrix
    corr_matrix = expr_df.corr(method=method)
    
    # Convert to distance matrix
    dist_matrix = 1 - corr_matrix
    
    # Ensure diagonal is 0 and matrix is symmetric
    np.fill_diagonal(dist_matrix.values, 0)
    dist_matrix = (dist_matrix + dist_matrix.T) / 2
    
    return corr_matrix, dist_matrix


def run_umap_embedding(
    dist_matrix: pd.DataFrame,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    n_components: int = 2,
    random_state: int = 42
) -> np.ndarray:
    """
    Run UMAP dimensionality reduction on distance matrix.
    """
    reducer = umap.UMAP(
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        n_components=n_components,
        metric='precomputed',
        random_state=random_state
    )
    
    embedding = reducer.fit_transform(dist_matrix.values)
    
    return embedding


def run_pca_embedding(
    dist_matrix: pd.DataFrame,
    n_components: int = 2,
    random_state: int = 42
) -> Tuple[np.ndarray, PCA]:
    """
    Run PCA dimensionality reduction on distance matrix.
    
    PCA is less parameter-dependent than UMAP, providing more reproducible
    and unbiased visualization of the clustering structure.
    """
    pca = PCA(n_components=n_components, random_state=random_state)
    embedding = pca.fit_transform(dist_matrix.values)
    
    return embedding, pca


def run_hdbscan_clustering(
    embedding: np.ndarray,
    min_cluster_size: int = 5,
    min_samples: int = 2,
    cluster_selection_method: str = 'eom'
) -> Tuple[np.ndarray, hdbscan.HDBSCAN]:
    """
    Run HDBSCAN clustering on UMAP embedding.
    """
    clusterer = hdbscan.HDBSCAN(
        min_cluster_size=min_cluster_size,
        min_samples=min_samples,
        metric='euclidean',
        cluster_selection_method=cluster_selection_method
    )
    
    labels = clusterer.fit_predict(embedding)
    
    return labels, clusterer


def tune_hdbscan_parameters(
    embedding: np.ndarray,
    min_cluster_sizes: List[int] = [3, 5, 7, 10],
    min_samples_options: List[int] = [1, 2, 3, 5],
    target_clusters: int = 3
) -> Dict:
    """
    Tune HDBSCAN parameters to find optimal clustering.
    """
    results = {
        'all_results': {},
        'best_params': None,
        'best_labels': None,
        'best_n_clusters': None
    }
    
    best_diff = float('inf')
    
    for min_cluster_size in min_cluster_sizes:
        for min_samples in min_samples_options:
            labels, clusterer = run_hdbscan_clustering(
                embedding,
                min_cluster_size=min_cluster_size,
                min_samples=min_samples
            )
            
            n_clusters = len(set(labels)) - (1 if -1 in labels else 0)
            n_noise = (labels == -1).sum()
            
            key = f"mcs{min_cluster_size}_ms{min_samples}"
            results['all_results'][key] = {
                'labels': labels,
                'n_clusters': n_clusters,
                'n_noise': n_noise,
                'min_cluster_size': min_cluster_size,
                'min_samples': min_samples,
                'clusterer': clusterer
            }
            
            # Check if this is closer to target
            diff = abs(n_clusters - target_clusters)
            if diff < best_diff or (diff == best_diff and n_noise < results['all_results'].get(results['best_params'], {}).get('n_noise', float('inf'))):
                best_diff = diff
                results['best_params'] = key
                results['best_labels'] = labels
                results['best_n_clusters'] = n_clusters
    
    return results


def get_cluster_stability_scores(
    clusterer: hdbscan.HDBSCAN
) -> np.ndarray:
    """
    Get cluster membership probabilities as stability scores.
    """
    return clusterer.probabilities_


def create_cluster_dataframe(
    protein_ids: List[str],
    gene_symbols: List[str],
    cluster_labels: np.ndarray,
    embedding: np.ndarray,
    stability_scores: Optional[np.ndarray] = None
) -> pd.DataFrame:
    """
    Create a DataFrame with cluster assignments and metadata.
    """
    cluster_df = pd.DataFrame({
        'SOMAmer_ID': protein_ids,
        'Gene_Symbol': gene_symbols,
        'Cluster': cluster_labels,
        'UMAP1': embedding[:, 0],
        'UMAP2': embedding[:, 1]
    })
    
    if stability_scores is not None:
        cluster_df['Stability_Score'] = stability_scores
    
    return cluster_df


def run_full_clustering_pipeline(
    expr_df: pd.DataFrame,
    protein_ids: List[str],
    gene_symbols: List[str],
    correlation_method: str = 'spearman',
    umap_n_neighbors: int = 15,
    umap_min_dist: float = 0.1,
    hdbscan_min_cluster_size: int = 5,
    hdbscan_min_samples: int = 2,
    random_state: int = 42,
    use_pca: bool = False
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """
    Run the complete clustering pipeline.
    """
    # Step 1: Compute correlation and distance matrices
    corr_matrix, dist_matrix = compute_correlation_distance(
        expr_df, method=correlation_method
    )
    
    # Step 2: Run dimensionality reduction (PCA or UMAP)
    if use_pca:
        embedding, pca_obj = run_pca_embedding(
            dist_matrix,
            random_state=random_state
        )
        embed_col1, embed_col2 = 'PC1', 'PC2'
    else:
        embedding = run_umap_embedding(
            dist_matrix,
            n_neighbors=umap_n_neighbors,
            min_dist=umap_min_dist,
            random_state=random_state
        )
        embed_col1, embed_col2 = 'UMAP1', 'UMAP2'
    
    # Step 3: Run HDBSCAN
    labels, clusterer = run_hdbscan_clustering(
        embedding,
        min_cluster_size=hdbscan_min_cluster_size,
        min_samples=hdbscan_min_samples
    )
    
    # Step 4: Get stability scores
    stability_scores = get_cluster_stability_scores(clusterer)
    
    # Step 5: Create cluster DataFrame
    cluster_df = pd.DataFrame({
        'SOMAmer_ID': protein_ids,
        'Gene_Symbol': gene_symbols,
        'Cluster': labels,
        embed_col1: embedding[:, 0],
        embed_col2: embedding[:, 1]
    })
    
    if stability_scores is not None:
        cluster_df['Stability_Score'] = stability_scores
    
    return cluster_df, corr_matrix, dist_matrix, embedding
