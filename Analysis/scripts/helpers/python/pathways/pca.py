import pandas as pd
import numpy as np
import pickle
from scipy import stats
from scipy.stats import norm
from scipy.stats import spearmanr, ttest_ind
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.covariance import EllipticEnvelope
from sklearn.manifold import MDS as MDS_Manifold
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.formula.api import ols
import matplotlib.pyplot as plt
import seaborn as sns
from collections import Counter
#import umap
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
from adjustText import adjust_text
from brokenaxes import brokenaxes
import concurrent.futures
from tqdm import tqdm
import multiprocessing
from joblib import Parallel, delayed
import warnings
from pathlib import Path
warnings.filterwarnings('ignore')
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

_global_X_scaled = None

### UMAP ### 

def Run_UMAP(expr, meta, hue_col='SampleType', style_col=None):
    # Extract features
    X1 = expr
    
    # Handle missing values (example: fill with zero)
    X1 = X1.fillna(0)
    
    # Standardize the data
    scaler = StandardScaler()
    X1_scaled = scaler.fit_transform(X1)
    
    # Initialize UMAP
    reducer = umap.UMAP(random_state=42)
    
    # Fit and transform the data
    embedding1 = reducer.fit_transform(X1_scaled)
    
    # Create a DataFrame with UMAP results
    umap_df1 = pd.DataFrame(embedding1, columns=['Dim1', 'Dim2'])
    
    # Add the hue column to the DataFrame
    umap_df1[hue_col] = meta[hue_col].reset_index(drop=True)
    
    # If style_col is provided, add it to the DataFrame
    if style_col is not None:
        umap_df1[style_col] = meta[style_col].reset_index(drop=True)
    
    # Plotting
    plt.figure(figsize=(12, 8))
    # Check if hue column is numeric
    is_numeric = pd.api.types.is_numeric_dtype(umap_df1[hue_col])
    
    if is_numeric:
        scatter = plt.scatter(
            umap_df1['Dim1'], 
            umap_df1['Dim2'],
            c=umap_df1[hue_col],
            cmap='viridis',
            s=60
        )
        plt.colorbar(scatter, label=hue_col)
    else:
        sns.scatterplot(
            x='Dim1', 
            y='Dim2',
            hue=hue_col,
            style=style_col,
            palette='tab10',
            data=umap_df1,
            s=60
        )
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    
    plt.title('UMAP Projection')
    plt.show()


### PCA ### 

def Run_PCA(expr, meta, hue_col='SampleType', style_col=None, close=True):
    # Store original index
    original_index = expr.index
    
    # Handle missing values by filling with column means
    X1 = expr.fillna(expr.mean())  # Fill rows with any missing values [effectively centering missing values]
    
    # Get the index of rows that will be used in PCA
    valid_index = X1.index
    
    # Standardize the data
    scaler = StandardScaler()
    X1_scaled = scaler.fit_transform(X1)
    
    # Convert back to DataFrame with proper index
    X1_scaled = pd.DataFrame(X1_scaled, columns=X1.columns, index=valid_index)
    
    # Initialize PCA
    pca = PCA(n_components=2)
    
    # Fit and transform the data
    principal_components = pca.fit_transform(X1_scaled)
    
    # Get explained variance ratios
    explained_var_ratio = pca.explained_variance_ratio_ * 100
    
    # Create a DataFrame with PCA results using the valid index
    pca_df1 = pd.DataFrame(
        principal_components, 
        columns=['Dim1', 'Dim2'],
        index=valid_index  # Use the index from rows that were actually used in PCA
    )
    
    # Add the hue column using index alignment (not reset_index)
    pca_df1[hue_col] = meta.loc[valid_index, hue_col]
    
    # If style_col is provided, add it using index alignment
    if style_col is not None:
        pca_df1[style_col] = meta.loc[valid_index, style_col]
    
    # Plotting
    plt.figure(figsize=(12, 8))
    
    # Check if hue column is numeric
    is_numeric = pd.api.types.is_numeric_dtype(pca_df1[hue_col])
    
    if is_numeric:
        scatter = plt.scatter(
            pca_df1['Dim1'], 
            pca_df1['Dim2'],
            c=pca_df1[hue_col],
            cmap='viridis',
            s=60
        )
        plt.colorbar(scatter, label=hue_col)
    else:
        sns.scatterplot(
            x='Dim1', 
            y='Dim2',
            hue=hue_col,
            style=style_col,
            palette='tab10',
            data=pca_df1,
            s=60
        )
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    
    # Update axis labels with variance explained
    plt.xlabel(f'Dim1 (VAF = {explained_var_ratio[0]:.1f}%)')
    plt.ylabel(f'Dim2 (VAF = {explained_var_ratio[1]:.1f}%)')
    
    plt.title('PCA Projection')
    
    # Add Age and Sex using index alignment
    try:
        pca_df1['Age'] = meta.loc[valid_index, 'Age']
        pca_df1['Sex'] = meta.loc[valid_index, 'Female']
    except:
        print('Age or Sex not present')
        
    if close:
        plt.close()  # Just close without showing
    else:
        plt.show()   # Show the plot
    
    return pca, pca_df1

### MDS ### 
def Run_MDS(expr, meta, hue_col='SampleType', style_col=None):
    
    # Extract features
    X1 = expr
    
    # Handle missing values (example: fill with zero)
    X1 = X1.fillna(0)
    
    # Standardize the data
    scaler = StandardScaler()
    X1_scaled = scaler.fit_transform(X1)
    
    # Initialize MDS
    mds = MDS_Manifold(n_components=2, random_state=42)
    
    # Fit and transform the data
    mds_components = mds.fit_transform(X1_scaled)
    
    # Create a DataFrame with MDS results
    mds_df1 = pd.DataFrame(mds_components, columns=['Dim1', 'Dim2'])
    
    # Add the hue column to the DataFrame
    mds_df1[hue_col] = meta[hue_col].reset_index(drop=True)
    
    # If style_col is provided, add it to the DataFrame
    if style_col is not None:
        mds_df1[style_col] = meta[style_col].reset_index(drop=True)
    
    # Plotting
    plt.figure(figsize=(12, 8))
    
    # Check if hue column is numeric
    is_numeric = pd.api.types.is_numeric_dtype(mds_df1[hue_col])
    
    if is_numeric:
        scatter = plt.scatter(
            mds_df1['Dim1'], 
            mds_df1['Dim2'],
            c=mds_df1[hue_col],
            cmap='viridis',
            s=60
        )
        plt.colorbar(scatter, label=hue_col)
    else:
        sns.scatterplot(
            x='Dim1', 
            y='Dim2',
            hue=hue_col,
            style=style_col,
            palette='tab10',
            data=mds_df1,
            s=60
        )
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    
    plt.title('MDS Projection')
    plt.show()


def run_single_permutation(random_seed: int, n_components: int) -> np.ndarray:
    """
    Run a single PCA permutation using the global _global_X_scaled.
    """
    # local RNG so we don't disturb global numpy state
    rng = np.random.RandomState(random_seed)

    # copy the shared data and shuffle each column independently
    X_permuted = _global_X_scaled.copy()
    for j in range(X_permuted.shape[1]):
        rng.shuffle(X_permuted[:, j])

    # run PCA on the null dataset
    pca_perm = PCA(n_components=n_components, random_state=42)
    pca_perm.fit(X_permuted)
    return pca_perm.components_[0]

def calculate_loading_statistics(observed_loadings, permuted_loadings_array):
    """
    Calculate statistical significance for each loading
    """
    n_features = len(observed_loadings)
    n_permutations = permuted_loadings_array.shape[0]
    
    results = {}
    
    for i in range(n_features):
        observed_loading = observed_loadings[i]
        permuted_dist = permuted_loadings_array[:, i]
        
        # Calculate empirical p-value (two-tailed)
        # Count permutations with absolute loading >= observed absolute loading
        extreme_count = np.sum(np.abs(permuted_dist) >= np.abs(observed_loading))
        p_value_empirical = (extreme_count + 1) / (n_permutations + 1)  # +1 for observed
        
        # Calculate z-score relative to permuted distribution
        perm_mean = np.mean(permuted_dist)
        perm_std = np.std(permuted_dist)
        
        if perm_std > 0:
            z_score = (observed_loading - perm_mean) / perm_std
            # Convert z-score to p-value (two-tailed)
            p_value_parametric = 2 * (1 - stats.norm.cdf(np.abs(z_score)))
        else:
            z_score = 0
            p_value_parametric = 1.0
        
        # Calculate percentile rank
        percentile = stats.percentileofscore(permuted_dist, observed_loading)
        
        results[i] = {
            'observed_loading': observed_loading,
            'p_value_empirical': p_value_empirical,
            'p_value_parametric': p_value_parametric,
            'z_score': z_score,
            'percentile': percentile,
            'perm_mean': perm_mean,
            'perm_std': perm_std
        }
    
    return results


# Annotations

# Get the repository root directory (5 levels up from this file)
_repo_root = Path(__file__).resolve().parents[5]
_pickle_path = _repo_root / 'Data' / 'Expr' / 'Pickle' / 'CSF_Somalogic7k_Typical_UCSF_expr' / 'CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl'

somalogic_dictionary = pd.read_pickle(_pickle_path)

seqid_to_target = dict(zip(somalogic_dictionary['SeqId'], somalogic_dictionary['EntrezGeneSymbol']))


# ─── Helper Functions ──────────────────────────────────────────────────────────

def remove_point(df: pd.DataFrame, seqid_to_target: dict = seqid_to_target, column: str = 'protein') -> pd.DataFrame:
    """
    Return a copy of df with seq-IDs in `column` replaced by gene symbols.
    """
    df = df.copy()
    
    df[column] = df[column].replace(seqid_to_target)
    
    return df

def add_protein_annotations(
    ax: plt.Axes,
    df_to_label: pd.DataFrame,
    seqid_to_target: dict = seqid_to_target,
    x_col: str = 'observed_loading',
    y_col: str = 'neg_log10_p',
    column: str = 'protein',
    fontsize: int = 8
) -> list:
    """
    Annotate each row in df_to_label on ax, after mapping seq-IDs to symbols.
    """
    df_labels = remove_point(df_to_label, seqid_to_target, column)
    texts = []
    for _, row in df_labels.iterrows():
        txt = ax.text(
            row[x_col],
            row[y_col],
            row[column],
            fontsize=fontsize
        )
        texts.append(txt)
    return texts

# ─── Volcano Plot Function ───────────────────────────────────────────────────

def create_simple_volcano_plot(
    loadings_df: pd.DataFrame,
    seqid_to_target: dict = seqid_to_target,
    title: str = "PCA Loadings Volcano Plot",
    x_col: str = 'observed_loading',
    y_col: str = 'neg_log10_p',
    figsize: tuple = (6, 6),
    dpi: int = 600,
    significance_threshold: float = 0.05,
    effect_threshold: float = 0.05,
    annotate_df: pd.DataFrame = None,
    top_n: int = 10
) -> tuple:
    """
    Create a volcano plot of effect size vs –log10(p-value), with optional annotations.
    """
    # 1) Prepare figure
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

    # 2) Scatter
    sns.scatterplot(
        data=loadings_df,
        x=x_col,
        y=y_col,
        hue=y_col,
        palette='viridis',
        size=y_col,
        sizes=(20, 100),
        alpha=0.7,
        ax=ax,
        legend=False
    )

    # 3) Threshold lines
    sig_y = -np.log10(significance_threshold)
    ax.axhline(sig_y, color='red', linestyle='--', lw=1, alpha=0.7)
    ax.axvline(effect_threshold, color='red', linestyle='--', lw=1, alpha=0.7)
    ax.axvline(-effect_threshold, color='red', linestyle='--', lw=1, alpha=0.7)

    # 4) Labels & title
    ax.set_xlabel('Loading (Effect Size)', fontsize=14, fontweight='medium')
    ax.set_ylabel('-log₁₀(p-value)', fontsize=14, fontweight='medium')
    ax.set_title(title, fontsize=16, fontweight='bold', pad=15)
    
    # 5) Colorbar
    norm = plt.Normalize(vmin=loadings_df[y_col].min(), vmax=loadings_df[y_col].max())
    sm = plt.cm.ScalarMappable(cmap='viridis', norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, shrink=0.5, label='-log(p)')
    
    # 6) Styling
    ax.tick_params(labelsize=12)
    ax.grid(alpha=0.3, linestyle='-', linewidth=0.5)
    sns.despine(ax=ax, trim=True)

    # 7) Determine which points to annotate
    if annotate_df is None:
        annotate_df = loadings_df.nlargest(top_n, columns=y_col)
    
    # 8) Add annotations
    texts = add_protein_annotations(
        ax,
        annotate_df,
        seqid_to_target,
        x_col=x_col,
        y_col=y_col,
        column='protein',
        fontsize=8
    )

    # 9) Adjust to avoid overlaps
    adjust_text(
        texts,
        only_move={'points': 'none', 'texts': 'xy'},
        expand_text=(2.5, 2.5),
        force_text=(2.5, 2.5),
        arrowprops=dict(arrowstyle='-', color='gray', lw=0.5),
        ax=ax
    )

    plt.tight_layout()
    return fig, ax
    

def Run_PCA_Permutation(
    expr: pd.DataFrame,
    meta: pd.DataFrame,
    seqid_to_target: dict = seqid_to_target,
    hue_col: str = 'SampleType',
    n_permutations: int = 1000,
    n_components: int = 2,
    max_workers: Optional[int] = None,
    significance_threshold: float = 0.05,
    effect_threshold: float = 0.1,
    save_prefix: str = 'PCA_Permutation'
):
    """
    Run PCA with permutation testing and create volcano plot.
    """
    # --- Prepare data ---
    X = expr.fillna(0)
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    # expose globally so workers can access it without copying
    global _global_X_scaled
    _global_X_scaled = X_scaled
    pca_observed = PCA(n_components=n_components, random_state=42)
    principal_components = pca_observed.fit_transform(X_scaled)
    explained_var_ratio = pca_observed.explained_variance_ratio_ * 100
    # build a pca_df to return later
    pca_df = pd.DataFrame(
        principal_components,
        columns=[f'Dim{i+1}' for i in range(n_components)]
        )
    pca_df[hue_col] = meta[hue_col].reset_index(drop=True)
    try:
        pca_df['Age'] = meta['Age'].reset_index(drop=True)
        pca_df['Sex'] = meta['Female'].reset_index(drop=True)
        pca_df.index = meta.index
    except KeyError:
        pass
    
    # --- Parallel permutations ---
    if max_workers is None:
        max_workers = multiprocessing.cpu_count() - 1

    seeds = list(range(n_permutations))
    permuted_loadings = Parallel(
        n_jobs=max_workers,
        backend='threading'
    )(
        delayed(run_single_permutation)(seed, n_components)
        for seed in tqdm(seeds, desc='Permuting')
    )

    permuted_array = np.array(permuted_loadings)
    # ─── after you compute permuted_array and have pca_observed ────────────────────

    # 1) observed loadings for PC1
    observed_loadings_pc1 = pca_observed.components_[0]
    
    # 2) empirical + parametric + z + percentile stats
    loading_stats = calculate_loading_statistics(
        observed_loadings_pc1,
        permuted_array
    )
    
    # 3) turn your dict-of-dicts into a DataFrame
    stats_df = (
        pd.DataFrame.from_dict(loading_stats, orient='index')
          .reset_index(drop=True)
    )
    
    # 4) tack on protein names and feature indices
    stats_df['protein'] = expr.columns
    stats_df['feature_index'] = np.arange(len(expr.columns))
    
    # 5) compute your –log10(p) columns
    stats_df['neg_log10_p_empirical']  = -np.log10(stats_df['p_value_empirical'])
    stats_df['neg_log10_p_parametric'] = -np.log10(stats_df['p_value_parametric'])
    stats_df['abs_z_score']            = stats_df['z_score'].abs()
    
    # 6) pick the empirical p-value as your volcano y-axis
    best_metric = 'neg_log10_p_empirical'
    
    # 7) draw the volcano
    volcano_fig, volcano_ax = create_simple_volcano_plot(
        stats_df,
        seqid_to_target=seqid_to_target,
        title=f"PCA PC1 Volcano ({n_permutations:,} perms)",
        x_col='observed_loading',
        y_col=best_metric,
        figsize=(11, 6),
        dpi=600,
        significance_threshold=significance_threshold,
        effect_threshold=effect_threshold
    )
    
    # 8) save & show
    volcano_fig.savefig(f'{save_prefix}_Volcano.png', dpi=600, bbox_inches='tight')
    volcano_fig.show()
    
    # 9) summary
    n_proteins = stats_df.shape[0]
    n_sig      = (stats_df['p_value_empirical'] < significance_threshold).sum()
    n_big      = (stats_df['observed_loading'].abs() > effect_threshold).sum()
    
    print(f"Proteins tested: {n_proteins}")
    print(f"Significant (p<{significance_threshold}): {n_sig}")
    print(f"Large effect (|loading|>{effect_threshold}): {n_big}")
    
    # 10) return
    return pca_observed, pca_df, stats_df, volcano_fig


### --- Bootstrap Stability

def bootstrap_pca_loadings(
    expr: pd.DataFrame,
    n_bootstraps: int = 500,
    n_components: int = 1,
    random_state: int = 0,
    n_jobs: int = None
) -> (pd.DataFrame, pd.DataFrame):
    # --- (same prep as before) ---
    X = expr.fillna(0).values
    X_scaled = StandardScaler().fit_transform(X)
    features = expr.columns.tolist()
    n_samples, n_feats = X_scaled.shape

    # compute your “reference” PC1 loading
    ref_pca = PCA(n_components=n_components, random_state=random_state)
    ref_pca.fit(X_scaled)
    ref_loading = ref_pca.components_[0]  # shape (n_feats,)

    # generate seeds
    base_rng = np.random.RandomState(random_state)
    seeds = base_rng.randint(0, 2**32 - 1, size=n_bootstraps)

    def _one_boot(seed: int) -> np.ndarray:
        rng = np.random.RandomState(seed)
        idx = rng.randint(0, n_samples, size=n_samples)
        Xb = X_scaled[idx, :]
        pca = PCA(n_components=n_components, random_state=seed)
        pca.fit(Xb)
        boot_loading = pca.components_[0]

        # align sign: if boot_loading “points opposite” to ref_loading, flip it
        if np.dot(boot_loading, ref_loading) < 0:
            boot_loading = -boot_loading
        return boot_loading

    # run in parallel with tqdm as before
    if n_jobs is None:
        n_jobs = max(1, multiprocessing.cpu_count() - 1)

    boot_list = Parallel(n_jobs=n_jobs)(
        delayed(_one_boot)(s) for s in tqdm(seeds, desc="Bootstrapping PC loadings")
    )
    boot_arr = np.vstack(boot_list)

    # now build your DataFrames exactly as before
    boot_df = pd.DataFrame(boot_arr, columns=features)
    stats_df = pd.DataFrame({
        'mean':     boot_df.mean(axis=0),
        'std':      boot_df.std(axis=0),
        'ci_lower': boot_df.quantile(0.025, axis=0),
        'ci_upper': boot_df.quantile(0.975, axis=0),
    }, index=features)

    return stats_df, boot_df

def stability_volcano(
    stats_df: pd.DataFrame,
    seqid_to_target: dict = seqid_to_target,
    x_col: str = "mean",
    std_col: str = "std",
    top_n: int = 10,
    z_score_threshold: float = 10,
    loading_threshold: float = .1, 
    title: str = "Bootstrap PCA Loadings Stability Volcano",
    figsize: tuple = (8,6),
    dpi: int = 600
) -> plt.Axes:
    """
    Create a volcano plot of bootstrap‐stability:
      x-axis = mean loading from bootstrap
      y-axis = -log10(stability p-value)
    """
    df = stats_df.reset_index().rename(columns={"index": "feature"})
    
    # map SeqId → symbol if requested
    if seqid_to_target is not None:
        df["label"] = df["feature"].replace(seqid_to_target)
    else:
        df["label"] = df["feature"]

    
    # compute Z and p-value
    df["z_score"] = (df[x_col] - df[x_col].mean()) / df[std_col]
    df["abs_z_score"] = np.abs(df["z_score"])
    df["p_value"]    = 2 * (1 - norm.cdf(np.abs(df["z_score"])))
    df["neg_log10_p"] = -np.log10(df["p_value"])

    display(df)
    
    # plot
    fig, ax = plt.subplots(figsize=figsize, dpi=dpi)
    sns.scatterplot(
        data=df, x=x_col, y="abs_z_score",
        s=50, alpha=0.7, ax=ax
    )
    # significance line
    ax.axhline(z_score_threshold,
               color='red', linestyle='--', lw=1)
    ax.axvline(loading_threshold,
               color='red', linestyle='--', lw=1)
    ax.axvline(-loading_threshold,
               color='red', linestyle='--', lw=1)

    
    ax.set_xlabel("Mean Bootstrap Loading", fontsize=12)
    ax.set_ylabel("Z-Score magnitude", fontsize=12)
    ax.set_title(title, fontsize=14)

    # annotate top_n by |z_score|
    to_annotate = df.nlargest(top_n, "abs_z_score")
    texts = []
    for _, row in to_annotate.iterrows():
        texts.append(
            ax.text(
                row[x_col], row["abs_z_score"],
                row["label"],
                fontsize=8
            )
        )
    adjust_text(texts, 
                only_move={'points':'y', 'texts':'y'},
                arrowprops=dict(arrowstyle='-', lw=0.5),
                ax=ax)

    sns.despine(ax=ax)
    plt.tight_layout()
    return ax, df

# Requires: pip install reportlab pandas numpy
import os
import re
from numbers import Number
from typing import Optional, Union, Tuple, List

import numpy as np
import pandas as pd

from reportlab.lib import colors
from reportlab.lib.pagesizes import letter, landscape, A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, LongTable, TableStyle, Paragraph, Spacer


def save_summary_table_pdf(
    summary_table: pd.DataFrame,
    table_number: Union[str, int],
    center: str = 'UCSF',
    analysis: str = 'Discovery',
    tech: str = 'ELISA',
    scatter: bool = True,
    plot_adjusted: bool = True,
    table_start: str = 'A',
    table_end: str = 'B',
    table_type: str = 'Extended Data Table',
    *,
    outdir: Optional[str] = None,
    filename: Optional[str] = None,
    include_index: bool = False,
    index_name: Optional[str] = None,
    float_fmt: str = '{:.3g}',
    pvalue_cols: Tuple[str, ...] = ('p_value', 'p_value_corrected'),
    pagesize: str = 'A4-landscape',
    base_font_size: int = 9,
    header_font_size: int = 10,
    header_color: str = '#4A90E2',  # Light blue header background
    header_text_color: str = '#FFFFFF',  # White text (works well with light blue)
    zebra_colors: Tuple[str, str] = ('#FFFFFF', '#F5F7FA'),
    grid_color: str = '#D9DEE8',
    min_col_width_pt: float = 60,
    max_col_width_pt: float = 280,
    warn_on_shrink: bool = True
) -> str:
    """
    Generate a pretty, paginated PDF table from a pandas DataFrame using ReportLab.
    
    Features:
    - Vector output with repeating headers
    - Automatic column width calculation
    - Zebra striping with fallback
    - Proper formatting for numeric and p-value columns
    - Robust error handling
    """
    
    # ---------- Helper Functions ----------
    def _parse_color(color_input: Union[str, colors.Color]) -> colors.Color:
        """Safely parse color input with fallback."""
        if isinstance(color_input, colors.Color):
            return color_input
        if isinstance(color_input, str):
            try:
                if color_input.startswith('#'):
                    return colors.HexColor(color_input)
                else:
                    return getattr(colors, color_input, colors.HexColor('#444444'))
            except (AttributeError, ValueError):
                return colors.HexColor('#444444')
        return colors.HexColor('#444444')

    def _normalize_table_number(table_num: Union[str, int]) -> str:
        """Extract digits from table number string."""
        table_str = str(table_num)
        match = re.search(r'(\d+)', table_str)
        return match.group(1) if match else table_str

    def _format_value(value, column_name: str) -> str:
        """Format values with appropriate numeric/p-value formatting."""
        if pd.isna(value):
            return ''
        
        if isinstance(value, (bool, np.bool_)):
            return 'Yes' if value else 'No'
        
        if isinstance(value, Number):
            if column_name in pvalue_cols:
                try:
                    return f"{float(value):.2e}"
                except (ValueError, OverflowError):
                    return str(value)
            else:
                try:
                    return float_fmt.format(float(value))
                except (ValueError, OverflowError):
                    return str(value)
        
        return str(value)

    def _get_page_size(page_size_str: str) -> Tuple[float, float]:
        """Get page size tuple from string specification."""
        page_size_str = (page_size_str or '').lower()
        if 'letter' in page_size_str:
            return landscape(letter)
        return landscape(A4)

    def _wrap_text_for_table(text: str, is_header: bool = False) -> str:
        """Process text for table display, handling headers and data differently."""
        text_str = str(text)
        
        if is_header:
            # For headers: replace underscores and other problematic chars with spaces
            # Also remove any zero-width spaces and other invisible characters
            cleaned = text_str.replace('_', ' ')
            cleaned = cleaned.replace('\u200b', '')  # Remove zero-width spaces
            cleaned = cleaned.replace('\u00a0', ' ')  # Replace non-breaking spaces
            cleaned = re.sub(r'[\u2000-\u200f\u2028-\u202f]', ' ', cleaned)  # Remove other invisible chars
            return cleaned.strip()
        else:
            # For data cells: replace underscores with spaces and clean up problematic characters
            cleaned = text_str.replace('_', ' ')
            cleaned = cleaned.replace('\u200b', '')  # Remove zero-width spaces
            cleaned = cleaned.replace('\u00a0', ' ')  # Replace non-breaking spaces
            cleaned = re.sub(r'[\u2000-\u200f\u2028-\u202f]', ' ', cleaned)  # Remove other invisible chars
            return cleaned

    def _calculate_column_widths(
        df_display: pd.DataFrame, 
        headers: List[str],
        page_width: float,
        font_size: int
    ) -> Tuple[List[float], int]:
        """Calculate optimal column widths and return adjusted font size if needed."""
        
        def max_text_length(col_name: str) -> int:
            """Get maximum text length for a column including header."""
            col_values = df_display[col_name].astype(str)
            header_len = len(headers[df_display.columns.get_loc(col_name)])
            content_lengths = [len(str(val)) for val in col_values]
            return max([header_len] + content_lengths)

        # Calculate character lengths for each column
        char_lengths = [max_text_length(col) for col in df_display.columns]
        
        # Estimate width from character count (approximate character width in points)
        char_width_pt = 0.55 * font_size
        estimated_widths = np.array([
            max(min_col_width_pt, min(max_col_width_pt, length * char_width_pt))
            for length in char_lengths
        ], dtype=float)

        total_width = float(estimated_widths.sum())
        
        # If table is too wide, try to shrink font size
        adjusted_font_size = font_size
        if total_width > page_width:
            shrink_factor = page_width / total_width
            if shrink_factor < 0.85:  # Significant shrinking needed
                new_font_size = max(7, int(font_size * (0.9 * shrink_factor + 0.1)))
                if new_font_size < font_size:
                    if warn_on_shrink:
                        print(f"[INFO] Reducing font size from {font_size} to {new_font_size} to fit table width")
                    adjusted_font_size = new_font_size
                    
                    # Recalculate widths with new font size
                    char_width_pt = 0.55 * adjusted_font_size
                    estimated_widths = np.array([
                        max(min_col_width_pt, min(max_col_width_pt, length * char_width_pt))
                        for length in char_lengths
                    ], dtype=float)
                    total_width = float(estimated_widths.sum())

        # Scale to fit page width
        scale_factor = page_width / max(total_width, 1.0)
        final_widths = (estimated_widths * scale_factor).tolist()
        
        return final_widths, adjusted_font_size

    def _apply_table_style(table: LongTable, table_data: List[List], style_params: dict) -> None:
        """Apply styling to the table with robust error handling."""
        
        header_bg = _parse_color(style_params['header_color'])
        header_fg = _parse_color(style_params['header_text_color'])
        zebra_color_1 = _parse_color(style_params['zebra_colors'][0])
        zebra_color_2 = _parse_color(style_params['zebra_colors'][1])
        grid_color = _parse_color(style_params['grid_color'])
        font_size = style_params['font_size']
        
        # Basic table styling commands
        style_commands = [
            ('BACKGROUND', (0, 0), (-1, 0), header_bg),
            ('TEXTCOLOR', (0, 0), (-1, 0), header_fg),  # Explicitly set header text color
            ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
            ('FONTSIZE', (0, 0), (-1, 0), style_params['header_font_size']),  # Header font size
            ('FONTSIZE', (0, 1), (-1, -1), font_size),  # Body font size
            ('FONTNAME', (0, 0), (-1, 0), 'Helvetica-Bold'),  # Header font weight
            ('LINEBELOW', (0, 0), (-1, 0), 0.5, grid_color),
            ('INNERGRID', (0, 0), (-1, -1), 0.25, grid_color),
            ('BOX', (0, 0), (-1, -1), 0.5, grid_color),
            ('LEFTPADDING', (0, 0), (-1, -1), 4),
            ('RIGHTPADDING', (0, 0), (-1, -1), 4),
            ('TOPPADDING', (0, 0), (-1, -1), 2),
            ('BOTTOMPADDING', (0, 0), (-1, -1), 2),
            ('ALIGN', (0, 0), (-1, 0), 'CENTER'),  # Center header text
        ]
        
        # Apply basic styles
        table_style = TableStyle(style_commands)
        table.setStyle(table_style)
        
        # Try to apply zebra striping using ROWBACKGROUNDS
        try:
            zebra_style = TableStyle([
                ('ROWBACKGROUNDS', (0, 1), (-1, -1), [zebra_color_1, zebra_color_2])
            ])
            table.setStyle(zebra_style)
        except Exception:
            # Fallback: manually apply alternating row colors
            n_data_rows = len(table_data) - 1  # Exclude header row
            if n_data_rows > 0:
                fallback_commands = []
                for row_idx in range(1, n_data_rows + 1):  # Start from 1 (skip header)
                    if row_idx % 2 == 0:  # Even rows (0-indexed counting from data start)
                        fallback_commands.append(
                            ('BACKGROUND', (0, row_idx), (-1, row_idx), zebra_color_2)
                        )
                
                if fallback_commands:
                    fallback_style = TableStyle(fallback_commands)
                    table.setStyle(fallback_style)

    # ---------- Main Function Logic ----------
    
    # Validate inputs
    if summary_table is None or summary_table.empty:
        summary_table = pd.DataFrame({"Info": ["No data available"]})
    
    # Set default output directory if not provided
    if outdir is None:
        outdir = str(_repo_root / 'Results' / 'Tables' / 'Supplementary')
    
    # Create output directory
    try:
        os.makedirs(outdir, exist_ok=True)
    except OSError as e:
        raise OSError(f"Cannot create output directory '{outdir}': {e}") from e
    
    # Generate filename if not provided
    table_num = _normalize_table_number(table_number)
    if filename is None:
        filename = os.path.join(
            outdir,
            f"{table_type} {table_num} - {analysis} ({center}) - {tech}.pdf"
        )
    
    # Prepare DataFrame
    df = summary_table.copy()
    
    # Include index as column if requested
    if include_index:
        idx_name = index_name if index_name is not None else (df.index.name or 'Index')
        df = df.reset_index().rename(columns={'index': idx_name})
    
    # Track which columns should be right-aligned (numeric + p-value columns)
    numeric_columns = [
        pd.api.types.is_numeric_dtype(df[col]) or (col in pvalue_cols) 
        for col in df.columns
    ]
    
    # Format all values for display
    df_display = df.copy()
    for col in df_display.columns:
        df_display[col] = df_display[col].apply(lambda x: _format_value(x, col))
    
    # Prepare headers
    headers = [str(col) for col in df_display.columns]
    
    # Get page dimensions
    page_size = _get_page_size(pagesize)
    page_width = page_size[0] - (1.0 * inch)  # Account for left/right margins
    
    # Calculate column widths and adjust font size if necessary
    column_widths, adjusted_font_size = _calculate_column_widths(
        df_display, headers, page_width, base_font_size
    )
    
    # Create paragraph styles
    styles = getSampleStyleSheet()
    
    cell_style_left = ParagraphStyle(
        'CellLeft',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=adjusted_font_size,
        leading=adjusted_font_size + 2,
        alignment=0  # Left align
    )
    
    cell_style_right = ParagraphStyle(
        'CellRight',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=adjusted_font_size,
        leading=adjusted_font_size + 2,
        alignment=2  # Right align
    )
    
    header_style = ParagraphStyle(
        'Header',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=header_font_size,
        leading=header_font_size + 2,
        alignment=1,  # Center align
        textColor=_parse_color(header_text_color)  # Explicitly set header text color
    )
    
    title_style = ParagraphStyle(
        'Title',
        parent=styles['Heading2'],
        fontName='Helvetica-Bold',
        alignment=1  # Center align
    )
    
    caption_style = ParagraphStyle(
        'Caption',
        parent=styles['Normal'],
        fontSize=adjusted_font_size,
        textColor=_parse_color('#555555'),
        alignment=1  # Center align
    )
    
    # Build table data with proper paragraph wrapping
    table_data = []
    
    # Add header row
    header_row = [
        Paragraph(_wrap_text_for_table(header, is_header=True), header_style) 
        for header in headers
    ]
    table_data.append(header_row)
    
    # Add data rows
    for row_idx in range(len(df_display)):
        data_row = []
        for col_idx, col_name in enumerate(df_display.columns):
            cell_value = str(df_display.iloc[row_idx, col_idx])  # Use col_idx instead of col_name
            wrapped_text = _wrap_text_for_table(cell_value, is_header=False)
            
            # Choose alignment based on data type
            style = cell_style_right if numeric_columns[col_idx] else cell_style_left
            data_row.append(Paragraph(wrapped_text, style))
        
        table_data.append(data_row)
    
    # Create the table
    table = LongTable(
        table_data,
        colWidths=column_widths,
        repeatRows=1,  # Repeat header on each page
        splitByRow=True  # Allow splitting between rows
    )
    
    # Apply styling
    style_params = {
        'header_color': header_color,
        'header_text_color': header_text_color,
        'zebra_colors': zebra_colors,
        'grid_color': grid_color,
        'font_size': adjusted_font_size,
        'header_font_size': header_font_size
    }
    
    _apply_table_style(table, table_data, style_params)
    
    # Add column-specific alignment for data rows
    table_style_updates = []
    for col_idx, is_numeric in enumerate(numeric_columns):
        alignment = 'RIGHT' if is_numeric else 'LEFT'
        table_style_updates.append(('ALIGN', (col_idx, 1), (col_idx, -1), alignment))
    
    if table_style_updates:
        additional_style = TableStyle(table_style_updates)
        table.setStyle(additional_style)
    
    # Create title and caption
    scatter_text = 'Scatter' if scatter else 'No Scatter'
    adjusted_text = 'Adjusted' if plot_adjusted else 'Not Adjusted'
    caption_text = f"{scatter_text} • {adjusted_text} • Columns {table_start}–{table_end}"
    
    title = Paragraph(
        f"Supplementary Table {table_num} — {analysis} ({center}) — {tech}",
        title_style
    )
    caption = Paragraph(caption_text, caption_style)
    
    # Build PDF document
    doc = SimpleDocTemplate(
        filename,
        pagesize=page_size,
        leftMargin=0.5 * inch,
        rightMargin=0.5 * inch,
        topMargin=0.6 * inch,
        bottomMargin=0.6 * inch
    )
    
    # Assemble the story
    story = [
        title,
        Spacer(1, 0.18 * inch),
        table,
        Spacer(1, 0.12 * inch),
        caption
    ]
    
    # Also save as CSV for downstream Word/Excel export pipeline
    csv_filename = filename.replace('.pdf', '.csv') if filename.endswith('.pdf') else filename + '.csv'
    df.to_csv(csv_filename, index=include_index)
    print(f"CSV table successfully saved: {csv_filename}")

    # Generate PDF
    try:
        doc.build(story)
        print(f"PDF table successfully saved: {filename}")
        return filename
    except Exception as e:
        raise RuntimeError(f"Failed to generate PDF: {e}") from e

