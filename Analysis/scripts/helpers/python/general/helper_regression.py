import pandas as pd
import numpy as np
import pickle
import re
from scipy import stats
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
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple, Union
from pathlib import Path
from pathways.pca import save_summary_table_pdf
from general.font_config import (
    apply_manuscript_style, PANEL_SIZE, FONT_SIZES,
    format_stats_line, format_q_value, grid_figsize,
)

# Apply standardized manuscript styling (Helvetica, editable SVG text, sizes)
apply_manuscript_style()

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]

# Diverging palette (yellow to blue)
diverging_palette = sns.diverging_palette(60, 240, s=70, l=65, as_cmap=True)

# COLOR SCHEME FOR COHORT-SPECIFIC FIGURES
# Discovery cohort (UCSF): Purple
# Validation cohorts (Knight-ADRC, ADNI, GNPC typical): Orange
# Amyloid-positive cohorts: Blue
# Longitudinal typical: Orange
# Longitudinal amyloid: Blue
# Parkinson's: Green

color_dict = {
    "Upregulation": {
        "hex": "#F4D03F",  # Soft yellow
        "rgb": (244/255, 208/255, 63/255),
        "rgb_255": (244, 208, 63)
    },
    "Downregulation": {
        "hex": "#5DADE2",  # Light blue
        "rgb": (93/255, 173/255, 226/255),
        "rgb_255": (93, 173, 226)
    },
    "Amyloid": {
        "hex": "#5DADE2",  # Light blue - for amyloid-positive cohorts
        "rgb": (93/255, 173/255, 226/255),
        "rgb_255": (93, 173, 226)
    },
    "Validation": {
        "hex": "#F98133",  # Orange - for validation cohorts (typical aging)
        "rgb": (249/255, 129/255, 51/255),
        "rgb_255": (249, 129, 51)
    },
    "Discovery": {
        "hex": "#9f89c1",  # Purple - for discovery cohort (UCSF)
        "rgb": (159/255, 137/255, 193/255),
        "rgb_255": (159, 137, 193)
    },
    "Parkinsons": {
        "hex": "#27AE60",  # Green - for Parkinson's cohorts
        "rgb": (39/255, 174/255, 96/255),
        "rgb_255": (39, 174, 96)
    },
    "Longitudinal": {
        "hex": "#F98133",  # Orange - default for longitudinal (typical)
        "rgb": (249/255, 129/255, 51/255),
        "rgb_255": (249, 129, 51)
    },
    "Longitudinal_Amyloid": {
        "hex": "#5DADE2",  # Light blue - for longitudinal amyloid
        "rgb": (93/255, 173/255, 226/255),
        "rgb_255": (93, 173, 226)
    },
    "Mediator": {
        "hex": "#00c697",  # Teal - for mediator-specific plots
        "rgb": (0/255, 198/255, 151/255),
        "rgb_255": (0, 198, 151)
    },
    "Vascular": {
        "hex": "#E74C3C",  # Red - for vascular cell type
        "rgb": (231/255, 76/255, 60/255),
        "rgb_255": (231, 76, 60)
    },
    "Microglia": {
        "hex": "#9B59B6",  # Purple - for microglia cell type
        "rgb": (155/255, 89/255, 182/255),
        "rgb_255": (155, 89, 182)
    }
}

@dataclass
class RegressionResults:
    """Data class to store regression results and metadata"""
    beta_x: float
    p_value_x: float
    n_complete: int
    prop_female: float
    x_column: str
    y_column: str
    adjustment_vars: List[str]  # List of adjustment variables used
    r_squared: Optional[float] = None  # R² value
    # Dynamic storage for adjustment variable coefficients and p-values
    adjustment_betas: Optional[Dict[str, float]] = None
    adjustment_pvalues: Optional[Dict[str, float]] = None
    # Adjusted p-values
    adj_p_value_x: Optional[float] = None
    adj_p_values_adjustment: Optional[Dict[str, float]] = None
    
    def __post_init__(self):
        """Initialize dictionaries if None"""
        if self.adjustment_betas is None:
            self.adjustment_betas = {}
        if self.adjustment_pvalues is None:
            self.adjustment_pvalues = {}
        if self.adj_p_values_adjustment is None:
            self.adj_p_values_adjustment = {}


# FDR BATCH CLASS - For correct FDR correction across single-panel analyses
# 
# Problem: When analyses are split into single panels for design purposes,
# calling run_single_panel_analysis() applies FDR to just 1 p-value (no correction).
#
# Solution: Collect all comparisons first, run regressions in batch (FDR applied
# correctly), then plot with correct q-values already in results.
#
# Usage:
#   batch = FDRBatch(df, cohort='UCSF', fdr_group='Figure4')
#   batch.add('4f', x_var='Mediator PC1', y_var='pTau', ...)
#   batch.add('4g', x_var='Mediator PC1', y_var='Amyloid', ...)
#   batch.run()  # Runs all regressions and applies FDR
#   batch.plot_panel('4f', save=True)  # Plots with correct q-value
#   batch.plot_all(save=True)  # Or plot all panels

@dataclass
class FDRBatchEntry:
    """Single entry in an FDR batch"""
    panel_id: str
    x_var: str
    y_var: str
    adjustment_vars: List[str] = field(default_factory=lambda: ['Age', 'Female'])
    analysis_type: Optional[str] = None
    fig_type: str = 'Figure'
    fig_number: int = 1
    description: Optional[str] = None
    result: Optional['RegressionResults'] = None


class FDRBatch:
    """
    Batch processor for FDR-corrected single-panel analyses.
    
    Collects multiple comparisons, runs them together with proper FDR correction,
    then allows individual panel plotting with correct q-values.
    """
    
    def __init__(self, df: pd.DataFrame, cohort: str, fdr_group: str,
                 is_amyloid: bool = False, default_analysis_type: Optional[str] = None):
        self.df = df
        self.cohort = cohort
        self.fdr_group = fdr_group
        self.is_amyloid = is_amyloid
        self.entries: Dict[str, FDRBatchEntry] = {}
        self.summary_table: Optional[pd.DataFrame] = None
        self._has_run = False
        
        # Determine default analysis type
        if default_analysis_type:
            self.default_analysis_type = default_analysis_type
        elif cohort == 'UCSF':
            self.default_analysis_type = 'Discovery'
        elif is_amyloid:
            self.default_analysis_type = 'Amyloid'
        else:
            self.default_analysis_type = 'Validation'
    
    def add(self, panel_id: str, x_var: str, y_var: str,
            adjustment_vars: Optional[List[str]] = None,
            analysis_type: Optional[str] = None,
            fig_type: str = 'Figure',
            fig_number: int = 1,
            description: Optional[str] = None) -> 'FDRBatch':
        """
        Add a comparison to the batch.
        """
        if self._has_run:
            raise ValueError("Cannot add entries after run() has been called. Create a new FDRBatch.")
        
        if panel_id in self.entries:
            raise ValueError(f"Panel '{panel_id}' already exists in this batch.")
        
        self.entries[panel_id] = FDRBatchEntry(
            panel_id=panel_id,
            x_var=x_var,
            y_var=y_var,
            adjustment_vars=adjustment_vars or ['Age', 'Female'],
            analysis_type=analysis_type or self.default_analysis_type,
            fig_type=fig_type,
            fig_number=fig_number,
            description=description
        )
        return self
    
    def run(self) -> 'FDRBatch':
        """
        Run all regressions and apply FDR correction across the batch.
        """
        if self._has_run:
            print("Warning: run() already called. Skipping.")
            return self
        
        if not self.entries:
            raise ValueError("No entries added to batch. Use add() first.")
        
        # Build comparisons list
        comparisons = []
        panel_order = list(self.entries.keys())
        
        for panel_id in panel_order:
            entry = self.entries[panel_id]
            comparisons.append({
                'x_var': entry.x_var,
                'y_var': entry.y_var,
                'adjustment_vars': entry.adjustment_vars
            })
        
        # Run all regressions with FDR correction
        results, self.summary_table = run_multiple_regressions(
            self.df, comparisons, adjust_pvalues=True
        )
        
        # Store results back in entries
        for panel_id, result in zip(panel_order, results):
            self.entries[panel_id].result = result
        
        # Add metadata to summary table
        self.summary_table['panel_id'] = panel_order
        self.summary_table['cohort'] = self.cohort
        self.summary_table['fdr_group'] = self.fdr_group
        
        self._has_run = True
        
        n_sig = sum(1 for e in self.entries.values() 
                    if e.result and e.result.adj_p_value_x and e.result.adj_p_value_x < 0.05)
        print(f"FDRBatch '{self.fdr_group}' complete: {len(self.entries)} tests, {n_sig} significant (q < 0.05)")
        
        return self
    
    def get_result(self, panel_id: str) -> 'RegressionResults':
        """Get the regression result for a specific panel."""
        if not self._has_run:
            raise ValueError("Must call run() before accessing results.")
        if panel_id not in self.entries:
            raise KeyError(f"Panel '{panel_id}' not found in batch.")
        return self.entries[panel_id].result
    
    def plot_panel(self, panel_id: str, save: bool = True,
                   output_dir: Optional[Path] = None) -> plt.Figure:
        """
        Plot a single panel with correct FDR-corrected q-value.
        """
        if not self._has_run:
            raise ValueError("Must call run() before plotting.")
        
        entry = self.entries.get(panel_id)
        if not entry:
            raise KeyError(f"Panel '{panel_id}' not found in batch.")
        
        # Create figure
        fig, ax = plt.subplots(figsize=PANEL_SIZE)
        
        plot_regression(
            df=self.df,
            results=entry.result,
            ax=ax,
            plot_adjusted=True,
            analysis=entry.analysis_type,
            scatter=True
        )
        
        # Update title
        cohort_type = 'Amyloid' if self.is_amyloid else 'Typical Aging'
        ax.set_title(
            f'{entry.x_var} × {entry.y_var}\n({cohort_type} - {self.cohort})',
            fontsize=FONT_SIZES['title']
        )
        
        plt.tight_layout()
        
        if save:
            # Determine output directory
            if output_dir is None:
                if entry.fig_type == 'Figure':
                    output_dir = _repo_root / 'Results' / 'Figures' / 'Main'
                else:
                    output_dir = _repo_root / 'Results' / 'Figures' / 'Supplementary'
            
            output_dir.mkdir(parents=True, exist_ok=True)
            
            # Generate description
            if entry.description is None:
                y_clean = entry.y_var.replace(' (RFU)', '').replace(' (Centiloids)', '')
                description = f'{y_clean} {self.cohort}'
            else:
                description = entry.description
            
            # Extract just the letter from panel_id if it contains prefixes like 'ED6A' or 'ED8B'
            # This avoids duplicate info in filenames like "Extended Data Figure 8 - ED8A - ..."
            panel_letter = re.sub(r'^ED\d+', '', panel_id) if panel_id.startswith('ED') else panel_id
            
            fig_prefix = f"{entry.fig_type} {entry.fig_number} - {panel_letter} - {description}"
            
            svg_path = output_dir / f"{fig_prefix}.svg"
            png_path = output_dir / f"{fig_prefix}.png"
            
            plt.savefig(svg_path, dpi=600, bbox_inches='tight')
            plt.savefig(png_path, dpi=600, bbox_inches='tight')
            
            print(f"Saved: {svg_path.name}")
        
        return fig
    
    def plot_all(self, save: bool = True, show: bool = True,
                 output_dir: Optional[Path] = None) -> Dict[str, plt.Figure]:
        """
        Plot all panels in the batch.
        """
        figures = {}
        for panel_id in self.entries:
            fig = self.plot_panel(panel_id, save=save, output_dir=output_dir)
            figures[panel_id] = fig
            if show:
                plt.show()
            else:
                plt.close(fig)
        return figures
    
    def get_summary(self) -> pd.DataFrame:
        """Get the summary table with all results and FDR-corrected p-values."""
        if not self._has_run:
            raise ValueError("Must call run() before getting summary.")
        return self.summary_table.copy()
    
    def save_summary(self, filename: Optional[str] = None,
                     output_dir: Optional[Path] = None) -> Path:
        """Save the summary table to CSV."""
        if not self._has_run:
            raise ValueError("Must call run() before saving summary.")
        
        if output_dir is None:
            output_dir = _repo_root / 'Results' / 'Tables' / 'Supplementary'
        output_dir.mkdir(parents=True, exist_ok=True)
        
        if filename is None:
            filename = f"FDR_Batch_{self.fdr_group}_{self.cohort}_Results.csv"
        
        path = output_dir / filename
        self.summary_table.to_csv(path, index=False)
        print(f"Saved: {path}")
        return path


class RegressionAnalysis:
    """Class to handle regression analysis with standardization"""
    
    def __init__(self, df: pd.DataFrame):
        self.df = df.copy()
    
    def _prepare_data(self, x_column: str, y_column: str, mediation) -> pd.DataFrame:
        """Prepare data for regression analysis with automatic log transformation
        
        Automatically applies log2 transformation if all values are > 0,
        otherwise uses original values.
        """
        df_model = self.df.copy()
    
        # Check if variables are already transformed
        
    
        if mediation == False:
            # Auto log transform X if all values > 0 AND not already transformed
            # Only apply to numeric columns
            if df_model[x_column].dtype in ['int64', 'float64']:
                if ((df_model[x_column].dropna() > 0).all()):
                    df_model[x_column] = np.log2(df_model[x_column])
            
            # Auto log transform Y if all values > 0 AND not already transformed
            # Only apply to numeric columns
            if df_model[y_column].dtype in ['int64', 'float64']:
                if ((df_model[y_column].dropna() > 0).all()):
                    df_model[y_column] = np.log2(df_model[y_column])
        
        return df_model
    
    def _create_design_matrix(self, df_model: pd.DataFrame, 
                            x_column: str, 
                            adjustment_vars: List[str]) -> Tuple[pd.DataFrame, List[str]]:
        """Create design matrix for regression based on adjustment variables"""
        variables = [x_column] + adjustment_vars
        
        # Check if all adjustment variables exist in the dataframe
        missing_vars = [var for var in adjustment_vars if var not in df_model.columns]
        if missing_vars:
            raise ValueError(f"Adjustment variables not found in dataframe: {missing_vars}")
        
        X = df_model[variables].copy()
        return sm.add_constant(X), variables

    def _calculate_standardized_beta(self, model, var_name: str, 
                                   complete_data: pd.DataFrame, 
                                   sd_y: float) -> float:
        """Calculate standardized beta coefficient for a variable"""
        if var_name == 'Female' or (var_name in complete_data.columns and 
                                   complete_data[var_name].nunique() == 2 and 
                                   set(complete_data[var_name].unique()).issubset({0, 1})):
            # Binary variable - use proportion formula
            prop = complete_data[var_name].mean()
            sd_var = np.sqrt(prop * (1 - prop))
        else:
            # Continuous variable - use standard deviation
            sd_var = complete_data[var_name].std()
        
        return model.params[var_name] * (sd_var / sd_y)

    
    def run_regression(self, x_column: str, y_column: str,
                       mediation = False, 
                      adjustment_vars: Union[List[str], None] = None) -> RegressionResults:
        """Run regression with standardization"""
        if adjustment_vars is None:
            adjustment_vars = ['Age', 'Female']
        
        df_model = self._prepare_data(x_column, y_column, mediation)
        X, variables = self._create_design_matrix(df_model, x_column, adjustment_vars)
        y = df_model[y_column]
        
        # Fit model
        try:
            model = sm.OLS(y, X, missing='drop').fit()
        except Exception as e:
            print(f"Error fitting model for {x_column} vs {y_column}")
            print(f"X shape: {X.shape}, y shape: {y.shape}")
            print(f"Variables: {variables}")
            raise e
        
        # Get complete cases
        complete_data = df_model.dropna(subset=variables + [y_column])
        
        # Calculate standardized coefficients
        sd_y = complete_data[y_column].std()
        sd_x = complete_data[x_column].std()
        
        beta_std_x = model.params[x_column] * (sd_x / sd_y)
        
        # Initialize results
        results = RegressionResults(
            beta_x=beta_std_x,
            p_value_x=model.pvalues[x_column],
            n_complete=len(complete_data),
            prop_female=complete_data['Female'].mean() if 'Female' in complete_data.columns else 0.0,
            x_column=x_column,
            y_column=y_column,
            adjustment_vars=adjustment_vars.copy(),
            r_squared=model.rsquared,
            adjustment_betas={},
            adjustment_pvalues={}
        )
        
        # Calculate standardized coefficients for adjustment variables
        for var in adjustment_vars:
            if var in model.params.index:
                results.adjustment_betas[var] = self._calculate_standardized_beta(
                    model, var, complete_data, sd_y
                )
                results.adjustment_pvalues[var] = model.pvalues[var]
            
        return results


def run_multiple_regressions(df: pd.DataFrame, 
                           comparisons: List[Dict],
                           adjust_pvalues: bool = True) -> Tuple[List[RegressionResults], pd.DataFrame]:
    """Run multiple regressions and adjust p-values"""
    
    analyzer = RegressionAnalysis(df)
    results = []
    
    # Run all regressions
    for comp in comparisons:
        result = analyzer.run_regression(
            x_column=comp['x_var'],
            y_column=comp['y_var'],
            adjustment_vars=comp.get('adjustment_vars', ['Age', 'Female'])
        )
        results.append(result)
    
    # Create summary table
    summary_data = []
    for r in results:
        row = {
            'x_column': r.x_column,
            'y_column': r.y_column,
            'beta_x': r.beta_x,
            'p_value_x': r.p_value_x,
            'r_squared': r.r_squared,
            'n_complete': r.n_complete,
            'prop_female': r.prop_female,
            'adjustment_vars': str(r.adjustment_vars)
        }
        
        # Add adjustment variable coefficients and p-values
        for var in r.adjustment_vars:
            if var in r.adjustment_betas:
                row[f'beta_{var}'] = r.adjustment_betas[var]
                row[f'p_value_{var}'] = r.adjustment_pvalues[var]
        
        summary_data.append(row)
    
    summary = pd.DataFrame(summary_data)
    
    # Adjust p-values if requested
    if adjust_pvalues:
        # Adjust main effect p-values
        if 'p_value_x' in summary.columns:
            _, pvals_corrected, _, _ = multipletests(summary['p_value_x'], method='fdr_bh')
            summary['adj_p_value_x'] = pvals_corrected
            
            # Update results objects
            for result, adj_pval in zip(results, pvals_corrected):
                result.adj_p_value_x = adj_pval
        
        # Adjust p-values for each adjustment variable
        all_adjustment_vars = set()
        for r in results:
            all_adjustment_vars.update(r.adjustment_vars)
        
        for var in all_adjustment_vars:
            p_col = f'p_value_{var}'
            adj_col = f'adj_p_value_{var}'
            
            if p_col in summary.columns:
                # Only adjust non-null p-values
                mask = summary[p_col].notna()
                if mask.sum() > 0:
                    pvals = summary.loc[mask, p_col]
                    _, pvals_corrected, _, _ = multipletests(pvals, method='fdr_bh')
                    summary.loc[mask, adj_col] = pvals_corrected
                    
                    # Update results objects
                    corrected_idx = 0
                    for i, result in enumerate(results):
                        if mask.iloc[i] and var in result.adjustment_pvalues:
                            result.adj_p_values_adjustment[var] = pvals_corrected[corrected_idx]
                            corrected_idx += 1
    
    return results, summary

def plot_regression(df: pd.DataFrame, 
                    results: RegressionResults,
                    ax: Optional[plt.Axes] = None,
                    scatter: bool = True,
                    plot_adjusted: bool = False,
                    highlight_points: Optional[List] = None,
                    point_size: float = 5,
                    analysis = 'Discovery', 
                    alpha: float = 0.6) -> plt.Axes:
    """Plot regression results with option for original or adjusted values"""
    
    if ax is None:
        _, ax = plt.subplots(figsize=PANEL_SIZE)
    
    # Determine which variables were used in the regression
    variables = [results.x_column, results.y_column] + results.adjustment_vars
    plot_data = df.dropna(subset=variables).copy()
    
    # Apply the same automatic log transformations that were used in regression
    x_data = plot_data[results.x_column].copy()
    y_data = plot_data[results.y_column].copy()
    
    # Auto log transform if all values > 0 (matching regression logic)
    x_log_transformed = (x_data.dropna() > 0).all()
    y_log_transformed = (y_data.dropna() > 0).all()
    
    if x_log_transformed:
        x_data = np.log2(x_data)
    if y_log_transformed:
        y_data = np.log2(y_data)

    # Create plot data
    if plot_adjusted and len(results.adjustment_vars) > 0:
        # Create adjusted plot using partial regression approach
        x_plot, y_plot = _create_adjusted_plot_data(
            plot_data, results, x_data, y_data
        )
        plot_title_suffix = " (Adjusted - Partial Regression)"
        axis_note = " (residuals)"
    else:
        # Use original (possibly log-transformed) values
        x_plot = x_data
        y_plot = y_data
        plot_title_suffix = ""
        axis_note = ""
    
    # Standardized scatter and line styling
    _scatter_kws = {'s': point_size, 'alpha': alpha, 'edgecolors': 'white', 'linewidths': 0.5}
    _line_kws = {'linewidth': 1}
    
    # Create the plot
    if highlight_points:
        # Plot regular points
        ax.scatter(x_plot, y_plot, s=point_size, alpha=alpha, color='blue',
                   edgecolors='white', linewidth=0.5)
        
        # Handle highlighting - need to map original indices to plot indices
        if not plot_adjusted:
            highlight_mask = plot_data.index.isin(highlight_points)
            if highlight_mask.any():
                ax.scatter(x_plot[highlight_mask], y_plot[highlight_mask], 
                          s=point_size*1.5, alpha=1.0, color='red', 
                          edgecolors='darkred', linewidth=2, zorder=5)
        else:
            # For adjusted plots, highlighting is more complex since indices may have changed
            # Skip highlighting for adjusted plots or implement more sophisticated mapping
            pass
            
        sns.regplot(x=x_plot, y=y_plot, scatter=False, ax=ax, color=color_dict[analysis]["rgb"],
                    line_kws=_line_kws)
        
    else:
        sns.regplot(x=x_plot, y=y_plot, scatter=scatter, ax=ax, color=color_dict[analysis]["rgb"],
                    scatter_kws=_scatter_kws, line_kws=_line_kws)
        
    
    # Add results text
    results_text = _create_results_text(results)
    
    ax.text(0.05, 0.95, '\n'.join(results_text),
            transform=ax.transAxes,
            verticalalignment='top',
            bbox=dict(facecolor='white', alpha=0.85, edgecolor='none'),
            fontsize=FONT_SIZES['stats'])
    
    # Set labels and title
    x_label = results.x_column
    y_label = results.y_column
    
    # Add log notation to labels if transformed
    if x_log_transformed:
        x_label = f"log₂({x_label})"
    if y_log_transformed:
        y_label = f"log₂({y_label})"
    
    # Add residual notation for adjusted plots
    if plot_adjusted and len(results.adjustment_vars) > 0:
        x_label += axis_note
        y_label += axis_note
    
    ax.set_xlabel(x_label, fontsize=FONT_SIZES['axis_label'])
    ax.set_ylabel(y_label, fontsize=FONT_SIZES['axis_label'])
    
    # Create title (simplified — stats box already shows β/q-values)
    title = f"{results.x_column} × {results.y_column}"
    
    ax.set_title(title, fontsize=FONT_SIZES['title'], fontweight='bold', pad=6)
    
    # Standardized styling: spines, grid, ticks
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(0.8)
    ax.spines['bottom'].set_linewidth(0.8)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.tick_params(axis='both', labelsize=FONT_SIZES['tick'])
    
    return ax

def _create_adjusted_plot_data(plot_data: pd.DataFrame, 
                              results: RegressionResults,
                              x_data: pd.Series, 
                              y_data: pd.Series) -> tuple:
    """Create properly adjusted plot data using partial regression approach
    
    This creates a partial regression plot showing the relationship between
    Y and X after removing the linear effects of all covariates from both variables.
    """
    
    if len(results.adjustment_vars) == 0:
        # No adjustment variables, return original data
        return x_data, y_data
    
    # Get adjustment variables that exist in the data
    adjustment_vars = [var for var in results.adjustment_vars if var in plot_data.columns]
    
    if len(adjustment_vars) == 0:
        return x_data, y_data
    
    # Create design matrix for covariates only (no X, no constant yet)
    X_cov = plot_data[adjustment_vars].copy()
    
    # Apply log transformations to covariates if needed (though typically not done)
    # Usually covariates like Age, Female don't need log transformation
    
    # Add constant for covariate models
    X_cov_with_const = sm.add_constant(X_cov)
    
    # Model 1: Regress Y on covariates only
    # Y ~ covariates (without X)
    try:
        model_y = sm.OLS(y_data, X_cov_with_const, missing='drop').fit()
        y_residuals = model_y.resid
        y_fitted_indices = model_y.fittedvalues.index
    except:
        # If model fails, return original data
        return x_data, y_data
    
    # Model 2: Regress X on covariates only  
    # X ~ covariates
    try:
        x_aligned = x_data.loc[y_fitted_indices]  # Align with Y model indices
        model_x = sm.OLS(x_aligned, X_cov_with_const.loc[y_fitted_indices], missing='drop').fit()
        x_residuals = model_x.resid
    except:
        # If model fails, return original data
        return x_data, y_data
    
    # Align the residuals (both models should have same indices after missing='drop')
    common_indices = x_residuals.index.intersection(y_residuals.index)
    x_residuals = x_residuals.loc[common_indices]
    y_residuals = y_residuals.loc[common_indices]
    
    # The adjusted plot shows: residuals of Y ~ residuals of X
    # This represents the Y~X relationship after removing covariate effects from both
    return x_residuals, y_residuals
    

def _create_results_text(results: RegressionResults) -> List[str]:
    """Create formatted results text for the plot.

    Compact format: only the main predictor, no covariate lines.
    Uses Q (FDR-corrected) when available, otherwise p.
    Q >= 0.001 → decimal; Q < 0.001 → Unicode superscript scientific notation.
    """
    main_p = results.adj_p_value_x if results.adj_p_value_x is not None else results.p_value_x
    p_label = "Q" if results.adj_p_value_x is not None else "p"
    return [format_stats_line(results.beta_x, main_p, p_label=p_label)]

def plot_multiple_regressions(df: pd.DataFrame, 
                              results_list: List[RegressionResults],
                              comparison_specs: List[Dict],
                              plot_adjusted: bool = False,
                              figsize: tuple = (15, 10),
                              analysis = 'Discovery', 
                              **plot_kwargs) -> plt.Figure:
    """Plot multiple regression results in a grid"""
    
    # Check if axes are provided in comparison_specs
    axes_provided = all('ax' in comp for comp in comparison_specs)
    
    if not axes_provided:
        # Create a grid of subplots
        n_plots = len(results_list)
        n_cols = int(np.ceil(np.sqrt(n_plots)))
        n_rows = int(np.ceil(n_plots / n_cols))
        
        fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
        if n_plots == 1:
            axes = [axes]
        elif n_rows == 1 or n_cols == 1:
            axes = axes.flatten()
        else:
            axes = axes.flatten()
        
        # Hide extra subplots
        for i in range(n_plots, len(axes)):
            axes[i].set_visible(False)
    else:
        # Use provided axes
        axes = [comp['ax'] for comp in comparison_specs]
        fig = axes[0].figure
    
    # Create plots
    for i, (result, comp) in enumerate(zip(results_list, comparison_specs)):
        plot_regression(
            df, 
            result, 
            ax=axes[i],
            plot_adjusted=plot_adjusted,
            analysis = analysis, 
            **plot_kwargs
        )
    
    plt.tight_layout()
    return fig


from statsmodels.regression.mixed_linear_model import MixedLM

def run_multiple_mixed_regressions(df: pd.DataFrame,
                                   comparisons: List[Dict],
                                   adjust_pvalues: bool = True) -> Tuple[List[RegressionResults], pd.DataFrame]:
    """Run multiple linear mixed effects regressions and capture full fixed + random effect info"""
    
    results = []
    
    for comp in comparisons:
        x_column = comp['x_var']
        y_column = comp['y_var']
        adjustment_vars = comp.get('adjustment_vars', [])
        
        # Drop rows with missing key data
        model_df = df.dropna(subset=[x_column, y_column] + adjustment_vars + ['PIDN'])
        
        # Auto log transform X and Y if appropriate
        if (model_df[x_column] > 0).all():
            model_df[x_column] = np.log2(model_df[x_column])
        if (model_df[y_column] > 0).all():
            model_df[y_column] = np.log2(model_df[y_column])
        
        # Define formula
        fixed_effects = [x_column] + adjustment_vars
        formula = f"{y_column} ~ {' + '.join(fixed_effects)}"
        
        try:
            model = MixedLM.from_formula(formula, groups='PIDN', data=model_df)
            fit = model.fit()
        except Exception as e:
            print(f"Error fitting LME for {x_column} → {y_column}: {e}")
            continue
        
        # Standardize main predictor beta
        complete_data = model_df.copy()
        sd_y = complete_data[y_column].std()
        sd_x = complete_data[x_column].std()
        beta_std_x = fit.params.get(x_column, np.nan) * (sd_x / sd_y) if sd_y > 0 else np.nan
        
        # Capture fixed effects for all model terms
        all_fixed_betas = fit.params.to_dict()
        all_fixed_pvalues = fit.pvalues.to_dict()
        
        # Capture random intercept variance (PIDN-level variance)
        try:
            random_effect_variance = float(fit.cov_re.iloc[0, 0])
        except Exception:
            random_effect_variance = np.nan
        
        # Store results
        result = RegressionResults(
            beta_x=beta_std_x,
            p_value_x=fit.pvalues.get(x_column, np.nan),
            n_complete=len(model_df),
            prop_female=model_df['Female'].mean() if 'Female' in model_df.columns else 0.0,
            x_column=x_column,
            y_column=y_column,
            adjustment_vars=adjustment_vars,
            adjustment_betas={},
            adjustment_pvalues={}
        )
        
        # Store standardized betas for covariates
        for var in adjustment_vars:
            if var in fit.params.index:
                if var == 'Female' or (var in complete_data.columns and complete_data[var].nunique() == 2):
                    prop = complete_data[var].mean()
                    sd_var = np.sqrt(prop * (1 - prop))
                else:
                    sd_var = complete_data[var].std()
                beta_std = fit.params[var] * (sd_var / sd_y) if sd_y > 0 else np.nan
                result.adjustment_betas[var] = beta_std
                result.adjustment_pvalues[var] = fit.pvalues.get(var, np.nan)
        
        # Also store full fixed effect betas and random effect variance as new attributes
        result.all_fixed_betas = all_fixed_betas
        result.all_fixed_pvalues = all_fixed_pvalues
        result.random_effect_variance = random_effect_variance
        
        results.append(result)
    
    # Build summary table
    summary_data = []
    for r in results:
        row = {
            'x_column': r.x_column,
            'y_column': r.y_column,
            'beta_x': r.beta_x,
            'p_value_x': r.p_value_x,
            'n_complete': r.n_complete,
            'prop_female': r.prop_female,
            'adjustment_vars': str(r.adjustment_vars),
            'random_intercept_variance': r.random_effect_variance
        }
        # Fixed effects for all terms
        for term, beta in r.all_fixed_betas.items():
            row[f'beta_{term}'] = beta
        for term, pval in r.all_fixed_pvalues.items():
            row[f'p_value_{term}'] = pval
        summary_data.append(row)
    
    summary = pd.DataFrame(summary_data)
    
    # FDR adjust main effect p-values
    if adjust_pvalues and 'p_value_x' in summary.columns:
        _, pvals_corrected, _, _ = multipletests(summary['p_value_x'], method='fdr_bh')
        summary['adj_p_value_x'] = pvals_corrected
        for r, adj_p in zip(results, pvals_corrected):
            r.adj_p_value_x = adj_p
    
    return results, summary
    
def create_comparisons(x_vars: Union[str, List[str]], 
                      y_vars: Union[str, List[str]], 
                      adjustment_vars: Optional[List[str]] = None,
                      axes: Optional[List] = None,
                      one_to_one: bool = False,
                      **kwargs) -> List[Dict]:
    """Create comparison list for regression analysis"""
    # Convert to lists if strings
    if isinstance(x_vars, str):
        x_vars = [x_vars]
    if isinstance(y_vars, str):
        y_vars = [y_vars]
    
    if adjustment_vars is None:
        adjustment_vars = ['Age', 'Female']
    
    comparisons = []
    comparison_idx = 0
    
    if one_to_one:
        # 1:1 mapping - zip x_vars and y_vars
        if len(x_vars) != len(y_vars):
            raise ValueError(f"For 1:1 mapping, x_vars and y_vars must have same length. "
                           f"Got {len(x_vars)} x_vars and {len(y_vars)} y_vars")
        
        for x_var, y_var in zip(x_vars, y_vars):
            comp = {
                'x_var': x_var,
                'y_var': y_var,
                'adjustment_vars': adjustment_vars.copy()
            }
            
            # Add axis if provided
            if axes is not None and comparison_idx < len(axes):
                comp['ax'] = axes[comparison_idx]
            
            # Add any additional parameters
            comp.update(kwargs)
            comparisons.append(comp)
            comparison_idx += 1
    else:
        # All combinations (original behavior)
        for x_var in x_vars:
            for y_var in y_vars:
                comp = {
                    'x_var': x_var,
                    'y_var': y_var,
                    'adjustment_vars': adjustment_vars.copy()
                }
                
                # Add axis if provided
                if axes is not None and comparison_idx < len(axes):
                    comp['ax'] = axes[comparison_idx]
                
                # Add any additional parameters
                comp.update(kwargs)
                comparisons.append(comp)
                comparison_idx += 1
    
    return comparisons


def generate_fibrinogen_figure(
    y_vars, 
    x_vars='Mean Fibrinogen (ng/mL)', 
    combined_df=None, 
    center='UCSF', 
    analysis_prefix='Typical Aging', 
    analysis='Discovery', 
    tech='ELISA', 
    table_number='2',
    table_type='Supplementary Table',
    scatter=True,
    plot_adjusted=True,
    save=False, 
    adjustment_vars=None,
    figure_number='2',
    figure_type='Figure',
    figure_start='D', 
    figure_end='I'
):
    """
    Generate fibrinogen association figure with multiple regression panels.
    
    This function creates a 2x3 grid of regression plots showing associations between
    fibrinogen and neurodegenerative markers, with age and sex adjustments.
    """
    import os
    
    # Set default adjustment variables
    if adjustment_vars is None:
        adjustment_vars = ['Age', 'Female']
    
    # Create 2x3 subplot grid
    fig, axes = plt.subplots(2, 3, figsize=grid_figsize(2, 3))
    plt.subplots_adjust(left=0.08, top=0.99, bottom=0.01, hspace=0.4, wspace=0.3)
    axes = axes.flatten()
    
    # Create comparison specifications for each y-variable
    comparisons = create_comparisons(
        x_vars=x_vars,
        y_vars=y_vars,
        axes=axes, 
        adjustment_vars=adjustment_vars
    )
    
    # Run all regressions with automatic log transformation
    results, summary_table = run_multiple_regressions(combined_df, comparisons)
    
    # Add axes to comparison specs for plotting
    comparisons_with_axes = []
    for i, (result, comp) in enumerate(zip(results, comparisons)):
        comp_copy = comp.copy()
        comp_copy['ax'] = axes[i]
        comparisons_with_axes.append(comp_copy)
    
    # Plot all regressions with scatter points
    fig = plot_multiple_regressions(
        df=combined_df,
        results_list=results,
        comparison_specs=comparisons_with_axes,
        plot_adjusted=plot_adjusted,
        analysis=analysis,
        scatter=scatter
    )
    
    # Generate panel labels (D, E, F, G, H, I)
    panel_labels = [chr(i) for i in range(ord(figure_start), ord(figure_end) + 1)]
    
    # Add labels and titles to each panel
    for idx, ax in enumerate(axes):
        # Panel label in top-left
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], fontweight='bold',
                va='top', ha='right')
        
        # Title showing variables and cohort
        ax.set_title(
            f'{x_vars} x {y_vars[idx]}' + f"\n ({analysis} - {center})", 
            fontsize=FONT_SIZES['title']
        )
    
    plt.tight_layout()
    
    # Generate descriptive filename
    scatter_str = 'Scatter' if scatter else 'No Scatter'
    adjusted_str = "Adjusted" if plot_adjusted else "Not Adjusted"
    
    # Save figures if requested
    if save:
        # Create output directory using absolute path from repo root
        output_dir = _repo_root / 'Results' / 'Figures' / 'Main'
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # Generate filename
        filename = f"{figure_type} {figure_number} - {figure_start}-{figure_end} - {analysis} ({center}) - {tech} - {scatter_str} - {adjusted_str}"
        
        # Save figure
        svg_path = output_dir / f"{filename}.svg"
        png_path = output_dir / f"{filename}.png"
        plt.savefig(svg_path)
        plt.savefig(png_path, dpi=600)
        print(f"Saved: {svg_path}")
        print(f"Saved: {png_path}")
    
    plt.show()
    
    # Save corresponding supplementary table
    save_summary_table_pdf(
        summary_table, 
        table_number=table_number,
        table_type=table_type,
        center=center, 
        analysis=analysis, 
        tech=tech
    )

    return results, summary_table


# FDR RECALCULATION FOR SUMMARY TABLES
# 
# Problem: When analyses are split into individual function calls for ease of use,
# the q-values in summary tables are incorrect (FDR applied to single tests).
#
# Solution: After concatenating results from multiple calls, recalculate FDR
# within appropriate groups (same cohort + same predictor + same covariates,
# but different outcomes).
#
# Usage:
#   summary_df = pd.concat([table1, table2, table3], ignore_index=True)
#   corrected_df = recalculate_fdr_for_summary_table(summary_df)

def recalculate_fdr_for_summary_table(
    summary_df: pd.DataFrame,
    group_by: Optional[List[str]] = None,
    p_value_col: str = 'p_value_x',
    adj_p_value_col: str = 'adj_p_value_x',
    method: str = 'fdr_bh'
) -> pd.DataFrame:
    """
    Recalculate FDR correction on a concatenated summary table.
    
    Groups rows by cohort + predictor + covariates (or custom grouping),
    then applies FDR correction within each group. This fixes the issue
    where individual function calls apply FDR to single tests.
    """
    df = summary_df.copy()
    
    # Determine grouping columns
    if group_by is None:
        # Auto-detect cohort column
        if 'Center' in df.columns:
            cohort_col = 'Center'
        elif 'cohort' in df.columns:
            cohort_col = 'cohort'
        elif 'Cohort' in df.columns:
            cohort_col = 'Cohort'
        else:
            # No cohort column - apply FDR across all rows with same predictor
            cohort_col = None
        
        if cohort_col:
            group_by = [cohort_col, 'x_column', 'adjustment_vars']
        else:
            group_by = ['x_column', 'adjustment_vars']
    
    # Filter to only columns that exist
    group_by = [col for col in group_by if col in df.columns]
    
    if not group_by:
        # No valid grouping columns - apply FDR to all rows
        print("Warning: No valid grouping columns found. Applying FDR to all rows.")
        if p_value_col in df.columns:
            mask = df[p_value_col].notna()
            if mask.sum() > 0:
                _, pvals_corrected, _, _ = multipletests(
                    df.loc[mask, p_value_col], method=method
                )
                df.loc[mask, adj_p_value_col] = pvals_corrected
        return df
    
    # Apply FDR within each group
    def apply_fdr_to_group(group):
        if p_value_col not in group.columns:
            return group
        
        mask = group[p_value_col].notna()
        if mask.sum() == 0:
            return group
        
        if mask.sum() == 1:
            # Single test - no correction possible, q = p
            group.loc[mask, adj_p_value_col] = group.loc[mask, p_value_col]
        else:
            _, pvals_corrected, _, _ = multipletests(
                group.loc[mask, p_value_col], method=method
            )
            group.loc[mask, adj_p_value_col] = pvals_corrected
        
        return group
    
    # Group and apply FDR
    df = df.groupby(group_by, group_keys=False).apply(apply_fdr_to_group)
    
    # Also recalculate FDR for adjustment variable p-values if present
    adjustment_p_cols = [col for col in df.columns if col.startswith('p_value_') and col != p_value_col]
    
    for p_col in adjustment_p_cols:
        adj_col = p_col.replace('p_value_', 'adj_p_value_')
        
        def apply_fdr_to_adj_var(group):
            if p_col not in group.columns:
                return group
            
            mask = group[p_col].notna()
            if mask.sum() == 0:
                return group
            
            if mask.sum() == 1:
                group.loc[mask, adj_col] = group.loc[mask, p_col]
            else:
                _, pvals_corrected, _, _ = multipletests(
                    group.loc[mask, p_col], method=method
                )
                group.loc[mask, adj_col] = pvals_corrected
            
            return group
        
        df = df.groupby(group_by, group_keys=False).apply(apply_fdr_to_adj_var)
    
    # Report summary
    n_groups = df.groupby(group_by).ngroups if group_by else 1
    n_rows = len(df)
    print(f"FDR recalculated: {n_rows} rows in {n_groups} groups")
    print(f"   Grouped by: {group_by}")
    
    return df
