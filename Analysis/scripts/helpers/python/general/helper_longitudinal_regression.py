"""
Longitudinal Regression Analysis Helper
=======================================

This module extends the existing helper_regression.py with functions for
longitudinal/repeated measures analysis using linear mixed-effects models.

Compatible with the thromboinflammation project style and visualization.

Author: Jonah Nadelmann Keller
Date: 2025-12-02

Usage:
------
from Analysis.helper_scripts.helper_longitudinal_regression import (
    LongitudinalRegressionAnalysis,
    run_longitudinal_regressions,
    plot_longitudinal_regression,
    plot_longitudinal_trajectories
)

# Run analysis
analyzer = LongitudinalRegressionAnalysis(df, subject_id_col='patient_id')
result = analyzer.run_lme_baseline_interaction(
    baseline_predictor='Fibrinogen',
    outcome='SHANK3',
    time_var='visit',
    adjustment_vars=['Age', 'Female']
)

# Plot
fig, ax = plt.subplots()
plot_longitudinal_regression(df, result, ax=ax)
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
import statsmodels.api as sm
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple, Union
import warnings
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

# COLOR PALETTE (matching helper_regression.py)

color_dict = {
    "Upregulation": {
        "hex": "#F4D03F",
        "rgb": (244/255, 208/255, 63/255),
    },
    "Downregulation": {
        "hex": "#5DADE2",
        "rgb": (93/255, 173/255, 226/255),
    },
    "Discovery": {
        "hex": "#9f89c1",
        "rgb": (159/255, 137/255, 193/255),
    },
    "Validation": {
        "hex": "#F98133",
        "rgb": (249/255, 129/255, 51/255),
    },
    "High": {
        "hex": "#d62728",
        "rgb": (214/255, 39/255, 40/255),
    },
    "Low": {
        "hex": "#1f77b4",
        "rgb": (31/255, 119/255, 180/255),
    },
    "Neutral": {
        "hex": "#7f7f7f",
        "rgb": (127/255, 127/255, 127/255),
    }
}

# DATA CLASSES

@dataclass
class LongitudinalRegressionResults:
    """Data class to store longitudinal regression results."""
    # Main effects
    beta_baseline: float
    beta_time: float
    beta_interaction: float
    
    # P-values
    p_value_baseline: float
    p_value_time: float
    p_value_interaction: float
    
    # Sample info
    n_subjects: int
    n_observations: int
    prop_female: float
    
    # Variable names
    baseline_predictor: str
    outcome: str
    time_var: str
    adjustment_vars: List[str]
    subject_id_col: str
    
    # Adjustment variable coefficients
    adjustment_betas: Dict[str, float] = field(default_factory=dict)
    adjustment_pvalues: Dict[str, float] = field(default_factory=dict)
    
    # Adjusted p-values (after FDR correction)
    adj_p_value_baseline: Optional[float] = None
    adj_p_value_time: Optional[float] = None
    adj_p_value_interaction: Optional[float] = None
    
    # Random effects
    random_intercept_variance: Optional[float] = None
    random_slope_variance: Optional[float] = None
    
    # Model info
    model_formula: Optional[str] = None
    converged: bool = True


# MAIN ANALYSIS CLASS

class LongitudinalRegressionAnalysis:
    """
    Class for longitudinal regression analysis with mixed-effects models.
    """
    
    def __init__(self, df: pd.DataFrame, subject_id_col: str = 'patient_id'):
        self.df = df.copy()
        self.subject_id_col = subject_id_col
        
        # Ensure subject ID column exists
        if subject_id_col not in self.df.columns:
            # Try common alternatives
            alternatives = ['PIDN', 'PatientID', 'SubjectID', 'ID', 'sample_id']
            for alt in alternatives:
                if alt in self.df.columns:
                    self.df[subject_id_col] = self.df[alt]
                    break
            else:
                raise ValueError(f"Subject ID column '{subject_id_col}' not found. "
                               f"Available columns: {list(self.df.columns[:20])}...")
    
    def _prepare_data(self, 
                      baseline_predictor: str, 
                      outcome: str, 
                      time_var: str,
                      adjustment_vars: List[str],
                      auto_log: bool = True) -> pd.DataFrame:
        """Prepare data for analysis with optional log transformation."""
        df_model = self.df.copy()
        
        # Auto log transform if all values > 0
        if auto_log:
            if (df_model[baseline_predictor].dropna() > 0).all():
                df_model[baseline_predictor] = np.log2(df_model[baseline_predictor])
            if (df_model[outcome].dropna() > 0).all():
                df_model[outcome] = np.log2(df_model[outcome])
        
        # Ensure Female column exists
        if 'Female' not in df_model.columns and 'sex' in df_model.columns:
            df_model['Female'] = (df_model['sex'] == 2).astype(int)
        
        # Ensure Age column exists
        if 'Age' not in df_model.columns and 'age_at_visit' in df_model.columns:
            df_model['Age'] = df_model['age_at_visit']
        
        return df_model
    
    def _get_baseline_values(self, df: pd.DataFrame, column: str, time_var: str) -> pd.Series:
        """Get baseline (first visit) values for each subject."""
        baseline_idx = df.groupby(self.subject_id_col)[time_var].idxmin()
        baseline_values = df.loc[baseline_idx].set_index(self.subject_id_col)[column]
        return df[self.subject_id_col].map(baseline_values)
    
    def run_lme_baseline_interaction(self,
                                     baseline_predictor: str,
                                     outcome: str,
                                     time_var: str = 'visit',
                                     adjustment_vars: Optional[List[str]] = None,
                                     random_slope: bool = False,
                                     auto_log: bool = True) -> LongitudinalRegressionResults:
        """
        Run linear mixed-effects model testing if baseline predictor affects
        the rate of change in outcome over time.
        
        Model: outcome ~ baseline_predictor + time + baseline_predictor×time + covariates + (1|subject)
        """
        if adjustment_vars is None:
            adjustment_vars = ['Age', 'Female']
        
        # Prepare data
        df_model = self._prepare_data(baseline_predictor, outcome, time_var, 
                                      adjustment_vars, auto_log)
        
        # Get baseline predictor values
        df_model['baseline_predictor'] = self._get_baseline_values(
            df_model, baseline_predictor, time_var
        )
        
        # Create interaction term
        df_model['predictor_x_time'] = df_model['baseline_predictor'] * df_model[time_var]
        
        # Drop missing values
        model_vars = ['baseline_predictor', outcome, time_var, 'predictor_x_time', 
                      self.subject_id_col] + adjustment_vars
        df_complete = df_model.dropna(subset=[v for v in model_vars if v in df_model.columns])
        
        # Build formula
        fixed_effects = ['baseline_predictor', time_var, 'predictor_x_time'] + adjustment_vars
        formula = f"{outcome} ~ {' + '.join(fixed_effects)}"
        
        # Fit model
        try:
            if random_slope:
                model = MixedLM.from_formula(
                    formula, 
                    groups=self.subject_id_col,
                    re_formula=f"~{time_var}",
                    data=df_complete
                )
            else:
                model = MixedLM.from_formula(
                    formula, 
                    groups=self.subject_id_col,
                    data=df_complete
                )
            
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = model.fit(reml=True)
            
            converged = True
        except Exception as e:
            print(f"Warning: Model fitting failed: {e}")
            # Return empty results
            return LongitudinalRegressionResults(
                beta_baseline=np.nan, beta_time=np.nan, beta_interaction=np.nan,
                p_value_baseline=np.nan, p_value_time=np.nan, p_value_interaction=np.nan,
                n_subjects=0, n_observations=0, prop_female=0,
                baseline_predictor=baseline_predictor, outcome=outcome,
                time_var=time_var, adjustment_vars=adjustment_vars,
                subject_id_col=self.subject_id_col, converged=False
            )
        
        # Extract results
        sd_y = df_complete[outcome].std()
        sd_baseline = df_complete['baseline_predictor'].std()
        sd_time = df_complete[time_var].std()
        
        # Standardized betas
        beta_baseline = fit.params.get('baseline_predictor', np.nan) * (sd_baseline / sd_y)
        beta_time = fit.params.get(time_var, np.nan) * (sd_time / sd_y)
        
        # For interaction, use product of SDs
        sd_interaction = df_complete['predictor_x_time'].std()
        beta_interaction = fit.params.get('predictor_x_time', np.nan) * (sd_interaction / sd_y)
        
        # Get random effect variance
        try:
            random_intercept_var = float(fit.cov_re.iloc[0, 0])
        except:
            random_intercept_var = np.nan
        
        # Calculate adjustment variable betas
        adj_betas = {}
        adj_pvals = {}
        for var in adjustment_vars:
            if var in fit.params.index:
                if var == 'Female':
                    prop = df_complete[var].mean()
                    sd_var = np.sqrt(prop * (1 - prop))
                else:
                    sd_var = df_complete[var].std()
                adj_betas[var] = fit.params[var] * (sd_var / sd_y)
                adj_pvals[var] = fit.pvalues.get(var, np.nan)
        
        # Create results object
        results = LongitudinalRegressionResults(
            beta_baseline=beta_baseline,
            beta_time=beta_time,
            beta_interaction=beta_interaction,
            p_value_baseline=fit.pvalues.get('baseline_predictor', np.nan),
            p_value_time=fit.pvalues.get(time_var, np.nan),
            p_value_interaction=fit.pvalues.get('predictor_x_time', np.nan),
            n_subjects=df_complete[self.subject_id_col].nunique(),
            n_observations=len(df_complete),
            prop_female=df_complete['Female'].mean() if 'Female' in df_complete.columns else 0,
            baseline_predictor=baseline_predictor,
            outcome=outcome,
            time_var=time_var,
            adjustment_vars=adjustment_vars,
            subject_id_col=self.subject_id_col,
            adjustment_betas=adj_betas,
            adjustment_pvalues=adj_pvals,
            random_intercept_variance=random_intercept_var,
            model_formula=formula,
            converged=converged
        )
        
        return results
    
    def run_change_score_regression(self,
                                    baseline_predictor: str,
                                    outcome: str,
                                    time_var: str = 'visit',
                                    adjustment_vars: Optional[List[str]] = None,
                                    auto_log: bool = True) -> LongitudinalRegressionResults:
        """
        Run change score regression: Does baseline predictor predict change in outcome?
        
        Model: (outcome_last - outcome_first) ~ baseline_predictor + covariates
        
        This is a simpler alternative to LME for 2-timepoint data.
        """
        if adjustment_vars is None:
            adjustment_vars = ['Age', 'Female']
        
        df_model = self._prepare_data(baseline_predictor, outcome, time_var,
                                      adjustment_vars, auto_log)
        
        # Get first and last values for each subject
        first_idx = df_model.groupby(self.subject_id_col)[time_var].idxmin()
        last_idx = df_model.groupby(self.subject_id_col)[time_var].idxmax()
        
        first_values = df_model.loc[first_idx].set_index(self.subject_id_col)
        last_values = df_model.loc[last_idx].set_index(self.subject_id_col)
        
        # Calculate change scores
        change_df = pd.DataFrame({
            'baseline_predictor': first_values[baseline_predictor],
            'outcome_change': last_values[outcome] - first_values[outcome],
            'time_diff': last_values[time_var] - first_values[time_var]
        })
        
        # Add adjustment variables from baseline
        for var in adjustment_vars:
            if var in first_values.columns:
                change_df[var] = first_values[var]
        
        change_df = change_df.dropna()
        
        # Only include subjects with actual change (time_diff > 0)
        change_df = change_df[change_df['time_diff'] > 0]
        
        if len(change_df) < 10:
            print(f"Warning: Only {len(change_df)} subjects with longitudinal data")
        
        # Run OLS regression
        X_vars = ['baseline_predictor'] + [v for v in adjustment_vars if v in change_df.columns]
        X = sm.add_constant(change_df[X_vars])
        y = change_df['outcome_change']
        
        try:
            model = sm.OLS(y, X).fit()
            
            sd_y = y.std()
            sd_x = change_df['baseline_predictor'].std()
            beta_baseline = model.params['baseline_predictor'] * (sd_x / sd_y)
            
            results = LongitudinalRegressionResults(
                beta_baseline=beta_baseline,
                beta_time=np.nan,  # Not applicable for change score
                beta_interaction=np.nan,
                p_value_baseline=model.pvalues['baseline_predictor'],
                p_value_time=np.nan,
                p_value_interaction=np.nan,
                n_subjects=len(change_df),
                n_observations=len(change_df),
                prop_female=change_df['Female'].mean() if 'Female' in change_df.columns else 0,
                baseline_predictor=baseline_predictor,
                outcome=outcome,
                time_var=time_var,
                adjustment_vars=adjustment_vars,
                subject_id_col=self.subject_id_col,
                converged=True
            )
            
            return results
            
        except Exception as e:
            print(f"Error in change score regression: {e}")
            return None


# BATCH ANALYSIS FUNCTIONS

def run_longitudinal_regressions(
    df: pd.DataFrame,
    comparisons: List[Dict],
    subject_id_col: str = 'patient_id',
    adjust_pvalues: bool = True
) -> Tuple[List[LongitudinalRegressionResults], pd.DataFrame]:
    """
    Run multiple longitudinal regressions and adjust p-values.
    """
    analyzer = LongitudinalRegressionAnalysis(df, subject_id_col=subject_id_col)
    results = []
    
    for comp in comparisons:
        result = analyzer.run_lme_baseline_interaction(
            baseline_predictor=comp['baseline_predictor'],
            outcome=comp['outcome'],
            time_var=comp.get('time_var', 'visit'),
            adjustment_vars=comp.get('adjustment_vars', ['Age', 'Female']),
            auto_log=comp.get('auto_log', True)
        )
        results.append(result)
    
    # Create summary table
    summary_data = []
    for r in results:
        row = {
            'baseline_predictor': r.baseline_predictor,
            'outcome': r.outcome,
            'beta_baseline': r.beta_baseline,
            'beta_time': r.beta_time,
            'beta_interaction': r.beta_interaction,
            'p_value_baseline': r.p_value_baseline,
            'p_value_time': r.p_value_time,
            'p_value_interaction': r.p_value_interaction,
            'n_subjects': r.n_subjects,
            'n_observations': r.n_observations,
            'converged': r.converged
        }
        summary_data.append(row)
    
    summary = pd.DataFrame(summary_data)
    
    # Adjust p-values
    if adjust_pvalues and len(summary) > 0:
        for p_col, adj_col in [
            ('p_value_interaction', 'adj_p_value_interaction'),
            ('p_value_baseline', 'adj_p_value_baseline'),
            ('p_value_time', 'adj_p_value_time')
        ]:
            if p_col in summary.columns:
                mask = summary[p_col].notna()
                if mask.sum() > 0:
                    _, pvals_corrected, _, _ = multipletests(
                        summary.loc[mask, p_col], method='fdr_bh'
                    )
                    summary.loc[mask, adj_col] = pvals_corrected
                    
                    # Update results objects
                    for i, (result, adj_p) in enumerate(zip(results, pvals_corrected)):
                        if adj_col == 'adj_p_value_interaction':
                            result.adj_p_value_interaction = adj_p
                        elif adj_col == 'adj_p_value_baseline':
                            result.adj_p_value_baseline = adj_p
                        elif adj_col == 'adj_p_value_time':
                            result.adj_p_value_time = adj_p
    
    return results, summary


def create_longitudinal_comparisons(
    baseline_predictors: Union[str, List[str]],
    outcomes: Union[str, List[str]],
    time_var: str = 'visit',
    adjustment_vars: Optional[List[str]] = None,
    one_to_one: bool = False
) -> List[Dict]:
    """
    Create comparison list for longitudinal regression analysis.
    """
    if isinstance(baseline_predictors, str):
        baseline_predictors = [baseline_predictors]
    if isinstance(outcomes, str):
        outcomes = [outcomes]
    if adjustment_vars is None:
        adjustment_vars = ['Age', 'Female']
    
    comparisons = []
    
    if one_to_one:
        if len(baseline_predictors) != len(outcomes):
            raise ValueError("For 1:1 mapping, lists must have same length")
        for bp, out in zip(baseline_predictors, outcomes):
            comparisons.append({
                'baseline_predictor': bp,
                'outcome': out,
                'time_var': time_var,
                'adjustment_vars': adjustment_vars.copy()
            })
    else:
        for bp in baseline_predictors:
            for out in outcomes:
                comparisons.append({
                    'baseline_predictor': bp,
                    'outcome': out,
                    'time_var': time_var,
                    'adjustment_vars': adjustment_vars.copy()
                })
    
    return comparisons


# VISUALIZATION FUNCTIONS

def plot_longitudinal_regression(
    df: pd.DataFrame,
    results: LongitudinalRegressionResults,
    ax: Optional[plt.Axes] = None,
    stratify_by_median: bool = True,
    show_individual: bool = False,
    analysis: str = 'Discovery',
    alpha: float = 0.6
) -> plt.Axes:
    """
    Plot longitudinal regression results showing trajectories.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(10, 8))
    
    df_plot = df.copy()
    
    # Auto log transform
    if (df_plot[results.baseline_predictor].dropna() > 0).all():
        df_plot[results.baseline_predictor] = np.log2(df_plot[results.baseline_predictor])
    if (df_plot[results.outcome].dropna() > 0).all():
        df_plot[results.outcome] = np.log2(df_plot[results.outcome])
    
    # Get baseline values
    baseline_idx = df_plot.groupby(results.subject_id_col)[results.time_var].idxmin()
    baseline_values = df_plot.loc[baseline_idx].set_index(results.subject_id_col)[results.baseline_predictor]
    
    if stratify_by_median:
        median_val = baseline_values.median()
        high_subjects = baseline_values[baseline_values > median_val].index
        low_subjects = baseline_values[baseline_values <= median_val].index
        
        df_plot['Group'] = 'Low'
        df_plot.loc[df_plot[results.subject_id_col].isin(high_subjects), 'Group'] = 'High'
        
        # Calculate mean trajectories
        mean_high = df_plot[df_plot['Group'] == 'High'].groupby(results.time_var)[results.outcome].agg(['mean', 'sem'])
        mean_low = df_plot[df_plot['Group'] == 'Low'].groupby(results.time_var)[results.outcome].agg(['mean', 'sem'])
        
        # Plot mean trajectories
        ax.plot(mean_high.index, mean_high['mean'], 
               color=color_dict['High']['rgb'], linewidth=3, marker='o', markersize=8,
               label=f'High {results.baseline_predictor} (n={len(high_subjects)})')
        ax.fill_between(mean_high.index,
                       mean_high['mean'] - 1.96*mean_high['sem'],
                       mean_high['mean'] + 1.96*mean_high['sem'],
                       color=color_dict['High']['rgb'], alpha=0.2)
        
        ax.plot(mean_low.index, mean_low['mean'],
               color=color_dict['Low']['rgb'], linewidth=3, marker='o', markersize=8,
               label=f'Low {results.baseline_predictor} (n={len(low_subjects)})')
        ax.fill_between(mean_low.index,
                       mean_low['mean'] - 1.96*mean_low['sem'],
                       mean_low['mean'] + 1.96*mean_low['sem'],
                       color=color_dict['Low']['rgb'], alpha=0.2)
        
        if show_individual:
            for subject_id in df_plot[results.subject_id_col].unique():
                subj_data = df_plot[df_plot[results.subject_id_col] == subject_id].sort_values(results.time_var)
                if len(subj_data) >= 2:
                    color = color_dict['High']['rgb'] if subject_id in high_subjects else color_dict['Low']['rgb']
                    ax.plot(subj_data[results.time_var], subj_data[results.outcome],
                           color=color, alpha=0.3, linewidth=1)
    
    # Add statistics box
    stats_text = (f"Interaction: β = {results.beta_interaction:.3f}\n"
                 f"p = {results.p_value_interaction:.2e}")
    ax.text(0.98, 0.05, stats_text, transform=ax.transAxes,
           fontsize=11, verticalalignment='bottom', horizontalalignment='right',
           bbox=dict(boxstyle='round', facecolor='white', edgecolor='black', 
                    linewidth=2, alpha=0.9))
    
    # Labels and title
    ax.set_xlabel(results.time_var.replace('_', ' ').title(), fontsize=12, fontweight='bold')
    ax.set_ylabel(f'{results.outcome} (log₂ RFU)', fontsize=12, fontweight='bold')
    ax.set_title(f'{results.baseline_predictor} → {results.outcome} Trajectories\n'
                f'(N={results.n_subjects} subjects, {results.n_observations} observations)',
                fontsize=13, fontweight='bold')
    
    ax.legend(frameon=True, loc='upper left', fontsize=10)
    ax.grid(True, alpha=0.3, linestyle='--')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    return ax


def plot_longitudinal_effect_sizes(
    results: LongitudinalRegressionResults,
    ax: Optional[plt.Axes] = None
) -> plt.Axes:
    """
    Plot effect sizes from longitudinal regression.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))
    
    effects = ['Baseline', 'Time', 'Interaction']
    betas = [results.beta_baseline, results.beta_time, results.beta_interaction]
    pvals = [results.p_value_baseline, results.p_value_time, results.p_value_interaction]
    
    colors = []
    for p in pvals:
        if p < 0.001:
            colors.append(color_dict['High']['rgb'])
        elif p < 0.05:
            colors.append(color_dict['Validation']['rgb'])
        else:
            colors.append(color_dict['Neutral']['rgb'])
    
    y_pos = np.arange(len(effects))
    bars = ax.barh(y_pos, betas, color=colors, alpha=0.7, edgecolor='black', linewidth=1.5)
    
    ax.set_yticks(y_pos)
    ax.set_yticklabels(effects, fontsize=11)
    ax.set_xlabel('Standardized β', fontsize=12, fontweight='bold')
    ax.set_title('Effect Sizes', fontsize=13, fontweight='bold')
    ax.axvline(x=0, color='black', linestyle='-', linewidth=1)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    # Add p-values
    for i, (bar, pval) in enumerate(zip(bars, pvals)):
        width = bar.get_width()
        x_pos = width + 0.01 if width > 0 else width - 0.01
        ha = 'left' if width > 0 else 'right'
        
        if pval < 0.001:
            p_text = 'p < 0.001***'
        elif pval < 0.01:
            p_text = f'p = {pval:.3f}**'
        elif pval < 0.05:
            p_text = f'p = {pval:.3f}*'
        else:
            p_text = f'p = {pval:.3f}'
        
        ax.text(x_pos, i, f' {p_text}', ha=ha, va='center', fontsize=10, fontweight='bold')
    
    return ax


def plot_multiple_longitudinal(
    df: pd.DataFrame,
    results_list: List[LongitudinalRegressionResults],
    figsize: Tuple[int, int] = (15, 10),
    **plot_kwargs
) -> plt.Figure:
    """
    Plot multiple longitudinal regression results in a grid.
    """
    n_plots = len(results_list)
    n_cols = int(np.ceil(np.sqrt(n_plots)))
    n_rows = int(np.ceil(n_plots / n_cols))
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    if n_plots == 1:
        axes = [axes]
    else:
        axes = axes.flatten()
    
    for i, result in enumerate(results_list):
        plot_longitudinal_regression(df, result, ax=axes[i], **plot_kwargs)
    
    # Hide extra subplots
    for i in range(n_plots, len(axes)):
        axes[i].set_visible(False)
    
    plt.tight_layout()
    return fig


# MAIN EXECUTION (for testing)

if __name__ == "__main__":
    print("Longitudinal Regression Helper loaded successfully!")
    print("\nAvailable functions:")
    print("  - LongitudinalRegressionAnalysis: Main analysis class")
    print("  - run_longitudinal_regressions: Batch analysis")
    print("  - create_longitudinal_comparisons: Create comparison specs")
    print("  - plot_longitudinal_regression: Visualize trajectories")
    print("  - plot_longitudinal_effect_sizes: Visualize effect sizes")
    print("  - plot_multiple_longitudinal: Grid of plots")
