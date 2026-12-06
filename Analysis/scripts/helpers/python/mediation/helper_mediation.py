import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm
from tqdm.auto import tqdm as tqdm_auto
from adjustText import adjust_text
from collections import Counter
import pickle
import dataframe_image as dfi
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import sys
from pathlib import Path

# Parallelization
import concurrent.futures
from loky import get_reusable_executor

# Add the helpers directories to sys.path for worker processes
_helpers_dir = Path(__file__).parent
_general_dir = _helpers_dir.parent / 'general'
if str(_helpers_dir) not in sys.path:
    sys.path.insert(0, str(_helpers_dir))
if str(_general_dir) not in sys.path:
    sys.path.insert(0, str(_general_dir))

from helper_regression import *


def process_protein_first_pass(protein, expr_df, combined_df, independent_var, dependent_var, 
                              adjustment_vars, proteins_to_skip):
    """
    Process a single protein in the first pass to compute path coefficients and p-values.
    Uses the RegressionAnalysis class for consistent methodology with the original code.
    """
    if protein in proteins_to_skip:
        return None
    
    # Get mediator data
    mediator_data = expr_df[protein]
    
    # Add mediator to combined_df
    analysis_df = combined_df.copy()
    analysis_df['mediator'] = mediator_data
    
    # Create RegressionAnalysis instance for this analysis
    protein_analyzer = RegressionAnalysis(analysis_df)
    
    # Step 1: Independent → Dependent (c path) - Total Effect
    c_result = protein_analyzer.run_regression(
        x_column=independent_var,
        y_column=dependent_var,
        mediation = True, 
        adjustment_vars=adjustment_vars  # Use dynamic adjustment_vars
    )
    c_coef = c_result.beta_x
    c_pval = c_result.p_value_x

    # Step 2: Independent → Mediator (a path)
    a_result = protein_analyzer.run_regression(
        x_column=independent_var,
        y_column='mediator',
        mediation = True,
        adjustment_vars=adjustment_vars  # Use dynamic adjustment_vars
    )
    a_coef = a_result.beta_x
    a_pval = a_result.p_value_x

    # Step 3: For b and c' paths, we need a custom approach because we need 
    # both independent and mediator variables
    # Create design matrix for full model
    variables = [independent_var, 'mediator']
    variables.extend(adjustment_vars)  # Add dynamic adjustment variables
    
    # Drop missing values
    model_df = analysis_df.dropna(subset=variables + [dependent_var])
    
    # Create design matrix with constant
    X_full = sm.add_constant(model_df[variables])
    model_full = sm.OLS(model_df[dependent_var], X_full).fit()
    
    # Get standardized coefficients
    sd_y = model_df[dependent_var].std()
    sd_ind = model_df[independent_var].std()
    sd_med = model_df['mediator'].std()
    
    # b coefficient (standardized)
    b_coef = model_full.params['mediator'] * (sd_med / sd_y)
    b_pval = model_full.pvalues['mediator']
    
    # c' coefficient (standardized)
    cprime_coef = model_full.params[independent_var] * (sd_ind / sd_y)
    cprime_pval = model_full.pvalues[independent_var]

    return {
        'protein': protein,
        'mediator_data': mediator_data,
        'a_pval': a_pval,
        'b_pval': b_pval,
        'c_pval': c_pval,
        'cprime_pval': cprime_pval,
        'a_coef': a_coef,
        'b_coef': b_coef,
        'c_coef': c_coef,
        'cprime_coef': cprime_coef
    }

def bootstrap_indirect_effect_with_regression_analysis(X, M, Y, adjustment_vars, n_samples, meta_df, conf_level):
    """
    Bootstrap the indirect effect with RegressionAnalysis for consistency.
    """
    n = len(X)
    # Adjustment covariates are taken from meta_df by row position (.iloc + .values) below; fail loudly if rows differ
    if hasattr(X, 'index'):
        assert X.index.equals(meta_df.index), "bootstrap: X and meta_df rows are not in the same order"
    indirect_effects = []
    
    for _ in range(n_samples):
        indices = np.random.choice(n, size=n, replace=True)
        
        # Sample the data
        X_boot = X.iloc[indices] if hasattr(X, 'iloc') else pd.Series(X[indices])
        M_boot = M.iloc[indices] if hasattr(M, 'iloc') else pd.Series(M[indices])
        Y_boot = Y.iloc[indices] if hasattr(Y, 'iloc') else pd.Series(Y[indices])
        
        # Create bootstrap dataframe
        boot_df = pd.DataFrame({
            'independent': X_boot,
            'mediator': M_boot,
            'dependent': Y_boot
        })
        
        # Add adjustment variables dynamically
        for var in adjustment_vars:
            if var in meta_df.columns:
                boot_df[var] = meta_df[var].iloc[indices].values
        
        # Create RegressionAnalysis instance
        regression_analyzer = RegressionAnalysis(boot_df)
        
        # a path: independent -> mediator
        a_result = regression_analyzer.run_regression(
            x_column='independent', 
            y_column='mediator',
            mediation = True, 
            adjustment_vars=adjustment_vars  # Use dynamic adjustment_vars
        )
        a_coef = a_result.beta_x  # Using standardized coefficient
        
        # For b path, we need to modify to include both independent and mediator
        # We'll use a custom approach similar to the full model
        df_model = boot_df.copy()
        
        # Create design matrix (const + independent + mediator + adjustment_vars)
        variables = ['independent', 'mediator'] + adjustment_vars
        
        X_b = sm.add_constant(df_model[variables])
        model_b = sm.OLS(df_model['dependent'], X_b, missing='drop').fit()
        
        # Get standardized b coefficient
        complete_data = df_model.dropna(subset=variables + ['dependent'])
        sd_y = complete_data['dependent'].std()
        sd_m = complete_data['mediator'].std()
        b_coef = model_b.params['mediator'] * (sd_m / sd_y)
        
        indirect_effects.append(a_coef * b_coef)
    
    ci_lower, ci_upper = np.percentile(indirect_effects, 
                                     [100 * (1 - conf_level) / 2, 
                                      100 * (1 + conf_level) / 2])
    
    return {
        'indirect_effect_ci_lower': ci_lower,
        'indirect_effect_ci_upper': ci_upper,
        'indirect_effect_se': np.std(indirect_effects),
        'bootstrap_samples': indirect_effects
    }

def calculate_sensitivity(effect_size, se):
    """
    Calculate sensitivity metrics for the indirect effect.
    No changes needed - this function is independent of adjustment variables.
    """
    # Calculate E-value
    rr_point = np.exp(abs(effect_size))
    e_value = rr_point + np.sqrt(rr_point * (rr_point - 1))
    
    # Calculate robustness value (RV)
    rv = effect_size / (2 * se)
    
    return {
        'e_value': e_value,
        'robustness_value': rv
    }

def process_protein_second_pass(i, protein, a_pvals_corrected, b_pvals_corrected, 
                               c_pvals_corrected, cprime_pvals_corrected, a_coefs, b_coefs, 
                               c_coefs, cprime_coefs, a_pvals, b_pvals, c_pvals, cprime_pvals,
                               mediator_data, proteins_for_bootstrap, independent_data, 
                               dependent_data, meta_df, adjustment_vars, n_bootstrap, alpha, conf_level):
    """
    Process a single protein in the second pass for bootstrap and sensitivity analysis.
    """
    a_pval_corr = a_pvals_corrected[i]
    b_pval_corr = b_pvals_corrected[i]
    c_pval_corr = c_pvals_corrected[i]
    cprime_pval_corr = cprime_pvals_corrected[i]
    a_coef = a_coefs[i]
    b_coef = b_coefs[i]
    c_coef = c_coefs[i]
    cprime_coef = cprime_coefs[i]

    # Calculate effects
    direct_effect = cprime_coef
    indirect_effect = a_coef * b_coef
    total_effect = direct_effect + indirect_effect
    
    bootstrap_stats = None
    sensitivity_stats = None
    
    # Determine mediation type based on FDR-corrected p-values
    if protein in proteins_for_bootstrap:
        
        # Proceed with bootstrap and sensitivity analysis
        bootstrap_stats = bootstrap_indirect_effect_with_regression_analysis(
            independent_data,
            mediator_data,
            dependent_data,
            adjustment_vars,  # Pass dynamic adjustment_vars
            n_bootstrap,
            meta_df,
            conf_level
        )

        # Calculate sensitivity metrics
        sensitivity_stats = calculate_sensitivity(
            indirect_effect,
            bootstrap_stats['indirect_effect_se']
        )

        if c_pval_corr < alpha: # Direct Effect
            if cprime_pval_corr < alpha:
                mediation_type = "Partial mediation"
            else:
                mediation_type = "Complete mediation"
        else:
            mediation_type = "No mediation"
    else:
        mediation_type = "No mediation"

    # Store results with additional fields
    result_dict = {
        'Protein': protein,
        'Path_c_coef': c_coef,
        'Path_c_pval': c_pvals[i],
        'Path_c_FDR': c_pval_corr,
        'Path_a_coef': a_coef,
        'Path_a_pval': a_pvals[i],
        'Path_a_FDR': a_pval_corr,
        'Path_b_coef': b_coef,
        'Path_b_pval': b_pvals[i],
        'Path_b_FDR': b_pval_corr,
        'Path_cprime_coef': cprime_coef,
        'Path_cprime_pval': cprime_pvals[i],
        'Path_cprime_FDR': cprime_pval_corr,
        'Direct_Effect': direct_effect,
        'Indirect_Effect': indirect_effect,
        'Total_Effect': total_effect,
        'Proportion_Mediated': indirect_effect / total_effect if total_effect != 0 else 0,
        'Mediation_Type': mediation_type
    }

    # Add bootstrap and sensitivity results if available
    if bootstrap_stats:
        result_dict.update({
            'CI_Lower': bootstrap_stats['indirect_effect_ci_lower'],
            'CI_Upper': bootstrap_stats['indirect_effect_ci_upper'],
            'Indirect_Effect_SE': bootstrap_stats['indirect_effect_se'],
            'E_Value': sensitivity_stats['e_value'],
            'Robustness_Value': sensitivity_stats['robustness_value'],
            'bootstrap_distribution': bootstrap_stats['bootstrap_samples']
        })

    return result_dict

def protein_mediation_baron_kenny_parallel(expr_df, 
                                  meta_df,
                                  independent_var, 
                                  dependent_var,
                                  adjustment_vars=None,  # NEW: Replace adjust parameter
                                  log_transform_independent=True,
                                  log_transform_dependent=False,
                                  fdr_method='fdr_bh',
                                  n_bootstrap=1000,
                                  conf_level=0.95, 
                                  alpha=0.05,
                                  proteins_to_analyze=None,
                                  n_jobs=-1):
    """
    Parallelized version of the enhanced Baron-Kenny mediation analysis
    """
    import multiprocessing
    
    # Handle adjustment_vars parameter
    if adjustment_vars is None:
        adjustment_vars = ['Age', 'Female']
    
    if n_jobs is None or n_jobs <= 0:
        # Use all available CPUs if n_jobs is None or <= 0
        n_jobs = multiprocessing.cpu_count()
        print(f"Using all available CPUs: {n_jobs}")
    else:
        print(f"Using {n_jobs} CPUs")
    
    print(f"Using adjustment variables: {adjustment_vars}")
    
    # Preprocessing steps
    def get_column_data(col_name, meta_df, expr_df):
        if col_name in meta_df.columns:
            return meta_df[col_name]
        elif col_name in expr_df.columns:
            return expr_df[col_name]
        else:
            raise ValueError(f"Column '{col_name}' not found in either dataframe")
    
    # Preprocess data
    independent_data = get_column_data(independent_var, meta_df, expr_df).dropna()
    dependent_data = get_column_data(dependent_var, meta_df, expr_df).dropna()

    # Get common indices across all required data
    common_indices = expr_df.index.intersection(meta_df.index)
    common_indices = common_indices.intersection(independent_data.index)
    common_indices = common_indices.intersection(dependent_data.index)
    
    # Check if adjustment variables exist and filter indices accordingly
    for var in adjustment_vars:
        if var in meta_df.columns:
            var_data = meta_df[var].dropna()
            common_indices = common_indices.intersection(var_data.index)
        elif var in expr_df.columns:
            var_data = expr_df[var].dropna()
            common_indices = common_indices.intersection(var_data.index)
        else:
            print(f"Warning: Adjustment variable '{var}' not found in either dataframe. Skipping.")
            adjustment_vars = [v for v in adjustment_vars if v != var]
    
    # Subset all data to common indices
    expr_df = np.log2(expr_df.loc[common_indices].copy())
    meta_df = meta_df.loc[common_indices].copy()
    independent_data = independent_data.loc[common_indices]
    dependent_data = dependent_data.loc[common_indices]
    
    # Apply log transformations if specified
    if log_transform_independent:
        independent_data = np.log2(independent_data)
    if log_transform_dependent:
        dependent_data = np.log2(dependent_data)
    
    # Create a combined DataFrame for analysis
    combined_df = pd.DataFrame({
        independent_var: independent_data,
        dependent_var: dependent_data
    })

    # Add adjustment variables to combined_df
    for var in adjustment_vars:
        if var in meta_df.columns:
            combined_df[var] = meta_df[var]
        elif var in expr_df.columns:
            combined_df[var] = expr_df[var]
    
    # Define proteins to skip
    proteins_to_skip = ['13105-7', # SNAP25
                        '13242-134', # SHANK3
                        '15325-14', # GAP43
                        '17367-5', # STMN1 (pTau)
                        '5854-60', # MAPT (pTau)
                        '18303-39', # NG36  
                        '18890-227', # FGB
                        '2796-62', # Fibrinogen
                        '4907-56',# Fibrinogen D-Dimer
                        '4989-7' #FGG
                       ]
    
    # Determine which proteins to process
    if proteins_to_analyze is None:
        proteins_to_process = expr_df.columns
        version = 'All'
    else:
        proteins_to_process = proteins_to_analyze
        version = 'Select'
    
    print(f"Starting parallel processing for first pass with {n_jobs} workers")
    
    # STEP 1: First pass - Parallel processing for initial model fitting
    first_pass_results = []
    
    # Use loky executor for Jupyter compatibility
    executor = get_reusable_executor(max_workers=n_jobs)
    
    # Submit all protein processing jobs to the executor
    futures = []
    for protein in proteins_to_process:
        if protein not in proteins_to_skip:
            future = executor.submit(
                process_protein_first_pass,
                protein, expr_df, combined_df, independent_var, dependent_var, 
                adjustment_vars, proteins_to_skip  # Pass adjustment_vars
            )
            futures.append(future)
    
    # Process results as they complete
    for future in tqdm(concurrent.futures.as_completed(futures), 
                     total=len(futures), 
                     desc=f"Initial Run of BK-MA Over {version} Proteins"):
        result = future.result()
        if result:  # Skip None results (skipped proteins)
            first_pass_results.append(result)
    
    # Extract results from first pass
    proteins = [r['protein'] for r in first_pass_results]
    mediator_data_list = [r['mediator_data'] for r in first_pass_results]
    a_pvals = [r['a_pval'] for r in first_pass_results]
    b_pvals = [r['b_pval'] for r in first_pass_results]
    c_pvals = [r['c_pval'] for r in first_pass_results]
    cprime_pvals = [r['cprime_pval'] for r in first_pass_results]
    a_coefs = [r['a_coef'] for r in first_pass_results]
    b_coefs = [r['b_coef'] for r in first_pass_results]
    c_coefs = [r['c_coef'] for r in first_pass_results]
    cprime_coefs = [r['cprime_coef'] for r in first_pass_results]
    
    # Apply FDR correction to p-values
    _, a_pvals_corrected = multipletests(a_pvals, method=fdr_method)[:2]
    _, b_pvals_corrected = multipletests(b_pvals, method=fdr_method)[:2]
    _, c_pvals_corrected = multipletests(c_pvals, method=fdr_method)[:2]
    _, cprime_pvals_corrected = multipletests(cprime_pvals, method=fdr_method)[:2]
    
    # Determine which proteins to bootstrap
    if proteins_to_analyze is None:
        print("Proteins are screened")
        proteins_for_bootstrap = []
        for i, protein in enumerate(proteins):
            # Check if both p-values are significant
            if a_pvals_corrected[i] < alpha and b_pvals_corrected[i] < alpha:
                # Get the c_coef value for this protein
                protein_c_coef = c_coefs[i]
                # Get a_coef and b_coef for this protein
                protein_a_coef = a_coefs[i]
                protein_b_coef = b_coefs[i]
                
                # Original effect should be same direction as mediation path 
                if (protein_c_coef > 0 and (protein_a_coef * protein_b_coef) > 0) or \
                   (protein_c_coef < 0 and (protein_a_coef * protein_b_coef) < 0):
                    proteins_for_bootstrap.append(protein)
    else:
        proteins_for_bootstrap = proteins_to_analyze
        print('Proteins are determined by expert')
    
    # STEP 2: Second pass - Parallel processing for bootstrap and sensitivity analysis
    print(f"Starting parallel processing for second pass with {n_jobs} workers")
    
    mediation_results = []
    bootstrap_distributions = {}
    
    # Use loky executor for Jupyter compatibility
    executor = get_reusable_executor(max_workers=n_jobs)
    
    # Submit all protein analysis jobs to the executor
    futures = []
    for i, protein in enumerate(proteins):
        future = executor.submit(
            process_protein_second_pass,
            i, protein, a_pvals_corrected, b_pvals_corrected,
            c_pvals_corrected, cprime_pvals_corrected, a_coefs, b_coefs, c_coefs, 
            cprime_coefs, a_pvals, b_pvals, c_pvals, cprime_pvals,
            mediator_data_list[i], proteins_for_bootstrap, independent_data, 
            dependent_data, meta_df, adjustment_vars, n_bootstrap, alpha, conf_level  # Pass adjustment_vars
        )
        futures.append(future)
    
    # Process results as they complete
    for future in tqdm(concurrent.futures.as_completed(futures), 
                     total=len(futures), 
                     desc="Second Run of BK-MA Over Initially Significant Proteins"):
        result = future.result()
        
        # Extract bootstrap distribution if available
        if 'bootstrap_distribution' in result:
            bootstrap_distributions[result['Protein']] = result.pop('bootstrap_distribution')
        
        mediation_results.append(result)
    
    # Create results DataFrame
    results_df = pd.DataFrame(mediation_results)
    
    # Sort by strength of mediation
    results_df = results_df.sort_values('Indirect_Effect', key=abs, ascending=False)
    
    # Prepare visualization-friendly output
    viz_ready_output = {
        'full_results': results_df,
        'significant_mediators': results_df[
            (results_df['Path_a_FDR'] < alpha) & 
            (results_df['Path_b_FDR'] < alpha) &
            (
                # If c_coef > 0, a_coef x b_coef should be > 0 (same sign)
                ((results_df['Path_c_coef'] > 0) & (results_df['Path_a_coef'] * results_df['Path_b_coef'] > 0)) |
                # If c_coef < 0, a_coef x b_coef should be < 0 (opposite signs)
                ((results_df['Path_c_coef'] < 0) & (results_df['Path_a_coef'] * results_df['Path_b_coef'] < 0))
            )
        ],
        'complete_mediators': results_df[
            results_df['Mediation_Type'] == "Complete mediation"
        ],
        'partial_mediators': results_df[
            results_df['Mediation_Type'] == "Partial mediation"
        ],
        'analysis_info': {
            'independent_var': independent_var,
            'dependent_var': dependent_var,
            'adjustment_vars': adjustment_vars,  # Include adjustment_vars in info
            'n_proteins': len(expr_df.columns),
            'n_samples': len(common_indices),
            'n_bootstrap': n_bootstrap,
            'confidence_level': conf_level,
            'proteins_analyzed': 'all' if proteins_to_analyze is None else proteins_to_analyze,
            'n_proteins_bootstrapped': len(proteins_for_bootstrap)
        },
        'bootstrap_distributions': bootstrap_distributions
    }
    
    return viz_ready_output