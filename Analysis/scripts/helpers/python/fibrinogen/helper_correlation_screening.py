# CORRELATION SCREENING
# Sequential correlation analysis for finding SOMAmer surrogates

import pandas as pd
import numpy as np
from scipy import stats
from tqdm import tqdm
import pickle
from pathlib import Path


def screen_somamer_correlations(
    df,
    target_columns,
    cols_to_check,
    n_top=10,
    save=True,
    output_file='../../../../Results/fibrinogen/data/surrogate_correlation_results.pkl'
):
    """
    Screen SOMAmers for correlations with ELISA targets (sequential version).
    
    This is a non-parallel version that avoids multiprocessing issues in notebooks.
    """
    
    results = {}
    
    print("\nSCREENING SOMAMERS FOR CORRELATIONS")
    print(f"Targets: {len(target_columns)}")
    print(f"SOMAmers to check: {len(cols_to_check)}\n")
    
    for target in target_columns:
        print(f"Processing: {target}")
        
        correlations = []
        
        # Calculate correlations sequentially with progress bar
        for col in tqdm(cols_to_check, desc=f"  Correlating with {target}"):
            if col == target:
                continue
            
            try:
                # Get valid data
                valid_data = df[[target, col]].dropna()
                
                if len(valid_data) >= 10:
                    # Log transform and calculate correlation
                    x_log = np.log1p(valid_data[target])
                    y_log = np.log1p(valid_data[col])
                    
                    r, p = stats.pearsonr(x_log, y_log)
                    
                    correlations.append({
                        'Column': col,
                        'Correlation': abs(r),
                        'P-value': p
                    })
            except:
                pass
        
        # Sort and get top N
        if correlations:
            corr_df = pd.DataFrame(correlations)
            corr_df = corr_df.sort_values('Correlation', ascending=False)
            corr_df['p_adjusted'] = corr_df['P-value'] * len(corr_df)
            corr_df = corr_df.head(n_top)
            results[target] = corr_df
            
            print(f"  Found {len(correlations)} valid correlations")
            print(f"  Top correlation: {corr_df.iloc[0]['Column']} (r = {corr_df.iloc[0]['Correlation']:.3f})\n")
        else:
            results[target] = pd.DataFrame()
            print(f"  No valid correlations found\n")
    
    # Save results if requested
    if save:
        output_path = Path(output_file)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        with open(output_path, 'wb') as f:
            pickle.dump(results, f)
        
        print(f"Saved results to: {output_path}")
    
    return results


def load_correlation_results(input_file='../../../../Results/fibrinogen/data/surrogate_correlation_results.pkl'):
    """
    Load pre-computed correlation screening results.
    """
    
    input_path = Path(input_file)
    
    if not input_path.exists():
        raise FileNotFoundError(f"Results file not found: {input_path}")
    
    with open(input_path, 'rb') as f:
        results = pickle.load(f)
    
    print(f"Loaded correlation results from: {input_path}")
    print(f"   Targets: {list(results.keys())}")
    
    return results


def display_screening_results(results):
    """
    Display correlation screening results in a formatted way.
    """
    
    print("\nCORRELATION SCREENING RESULTS\n")
    
    for target, df in results.items():
        print(f"{target}:")
        if len(df) > 0:
            print(f"  Top 5 correlates:")
            for idx, row in df.head(5).iterrows():
                print(f"    {row['Column']}: r = {row['Correlation']:.3f}, p = {row['P-value']:.2e}")
        else:
            print("  No correlations found")
        print()
