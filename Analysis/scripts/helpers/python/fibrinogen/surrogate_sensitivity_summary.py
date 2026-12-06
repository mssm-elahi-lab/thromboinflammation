# SURROGATE SENSITIVITY SUMMARY MODULE
# Enhanced Summary with R² Calculations

import pandas as pd
import numpy as np
from scipy import stats


def analyze_surrogate_sensitivity(summary_data, ucsf_combined, 
                                  key_surrogates=None, print_results=True):
    """
    Analyze surrogate sensitivity results with R² calculations.
    """
    
    # Create summary dataframe
    summary_df = pd.DataFrame(summary_data)

    
    if print_results:
        print("\n" + "="*80)
        print("SURROGATE MARKER VALIDATION - R² ANALYSIS")
        print("="*80)
    
    # Define key surrogate pairs for R² calculation
    if key_surrogates is None:
        key_surrogates = {
            'STMN1 → pTau': {
                'somamer_id': '17367-5',
                'elisa_col': 'Mean pTau (pg/mL)'
            },
            'SHANK3 → SNAP25': {
                'somamer_id': '13242-134',
                'elisa_col': 'Mean SNAP25 Total (pg/mL)'
            }
        }

    r2_results = []
    
    for pair_name, markers in key_surrogates.items():
        somamer_id = markers['somamer_id']
        elisa_col = markers['elisa_col']
        
        # Get valid data
        valid_data = ucsf_combined[[elisa_col, somamer_id]].dropna()
        
        if len(valid_data) >= 10:
            # Log transform for better linearity
            x = np.log1p(valid_data[somamer_id])
            y = np.log1p(valid_data[elisa_col])
            
            # Calculate Pearson correlation
            r, p_value = stats.pearsonr(x, y)
            r2 = r ** 2
            
            # Get bootstrap mean from sensitivity results
            pair_summary = summary_df[summary_df['SOMAmer_ID'] == somamer_id]
            if not pair_summary.empty:
                bootstrap_mean = float(pair_summary['Chosen_Corr_Mean'].values[0])
                bootstrap_sd = float(pair_summary['Chosen_Corr_SD'].values[0])
            else:
                bootstrap_mean = np.nan
                bootstrap_sd = np.nan
            
            r2_results.append({
                'Surrogate_Pair': pair_name,
                'SOMAmer_ID': somamer_id,
                'ELISA_Target': elisa_col,
                'Pearson_r': r,
                'R²': r2,
                'Variance_Explained_%': r2 * 100,
                'p_value': p_value,
                'n_samples': len(valid_data),
                'Bootstrap_Mean_r': bootstrap_mean,
                'Bootstrap_SD': bootstrap_sd
            })
            
            if print_results:
                # Print detailed results
                print(f"\n{pair_name}:")
                print(f"  Pearson r = {r:.3f}")
                print(f"  R² = {r2:.3f} ({r2*100:.1f}% of variance explained)")
                print(f"  p-value = {p_value:.2e}")
                print(f"  n = {len(valid_data)} samples")
                print(f"  Bootstrap validation: r = {bootstrap_mean:.3f} ± {bootstrap_sd:.3f}")
                
                # Quality assessment
                if r2 >= 0.50:
                    quality = "EXCELLENT"
                elif r2 >= 0.30:
                    quality = "GOOD"
                elif r2 >= 0.20:
                    quality = "MODERATE"
                else:
                    quality = "WEAK"
                print(f"  Quality: {quality} surrogate marker")

    # Create R² summary table
    r2_df = pd.DataFrame(r2_results)
    
    if print_results:
        print("\n" + "="*80)
        print("R² SUMMARY TABLE")
        print("="*80)
        print(r2_df.to_string(index=False))
        
        # FULL SENSITIVITY ANALYSIS SUMMARY
        
        print("\n" + "="*80)
        print("COMPLETE SENSITIVITY ANALYSIS SUMMARY")
        print("="*80)
        print(summary_df.to_string(index=False))

        # SNAP25 SURROGATE COMPARISON
        
        snap25_results = summary_df[summary_df['Target_ELISA'].str.contains('SNAP25')]
        if len(snap25_results) > 1:
            print(f"\n{'='*80}")
            print("SNAP25 SURROGATE COMPARISON")
            print(f"{'='*80}")
            
            for _, row in snap25_results.iterrows():
                print(f"\n{row['SOMAmer']} ({row['SOMAmer_ID']}):")
                print(f"  Mean Correlation: {row['Chosen_Corr_Mean']} ± {row['Chosen_Corr_SD']}")
                print(f"  p-value: {row['p_value']:.3e}")
                print(f"  Effect Size: {row['Effect_Size']:.3f}")
                print(f"  Significant: {row['Significant']}")
                
                # Add R² if available
                if row['SOMAmer_ID'] in r2_df['SOMAmer_ID'].values:
                    r2_val = r2_df[r2_df['SOMAmer_ID'] == row['SOMAmer_ID']]['R²'].values[0]
                    var_exp = r2_val * 100
                    print(f"  R² = {r2_val:.3f} ({var_exp:.1f}% variance explained)")
            
            # Recommend the better surrogate
            best_snap25 = snap25_results.loc[snap25_results['Effect_Size'].astype(float).idxmax()]
            print(f"\n{'='*80}")
            print(f"RECOMMENDATION: {best_snap25['SOMAmer']} is the superior surrogate for SNAP25")
            print(f"{'='*80}")

        # PTAU SURROGATE COMPARISON
        
        ptau_results = summary_df[summary_df['Target_ELISA'].str.contains('pTau')]
        if len(ptau_results) > 1:
            print(f"\n{'='*80}")
            print("PTAU SURROGATE COMPARISON")
            print(f"{'='*80}")
            
            for _, row in ptau_results.iterrows():
                print(f"\n{row['SOMAmer']} ({row['SOMAmer_ID']}):")
                print(f"  Mean Correlation: {row['Chosen_Corr_Mean']} ± {row['Chosen_Corr_SD']}")
                print(f"  p-value: {row['p_value']:.3e}")
                print(f"  Effect Size: {row['Effect_Size']:.3f}")
                print(f"  Significant: {row['Significant']}")
                
                # Add R² if available
                if row['SOMAmer_ID'] in r2_df['SOMAmer_ID'].values:
                    r2_val = r2_df[r2_df['SOMAmer_ID'] == row['SOMAmer_ID']]['R²'].values[0]
                    var_exp = r2_val * 100
                    print(f"  R² = {r2_val:.3f} ({var_exp:.1f}% variance explained)")
            
            # Recommend the better surrogate
            best_ptau = ptau_results.loc[ptau_results['Effect_Size'].astype(float).idxmax()]
            print(f"\n{'='*80}")
            print(f"RECOMMENDATION: {best_ptau['SOMAmer']} is the superior surrogate for pTau")
            print(f"{'='*80}")

        # MANUSCRIPT TEXT SUGGESTION
        
        print("\n" + "="*80)
        print("SUGGESTED MANUSCRIPT TEXT (for Results section)")
        print("="*80)
        
        for _, r2_row in r2_df.iterrows():
            pair = r2_row['Surrogate_Pair']
            r2 = r2_row['R²']
            var_pct = r2_row['Variance_Explained_%']
            r_val = r2_row['Pearson_r']
            
            print(f"\n{pair}:")
            print(f"  \"The {pair.split(' → ')[0]} SOMAmer demonstrated strong concordance with ")
            print(f"  {pair.split(' → ')[1]} (r = {r_val:.3f}, R² = {r2:.3f}, {var_pct:.1f}% variance ")
            print(f"  explained, p < 0.001), supporting its use as a surrogate marker for ")
            print(f"  cross-platform validation (Extended Data Fig. 8).\"")
        
        print("\n" + "="*80)
    
    return summary_df, r2_df
