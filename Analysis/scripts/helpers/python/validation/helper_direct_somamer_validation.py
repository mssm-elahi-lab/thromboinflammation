# DIRECT SOMAMER VALIDATION
# Test if direct SOMAmers match their ELISA targets

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import math
from pathlib import Path
from general.helper_regression import (
    create_comparisons,
    run_multiple_regressions,
    plot_multiple_regressions
)
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES, grid_figsize

# Apply standardized manuscript styling
apply_manuscript_style()

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]


def test_direct_somamers(
    ucsf_combined,
    save=True,
    output_dir=None
):
    """
    Test if direct SOMAmers accurately measure their ELISA targets.
    
    This is Step 1: Evaluate whether direct measurements are sufficient
    before searching for surrogates.
    
    This is a TECHNICAL VALIDATION comparing two platforms (ELISA vs SOMAmer),
    so we use UNADJUSTED regressions to show raw platform concordance.
    """
    
    # Define direct comparisons
    x_vars = [
        'Mean Fibrinogen (ng/mL)',
        'Mean GAP43 (pg/mL)',
        'Mean NG36 (pg/mL)',
        'Mean pTau (pg/mL)',
        'Mean SNAP25 Total (pg/mL)'
    ]
    
    y_vars = [
        'Fibrinogen (RFU)',
        'GAP43 (RFU)',
        'NG36 (RFU)',
        'MAPT (RFU)',
        'SNAP25 (RFU)'
    ]
    
    # Create figure
    total_plots = len(y_vars)
    cols = 3
    rows = math.ceil(total_plots / cols)
    fig, axes = plt.subplots(rows, cols, figsize=grid_figsize(rows, cols))
    axes = axes.flatten()
    
    # Create comparisons (NO adjustment - this is technical validation)
    comparisons = create_comparisons(
        x_vars=x_vars,
        y_vars=y_vars,
        axes=axes[:total_plots],
        adjustment_vars=[],  # No adjustment for technical validation
        one_to_one=True
    )
    
    # Run regressions
    results, summary_table = run_multiple_regressions(ucsf_combined, comparisons)
    
    # Plot (unadjusted - raw platform concordance)
    fig = plot_multiple_regressions(
        df=ucsf_combined,
        results_list=results,
        comparison_specs=comparisons,
        plot_adjusted=False,  # Show raw relationship, not adjusted
        scatter=True
    )
    
    # Add panel labels
    panel_labels = [chr(65 + i) for i in range(total_plots)]
    for idx, ax in enumerate(axes[:total_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], va='top', ha='right')
        ax.set_title(
            f'{x_vars[idx]} × {y_vars[idx]}\n(Direct SOMAmer Validation - UCSF Discovery)', 
            fontsize=FONT_SIZES['title']
        )
    
    # Hide unused subplots
    for i in range(total_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Assess quality based on unadjusted R² values
    # Since regressions are adjusted for age/sex, calculate raw R² separately
    quality_assessment = {
        'excellent': [],
        'good': [],
        'moderate': [],
        'poor': []
    }
    
    from scipy import stats
    
    for idx, result in enumerate(results):
        somamer = y_vars[idx]
        target = x_vars[idx]
        
        # Calculate unadjusted R² (raw correlation)
        valid_data = ucsf_combined[[target, somamer]].dropna()
        if len(valid_data) >= 10:
            # Log transform for better linearity
            x_log = np.log1p(valid_data[target])
            y_log = np.log1p(valid_data[somamer])
            r, _ = stats.pearsonr(x_log, y_log)
            r2 = r ** 2
        else:
            r2 = 0.0
        
        if r2 >= 0.60:
            quality_assessment['excellent'].append({
                'somamer': somamer,
                'target': target,
                'r2': r2,
                'panel': panel_labels[idx]
            })
        elif r2 >= 0.40:
            quality_assessment['good'].append({
                'somamer': somamer,
                'target': target,
                'r2': r2,
                'panel': panel_labels[idx]
            })
        elif r2 >= 0.20:
            quality_assessment['moderate'].append({
                'somamer': somamer,
                'target': target,
                'r2': r2,
                'panel': panel_labels[idx]
            })
        else:
            quality_assessment['poor'].append({
                'somamer': somamer,
                'target': target,
                'r2': r2,
                'panel': panel_labels[idx]
            })
    
    # Print assessment (simplified)
    print("\nDIRECT SOMAMER VALIDATION RESULTS\n")
    
    for quality_level in ['excellent', 'good', 'moderate', 'poor']:
        items = quality_assessment[quality_level]
        if items:
            print(f"{quality_level.upper()}:")
            for item in items:
                print(f"  Panel {item['panel']}: {item['somamer']} → {item['target']} (R² = {item['r2']:.3f})")
            print()
    
    # Save if requested
    if save:
        if output_dir is None:
            # Save figures to Figures/Supplementary, CSV to Tables/Supplementary
            fig_output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
            table_output_path = _repo_root / 'Results' / 'Tables' / 'Supplementary'
        else:
            fig_output_path = Path(output_dir)
            table_output_path = Path(output_dir)
        
        fig_output_path.mkdir(parents=True, exist_ok=True)
        table_output_path.mkdir(parents=True, exist_ok=True)
        
        svg_path = fig_output_path / "Direct_SOMAmer_Validation.svg"
        png_path = fig_output_path / "Direct_SOMAmer_Validation.png"
        csv_path = table_output_path / "Direct_SOMAmer_Validation_Results.csv"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        summary_table.to_csv(csv_path, index=False)
        
        print(f"\nSaved: {svg_path}")
        print(f"Saved: {png_path}")
        print(f"Saved: {csv_path}")
    
    plt.show()
    
    return results, summary_table, fig, quality_assessment


def run_comprehensive_validation(
    ucsf_combined,
    save=True,
    output_dir=None,
    figure_number=None,
    table_number=None
):
    """
    Run comprehensive UCSF validation including direct and surrogate markers.
    
    This is Step 3: Show complete validation figure with all comparisons.
    
    Uses MIXED adjustment strategy:
    - Technical validations (ELISA vs SOMAmer): NO adjustment
    - Fibrinogen associations: Adjusted for Age and Female
    """
    
    # Define comprehensive comparisons with mixed adjustment
    x_vars_ucsf = [
        'Mean Fibrinogen (ng/mL)',    # A: Direct validation (no adjustment)
        'Mean GAP43 (pg/mL)',         # B: Direct validation (no adjustment)
        'Mean NG36 (pg/mL)',          # C: Direct validation (no adjustment)
        'Mean pTau (pg/mL)',          # D: pTau direct (no adjustment)
        'Mean pTau (pg/mL)',          # E: pTau surrogate (no adjustment)
        'Mean Fibrinogen (ng/mL)',    # F: Fibrinogen association (ADJUST)
        'Mean SNAP25 Total (pg/mL)',  # G: SNAP25 direct (no adjustment)
        'Mean SNAP25 Total (pg/mL)',  # H: SNAP25 surrogate (no adjustment)
        'Mean Fibrinogen (ng/mL)',    # I: Fibrinogen association (ADJUST)
        'Mean Fibrinogen (ng/mL)',    # J: Fibrinogen association (ADJUST)
        'Mean Fibrinogen (ng/mL)',    # K: Fibrinogen association (ADJUST)
        'Mean Fibrinogen (ng/mL)'     # L: Fibrinogen association (ADJUST)
    ]
    
    y_vars_ucsf = [
        'Fibrinogen (RFU)',           # A
        'GAP43 (RFU)',                # B
        'NG36 (RFU)',                 # C
        'MAPT (RFU)',                 # D (poor)
        'STMN1 (RFU)',                # E (good)
        'STMN1 (RFU)',                # F
        'SNAP25 (RFU)',               # G (poor)
        'SHANK3 (RFU)',               # H (good)
        'SHANK3 (RFU)',               # I
        'GAP43 (RFU)',                # J
        'NG36 (RFU)',                 # K
        'NDG-S'     # L
    ]
    
    # Define which comparisons need adjustment
    # Technical validations (A-E, G-H): NO adjustment
    # Fibrinogen associations (F, I-L): Adjust for Age, Female
    adjustment_vars_list = [
        [],                    # A: Technical validation
        [],                    # B: Technical validation
        [],                    # C: Technical validation
        [],                    # D: Technical validation
        [],                    # E: Technical validation
        ['Age', 'Female'],     # F: Fibrinogen association
        [],                    # G: Technical validation
        [],                    # H: Technical validation
        ['Age', 'Female'],     # I: Fibrinogen association
        ['Age', 'Female'],     # J: Fibrinogen association
        ['Age', 'Female'],     # K: Fibrinogen association
        ['Age', 'Female']      # L: Fibrinogen association
    ]
    
    # Create figure
    total_plots = len(y_vars_ucsf)
    cols = 3
    rows = math.ceil(total_plots / cols)
    fig, axes = plt.subplots(rows, cols, figsize=grid_figsize(rows, cols))
    axes = axes.flatten()
    
    # Create comparisons with individual adjustment specifications
    comparisons_ucsf = []
    for idx in range(total_plots):
        comparisons_ucsf.append({
            'x_var': x_vars_ucsf[idx],
            'y_var': y_vars_ucsf[idx],
            'ax': axes[idx],
            'adjustment_vars': adjustment_vars_list[idx]
        })
    
    # Run regressions
    results_ucsf, ucsf_typical_surrogate_table = run_multiple_regressions(
        ucsf_combined, 
        comparisons_ucsf
    )
    
    # Plot (mixed: unadjusted for technical, adjusted for fibrinogen)
    # Technical validations show raw relationships
    # Fibrinogen associations show adjusted relationships
    fig = plot_multiple_regressions(
        df=ucsf_combined,
        results_list=results_ucsf,
        comparison_specs=comparisons_ucsf,
        plot_adjusted=True,  # Will show adjusted for panels with adjustment_vars
        scatter=True
    )
    
    # Add panel labels
    analysis = 'Discovery'
    center = 'UCSF'
    panel_labels_ucsf = [chr(65 + i) for i in range(total_plots)]
    
    for idx, ax in enumerate(axes[:total_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels_ucsf[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], va='top', ha='right')
        ax.set_title(
            f'{comparisons_ucsf[idx]["x_var"]} × {comparisons_ucsf[idx]["y_var"]}\n(Typical Aging {analysis} - {center})', 
            fontsize=FONT_SIZES['title']
        )
    
    # Hide unused subplots
    for i in range(total_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Save if requested
    if save:
        if output_dir is None:
            # Save both figures and tables to Supplementary
            fig_output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
            table_output_path = _repo_root / 'Results' / 'Tables' / 'Supplementary'
        else:
            fig_output_path = Path(output_dir)
            table_output_path = Path(output_dir)
        
        fig_output_path.mkdir(parents=True, exist_ok=True)
        table_output_path.mkdir(parents=True, exist_ok=True)
        
        # Generate filenames with optional numbering
        if figure_number:
            fig_prefix = f"Extended Data Figure {figure_number}"
        else:
            fig_prefix = "Extended Data Figure"
        
        if table_number:
            table_prefix = f"Supplementary Table {table_number}"
        else:
            table_prefix = "Supplementary Table"
        
        svg_path = fig_output_path / f"{fig_prefix} - A-L - Quanterix_vs_SOMAmer.svg"
        png_path = fig_output_path / f"{fig_prefix} - A-L - Quanterix_vs_SOMAmer.png"
        csv_path = table_output_path / f"{table_prefix} - UCSF_Validation_Results.csv"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        ucsf_typical_surrogate_table.to_csv(csv_path, index=False)
        
        print(f"\nSaved: {svg_path}")
        print(f"Saved: {png_path}")
        print(f"Saved: {csv_path}")
    
    plt.show()
    
    ucsf_typical_surrogate_table['Center'] = 'UCSF'
    
    # Print R² for all key markers
    print("\n" + "="*60)
    print("TECHNICAL VALIDATION RESULTS (ELISA vs SOMAmer)")
    print("="*60)
    
    # Find Fibrinogen result (Panel A)
    fibrinogen_result = [r for r in results_ucsf if r.y_column == 'Fibrinogen (RFU)' and 'Fibrinogen' in r.x_column]
    if fibrinogen_result:
        r2 = fibrinogen_result[0].r_squared
        print(f"\nFibrinogen (Direct SOMAmer):")
        print(f"  R² = {r2:.3f}")
        print(f"  Interpretation: Fibrinogen SOMAmer explains {r2*100:.1f}% of variance in Fibrinogen ELISA")
    
    # Find GAP43 result (Panel B)
    gap43_result = [r for r in results_ucsf if r.y_column == 'GAP43 (RFU)' and 'GAP43' in r.x_column]
    if gap43_result:
        r2 = gap43_result[0].r_squared
        print(f"\nGAP43 (Direct SOMAmer):")
        print(f"  R² = {r2:.3f}")
        print(f"  Interpretation: GAP43 SOMAmer explains {r2*100:.1f}% of variance in GAP43 ELISA")
    
    # Find NG36 result (Panel C)
    ng36_result = [r for r in results_ucsf if r.y_column == 'NG36 (RFU)' and 'NG36' in r.x_column]
    if ng36_result:
        r2 = ng36_result[0].r_squared
        print(f"\nNG36/NRGN (Direct SOMAmer):")
        print(f"  R² = {r2:.3f}")
        print(f"  Interpretation: NG36 SOMAmer explains {r2*100:.1f}% of variance in NG36 ELISA")
    
    # Find STMN1 → pTau result (Panel E)
    stmn1_result = [r for r in results_ucsf if r.y_column == 'STMN1 (RFU)' and 'pTau' in r.x_column]
    if stmn1_result:
        r2 = stmn1_result[0].r_squared
        print(f"\nSTMN1 (SOMAmer surrogate for pTau):")
        print(f"  R² = {r2:.3f}")
        print(f"  Interpretation: STMN1 explains {r2*100:.1f}% of variance in pTau ELISA")
    
    # Find SHANK3 → SNAP25 result (Panel H)
    shank3_result = [r for r in results_ucsf if r.y_column == 'SHANK3 (RFU)' and 'SNAP25' in r.x_column]
    if shank3_result:
        r2 = shank3_result[0].r_squared
        print(f"\nSHANK3 (SOMAmer surrogate for SNAP25):")
        print(f"  R² = {r2:.3f}")
        print(f"  Interpretation: SHANK3 explains {r2*100:.1f}% of variance in SNAP25 ELISA")
    
    print("\n" + "="*60 + "\n")
    
    return results_ucsf, ucsf_typical_surrogate_table, fig


def generate_cross_platform_concordance_table(
    ucsf_combined,
    screening_results=None,
    save=True,
    output_dir=None,
    table_number='11',
    n_top_alternatives=5
):
    """
    Generate Supplementary Table 11: Cross-platform concordance between SOMAscan 
    aptamers and targeted immunoassay measurements.
    
    This table documents:
    1. Direct SOMAmers for each immunoassay target
    2. Top N alternative SOMAmers from screening results for each target
    """
    from scipy import stats
    import numpy as np
    import pickle
    
    # Load screening results if not provided
    if screening_results is None:
        screening_path = _repo_root / 'Results' / 'fibrinogen' / 'data' / 'surrogate_correlation_results.pkl'
        if screening_path.exists():
            with open(screening_path, 'rb') as f:
                screening_results = pickle.load(f)
            print(f"Loaded screening results from: {screening_path}")
        else:
            print(f"Screening results not found at {screening_path}")
            print("   Run screen_somamer_correlations() first or provide screening_results parameter")
            screening_results = {}
    
    # Define direct SOMAmers and their corresponding immunoassay targets
    direct_somamers = {
        'Mean Fibrinogen (ng/mL)': {
            'somamer_name': 'Fibrinogen',
            'seq_id': '4907-56',
            'somamer_col': 'Fibrinogen (RFU)',
            'immunoassay_name': 'Fibrinogen ELISA',
            'used_in_ndgs': False,
            'notes': 'Primary thromboinflammation marker'
        },
        'Mean GAP43 (pg/mL)': {
            'somamer_name': 'GAP43',
            'seq_id': '15325-14',
            'somamer_col': 'GAP43 (RFU)',
            'immunoassay_name': 'GAP43 Immunoassay',
            'used_in_ndgs': True,
            'notes': 'Neuronal growth and injury marker'
        },
        'Mean NG36 (pg/mL)': {
            'somamer_name': 'NG36/NRGN',
            'seq_id': '18303-39',
            'somamer_col': 'NG36 (RFU)',
            'immunoassay_name': 'Neurogranin Immunoassay',
            'used_in_ndgs': True,
            'notes': 'Synaptic plasticity marker'
        },
        'Mean pTau (pg/mL)': {
            'somamer_name': 'MAPT',
            'seq_id': '5854-60',
            'somamer_col': 'MAPT (RFU)',
            'immunoassay_name': 'pTau181 Immunoassay',
            'used_in_ndgs': False,
            'notes': 'Direct SOMAmer for pTau'
        },
        'Mean SNAP25 Total (pg/mL)': {
            'somamer_name': 'SNAP25',
            'seq_id': '13105-7',
            'somamer_col': 'SNAP25 (RFU)',
            'immunoassay_name': 'SNAP25 Immunoassay',
            'used_in_ndgs': False,
            'notes': 'Direct SOMAmer for SNAP25'
        }
    }
    
    # Mapping from renamed columns back to SeqIDs for screening results
    renamed_to_seqid = {
        'Fibrinogen (RFU)': '4907-56',
        'GAP43 (RFU)': '15325-14',
        'NG36 (RFU)': '18303-39',
        'STMN1 (RFU)': '17367-5',
        'SHANK3 (RFU)': '13242-134',
        'MAPT (RFU)': '5854-60',
        'SNAP25 (RFU)': '13105-7'
    }
    
    # Mapping from SeqIDs to protein names
    seqid_to_name = {
        '4907-56': 'Fibrinogen',
        '15325-14': 'GAP43',
        '18303-39': 'NG36/NRGN',
        '17367-5': 'STMN1',
        '13242-134': 'SHANK3',
        '5854-60': 'MAPT',
        '13105-7': 'SNAP25'
    }
    
    results = []
    
    # Process each immunoassay target
    for target_col, direct_info in direct_somamers.items():
        immunoassay_name = direct_info['immunoassay_name']
        
        # Check if target column exists
        if target_col not in ucsf_combined.columns:
            print(f"Warning: {target_col} not found in data")
            continue
        
        # 1. Add direct SOMAmer result
        somamer_col = direct_info['somamer_col']
        if somamer_col in ucsf_combined.columns:
            valid_data = ucsf_combined[[somamer_col, target_col]].dropna()
            n = len(valid_data)
            
            if n >= 10:
                x_log = np.log1p(valid_data[target_col])
                y_log = np.log1p(valid_data[somamer_col])
                r, p_value = stats.pearsonr(x_log, y_log)
                r_squared = r ** 2
                
                z = np.arctanh(r)
                se = 1 / np.sqrt(n - 3)
                z_lower = z - 1.96 * se
                z_upper = z + 1.96 * se
                r_lower = np.tanh(z_lower)
                r_upper = np.tanh(z_upper)
            else:
                r, r_squared, p_value = np.nan, np.nan, np.nan
                r_lower, r_upper = np.nan, np.nan
            
            # Determine if direct SOMAmer is good or failed
            is_good = r_squared >= 0.40 if not np.isnan(r_squared) else False
            marker_type = 'Direct' if is_good else 'Direct (Failed)'
            
            results.append({
                'Immunoassay_Target': immunoassay_name,
                'SOMAmer': direct_info['somamer_name'],
                'SeqID': direct_info['seq_id'],
                'Marker_Type': marker_type,
                'Rank': 'Direct',
                'N': n,
                'Pearson_r': r,
                'R_squared': r_squared,
                'R_squared_pct': f"{r_squared * 100:.1f}%" if not np.isnan(r_squared) else 'NA',
                'r_95CI_lower': r_lower,
                'r_95CI_upper': r_upper,
                'P_value': p_value,
                'Used_in_NDG-S': 'Yes' if direct_info['used_in_ndgs'] else 'No',
                'Notes': direct_info['notes']
            })
        
        # 2. Add top N alternatives from screening results
        if target_col in screening_results:
            screening_df = screening_results[target_col]
            
            # Get top N alternatives
            top_alternatives = screening_df.head(n_top_alternatives)
            
            for rank, (_, row) in enumerate(top_alternatives.iterrows(), 1):
                alt_col = row['Column']
                
                # Get SeqID (either from renamed mapping or use column name directly)
                if alt_col in renamed_to_seqid:
                    seq_id = renamed_to_seqid[alt_col]
                    somamer_name = seqid_to_name.get(seq_id, alt_col.replace(' (RFU)', ''))
                else:
                    seq_id = alt_col
                    somamer_name = alt_col
                
                # Check if this is the direct SOMAmer (already added above)
                if seq_id == direct_info['seq_id']:
                    marker_type = 'Direct' if results[-1]['Marker_Type'] == 'Direct' else 'Direct (Failed)'
                    # Update the rank for the direct one if it's in top N
                    for res in results:
                        if res['SeqID'] == seq_id and res['Immunoassay_Target'] == immunoassay_name:
                            res['Rank'] = f"#{rank} (Direct)"
                    continue
                
                # Calculate correlation stats for this alternative
                if alt_col in ucsf_combined.columns:
                    valid_data = ucsf_combined[[alt_col, target_col]].dropna()
                    n = len(valid_data)
                    
                    if n >= 10:
                        x_log = np.log1p(valid_data[target_col])
                        y_log = np.log1p(valid_data[alt_col])
                        r, p_value = stats.pearsonr(x_log, y_log)
                        r_squared = r ** 2
                        
                        z = np.arctanh(r)
                        se = 1 / np.sqrt(n - 3)
                        z_lower = z - 1.96 * se
                        z_upper = z + 1.96 * se
                        r_lower = np.tanh(z_lower)
                        r_upper = np.tanh(z_upper)
                    else:
                        r, r_squared, p_value = np.nan, np.nan, np.nan
                        r_lower, r_upper = np.nan, np.nan
                    
                    # Determine notes based on target
                    if target_col == 'Mean pTau (pg/mL)' and somamer_name == 'STMN1':
                        notes = 'Surrogate for pTau; microtubule-associated phosphoprotein'
                        used_in_ndgs = True
                    elif target_col == 'Mean SNAP25 Total (pg/mL)' and somamer_name == 'SHANK3':
                        notes = 'Surrogate for SNAP25; synaptic scaffolding protein'
                        used_in_ndgs = True
                    else:
                        notes = f'Alternative #{rank} from screening'
                        used_in_ndgs = False
                    
                    results.append({
                        'Immunoassay_Target': immunoassay_name,
                        'SOMAmer': somamer_name,
                        'SeqID': seq_id,
                        'Marker_Type': 'Alternative',
                        'Rank': f"#{rank}",
                        'N': n,
                        'Pearson_r': r,
                        'R_squared': r_squared,
                        'R_squared_pct': f"{r_squared * 100:.1f}%" if not np.isnan(r_squared) else 'NA',
                        'r_95CI_lower': r_lower,
                        'r_95CI_upper': r_upper,
                        'P_value': p_value,
                        'Used_in_NDG-S': 'Yes' if used_in_ndgs else 'No',
                        'Notes': notes
                    })
    
    concordance_table = pd.DataFrame(results)
    
    # Sort by target, then by R² descending within each target
    target_order = {
        'Fibrinogen ELISA': 0,
        'GAP43 Immunoassay': 1,
        'Neurogranin Immunoassay': 2,
        'pTau181 Immunoassay': 3,
        'SNAP25 Immunoassay': 4
    }
    concordance_table['_target_sort'] = concordance_table['Immunoassay_Target'].map(target_order)
    concordance_table = concordance_table.sort_values(
        ['_target_sort', 'R_squared'], 
        ascending=[True, False]
    )
    concordance_table = concordance_table.drop('_target_sort', axis=1)
    concordance_table = concordance_table.reset_index(drop=True)
    
    # Print summary
    print("\n" + "="*80)
    print("CROSS-PLATFORM CONCORDANCE: SOMAscan vs Immunoassay (UCSF Discovery Cohort)")
    print("="*80)
    
    for target in target_order.keys():
        target_data = concordance_table[concordance_table['Immunoassay_Target'] == target]
        if len(target_data) == 0:
            continue
            
        print(f"\n{target}:")
        
        # Show direct first
        direct = target_data[target_data['Marker_Type'].isin(['Direct', 'Direct (Failed)'])]
        for _, row in direct.iterrows():
            status = "" if row['Marker_Type'] == 'Direct' else ""
            print(f"  {status} DIRECT: {row['SOMAmer']} [SeqID: {row['SeqID']}]")
            print(f"      R² = {row['R_squared_pct']}, N = {row['N']}")
        
        # Show alternatives
        alternatives = target_data[target_data['Marker_Type'] == 'Alternative']
        if len(alternatives) > 0:
            print(f"  Top {len(alternatives)} Alternatives:")
            for _, row in alternatives.iterrows():
                used = "★" if row['Used_in_NDG-S'] == 'Yes' else " "
                print(f"    {used} {row['Rank']}: {row['SOMAmer']} [SeqID: {row['SeqID']}] - R² = {row['R_squared_pct']}")
    
    print("\n" + "="*80)
    print("★ = Used in NDG-S calculation")
    print("="*80)
    
    # Save if requested
    if save:
        if output_dir is None:
            table_output_path = _repo_root / 'Results' / 'Tables' / 'Supplementary'
        else:
            table_output_path = Path(output_dir)
        
        table_output_path.mkdir(parents=True, exist_ok=True)
        
        # Use proper naming convention
        xlsx_path = table_output_path / f"Supplementary Table {table_number} - Cross-Platform Concordance.xlsx"
        csv_path = table_output_path / f"Supplementary Table {table_number} - Cross-Platform Concordance.csv"
        
        # Save as Excel with formatting
        concordance_table.to_excel(xlsx_path, index=False, sheet_name='Cross-Platform Concordance')
        concordance_table.to_csv(csv_path, index=False)
        
        print(f"\nSaved: {xlsx_path}")
        print(f"Saved: {csv_path}")
    
    return concordance_table
