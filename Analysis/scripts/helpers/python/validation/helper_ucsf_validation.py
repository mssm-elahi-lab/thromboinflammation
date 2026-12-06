# UCSF VALIDATION ANALYSIS
# Compare SOMAmer vs ELISA measurements in UCSF discovery cohort

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Import helper functions (absolute imports for notebook compatibility)
import sys
from helper_regression import (
    create_comparisons,
    run_multiple_regressions,
    plot_multiple_regressions
)
from font_config import apply_manuscript_style, FONT_SIZES, grid_figsize

# Apply standardized manuscript styling
apply_manuscript_style()

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]


def run_ucsf_somamer_validation(
    ucsf_combined,
    somamer_mapping=None,
    adjustment_vars=['Age', 'Female'],
    figure_number='Extended Data 3',
    save=True,
    output_dir=None,
    scatter=True,
    plot_adjusted=True
):
    """
    Run UCSF validation analysis comparing SOMAmers to ELISA measurements.
    
    This function creates scatter plots showing the relationship between
    SOMAmer measurements and their corresponding ELISA targets in the UCSF
    discovery cohort, demonstrating cross-platform concordance.
    """
    
    # Default SOMAmer to ELISA mapping
    if somamer_mapping is None:
        somamer_mapping = {
            'Fibrinogen (RFU)': 'Mean Fibrinogen (ng/mL)',
            'GAP43 (RFU)': 'Mean GAP43 (pg/mL)',
            'NG36 (RFU)': 'Mean NG36 (pg/mL)',
            'MAPT (RFU)': 'Mean pTau (pg/mL)',
            'STMN1 (RFU)': 'Mean pTau (pg/mL)',
            'SNAP25 (RFU)': 'Mean SNAP25 Total (pg/mL)',
            'SHANK3 (RFU)': 'Mean SNAP25 Total (pg/mL)',
            'NDG-S': 'Mean Fibrinogen (ng/mL)'
        }
    
    # Build x_vars and y_vars lists
    x_vars = []
    y_vars = []
    
    for somamer, elisa in somamer_mapping.items():
        # Check if both columns exist
        if somamer in ucsf_combined.columns and elisa in ucsf_combined.columns:
            y_vars.append(somamer)
            x_vars.append(elisa)
    
    # Calculate subplot grid
    n_plots = len(y_vars)
    n_cols = 3
    n_rows = int(np.ceil(n_plots / n_cols))
    
    # Create figure
    fig, axes = plt.subplots(n_rows, n_cols, figsize=grid_figsize(n_rows, n_cols))
    
    # Flatten axes
    if n_plots == 1:
        axes = np.array([axes])
    else:
        axes = axes.flatten()
    
    # Create comparisons
    comparisons = create_comparisons(
        x_vars=x_vars,
        y_vars=y_vars,
        axes=axes[:n_plots],
        adjustment_vars=adjustment_vars,
        one_to_one=True
    )
    
    # Run regressions
    results, summary_table = run_multiple_regressions(ucsf_combined, comparisons)
    
    # Plot regressions
    fig = plot_multiple_regressions(
        df=ucsf_combined,
        results_list=results,
        comparison_specs=comparisons,
        plot_adjusted=plot_adjusted,
        analysis='Discovery',
        scatter=scatter
    )
    
    # Add panel labels
    panel_labels = [chr(65 + i) for i in range(n_plots)]
    for idx, ax in enumerate(axes[:n_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], va='top', ha='right')
        ax.set_title(f'{x_vars[idx]} × {y_vars[idx]}\n(Typical Aging Discovery - UCSF)', 
                    fontsize=FONT_SIZES['title'])
    
    # Hide unused subplots
    for i in range(n_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Save if requested
    if save:
        if output_dir is None:
            output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
        else:
            output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        # Determine panel range
        first_label = panel_labels[0]
        last_label = panel_labels[n_plots - 1]
        
        # Save figure
        svg_path = output_path / f"{figure_number} - {first_label}-{last_label} - Quanterix_vs_SOMAmer.svg"
        png_path = output_path / f"{figure_number} - {first_label}-{last_label} - Quanterix_vs_SOMAmer.png"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        
        print(f"\nSaved figure: {svg_path}")
        print(f"Saved figure: {png_path}")
        
        # Save summary table
        csv_path = output_path / f"{figure_number} - UCSF_SOMAmer_Validation_Results.csv"
        summary_table.to_csv(csv_path, index=False)
        print(f"Saved table: {csv_path}")
    
    plt.show()
    
    # Add cohort identifier
    summary_table['Center'] = 'UCSF'
    summary_table['Analysis'] = 'Discovery'
    
    return results, summary_table, fig


def prepare_ucsf_for_validation(ucsf_combined, ucsf_expr, 
                                 somamer_ids=None, create_neuro_score=True):
    """
    Prepare UCSF data for validation analysis by renaming SOMAmers.
    """
    
    # Default SOMAmer ID mapping
    if somamer_ids is None:
        somamer_ids = {
            '13242-134': 'SHANK3 (RFU)',
            '13105-7': 'SNAP25 (RFU)',
            '15325-14': 'GAP43 (RFU)',
            '17367-5': 'STMN1 (RFU)',
            '5854-60': 'MAPT (RFU)',
            '18303-39': 'NG36 (RFU)',
            '4907-56': 'Fibrinogen (RFU)'
        }
    
    # Rename columns
    ucsf_combined = ucsf_combined.rename(columns=somamer_ids)
    ucsf_expr = ucsf_expr.rename(columns=somamer_ids)
    
    # Create NDG-S (SOMAmer-based neurodegeneration score) if requested
    if create_neuro_score:
        from pca import Run_PCA
        
        neuro_indices = ['GAP43 (RFU)', 'NG36 (RFU)', 'STMN1 (RFU)', 'SHANK3 (RFU)']
        
        # Check if all indices exist
        if all(idx in ucsf_combined.columns for idx in neuro_indices):
            pca_model, pca_df = Run_PCA(
                ucsf_combined.loc[:, neuro_indices],
                ucsf_combined,
                hue_col='Mean Fibrinogen (ng/mL)',
                close=True
            )
            ucsf_combined['NDG-S'] = pca_df['Dim1']
            print("Created NDG-S via PCA")
        else:
            print("Could not create NDG-S - missing SOMAmer columns")
    
    return ucsf_combined, ucsf_expr


def create_ucsf_validation_comparisons():
    """
    Create standard comparison specifications for UCSF validation.
    """
    
    comparisons = {
        'x_vars': [
            'Mean Fibrinogen (ng/mL)',    # Direct validation
            'Mean GAP43 (pg/mL)',         # Direct validation
            'Mean NG36 (pg/mL)',          # Direct validation
            'Mean pTau (pg/mL)',          # pTau direct
            'Mean pTau (pg/mL)',          # pTau surrogate (STMN1)
            'Mean Fibrinogen (ng/mL)',    # Fibrinogen vs STMN1
            'Mean SNAP25 Total (pg/mL)',  # SNAP25 direct
            'Mean SNAP25 Total (pg/mL)',  # SNAP25 surrogate (SHANK3)
            'Mean Fibrinogen (ng/mL)',    # Fibrinogen vs SHANK3
            'Mean Fibrinogen (ng/mL)',    # Fibrinogen vs GAP43
            'Mean Fibrinogen (ng/mL)',    # Fibrinogen vs NG36
            'Mean Fibrinogen (ng/mL)'     # PCA validation
        ],
        'y_vars': [
            'Fibrinogen (RFU)',           # Direct validation
            'GAP43 (RFU)',                # Direct validation  
            'NG36 (RFU)',                 # Direct validation
            'MAPT (RFU)',                 # pTau direct
            'STMN1 (RFU)',                # pTau surrogate
            'STMN1 (RFU)',                # Fibrinogen vs surrogate
            'SNAP25 (RFU)',               # SNAP25 direct
            'SHANK3 (RFU)',               # SNAP25 surrogate
            'SHANK3 (RFU)',               # Fibrinogen vs surrogate
            'GAP43 (RFU)',                # Validation
            'NG36 (RFU)',                 # Validation
            'NDG-S'     # PCA dimension
        ],
        'descriptions': [
            'Direct fibrinogen validation',
            'Direct GAP43 validation',
            'Direct NG36 validation',
            'Direct pTau measurement (MAPT)',
            'pTau surrogate (STMN1) vs pTau ELISA',
            'Fibrinogen association with pTau surrogate',
            'Direct SNAP25 measurement',
            'SNAP25 surrogate (SHANK3) vs SNAP25 ELISA',
            'Fibrinogen association with SNAP25 surrogate',
            'Fibrinogen vs GAP43 SOMAmer',
            'Fibrinogen vs NG36 SOMAmer',
            'Fibrinogen vs neurodegeneration PCA score'
        ]
    }
    
    return comparisons
