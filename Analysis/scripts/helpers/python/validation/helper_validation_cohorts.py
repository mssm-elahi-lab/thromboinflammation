# VALIDATION COHORT ANALYSIS
# Functions for ADNI, WashU, and GNPC validation of fibrinogen associations

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import math
import sys
from pathlib import Path

# Add general helpers to path for helper_regression
_this_dir = Path(__file__).resolve().parent
_helpers_root = _this_dir.parent
sys.path.insert(0, str(_helpers_root / 'general'))

from helper_regression import (
    create_comparisons,
    run_multiple_regressions,
    plot_multiple_regressions,
    plot_regression,
    FDRBatch
)
from font_config import PANEL_SIZE, FONT_SIZES, grid_figsize

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]


def run_validation_cohort_analysis(
    df,
    cohort_name,
    y_vars=None,
    adjustment_vars=['Age', 'Female'],
    is_amyloid=False,
    analysis_type=None,
    save=True,
    output_dir=None,
    # Figure/table output specification
    fig_type='Extended Data',
    fig_number=4,
    fig_panels=None,
    table_type='Supplementary Table',
    table_number=None
):
    """
    Run validation analysis for a single cohort (ADNI, WashU, or GNPC).
    """
    
    # Default y-variables
    if y_vars is None:
        y_vars = [
            'STMN1 (RFU)',
            'SHANK3 (RFU)',
            'GAP43 (RFU)',
            'NG36 (RFU)',
            'NDG-S'
        ]
    
    # X-variable is always Fibrinogen
    x_var = 'Fibrinogen (RFU)'
    
    # Create figure
    n_plots = len(y_vars)
    cols = 2
    rows = math.ceil(n_plots / cols)
    fig, axes = plt.subplots(rows, cols, figsize=grid_figsize(rows, cols))
    plt.subplots_adjust(top=0.99, bottom=0.01, hspace=0.4, wspace=0.3)
    axes = axes.flatten()
    
    # Create comparisons
    comparisons = create_comparisons(
        x_vars=[x_var] * n_plots,
        y_vars=y_vars,
        axes=axes[:n_plots],
        adjustment_vars=adjustment_vars,
        one_to_one=True
    )
    
    # Run regressions
    results, summary_table = run_multiple_regressions(df, comparisons)
    
    # Plot
    analysis = 'Amyloid' if is_amyloid else 'Typical'
    # Determine analysis type for coloring
    # Priority: explicit analysis_type > cohort_name inference > is_amyloid default
    if analysis_type is None:
        if cohort_name == 'UCSF':
            analysis_type = 'Discovery'  # Purple for discovery cohort
        elif is_amyloid:
            analysis_type = 'Amyloid'  # Blue for amyloid-positive
        else:
            analysis_type = 'Validation'  # Orange for validation cohorts
    
    fig = plot_multiple_regressions(
        df=df,
        results_list=results,
        comparison_specs=comparisons,
        plot_adjusted=True,
        analysis=analysis_type,
        scatter=True
    )
    
    # Add panel labels
    panel_labels = [chr(65 + i) for i in range(n_plots)]
    for idx, ax in enumerate(axes[:n_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], fontweight='bold',
                va='top', ha='right')
        ax.set_title(
            f'{x_var} × {y_vars[idx]}\n({analysis} Aging Validation - {cohort_name})', 
            fontsize=FONT_SIZES['title']
        )
    
    # Hide unused subplots
    for i in range(n_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Save if requested
    if save:
        # Determine output directories based on fig_type
        if output_dir is None:
            if fig_type == 'Main':
                fig_output_path = _repo_root / 'Results' / 'Figures' / 'Main'
            else:
                fig_output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
            
            if table_type in ['Table', 'Main']:
                table_output_path = _repo_root / 'Results' / 'Tables' / 'Main'
            else:
                table_output_path = _repo_root / 'Results' / 'Tables' / 'Supplementary'
        else:
            fig_output_path = Path(output_dir)
            table_output_path = Path(output_dir)
        
        fig_output_path.mkdir(parents=True, exist_ok=True)
        table_output_path.mkdir(parents=True, exist_ok=True)
        
        cohort_type = 'Amyloid' if is_amyloid else 'Typical'
        
        # Determine panel labels for filename
        if fig_panels:
            panel_str = fig_panels
        else:
            first_label = panel_labels[0]
            last_label = panel_labels[n_plots - 1]
            panel_str = f"{first_label}-{last_label}"
        
        # Build figure prefix
        fig_prefix = f"{fig_type} {fig_number}" if fig_number else fig_type
        
        # Build table prefix
        tbl_num = table_number if table_number else fig_number
        table_prefix = f"{table_type} {tbl_num}" if tbl_num else table_type
        
        svg_path = fig_output_path / f"{fig_prefix} - {panel_str} - {cohort_type}_Aging_Validation_{cohort_name}.svg"
        png_path = fig_output_path / f"{fig_prefix} - {panel_str} - {cohort_type}_Aging_Validation_{cohort_name}.png"
        csv_path = table_output_path / f"{table_prefix} - {cohort_type}_Aging_Validation_{cohort_name}_Results.csv"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        summary_table.to_csv(csv_path, index=False)
        
        print(f"\nSaved: {svg_path}")
        print(f"Saved: {png_path}")
        print(f"Saved: {csv_path}")
    
    plt.show()
    
    # Add cohort identifier to table
    summary_table['Center'] = cohort_name
    summary_table['Cohort_Type'] = 'Amyloid' if is_amyloid else 'Typical'
    
    return results, summary_table, fig


def run_single_panel_analysis(
    df,
    cohort_name,
    y_var,
    x_var='Fibrinogen (RFU)',
    adjustment_vars=['Age', 'Female'],
    is_amyloid=False,
    analysis_type=None,
    save=True,
    fig_type='Figure',
    fig_number=3,
    fig_panel='A',
    description=None
):
    """
    Run validation analysis for a single outcome variable and create individual figure panel.
    """
    
    # Create single comparison
    comparisons = create_comparisons(
        x_vars=[x_var],
        y_vars=[y_var],
        adjustment_vars=adjustment_vars,
        one_to_one=True
    )
    
    # Run regression
    results, summary_table = run_multiple_regressions(df, comparisons)
    result = results[0]
    
    # Create single-panel figure
    fig, ax = plt.subplots(figsize=PANEL_SIZE)
    
    # Determine analysis type for coloring
    # Priority: explicit analysis_type > cohort_name inference > is_amyloid default
    if analysis_type is None:
        # Infer from cohort_name if not explicitly provided
        if cohort_name == 'UCSF':
            analysis_type = 'Discovery'  # Purple for discovery cohort
        elif is_amyloid:
            analysis_type = 'Amyloid'  # Blue for amyloid-positive
        else:
            analysis_type = 'Validation'  # Orange for validation cohorts
    
    plot_regression(
        df=df,
        results=result,
        ax=ax,
        plot_adjusted=True,
        analysis=analysis_type,
        scatter=True
    )
    
    # Update title
    cohort_type = 'Amyloid' if is_amyloid else 'Typical Aging'
    ax.set_title(
        f'{x_var} × {y_var}\n({cohort_type} - {cohort_name})',
        fontsize=FONT_SIZES['title']
    )
    
    plt.tight_layout()
    
    # Save if requested
    if save:
        # Determine output directory
        if fig_type == 'Figure':
            fig_output_path = _repo_root / 'Results' / 'Figures' / 'Main'
        else:
            fig_output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
        
        fig_output_path.mkdir(parents=True, exist_ok=True)
        
        # Generate description if not provided
        if description is None:
            # Clean y_var for filename
            y_clean = y_var.replace(' (RFU)', '').replace(' (Centiloids)', '')
            description = f'{y_clean} {cohort_name}'
        
        # Build filename following convention: "Figure X - Panel - Description"
        fig_prefix = f"{fig_type} {fig_number} - {fig_panel} - {description}"
        
        svg_path = fig_output_path / f"{fig_prefix}.svg"
        png_path = fig_output_path / f"{fig_prefix}.png"
        
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        
        print(f"Saved: {svg_path}")
        print(f"Saved: {png_path}")
    
    plt.show()
    
    # Add cohort identifiers to summary table
    summary_table['Center'] = cohort_name
    summary_table['Cohort_Type'] = 'Amyloid' if is_amyloid else 'Typical'
    
    return result, summary_table, fig


def prepare_validation_cohorts(
    datasets_dict,
    somamer_ids=None,
    calculate_mediator_pc1=False
):
    """
    Prepare all validation cohorts by renaming SOMAmers and creating neuro scores.
    """
    
    # Default SOMAmer mapping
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
    
    # Import validated mediator list from centralized source
    sys.path.insert(0, str(_helpers_root / 'mediation'))
    from validated_mediators import VALIDATED_MEDIATOR_SEQIDS
    mediators = VALIDATED_MEDIATOR_SEQIDS
    
    sys.path.insert(0, str(_helpers_root / 'pathways'))
    from pca import Run_PCA
    
    cohorts = {}
    neuro_indices = ['GAP43 (RFU)', 'NG36 (RFU)', 'STMN1 (RFU)', 'SHANK3 (RFU)']
    
    # Process each cohort
    cohort_configs = [
        ('ADNI', 'typical'),
        ('ADNI', 'amyloid'),
        ('WashU', 'typical'),
        ('WashU', 'amyloid')
    ]
    
    for center, cohort_type in cohort_configs:
        # Get data
        if center == 'ADNI':
            if cohort_type == 'typical':
                expr, meta, combined = datasets_dict['adni']['typical'].values()
            else:
                expr, meta, combined = datasets_dict['adni']['amyloid'].values()
        elif center == 'WashU':
            if cohort_type == 'typical':
                expr, meta, combined = datasets_dict['washu']['typical'].values()
            else:
                expr, meta, combined = datasets_dict['washu']['amyloid'].values()
        
        # Rename SOMAmers
        combined = combined.rename(columns=somamer_ids)
        expr = expr.rename(columns=somamer_ids)
        
        # Create NDG-S (SOMAmer-based neurodegeneration score)
        if all(idx in combined.columns for idx in neuro_indices):
            pca_model, pca_df = Run_PCA(
                combined.loc[:, neuro_indices],
                combined,
                hue_col='Female',
                close=True
            )
            combined['NDG-S'] = pca_df['Dim1']
        
        # Create mediator PC1 if requested
        if calculate_mediator_pc1:
            available_mediators = [m for m in mediators if m in combined.columns]
            if len(available_mediators) >= 10:
                pca_model, pca_df = Run_PCA(
                    combined.loc[:, available_mediators],
                    combined,
                    hue_col='Female',
                    close=True
                )
                combined['Mediator PC1'] = pca_df['Dim1']
                print(f"  Created Mediator PC1 from {len(available_mediators)} mediators")
        
        # Add ADNI-specific variables
        if center == 'ADNI':
            # Add Global Cortical Amyloid (Centiloids) if available
            if 'PHC_CENTILOIDS_filled' in combined.columns:
                combined['Global Cortical Amyloid (Centiloids)'] = combined['PHC_CENTILOIDS_filled']
                print(f"  Added Global Cortical Amyloid (Centiloids) for ADNI")
        
        # Store
        key = f"{center}_{cohort_type}"
        cohorts[key] = {
            'combined': combined,
            'expr': expr,
            'meta': meta
        }
        
        print(f"Prepared {center} {cohort_type} cohort (n={len(combined)})")
    
    return cohorts
