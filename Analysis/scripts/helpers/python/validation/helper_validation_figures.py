# VALIDATION COHORT FIGURE GENERATOR
# Adapted from generate_fibrinogen_figure for validation cohorts (ADNI, WashU, GNPC)

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from helper_regression import (
    create_comparisons,
    run_multiple_regressions,
    plot_multiple_regressions
)
from pca import save_summary_table_pdf
from font_config import FONT_SIZES, grid_figsize

# Get the repository root directory
_repo_root = Path(__file__).resolve().parents[5]


def generate_validation_figure(
    y_vars,
    combined_df,
    cohort_name='ADNI',
    x_var='Fibrinogen (RFU)',
    adjustment_vars=['Age', 'Female'],
    figure_number='3',
    figure_type='Figure',
    table_number='4',
    table_type='Supplementary Table',
    cohort_type='Typical',
    save=True,
    output_dir=None,
    scatter=True,
    plot_adjusted=True
):
    """
    Generate validation figure for ADNI, WashU, or GNPC cohorts.
    
    Adapted from generate_fibrinogen_figure to work with validation cohorts
    using SOMAmer surrogates instead of ELISA measurements.
    """
    
    # Create output directory if saving
    if save:
        if output_dir is None:
            output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
        else:
            output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
    
    # Calculate subplot grid
    n_plots = len(y_vars)
    n_cols = 3
    n_rows = int(np.ceil(n_plots / n_cols))
    
    # Create figure
    fig, axes = plt.subplots(n_rows, n_cols, figsize=grid_figsize(n_rows, n_cols))
    plt.subplots_adjust(left=0.05, top=0.95, bottom=0.05, hspace=0.4, wspace=0.3)
    
    # Flatten axes for easier indexing
    if n_plots == 1:
        axes = np.array([axes])
    else:
        axes = axes.flatten()
    
    # Create comparisons (all with same x_var)
    x_vars = [x_var] * len(y_vars)
    comparisons = create_comparisons(
        x_vars=x_vars,
        y_vars=y_vars,
        axes=axes[:n_plots],
        adjustment_vars=adjustment_vars,
        one_to_one=True
    )
    
    # Run regressions
    results, summary_table = run_multiple_regressions(combined_df, comparisons)
    
    # Plot regressions
    fig = plot_multiple_regressions(
        df=combined_df,
        results_list=results,
        comparison_specs=comparisons,
        plot_adjusted=plot_adjusted,
        analysis='Validation',
        scatter=scatter
    )
    
    # Add panel labels (A, B, C, ...)
    panel_labels = [chr(65 + i) for i in range(n_plots)]
    for idx, ax in enumerate(axes[:n_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=FONT_SIZES['panel_label'], fontweight='bold',
                va='top', ha='right')
        ax.set_title(f'{x_var} × {y_vars[idx]}\n({cohort_type} Aging - {cohort_name})', 
                    fontsize=FONT_SIZES['title'])
    
    # Hide unused subplots
    for i in range(n_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Save figure if requested
    if save:
        # Determine panel label range
        first_label = panel_labels[0]
        last_label = panel_labels[n_plots - 1]
        
        # Save SVG
        svg_filename = f"{figure_type} {figure_number} - {first_label}-{last_label} - {cohort_type} Aging Validation ({cohort_name}).svg"
        svg_path = output_path / svg_filename
        plt.savefig(svg_path, dpi=600, bbox_inches='tight')
        print(f"Saved figure: {svg_path}")
        
        # Save PNG
        png_filename = f"{figure_type} {figure_number} - {first_label}-{last_label} - {cohort_type} Aging Validation ({cohort_name}).png"
        png_path = output_path / png_filename
        plt.savefig(png_path, dpi=600, bbox_inches='tight')
        print(f"Saved figure: {png_path}")
    
    plt.show()
    
    # Add cohort identifier to summary table
    summary_table['Cohort'] = cohort_name
    summary_table['Cohort_Type'] = cohort_type
    
    # Save summary table if requested
    if save:
        # Save as CSV
        csv_filename = f"{table_type} {table_number} - {cohort_name} {cohort_type} Validation Results.csv"
        csv_path = output_path / csv_filename
        summary_table.to_csv(csv_path, index=False)
        print(f"Saved table: {csv_path}")
        
        # Save as PDF using helper function
        pdf_filename = f"{table_type} {table_number} - {cohort_name} {cohort_type} Validation Results"
        try:
            save_summary_table_pdf(
                summary_table,
                output_dir=str(output_path),
                filename=pdf_filename,
                table_type=table_type
            )
            print(f"Saved PDF table: {output_path / (pdf_filename + '.pdf')}")
        except Exception as e:
            print(f"Could not save PDF table: {e}")
    
    return results, summary_table


def generate_multi_cohort_validation(
    cohorts_dict,
    y_vars,
    x_var='Fibrinogen (RFU)',
    adjustment_vars=['Age', 'Female'],
    figure_number='3',
    table_number='4',
    save=True,
    output_dir=None,
    **kwargs
):
    """
    Generate validation figures for multiple cohorts and combine summary tables.
    """
    
    all_results = {}
    all_tables = []
    
    for cohort_name, df in cohorts_dict.items():
        print(f"\n{'='*80}")
        print(f"Processing {cohort_name} cohort...")
        print(f"{'='*80}\n")
        
        results, summary_table = generate_validation_figure(
            y_vars=y_vars,
            combined_df=df,
            cohort_name=cohort_name,
            x_var=x_var,
            adjustment_vars=adjustment_vars,
            figure_number=figure_number,
            table_number=table_number,
            save=save,
            output_dir=output_dir,
            **kwargs
        )
        
        all_results[cohort_name] = (results, summary_table)
        all_tables.append(summary_table)
    
    # Combine all summary tables
    combined_table = pd.concat(all_tables, ignore_index=True)
    
    # Save combined table if requested
    if save:
        if output_dir is None:
            output_path = _repo_root / 'Results' / 'Figures' / 'Supplementary'
        else:
            output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        # Save combined CSV
        combined_csv = output_path / f"Supplementary Table {table_number} - All Cohorts Validation Results.csv"
        combined_table.to_csv(combined_csv, index=False)
        print(f"\nSaved combined table: {combined_csv}")
        
        # Save combined PDF
        try:
            save_summary_table_pdf(
                combined_table,
                output_dir=str(output_path),
                filename=f"Supplementary Table {table_number} - All Cohorts Validation Results",
                table_type='Supplementary Table'
            )
            print(f"Saved combined PDF table")
        except Exception as e:
            print(f"Could not save combined PDF table: {e}")
    
    return all_results, combined_table
