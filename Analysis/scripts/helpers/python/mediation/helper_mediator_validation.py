# MEDIATOR VALIDATION ANALYSIS
# Functions for validating Mediator PC1 associations with outcomes

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import math
from pathlib import Path
from helper_regression import (
    create_comparisons,
    run_multiple_regressions,
    plot_multiple_regressions
)
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


def run_mediator_validation_analysis(
    df,
    cohort_name,
    y_vars=None,
    adjustment_vars=['Age', 'Female'],
    is_amyloid=False,
    include_white_matter=False,
    save=True,
    output_dir='../../../Results/reproducibility/figures/main_figures'
):
    """
    Run mediator validation analysis for a cohort.
    """
    
    # Default y-variables
    if y_vars is None:
        y_vars = [
            'STMN1 (RFU)',
            'NDG-S'
        ]
    
    # Add white matter tracts if requested and available
    if include_white_matter:
        white_matter_vars = [
            'FA Left Superior Longitudinal Fasciculus',
            'FA Right Superior Longitudinal Fasciculus',
            'FA Left Posterior Corona Radiata',
            'FA Right Posterior Corona Radiata'
        ]
        # Only add if columns exist
        available_wm = [var for var in white_matter_vars if var in df.columns]
        if available_wm:
            y_vars = y_vars + available_wm
            print(f"Added {len(available_wm)} white matter tract variables")
    
    # X-variable is always Mediator PC1
    x_var = 'Mediator PC1'
    
    # Create figure
    n_plots = len(y_vars)
    cols = 3
    rows = math.ceil(n_plots / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(22, rows * 8))
    plt.subplots_adjust(top=0.99, bottom=0.01, hspace=0.4, wspace=0.3)
    
    if n_plots == 1:
        axes = np.array([axes])
    else:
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
    
    # Plot with Mediator color (green)
    analysis = 'Amyloid' if is_amyloid else 'Mediator'
    fig = plot_multiple_regressions(
        df=df,
        results_list=results,
        comparison_specs=comparisons,
        plot_adjusted=True,
        analysis='Mediator',  # Always use Mediator color (green)
        scatter=True  # Always show scatter
    )
    
    # Add panel labels
    panel_labels = [chr(65 + i) for i in range(n_plots)]
    for idx, ax in enumerate(axes[:n_plots]):
        ax.text(-0.05, 1.10, f"{panel_labels[idx]})", 
                transform=ax.transAxes,
                fontsize=24, va='top', ha='right')
        
        cohort_type = 'Amyloid' if is_amyloid else 'Typical'
        ax.set_title(
            f'{x_var} × {y_vars[idx]}\n({cohort_type} Aging - {cohort_name})', 
            fontsize=24
        )
    
    # Hide unused subplots
    for i in range(n_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    # Save if requested
    if save:
        output_path = Path(output_dir)
        output_path.mkdir(parents=True, exist_ok=True)
        
        cohort_type = 'Amyloid' if is_amyloid else 'Typical'
        first_label = panel_labels[0]
        last_label = panel_labels[n_plots - 1]
        
        svg_path = output_path / f"Extended Data 5 - {first_label}-{last_label} - Mediator_PC1_{cohort_type}_{cohort_name}.svg"
        png_path = output_path / f"Extended Data 5 - {first_label}-{last_label} - Mediator_PC1_{cohort_type}_{cohort_name}.png"
        csv_path = output_path / f"Extended Data 5 - Mediator_PC1_{cohort_type}_{cohort_name}_Results.csv"
        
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
    summary_table['Analysis'] = 'Mediator PC1'
    
    return results, summary_table, fig
