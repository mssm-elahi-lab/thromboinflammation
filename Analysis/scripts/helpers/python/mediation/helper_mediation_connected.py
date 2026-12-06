import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.lines import Line2D
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style

def PlotMultiCohortConnected(
    df_dict,
    validation_results_dict,
    save_path,
    seqid_to_target=None,
    proteins_per_column: int = 80,
    figsize=(20, 80),
    row_height: float = 1.0,
    show_legend: bool = True,
    single_column: bool = False,
    lw=4.5,
    ms=20
):
    """
    Create a connected validation plot with all cohorts on single horizontal line per protein.
    Connecting lines show validation status (orange=validated, gray=invalidated).
    """
    
    # Apply standardized manuscript styling
    apply_manuscript_style()
    plt.rcParams.update({"lines.linewidth": lw, "lines.markersize": ms})

    # Get protein dictionary
    if seqid_to_target is None:
        try:
            from helper_mediation_validation import LoadDictionary
            seqid_to_target = LoadDictionary()
        except:
            seqid_to_target = {}

    # Get cohort names and identify discovery cohort
    cohort_names = list(df_dict.keys())
    discovery_cohort = cohort_names[0]
    validation_cohorts = cohort_names[1:]
    n_cohorts = len(cohort_names)
    
    # Get proteins sorted by discovery magnitude
    discovery_df = df_dict[discovery_cohort]
    proteins = discovery_df["Indirect_Effect"].abs().sort_values(ascending=True).index.tolist()
    total = len(proteins)

    # Layout
    if single_column:
        n_cols = 1
        proteins = proteins[:proteins_per_column]
    else:
        n_cols = math.ceil(total / proteins_per_column)

    fw, fh = figsize
    fig, axes = plt.subplots(1, n_cols, figsize=(fw * n_cols, fh), sharey=False)
    if n_cols == 1:
        axes = [axes]

    # Calculate global x-limits
    x_lo, x_hi = [], []
    for cohort_df in df_dict.values():
        for p in proteins:
            if p in cohort_df.index:
                x_lo.append(cohort_df.at[p, "Indirect_Effect"])
                x_hi.append(cohort_df.at[p, "Indirect_Effect"])
    
    xmin, xmax = min(x_lo), max(x_hi)
    pad = (xmax - xmin) * 0.1
    xmin -= pad; xmax += pad

    # Discovery cohort setup (purple color, circle marker)
    discovery_color = "#9f89c1"  # Purple
    
    # Validation colors
    val_colors = {
        "Complete":       "#F98133",  # Orange for validated
        "Partial":        "#808080",  # Gray for invalidated
        "Opposite":       "#808080",  # Gray for invalidated
        "None":           "#cccccc",  # Light gray
        "Discovery_Only": "#cccccc",
        "Validation_Only": "#cccccc"
    }
    
    # Markers for validation cohorts
    validation_cohort_styles = {}
    validation_markers = ['s', '^', 'D']  # Square, triangle, diamond
    
    for i, val_cohort in enumerate(validation_cohorts):
        validation_cohort_styles[val_cohort] = {
            'marker': validation_markers[i % len(validation_markers)]
        }

    # Get validation categories for each validation cohort
    validation_categories = {}
    for val_cohort in validation_cohorts:
        validation_categories[val_cohort] = {}
        comparison_key = f"{discovery_cohort}_vs_{val_cohort}"
        if comparison_key in validation_results_dict:
            val_results = validation_results_dict[comparison_key]
            for _, row in val_results.iterrows():
                protein = row['Protein']
                category = row['Validation_Category']
                validation_categories[val_cohort][protein] = category
    
    # Determine which proteins are invalidated (any cohort not Complete)
    protein_invalidated = {}
    for protein in proteins:
        is_invalidated = False
        for val_cohort in validation_cohorts:
            category = validation_categories[val_cohort].get(protein, "None")
            if category != 'Complete':
                is_invalidated = True
                break
        protein_invalidated[protein] = is_invalidated

    # Draw each column
    for col, ax in enumerate(axes):
        start = col * proteins_per_column
        end = start + proteins_per_column
        chunk = proteins[start:end]
        y_pos = np.arange(len(chunk)) * row_height
        labels = [seqid_to_target.get(p, p) for p in chunk]

        # Zebra stripes
        stripe_alpha = 0.06
        for i in range(len(chunk)):
            if i % 2 == 0:
                ax.axhspan(i*row_height - row_height/2,
                           i*row_height + row_height/2,
                           color="gray", alpha=stripe_alpha, zorder=1)
        
        # Faint divider lines between rows
        for i in range(len(chunk) + 1):
            y_line = i * row_height - row_height / 2
            ax.axhline(y_line, color="gray", linestyle=":", linewidth=0.6, alpha=0.3, zorder=1)
            
        # Zero line
        ax.axvline(0, color="black", linestyle="--", linewidth=lw*0.9, alpha=0.7, zorder=2)
        
        # Subtle vertical grid lines
        x_range = xmax - xmin
        n_grid_lines = 5
        grid_positions = np.linspace(xmin + x_range*0.1, xmax - x_range*0.1, n_grid_lines)
        for grid_x in grid_positions:
            if abs(grid_x) > 0.01:
                ax.axvline(grid_x, color="gray", linestyle=":", linewidth=0.4, alpha=0.25, zorder=1)

        # Store discovery positions for connecting lines
        discovery_positions = {}
        
        # Plot discovery cohort (purple circles) - NO CI
        cohort_df = df_dict[discovery_cohort]
        
        for i, prot in enumerate(chunk):
            y_coord = y_pos[i]  # All on same horizontal line
            
            if prot in cohort_df.index:
                e = cohort_df.at[prot, "Indirect_Effect"]
                discovery_positions[prot] = (e, y_coord)
                
                # Plot point estimate only (no CI)
                # Use higher zorder (5) so Discovery points appear on top of validation points
                ax.plot(e, y_coord, "o", color=discovery_color, markersize=ms*1.3,
                        markeredgecolor="white", markeredgewidth=2.5, zorder=5)

        # Plot validation cohorts with connecting lines
        for val_cohort in validation_cohorts:
            cohort_df = df_dict[val_cohort]
            marker = validation_cohort_styles[val_cohort]['marker']
            
            for i, prot in enumerate(chunk):
                y_coord = y_pos[i]  # All on same horizontal line
                
                if prot in cohort_df.index:
                    e = cohort_df.at[prot, "Indirect_Effect"]
                    
                    # Get validation category for color
                    category = validation_categories[val_cohort].get(prot, "None")
                    color = val_colors.get(category, "#cccccc")
                    
                    # Draw connecting line from discovery to validation
                    if prot in discovery_positions:
                        disc_x, disc_y = discovery_positions[prot]
                        # Connecting line colored by validation status
                        ax.plot([disc_x, e], [disc_y, y_coord], 
                               color=color, linewidth=lw*0.9, alpha=0.65, zorder=2)
                    
                    # Plot point estimate (no CI)
                    ax.plot(e, y_coord, marker, color=color, markersize=ms*1.1,
                            markeredgecolor="white", markeredgewidth=2.5, zorder=4)

        # Cosmetics
        ax.set_yticks(y_pos)
        label_fontsize = max(16, min(22, 26 - n_cohorts - len(chunk)//40))
        
        # Set labels with colors: validated=bold black, invalidated=non-bold red
        colored_labels = []
        for protein in chunk:
            gene_name = seqid_to_target.get(protein, protein)
            colored_labels.append(gene_name)
        
        ax.set_yticklabels(colored_labels, fontsize=label_fontsize)
        
        # Color y-axis labels after setting them
        yticklabels = ax.get_yticklabels()
        for label, protein in zip(yticklabels, chunk):
            if protein_invalidated.get(protein, False):
                # Invalidated: non-bold light red with low opacity
                label.set_color('red')
                label.set_alpha(0.4)  # Light opacity
                label.set_fontweight('normal')
            else:
                # Validated: bold black
                label.set_color('black')
                label.set_fontweight('bold')
        
        ax.set_xlim(xmin, xmax)
        
        # Y-axis limits
        y_padding = row_height * 0.6
        ax.set_ylim(-y_padding, y_pos[-1] + y_padding)
        
        ax.set_xlabel("Indirect Effect", fontsize=30, fontweight='bold')
        
        # Grid styling
        ax.grid(axis="x", linestyle="--", alpha=0.15, linewidth=0.5)

    # Legend
    legend_handles, legend_labels = [], []
    
    # Discovery
    legend_handles.append(Line2D([0], [0], marker="o", color="w",
                                  markerfacecolor=discovery_color, markersize=ms*1.3,
                                  markeredgecolor="white", markeredgewidth=2.5))
    legend_labels.append("Discovery")
    
    # Validation cohorts
    for val_cohort in validation_cohorts:
        marker = validation_cohort_styles[val_cohort]['marker']
        
        # Validated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Complete"],
                                      markerfacecolor=val_colors["Complete"], markersize=ms*1.1,
                                      markeredgecolor="white", markeredgewidth=2.5,
                                      linestyle='-', linewidth=lw*0.9))
        legend_labels.append(f"Validated ({val_cohort})")
        
        # Invalidated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Partial"],
                                      markerfacecolor=val_colors["Partial"], markersize=ms*1.1,
                                      markeredgecolor="white", markeredgewidth=2.5,
                                      linestyle='-', linewidth=lw*0.9))
        legend_labels.append(f"Invalidated ({val_cohort})")

    if show_legend:
        fig.legend(legend_handles, legend_labels, 
                  loc='upper center', bbox_to_anchor=(0.5, 0.98),
                  ncol=min(4, len(legend_handles)), frameon=True, fontsize=18)

    # Save
    # Create output directory if it doesn't exist
    import os
    output_dir = os.path.dirname(save_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches="tight")
    fig.savefig(f'{save_path}.svg', bbox_inches="tight")
    
    return fig
