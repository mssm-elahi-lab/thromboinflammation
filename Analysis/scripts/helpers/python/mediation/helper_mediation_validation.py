import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from adjustText import adjust_text
import dataframe_image as dfi
import matplotlib.gridspec as gridspec
import os
import pickle
from matplotlib.lines import Line2D
import math
from itertools import combinations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from safe_pickle_helper import safe_pickle_load
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()
# Colors
color_dict = {
    "Upregulation": {
        "hex": "#d56700",
        "rgb": (213/255, 103/255, 0/255),
        "rgb_255": (213, 103, 0)
    },
    "Downregulation": {
        "hex": "#94c6ce",
        "rgb": (148/255, 198/255, 206/255),
        "rgb_255": (148, 198, 206)
    },
    "Validation": {
        "hex": "#F98133",
        "rgb": (249/255, 129/255, 51/255),
        "rgb_255": (249, 129, 51)
    },
    "Discovery": {
        "hex": "#9f89c1",
        "rgb": (159/255, 137/255, 193/255),
        "rgb_255": (159, 137, 193)
    },
    "Mediator": {
        "hex": "#00c697",
        "rgb": (0/255, 198/255, 151/255),
        "rgb_255": (0, 198, 151)
    },
    "Validation2": {
        "hex": "#FF6B6B",
        "rgb": (255/255, 107/255, 107/255),
        "rgb_255": (255, 107, 107)
    }
}

def LoadDictionary():
    """
    Load the SomaLogic dictionary for protein name conversion.
    """
    try:
        somalogic_dictionary = pd.read_pickle('../../../Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl')
        seqid_to_target = dict(zip(somalogic_dictionary['SeqId'], somalogic_dictionary['EntrezGeneSymbol']))
        return seqid_to_target
    except Exception as e:
        print(f"Error loading protein dictionary: {e}")
        print("Using empty dictionary as fallback")
        return {}

def LoadMediationResults(cohort='ucsf', disease='typical_discovery', technology='elisa', biomarker=None):
    """
    Load mediation results from pickle file
    """
    filepath = f'../../../Results/mediation/data/mediation_results_{cohort}_{disease}_{technology}_dictionary.pkl'
    
    try:
        mediation_results = safe_pickle_load(filepath)
            
        if biomarker is not None:
            # Handle NDG-S / Neurodegeneration Score naming variants
            biomarker_aliases = {
                'NDG-S': ['NDG-S', 'Neurodegeneration Score'],
                'Neurodegeneration Score': ['Neurodegeneration Score', 'NDG-S'],
            }
            keys_to_try = biomarker_aliases.get(biomarker, [biomarker])
            
            for key in keys_to_try:
                if key in mediation_results:
                    return mediation_results[key]
            
            print(f"Biomarker '{biomarker}' not found in results")
            return None
        return mediation_results
    except FileNotFoundError:
        print(f"Results file not found: {filepath}")
        return None
    except Exception as e:
        print(f"Error loading mediation results: {e}")
        return None

def PrepareDataFromCohorts(cohorts_config, biomarker='Neurodegeneration_Composite'):
    """
    Prepare and align data from multiple cohorts based on configuration.
    """
    dataframes = []
    labels = []
    
    # Load data for each cohort
    for config in cohorts_config:
        results = LoadMediationResults(
            cohort=config['cohort'],
            disease=config['disease'],
            technology=config['technology'],
            biomarker=biomarker
        )
        
        if results is not None:
            df = results['full_results'].copy()
            df.name = config['name']  # Set name attribute for reference
            dataframes.append(df)
            labels.append(config['name'])
    
    if len(dataframes) < 2:
        raise ValueError("At least two valid cohorts are required")
    
    # Get common proteins across all dataframes
    common_proteins = set(dataframes[0]['Protein'])
    for df in dataframes[1:]:
        common_proteins &= set(df['Protein'])
    common_proteins = sorted(common_proteins)
    
    # Create indexed dataframes
    df_dict = {}
    
    # Process each dataframe
    for i, (df, label) in enumerate(zip(dataframes, labels)):
        filtered_df = df[df['Protein'].isin(common_proteins)].set_index('Protein')
        
        # Add absolute effect for sorting (only for first dataframe/discovery)
        if i == 0:
            filtered_df['Abs_Indirect_Effect'] = abs(filtered_df['Indirect_Effect'])
            filtered_df = filtered_df.sort_values('Abs_Indirect_Effect', ascending=False)
            sort_order = filtered_df.index.tolist()
        else:
            # Reorder to match first dataframe
            filtered_df = filtered_df.loc[sort_order]
        
        df_dict[label] = filtered_df
    
    # Run validation analysis for all pairs involving discovery cohort
    validation_results_dict = {}
    discovery_label = labels[0]  # Assume first is discovery
    
    for validation_label in labels[1:]:
        validation_results = RunValidation(df_dict[discovery_label], df_dict[validation_label])
        validation_results_dict[f"{discovery_label}_vs_{validation_label}"] = validation_results
    
    # Also run validation between validation cohorts if there are multiple
    validation_labels = labels[1:]
    if len(validation_labels) > 1:
        for val1, val2 in combinations(validation_labels, 2):
            validation_results = RunValidation(df_dict[val1], df_dict[val2])
            validation_results_dict[f"{val1}_vs_{val2}"] = validation_results
        
    return df_dict, common_proteins, validation_results_dict

def RunValidation(discovery_df, validation_df):
    """
    Run validation analysis between two cohorts (unchanged from original)
    """
    # 1) Merge on protein index and suffix columns
    df = (
        discovery_df.rename(columns=lambda c: f"{c}_disc")
        .merge(
            validation_df.rename(columns=lambda c: f"{c}_val"),
            left_index=True, right_index=True, how="inner"
        )
    )

    # 2) Compute "sign" matches
    df["sign_a_match"] = np.sign(df["Path_a_coef_disc"]) == np.sign(df["Path_a_coef_val"])
    df["sign_b_match"] = np.sign(df["Path_b_coef_disc"]) == np.sign(df["Path_b_coef_val"])
    df["path_coef_match"] = df["sign_a_match"] & df["sign_b_match"]
    df["effect_match"] = np.sign(df["Indirect_Effect_disc"]) == np.sign(df["Indirect_Effect_val"])

    # 3) Warn about inconsistencies
    bad = df["path_coef_match"] != df["effect_match"]
    if bad.any():
        for prot in df.index[bad]:
            print(f"Warning: Inconsistency for protein {prot}")

    # 4) CI‐based validation
    #    if discovery effect > 0, require val CI_Lower > 0, else require val CI_Upper < 0
    df["ci_valid"] = np.where(
        df["Indirect_Effect_disc"] > 0,
        df["CI_Lower_val"] > 0,
        df["CI_Upper_val"] < 0
    )
    
    # 5) significance flags
    med_types = ["Complete mediation", "Partial mediation", "No mediation"]
    df["sig_disc"] = df["Mediation_Type_disc"].isin(med_types)
    df["sig_val"]  = df["Mediation_Type_val"].isin(med_types)

    # 6) overall categories via np.select
    conditions = [
        df["sig_disc"] & df["sig_val"] & df["path_coef_match"] & df["ci_valid"],
        df["sig_disc"] & df["sig_val"] & df["path_coef_match"],
        df["sig_disc"] & df["sig_val"] & ~df["path_coef_match"],
        df["sig_disc"] & ~df["sig_val"],
        ~df["sig_disc"] & df["sig_val"],
    ]
    choices = ["Complete", "Partial", "Opposite", "Discovery_Only", "Validation_Only"]
    df["Validation_Category"] = np.select(conditions, choices, default="None")

    # 7) ranking via np.select (in the same order!)
    rank_conds = [
        df["Validation_Category"] == "Complete",
        df["Validation_Category"] == "Partial",
        df["Validation_Category"] == "Opposite",
        df["Validation_Category"] == "Discovery_Only",
        df["Validation_Category"] == "Validation_Only",
    ]
    rank_choices = [1, 2, 3, 4, 5]
    df["Validation_Rank"] = np.select(rank_conds, rank_choices, default=7)

    # 8) assemble final DataFrame (and sort by discovery‐effect magnitude)
    # 1) Build the combined 'out' table with CI columns for both discovery & validation
    out = (
        df.assign(
            Protein=lambda d: d.index,
            Indirect_Effect_Discovery = df["Indirect_Effect_disc"],
            CI_Lower_Discovery      = df["CI_Lower_disc"],
            CI_Upper_Discovery      = df["CI_Upper_disc"],
            Indirect_Effect_Validation = df["Indirect_Effect_val"],
            CI_Lower_Validation        = df["CI_Lower_val"],
            CI_Upper_Validation        = df["CI_Upper_val"],
            Path_a_coef_Discovery   = df["Path_a_coef_disc"],
            Path_b_coef_Discovery   = df["Path_b_coef_disc"],
            Path_a_coef_Validation  = df["Path_a_coef_val"],
            Path_b_coef_Validation  = df["Path_b_coef_val"],
            Discovery_Mediation_Type = df["Mediation_Type_disc"],
            Validation_Mediation_Type= df["Mediation_Type_val"],
            Abs_Indirect_Effect_Discovery = lambda d: d["Indirect_Effect_Discovery"].abs()
        )
        .loc[:, [
            "Protein",
            "sig_disc", "sig_val",
            "sign_a_match", "sign_b_match", "path_coef_match", "effect_match",
            "ci_valid", "Validation_Category", "Validation_Rank",
            "Indirect_Effect_Discovery", "CI_Lower_Discovery", "CI_Upper_Discovery",
            "Indirect_Effect_Validation", "CI_Lower_Validation", "CI_Upper_Validation",
            "Path_a_coef_Discovery", "Path_b_coef_Discovery",
            "Path_a_coef_Validation", "Path_b_coef_Validation",
            "Discovery_Mediation_Type", "Validation_Mediation_Type",
            "Abs_Indirect_Effect_Discovery"
        ]]
        .rename(columns={
            "sig_disc":  "Discovery_Significant",
            "sig_val":   "Validation_Significant",
            "sign_a_match": "Path_a_Match",
            "sign_b_match": "Path_b_Match",
            "path_coef_match": "Path_Coef_Match",
            "effect_match":    "Effect_Direction_Match",
            "ci_valid":        "CI_Validated"
        })
        .sort_values("Abs_Indirect_Effect_Discovery", ascending=False)
        .reset_index(drop=True)
    )

    return out

def GetProteinsValidatedAcrossAll(validation_results_dict, validation_category='Complete'):
    """
    Get proteins that are validated across ALL pairwise comparisons.
    """
    
    # Get all comparison pairs
    comparison_pairs = list(validation_results_dict.keys())
    print(f"Checking validation across {len(comparison_pairs)} comparisons:")
    for pair in comparison_pairs:
        print(f"  - {pair}")
    
    # Get proteins validated in each comparison
    validated_by_comparison = {}
    
    for pair_name, validation_df in validation_results_dict.items():
        validated_proteins = set(
            validation_df[validation_df['Validation_Category'] == validation_category]['Protein']
        )
        validated_by_comparison[pair_name] = validated_proteins
        print(f"\n{pair_name}: {len(validated_proteins)} {validation_category.lower()} validated proteins")
    
    # Find intersection (proteins validated in ALL comparisons)
    if validated_by_comparison:
        proteins_validated_across_all = set.intersection(*validated_by_comparison.values())
    else:
        proteins_validated_across_all = set()
    
    print(f"\nProteins validated ({validation_category.lower()}) across ALL comparisons: {len(proteins_validated_across_all)}")
    
    # Create summary DataFrame
    summary_data = []
    all_proteins = set()
    for comparison_sets in validated_by_comparison.values():
        all_proteins.update(comparison_sets)
    
    for protein in all_proteins:
        row = {'Protein': protein}
        validation_count = 0
        
        for pair_name, validated_set in validated_by_comparison.items():
            is_validated = protein in validated_set
            row[f'Validated_{pair_name}'] = is_validated
            if is_validated:
                validation_count += 1
        
        row['Total_Validations'] = validation_count
        row['Validated_All'] = validation_count == len(comparison_pairs)
        summary_data.append(row)
    
    validation_summary_df = pd.DataFrame(summary_data)
    validation_summary_df = validation_summary_df.sort_values('Total_Validations', ascending=False)
    
    return proteins_validated_across_all, validation_summary_df


def GetProteinsValidatedInDiscovery(validation_results_dict, validation_category='Complete'):
    """
    Get proteins validated in ALL comparisons involving the discovery cohort.
    This is useful when you want proteins that validate consistently against discovery
    but don't care about validation between non-discovery cohorts.
    """
    
    # Identify discovery comparisons (assume discovery is in first position)
    discovery_comparisons = {
        pair_name: validation_df 
        for pair_name, validation_df in validation_results_dict.items()
        if '_vs_' in pair_name and pair_name.split('_vs_')[0] == pair_name.split('_vs_')[0]  # This filters for discovery comparisons
    }
    
    # Alternative: explicitly filter for discovery comparisons
    # You might need to adjust this based on your naming convention
    discovery_comparisons = {}
    discovery_cohort_name = None
    
    for pair_name in validation_results_dict.keys():
        if '_vs_' in pair_name:
            cohort1, cohort2 = pair_name.split('_vs_')
            # Assume first cohort mentioned is discovery if we see it in multiple comparisons
            if discovery_cohort_name is None:
                discovery_cohort_name = cohort1
            
            if cohort1 == discovery_cohort_name:
                discovery_comparisons[pair_name] = validation_results_dict[pair_name]
    
    print(f"Discovery cohort: {discovery_cohort_name}")
    print(f"Discovery comparisons: {list(discovery_comparisons.keys())}")
    
    # Get proteins validated in all discovery comparisons
    validated_sets = []
    for pair_name, validation_df in discovery_comparisons.items():
        validated_proteins = set(
            validation_df[validation_df['Validation_Category'] == validation_category]['Protein']
        )
        validated_sets.append(validated_proteins)
        print(f"{pair_name}: {len(validated_proteins)} validated proteins")
    
    if validated_sets:
        discovery_validated_proteins = set.intersection(*validated_sets)
    else:
        discovery_validated_proteins = set()
    
    print(f"\nProteins validated against discovery in ALL comparisons: {len(discovery_validated_proteins)}")
    
    return discovery_validated_proteins, discovery_comparisons


def PlotMultiCohortDotStick(
    df_dict,
    validation_results_dict,
    save_path,
    seqid_to_target=None,
    proteins_per_column: int = 18,
    figsize=(15, 10),
    marker_spacing: float = 0.3,
    row_height: float = 1.5,
    show_legend: bool = True,
    single_column: bool = False, 
    lw = 5, 
    ms = 15
):
    """
    Create a publication-quality dot & stick plot comparing indirect effects
    across multiple cohorts (discovery + multiple validation cohorts).
    """
    
    import seaborn as sns
    import matplotlib.pyplot as plt
    import numpy as np
    import math
    from matplotlib.lines import Line2D

    # Apply standardized manuscript styling
    apply_manuscript_style()
    plt.rcParams.update({"lines.linewidth": lw, "lines.markersize": ms})

    # Get protein dictionary
    if seqid_to_target is None:
        try:
            seqid_to_target = LoadDictionary()
        except NameError:
            seqid_to_target = {}

    # Get cohort names and identify discovery cohort
    cohort_names = list(df_dict.keys())
    discovery_cohort = cohort_names[0]  # Assume first is discovery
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
                x_lo.append(cohort_df.at[p, "CI_Lower"])
                x_hi.append(cohort_df.at[p, "CI_Upper"])
    
    xmin, xmax = min(x_lo), max(x_hi)
    pad = (xmax - xmin) * 0.1
    xmin -= pad; xmax += pad

    # Discovery cohort setup (purple color, circle marker)
    discovery_color = color_dict['Discovery']['hex']  # Purple
    
    # Validation colors (matching original PlotDotStick)
    val_colors = {
        "Complete":       "#F98133",  # Orange for validated
        "Partial":        "#808080",  # Gray for invalidated
        "Opposite":       "#808080",  # Gray for invalidated
        "None":           "#cccccc",  # Gray for none
        "Discovery_Only": "#cccccc",
        "Validation_Only": "#cccccc"
    }
    
    # Markers and line styles for validation cohorts
    validation_cohort_styles = {}
    validation_markers = ['s', '^', 'D']  # Square, triangle, diamond
    validation_linestyles = ['-', '--', '-.']  # Solid, dashed, dash-dot
    
    for i, val_cohort in enumerate(validation_cohorts):
        validation_cohort_styles[val_cohort] = {
            'marker': validation_markers[i % len(validation_markers)],
            'linestyle': validation_linestyles[i % len(validation_linestyles)]
        }

    # Calculate positions for each cohort with dynamic spacing
    # Adjust spacing based on number of cohorts to keep plot clean
    # Cohort positions: evenly spaced within each row, discovery always on bottom
    fractional_positions = []
    
    if n_cohorts == 4:
        # For 4 cohorts (discovery + 3 validations)
        fractional_positions = [0.8, 0.6, 0.4, 0.2]  # Top to bottom
    elif n_cohorts == 3:
        # For 3 cohorts (e.g., two validations and one discovery)
        fractional_positions = [0.75, 0.5, 0.25]  # Top, middle, bottom
    elif n_cohorts == 2:
        fractional_positions = [0.66, 0.33]        # Top, bottom
    else:
        # For 1 cohort (discovery only)
        fractional_positions = [0.5]
    
    cohort_positions = {}
    for i, cohort in enumerate(cohort_names):
        # Position relative to row center
        cohort_positions[cohort] = (fractional_positions[i] * row_height) - (row_height / 2)

    # Get validation categories for each validation cohort
    # We need to determine validation status for each protein in each validation cohort
    validation_categories = {}
    for val_cohort in validation_cohorts:
        validation_categories[val_cohort] = {}
        # Find the validation results for this cohort vs discovery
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

        # Zebra stripes - adjust opacity and spacing based on number of cohorts
        stripe_alpha = 0.06 if n_cohorts > 3 else 0.08 if n_cohorts > 2 else 0.1
        for i in range(len(chunk)):
            if i % 2 == 0:
                ax.axhspan(i*row_height - row_height/2,
                           i*row_height + row_height/2,
                           color="gray", alpha=stripe_alpha, zorder=1)
        # Add faint dotted divider lines between each protein row (to clarify row boundaries)
        for i in range(len(chunk) + 1):
            y_line = i * row_height - row_height / 2
            ax.axhline(y_line, color="gray", linestyle=":", linewidth=0.6, alpha=0.3, zorder=1)
            
        # Zero line with appropriate styling
        ax.axvline(0, color="black", linestyle="--", linewidth=lw*0.8, alpha=0.7, zorder=2)
        
        # Add subtle vertical grid lines for better readability with multiple cohorts
        if n_cohorts > 2:
            # Add light vertical grid lines at meaningful intervals
            x_range = xmax - xmin
            n_grid_lines = 5 if n_cohorts > 3 else 4 if x_range > 1 else 6
            grid_positions = np.linspace(xmin + x_range*0.1, xmax - x_range*0.1, n_grid_lines)
            for grid_x in grid_positions:
                if abs(grid_x) > 0.01:  # Don't add grid line too close to zero line
                    ax.axvline(grid_x, color="gray", linestyle=":", linewidth=0.4, alpha=0.25, zorder=1)

        # Plot discovery cohort first (purple circles)
        cohort_df = df_dict[discovery_cohort]
        position_offset = cohort_positions[discovery_cohort]
        
        for i, prot in enumerate(chunk):
            y_coord = y_pos[i] + position_offset
            
            if prot in cohort_df.index:
                e = cohort_df.at[prot, "Indirect_Effect"]
                lo = cohort_df.at[prot, "CI_Lower"]
                hi = cohort_df.at[prot, "CI_Upper"]
                
                # Plot CI line (solid)
                ax.plot([lo, hi], [y_coord, y_coord], "-", color=discovery_color, lw=lw, zorder=3)
                # Plot point estimate (circle) - use higher zorder so Discovery appears on top
                ax.plot(e, y_coord, "o", color=discovery_color, markersize=ms,
                        markeredgecolor="white", markeredgewidth=1, zorder=5)

        # Plot validation cohorts
        for val_cohort in validation_cohorts:
            cohort_df = df_dict[val_cohort]
            position_offset = cohort_positions[val_cohort]
            marker = validation_cohort_styles[val_cohort]['marker']
            linestyle = validation_cohort_styles[val_cohort]['linestyle']
            
            for i, prot in enumerate(chunk):
                y_coord = y_pos[i] + position_offset
                
                if prot in cohort_df.index:
                    e = cohort_df.at[prot, "Indirect_Effect"]
                    lo = cohort_df.at[prot, "CI_Lower"]
                    hi = cohort_df.at[prot, "CI_Upper"]
                    
                    # Get validation category for color
                    category = validation_categories[val_cohort].get(prot, "None")
                    color = val_colors.get(category, "#cccccc")
                    
                    # Plot CI line with cohort-specific linestyle
                    ax.plot([lo, hi], [y_coord, y_coord], linestyle, color=color, lw=lw, zorder=3)
                    # Plot point estimate with cohort-specific marker
                    ax.plot(e, y_coord, marker, color=color, markersize=ms,
                            markeredgecolor="white", markeredgewidth=1, zorder=4)

        # Cosmetics - adjust based on number of cohorts
        ax.set_yticks(y_pos)
        # Adjust font size based on number of proteins and cohorts
        label_fontsize = max(10, min(16, 20 - n_cohorts - len(chunk)//40))
        ax.set_yticklabels(labels, fontsize=label_fontsize)
        
        # Color y-axis labels: validated=bold black, invalidated=light red with low opacity
        yticklabels = ax.get_yticklabels()
        for idx, (label, protein) in enumerate(zip(yticklabels, chunk)):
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
        
        # Adjust y-axis limits to provide proper spacing for multiple cohorts
        y_padding = row_height * (0.5 + 0.15 * n_cohorts)
        ax.set_ylim(-y_padding, y_pos[-1] + y_padding)
        
        ax.set_xlabel("Indirect Effect (95% CI)", fontsize=20)
        
        # Clean grid styling - less prominent for multiple cohorts
        grid_alpha = 0.15 if n_cohorts > 3 else 0.2 if n_cohorts > 2 else 0.3
        ax.grid(axis="x", linestyle="--", alpha=grid_alpha, linewidth=0.5)

    # Legend
    # 9) legend
    legend_handles, legend_labels = [], []
    # Build handles
    legend_handles.append(Line2D([0], [0], marker="o", color="w",
                                  markerfacecolor=discovery_color, markersize=ms,
                                  markeredgecolor="white", markeredgewidth=1))
    legend_labels.append("Discovery")
    
    for val_cohort in validation_cohorts:
        marker = validation_cohort_styles[val_cohort]['marker']
        linestyle = validation_cohort_styles[val_cohort]['linestyle']
    
        # Validated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Complete"],
                                      markerfacecolor=val_colors["Complete"], markersize=ms,
                                      markeredgecolor="white", markeredgewidth=1,
                                      linestyle=linestyle, linewidth=lw))
        legend_labels.append(f"Validated ({val_cohort})")
    
        # Invalidated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Partial"],
                                      markerfacecolor=val_colors["Partial"], markersize=ms,
                                      markeredgecolor="white", markeredgewidth=1,
                                      linestyle=linestyle, linewidth=lw))
        legend_labels.append(f"Invalidated ({val_cohort})")
    

    # Finalize and save
    # Create output directory if it doesn't exist
    output_dir = os.path.dirname(save_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches="tight")
    fig.savefig(f'{save_path}.svg', bbox_inches="tight")
    return fig

import math
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.lines import Line2D

# 2) Updated PlotDotStick to take the single `out` DataFrame as its `df` argument
def PlotDotStick(
    df,
    save_path,
    seqid_to_target=None,
    proteins_per_column: int = 18,
    figsize=(10, 8),
    marker_spacing: float = 0.5,
    row_height: float = 1.0,
    show_legend: bool = True,
    single_column: bool = False, 
    lw = 3, 
    ms = 14
):
    """
    Create a publication-quality dot & stick plot comparing indirect effects
    in discovery vs. validation cohorts, then save to file.
    """

    import seaborn as sns
    import matplotlib.pyplot as plt
    import numpy as np
    import math
    from matplotlib.lines import Line2D

    # Apply standardized manuscript styling
    apply_manuscript_style()
    plt.rcParams.update({"lines.linewidth": lw, "lines.markersize": ms})
    
    # 2) name mapping
    if seqid_to_target is None:
        try:
            seqid_to_target = LoadDictionary()
        except NameError:
            seqid_to_target = {}

    # 3) peel off discovery & validation pieces, renaming for the plotting code:
    discovery_df = (
        df.set_index("Protein")
          [["Indirect_Effect_Discovery","CI_Lower_Discovery","CI_Upper_Discovery"]]
          .rename(columns={
              "Indirect_Effect_Discovery": "Indirect_Effect",
              "CI_Lower_Discovery":       "CI_Lower",
              "CI_Upper_Discovery":       "CI_Upper"
          })
    )
    validation_df = (
        df.set_index("Protein")
          [["Indirect_Effect_Validation","CI_Lower_Validation","CI_Upper_Validation","Validation_Category"]]
          .rename(columns={
              "Indirect_Effect_Validation": "Indirect_Effect",
              "CI_Lower_Validation":        "CI_Lower",
              "CI_Upper_Validation":        "CI_Upper"
          })
    )

    # 4) sort proteins by discovery magnitude
    proteins = discovery_df["Indirect_Effect"].abs().sort_values(ascending=True).index.tolist()
    total = len(proteins)

    # 5) layout
    if single_column:
        n_cols = 1
        proteins = proteins[:proteins_per_column]
    else:
        n_cols = math.ceil(total / proteins_per_column)

    fw, fh = figsize
    fig, axes = plt.subplots(1, n_cols, figsize=(fw * n_cols, fh), sharey=False)
    if n_cols == 1:
        axes = [axes]

    # 6) global x‐limits
    x_lo = []
    x_hi = []

    for p in proteins:
        if p in discovery_df.index:
            x_lo.append(discovery_df.at[p, "CI_Lower"])
            x_hi.append(discovery_df.at[p, "CI_Upper"])
        if p in validation_df.index:
            x_lo.append(validation_df.at[p, "CI_Lower"])
            x_hi.append(validation_df.at[p, "CI_Upper"])
    xmin, xmax = min(x_lo), max(x_hi)
    pad = (xmax - xmin) * 0.1
    xmin -= pad; xmax += pad

    # 7) colors & offsets
    val_colors = {
        "Complete":       "#F98133",
        "Partial":        "#000000",
        "Opposite":       "#000000",
        "None":           "#cccccc",
    }
    
    positions = [-marker_spacing/2, marker_spacing/2]

    # 8) draw each column
    for col, ax in enumerate(axes):
        start = col * proteins_per_column
        end   = start + proteins_per_column
        chunk = proteins[start:end]
        y_pos = np.arange(len(chunk)) * row_height
        labels = [seqid_to_target.get(p, p) for p in chunk]

        # zebra stripes
        for i in range(len(chunk)):
            if i % 2 == 0:
                ax.axhspan(i*row_height - row_height/2,
                           i*row_height + row_height/2,
                           color="gray", alpha=0.1, zorder=1)

        # zero line
        ax.axvline(0, color="black", linestyle="--", linewidth=lw, zorder=2)

        # plot discovery & validation CIs + markers
        for i, prot in enumerate(chunk):
            y0, y1 = y_pos[i] + positions[1], y_pos[i] + positions[0]

            if prot in discovery_df.index:
                e  = discovery_df.at[prot, "Indirect_Effect"]
                lo = discovery_df.at[prot, "CI_Lower"]
                hi = discovery_df.at[prot, "CI_Upper"]
                discovery_color = color_dict['Discovery']['hex']
                ax.plot([lo, hi], [y0, y0], "-", color=discovery_color, lw=lw, zorder=3)
                ax.plot(e, y0, "o", color=discovery_color, markersize=ms,
                        markeredgecolor="white", zorder=5)

            if prot in validation_df.index:
                e   = validation_df.at[prot, "Indirect_Effect"]
                lo  = validation_df.at[prot, "CI_Lower"]
                hi  = validation_df.at[prot, "CI_Upper"]
                cat = validation_df.at[prot, "Validation_Category"]
                c   = val_colors.get(cat, "#999999")
                ax.plot([lo, hi], [y1, y1], "-", color=c, lw=lw, zorder=3)
                ax.plot(e, y1, "s", color=c, markersize=ms,
                        markeredgecolor="white", zorder=4)

        # cosmetics
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=18)
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(-row_height, y_pos[-1] + row_height)
        ax.set_xlabel("Indirect Effect (95% CI)", fontsize=18)
        ax.grid(axis="x", linestyle="--", alpha=0.3)

    # 9) legend
    legend_handles, legend_labels = [], []
    # Build handles
    legend_handles.append(Line2D([0], [0], marker="o", color="w",
                                  markerfacecolor=discovery_color, markersize=ms,
                                  markeredgecolor="white", markeredgewidth=1))
    legend_labels.append("Discovery")
    
    for val_cohort in validation_cohorts:
        marker = validation_cohort_styles[val_cohort]['marker']
        linestyle = validation_cohort_styles[val_cohort]['linestyle']
    
        # Validated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Complete"],
                                      markerfacecolor=val_colors["Complete"], markersize=ms,
                                      markeredgecolor="white", markeredgewidth=1,
                                      linestyle=linestyle, linewidth=lw))
        legend_labels.append(f"Validated ({val_cohort})")
    
        # Invalidated
        legend_handles.append(Line2D([0], [0], marker=marker, color=val_colors["Partial"],
                                      markerfacecolor=val_colors["Partial"], markersize=ms,
                                      markeredgecolor="white", markeredgewidth=1,
                                      linestyle=linestyle, linewidth=lw))
        legend_labels.append(f"Invalidated ({val_cohort})")
    
    # 10) finalize & save 
    fig.suptitle("Indirect Effects: Discovery vs. Validation", fontsize=24)
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches="tight")
    fig.savefig(f'{save_path}.svg')
    return fig

def PlotBlandAltman(discovery_df, validation_df, validation_results_df=None, 
                    ax=None, figsize=(7.5, 8), seqid_to_target=None, label_top_n=30, 
                    ylim=None, alpha=0.8, show_colorbar=True):
    """
    Create a Bland-Altman plot for comparing indirect effects between cohorts.
    """
    # Load protein dictionary if not provided
    if seqid_to_target is None:
        seqid_to_target = LoadDictionary()
    
    # Get validation results if not provided
    if validation_results_df is None:
        validation_results_df = RunValidation(discovery_df, validation_df)
    
    # Create figure with specific ratio if axes not provided
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    
    # Get common proteins between datasets
    proteins = [p for p in validation_results_df['Protein'] 
               if p in discovery_df.index and p in validation_df.index]
    
    # Prepare data arrays
    discovery_effects = []
    validation_effects = []
    discovery_se = []     # Standard errors for discovery cohort
    validation_se = []    # Standard errors for validation cohort
    protein_list = []
    i_squared_values = [] # I² statistic values for coloring
    q_values = []         # Q test values
    abs_total_effect = [] # Total effect magnitude (for sizing or ranking)
    
    for protein in proteins:
        # Get effects
        disc_effect = discovery_df.loc[protein, 'Indirect_Effect']
        val_effect = validation_df.loc[protein, 'Indirect_Effect']
        
        # Get standard errors (calculate from CI if not directly available)
        if 'Indirect_Effect_SE' in discovery_df.columns:
            disc_se = discovery_df.loc[protein, 'Indirect_Effect_SE']
        else:
            # Estimate SE from 95% CI (CI = effect ± 1.96*SE)
            disc_ci_upper = discovery_df.loc[protein, 'CI_Upper']
            disc_ci_lower = discovery_df.loc[protein, 'CI_Lower']
            disc_se = (disc_ci_upper - disc_ci_lower) / (2 * 1.96)
        
        if 'Indirect_Effect_SE' in validation_df.columns:
            val_se = validation_df.loc[protein, 'Indirect_Effect_SE']
        else:
            val_ci_upper = validation_df.loc[protein, 'CI_Upper']
            val_ci_lower = validation_df.loc[protein, 'CI_Lower']
            val_se = (val_ci_upper - val_ci_lower) / (2 * 1.96)
        
        # Calculate Q statistic and I² for heterogeneity
        # Weights (inverse variance)
        w_disc = 1 / (disc_se**2) if disc_se > 0 else 0
        w_val = 1 / (val_se**2) if val_se > 0 else 0
        
        # Skip if both weights are zero (avoid division by zero)
        if w_disc == 0 and w_val == 0:
            print(f"Protein with weights = 0: {protein}")
            continue
            
        # Weighted average effect
        weighted_avg = (w_disc * disc_effect + w_val * val_effect) / (w_disc + w_val)
        
        # Q statistic (chi-square test for heterogeneity)
        q = w_disc * (disc_effect - weighted_avg)**2 + w_val * (val_effect - weighted_avg)**2
        
        # I² statistic (percentage of variation due to heterogeneity)
        # I² = (Q - df) / Q × 100%
        df = 1  # degrees of freedom (number of cohorts - 1)
        i_squared = max(0, (q - df) / q * 100) if q > 0 else 0
            
        # Add to arrays
        discovery_effects.append(disc_effect)
        validation_effects.append(val_effect)
        discovery_se.append(disc_se)
        validation_se.append(val_se)
        protein_list.append(protein)
        q_values.append(q)
        i_squared_values.append(i_squared)
        abs_total_effect.append(abs(disc_effect) + abs(val_effect))  # For ranking
    
    # Convert to numpy arrays
    discovery_effects = np.array(discovery_effects)
    validation_effects = np.array(validation_effects)
    i_squared_values = np.array(i_squared_values)
    abs_total_effect = np.array(abs_total_effect)
    
    # Calculate Bland-Altman metrics
    differences = validation_effects - discovery_effects
    abs_differences = abs(differences)
    averages = (validation_effects + discovery_effects) / 2
    
    mean_diff = np.mean(differences)
    std_diff = np.std(differences, ddof=1)
    
    # Create DataFrame for the plot
    bland_altman_df = pd.DataFrame({
        'Average': averages,
        'Difference': differences,
        'Absolute_Difference': abs_differences,
        'I_Squared': i_squared_values,
        'Protein': protein_list,
        'Q_Value': q_values,
        'Abs_Total_Effect': abs_total_effect,
        'Discovery_Effect': discovery_effects,
        'Validation_Effect': validation_effects
    })
    
    # Create custom colormap for I² (white to red)
    # Low values (consistent) = white/blue, High values (heterogeneous) = red
    cmap = sns.color_palette("rocket_r", as_cmap=True)
    
    # Create the scatter plot with I² as color and effect size as point size
    scatter = sns.scatterplot(
        x='Average',
        y='Difference',
        hue='I_Squared',
        hue_norm=(0, 100),  # I² is 0-100%
        palette=cmap,
        alpha=alpha,
        edgecolor='white',
        linewidth=0.5,
        data=bland_altman_df,
        ax=ax
    )
    
    # Remove the size legend but keep the color legend
    handles, labels = ax.get_legend_handles_labels()
    ax.get_legend().remove()
    
    # Add reference lines with cleaner styling
    ax.axhline(y=mean_diff, color='black', linestyle='-', alpha=0.7, linewidth=1.5)
    ax.axhline(y=mean_diff + 1.96 * std_diff, color='black', linestyle='--', alpha=0.5)
    ax.axhline(y=mean_diff - 1.96 * std_diff, color='black', linestyle='--', alpha=0.5)
    ax.axhline(y=0, color='gray', linestyle='-', alpha=0.3)
    
    # Add subtle grid
    ax.grid(True, linestyle='--', alpha=0.2)
    
    # Set y-axis limits if provided
    if ylim:
        ax.set_ylim(ylim)
    
    # Get top proteins by total effect magnitude (consistent with sensitivity analysis)
    bland_altman_df['Display_Name'] = bland_altman_df['Protein'].apply(
        lambda p: seqid_to_target.get(p, p)
    )
    
    # Sort proteins by absolute total effect for labeling
    top_proteins = bland_altman_df.nlargest(label_top_n, 'Absolute_Difference')
    
    # Add text labels using a similar approach to your sensitivity analysis
    texts = []
    for _, row in top_proteins.iterrows():
        # Create simple text annotation (no boxes)
        text = ax.text(
            row['Average'],
            row['Difference'],
            row['Display_Name'],
            fontsize=8,
            ha='center',
            va='center'
        )
        texts.append(text)
    
    # Use adjustText to prevent label overlaps
    if texts:
        adjust_text(
            texts,
            # Similar settings to your sensitivity analysis
            only_move={'points': 'none', 'texts': 'xy'},
            expand_text=(2.5, 2.5),
            force_text=(2.5, 2.5),
            arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.6),
            ax=ax
        )
    
    # Add custom colorbar for I² statistic if requested
    if show_colorbar:
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 100))
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, shrink=0.8)
        cbar.set_label('I² Heterogeneity (%)', fontsize=10)
    
    # Add labels and title with cleaner styling
    discovery_name = discovery_df.name if hasattr(discovery_df, 'name') else "Discovery"
    validation_name = validation_df.name if hasattr(validation_df, 'name') else "Validation"
    
    ax.set_xlabel(f'Average Indirect Effect ({discovery_name} and {validation_name})', fontsize=11)
    ax.set_ylabel(f'Difference in Indirect Effect ({validation_name} - {discovery_name})', fontsize=11)
    ax.set_title('Bland-Altman Plot of Mediation Indirect Effects', fontsize=13)
    
    # Calculate percent within limits
    within_limits = np.sum((differences >= mean_diff - 1.96 * std_diff) & 
                          (differences <= mean_diff + 1.96 * std_diff))
    percent_within = within_limits / len(differences) * 100
    
    # Add comprehensive but compact stats in bottom corner
    stats_text = (f"Mean Diff: {mean_diff:.3f}\n95% Limits: ({mean_diff - 1.96 * std_diff:.3f}, {mean_diff + 1.96 * std_diff:.3f})\n"
                 f"{percent_within:.1f}% within limits")
    
    ax.text(0.98, 0.02, stats_text, transform=ax.transAxes, fontsize=8,
       ha='right', va='bottom', bbox=dict(boxstyle='round', facecolor='white', alpha=0.7, ec='none'))
    
    return fig, ax, bland_altman_df

def PlotSensitivityRatio(discovery_df, validation_df, validation_results_df=None, 
                         ax=None, figsize=(7.5, 8), seqid_to_target=None, 
                         label_top_n=30, alpha=0.8, show_colorbar=True):
    """
    Create a sensitivity ratio plot comparing E-values and Robustness values between cohorts.
    """
    # Load protein dictionary if not provided
    if seqid_to_target is None:
        seqid_to_target = LoadDictionary()
    
    # Get validation results if not provided
    if validation_results_df is None:
        validation_results_df = RunValidation(discovery_df, validation_df)
    
    # Create figure if axes not provided
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    
    # Get proteins that exist in both datasets
    common_proteins = [p for p in validation_results_df['Protein'] 
                      if p in discovery_df.index and p in validation_df.index]
    
    # Calculate E-value and Robustness ratios
    e_ratios = []
    r_ratios = []
    proteins = []
    ie_products = []       # Product of indirect effects (for coloring)
    total_effects = []     # Sum of absolute indirect effects (for ranking)
    disc_effects = []      # Discovery indirect effects
    val_effects = []       # Validation indirect effects
    
    # Track skipped proteins
    skipped_proteins = []
    
    for protein in common_proteins:
        try:
            # Get indirect effects
            disc_ie = discovery_df.loc[protein, 'Indirect_Effect']
            val_ie = validation_df.loc[protein, 'Indirect_Effect']
            
            # Get E-values
            disc_e = discovery_df.loc[protein, 'E_Value']
            val_e = validation_df.loc[protein, 'E_Value']
            
            # Get Robustness values
            disc_r = discovery_df.loc[protein, 'Robustness_Value']
            val_r = validation_df.loc[protein, 'Robustness_Value']
            
            # Skip if any values are invalid or zero
            if (disc_e <= 0 or val_e <= 0 or disc_r <= 0 or val_r <= 0 or
                np.isnan(disc_e) or np.isnan(val_e) or 
                np.isnan(disc_r) or np.isnan(val_r)):
                skipped_proteins.append(protein)
                continue
                
            # Calculate ratios (no log transform)
            e_ratio = val_e / disc_e
            r_ratio = val_r / disc_r
            
            # Calculate product of indirect effects (sign indicates consistency)
            ie_product = disc_ie * val_ie
            
            # Calculate total effect size (sum of absolute values)
            total_effect = abs(disc_ie) + abs(val_ie)
            
            # Add to arrays
            proteins.append(protein)
            e_ratios.append(e_ratio)
            r_ratios.append(r_ratio)
            ie_products.append(ie_product)
            total_effects.append(total_effect)
            disc_effects.append(disc_ie)
            val_effects.append(val_ie)
            
        except Exception as e:
            skipped_proteins.append(protein)
    
    # Log skipped proteins if verbose output is needed
    if skipped_proteins:
        print(f"Skipped {len(skipped_proteins)} proteins due to invalid values")
    
    # Create DataFrame for visualization (using raw ratios, not log-transformed)
    plot_df = pd.DataFrame({
        'Protein': proteins,
        'E_Value_Ratio': e_ratios,
        'Robustness_Value_Ratio': r_ratios,
        'IE_Product': ie_products,
        'Total_Effect': total_effects,
        'Discovery_Effect': disc_effects,
        'Validation_Effect': val_effects
    })
    
    # Create color scale - normalized IE product
    max_abs_product = max(abs(min(ie_products)), abs(max(ie_products)))
    
    # Create the scatter plot with untransformed ratios
    scatter = sns.scatterplot(
        x='Robustness_Value_Ratio', 
        y='E_Value_Ratio',
        hue='IE_Product',
        hue_norm=(-max_abs_product, max_abs_product),
        palette='RdBu_r',  # Red-Blue diverging colormap (red = negative, blue = positive)
        alpha=alpha,
        edgecolor='white',
        linewidth=0.5,
        data=plot_df,
        ax=ax
    )
    
    # Remove the automatic legend
    ax.get_legend().remove()
    
    # Add reference lines at 1
    ax.axhline(y=1, color='black', linestyle='-', alpha=0.3, zorder=0)
    ax.axvline(x=1, color='black', linestyle='-', alpha=0.3, zorder=0)
    
    # Calculate appropriate axis limits based on data distribution
    # Add some padding around the data points
    x_min = min(plot_df['Robustness_Value_Ratio']) * 0.9
    x_max = max(plot_df['Robustness_Value_Ratio']) * 1.1
    y_min = min(plot_df['E_Value_Ratio']) * 0.9
    y_max = max(plot_df['E_Value_Ratio']) * 1.1
    
    # Set axis limits to show all data with padding
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    
    # Add diagonal reference line through the origin with slope 1
    # Use min and max of both axes to determine range
    diag_min = min(ax.get_xlim()[0], ax.get_ylim()[0])
    diag_max = max(ax.get_xlim()[1], ax.get_ylim()[1])
    ax.plot([diag_min, diag_max], [diag_min, diag_max], 'k--', alpha=0.3, zorder=0)
    
    # Add subtle grid
    ax.grid(True, linestyle='--', alpha=0.2)
    
    # Add Display Name column
    plot_df['Display_Name'] = plot_df['Protein'].apply(
        lambda p: seqid_to_target.get(p, p)
    )
    
    # Get top proteins by total effect for labeling
    top_proteins = plot_df.nlargest(label_top_n, 'Total_Effect')
    
    # Add text labels with consistent style
    texts = []
    for _, row in top_proteins.iterrows():
        # Create simple text annotation without box
        text = ax.text(
            row['Robustness_Value_Ratio'],
            row['E_Value_Ratio'],
            row['Display_Name'],
            fontsize=8,
            color='black',
            ha='center',
            va='center'
        )
        texts.append(text)
    
    # Use adjustText with identical settings to other plots
    if texts:
        adjust_text(
            texts,
            only_move={'points': 'none', 'texts': 'xy'},
            expand_text=(2.5, 2.5),
            force_text=(2.5, 2.5),
            arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.6),
            ax=ax
        )
    
    # Add custom colorbar if requested
    if show_colorbar:
        sm = plt.cm.ScalarMappable(cmap='RdBu_r', norm=plt.Normalize(-max_abs_product, max_abs_product))
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, shrink=0.8)
        cbar.set_label('Indirect Effect Product (Discovery × Validation)', fontsize=10)
    
    # Set axis labels with consistent style
    discovery_name = discovery_df.name if hasattr(discovery_df, 'name') else "Discovery"
    validation_name = validation_df.name if hasattr(validation_df, 'name') else "Validation"
    
    ax.set_xlabel(f'{validation_name}/{discovery_name} Robustness Value Ratio', fontsize=11)
    ax.set_ylabel(f'{validation_name}/{discovery_name} E-Value Ratio', fontsize=11)
    ax.set_title('Sensitivity Analysis: Ratio of Sensitivity Metrics', fontsize=13)
    
    # Add explanation text for color
    interpretation_text = (
        "Color indicates agreement in effect direction:\n"
        "Blue = same direction, Red = opposite direction"
    )
    
    ax.text(0.02, 0.02, interpretation_text, transform=ax.transAxes, fontsize=8,
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.7, ec='none'))
    
    return fig, ax, plot_df


def CreateValidationReport(cohorts_config, biomarker='Neurodegeneration_Composite',
                          output_dir='../../Results/figures/main_figures/', 
                          plot_type='all', 
                          figsize_dot_stick=(15, 10),
                          figsize_comparison=(7.5, 6),
                          proteins_per_column=18,
                          multi_column_dot_stick=True):
    """
    Create comprehensive validation report with separate plot files.
    """
    # Prepare data from cohorts
    df_dict, common_proteins, validation_results = PrepareDataFromCohorts(
        cohorts_config, biomarker
    )
    
    cohort_labels = list(df_dict.keys())
    n_cohorts = len(cohort_labels)
    
    if n_cohorts < 2:
        raise ValueError("At least two cohorts are required for validation analysis")
    
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # Load protein dictionary
    seqid_to_target = LoadDictionary()
    
    # Generate base filename
    base_filename = f"{biomarker}_{'-'.join([c['cohort'] for c in cohorts_config])}"
    
    # Dictionary to store created figures
    figures = {}
    
    # Check which plots to create
    plot_dot_stick = plot_type in ['all', 'dot_stick']
    plot_bland_altman = plot_type in ['all', 'bland_altman']
    plot_sensitivity = plot_type in ['all', 'sensitivity']
    
    # Create and save dot-stick plot
    if plot_dot_stick:
        # Use the single column or multi-column format
        fig_dot_stick, axes = PlotDotStick(
            df_dict, 
            validation_results, 
            ax=None,  # Create a new figure
            proteins_per_column=proteins_per_column, 
            figsize=figsize_dot_stick,
            seqid_to_target=seqid_to_target, 
            show_legend=True,
            single_column=not multi_column_dot_stick  # Use multi-column if requested
        )
        
        # Add title
        cohort_str = " vs ".join(cohort_labels)
        fig_dot_stick.suptitle(f"Protein Mediation Comparison: {biomarker} ({cohort_str})", fontsize=14, y=0.95)
        
        # Save figure
        dot_stick_filename = f"DotStick_{base_filename}.png"
        dot_stick_path = os.path.join(output_dir, dot_stick_filename)
        fig_dot_stick.tight_layout(rect=[0, 0, 1, 0.92])  # Leave room for title
        fig_dot_stick.savefig(dot_stick_path, dpi=600)
        figures['dot_stick'] = fig_dot_stick
        print(f"Saved dot-stick plot to {dot_stick_path}")
    
    # Create and save comparison plots for each pair of cohorts
    for i in range(n_cohorts - 1):
        cohort1 = cohort_labels[i]
        cohort2 = cohort_labels[i+1]
        
        # Get or create validation results between these cohorts
        if i == 0 and validation_results is not None:
            pair_validation = validation_results
        else:
            pair_validation = RunValidation(df_dict[cohort1], df_dict[cohort2])
        
        pair_str = f"{cohort1}-{cohort2}"
        
        # Create and save Bland-Altman plot
        if plot_bland_altman:
            fig_bland, ax_bland, _ = PlotBlandAltman(
                df_dict[cohort1], df_dict[cohort2], 
                pair_validation, figsize=figsize_comparison,
                seqid_to_target=seqid_to_target
            )
            
            # Add title
            ax_bland.set_title(f"Bland-Altman Plot: {biomarker} ({cohort1} vs {cohort2})", fontsize=14)
            
            # Save figure
            bland_filename = f"BlandAltman_{biomarker}_{pair_str}.png"
            bland_path = os.path.join(output_dir, bland_filename)
            fig_bland.tight_layout()
            fig_bland.savefig(bland_path, dpi=600)
            figures[f'bland_altman_{pair_str}'] = fig_bland
            print(f"Saved Bland-Altman plot to {bland_path}")
        
        # Create and save Sensitivity Ratio plot
        if plot_sensitivity:
            fig_sens, ax_sens, _ = PlotSensitivityRatio(
                df_dict[cohort1], df_dict[cohort2], 
                pair_validation, figsize=figsize_comparison,
                seqid_to_target=seqid_to_target
            )
            
            # Add title
            ax_sens.set_title(f"Sensitivity Ratio: {biomarker} ({cohort1} vs {cohort2})", fontsize=14)
            
            # Save figure
            sens_filename = f"SensitivityRatio_{biomarker}_{pair_str}.png"
            sens_path = os.path.join(output_dir, sens_filename)
            fig_sens.tight_layout()
            fig_sens.savefig(sens_path, dpi=600)
            figures[f'sensitivity_{pair_str}'] = fig_sens
            print(f"Saved Sensitivity Ratio plot to {sens_path}")
    
    return figures, df_dict, validation_results


def ExportValidationSummary(validation_results, output_path, seqid_to_target=None, top_n=30):
    """
    Export a summary table of validation results
    """
    if seqid_to_target is None:
        seqid_to_target = LoadDictionary()
    
    # Make a copy to avoid modifying the original
    results_df = validation_results.copy()
    
    # Convert protein IDs to gene symbols
    results_df['Gene_Symbol'] = results_df['Protein'].apply(lambda p: seqid_to_target.get(p, p))
    
    # Select columns for the summary
    summary_cols = [
        'Gene_Symbol', 
        'Validation_Category',
        'Path_Coef_Match',
        'CI_Validated',
        'Indirect_Effect_Discovery',
        'Indirect_Effect_Validation',
        'Path_a_coef_Discovery',
        'Path_b_coef_Discovery',
        'Path_a_coef_Validation',
        'Path_b_coef_Validation'
    ]
    
    # Get top proteins by absolute effect size in discovery
    top_proteins = results_df.nlargest(top_n, 'Abs_Indirect_Effect_Discovery')
    
    # Create summary table with selected columns
    summary_df = top_proteins[summary_cols].copy()
    
    # Rename columns for clarity
    summary_df = summary_df.rename(columns={
        'Gene_Symbol': 'Protein',
        'Path_Coef_Match': 'Direction_Match',
        'CI_Validated': 'CI_Significant',
        'Indirect_Effect_Discovery': 'IE_Discovery',
        'Indirect_Effect_Validation': 'IE_Validation',
        'Path_a_coef_Discovery': 'a_Discovery',
        'Path_b_coef_Discovery': 'b_Discovery',
        'Path_a_coef_Validation': 'a_Validation',
        'Path_b_coef_Validation': 'b_Validation'
    })
    
    # Format numeric columns
    for col in ['IE_Discovery', 'IE_Validation', 'a_Discovery', 
               'b_Discovery', 'a_Validation', 'b_Validation']:
        summary_df[col] = summary_df[col].round(3)
    
    # Export to image using dataframe_image
    try:
        dfi.export(summary_df, output_path)
        print(f"Summary table saved to {output_path}")
    except Exception as e:
        print(f"Error exporting summary table: {e}")
        # Save as CSV as fallback
        csv_path = output_path.replace('.png', '.csv')
        summary_df.to_csv(csv_path, index=False)
        print(f"Summary table saved as CSV to {csv_path}")
    
    return summary_df
