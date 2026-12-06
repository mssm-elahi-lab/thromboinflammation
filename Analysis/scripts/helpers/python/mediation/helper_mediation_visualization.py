import pandas as pd
import numpy as np
import pickle
from scipy import stats
from scipy.stats import spearmanr, ttest_ind
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.covariance import EllipticEnvelope
from sklearn.manifold import MDS as MDS_Manifold
from adjustText import adjust_text
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from safe_pickle_helper import safe_pickle_load
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.formula.api import ols
import matplotlib.pyplot as plt
import seaborn as sns
from collections import Counter
#import umap
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
from pathlib import Path

# Get the repository root directory (5 levels up from this file)
_repo_root = Path(__file__).resolve().parents[5]
_pickle_path = _repo_root / 'Data' / 'Expr' / 'Pickle' / 'CSF_Somalogic7k_Typical_UCSF_expr' / 'CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl'

somalogic_dictionary = pd.read_pickle(_pickle_path)

seqid_to_target = dict(zip(somalogic_dictionary['SeqId'], somalogic_dictionary['EntrezGeneSymbol']))

def remove_point(df, column = 'Protein'):
    df.loc[:,column] = df[column].replace(seqid_to_target, inplace=False)
    return df

def add_protein_annotations(ax, label_mediators):
    texts = []
    label_mediators = remove_point(label_mediators)
    for i, row in label_mediators.iterrows():
        text = ax.text(
            row['E_Value'],
            row['Robustness_Value'],
            row['Protein'],
            fontsize=8
        )
        texts.append(text)
        
    return texts

def plot_forest(results, proteins_to_plot=None, ax=None, top_n = None, title=True):
    """
    Create a forest plot of mediation effects with confidence intervals
    """
    if ax is None:
        ax = plt.gca()
    
    if proteins_to_plot is not None:
        # Filter to include only specified proteins
        sig_mediators = results['full_results'].copy()
        sig_mediators = sig_mediators[sig_mediators['Protein'].isin(proteins_to_plot)]
        
        # Ensure the proteins are in the same order as proteins_to_plot
        sig_mediators['Protein'] = pd.Categorical(
            sig_mediators['Protein'], categories=proteins_to_plot, ordered=True
        )
        sig_mediators = sig_mediators.sort_values('Protein')
    else:
        # If no specific proteins provided, sort by absolute indirect effect
        sig_mediators = results['significant_mediators'].copy()
    
    if top_n is None:
        top_n = 20
        
    sig_mediators['Abs_Indirect_Effect'] = abs(sig_mediators['Indirect_Effect'])
    sig_mediators = sig_mediators.nlargest(top_n, 'Abs_Indirect_Effect')
    sig_mediators = sig_mediators.drop('Abs_Indirect_Effect', axis=1)

    # Change mediators from analyte IDs to gene names
    sig_mediators = remove_point(sig_mediators)
    
    # Proceed with plotting
    y_pos = np.arange(len(sig_mediators))
    
    # Plot error bars
    ax.errorbar(
        sig_mediators['Indirect_Effect'],
        y_pos,
        xerr=[
            sig_mediators['Indirect_Effect'] - sig_mediators['CI_Lower'],
            sig_mediators['CI_Upper'] - sig_mediators['Indirect_Effect']
        ],
        fmt='o',
        capsize=5,
        color='black',
        alpha=0.6
    )
    
    # Color bars by mediation type
    colors = {
        'Complete mediation': '#2ecc71',
        'Partial mediation': '#3498db',
        'No mediation': '#e74c3c'
    }
    
    for i, (_, row) in enumerate(sig_mediators.iterrows()):
        ax.barh(
            i, 
            row['Indirect_Effect'],
            alpha=0.3,
            color=colors[row['Mediation_Type']]
        )
        # Will need to be updated to accomodate bk-ma results including or not including specific proteins
    
    # Customize plot
    ax.set_yticks(y_pos)
    ax.set_yticklabels(sig_mediators['Protein'])
    ax.axvline(x=0, color='black', linestyle='-', alpha=0.3)
    
    # Add labels
    ax.set_xlabel('Indirect Effect (with 95% CI)')
    if title:
        ax.set_title('Protein Mediators')
    
    # Add legend
    legend_elements = [plt.Rectangle((0,0),1,1, fc=color, alpha=0.3) 
                      for color in colors.values()]
    ax.legend(legend_elements, colors.keys(), 
             loc='center left', bbox_to_anchor=(1, 0.5))


def plot_bootstrap(results, proteins_to_plot=None, ax=None, top_n=None, title=True):
    """
    Plot bootstrap distributions for specified mediators
    """
    if ax is None:
        ax = plt.gca()
        
    if proteins_to_plot is not None:
        # Filter to include only specified proteins
        sig_mediators = results['full_results'].copy()
        sig_mediators = sig_mediators[sig_mediators['Protein'].isin(proteins_to_plot)]
        
        # Ensure the proteins are in the same order as proteins_to_plot
        sig_mediators['Protein'] = pd.Categorical(
            sig_mediators['Protein'], categories=proteins_to_plot, ordered=True
        )
        sig_mediators = sig_mediators.sort_values('Protein')   
    else:
        # If no specific proteins provided, sort by absolute indirect effect
        sig_mediators = results['significant_mediators'].copy()
    
    if top_n is None:
        top_n = 5
        
    sig_mediators['Abs_Indirect_Effect'] = abs(sig_mediators['Indirect_Effect'])
    sig_mediators = sig_mediators.nlargest(top_n, 'Abs_Indirect_Effect')
    sig_mediators = sig_mediators.drop('Abs_Indirect_Effect', axis=1)
        
    proteins_to_plot = sig_mediators['Protein'].tolist()
    colors = plt.cm.viridis(np.linspace(0, 1, len(proteins_to_plot)))

    
    for i, protein in enumerate(proteins_to_plot):
        # Get bootstrap samples
        bootstrap_samples = results['bootstrap_distributions'].get(protein)
        
        if bootstrap_samples is None:
            continue  # Skip if no bootstrap samples for this protein

        protein_label = seqid_to_target[protein]
        
        # Create density plot with different colors
        sns.kdeplot(
            data=bootstrap_samples,
            ax=ax,
            fill=True,
            alpha=0.3,
            color=colors[i],
            label=protein_label
        )
        
        # Add vertical lines for CI
        protein_results = sig_mediators[
            sig_mediators['Protein'] == protein
        ].iloc[0]
        
        ax.axvline(protein_results['Indirect_Effect'], color=colors[i], alpha=0.8)
    
    # Customize plot
    if title:
        ax.set_title('Bootstrap Distributions')
    ax.set_xlabel('Indirect Effect')
    ax.set_ylabel('Density')
    ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    

def plot_sensitivity(results, proteins_to_plot=None, ax=None, top_n = None, title=True):
    """
    Create scatter plot of E-values vs Robustness Values
    """
    if ax is None:
        ax = plt.gca()
    
    if proteins_to_plot is not None:
        # Filter to include only specified proteins
        sig_mediators = results['full_results'].copy()
        sig_mediators = sig_mediators[sig_mediators['Protein'].isin(proteins_to_plot)]
    else:
        # If no specific proteins provided, sort by absolute indirect effect
        sig_mediators = results['significant_mediators'].copy()
        
    if top_n is None:
        top_n = 20
    
    sig_mediators['Abs_Indirect_Effect'] = abs(sig_mediators['Indirect_Effect'])
    sig_mediators = sig_mediators.nlargest(top_n, 'Abs_Indirect_Effect')
    sig_mediators = sig_mediators.drop('Abs_Indirect_Effect', axis=1)
    # Create scatter plot
    scatter = ax.scatter(
        sig_mediators['E_Value'],
        sig_mediators['Robustness_Value'],
        c=abs(sig_mediators['Indirect_Effect']),
        cmap='viridis',
        alpha=0.6
    )
    
    sig_mediators.loc[:, 'Abs_Indirect_Effect'] = abs(sig_mediators['Indirect_Effect'])
    
    # Collect texts for adjustText
    label_mediators = sig_mediators.nlargest(14, 'Abs_Indirect_Effect')
    
    # Collect text annotations for top proteins
    texts = add_protein_annotations(ax, label_mediators)
    
    # Adjust text to minimize overlaps
    adjust_text(
        texts,
        # Allow movement in both x and y directions
        only_move={'points': 'none', 'texts': 'xy'},
        # Increase the expansion around texts and points
        expand_text=(2.5, 2.5),
   
        # Adjust the force of repulsion between texts and points
        force_text=(2.5, 2.5),
        
        # Optionally, limit the maximum movement
        # lim=100,
        # Arrow properties for labels moved away from points
        arrowprops=dict(arrowstyle='-', color='gray', lw=0.5),
        ax=ax
    )

    
    # Add reference lines
    ax.axhline(y=2, color='r', linestyle='--', alpha=0.3)  # Robustness threshold
    
    # Customize plot
    ax.set_xlabel('E-Value')
    ax.set_ylabel('Robustness Value')
    if title:
        ax.set_title('Sensitivity Analysis')
    # Expand x and y limits slightly for better visual spacing
    x_min, x_max = ax.get_xlim()
    y_min, y_max = ax.get_ylim()

    # Adjust by adding a margin (e.g., 10% of the range)
    x_margin = (x_max - x_min) * 0.1
    y_margin = (y_max - y_min) * 0.1

    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    ax.set_ylim(y_min - y_margin, y_max + y_margin)

    # Add colorbar
    plt.colorbar(scatter, ax=ax, label='|Indirect Effect|')


def load_mediation_results(cohort = 'ucsf', disease = 'typical_discovery', technology = 'elisa'):
    # Load the environment from the file
    results_path = _repo_root / 'Results' / 'mediation' / 'data' / f'mediation_results_{cohort}_{disease}_{technology}_dictionary.pkl'
    
    mediation_results_dictionary = safe_pickle_load(results_path)
    
    return mediation_results_dictionary


def visualize_mediators(mediation_results_dictionary, biomarker = None, proteins_to_plot = None, cohort = 'Typical Aging Exploratory'):

    # Load Data
    results_biomarker = mediation_results_dictionary[biomarker]
    
    # Create a figure with three subplots
    fig = plt.figure(figsize=(20, 8))
    
    # Create grid for different sized subplots
    gs = fig.add_gridspec(2, 2)
    
    # Forest plot (takes up left half)
    ax1 = fig.add_subplot(gs[:, 0])
    plot_forest(results_biomarker, proteins_to_plot=proteins_to_plot, ax=ax1)
    
    # Bootstrap plot (top right)
    ax2 = fig.add_subplot(gs[0, 1])
    plot_bootstrap(results_biomarker, proteins_to_plot=proteins_to_plot, ax=ax2)
    
    # Sensitivity plot (bottom right)
    ax3 = fig.add_subplot(gs[1, 1])
    plot_sensitivity(results_biomarker, proteins_to_plot=proteins_to_plot, ax=ax3)
    
    plt.suptitle(f"""Mediators of Fibrinogen / {biomarker} Association
    {cohort} Discovery""", fontsize = 25)
    
    plt.tight_layout()
    
    plt.show()

    # Filter significant mediators to include only the specific markers
    sig_mediators = results_biomarker['significant_mediators']
    
    
    # Select the desired columns, including 95% confidence intervals
    desired_columns = [
        'Protein',
        'Indirect_Effect',
        'CI_Lower',
        'CI_Upper',
        'E_Value',
        'Robustness_Value'
    ]
    
    # Display the results
    if proteins_to_plot:
        mask = sig_mediators['Protein'].isin(proteins_to_plot)
        display_df = (sig_mediators.loc[mask, desired_columns].sort_values('Indirect_Effect', ascending = False).head(15))
    else:
        display_df = (sig_mediators.loc[:, desired_columns].sort_values('Indirect_Effect', ascending = False).head(15))
    #dfi.export(
     #   display_df.style.set_caption(f"{cohort} - Fibrinogen - {biomarker}"),
     #   f'../../Results/figures/main_figures/Supplemental Table 2 - {cohort} - Fibrinogen - Mediators - {biomarker}.png',
     #   table_conversion='matplotlib'
    #)

def analyze_mediator_overlap(results_dict):
    """
    Analyzes the overlap between mediators across four dependent variables,
    generates a Venn diagram, and returns information about overlapping proteins.
    """
    try:
        # Try importing from the installed venny4py package
        from venny4py.venny4py import venny4py
    except ImportError:
        # Fall back to local venn4py_mod if package not installed
        # This should work since venn4py_mod is loaded via %run in the notebook
        pass
    import matplotlib.pyplot as plt
    from collections import Counter
    import pandas as pd
    
    # Parse results dictionary
    dependent_vars = list(results_dict.keys())
    
    # Create sets of significant mediators for each analysis
    # Skip NDG-S / Neurodegeneration Score (composite measure, not individual biomarker)
    skip_vars = {'NDG-S', 'Neurodegeneration Score'}
    mediator_sets = {}
    for var in dependent_vars:
        if var in skip_vars:
            continue
        mediator_sets[var] = set(results_dict[var]['significant_mediators']['Protein'])
    
    # Combine all mediators for counting
    all_mediators = []
    for mediators in mediator_sets.values():
        all_mediators.extend(list(mediators))
    
    # Count occurrences
    mediator_counts = Counter(all_mediators)
    
    # Create a DataFrame of mediator occurrences
    mediator_occurrence_df = pd.DataFrame.from_dict(mediator_counts, orient='index', columns=['Count'])
    mediator_occurrence_df.index.name = 'Protein'
    mediator_occurrence_df = mediator_occurrence_df.sort_values('Count', ascending=False)
    
    # Find proteins common to all four groups
    common_proteins = list(set.intersection(*mediator_sets.values()))
    
    # Create figure with specific size
    fig, ax = plt.subplots(figsize=(6, 6))
    
    # Create and customize Venn diagram
    venny4py(
        sets=mediator_sets,
        asax=ax,
        colors='bgrc',  # Colors for sets (default color scheme)
        legend_cols=4,  # Number of legend columns
        edge_color='black',  # Edge color (singular, not plural)
        line_width=2,  # Line width
        size=5  # Approx. figure size
    )
    
    return fig, mediator_occurrence_df, common_proteins


def visualize_mediators_all(cohort='ucsf',
                           disease='typical',
                           technology='elisa',
                           proteins_to_plot=None,
                            close = True
                           ):
    
    # Create a 5x3 subplot figure with adjusted gridspec for forest plots
    fig = plt.figure(figsize=(24, 20))
    gs = fig.add_gridspec(4, 3, height_ratios=[1, 1, 1, 1], width_ratios=[1, 1, 1])
    plt.subplots_adjust(top=0.95, bottom=0.05, hspace=0.4, wspace=0.3)
    mediation_results_dictionary = load_mediation_results(cohort=cohort, disease=disease, technology=technology)
    
    # List of dependent variables and their mediation results
    dependent_variables = [
        {'name': 'pTau', 'mediation_result': mediation_results_dictionary['pTau']},
        {'name': 'GAP43', 'mediation_result': mediation_results_dictionary['GAP43']},
        {'name': 'NG36', 'mediation_result': mediation_results_dictionary['NG36']},
        {'name': 'SNAP25', 'mediation_result': mediation_results_dictionary['SNAP25']}
    ]
    
    # Define labels for subplots
    labels = [chr(65 + i) for i in range(13)]  # Labels from 'A' to 'M'
    label_idx = 0
    
    # Iterate over dependent variables to create subplots
    for i, dep_var in enumerate(dependent_variables):
        # Forest plot (left column, spans two rows)
        ax1 = fig.add_subplot(gs[i, 0])
        plot_forest(dep_var['mediation_result'], proteins_to_plot, ax=ax1)
        ax1.set_title(f"Forest Plot ({dep_var['name']})")
        ax1.text(
            -0.05, 1.10, f"{labels[label_idx]})",
            transform=ax1.transAxes,
            fontsize=16,
            va='top',
            ha='right'
        )
        label_idx += 1
        
        # Bootstrap plot (middle column)
        ax2 = fig.add_subplot(gs[i, 1])
        plot_bootstrap(dep_var['mediation_result'], proteins_to_plot, ax=ax2)
        ax2.set_title(f"Bootstrap Plot ({dep_var['name']})")
        ax2.text(
            -0.05, 1.10, f"{labels[label_idx]})",
            transform=ax2.transAxes,
            fontsize=16,
            va='top',
            ha='right'
        )
        label_idx += 1
        
        # Sensitivity plot (right column)
        ax3 = fig.add_subplot(gs[i, 2])
        plot_sensitivity(dep_var['mediation_result'], proteins_to_plot, ax=ax3)
        ax3.set_title(f"Sensitivity Plot ({dep_var['name']})")
        ax3.text(
            -0.05, 1.10, f"{labels[label_idx]})",
            transform=ax3.transAxes,
            fontsize=16,
            va='top',
            ha='right'
        )
        label_idx += 1
    
    # Add Venn diagram of mediator overlap
    venn_fig, mediator_df, common_proteins = analyze_mediator_overlap(mediation_results_dictionary)
    
    # Print summary information
    
    print("\nProteins found in all four groups:")
    string = ""
    for protein in common_proteins:
        string = string + (f"'{protein}',")
    print(string)
    
    # Save the Venn diagram figure
    plt.figure(venn_fig.number)
    
    # Add 'M)' label in the top-left corner if it's not already there
    ax = venn_fig.axes[0]
    ax.text(
        -0.05, 1.10,  # Position
        'A)',  # Label text
        transform=ax.transAxes,
        fontsize=16,
        va='top',
        ha='right'
    )
    plt.tight_layout()
    
    # Create output directory if it doesn't exist
    output_dir = _repo_root / 'Results' / 'mediation' / 'figures' / 'main_figures'
    output_dir.mkdir(parents=True, exist_ok=True)
    
    plt.savefig(output_dir / f'Figure 3 - A - Fibrinogen Mediators - {cohort} - {technology}.svg')
    plt.savefig(output_dir / f'Figure 3 - A - Fibrinogen Mediators - {cohort} - {technology}.png', dpi=600)
    
    # Set the overall title for the main figure
    plt.figure(fig.number)
    plt.tight_layout(rect=[0, 0.03, 1, 0.95])  # Adjust layout to accommodate suptitle
    
    # Save the main figure
    # plt.savefig(f'../../Results/mediation/figures/main_figures/Figure 3 - Combined - Fibrinogen Mediators - {cohort} - {technology}.svg')
    # plt.savefig(f'../../Results/mediation/figures/main_figures/Figure 3 - Combined - Fibrinogen Mediators - {cohort} - {technology}.png', dpi=600)
    
    # Show both figures
    plt.figure(fig.number)
    if close:
        plt.figure(fig.number)
        plt.close()
        
        plt.figure(venn_fig.number)
        plt.close()
    else:
        plt.figure(fig.number)
        plt.show()
        
        plt.figure(venn_fig.number)
        plt.show()
    return fig, venn_fig, mediator_df, common_proteins