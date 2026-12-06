import pandas as pd
import gseapy as gp
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.cm as cm
import seaborn as sns
import textwrap
import dataframe_image as dfi
import regex as re
from statsmodels.stats.multitest import multipletests
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

# Get available libraries (cached to avoid repeated API calls)
_available_libraries = None

def get_available_libraries(verbose=False):
    """Get available Enrichr libraries, optionally printing relevant ones."""
    global _available_libraries
    if _available_libraries is None:
        _available_libraries = gp.get_library_name()
    
    if verbose:
        for name in np.sort(_available_libraries):
            if 'GO_' in name and '2025' in name:
                print(name)
            elif 'Syn' in name:
                print(name)
            elif 'Jensen' in name and '2025' in name:
                print(name)
            elif 'Wiki' in name and 'Human' in name and '2024' in name:
                print(name)
            elif 'Reactome' in name and '2024' in name:
                print(name)
            elif 'HDSigDB' in name and 'Human' in name:
                print(name)
    
    return _available_libraries

# Define pathway libraries
libraries = '''
GO_Biological_Process_2025
GO_Cellular_Component_2025
GO_Molecular_Function_2025
Jensen_DISEASES_Curated_2025
Jensen_DISEASES_Experimental_2025
Reactome_Pathways_2024
SynGO_2024
WikiPathways_2024_Human'''

libraries = list((libraries.split('\n')[1:]))

# Gene set to clean library mapping
gene_set_to_clean_library = {
    'HDSigDB_Human_2021': 'HDSigDB (Human; 2021)',
    "WikiPathways_2024_Human": "WikiPathways (Human; 2024)",
    "Reactome_Pathways_2024": "Reactome (2024)",
    "Jensen_DISEASES_Experimental_2025": "Jensen (Diseases Experimental; 2025)",
    "Jensen_DISEASES_Curated_2025": "Jensen (Diseases Curated; 2025)",
    "SynGO_2024": "SynGO (2024)",
    "GO_Molecular_Function_2025": "GO Molecular Function (2025)",
    "GO_Cellular_Component_2025": "GO Cellular Component (2025)",
    "GO_Biological_Process_2025": "GO Biological Process (2025)",
}

# Note: thematic_groups_granular will be passed as parameter to functions

# No background genes for simple WGCNA analysis
background_genes = []

def AggregatePathway(enr_results, analysis='Complete', alpha=0.05, p_val_col = 'Adjusted P-value', thematic_groups_granular=None):
    """Aggregate and process pathway results"""
    # Filter by adjusted p-value threshold - use .copy() to avoid SettingWithCopyWarning
    filtered_df = enr_results.results[enr_results.results[p_val_col] < alpha].copy()
    
    if filtered_df.empty:
        print(f"No significant pathways found with alpha={alpha}")
        return pd.DataFrame()
    
    # Function to clean terms for thematic grouping
    def clean_term(term):
        # Remove any text in parentheses
        term = re.sub(r"\(.*?\)", "", term)
        # Remove anything after a colon, including the two letters before it
        term = re.sub(r"\b\w{2}:\d+.*", "", term)
        # Remove anything after 'Wp'
        term = re.sub(r"(?:WP|Wp).*", "", term)
        term = re.sub(r"(?:Pmid|PMID).*", "", term)
        # Remove trailing whitespace
        term = term.strip()
        # Capitalize each word
        return term.title()
    
    # Apply the cleaning function to the 'Term' column
    filtered_df['Cleaned Term'] = filtered_df.loc[:, 'Term'].apply(clean_term)
    
    # Add thematic grouping column based on the refined mapping
    def assign_thematic_group(term):
        if thematic_groups_granular:  # Only if thematic groups are provided
            for group, terms in thematic_groups_granular.items():
                if term in terms:
                    return group
        return term
    
    # Update the thematic grouping column
    filtered_df["Thematic Group"] = filtered_df["Cleaned Term"].apply(assign_thematic_group)
    
    # Map library names
    filtered_df['Library'] = filtered_df['Gene_set'].replace(gene_set_to_clean_library)
    
    # Create output directory if it doesn't exist
    import os
    from pathlib import Path
    
    # Get repository root (5 levels up from this file: pathways->python->helpers->scripts->Analysis->repo_root)
    repo_root = Path(__file__).resolve().parents[5]
    output_dir = repo_root / "Results" / "pathways" / "data" / analysis
    os.makedirs(output_dir, exist_ok=True)
    
    return filtered_df

def run_enrichr_analysis(gene_list, gene_sets=libraries, background_genes=background_genes, analysis_name="Complete"):
    """Run Enrichr analysis on gene list
    
    Runs each library separately to avoid gseapy bug where results get duplicated
    across all libraries when using custom background genes.
    """
    
    # Clean gene list - remove empty strings and NaN values
    gene_list_clean = [str(gene) for gene in gene_list if gene and str(gene) != 'nan' and str(gene) != '']
    
    print(f"Running enrichment analysis on {len(gene_list_clean)} genes")
    
    if len(gene_list_clean) == 0:
        print("No valid genes provided for analysis")
        return None
    
    # Ensure gene_sets is a list
    if isinstance(gene_sets, str):
        gene_sets = [gene_sets]
    
    # Run each library separately to avoid duplication bug
    all_results = []
    for gene_set in gene_sets:
        try:
            enr = gp.enrichr(
                gene_list=gene_list_clean,
                gene_sets=gene_set,  # Single library at a time
                organism='human',
                background=background_genes if background_genes else None,
                outdir=None,
                cutoff=1
            )
            if enr is not None and not enr.results.empty:
                all_results.append(enr.results)
                print(f"  {gene_set}: {len(enr.results)} terms")
        except Exception as e:
            print(f"  Warning: {gene_set} failed: {e}")
            continue
    
    if not all_results:
        print("No results from any library")
        return None
    
    # Combine all results
    combined_results = pd.concat(all_results, ignore_index=True)
    
    # CRITICAL: Re-calculate adjusted p-values across ALL combined results
    # The original adjusted p-values were computed within each library separately,
    # which makes them incomparable across libraries. We need to re-adjust
    # across the full set of tests for valid cross-library comparisons.
    
    # Store original library-specific adjusted p-values for reference
    combined_results['Library_Adjusted_P-value'] = combined_results['Adjusted P-value'].copy()
    
    # Re-calculate adjusted p-values using Benjamini-Hochberg across all results
    from statsmodels.stats.multitest import multipletests
    
    # Only adjust non-NaN p-values
    valid_pvals = combined_results['P-value'].notna()
    if valid_pvals.sum() > 0:
        _, adjusted_pvals, _, _ = multipletests(
            combined_results.loc[valid_pvals, 'P-value'].values,
            method='fdr_bh',
            alpha=0.05
        )
        combined_results.loc[valid_pvals, 'Adjusted P-value'] = adjusted_pvals
        
        print(f"\n   Re-calculated adjusted p-values across {len(combined_results)} total terms")
        print(f"      (Original library-specific values preserved in 'Library_Adjusted_P-value')")
    
    # Create a mock enrichr result object with combined results
    class CombinedEnrichrResult:
        def __init__(self, results_df):
            self.results = results_df
    
    return CombinedEnrichrResult(combined_results)

def RunPathway(gene_list, gene_sets=libraries, background_genes=background_genes, analysis_name="Complete",
               top_n=13, width=24, height=20, alpha=0.05, fig_n="4", fig_l="A", 
               thematic_groups_granular=None, use_adjusted_pvalue=True, 
               supplementary_table_num=None, save_supplementary=True):
    """
    Run pathway analysis for WGCNA module genes
    """
    
    # Compute EnrichR Result
    enr_result = run_enrichr_analysis(gene_list, gene_sets=gene_sets, 
                                    background_genes=background_genes, analysis_name=analysis_name)
    
    if enr_result is None:
        print("Enrichment analysis failed")
        return None, None
    
    # Determine which p-value type to use
    if use_adjusted_pvalue:
        p_value_column = 'Adjusted P-value'
        log_p_column = '-log(adjusted p-value)'
        x_label = '$-\log_{10}(\mathrm{adjusted}\ P\mathrm{-value})$'
    else:
        p_value_column = 'P-value'
        log_p_column = '-log(p-value)'
        x_label = '$-\log_{10}(P\mathrm{-value})$'
        
    # Load Data
    data = AggregatePathway(enr_result, analysis=analysis_name, alpha=alpha, p_val_col = p_value_column, thematic_groups_granular=thematic_groups_granular)
    
    if data.empty:
        print(f"No significant pathways found for {analysis_name}")
        return pd.DataFrame(), enr_result
    
    # Calculate -log p-values for both adjusted and non-adjusted
    # Replace 0 p-values with a small number to avoid -inf from log10(0)
    min_pval = 1e-300
    data['-log(adjusted p-value)'] = -1 * np.log10(data['Adjusted P-value'].clip(lower=min_pval))
    data['-log(p-value)'] = -1 * np.log10(data['P-value'].clip(lower=min_pval))
    
    
        
    print(p_value_column)
    print(log_p_column)
    
    # Get top pathways based on selected p-value type
    top_per_group = data.loc[data.groupby('Thematic Group')[p_value_column].idxmin()]
    top_groups = top_per_group.nlargest(top_n, log_p_column)['Thematic Group'].unique()
    
    # Filter data (always use adjusted p-value for filtering significance)
    
    filtered_data = data[
        (data['Thematic Group'].isin(top_groups)) & 
        (data[p_value_column] < alpha)
    ]
    
    if filtered_data.empty:
        print(f"No pathways passed filtering for {analysis_name}")
        return data, enr_result
    
    # Calculate gene counts for color mapping
    print("Available columns:", data.columns.tolist())
    
    if 'Genes' in data.columns:
        # Count genes in 'Genes' column (semicolon-separated)
        data['Gene_Count'] = data['Genes'].apply(lambda x: len(str(x).split(';')) if pd.notna(x) and str(x) != '' else 1)
        filtered_data['Gene_Count'] = filtered_data['Genes'].apply(lambda x: len(str(x).split(';')) if pd.notna(x) and str(x) != '' else 1)
    elif 'Overlap' in data.columns:
        # Fallback to 'Overlap' column format (e.g., "5/100")
        data['Gene_Count'] = data['Overlap'].apply(lambda x: int(x.split('/')[0]) if '/' in str(x) else 1)
        filtered_data['Gene_Count'] = filtered_data['Overlap'].apply(lambda x: int(x.split('/')[0]) if '/' in str(x) else 1)
    else:
        # Default fallback
        filtered_data['Gene_Count'] = 1
    
    # Create custom colormap
    colors = ['#ffffff', '#9f89c1']  # white to purple
    n_bins = 256
    cmap = mcolors.LinearSegmentedColormap.from_list('white_to_purple', colors, N=n_bins)
    
    # Set normalization based on gene counts
    min_genes = 0
    max_genes = filtered_data['Gene_Count'].max()
    norm = mcolors.Normalize(vmin=min_genes, vmax=max_genes)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(width, height))
    
    # Group and sort data
    grouped = filtered_data.groupby('Thematic Group')
    group_max_significance = filtered_data.groupby('Thematic Group')[log_p_column].max()
    ordered_groups = group_max_significance.sort_values().index
    
    y_positions = {}
    for i, group in enumerate(ordered_groups):
        y_positions[group] = i
    
    # Plot pathways
    for group_name, group_data in grouped:
        if group_name not in top_groups:
            continue
        
        sorted_paths = group_data.sort_values(log_p_column, ascending=False)
        y_pos = y_positions[group_name]
        
        for i, (_, row) in enumerate(sorted_paths.iterrows()):
            ax.barh(
                y_pos, 
                row[log_p_column],
                color=cmap(norm(row['Gene_Count'])),
                alpha=max(0.1, .9 - i*0.1),
                edgecolor='black',
                linewidth=0.5,
                height=max(.1, 0.9 - i*0.2)
            )
    
    # Set labels
    ax.set_yticks(list(y_positions.values()))
    ax.set_yticklabels([textwrap.fill(group, width=35) for group in y_positions.keys()])
    
    # Customize plot
    if "Module" in analysis_name:
        title_suffix = "Genes"
        if use_adjusted_pvalue:
            title_suffix += " (Adjusted P-values)"
        else:
            title_suffix += " (Raw P-values)"
        ax.set_title(f'Pathway Analysis - {analysis_name} {title_suffix}', fontsize=16, fontweight='bold', pad=20)
    else:
        title_suffix = ""
        if use_adjusted_pvalue:
            title_suffix = " (Adjusted P-values)"
        else:
            title_suffix = " (Raw P-values)"
        ax.set_title(f'Pathway Analysis - {analysis_name}{title_suffix}', fontsize=16, fontweight='bold', pad=20)
    
    ax.set_xlabel(x_label, fontsize=16, fontweight='bold')
    
    # Add color bar
    sm = cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax)
    cbar.set_label('Number of Genes', fontsize=16, fontweight='bold')
    
    # Styling
    ax.grid(axis='x', linestyle='--', alpha=0.6)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#f8f9fa')
    
    # Save plot
    plt.tight_layout()
    
    # Create output directories if they don't exist
    import os
    from pathlib import Path
    
    # Get repository root (5 levels up from this file: pathways->python->helpers->scripts->Analysis->repo_root)
    repo_root = Path(__file__).resolve().parents[5]
    pathways_fig_dir = repo_root / "Results" / "pathways" / "Figures"
    main_fig_dir = repo_root / "Results" / "Figures" / "Main"
    
    os.makedirs(pathways_fig_dir, exist_ok=True)
    os.makedirs(main_fig_dir, exist_ok=True)
    
    # Add p-value type to filename
    pvalue_suffix = "AdjP" if use_adjusted_pvalue else "RawP"
    
    # Save to pathways directory
    filepath_pathways = pathways_fig_dir / f"Figure {fig_n} - {fig_l} - Pathways - {analysis_name} - {pvalue_suffix}"
    plt.savefig(f'{filepath_pathways}.png', dpi=600, bbox_inches='tight')
    plt.savefig(f'{filepath_pathways}.svg', bbox_inches='tight')
    
    # Save to main figures directory
    filepath_main = main_fig_dir / f"Figure {fig_n} - {fig_l} - Pathway Analysis - {analysis_name}"
    plt.savefig(f'{filepath_main}.png', dpi=600, bbox_inches='tight')
    plt.savefig(f'{filepath_main}.svg', bbox_inches='tight')
    
    print(f"Saved figure to: {filepath_main}.png")
    print(f"Saved figure to: {filepath_main}.svg")
    
    plt.show()
    
    # Create summary table (always sort by adjusted p-value for consistency)
    display_df = data.sort_values('Adjusted P-value').loc[:,['Term','Adjusted P-value','P-value','Thematic Group']].head(20)
    
    # Export supplementary table to Excel
    if save_supplementary:
        try:
            from pathlib import Path
            repo_root = Path(__file__).resolve().parents[5]
            table_dir = repo_root / "Results" / "Tables" / "Supplementary"
            os.makedirs(table_dir, exist_ok=True)
            
            # Prepare full results for export
            export_df = data.sort_values('Adjusted P-value').copy()
            # Include both global and library-specific adjusted p-values for transparency
            export_cols = ['Term', 'Gene_set', 'Library', 'P-value', 'Adjusted P-value', 
                          'Library_Adjusted_P-value', 'Odds Ratio', 'Combined Score', 
                          'Genes', 'Thematic Group']
            export_cols = [c for c in export_cols if c in export_df.columns]
            export_df = export_df[export_cols]
            
            # Rename columns for clarity in export
            col_renames = {
                'Adjusted P-value': 'Global_Adjusted_P-value (FDR across all libraries)',
                'Library_Adjusted_P-value': 'Library_Adjusted_P-value (FDR within library)'
            }
            export_df = export_df.rename(columns={k: v for k, v in col_renames.items() if k in export_df.columns})
            
            # Determine table name
            if supplementary_table_num:
                table_name = f"Supplementary Table {supplementary_table_num} - Pathway Analysis - {analysis_name}.xlsx"
            else:
                table_name = f"Supplementary Table - Pathway Analysis - {analysis_name}.xlsx"
            
            table_path = table_dir / table_name
            
            with pd.ExcelWriter(table_path, engine='openpyxl') as writer:
                export_df.to_excel(writer, sheet_name='All Pathways', index=False)
                display_df.to_excel(writer, sheet_name='Top 20', index=False)
            
            print(f"Saved supplementary table to: {table_path}")
            
        except Exception as e:
            print(f"Could not export supplementary table: {e}")
    
    # Also export PNG table for quick reference
    try:
        from pathlib import Path
        repo_root = Path(__file__).resolve().parents[5]
        png_table_dir = repo_root / "Results" / "pathways" / "data"
        
        table_suffix = "AdjP" if use_adjusted_pvalue else "RawP"
        table_path = png_table_dir / f'Supplemental Table - Pathway Analysis - {analysis_name} - {table_suffix}.png'
        dfi.export(
            display_df.style.set_caption(f"Pathway Analysis - {analysis_name} ({table_suffix})"),
            str(table_path),
            table_conversion='matplotlib'
        )
    except Exception as e:
        print(f"Could not export PNG table: {e}")
    
    return display_df, enr_result


def save_combined_supplementary_table(positive_data, negative_data, table_num=23, 
                                       analysis_name="Pathway Enrichment Analysis"):
    """
    Save combined pathway results for positive and negative mediators to a single Excel file.
    """
    import os
    from pathlib import Path
    
    repo_root = Path(__file__).resolve().parents[5]
    table_dir = repo_root / "Results" / "Tables" / "Supplementary"
    os.makedirs(table_dir, exist_ok=True)
    
    # Prepare export columns
    export_cols = ['Term', 'Gene_set', 'Library', 'P-value', 'Adjusted P-value', 
                  'Odds Ratio', 'Combined Score', 'Genes', 'Thematic Group']
    
    # Process positive data
    pos_df = positive_data.sort_values('Adjusted P-value').copy()
    pos_cols = [c for c in export_cols if c in pos_df.columns]
    pos_df = pos_df[pos_cols]
    pos_df.insert(0, 'Direction', 'Positive')
    
    # Process negative data  
    neg_df = negative_data.sort_values('Adjusted P-value').copy()
    neg_cols = [c for c in export_cols if c in neg_df.columns]
    neg_df = neg_df[neg_cols]
    neg_df.insert(0, 'Direction', 'Negative')
    
    # Combined dataframe
    combined_df = pd.concat([pos_df, neg_df], ignore_index=True)
    
    # Create summary tables (top 20 each)
    pos_summary = pos_df.head(20).copy()
    neg_summary = neg_df.head(20).copy()
    
    # Save to Excel with multiple sheets
    table_path = table_dir / f"Supplementary Table {table_num} - {analysis_name}.xlsx"
    
    with pd.ExcelWriter(table_path, engine='openpyxl') as writer:
        # Combined sheet
        combined_df.to_excel(writer, sheet_name='All Pathways', index=False)
        
        # Separate sheets for each direction
        pos_df.to_excel(writer, sheet_name='Positive Mediators', index=False)
        neg_df.to_excel(writer, sheet_name='Negative Mediators', index=False)
        
        # Summary sheets
        pos_summary.to_excel(writer, sheet_name='Positive Top 20', index=False)
        neg_summary.to_excel(writer, sheet_name='Negative Top 20', index=False)
    
    print(f"Saved combined supplementary table to: {table_path}")
    print(f"  - All Pathways: {len(combined_df)} rows")
    print(f"  - Positive Mediators: {len(pos_df)} pathways")
    print(f"  - Negative Mediators: {len(neg_df)} pathways")
    
    return table_path


def somascan_background_genes(seqid_to_target):
    """Every gene symbol on the SomaScan panel (multi-gene targets split on '|'), for Enrichr backgrounds."""
    return sorted({g.strip() for target in set(seqid_to_target.values()) if isinstance(target, str)
                   for g in target.split("|") if g.strip()})
