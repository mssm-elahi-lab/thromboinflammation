import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap
import os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()

def CalculatePercentMediation(df_dict, validated_proteins, seqid_to_target=None, cap_at_100=True):
    """
    Calculate percent mediation for validated proteins across all cohorts.
    
    Uses the pre-calculated Proportion_Mediated from mediation analysis, which is
    computed as: indirect_effect / total_effect (where total = direct + indirect).
    
    Note: Percent mediation can exceed 100% in cases of "inconsistent mediation" 
    (suppression) where direct and indirect effects have opposite signs. This is
    statistically valid but can be confusing. Set cap_at_100=True to cap values.
    """
    if seqid_to_target is None:
        try:
            from helper_mediation_validation import LoadDictionary
            seqid_to_target = LoadDictionary()
        except:
            seqid_to_target = {}
    
    # Get cohort names
    cohort_names = list(df_dict.keys())
    
    # Create matrix for percent mediation
    percent_mediation_data = []
    
    for protein in validated_proteins:
        row_data = {'Protein_SeqId': protein, 'Gene_Name': seqid_to_target.get(protein, protein)}
        
        for cohort_name in cohort_names:
            cohort_df = df_dict[cohort_name]
            
            # Check if protein is in index or in 'Protein' column
            if 'Protein' in cohort_df.columns:
                protein_mask = cohort_df['Protein'] == protein
                protein_in_df = protein_mask.any()
            else:
                protein_in_df = protein in cohort_df.index
                protein_mask = None
            
            if protein_in_df:
                # Use pre-calculated Proportion_Mediated if available
                if 'Proportion_Mediated' in cohort_df.columns:
                    if protein_mask is not None:
                        prop_mediated = cohort_df.loc[protein_mask, 'Proportion_Mediated'].iloc[0]
                    else:
                        prop_mediated = cohort_df.at[protein, 'Proportion_Mediated']
                    if pd.notna(prop_mediated):
                        percent = abs(prop_mediated) * 100  # Use absolute value
                    else:
                        percent = np.nan
                else:
                    # Fallback: calculate from indirect/total
                    indirect = cohort_df.at[protein, 'Indirect_Effect']
                    total = cohort_df.at[protein, 'Total_Effect']
                    if pd.notna(total) and total != 0:
                        percent = abs(indirect / total) * 100
                    else:
                        percent = np.nan
                
                # Cap at 100% if requested (for clearer interpretation)
                if cap_at_100 and pd.notna(percent) and percent > 100:
                    percent = 100.0
                
                row_data[cohort_name] = percent
            else:
                row_data[cohort_name] = np.nan
        
        percent_mediation_data.append(row_data)
    
    percent_mediation_df = pd.DataFrame(percent_mediation_data)
    
    return percent_mediation_df


def PlotPercentMediationHeatmap(percent_mediation_df, save_path, figsize=(12, 20), 
                                 manuscript_figures_dir=None):
    """
    Create heatmap of percent mediation across cohorts.
    Uses white to green (#00c697) colormap from 0-100%.
    """
    # Prepare data for heatmap
    cohort_cols = [col for col in percent_mediation_df.columns if col not in ['Protein_SeqId', 'Gene_Name']]
    heatmap_data = percent_mediation_df[['Gene_Name'] + cohort_cols].set_index('Gene_Name')
    
    # Sort by discovery cohort (first column) percent mediation
    discovery_col = cohort_cols[0]
    heatmap_data = heatmap_data.sort_values(by=discovery_col, ascending=True)
    
    # Create custom white-to-green colormap (matching R min-max heatmap)
    colors = ['white', '#00c697']
    n_bins = 100
    cmap = LinearSegmentedColormap.from_list('white_green', colors, N=n_bins)
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create heatmap with fixed 0-100% range
    sns.heatmap(
        heatmap_data,
        cmap=cmap,
        vmin=0,
        vmax=100,
        cbar=True,
        cbar_kws={'label': 'Percent Mediation (%)', 'shrink': 0.8},
        linewidths=0.5,
        linecolor='lightgray',
        ax=ax,
        square=False,
        xticklabels=True,
        yticklabels=True,
        fmt='.1f',
        annot=False
    )
    
    # Styling
    ax.set_xlabel('Cohort', fontsize=16, fontweight='bold')
    ax.set_ylabel('Protein (Gene Name)', fontsize=16, fontweight='bold')
    ax.set_title('Percent Mediation of Fibrinogen → Neurodegeneration\nAcross Validated Protein Mediators', 
                 fontsize=18, fontweight='bold', pad=20)
    
    # Rotate x-axis labels
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=14)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=10)
    
    plt.tight_layout()
    
    # Save figure
    output_dir = os.path.dirname(save_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
    fig.savefig(f'{save_path}.svg', bbox_inches='tight')
    
    # Also save to manuscript Extended Data Figures directory if provided
    if manuscript_figures_dir:
        os.makedirs(manuscript_figures_dir, exist_ok=True)
        manuscript_path = os.path.join(manuscript_figures_dir, 'Extended Data Figure 10 - A - Percent Mediation Heatmap')
        fig.savefig(f'{manuscript_path}.png', dpi=600, bbox_inches='tight')
        fig.savefig(f'{manuscript_path}.svg', bbox_inches='tight')
        print(f"Saved: {manuscript_path}.png")
    
    return fig


def AnalyzeSOMAmerCounts(validated_proteins, seqid_to_target=None, use_all_somamers=False):
    """
    Analyze how many SOMAmers (SeqIds) map to each gene name.
    """
    if seqid_to_target is None:
        try:
            from helper_mediation_validation import LoadDictionary
            seqid_to_target = LoadDictionary()
        except:
            seqid_to_target = {}
    
    # Determine which proteins to analyze
    if use_all_somamers:
        # Get unique gene names from validated proteins
        validated_gene_names = set()
        for seqid in validated_proteins:
            gene_name = seqid_to_target.get(seqid, seqid)
            validated_gene_names.add(gene_name)
        
        # Find ALL SeqIds that map to these gene names
        proteins_to_analyze = []
        for seqid, gene_name in seqid_to_target.items():
            if gene_name in validated_gene_names:
                proteins_to_analyze.append(seqid)
    else:
        proteins_to_analyze = validated_proteins
    
    # Create long format table
    somamer_data = []
    for seqid in proteins_to_analyze:
        gene_name = seqid_to_target.get(seqid, seqid)
        somamer_data.append({
            'SeqId': seqid,
            'Gene_Name': gene_name
        })
    
    somamer_table = pd.DataFrame(somamer_data)
    
    # Count SOMAmers per gene
    gene_counts = somamer_table['Gene_Name'].value_counts().reset_index()
    gene_counts.columns = ['Gene_Name', 'SOMAmer_Count']
    
    # Merge back to get full table with counts
    somamer_table = somamer_table.merge(gene_counts, on='Gene_Name', how='left')
    
    # Sort by count (descending) then gene name
    somamer_table = somamer_table.sort_values(['SOMAmer_Count', 'Gene_Name'], ascending=[False, True])
    
    # Create summary of distribution
    count_distribution = gene_counts['SOMAmer_Count'].value_counts().sort_index()
    somamer_summary = pd.DataFrame({
        'SOMAmers_Per_Gene': count_distribution.index,
        'Number_of_Genes': count_distribution.values
    })
    
    return somamer_table, somamer_summary


def PlotSOMAmerDistribution(somamer_summary, save_path, figsize=(10, 6), title_suffix='53 Validated Protein Mediators',
                            manuscript_figures_dir=None, panel_letter='B'):
    """
    Create bar chart showing distribution of SOMAmer counts per gene.
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Create bar chart
    bars = ax.bar(
        somamer_summary['SOMAmers_Per_Gene'].astype(str),
        somamer_summary['Number_of_Genes'],
        color='#00c697',
        edgecolor='black',
        linewidth=1.5
    )
    
    # Add value labels on bars
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height,
                f'{int(height)}',
                ha='center', va='bottom', fontsize=12, fontweight='bold')
    
    # Styling
    ax.set_xlabel('Number of SOMAmers per Gene', fontsize=14, fontweight='bold')
    ax.set_ylabel('Number of Genes', fontsize=14, fontweight='bold')
    ax.set_title(f'Distribution of SOMAmer Counts\nAcross {title_suffix}', 
                 fontsize=16, fontweight='bold', pad=20)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    
    plt.tight_layout()
    
    # Save figure
    output_dir = os.path.dirname(save_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)
    
    fig.savefig(f'{save_path}.png', dpi=600, bbox_inches='tight')
    fig.savefig(f'{save_path}.svg', bbox_inches='tight')
    
    # Also save to manuscript Extended Data Figures directory if provided
    if manuscript_figures_dir:
        os.makedirs(manuscript_figures_dir, exist_ok=True)
        manuscript_path = os.path.join(manuscript_figures_dir, f'Extended Data Figure 10 - {panel_letter} - SOMAmer Distribution')
        fig.savefig(f'{manuscript_path}.png', dpi=600, bbox_inches='tight')
        fig.savefig(f'{manuscript_path}.svg', bbox_inches='tight')
        print(f"Saved: {manuscript_path}.png")
    
    return fig


def GenerateMediationTables(df_dict, validated_proteins, seqid_to_target=None, 
                                   output_dir='../../Results/mediation/tables/',
                                   manuscript_tables_dir='../../Results/Tables/Supplementary/',
                                   cap_percent_at_100=True):
    """
    Generate both percent mediation and SOMAmer counts tables.
    
    Saves to both the mediation results directory and the manuscript Supplementary Tables directory.
    """
    # Create output directories if needed
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(manuscript_tables_dir, exist_ok=True)
    
    # 1. SOMAmer Counts Analysis - Validated Proteins (needed for comprehensive table)
    print("Analyzing SOMAmer counts for validated proteins...")
    somamer_table, somamer_summary = AnalyzeSOMAmerCounts(validated_proteins, seqid_to_target, use_all_somamers=False)
    
    # 2. Create COMPREHENSIVE table with ALL coefficients per cohort
    print("\nCreating comprehensive Supplementary Table 20...")
    
    # Key columns to extract per cohort
    key_cols = ['Path_a_coef', 'Path_b_coef', 'Path_cprime_coef', 'Indirect_Effect', 
                'Direct_Effect', 'Total_Effect', 'Proportion_Mediated', 'CI_Lower', 
                'CI_Upper', 'E_Value']
    
    rows = []
    for seqid in validated_proteins:
        gene = seqid_to_target.get(seqid, seqid) if seqid_to_target else seqid
        
        # Get SOMAmer count for this gene
        somamer_count = somamer_table.loc[somamer_table['SeqId'] == seqid, 'SOMAmer_Count'].values
        somamer_count = somamer_count[0] if len(somamer_count) > 0 else 1
        
        row = {
            'SOMAmer_SeqId': seqid,
            'Gene': gene,
            'SOMAmers_Per_Gene': somamer_count
        }
        
        for cohort_name, cohort_df in df_dict.items():
            # Find this protein in the cohort
            if 'Protein' in cohort_df.columns:
                mask = cohort_df['Protein'] == seqid
                protein_in_df = mask.any()
            else:
                protein_in_df = seqid in cohort_df.index
                mask = None
            
            if protein_in_df:
                if mask is not None:
                    protein_row = cohort_df.loc[mask].iloc[0]
                else:
                    protein_row = cohort_df.loc[seqid]
                    
                for col in key_cols:
                    if col in cohort_df.columns:
                        val = protein_row[col]
                        # Convert Proportion_Mediated to percent and cap at 100
                        if col == 'Proportion_Mediated':
                            if pd.notna(val) and cap_percent_at_100:
                                val = min(abs(val) * 100, 100)
                            elif pd.notna(val):
                                val = abs(val) * 100
                            row[f'{cohort_name}_Percent_Mediation'] = val
                        else:
                            row[f'{cohort_name}_{col}'] = val
            else:
                for col in key_cols:
                    if col == 'Proportion_Mediated':
                        row[f'{cohort_name}_Percent_Mediation'] = None
                    else:
                        row[f'{cohort_name}_{col}'] = None
        
        rows.append(row)
    
    comprehensive_df = pd.DataFrame(rows)
    
    # Save comprehensive table to working directory
    comprehensive_path = os.path.join(output_dir, 'Supplementary_Table_Comprehensive_Mediation.xlsx')
    comprehensive_df.to_excel(comprehensive_path, index=False)
    print(f"Saved: {comprehensive_path}")
    
    # Save to manuscript Supplementary Tables directory
    manuscript_comprehensive_path = os.path.join(manuscript_tables_dir, 'Supplementary Table 20 - Comprehensive Mediation Results.xlsx')
    comprehensive_df.to_excel(manuscript_comprehensive_path, index=False)
    print(f"Saved: {manuscript_comprehensive_path}")
    
    # Also create percent-mediation-only table for backward compatibility
    percent_mediation_df = CalculatePercentMediation(
        df_dict, validated_proteins, seqid_to_target, cap_at_100=cap_percent_at_100
    )
    
    # Save individual working tables for reference
    percent_mediation_path = os.path.join(output_dir, 'Supplementary_Table_Percent_Mediation.xlsx')
    percent_mediation_df.to_excel(percent_mediation_path, index=False)
    
    somamer_table_path = os.path.join(output_dir, 'Supplementary_Table_SOMAmer_Counts_Validated_Detail.xlsx')
    somamer_summary_path = os.path.join(output_dir, 'Supplementary_Table_SOMAmer_Counts_Validated_Summary.xlsx')
    somamer_table.to_excel(somamer_table_path, index=False)
    somamer_summary.to_excel(somamer_summary_path, index=False)
    
    # 3. SOMAmer Counts Analysis - All SOMAmers for Validated Genes
    print("\nAnalyzing all SOMAmers mapping to validated gene names...")
    somamer_table_all, somamer_summary_all = AnalyzeSOMAmerCounts(validated_proteins, seqid_to_target, use_all_somamers=True)
    
    # Save SOMAmer tables for all SOMAmers mapping to validated genes
    somamer_table_all_path = os.path.join(output_dir, 'Supplementary_Table_SOMAmer_Counts_All_For_Validated_Genes_Detail.xlsx')
    somamer_summary_all_path = os.path.join(output_dir, 'Supplementary_Table_SOMAmer_Counts_All_For_Validated_Genes_Summary.xlsx')
    
    somamer_table_all.to_excel(somamer_table_all_path, index=False)
    somamer_summary_all.to_excel(somamer_summary_all_path, index=False)
    
    print(f"Saved: {somamer_table_all_path}")
    print(f"Saved: {somamer_summary_all_path}")
    
    # Print summaries
    print("\n" + "="*60)
    print("PERCENT MEDIATION SUMMARY")
    print("="*60)
    cohort_cols = [col for col in percent_mediation_df.columns if col not in ['Protein_SeqId', 'Gene_Name']]
    for cohort in cohort_cols:
        values = percent_mediation_df[cohort].dropna()
        print(f"\n{cohort}:")
        print(f"  Mean: {values.mean():.1f}%")
        print(f"  Median: {values.median():.1f}%")
        print(f"  Range: {values.min():.1f}% - {values.max():.1f}%")
    
    print("\n" + "="*60)
    print("SOMAMER COUNTS SUMMARY - VALIDATED PROTEINS")
    print("="*60)
    print(f"Total validated proteins (SeqIds): {len(validated_proteins)}")
    print(f"Unique gene names: {somamer_table['Gene_Name'].nunique()}")
    print(f"\nGenes with multiple SOMAmers:")
    multi_somamer = somamer_table[somamer_table['SOMAmer_Count'] > 1][['Gene_Name', 'SOMAmer_Count']].drop_duplicates()
    if len(multi_somamer) > 0:
        for _, row in multi_somamer.iterrows():
            print(f"  {row['Gene_Name']}: {row['SOMAmer_Count']} SOMAmers")
    else:
        print("  None - all genes have exactly 1 SOMAmer")
    
    print("\n" + "="*60)
    print("SOMAMER COUNTS SUMMARY - ALL SOMAMERS FOR VALIDATED GENES")
    print("="*60)
    print(f"Total SOMAmers (SeqIds): {len(somamer_table_all)}")
    print(f"Unique gene names: {somamer_table_all['Gene_Name'].nunique()}")
    print(f"\nDistribution of SOMAmers per gene:")
    for _, row in somamer_summary_all.iterrows():
        print(f"  {row['SOMAmers_Per_Gene']} SOMAmer(s): {row['Number_of_Genes']} genes")
    
    # Show genes with multiple SOMAmers
    multi_somamer_all = somamer_table_all[somamer_table_all['SOMAmer_Count'] > 1][['Gene_Name', 'SOMAmer_Count']].drop_duplicates()
    if len(multi_somamer_all) > 0:
        print(f"\nGenes with multiple SOMAmers (showing top 10):")
        for idx, (_, row) in enumerate(multi_somamer_all.head(10).iterrows()):
            print(f"  {row['Gene_Name']}: {row['SOMAmer_Count']} SOMAmers")
        if len(multi_somamer_all) > 10:
            print(f"  ... and {len(multi_somamer_all) - 10} more")
    
    return percent_mediation_df, somamer_table, somamer_summary, somamer_table_all, somamer_summary_all
