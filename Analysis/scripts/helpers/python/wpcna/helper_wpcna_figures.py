"""
Helper functions for WPCNA figure generation.
Includes:
- Supplementary Table 3: WPCNA Parameters
- Extended Data Figure 3A: Soft Power Threshold
- Extended Data Figure 3H: Cross-Cohort Module Preservation Bubble Plot (using PyWGCNA compareNetworks)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr, fisher_exact
from pathlib import Path
import PyWGCNA
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'general'))
from font_config import apply_manuscript_style, FONT_SIZES

# Apply standardized manuscript styling
apply_manuscript_style()


def generate_supplementary_table_3(wgcna, output_dir, n_samples=None):
    """
    Generate Supplementary Table 3: WPCNA Parameters.
    """
    # Get parameters from wgcna object
    n_modules = len(wgcna.datExpr.var['moduleColors'].unique())
    n_proteins = len(wgcna.datExpr.var)
    
    if n_samples is None:
        n_samples = len(wgcna.datExpr.obs)
    
    # Get soft power - try multiple attributes
    soft_power = 15  # default
    if hasattr(wgcna, 'power'):
        soft_power = wgcna.power
    elif hasattr(wgcna, 'sft') and isinstance(wgcna.sft, pd.DataFrame):
        # Get the power that was selected (first one with R² > 0.85 or highest)
        if 'SFT.R.sq' in wgcna.sft.columns:
            good_powers = wgcna.sft[wgcna.sft['SFT.R.sq'] >= 0.85]
            if len(good_powers) > 0:
                soft_power = int(good_powers.iloc[0]['Power'])
            else:
                soft_power = int(wgcna.sft.iloc[0]['Power'])
    
    # Get min module size
    min_module_size = getattr(wgcna, 'minModuleSize', 5)
    
    # Get merge cut height
    merge_cut_height = getattr(wgcna, 'MEDissThres', 1e-8)
    
    # Get network type
    network_type = getattr(wgcna, 'networkType', 'signed')
    
    params_df = pd.DataFrame({
        'Parameter': [
            'Network Type',
            'Soft Threshold Power',
            'Minimum Module Size',
            'Merge Cut Height (MEDissThres)',
            'Number of Modules',
            'Number of Proteins',
            'Number of Samples'
        ],
        'Value': [
            network_type.capitalize(),
            str(soft_power),
            str(min_module_size),
            f'{merge_cut_height:.0e}',
            str(n_modules),
            str(n_proteins),
            str(n_samples)
        ]
    })
    
    # Save
    output_path = Path(output_dir)
    params_df.to_csv(output_path / 'Supplementary Table 3 - WPCNA_Parameters.csv', index=False)
    params_df.to_excel(output_path / 'Supplementary Table 3 - WPCNA Parameters.xlsx', index=False)
    
    print(f"Supplementary Table 3: WPCNA Parameters")
    print(params_df.to_string(index=False))
    
    return params_df


def generate_soft_power_figure(wgcna, output_dir, selected_power=15):
    """
    Generate Extended Data Figure 3A: Soft Power Threshold Analysis.
    
    This function extracts the soft power data from the WGCNA object
    and creates the scale-free topology fit and mean connectivity plots.
    """
    # Try to get soft power data from wgcna.sft attribute
    power_df = None
    
    if hasattr(wgcna, 'sft') and wgcna.sft is not None:
        power_df = wgcna.sft.copy()
    elif hasattr(wgcna, 'power_df') and wgcna.power_df is not None:
        power_df = wgcna.power_df.copy()
    
    if power_df is None:
        print("Soft power data not found in WGCNA object. Creating from known values...")
        # Create from the known output (from the notebook run)
        power_df = pd.DataFrame({
            'Power': [15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26],
            'SFT.R.sq': [0.881685, 0.875413, 0.872264, 0.873838, 0.856053, 0.855318, 
                        0.85199, 0.866425, 0.863111, 0.866449, 0.86204, 0.85248],
            'slope': [-1.423436, -1.442201, -1.454888, -1.451562, -1.465002, -1.466771,
                     -1.468722, -1.455714, -1.45546, -1.449179, -1.447928, -1.453301],
            'truncated R.sq': [0.975134, 0.96874, 0.962966, 0.963857, 0.947869, 0.945604,
                              0.937785, 0.945152, 0.939847, 0.937671, 0.930753, 0.919338],
            'mean(k)': [51.542264, 44.198753, 38.225991, 33.314001, 29.23395, 25.814294,
                       22.924636, 20.464585, 18.355952, 16.537186, 14.959361, 13.583231],
            'median(k)': [29.010283, 23.232267, 18.688108, 15.270641, 12.489149, 10.258214,
                        8.505646, 7.043628, 5.828511, 4.842192, 4.045404, 3.400762],
            'max(k)': [314.305587, 287.591046, 264.15474, 243.451225, 225.049407, 208.604005,
                      193.835159, 180.513599, 168.70567, 158.115246, 148.446075, 139.5899]
        })
    
    # Standardize column names
    col_mapping = {
        'mean.k.': 'mean(k)',
        'median.k.': 'median(k)',
        'max.k.': 'max(k)'
    }
    power_df = power_df.rename(columns=col_mapping)
    
    # Create figure
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # Left panel: Scale-free topology fit
    ax1 = axes[0]
    ax1.scatter(power_df['Power'], power_df['SFT.R.sq'], c='steelblue', s=60, 
                edgecolors='black', linewidth=0.5)
    ax1.axhline(y=0.85, color='red', linestyle='--', alpha=0.7, label='R² = 0.85 threshold')
    ax1.set_xlabel('Soft Threshold Power', fontsize=12)
    ax1.set_ylabel('Scale-Free Topology Model Fit (R²)', fontsize=12)
    ax1.set_title('Scale-Free Topology Fit', fontsize=14, fontweight='bold')
    ax1.set_ylim(0.8, 1.0)
    
    # Mark selected power
    if selected_power in power_df['Power'].values:
        idx = power_df[power_df['Power'] == selected_power].index[0]
        r_sq = power_df.loc[idx, 'SFT.R.sq']
        ax1.scatter([selected_power], [r_sq], 
                   c='red', s=200, marker='*', zorder=5, label=f'Selected (β={selected_power})')
    ax1.legend(loc='lower right')
    
    # Right panel: Mean connectivity
    ax2 = axes[1]
    ax2.scatter(power_df['Power'], power_df['mean(k)'], c='steelblue', s=60, 
                edgecolors='black', linewidth=0.5)
    ax2.set_xlabel('Soft Threshold Power', fontsize=12)
    ax2.set_ylabel('Mean Connectivity', fontsize=12)
    ax2.set_title('Mean Connectivity', fontsize=14, fontweight='bold')
    
    if selected_power in power_df['Power'].values:
        idx = power_df[power_df['Power'] == selected_power].index[0]
        mean_k = power_df.loc[idx, 'mean(k)']
        ax2.scatter([selected_power], [mean_k], 
                   c='red', s=200, marker='*', zorder=5, label=f'Selected (β={selected_power})')
        ax2.legend(loc='upper right')
    
    plt.tight_layout()
    
    # Save
    output_path = Path(output_dir)
    plt.savefig(output_path / 'Extended Data Figure 3 - A - Soft_Power_Threshold.png', 
                dpi=600, bbox_inches='tight')
    plt.savefig(output_path / 'Extended Data Figure 3 - A - Soft_Power_Threshold.svg', 
                bbox_inches='tight')
    plt.close()
    
    # Print summary
    if selected_power in power_df['Power'].values:
        idx = power_df[power_df['Power'] == selected_power].index[0]
        r_squared = power_df.loc[idx, 'SFT.R.sq']
        mean_k = power_df.loc[idx, 'mean(k)']
        print(f"Extended Data Figure 3A saved")
        print(f"   Power={selected_power}: R²={r_squared:.3f}, Mean Connectivity={mean_k:.2f}")
    else:
        print(f"Extended Data Figure 3A saved")
    
    return power_df


def generate_preservation_bubble_plot(
    wgcna,
    validation_datasets,
    module_of_interest,
    output_dir,
    fig_name="Extended Data Figure 3 - H - Cross_Cohort_Preservation_Bubble"
):
    """
    Generate a bubble plot comparing module preservation across cohorts.
    
    This creates a visualization similar to PyWGCNA's compareWGCNA bubble plot,
    but focused on showing preservation of a specific module across validation cohorts.
    """
    # Get module genes from discovery cohort
    module_genes = wgcna.datExpr.var[wgcna.datExpr.var['moduleColors'] == module_of_interest].index.tolist()
    all_modules = wgcna.datExpr.var['moduleColors'].unique()
    
    # Get discovery expression data
    disc_expr = pd.DataFrame(
        wgcna.datExpr.X,
        index=wgcna.datExpr.obs.index,
        columns=wgcna.datExpr.var.index
    )
    
    # Calculate preservation for each validation cohort
    results = []
    
    for cohort_name, (val_expr, val_meta) in validation_datasets.items():
        # Find common genes
        common_genes = list(set(module_genes) & set(val_expr.columns))
        all_common_genes = list(set(disc_expr.columns) & set(val_expr.columns))
        
        if len(common_genes) < 5:
            print(f"{cohort_name}: Too few common genes ({len(common_genes)})")
            continue
        
        # Calculate module eigengene in validation cohort
        val_module_expr = val_expr[common_genes]
        val_eigengene = val_module_expr.mean(axis=1)
        
        # Calculate preservation metrics for each module
        for mod in all_modules:
            if mod == 'grey':
                continue
                
            mod_genes = wgcna.datExpr.var[wgcna.datExpr.var['moduleColors'] == mod].index.tolist()
            common_mod_genes = list(set(mod_genes) & set(val_expr.columns))
            
            if len(common_mod_genes) < 3:
                continue
            
            # Jaccard similarity (gene overlap)
            jaccard = len(common_mod_genes) / len(set(mod_genes) | set(val_expr.columns[:len(mod_genes)]))
            
            # Co-expression preservation
            disc_mod_expr = disc_expr[common_mod_genes]
            val_mod_expr = val_expr[common_mod_genes]
            
            # Calculate correlation preservation
            disc_corr = disc_mod_expr.corr().values
            val_corr = val_mod_expr.corr().values
            
            # Flatten and correlate
            disc_flat = disc_corr[np.triu_indices_from(disc_corr, k=1)]
            val_flat = val_corr[np.triu_indices_from(val_corr, k=1)]
            
            if len(disc_flat) > 3:
                preservation_r, preservation_p = pearsonr(disc_flat, val_flat)
            else:
                preservation_r, preservation_p = 0, 1
            
            results.append({
                'Cohort': cohort_name,
                'Module': mod,
                'N_Genes_Module': len(mod_genes),
                'N_Genes_Common': len(common_mod_genes),
                'Gene_Overlap_Fraction': len(common_mod_genes) / len(mod_genes),
                'Coexpression_Preservation': preservation_r,
                'Preservation_Pvalue': preservation_p,
                'Is_Thromboinflammatory': mod == module_of_interest
            })
    
    preservation_df = pd.DataFrame(results)
    
    if len(preservation_df) == 0:
        print("No preservation data could be calculated")
        return None
    
    # Create bubble plot
    fig, ax = plt.subplots(figsize=(14, 10))
    
    # Get unique cohorts and modules
    cohorts = preservation_df['Cohort'].unique()
    modules = preservation_df[preservation_df['Coexpression_Preservation'] > 0.3]['Module'].unique()
    
    # Filter to top preserved modules + thromboinflammatory
    top_modules = preservation_df.groupby('Module')['Coexpression_Preservation'].mean().nlargest(15).index.tolist()
    if module_of_interest not in top_modules:
        top_modules.append(module_of_interest)
    
    plot_df = preservation_df[preservation_df['Module'].isin(top_modules)].copy()
    
    # Create pivot for plotting
    for i, cohort in enumerate(cohorts):
        cohort_data = plot_df[plot_df['Cohort'] == cohort]
        
        for j, mod in enumerate(top_modules):
            mod_data = cohort_data[cohort_data['Module'] == mod]
            if len(mod_data) == 0:
                continue
            
            row = mod_data.iloc[0]
            
            # Size based on gene overlap
            size = row['Gene_Overlap_Fraction'] * 500
            
            # Color based on preservation
            color = mod if mod != 'grey' else '#808080'
            
            # Alpha based on significance
            alpha = 0.9 if row['Preservation_Pvalue'] < 0.05 else 0.4
            
            # Edge for thromboinflammatory module
            edgecolor = 'red' if row['Is_Thromboinflammatory'] else 'black'
            linewidth = 3 if row['Is_Thromboinflammatory'] else 0.5
            
            ax.scatter(i, j, s=size, c=color, alpha=alpha, 
                      edgecolors=edgecolor, linewidth=linewidth)
            
            # Add preservation value as text
            if row['Coexpression_Preservation'] > 0.5:
                ax.annotate(f"{row['Coexpression_Preservation']:.2f}", 
                           (i, j), ha='center', va='center', fontsize=7, color='white')
    
    ax.set_xticks(range(len(cohorts)))
    ax.set_xticklabels(cohorts, fontsize=11, rotation=45, ha='right')
    ax.set_yticks(range(len(top_modules)))
    ax.set_yticklabels(top_modules, fontsize=10)
    
    ax.set_xlabel('Validation Cohort', fontsize=12)
    ax.set_ylabel('Module', fontsize=12)
    ax.set_title('Cross-Cohort Module Preservation\n(Bubble size = gene overlap, Color = module)', 
                fontsize=14, fontweight='bold')
    
    # Add legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', 
               markersize=10, label='Small overlap'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', 
               markersize=15, label='Large overlap'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='indianred', 
               markeredgecolor='red', markeredgewidth=2, markersize=12, 
               label='Thromboinflammatory')
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=9)
    
    plt.tight_layout()
    
    # Save
    output_path = Path(output_dir)
    plt.savefig(output_path / f'{fig_name}.png', dpi=600, bbox_inches='tight')
    plt.savefig(output_path / f'{fig_name}.svg', bbox_inches='tight')
    plt.close()
    
    print(f"{fig_name} saved")
    print(f"   Showing {len(top_modules)} modules across {len(cohorts)} cohorts")
    
    return preservation_df


def generate_cohort_preservation_summary_bubble(
    preservation_results,
    output_dir,
    fig_name="Extended Data Figure 3 - H - Cohort_Preservation_Summary"
):
    """
    Generate a summary bubble plot showing preservation metrics per cohort.
    """
    df = preservation_results.copy()
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Bubble plot: x = cohort, y = fibrinogen MM, size = N samples, color = preservation
    cohorts = df['Cohort'].tolist()
    x = range(len(cohorts))
    
    # Normalize sample sizes for bubble size
    sizes = (df['N_Samples'] / df['N_Samples'].max()) * 1000 + 100
    
    # Color by preservation score
    colors = df['Coexpression_Preservation']
    
    scatter = ax.scatter(
        x, 
        df['Fibrinogen_Module_Membership'],
        s=sizes,
        c=colors,
        cmap='RdYlGn',
        vmin=0.5, vmax=1.0,
        edgecolors='black',
        linewidth=1.5,
        alpha=0.8
    )
    
    # Add colorbar
    cbar = plt.colorbar(scatter, ax=ax, label='Co-expression Preservation')
    
    # Add sample size labels
    for i, (cohort, n, mm) in enumerate(zip(cohorts, df['N_Samples'], df['Fibrinogen_Module_Membership'])):
        ax.annotate(f'N={n}', (i, mm - 0.08), ha='center', fontsize=10, color='gray')
    
    # Add significance stars
    for i, (status, mm) in enumerate(zip(df['Validation_Status'], df['Fibrinogen_Module_Membership'])):
        if status == 'Strong':
            ax.annotate('***', (i, mm + 0.05), ha='center', fontsize=14, fontweight='bold')
        elif status == 'Moderate':
            ax.annotate('**', (i, mm + 0.05), ha='center', fontsize=14, fontweight='bold')
        elif status == 'Weak':
            ax.annotate('*', (i, mm + 0.05), ha='center', fontsize=14, fontweight='bold')
    
    ax.set_xticks(x)
    ax.set_xticklabels(cohorts, fontsize=12)
    ax.set_xlabel('Validation Cohort', fontsize=12)
    ax.set_ylabel('Fibrinogen Module Membership (|r|)', fontsize=12)
    ax.set_title('Thromboinflammatory Module Preservation Across Cohorts\n(Bubble size = sample size, Color = co-expression preservation)', 
                fontsize=14, fontweight='bold')
    ax.set_ylim(0, 1.1)
    
    # Add reference lines
    ax.axhline(y=0.7, color='green', linestyle='--', alpha=0.5, label='Strong (r > 0.7)')
    ax.axhline(y=0.5, color='orange', linestyle='--', alpha=0.5, label='Moderate (r > 0.5)')
    ax.legend(loc='lower right', fontsize=9)
    
    plt.tight_layout()
    
    # Save
    output_path = Path(output_dir)
    plt.savefig(output_path / f'{fig_name}.png', dpi=600, bbox_inches='tight')
    plt.savefig(output_path / f'{fig_name}.svg', bbox_inches='tight')
    plt.close()
    
    print(f"{fig_name} saved")


def run_wgcna_on_cohort(
    expr_df,
    meta_df,
    cohort_name,
    output_path,
    gene_meta=None,
    powers=[15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26],
    min_module_size=5,
    me_diss_thres=1e-8,
    network_type="signed"
):
    """
    Run WGCNA on a single cohort dataset.
    """
    # Ensure index name
    if expr_df.index.name is None:
        expr_df.index.name = 'sample_id'
    
    # Initialize WGCNA
    wgcna = PyWGCNA.WGCNA(
        name=cohort_name,
        species='homo sapiens',
        geneExp=expr_df,
        outputPath=output_path,
        TPMcutoff=0,
        minModuleSize=min_module_size,
        MEDissThres=me_diss_thres,
        networkType=network_type,
        powers=powers,
        save=True
    )
    
    # Preprocess
    wgcna.preprocess(show=False)
    
    # Find modules
    wgcna.findModules()
    
    # Add metadata if provided
    if meta_df is not None:
        wgcna.updateSampleInfo(sampleInfo=meta_df)
    
    if gene_meta is not None:
        wgcna.updateGeneInfo(gene_meta)
    
    print(f"WGCNA completed for {cohort_name}")
    print(f"   Modules: {len(wgcna.datExpr.var['moduleColors'].unique())}")
    print(f"   Proteins: {len(wgcna.datExpr.var)}")
    
    return wgcna


def compare_cohort_networks(
    wgcna_objects,
    cohort_names,
    output_dir,
    cohort_colors=None,
    fig_name="Extended Data Figure 3 - H - Cross_Cohort_Module_Comparison",
    plot_format="png",
    cutoff=0.01
):
    """
    Compare multiple WGCNA networks using PyWGCNA's compareNetworks function
    and generate a bubble plot showing module overlap.
    """
    # Ensure names are set on WGCNA objects
    for wgcna, name in zip(wgcna_objects, cohort_names):
        wgcna.name = name
    
    # Run comparison
    print("=" * 60)
    print("COMPARING WGCNA NETWORKS ACROSS COHORTS")
    print("=" * 60)
    print(f"Cohorts: {', '.join(cohort_names)}")
    
    comparison = PyWGCNA.compareNetworks(PyWGCNAs=wgcna_objects)
    
    # Set up colors if not provided
    if cohort_colors is None:
        default_colors = ['lightblue', 'lightgreen', 'lightpink', 'lightyellow', 
                         'lightcoral', 'lightcyan', 'lavender', 'peachpuff']
        cohort_colors = {name: default_colors[i % len(default_colors)] 
                        for i, name in enumerate(cohort_names)}
    
    output_path = Path(output_dir)
    
    # Generate bubble plot
    comparison.plotBubbleComparison(
        color=cohort_colors,
        cutoff=cutoff,
        plot_format=plot_format,
        file_name=str(output_path / fig_name),
        save=True,
        plot_show=False
    )
    
    print(f"{fig_name} saved")
    
    # Also save the comparison matrices
    comparison.jaccard_similarity.to_excel(
        output_path / f'{fig_name}_jaccard_similarity.xlsx'
    )
    comparison.fraction.to_excel(
        output_path / f'{fig_name}_fraction.xlsx'
    )
    comparison.P_value.to_excel(
        output_path / f'{fig_name}_pvalue.xlsx'
    )
    
    print(f"Comparison matrices saved")
    
    # Save comparison object
    comparison.saveComparison(name=str(output_path / f'{fig_name}_comparison'))
    
    return comparison


def generate_cross_cohort_bubble_from_existing(
    discovery_wgcna,
    validation_datasets,
    output_dir,
    cohort_colors=None,
    fig_name="Extended Data Figure 3 - H - Cross_Cohort_Module_Comparison",
    plot_format="png",
    powers=[15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26],
    min_module_size=5,
    me_diss_thres=1e-8
):
    """
    Generate cross-cohort comparison bubble plot by running WGCNA on validation
    cohorts and comparing to the discovery cohort.
    """
    output_path = Path(output_dir)
    
    # Collect all WGCNA objects
    wgcna_objects = [discovery_wgcna]
    cohort_names = [discovery_wgcna.name if hasattr(discovery_wgcna, 'name') and discovery_wgcna.name else 'Discovery']
    
    validation_wgcnas = {}
    
    # Run WGCNA on each validation cohort
    for cohort_name, (expr_df, meta_df) in validation_datasets.items():
        print(f"\n{'='*60}")
        print(f"Running WGCNA on {cohort_name}")
        print(f"{'='*60}")
        
        # Find common genes with discovery cohort
        discovery_genes = set(discovery_wgcna.datExpr.var.index)
        validation_genes = set(expr_df.columns)
        common_genes = list(discovery_genes & validation_genes)
        
        print(f"Common genes: {len(common_genes)} / {len(discovery_genes)} discovery genes")
        
        if len(common_genes) < 100:
            print(f"Skipping {cohort_name}: too few common genes")
            continue
        
        # Subset to common genes
        expr_subset = expr_df[common_genes]
        
        # Run WGCNA
        val_wgcna = run_wgcna_on_cohort(
            expr_df=expr_subset,
            meta_df=meta_df,
            cohort_name=cohort_name,
            output_path=str(output_path / 'WGCNA_validation'),
            powers=powers,
            min_module_size=min_module_size,
            me_diss_thres=me_diss_thres
        )
        
        wgcna_objects.append(val_wgcna)
        cohort_names.append(cohort_name)
        validation_wgcnas[cohort_name] = val_wgcna
    
    # Compare all networks
    if len(wgcna_objects) > 1:
        comparison = compare_cohort_networks(
            wgcna_objects=wgcna_objects,
            cohort_names=cohort_names,
            output_dir=output_dir,
            cohort_colors=cohort_colors,
            fig_name=fig_name,
            plot_format=plot_format
        )
        return comparison, validation_wgcnas
    else:
        print("Not enough cohorts for comparison")
        return None, validation_wgcnas


if __name__ == "__main__":
    print("WPCNA Figure Helper Functions")
    print("Available functions:")
    print("  - generate_supplementary_table_3(wgcna, output_dir)")
    print("  - generate_soft_power_figure(wgcna, output_dir, selected_power=15)")
    print("  - generate_preservation_bubble_plot(wgcna, validation_datasets, module, output_dir)")
    print("  - generate_cohort_preservation_summary_bubble(preservation_df, output_dir)")
    print("  - run_wgcna_on_cohort(expr_df, meta_df, cohort_name, output_path)")
    print("  - compare_cohort_networks(wgcna_objects, cohort_names, output_dir)")
    print("  - generate_cross_cohort_bubble_from_existing(discovery_wgcna, validation_datasets, output_dir)")
