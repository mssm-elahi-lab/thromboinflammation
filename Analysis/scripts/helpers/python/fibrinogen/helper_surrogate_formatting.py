# SURROGATE ANALYSIS FORMATTING HELPER
# Functions to format surrogate correlation results as publication-ready tables

import pandas as pd
import numpy as np
from pathlib import Path


def format_surrogate_correlation_table(results_dict, top_n=10):
    """
    Format surrogate correlation analysis results into a clean DataFrame.
    """
    
    formatted_rows = []
    
    for target, df in results_dict.items():
        # Get top N correlations
        top_results = df.head(top_n).copy()
        
        # Add target column
        top_results['Target'] = target
        
        # Reorder columns
        top_results = top_results[['Target', 'Column', 'Correlation', 'P-value', 'p_adjusted']]
        
        # Rename for clarity
        top_results = top_results.rename(columns={
            'Column': 'SOMAmer',
            'Correlation': 'Pearson r',
            'P-value': 'p-value',
            'p_adjusted': 'FDR q-value'
        })
        
        formatted_rows.append(top_results)
    
    # Combine all results
    final_df = pd.concat(formatted_rows, ignore_index=True)
    
    return final_df


def create_surrogate_summary_table(results_dict, selected_somamers):
    """
    Create summary table for selected surrogate SOMAmers.
    """
    
    summary_rows = []
    
    for target, somamer_id in selected_somamers.items():
        if target in results_dict:
            df = results_dict[target]
            
            # Find the selected SOMAmer in results
            somamer_row = df[df['Column'] == somamer_id]
            
            if not somamer_row.empty:
                summary_rows.append({
                    'Target (ELISA)': target,
                    'Surrogate (SOMAmer)': somamer_id,
                    'Pearson r': somamer_row['Correlation'].values[0],
                    'p-value': somamer_row['P-value'].values[0],
                    'FDR q-value': somamer_row['p_adjusted'].values[0],
                    'Rank': int(somamer_row.index[0] + 1)
                })
    
    summary_df = pd.DataFrame(summary_rows)
    
    return summary_df


def save_surrogate_tables(results_dict, output_dir, 
                          selected_somamers=None, top_n=10,
                          save_excel=True, save_csv=True):
    """
    Save surrogate correlation tables to files.
    """
    
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    saved_files = {}
    
    # Format full results table
    full_table = format_surrogate_correlation_table(results_dict, top_n=top_n)
    
    # Save full results
    if save_csv:
        csv_path = output_path / f"surrogate_correlations_top{top_n}.csv"
        full_table.to_csv(csv_path, index=False)
        saved_files['full_csv'] = csv_path
        print(f"Saved: {csv_path}")
    
    # Create and save summary table if selected SOMAmers provided
    if selected_somamers:
        summary_table = create_surrogate_summary_table(results_dict, selected_somamers)
        
        if save_csv:
            summary_csv = output_path / "surrogate_summary_selected.csv"
            summary_table.to_csv(summary_csv, index=False)
            saved_files['summary_csv'] = summary_csv
            print(f"Saved: {summary_csv}")
    
    # Save Excel file with multiple sheets
    if save_excel:
        excel_path = output_path / "surrogate_correlations_complete.xlsx"
        
        with pd.ExcelWriter(excel_path, engine='openpyxl') as writer:
            # Full results sheet
            full_table.to_excel(writer, sheet_name=f'Top {top_n} per Target', index=False)
            
            # Individual sheets per target
            for target, df in results_dict.items():
                # Clean sheet name (Excel has 31 char limit)
                sheet_name = target[:31].replace('/', '_')
                top_results = df.head(top_n).copy()
                top_results.to_excel(writer, sheet_name=sheet_name, index=False)
            
            # Summary sheet if available
            if selected_somamers:
                summary_table.to_excel(writer, sheet_name='Selected Surrogates', index=False)
        
        saved_files['excel'] = excel_path
        print(f"Saved: {excel_path}")
    
    return saved_files


def display_surrogate_results(results_dict, selected_somamers=None, top_n=5):
    """
    Display formatted surrogate results in notebook.
    """
    
    print("\n" + "="*80)
    print("SURROGATE SOMAMER CORRELATION ANALYSIS")
    print("="*80)
    
    for target, df in results_dict.items():
        print(f"\n{target}:")
        print("-" * 80)
        
        # Display top N
        top_results = df.head(top_n).copy()
        top_results.index = range(1, len(top_results) + 1)
        
        # Format for display
        display_df = top_results[['Column', 'Correlation', 'P-value', 'p_adjusted']].copy()
        display_df.columns = ['SOMAmer', 'Pearson r', 'p-value', 'FDR q-value']
        
        # Format numbers
        display_df['Pearson r'] = display_df['Pearson r'].apply(lambda x: f"{x:.3f}")
        display_df['p-value'] = display_df['p-value'].apply(lambda x: f"{x:.2e}")
        display_df['FDR q-value'] = display_df['FDR q-value'].apply(lambda x: f"{x:.2e}")
        
        print(display_df.to_string())
    
    # Display selected surrogates summary
    if selected_somamers:
        print("\n" + "="*80)
        print("SELECTED SURROGATE SOMAMERS")
        print("="*80)
        
        summary_table = create_surrogate_summary_table(results_dict, selected_somamers)
        
        # Format for display
        summary_display = summary_table.copy()
        summary_display['Pearson r'] = summary_display['Pearson r'].apply(lambda x: f"{x:.3f}")
        summary_display['p-value'] = summary_display['p-value'].apply(lambda x: f"{x:.2e}")
        summary_display['FDR q-value'] = summary_display['FDR q-value'].apply(lambda x: f"{x:.2e}")
        
        print(summary_display.to_string(index=False))
        print("\n" + "="*80)


def create_styled_surrogate_table(results_dict, selected_somamers=None, top_n=10):
    """
    Create a styled pandas DataFrame for Jupyter notebook display.
    """
    
    # Format table
    full_table = format_surrogate_correlation_table(results_dict, top_n=top_n)
    
    # Create styler
    styled = full_table.style
    
    # Format numeric columns
    styled = styled.format({
        'Pearson r': '{:.3f}',
        'p-value': '{:.2e}',
        'FDR q-value': '{:.2e}'
    })
    
    # Highlight selected surrogates if provided
    if selected_somamers:
        def highlight_selected(row):
            if row['Target'] in selected_somamers:
                if row['SOMAmer'] == selected_somamers[row['Target']]:
                    return ['background-color: #90EE90'] * len(row)
            return [''] * len(row)
        
        styled = styled.apply(highlight_selected, axis=1)
    
    # Add caption
    styled = styled.set_caption("Top Surrogate SOMAmer Correlations by Target")
    
    # Set table properties
    styled = styled.set_properties(**{
        'text-align': 'left',
        'font-size': '11pt',
        'border': '1px solid black'
    })
    
    # Set header properties
    styled = styled.set_table_styles([
        {'selector': 'th', 'props': [
            ('background-color', '#4CAF50'),
            ('color', 'white'),
            ('font-weight', 'bold'),
            ('text-align', 'center'),
            ('border', '1px solid black')
        ]},
        {'selector': 'caption', 'props': [
            ('font-size', '14pt'),
            ('font-weight', 'bold'),
            ('margin-bottom', '10px')
        ]}
    ])
    
    return styled
