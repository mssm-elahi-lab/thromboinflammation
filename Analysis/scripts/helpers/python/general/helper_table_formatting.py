# TABLE FORMATTING AND MERGING
# Functions for beautifying and combining validation results tables

import pandas as pd
from pathlib import Path


def beautify_column_names(df):
    """
    Convert column names to publication-ready format.
    """
    
    # Mapping for beautified column names
    column_mapping = {
        'x_column': 'Predictor Variable',
        'y_column': 'Outcome Variable', 
        'beta_x': 'Beta Coefficient',
        'p_value_x': 'P-value',
        'n_complete': 'Sample Size (N)',
        'prop_female': 'Proportion Female',
        'adjustment_vars': 'Adjustment Variables',
        'beta_Age': 'Age Beta Coefficient',
        'p_value_Age': 'Age P-value',
        'beta_Female': 'Sex Beta Coefficient',
        'p_value_Female': 'Sex P-value',
        'adj_p_value_x': 'Adjusted P-value',
        'adj_p_value_Female': 'Sex Adjusted P-value',
        'adj_p_value_Age': 'Age Adjusted P-value',
        'Center': 'Dataset',
        'Cohort_Type': 'Cohort Type'
    }
    
    # Create a copy of the dataframe
    df_clean = df.copy()
    
    # Rename columns using the mapping
    df_clean = df_clean.rename(columns=column_mapping)
    
    return df_clean


def merge_validation_tables(tables_dict, beautify=True):
    """
    Merge multiple validation tables vertically with optional beautification.
    """
    
    processed_dfs = []
    
    for dataset_label, df in tables_dict.items():
        # Make a copy
        df_copy = df.copy()
        
        # Add dataset identifier if not present
        if 'Dataset' not in df_copy.columns and 'Center' not in df_copy.columns:
            df_copy['Dataset'] = dataset_label
        
        # Beautify if requested
        if beautify:
            df_copy = beautify_column_names(df_copy)
        
        processed_dfs.append(df_copy)
    
    # Ensure all dataframes have the same columns
    all_columns = set()
    for df in processed_dfs:
        all_columns.update(df.columns)
    all_columns = sorted(list(all_columns))
    
    # Reindex all dataframes to have the same columns
    processed_dfs = [df.reindex(columns=all_columns) for df in processed_dfs]
    
    # Concatenate vertically
    merged_df = pd.concat(processed_dfs, ignore_index=True)
    
    # Reorder columns in logical order for publication
    publication_order = [
        'Dataset',
        'Cohort Type',
        'Predictor Variable',
        'Outcome Variable',
        'Sample Size (N)',
        'Proportion Female',
        'Beta Coefficient',
        'P-value',
        'Adjusted P-value',
        'Age Beta Coefficient',
        'Age P-value', 
        'Age Adjusted P-value',
        'Sex Beta Coefficient',
        'Sex P-value',
        'Sex Adjusted P-value',
        'Adjustment Variables'
    ]
    
    # Only include columns that actually exist in the dataframe
    available_cols = [col for col in publication_order if col in merged_df.columns]
    
    # Add any remaining columns that weren't in our predefined order
    remaining_cols = [col for col in merged_df.columns if col not in available_cols]
    final_column_order = available_cols + remaining_cols
    
    merged_df = merged_df[final_column_order]
    
    return merged_df


def save_validation_table(df, output_path, formats=['csv', 'excel']):
    """
    Save validation table in multiple formats.
    """
    
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    saved_files = []
    
    if 'csv' in formats:
        csv_path = output_path.with_suffix('.csv')
        df.to_csv(csv_path, index=False)
        saved_files.append(csv_path)
    
    if 'excel' in formats:
        excel_path = output_path.with_suffix('.xlsx')
        df.to_excel(excel_path, index=False, engine='openpyxl')
        saved_files.append(excel_path)
    
    if 'latex' in formats:
        latex_path = output_path.with_suffix('.tex')
        df.to_latex(latex_path, index=False)
        saved_files.append(latex_path)
    
    for file in saved_files:
        print(f"Saved: {file}")
    
    return saved_files


def create_publication_table(tables_dict, output_path=None, beautify=True):
    """
    Create publication-ready table from validation results.
    """
    
    # Merge tables
    merged_df = merge_validation_tables(tables_dict, beautify=beautify)
    
    # Save if path provided
    if output_path is not None:
        save_validation_table(merged_df, output_path)
    
    return merged_df
