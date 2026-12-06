"""
Export Data for R WPCNA Analysis
================================
Run this script to export the Python-loaded data to CSV format
for use in the R Markdown WPCNA analysis.

Usage:
    python export_data_for_R.py
"""

import os
import sys

# Add helper scripts to path
sys.path.insert(0, 'helper_scripts')

print("Loading data via Python helper scripts...")
import pandas as pd
from data_loading import CSFDataLoader

# Load somalogic dictionary from pickle
somalogic_dictionary = pd.read_pickle('../Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl')

# Initialize the data loader and load all datasets
loader = CSFDataLoader()
datasets = loader.load_all_datasets()

# Create output directories if they don't exist
os.makedirs("../Data/Expr/Spreadsheet", exist_ok=True)
os.makedirs("../Data/Meta/Spreadsheet", exist_ok=True)

print("\n=== Exporting UCSF Data ===")
ucsf_expr, ucsf_meta, ucsf_combined, _ = datasets['ucsf'].values()
ucsf_expr.to_csv('../Data/Expr/Spreadsheet/CSF_Somalogic7k_Typical_UCSF_expr.csv')
ucsf_meta.to_csv('../Data/Meta/Spreadsheet/CSF_Somalogic7k_Typical_UCSF_meta.csv')
print(f"UCSF: {ucsf_expr.shape[0]} samples, {ucsf_expr.shape[1]} proteins")

print("\n=== Exporting WashU Typical Data ===")
washu_expr, washu_meta, washu_combined = datasets['washu']['typical'].values()
washu_expr.to_csv('../Data/Expr/Spreadsheet/CSF_Somalogic7k_Typical_WashU_expr.csv')
washu_meta.to_csv('../Data/Meta/Spreadsheet/CSF_Somalogic7k_Typical_WashU_meta.csv')
print(f"WashU: {washu_expr.shape[0]} samples, {washu_expr.shape[1]} proteins")

print("\n=== Exporting ADNI Typical Data ===")
adni_expr, adni_meta, adni_combined = datasets['adni']['typical'].values()
# ADNI already has CSV files, but export for consistency
adni_expr.to_csv('../Data/Expr/Spreadsheet/CSF_Somalogic7k_Typical_ADNI_expr_R.csv')
adni_meta.to_csv('../Data/Meta/Spreadsheet/CSF_Somalogic7k_Typical_ADNI_meta_R.csv')
print(f"ADNI: {adni_expr.shape[0]} samples, {adni_expr.shape[1]} proteins")

print("\n=== Exporting SomaScan Dictionary ===")
somalogic_dictionary.to_csv('../Data/Misc/Spreadsheet/somalogic_dictionary.csv', index=False)
print(f"Dictionary: {len(somalogic_dictionary)} entries")

print("\n=== Export Complete ===")
print("Data files are ready for R WPCNA analysis.")
