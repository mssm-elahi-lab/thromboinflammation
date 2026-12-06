"""
Standardized CSF Biomarker Data Processing Pipeline
==================================================

This module provides a standardized pipeline for processing cerebrospinal fluid (CSF) 
biomarker data from multiple cohorts including UCSF, WashU, ADNI, and GNPC.

Author: [Your Name]
Date: [Current Date]
"""

import pandas as pd
import numpy as np
import pickle
from scipy.stats import ttest_ind
from collections import Counter
import matplotlib.pyplot as plt
import seaborn as sns
from io import StringIO
import somadata
from pathlib import Path
import warnings

# Configure pandas settings to handle future warnings
pd.set_option('future.no_silent_downcasting', True)
warnings.filterwarnings('ignore', category=FutureWarning, module='pandas')

# CONFIGURATION AND CONSTANTS

# Get the repository root directory (5 levels up from this file)
_REPO_ROOT = Path(__file__).resolve().parents[5]
_DATA_DIR = _REPO_ROOT / 'Data'

# Data paths - now using Path objects for robust path resolution
DATA_PATHS = {
    # ADNI files
    'adni_typical_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Typical_expr.csv'),
    'adni_typical_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Typical_meta.csv'),
    'adni_typical_combined': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Typical_merged.csv'),
    
    'adni_amyloid_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Amyloid_expr.csv'),
    'adni_amyloid_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Amyloid_meta.csv'),
    'adni_amyloid_combined': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Amyloid_merged.csv'),
    
    'adni_combined_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Combined_expr.csv'),
    'adni_combined_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Combined_meta.csv'),
    'adni_combined_combined': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_ADNI_Combined_merged.csv'),
    
    # Other cohort paths
    'ucsf_expr_pickle': str(_DATA_DIR / 'Expr' / 'Pickle' / 'CSF_Somalogic7k_Typical_UCSF_expr' / 'CSF_Somalogic7k_Typical_UCSF_expr_processed.pkl'),
    'ucsf_meta_pickle': str(_DATA_DIR / 'Meta' / 'Pickle' / 'CSF_Somalogic7k_Typical_UCSF_meta_processed.pkl'),
    'ucsf_expr_adat': str(_DATA_DIR / 'Expr' / 'Adat' / 'CSF_Somalogic7k_Typical_UCSF_expr'),
    'washu_expr_pickle': str(_DATA_DIR / 'Expr' / 'Pickle' / 'CSF_Somalogic7k_AD_WashU_expr_processed.pkl'),
    'washu_meta_pickle': str(_DATA_DIR / 'Meta' / 'Pickle' / 'CSF_Somalogic7k_AD_WashU_meta_processed.pkl'),
    
    # GNPC (Global Neurodegeneration Proteomics Consortium) datasets
    'gnpc_csf_first_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_FirstEncounter_expr.csv'),
    'gnpc_csf_first_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_FirstEncounter_meta.csv'),
    'gnpc_csf_first_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_FirstEncounter_merged.csv'),
    
    'gnpc_csf_long_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Longitudinal_expr.csv'),
    'gnpc_csf_long_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Longitudinal_meta.csv'),
    'gnpc_csf_long_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Longitudinal_merged.csv'),
    
    'gnpc_plasma_first_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_FirstEncounter_expr.csv'),
    'gnpc_plasma_first_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_FirstEncounter_meta.csv'),
    'gnpc_plasma_first_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_FirstEncounter_merged.csv'),
    
    'gnpc_plasma_long_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_Longitudinal_expr.csv'),
    'gnpc_plasma_long_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_Longitudinal_meta.csv'),
    'gnpc_plasma_long_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Plasma_Longitudinal_merged.csv'),
    
    'gnpc_matched_csf_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_CSF_expr.csv'),
    'gnpc_matched_csf_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_CSF_meta.csv'),
    'gnpc_matched_csf_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_CSF_merged.csv'),
    
    'gnpc_matched_plasma_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_Plasma_expr.csv'),
    'gnpc_matched_plasma_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_Plasma_meta.csv'),
    'gnpc_matched_plasma_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_Matched_Plasma_merged.csv'),
    
    'gnpc_ratio_expr': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_CSF_Plasma_Ratio_expr.csv'),
    'gnpc_ratio_meta': str(_DATA_DIR / 'Meta' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_CSF_Plasma_Ratio_meta.csv'),
    'gnpc_ratio_merged': str(_DATA_DIR / 'Expr' / 'Spreadsheet' / 'CSF_Somalogic7k_GNPC_CSF_Plasma_Ratio_merged.csv'),
}

# YWHAG/NPTX2 ratio parameters
YWHAG_NPTX2_PARAMS = {
    'ywhag_seqid': '4179-57',
    'nptx2_seqid': '6521-35',
    'ywhag_mean': 3.425,
    'ywhag_sd': 0.183,
    'nptx2_mean': 4.099,
    'nptx2_sd': 0.171
}

# Standardized column mappings
STANDARD_COLUMN_MAPPING = {
    # CSF Biomarkers
    'csf_fibrinogen_ng_ml_imputed': 'Mean Fibrinogen (ng/mL)',
    'csf_ptau_pg_ml': 'Mean pTau (pg/mL)',
    'csf_gap43_pg_ml_imputed': 'Mean GAP43 (pg/mL)',
    'csf_ng36_pg_ml': 'Mean NG36 (pg/mL)',
    'csf_snap25_total_pm_imputed': 'Mean SNAP25 Total (pg/mL)',
    'csf_abeta42_pg_ml': 'Mean Aβ42 (pg/mL)',
    'csf_abeta40_pg_ml': 'Mean Aβ40 (pg/mL)',
    'log_csf_ptau_pg_ml': 'Log Mean pTau (pg/mL)',
    'log_csf_ykl40_ng_ml': 'Log Mean YKL40 (ng/mL)',
    
    # Cognitive Measures
    'spatial_score': 'Spatial Processing Score (z)',
    'movement_time_seconds': 'Movement Time (sec)',
    'search_z_score': 'Search Task (Z-Score)',
    'search_24_no_z_score': 'Search Task 24-No (Z-Score)',
    'search_24_no_median': 'Search Task 24-No (Median)',
    'search_16_no_median': 'Search Task 16-No (Median)',
    'search_16_no_z_score': 'Search Task 16-No (Z-Score)',
    'search_24_yes_median': 'Search Task 24-Yes (Median)',
    'search_24_yes_z_score': 'Search Task 24-Yes (Z-Score)',
    'match1_z_score': 'Match Task 1 (Z-Score)',
    'match_median': 'Match Task (Median)',
    'word_yes_std': 'Word Recognition Yes (Std)',
    'lines_20_median': 'Lines Task 20 (Median)',
    'line_20_z_score': 'Lines Task 20 (Z-Score)',
    'z_score_global_cognitive_composite': 'Global Cognitive Composite (Z-Score)',
    'lifetime_cognitive_activities_total': 'Lifetime Cognitive Activities Total',
    'executive_composite_score': 'Executive Composite Score',
    'log_movement_time_seconds': 'log(Movement Time)',
    'movement_time_ratio': 'Movement Time Ratio',
    'immediate_recall_score': 'Immediate Recall Score',
    'animals_naming_correct': 'Animals Naming (correct)',
    'verbal_score': 'Verbal Score',
    
    # Neuroimaging - White Matter (Left Hemisphere)
    'wm_lh_entorhinal': 'Left Hemisphere Entorhinal WM',
    'wm_lh_paracentral': 'Left Hemisphere Paracentral WM',
    'wm_lh_cuneus': 'Left Hemisphere Cuneus WM',
    'wm_lh_parahippocampal': 'Left Hemisphere Parahippocampal WM',
    'wm_lh_pericalcarine': 'Left Hemisphere Pericalcarine WM',
    'wm_lh_precentral': 'Left Hemisphere Precentral WM',
    'wm_lh_temporalpole': 'Left Hemisphere Temporal Pole WM',
    
    # Neuroimaging - White Matter (Right Hemisphere)
    'wm_rh_entorhinal': 'Right Hemisphere Entorhinal WM',
    'wm_rh_temporalpole': 'Right Hemisphere Temporal Pole WM',
    'wm_rh_parahippocampal': 'Right Hemisphere Parahippocampal WM',
    'right_hemisphere_temporal_pole': 'Right Hemisphere Temporal Pole',
    
    # DTI Metrics
    'dti_fornix_stria_terminalis_left_fa_v2': 'Left Fornix/Stria Terminalis FA',
    'dti_uncinate_fasciculus_right_fa_v2': 'Right Uncinate Fasciculus FA',
    'dti_superior_longitudinal_fasciculus_right_fa_v2': 'FA Right Superior Longitudinal Fasciculus',
    'dti_superior_longitudinal_fasciculus_left_fa_v2': 'FA Left Superior Longitudinal Fasciculus',
    'dti_retrolenticular_internal_capsule_right_fa_v2': 'FA Right Retrolenticular Internal Capsule',
    'dti_retrolenticular_internal_capsule_left_fa_v2': 'FA Left Retrolenticular Internal Capsule',
    'dti_superior_fronto_occipital_fasciculus_right_fa_v2': 'FA Right Superior Fronto Occipital Fasciculus',
    'dti_superior_fronto_occipital_fasciculus_left_fa_v2': 'FA Left Superior Fronto Occipital Fasciculus',
    'dti_posterior_corona_radiata_right_fa_v2': 'FA Right Posterior Corona Radiata',
    'dti_posterior_corona_radiata_left_fa_v2': 'FA Left Posterior Corona Radiata',
    'dti_middle_cerebellar_peduncle_fa_v2': 'FA Middle Cerebellar Peduncle',
    
    # Functional Connectivity
    'intra_dorsal_attention_network_functional_connectivity': 'Functional Connectivity Dorsal Attention Network',
    'inter_default_mode_salience_network_connectivity': 'Inter Network FC Default Mode Salience',
    'inter_executive_default_mode_network_connectivity': 'Inter Network FC Executive Default Mode',
    
    # Volume Metrics
    'Left_Amygdala': 'Left Amygdala Volume',
    'log_white_matter_hyperintensity_ucd': 'Log White Matter Hyperintensity',
    'gray_matter_volume_ucd': 'Gray Matter Volume',
    'white_matter_volume_ucd': 'White Matter Volume',
    'log_white_matter_hyperintensity_volume': 'Log White Matter Hyperintensity Volume',
    'white_matter_hyperintensity_ucd': 'White Matter Hyperintensity',
    'white_matter_hyperintensity_volume_ml': 'White Matter Hyperintensity Volume (mL)',
    'white_matter_hyperintensity_volume_mm3': 'White Matter Hyperintensity Volume (mm³)',
    
    # Neuropsychiatric
    'neuropsychiatric_inventory_appetite': 'Neuropsychiatric Inventory - Appetite',
    
    # Protein Metrics
    'malate_dehydrogenase_third': 'Malate Dehydrogenase (Third)',
    'malate_dehydrogenase_alternative': 'Malate Dehydrogenase (Alternative)',
    'adenylate_kinase': 'Adenylate Kinase',
    'envelope_protein': 'Envelope Protein',
    
    # Chemokines and Cytokines
    'mesoscale_chemokine_mcp_1_cv_x': 'Chemokine MCP-1 (CV X)',
    'mesoscale_chemokine_eotaxin_3_x': 'Chemokine Eotaxin-3 (X)',
    'mesoscale_chemokine_eotaxin_3_x_clean_cv': 'Chemokine Eotaxin-3 (X, Clean CV)',
    'mesoscale_cytokine_il_10_y': 'Cytokine IL-10 (Y)',
    'mesoscale_cytokine_il_10_y_clean_cv': 'Cytokine IL-10 (Y, Clean CV)',
    'mesoscale_vascular_crp_clean_cv': 'Vascular CRP (Clean CV)',
    'mesoscale_vascular_crp': 'Vascular CRP',
    'mesoscale_chemokine_mcp_1_y_clean_cv': 'Chemokine MCP-1 (Y, Clean CV)',
    'mesoscale_chemokine_mcp_1_y': 'Chemokine MCP-1 (Y)',
    'mesoscale_chemokine_mdc_x': 'Chemokine MDC (X)',
    'mesoscale_chemokine_mdc_x_clean_cv': 'Chemokine MDC (X, Clean CV)'
}

# ADNI-specific mappings
ADNI_COLUMN_MAPPING = {
    'AGE': 'Age',
    'Fibrinogen_RFU': '4907-56',
    'SHANK3_RFU': '13242-134',
    #'13105-7': 'SNAP25 (RFU)',
    'GAP43_RFU': '15325-14',
    'STMN1_RFU': '17367-5',
    #'5854-60': 'MAPT (RFU)',
    'NRGN_RFU': '18303-39',
    #'4907-56': 'Fibrinogen (RFU)',
}


# UTILITY FUNCTIONS

def create_ywhag_nptx2_ratio(expr_df, params=YWHAG_NPTX2_PARAMS):
    """
    Calculate YWHAG/NPTX2 ratio from expression data.
    """
    # Log10 transform the raw values
    ywhag_log10 = np.log10(expr_df[params['ywhag_seqid']])
    nptx2_log10 = np.log10(expr_df[params['nptx2_seqid']])
    
    # Z-score normalize using provided means and standard deviations
    ywhag_norm = (ywhag_log10 - params['ywhag_mean']) / params['ywhag_sd']
    nptx2_norm = (nptx2_log10 - params['nptx2_mean']) / params['nptx2_sd']
    
    # Calculate the difference
    ratio = ywhag_norm - nptx2_norm
    
    return ratio

def process_somalogic_adat(filepath, filter_failed_cols=True, filter_failed_rows=True, 
                          filter_non_samples=True, organism='Human'):
    """
    Process SomaLogic ADAT file and return expression matrix, column metadata, and sample metadata.
    """
    # Load the ADAT file
    adat = somadata.read_adat(f'{filepath}.adat')
    
    # Extract the expression matrix (features) and metadata matrix
    expr_matrix = adat.dropna(axis=1, how='all')
    sample_meta = adat.index.to_frame(index=False)
    
    # Select only the columns where 'Organism' matches the specified organism
    organism_cols = [col for col in expr_matrix.columns if col[8] == organism]
    expr_matrix_filtered = expr_matrix[organism_cols]
    
    # Store column metadata
    column_meta = expr_matrix_filtered.columns.to_frame()
    
    # Keep only the 'SeqId' level in the columns' metadata
    expr_matrix_seqid = expr_matrix_filtered.copy()
    expr_matrix_seqid.columns = expr_matrix_seqid.columns.get_level_values('SeqId')
    
    # Set the index to 'SampleId' for both the metadata and expression matrix
    sample_meta.set_index('SampleId', inplace=True)
    expr_matrix_seqid = expr_matrix_seqid.reset_index().set_index('SampleId')
    
    # Drop columns from expr_matrix that are found in sample_meta to avoid duplication
    columns_to_drop = [col for col in expr_matrix_seqid.columns if col in sample_meta.columns]
    expr_matrix_seqid = expr_matrix_seqid.drop(columns=columns_to_drop, axis=1)
    
    # Filter columns that didn't pass qc
    if filter_failed_cols:
        columns_passed_check = column_meta[column_meta['ColCheck'] == 'PASS']['SeqId'].values
        expr_matrix_seqid = expr_matrix_seqid[columns_passed_check]
    else:
        columns_passed_check = column_meta['SeqId'].values
        expr_matrix_seqid = expr_matrix_seqid[columns_passed_check]
    
    # Create a copy of sample_meta for filtering
    filtered_sample_meta = sample_meta.copy()
    
    # Filter rows that didn't pass QC
    if filter_failed_rows:
        filtered_sample_meta = filtered_sample_meta[filtered_sample_meta['RowCheck'] == 'PASS']
    
    # Filter non-sample rows (buffer, calibrator, qc)
    if filter_non_samples:
        filtered_sample_meta = filtered_sample_meta[filtered_sample_meta['SampleType'] == 'Sample']
    
    # Clean sample IDs and standardize format
    expr_matrix_final = expr_matrix_seqid.copy()
    expr_matrix_final.index = expr_matrix_final.index.astype(str).str.replace(' A', '').astype(int)
    expr_matrix_final = expr_matrix_final.reset_index().rename(columns={'SampleId': 'elab_id'}).set_index('elab_id')
    
    # Ensure filtered_sample_meta has the same index format
    filtered_sample_meta = filtered_sample_meta.reset_index()
    filtered_sample_meta['SampleId'] = filtered_sample_meta['SampleId'].astype(str).str.replace(' A', '').astype(int)
    filtered_sample_meta = filtered_sample_meta.rename(columns={'SampleId': 'elab_id'}).set_index('elab_id')
    
    # Align the expression matrix with the filtered metadata
    common_samples = set(expr_matrix_final.index) & set(filtered_sample_meta.index)
    expr_matrix_final = expr_matrix_final.loc[list(common_samples)]
    filtered_sample_meta = filtered_sample_meta.loc[list(common_samples)]
    
    # Ensure the order of samples is the same in both dataframes
    expr_matrix_final = expr_matrix_final.sort_index()
    filtered_sample_meta = filtered_sample_meta.sort_index()
    
    return expr_matrix_final, column_meta, filtered_sample_meta

def standardize_demographics(meta_df, sex_col='sex', age_col='age'):
    """
    Standardize demographic columns across datasets.
    """
    df = meta_df.copy()
    
    # Standardize sex to Female (0/1 binary)
    if sex_col in df.columns:
        if df[sex_col].dtype == 'object':
            df['Female'] = (df[sex_col] == 'F').astype(int)
        else:
            df['Female'] = df[sex_col].astype(int)
    
    # Standardize age
    if age_col in df.columns:
        df['Age'] = df[age_col]
    
    return df

def calculate_derived_biomarkers(meta_df):
    """
    Calculate derived biomarker ratios.
    """
    df = meta_df.copy()
    
    # Calculate Aβ42 / Aβ40 ratio
    if 'Mean Aβ42 (pg/mL)' in df.columns and 'Mean Aβ40 (pg/mL)' in df.columns:
        df['Aβ42 / Aβ40'] = df['Mean Aβ42 (pg/mL)'] / df['Mean Aβ40 (pg/mL)']
    
    # Calculate pTau / AB42 ratio
    if 'Mean pTau (pg/mL)' in df.columns and 'Mean Aβ42 (pg/mL)' in df.columns:
        df['pTau / AB42'] = np.log2(df['Mean pTau (pg/mL)']) / np.log2(df['Mean Aβ42 (pg/mL)'])
    
    return df

def split_washu_cohort(expr_df, meta_df):
    """
    Split WashU cohort into typical and amyloid groups.
    """
    # Ensure indices match
    assert all(expr_df.index == meta_df.index), "Indices don't match between expression and metadata"
    
    # Create filter masks
    typical_mask = (meta_df['atbin'] == 'A-T-') & (
        (meta_df['case_at_last_followup'] == 'CO') | 
        (meta_df['case_at_last_followup'] == 'Neuropath Confirmed Control')
    )
    amyloid_mask = (meta_df['atbin'] == 'A+T+') | (meta_df['atbin'] == 'A+T-')

    
    # Apply masks
    typical_expr = expr_df.loc[typical_mask]
    typical_meta = meta_df.loc[typical_mask]
    amyloid_expr = expr_df.loc[amyloid_mask]
    amyloid_meta = meta_df.loc[amyloid_mask]
    
    return typical_expr, typical_meta, amyloid_expr, amyloid_meta

def combine_expr_meta(expr_df, meta_df, index_col=None):
    """
    Combine expression and metadata dataframes.
    """
    if index_col:
        combined = pd.merge(
            meta_df.reset_index(), 
            expr_df.reset_index(), 
            left_on=index_col,
            right_on=index_col
        ).set_index(index_col)
    else:
        combined = meta_df.join(expr_df, how='inner')
    
    return combined

# DATA LOADING FUNCTIONS

class CSFDataLoader:
    """Class to handle loading and processing of CSF biomarker datasets."""
    
    def __init__(self, data_paths=DATA_PATHS):
        self.data_paths = data_paths
        self.datasets = {}
    
    def load_ucsf_data(self):
        """Load and process UCSF typical cohort data."""
        print("Loading UCSF data...")
        
        # Load pickled data
        ucsf_expr = pd.read_pickle(self.data_paths['ucsf_expr_pickle'])
        ucsf_meta = pd.read_pickle(self.data_paths['ucsf_meta_pickle'])
        
        # Standardize index
        ucsf_meta['elab_id'] = ucsf_meta['elab_id'].astype(int)
        ucsf_meta = ucsf_meta.set_index('elab_id')
        
        # Process ADAT file for YWHAG/NPTX2 ratio
        expr_raw, col_meta, sample_meta = process_somalogic_adat(
            self.data_paths['ucsf_expr_adat'], 
            filter_failed_cols=False, 
            filter_failed_rows=True, 
            filter_non_samples=True
        )
        
        # Calculate YWHAG/NPTX2 ratio
        ywhag_nptx2_ratio = create_ywhag_nptx2_ratio(expr_raw)
        
        # Add ratio to processed data
        common_indices = ucsf_expr.index.intersection(expr_raw.index)
        ucsf_expr.loc[common_indices, 'YWHAG1_NPTX2_ratio'] = ywhag_nptx2_ratio.loc[common_indices]
        
        # Standardize demographics and apply column mapping
        ucsf_meta = standardize_demographics(ucsf_meta)
        ucsf_meta = ucsf_meta.rename(columns=STANDARD_COLUMN_MAPPING)
        
        # Calculate derived biomarkers
        ucsf_meta = calculate_derived_biomarkers(ucsf_meta)
        ucsf_meta['YWHAG1_NPTX2_ratio'] = ucsf_expr['YWHAG1_NPTX2_ratio']
        ucsf_expr = ucsf_expr.drop(['YWHAG1_NPTX2_ratio'], axis=1)
        
        # Combine expression and metadata
        ucsf_combined = combine_expr_meta(ucsf_expr, ucsf_meta, 'elab_id')
        
        self.datasets['ucsf'] = {
            'expr': ucsf_expr,
            'meta': ucsf_meta,
            'combined': ucsf_combined,
            'col_meta': col_meta
        }
        
        print(f"UCSF data loaded: {ucsf_expr.shape}")
        return self.datasets['ucsf']
    
    def load_washu_data(self):
        """Load and process WashU AD cohort data, excluding overlapping ADNI samples."""
        print("Loading WashU data...")
    
        # Load data
        washu_expr = pd.read_pickle(self.data_paths['washu_expr_pickle'])
        washu_meta = pd.read_pickle(self.data_paths['washu_meta_pickle'])
    
        # Standardize indices
        washu_expr = washu_expr.sort_values("pidn").set_index('pidn')
        washu_meta = washu_meta.sort_values("pidn").set_index('pidn')
        
        # Drop WashU samples that overlap with ADNI RIDs
        #if 'adni' in self.datasets:
            #adni_rids = set(self.datasets['adni']['typical']['meta']['RID'])
    
            # Identify WashU samples with ADNI-style PIDNs (prefix 'ADNI_')
            #washu_adni_like = washu_meta.loc[
            #    washu_meta.index.to_series().str.startswith('ADNI_')
            #].copy()
    
            # Extract numeric RID from PIDN
            #washu_adni_like['RID'] = washu_adni_like.index.str.removeprefix('ADNI_').astype(int)
    
            # Find overlapping RIDs
            #overlapped_rids = adni_rids.intersection(set(washu_adni_like['RID']))
            #overlapped_pidns = washu_adni_like.index[washu_adni_like['RID'].isin(overlapped_rids)]
    
            # Drop from both expr and meta
            #washu_expr = washu_expr.loc[~washu_expr.index.isin(overlapped_pidns)]
            #washu_meta = washu_meta.loc[~washu_meta.index.isin(overlapped_pidns)]
    
            #print(f"Removed {len(overlapped_pidns)} overlapping WashU samples with ADNI RIDs.")
    
        # Standardize demographics
        washu_meta = standardize_demographics(washu_meta)
    
        # Calculate YWHAG/NPTX2 ratio
        ywhag_nptx2_ratio = create_ywhag_nptx2_ratio(washu_expr)
        
        # Add ratio to processed data
        washu_expr.loc[:, 'YWHAG1_NPTX2_ratio'] = ywhag_nptx2_ratio

        # Split into typical and amyloid groups
        typical_expr, typical_meta, amyloid_expr, amyloid_meta = split_washu_cohort(washu_expr, washu_meta)
    
        # Combine expression and metadata
        typical_combined = combine_expr_meta(typical_expr, typical_meta, 'pidn')
        amyloid_combined = combine_expr_meta(amyloid_expr, amyloid_meta, 'pidn')
    
        self.datasets['washu'] = {
            'typical': {
                'expr': typical_expr,
                'meta': typical_meta,
                'combined': typical_combined
            },
            'amyloid': {
                'expr': amyloid_expr,
                'meta': amyloid_meta,
                'combined': amyloid_combined
            }
        }
        
        print(f"WashU data loaded - Typical: {typical_expr.shape}, Amyloid: {amyloid_expr.shape}")
        return self.datasets['washu']
    
    def load_wojtas_data(self):
        """Load and process Wojtas cohort data."""
        print("Loading Wojtas data...")
        
        # Load expression data
        wojtas_expr = pd.read_pickle(self.data_paths['wojtas_expr_pickle'])
        wojtas_expr = wojtas_expr.reset_index().rename(columns={'index': 'PIDN'}).set_index("PIDN")
        
        # Load metadata
        wojtas_meta = pd.read_excel(self.data_paths['wojtas_meta_excel'])
        wojtas_meta = wojtas_meta.set_index("PIDN").loc[:, [
            'Case', 'Age', 'Sex', 'Race.Afr', 'MoCA', 
            'Mean AB42 (pg/mL)', 'Mean tTau (pg/mL)', 'Mean pTau (pg/mL)', 
            'MS_ApoE.proteotype'
        ]]
        
        # Standardize columns with future warning fix
        wojtas_meta = wojtas_meta.rename(columns={'MS_ApoE.proteotype': 'APOE Genotype'})
        wojtas_meta['Sex'] = wojtas_meta['Sex'].replace({1: 'Male', 0: 'Female'}).infer_objects(copy=False)
        
        # Combine and split by case status
        wojtas_combined = wojtas_meta.join(wojtas_expr, how='inner')
        typical_combined = wojtas_combined[wojtas_combined['Case'] == 'Control']
        ad_combined = wojtas_combined[wojtas_combined['Case'] == 'AD']
        
        self.datasets['wojtas'] = {
            'combined': wojtas_combined,
            'typical': typical_combined,
            'ad': ad_combined
        }
        
        print(f"Wojtas data loaded: {wojtas_combined.shape}")
        return self.datasets['wojtas']
    
    def load_emory_data(self):
        """Load and process Emory cohort data."""
        print("Loading Emory data...")
        
        # Load MS data
        emory_expr = pd.read_excel(self.data_paths['emory_expr_excel'])
        emory_expr = emory_expr.rename(columns={'Unnamed: 0': 'TMT ID'}).set_index('TMT ID').T
        emory_expr.columns = [col.split('|')[0] for col in emory_expr.columns]
        
        emory_meta = pd.read_excel(self.data_paths['emory_meta_excel'])
        emory_meta = emory_meta.set_index("TMT ID").rename(columns={
            'SRM ID': 'PIDN',
            'A_42': 'Mean AB42 (pg/mL)',
            "tTau": "Mean tTau (pg/mL)",
            "pTau": "Mean pTau (pg/mL)",
            'Diagnosis': 'Case',
            'APOE': 'APOE Genotype'
        })
        
        # Process metadata with future warning fixes
        emory_meta['Race.Afr'] = (emory_meta['Race'] == 'Black or African American').astype(int)
        emory_meta['Case'] = emory_meta['Case'].replace({'Control ': 'Control'}).infer_objects(copy=False)
        emory_meta = emory_meta[emory_meta['Outlier'] != 'YES']
        
        # Combine and split
        emory_combined = emory_expr.join(emory_meta, how='inner')
        typical_combined = emory_combined[emory_combined['Case'] == 'Control']
        ad_combined = emory_combined[emory_combined['Case'] == 'AD']
        
        # Load SomaLogic data
        emory_soma_expr, emory_soma_meta = self._load_emory_somalogic()
        
        self.datasets['emory'] = {
            'ms': {
                'combined': emory_combined,
                'typical': typical_combined,
                'ad': ad_combined
            },
            'somalogic': {
                'expr': emory_soma_expr,
                'meta': emory_soma_meta
            }
        }
        
        print(f"Emory data loaded - MS: {emory_combined.shape}, SomaLogic: {emory_soma_expr.shape}")
        return self.datasets['emory']
    
    def _load_emory_somalogic(self):
        """Load Emory SomaLogic data."""
        # Load ADAT file
        adat = somadata.read_adat(f"{self.data_paths['emory_somalogic_adat']}.adat")
        
        # Process expression matrix
        expr_matrix = adat.dropna(axis=1, how='all')
        somalogic_meta = adat.index.to_frame(index=False)
        
        # Filter for human proteins
        human_columns = [col for col in expr_matrix.columns if col[8] == 'Human']
        expr_matrix_human = expr_matrix[human_columns]
        
        # Get QC info and filter
        somascan_dictionary = expr_matrix_human.columns.to_frame()
        expr_matrix_seqid = expr_matrix_human.copy()
        expr_matrix_seqid.columns = expr_matrix_seqid.columns.get_level_values('SeqId')
        
        # Set index and filter
        somalogic_meta.set_index('SubjectID', inplace=True)
        expr_matrix_seqid = expr_matrix_seqid.reset_index().set_index('SubjectID')
        
        # Remove metadata columns from expression
        columns_to_drop = [col for col in expr_matrix_seqid.columns if col in somalogic_meta.columns]
        
        # Filter QC-passed columns
        columns_passed_check = somascan_dictionary[somascan_dictionary['ColCheck'] == 'PASS']['SeqId'].values
        somalogic_expr = expr_matrix_seqid.drop(columns=columns_to_drop, axis=1)[columns_passed_check]
        
        # Load and process metadata
        emory_soma_meta = pd.read_excel(self.data_paths['emory_somalogic_meta'])
        emory_soma_meta = emory_soma_meta.rename(columns={
            'SampleID.Soma': 'SubjectID',
            'Abeta': 'Mean AB42 (pg/mL)',
            "Tau": "Mean tTau (pg/mL)",
            "pTau": "Mean pTau (pg/mL)",
            'tTau.AB42.ratio †': 'tTau/AB42'
        })
        
        # Clean and filter
        emory_soma_meta = emory_soma_meta[pd.to_numeric(emory_soma_meta['SubjectID'], errors='coerce').notna()]
        emory_soma_meta = (emory_soma_meta
                          .assign(SubjectID=lambda x: pd.to_numeric(x['SubjectID'], errors='coerce'))
                          .dropna(subset=['SubjectID'])
                          .assign(SubjectID=lambda x: x['SubjectID'].astype(int))
                          .set_index('SubjectID')
                          .loc[lambda x: x['Soma Outliers\n(N=4)'] == 0.0])
        
        # Align indices
        common_indices = somalogic_expr.index.intersection(emory_soma_meta.index)
        somalogic_expr = somalogic_expr.loc[common_indices]
        emory_soma_meta = emory_soma_meta.loc[common_indices]
        
        return somalogic_expr, emory_soma_meta
    
    def load_johnson_data(self):
        """Load and process Johnson cohort data (both cohorts)."""
        print("Loading Johnson data...")
        
        # Load Johnson 298
        johnson298_data = self._load_johnson_cohort(
            self.data_paths['johnson298_expr_excel'],
            self.data_paths['johnson298_meta_excel'],
            cohort_name="298"
        )
        
        # Load Johnson 96
        johnson96_data = self._load_johnson_cohort(
            self.data_paths['johnson96_expr_excel'],
            self.data_paths['johnson96_meta_excel'],
            cohort_name="96"
        )
        
        self.datasets['johnson'] = {
            'cohort298': johnson298_data,
            'cohort96': johnson96_data
        }
        
        print(f"Johnson data loaded - 298: {johnson298_data['combined'].shape}, 96: {johnson96_data['combined'].shape}")
        return self.datasets['johnson']
    
    def _load_johnson_cohort(self, expr_path, meta_path, cohort_name):
        """Load individual Johnson cohort."""
        # Load expression
        expr = pd.read_excel(expr_path)
        expr = expr.rename(columns={'Unnamed: 0': 'TMT ID'}).set_index('TMT ID').T
        expr.columns = [col.split('|')[0] for col in expr.columns]
        
        if cohort_name == "298":
            # Johnson 298 specific processing
            meta = pd.read_excel(meta_path).set_index('SampleID')
            meta['Sex'] = meta['Sex'].replace({1: 'Male', 0: 'Female'}).infer_objects(copy=False)
            meta['APOE.Genotype'] = meta['APOE.Genotype'].replace({
                'e4-4': 'e4/e4', 'e3-4': 'e3/e4', 'e3-3': 'e3/e3',
                'e2-3': 'e2/e3', 'e2-2': 'e2/e2', 'e2-4': 'e2/e4'
            }).infer_objects(copy=False)
            meta = meta.rename(columns={
                'AB42.ELISA': 'Mean AB42 (pg/mL)',
                "tTau.ELISA": "Mean tTau (pg/mL)",
                "pTau.ELISA": "Mean pTau (pg/mL)",
                'Group': 'Case',
                'APOE.Genotype': 'APOE Genotype'
            })
            meta['Race.Afr'] = (meta['Race'] == 'Black or African American').astype(int)
            
            combined = meta.join(expr, how='inner').reset_index().set_index('GUID')
            typical_combined = combined[combined['Case'] == 'Control']
            ad_combined = combined[combined['Case'] == 'AD']
            
        else:  # Johnson 96
            meta = pd.read_excel(meta_path).rename(columns={'batch.channel': 'PIDN'})
            meta['Sex'] = meta['Sex'].replace({1: 'Male', 0: 'Female'}).infer_objects(copy=False)
            meta = meta.rename(columns={
                'Ab42': 'Mean AB42 (pg/mL)',
                "Tau": "Mean tTau (pg/mL)",
                "ptau.ELISA": "Mean pTau (pg/mL)",
                'Moca': 'MoCA',
                'ClinicalGroup': 'Case'
            })
            meta['Case'] = meta['Case'].replace({'NORMAL': 'Control'}).infer_objects(copy=False)
            meta = meta[meta['Case'] != 'GIS']
            
            combined = meta.join(expr, how='inner')
            typical_combined = combined[combined['Case'] == 'Control']
            ad_combined = combined[combined['Case'] == 'AD'] if 'AD' in combined['Case'].values else None
        
        return {
            'combined': combined,
            'typical': typical_combined,
            'ad': ad_combined
        }
    def load_adni_data(self):
        """Load and process ADNI cohort data."""
        print("Loading ADNI data...")

        # Load typical (amyloid negative) data
        adni_typical_expr = pd.read_csv(self.data_paths['adni_typical_expr'], low_memory=False)
        adni_typical_meta = pd.read_csv(self.data_paths['adni_typical_meta'], low_memory=False)
        adni_typical_combined = pd.read_csv(self.data_paths['adni_typical_combined'], low_memory=False)

        # Load amyloid positive data
        adni_amyloid_expr = pd.read_csv(self.data_paths['adni_amyloid_expr'], low_memory=False)
        adni_amyloid_meta = pd.read_csv(self.data_paths['adni_amyloid_meta'], low_memory=False)
        adni_amyloid_combined = pd.read_csv(self.data_paths['adni_amyloid_combined'], low_memory=False)

        # Load combined cohort data (typical + amyloid)
        adni_combined_expr = pd.read_csv(self.data_paths['adni_combined_expr'], low_memory=False)
        adni_combined_meta = pd.read_csv(self.data_paths['adni_combined_meta'], low_memory=False)
        adni_combined_combined = pd.read_csv(self.data_paths['adni_combined_combined'], low_memory=False)

        # ROW-ORDER ASSUMPTION: the ADNI *_expr.csv files carry no sample ID, so expr, meta and merged
        # are paired by row position below (biomarker columns, YWHAG/NPTX2 ratio). Guard it via the
        # merged file, which holds both the meta IDs and the expression columns.
        for _name, _expr, _meta, _merged in [
            ('typical', adni_typical_expr, adni_typical_meta, adni_typical_combined),
            ('amyloid', adni_amyloid_expr, adni_amyloid_meta, adni_amyloid_combined),
            ('combined', adni_combined_expr, adni_combined_meta, adni_combined_combined),
        ]:
            _ids = ['RID', 'VISCODE', 'Somalogic_Barcode_A']
            assert _expr.index.equals(_meta.index) and _expr.index.equals(_merged.index), f"ADNI {_name}: row counts/indexes differ"
            assert _meta[_ids].equals(_merged[_ids]), f"ADNI {_name}: meta and merged sample order differ"
            assert _expr.equals(_merged[_expr.columns]), f"ADNI {_name}: expr and merged rows differ"

        # --- ADD BIOMARKERS TO EXPRESSION DATA BEFORE ANY RENAMING ---
        biomarker_mapping = {
            'Fibrinogen_RFU': '4907-56',
            'SHANK3_RFU': '13242-134', 
            'GAP43_RFU': '15325-14',
            'STMN1_RFU': '17367-5',
            'NRGN_RFU': '18303-39'
        }

        # Add biomarkers to each expression dataframe
        for biomarker_col, seqid in biomarker_mapping.items():
            if biomarker_col in adni_typical_meta.columns:
                adni_typical_expr[seqid] = adni_typical_meta[biomarker_col]
            if biomarker_col in adni_amyloid_meta.columns:
                adni_amyloid_expr[seqid] = adni_amyloid_meta[biomarker_col]
            if biomarker_col in adni_combined_meta.columns:
                adni_combined_expr[seqid] = adni_combined_meta[biomarker_col]

        # Standardize column names and variables for all metadata and combined data
        for df in [adni_typical_meta, adni_typical_combined, 
                   adni_amyloid_meta, adni_amyloid_combined,
                   adni_combined_meta, adni_combined_combined]:
            df.rename(columns=ADNI_COLUMN_MAPPING, inplace=True)
            df['Female'] = df['PTGENDER'].replace({'Male': 0, 'Female': 1}).infer_objects(copy=False)

        # DON'T rename expression data - keep SeqID format
        # for df in [adni_typical_expr, adni_amyloid_expr, adni_combined_expr]:
        #     df.rename(columns=ADNI_COLUMN_MAPPING, inplace=True)

        # --- Calculate YWHAG/NPTX2 ratio for all datasets ---
        ywhag_nptx2_ratio_typical = create_ywhag_nptx2_ratio(adni_typical_expr)
        adni_typical_combined.loc[:, 'YWHAG1_NPTX2_ratio'] = ywhag_nptx2_ratio_typical

        ywhag_nptx2_ratio_amyloid = create_ywhag_nptx2_ratio(adni_amyloid_expr)
        adni_amyloid_combined.loc[:, 'YWHAG1_NPTX2_ratio'] = ywhag_nptx2_ratio_amyloid

        ywhag_nptx2_ratio_combined = create_ywhag_nptx2_ratio(adni_combined_expr)
        adni_combined_combined.loc[:, 'YWHAG1_NPTX2_ratio'] = ywhag_nptx2_ratio_combined

        # --- Save datasets ---
        self.datasets['adni'] = {
            'typical': {
                'expr': adni_typical_expr,
                'meta': adni_typical_meta,
                'combined': adni_typical_combined
            },
            'amyloid': {
                'expr': adni_amyloid_expr,
                'meta': adni_amyloid_meta,
                'combined': adni_amyloid_combined
            },
            'combined': {
                'expr': adni_combined_expr,
                'meta': adni_combined_meta,
                'combined': adni_combined_combined
            }
        }

        print(f"ADNI data loaded - Typical: {adni_typical_combined.shape}, Amyloid: {adni_amyloid_combined.shape}, Combined: {adni_combined_combined.shape}")
        return self.datasets['adni']
    
    def load_gnpc_data(self, datasets='all'):
        """
        Load and process GNPC (Global Neurodegeneration Proteomics Consortium) data.
        """
        print("Loading GNPC data...")
        
        # Define dataset configurations
        gnpc_configs = {
            'csf_first': {
                'expr': 'gnpc_csf_first_expr',
                'meta': 'gnpc_csf_first_meta',
                'merged': 'gnpc_csf_first_merged',
                'name': 'CSF First Encounter'
            },
            'csf_long': {
                'expr': 'gnpc_csf_long_expr',
                'meta': 'gnpc_csf_long_meta',
                'merged': 'gnpc_csf_long_merged',
                'name': 'CSF Longitudinal'
            },
            'plasma_first': {
                'expr': 'gnpc_plasma_first_expr',
                'meta': 'gnpc_plasma_first_meta',
                'merged': 'gnpc_plasma_first_merged',
                'name': 'Plasma First Encounter'
            },
            'plasma_long': {
                'expr': 'gnpc_plasma_long_expr',
                'meta': 'gnpc_plasma_long_meta',
                'merged': 'gnpc_plasma_long_merged',
                'name': 'Plasma Longitudinal'
            },
            'matched_csf': {
                'expr': 'gnpc_matched_csf_expr',
                'meta': 'gnpc_matched_csf_meta',
                'merged': 'gnpc_matched_csf_merged',
                'name': 'Matched CSF'
            },
            'matched_plasma': {
                'expr': 'gnpc_matched_plasma_expr',
                'meta': 'gnpc_matched_plasma_meta',
                'merged': 'gnpc_matched_plasma_merged',
                'name': 'Matched Plasma'
            },
            'ratio': {
                'expr': 'gnpc_ratio_expr',
                'meta': 'gnpc_ratio_meta',
                'merged': 'gnpc_ratio_merged',
                'name': 'CSF/Plasma Ratio'
            }
        }
        
        # Determine which datasets to load
        if datasets == 'all':
            datasets_to_load = list(gnpc_configs.keys())
        elif datasets == 'csf':
            datasets_to_load = ['csf_first', 'csf_long']
        elif datasets == 'plasma':
            datasets_to_load = ['plasma_first', 'plasma_long']
        elif datasets == 'matched':
            datasets_to_load = ['matched_csf', 'matched_plasma', 'ratio']
        elif isinstance(datasets, list):
            datasets_to_load = datasets
        else:
            raise ValueError(f"Invalid datasets parameter: {datasets}")
        
        # Initialize GNPC storage
        self.datasets['gnpc'] = {}
        
        # Load each dataset
        for dataset_key in datasets_to_load:
            if dataset_key not in gnpc_configs:
                print(f"Warning: Unknown dataset '{dataset_key}', skipping...")
                continue
                
            config = gnpc_configs[dataset_key]
            
            try:
                # Load expression, metadata, and merged data
                expr_df = pd.read_csv(self.data_paths[config['expr']], low_memory=False)
                meta_df = pd.read_csv(self.data_paths[config['meta']], low_memory=False)
                merged_df = pd.read_csv(self.data_paths[config['merged']], low_memory=False)
                
                # Set sample_id as index for consistency with other datasets
                if 'sample_id' in expr_df.columns:
                    expr_df = expr_df.set_index('sample_id')
                if 'sample_id' in meta_df.columns:
                    meta_df = meta_df.set_index('sample_id')
                if 'sample_id' in merged_df.columns:
                    merged_df = merged_df.set_index('sample_id')
                
                # Ensure indices align
                common_indices = merged_df.index.intersection(expr_df.index).intersection(meta_df.index)
                expr_df = expr_df.loc[common_indices]
                meta_df = meta_df.loc[common_indices]
                merged_df = merged_df.loc[common_indices]
                
                # Initialize subsets with the full dataset
                subsets = {
                    'all': {
                        'expr': expr_df,
                        'meta': meta_df,
                        'combined': merged_df
                    }
                }
                
                # Split into cohorts based on Case column
                if 'Case' in merged_df.columns:
                    # Define groups: key -> list of Case values
                    groups = {
                        'control': ['Control'],
                        'ad': ['AD'],  # Amyloid samples
                        'mci': ['MCI']
                    }
                    
                    for group_key, case_values in groups.items():
                        # Create mask for this group
                        mask = merged_df['Case'].isin(case_values)
                        
                        if mask.any():
                            subsets[group_key] = {
                                'expr': expr_df.loc[mask],
                                'meta': meta_df.loc[mask],
                                'combined': merged_df.loc[mask]
                            }
                
                self.datasets['gnpc'][dataset_key] = subsets
                
                print(f"  {config['name']}: {merged_df.shape[0]} total samples")
                if 'control' in subsets:
                    print(f"    - Control: {subsets['control']['combined'].shape[0]}")
                if 'ad' in subsets:
                    print(f"    - AD: {subsets['ad']['combined'].shape[0]}")
                if 'mci' in subsets:
                    print(f"    - MCI: {subsets['mci']['combined'].shape[0]}")
                
            except FileNotFoundError as e:
                print(f"Warning: Could not load {config['name']}: {e}")
        
        print(f"GNPC data loaded: {len(self.datasets['gnpc'])} datasets")
        return self.datasets['gnpc']
    
    def load_all_datasets(self, include_gnpc=False):
        """
        Load all datasets.
        """
        print("Loading all CSF biomarker datasets...")
        
        self.load_adni_data()
        self.load_ucsf_data()
        self.load_washu_data()
        
        if include_gnpc:
            self.load_gnpc_data()
        
        print("All datasets loaded successfully!")
        return self.datasets

# MAIN EXECUTION

if __name__ == "__main__":
    # Initialize data loader
    loader = CSFDataLoader()
    
    # Load all datasets
    datasets = loader.load_all_datasets()
    
    # Example: Print summary statistics
    print("\n" + "="*50)
    print("DATASET SUMMARY")
    print("="*50)
    
    for dataset_name, data in datasets.items():
        print(f"\n{dataset_name.upper()}:")
        
        if dataset_name == 'adni':
            # Special handling for ADNI nested structure
            for subset_name, subset_data in data.items():
                if isinstance(subset_data, dict) and 'combined' in subset_data:
                    print(f"  {subset_name} combined shape: {subset_data['combined'].shape}")
                elif hasattr(subset_data, 'shape'):
                    print(f"  {subset_name} shape: {subset_data.shape}")
        elif isinstance(data, dict) and 'combined' in data:
            # Check if 'combined' is actually a DataFrame
            if hasattr(data['combined'], 'shape'):
                print(f"  Combined shape: {data['combined'].shape}")
            else:
                print(f"  Combined structure: {type(data['combined'])}")
        elif isinstance(data, dict):
            for subset_name, subset_data in data.items():
                if isinstance(subset_data, dict) and 'combined' in subset_data:
                    print(f"  {subset_name} combined shape: {subset_data['combined'].shape}")
                elif hasattr(subset_data, 'shape'):
                    print(f"  {subset_name} shape: {subset_data.shape}")
                else:
                    print(f"  {subset_name}: {type(subset_data)}")
    
    print("\nData processing completed successfully!")