# GNPC DATA LOADING
# Load GNPC cohorts with strict/loose control definitions

import pandas as pd
import os
import sys
from pathlib import Path

# Add sibling directories to path for imports
_this_dir = Path(__file__).resolve().parent
_helpers_root = _this_dir.parent
sys.path.insert(0, str(_helpers_root / 'mediation'))
sys.path.insert(0, str(_helpers_root / 'pathways'))


def load_gnpc_cohort(cohort='first_encounter_csf', subgroup='control', control_type='strict',
                     data_dir=None):
    """
    Load GNPC cohort data from directory structure.
    """
    # Use relative path if data_dir not provided
    if data_dir is None:
        # Assuming this helper is called from notebooks, go up to project root then to Data
        data_dir = os.path.join(os.path.dirname(__file__), '../../../../Data')
    
    cohort_dir = os.path.join(data_dir, 'GNPC', f'cohorts_{control_type}', cohort, subgroup)
    base_name = f"{cohort}_{subgroup}"
    
    expr_path = os.path.join(cohort_dir, f"{base_name}_expr.csv")
    meta_path = os.path.join(cohort_dir, f"{base_name}_meta.csv")
    
    expr_df = pd.read_csv(expr_path)
    meta_df = pd.read_csv(meta_path)
    
    print(f"Loaded GNPC {cohort} {subgroup} ({control_type}): N={len(meta_df)}")
    
    return expr_df, meta_df


def prepare_gnpc_for_validation(expr_df, meta_df, somamer_ids=None, calculate_mediator_pc1=False):
    """
    Prepare GNPC data for validation analysis.
    """
    
    # Default SOMAmer mapping
    if somamer_ids is None:
        somamer_ids = {
            '13242-134': 'SHANK3 (RFU)',
            '13105-7': 'SNAP25 (RFU)',
            '15325-14': 'GAP43 (RFU)',
            '17367-5': 'STMN1 (RFU)',
            '5854-60': 'MAPT (RFU)',
            '18303-39': 'NG36 (RFU)',
            '4907-56': 'Fibrinogen (RFU)'
        }
    
    # Import validated mediator list from centralized source
    from validated_mediators import VALIDATED_MEDIATOR_SEQIDS
    mediators = VALIDATED_MEDIATOR_SEQIDS
    from pca import Run_PCA
    
    # GNPC uses seq_XXXX_XX format, convert to XXXX-XX format first
    def convert_gnpc_columns(df):
        """Convert seq_XXXX_XX to XXXX-XX format."""
        new_cols = {}
        for col in df.columns:
            if col.startswith('seq_'):
                # Convert seq_4907_56 to 4907-56
                parts = col.replace('seq_', '').split('_')
                if len(parts) == 2:
                    new_key = f"{parts[0]}-{parts[1]}"
                    new_cols[col] = new_key
        return df.rename(columns=new_cols)
    
    # Convert expression columns from seq_XXXX_XX to XXXX-XX
    expr_df = convert_gnpc_columns(expr_df.copy())
    
    # Combine expr and meta (pd.concat axis=1 pairs rows by index); fail loudly if rows are not the same samples in the same order
    assert meta_df.index.equals(expr_df.index), "GNPC meta/expr indexes differ"
    assert meta_df['sample_id'].equals(expr_df['sample_id']), "GNPC meta/expr sample_id order differs"
    combined = pd.concat([meta_df, expr_df], axis=1)
    
    # Rename metadata columns to match standard format
    combined = combined.rename(columns={
        'age_at_visit': 'Age',
        'sex': 'Female'
    })
    # GNPC codes sex 1 = male, 2 = female; Female is 0/1
    if 'Female' in combined.columns:
        sex = combined['Female']
        assert sex.dropna().isin([1, 2]).all(), f"GNPC sex values outside 1/2: {sorted(sex.dropna().unique())}"
        combined['Female'] = sex.map({1: 0, 2: 1})
    
    # Now rename SOMAmers using the mapping
    combined = combined.rename(columns=somamer_ids)
    
    print(f"  Columns after renaming: {[c for c in combined.columns if 'RFU' in c]}")
    
    # Create NDG-S (SOMAmer-based neurodegeneration score)
    
    neuro_indices = ['GAP43 (RFU)', 'NG36 (RFU)', 'STMN1 (RFU)', 'SHANK3 (RFU)']
    
    if all(idx in combined.columns for idx in neuro_indices):
        pca_model, pca_df = Run_PCA(
            combined.loc[:, neuro_indices],
            combined,
            hue_col='Female' if 'Female' in combined.columns else None,
            close=True
        )
        combined['NDG-S'] = pca_df['Dim1']
        print("Created NDG-S for GNPC")
    
    # Create mediator PC1 if requested
    if calculate_mediator_pc1:
        # Mediators are already in XXXX-XX format after conversion (line 100)
        # Check which mediators are available in the combined dataframe
        available_mediators = [m for m in mediators if m in combined.columns]
        
        if len(available_mediators) >= 10:
            pca_model, pca_df = Run_PCA(
                combined.loc[:, available_mediators],
                combined,
                hue_col='Female' if 'Female' in combined.columns else None,
                close=True
            )
            combined['Mediator PC1'] = pca_df['Dim1']
            print(f"  Created Mediator PC1 from {len(available_mediators)} mediators")
        else:
            print(f"   Not enough mediators for PCA ({len(available_mediators)} < 10)")
    
    return combined
