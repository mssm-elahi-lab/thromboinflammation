"""
Simple helper function for safe pickle saving with overwrite protection.
"""

import pickle
import os


def safe_pickle_save(data, filename, force=False):
    """
    Save data to pickle file with overwrite protection.
    """
    
    # Check if file already exists
    if os.path.exists(filename) and not force:
        file_size = os.path.getsize(filename)
        print(f" WARNING: File already exists!")
        print(f"   Path: {filename}")
        print(f"   Size: {file_size / (1024**2):.1f} MB")
        print(f"   Last modified: {os.path.getmtime(filename)}")
        
        response = input("\n   Overwrite? (yes/no): ").strip().lower()
        
        if response not in ['yes', 'y']:
            print("Save cancelled.")
            return False
    
    # Save the file
    try:
        with open(filename, "wb") as f:
            pickle.dump(data, f)
        
        file_size = os.path.getsize(filename)
        print(f"Saved successfully: {file_size / (1024**2):.1f} MB")
        return True
        
    except Exception as e:
        print(f"Error saving file: {e}")
        raise


def safe_pickle_load(filename):
    """
    Load data from pickle file with basic validation.
    """
    
    if not os.path.exists(filename):
        raise FileNotFoundError(f"File not found: {filename}")
    
    file_size = os.path.getsize(filename)
    if file_size == 0:
        raise ValueError(f"File is empty (0 bytes): {filename}")
    
    print(f"Loading {file_size / (1024**2):.1f} MB from {filename}...")
    
    try:
        with open(filename, "rb") as f:
            data = pickle.load(f)
        print("Loaded successfully")
        return data
        
    except EOFError:
        raise EOFError(f"File is corrupted (cannot read): {filename}")
    except Exception as e:
        print(f"Error loading file: {e}")
        raise


# USAGE IN NOTEBOOK

"""
# Cell 1: Import helper
from safe_pickle_helper import safe_pickle_save, safe_pickle_load

# Cell 2: After running sensitivity analysis, save results
filename = "../../../Results/mediation/data/Sensitivity_Results_SOMAmer_Surrogates.pkl"
safe_pickle_save(sensitivity_results, filename)
# Will prompt for confirmation if file exists

# Cell 3: Load results for analysis
sensitivity_results = safe_pickle_load(filename)
"""
