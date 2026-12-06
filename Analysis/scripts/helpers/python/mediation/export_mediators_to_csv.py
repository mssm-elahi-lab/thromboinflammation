#!/usr/bin/env python3
"""
Export validated mediators from pickle to CSV for R scripts to use.
Run this script to generate the CSV file that R scripts will read.
"""

import sys
from pathlib import Path

# Add helper paths
script_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(script_dir.parent / 'general'))

from safe_pickle_helper import safe_pickle_load

# Paths
REPO_ROOT = Path(__file__).resolve().parents[5]
PICKLE_PATH = REPO_ROOT / 'Results' / 'mediation' / 'Data' / 'validated_mediators.pkl'
CSV_PATH = REPO_ROOT / 'Results' / 'mediation' / 'Data' / 'validated_mediators.csv'


ANNOTATION_PATH = REPO_ROOT / 'Data' / 'Expr' / 'Pickle' / 'CSF_Somalogic7k_Typical_UCSF_expr' / 'CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl'


def export_mediators_to_csv():
    """Write one row per validated SOMAmer: seqid and its own gene symbol.

    The pickle stores seqids and genes as separately sorted lists, so they
    cannot be zipped; each gene is looked up from the SomaScan annotation.
    """
    import pandas as pd
    mediators = safe_pickle_load(PICKLE_PATH)
    seqids = list(mediators['seqids'])
    annot = pd.read_pickle(ANNOTATION_PATH)
    gene_of = dict(zip(annot['SeqId'], annot['EntrezGeneSymbol']))
    missing = [s for s in seqids if s not in gene_of]
    if missing:
        raise ValueError(f"SeqIds without annotation: {missing}")
    genes = [gene_of[s] for s in seqids]
    if set(genes) != set(mediators['genes']):
        raise ValueError(f"Gene set differs from pickle: {sorted(set(genes) ^ set(mediators['genes']))}")
    pd.DataFrame({'seqid': seqids, 'gene': genes}).to_csv(CSV_PATH, index=False)
    print(f"Exported {len(seqids)} SeqIds ({len(set(genes))} genes) to {CSV_PATH}")
    return CSV_PATH


if __name__ == '__main__':
    export_mediators_to_csv()
