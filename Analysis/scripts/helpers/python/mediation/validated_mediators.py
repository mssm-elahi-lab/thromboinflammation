# VALIDATED MEDIATOR LIST
# 53 SOMAmers (52 genes; FN1 has two) validated across cohorts (Supplementary Table 20)
# Source: Mediation - Visualization - Validation.ipynb

import os
from pathlib import Path
from safe_pickle_helper import safe_pickle_save, safe_pickle_load

# Get repository root
_REPO_ROOT = Path(__file__).resolve().parents[5]
_MEDIATOR_PICKLE_PATH = _REPO_ROOT / 'Results' / 'mediation' / 'Data' / 'validated_mediators.pkl'


def get_validated_mediators():
    """
    Load validated mediators from pickle file.
    """
    return safe_pickle_load(_MEDIATOR_PICKLE_PATH)


def save_validated_mediators(seqids, genes):
    """
    Save validated mediators to pickle file.
    """
    mediators = {
        'seqids': seqids,
        'genes': genes,
        'n_seqids': len(seqids),
        'n_genes': len(set(genes)),
        'source': 'Mediation - Visualization - Validation.ipynb'
    }
    
    # Ensure directory exists
    _MEDIATOR_PICKLE_PATH.parent.mkdir(parents=True, exist_ok=True)
    
    safe_pickle_save(mediators, _MEDIATOR_PICKLE_PATH, force=False)
    print(f"Saved validated mediators to: {_MEDIATOR_PICKLE_PATH}")


# Load mediators on import
_mediators = get_validated_mediators()
VALIDATED_MEDIATOR_SEQIDS = _mediators['seqids']
VALIDATED_MEDIATOR_GENES = _mediators['genes']

