"""Per-SOMAmer mediator direction for Supplementary Table 21 and the Fig. 4a heatmap.

ranking_metric = indirect effect x sign(path a), the definition used for
Mediators_with_Beta_Coeffecient.csv in the pathways notebook. That file is one
row per gene (for enrichment), so it holds only one of FN1's two SOMAmers; this
file keeps one row per validated SeqID.

Run from the repo root:
  python Analysis/scripts/python/export_mediator_directions_by_seqid.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "Analysis/scripts/helpers/python" / p) for p in ("general", "mediation")]
from helper_mediation_visualization import load_mediation_results
from validated_mediators import VALIDATED_MEDIATOR_SEQIDS

OUT = ROOT / "Results/pathways/data/Mediator_Directions_by_SeqID.csv"

res = load_mediation_results(cohort="ucsf", disease="typical_discovery", technology="elisa")
sig = res["Neurodegeneration Score"]["significant_mediators"]
sig = sig[sig["Protein"].isin(VALIDATED_MEDIATOR_SEQIDS)]
annot = pd.read_pickle(ROOT / "Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl")
gene_of = dict(zip(annot["SeqId"], annot["EntrezGeneSymbol"]))

out = pd.DataFrame({
    "seqid": sig["Protein"].values,
    "gene": sig["Protein"].map(gene_of).values,
    "ranking_metric": (sig["Indirect_Effect"] * np.sign(sig["Path_a_coef"])).values,
})
out["Direction"] = np.where(out["ranking_metric"] > 0, "Positive", "Negative")
missing = sorted(set(VALIDATED_MEDIATOR_SEQIDS) - set(out["seqid"]))
if missing or out["seqid"].duplicated().any():
    raise ValueError(f"expected one row per validated SeqID; missing {missing}")
out.sort_values("ranking_metric", ascending=False).to_csv(OUT, index=False)
print(f"wrote {OUT.relative_to(ROOT)}: {len(out)} SeqIDs, {out['gene'].nunique()} genes, "
      f"{(out.Direction == 'Positive').sum()} positive / {(out.Direction == 'Negative').sum()} negative")
