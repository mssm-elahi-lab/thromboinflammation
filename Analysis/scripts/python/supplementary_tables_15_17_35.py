"""Supplementary Tables 15, 17 and 35 from the GNPC analysis tables (strict controls).

Reads what Analysis/gnpc/GNPC_Validation_Analysis.Rmd writes to Results/GNPC/Tables/strict/ and keeps the
base-model columns under the names the Supplementary Tables use:
    ST15  CSF/plasma fibrinogen ratio and CSF neurodegeneration markers   <- GNPC_strict_3b_Ratio_to_CSF_Neuro.csv
    ST17  APOE e4 and fibrinogen                                          <- GNPC_strict_5_APOE.csv
    ST35  vascular comorbidities and fibrinogen                           <- GNPC_strict_4_Medical.csv (all columns)
Run after stage 10: python Analysis/scripts/python/supplementary_tables_15_17_35.py
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
GNPC = ROOT / "Results/GNPC/Tables/strict"
OUT = ROOT / "Results/Tables/Supplementary"

BASE = {"n": "n", "beta_base": "Beta", "se_base": "SE", "p_base": "p-value", "p_fdr_base": "FDR q"}


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    t = pd.read_csv(GNPC / "GNPC_strict_3b_Ratio_to_CSF_Neuro.csv")
    st15 = t[["Subgroup", "Marker", *BASE]].rename(columns={**BASE, "beta_base": "Beta (std)"})
    st15.to_csv(OUT / "Supplementary Table 15 - CSF Plasma Ratio Neurodegeneration.csv", index=False)

    t = pd.read_csv(GNPC / "GNPC_strict_5_APOE.csv")
    st17 = t[["Matrix", "Subgroup", *BASE]].rename(columns=BASE)
    st17.to_csv(OUT / "Supplementary Table 17 - APOE e4 Fibrinogen Association.csv", index=False)

    t = pd.read_csv(GNPC / "GNPC_strict_4_Medical.csv")
    t.to_csv(OUT / "Supplementary Table 35 - GNPC Vascular Comorbidity.csv", index=False)
    print(f"ST15 {st15.shape}, ST17 {st17.shape}, ST35 {t.shape} -> {OUT}")


if __name__ == "__main__":
    main()
