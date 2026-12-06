#!/usr/bin/env python
"""
Supplementary Tables 12, 31 and 32: fibrinogen and Mediator PC1 associations in the validation cohorts.

  ST12  typical aging: fibrinogen vs neurodegeneration markers in ADNI, GNPC and Knight-ADRC
  ST31  amyloid-positive: fibrinogen vs neurodegeneration markers in Knight-ADRC and ADNI
  ST32  amyloid-positive: Mediator PC1 vs neurodegeneration markers in Knight-ADRC, ADNI and GNPC
Linear models adjusted for age and sex; Benjamini-Hochberg within each cohort's family.

Usage (from the repo root):
  python Analysis/scripts/python/supplementary_tables_12_31_32.py [--out DIR]
"""
import argparse
import contextlib
import io
import os
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("FIG_STYLE", "journal")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis" / "scripts" / "helpers" / "python"
for sub in ("", "general", "validation", "data_loading", "pathways", "mediation"):
    sys.path.insert(0, str(HELPERS / sub))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from data_loading import CSFDataLoader                                          # noqa: E402
from helper_regression import FDRBatch, recalculate_fdr_for_summary_table       # noqa: E402
from helper_validation_cohorts import prepare_validation_cohorts, run_single_panel_analysis  # noqa: E402
from helper_gnpc_loading import load_gnpc_cohort, prepare_gnpc_for_validation   # noqa: E402
from validated_mediators import VALIDATED_MEDIATOR_SEQIDS                      # noqa: E402
from extended_data_fig6 import default_gnpc_dir                                # noqa: E402
from extended_data_fig7_fig8 import _set_pc1                                   # noqa: E402

SUPP = REPO / "Results" / "Tables" / "Supplementary"
ST12 = "Supplementary Table 12 - Typical Aging Fibrinogen Associations - Validation.csv"
ST31 = "Supplementary Table 31 - Amyloid Positive Fibrinogen Associations.csv"
ST32 = "Supplementary Table 32 - Mediator PC1 Amyloid-Positive Associations.csv"
FIB, PC1 = "Fibrinogen (RFU)", "Mediator PC1"

# (cohort, FDR family, [(panel id, outcome)])
TYPICAL = [
    ("ADNI", "Typical_ADNI", [("A", "STMN1 (RFU)"), ("B", "NDG-S"), ("E", "Global Cortical Amyloid (Centiloids)"),
                              ("A ", "GAP43 (RFU)"), ("D", "NG36 (RFU)"), ("G", "SHANK3 (RFU)")]),
    ("GNPC", "Typical_GNPC", [("C", "NDG-S"), ("B", "GAP43 (RFU)"), ("E", "NG36 (RFU)"), ("H", "SHANK3 (RFU)"),
                              ("J", "STMN1 (RFU)")]),
    ("Knight-ADRC", "Typical_KnightADRC", [("D", "NDG-S"), ("C", "GAP43 (RFU)"), ("F", "NG36 (RFU)"),
                                           ("I", "SHANK3 (RFU)"), ("K", "STMN1 (RFU)")]),
]
AMYLOID = [
    ("Knight-ADRC", "Amyloid_KnightADRC", [("A", "STMN1 (RFU)"), ("B", "NDG-S"), ("A ", "GAP43 (RFU)"),
                                           ("B ", "NG36 (RFU)"), ("C", "SHANK3 (RFU)")]),
    ("ADNI", "Amyloid_ADNI", [("C", "STMN1 (RFU)"), ("D", "NDG-S"), ("E", "Global Cortical Amyloid (Centiloids)"),
                              ("D ", "GAP43 (RFU)"), ("E ", "NG36 (RFU)"), ("F", "SHANK3 (RFU)")]),
]
MEDIATOR = [
    ("Knight-ADRC", ["STMN1 (RFU)", "NDG-S"]),
    ("ADNI", ["STMN1 (RFU)", "NDG-S", "Global Cortical Amyloid (Centiloids)"]),
    ("GNPC", ["STMN1 (RFU)", "NDG-S", "GAP43 (RFU)", "NG36 (RFU)", "SHANK3 (RFU)"]),
]


@contextlib.contextmanager
def quiet():
    with contextlib.redirect_stdout(io.StringIO()):
        yield


def gnpc(subgroup):
    """GNPC first-encounter CSF with strict controls."""
    tmp = Path(tempfile.mkdtemp(prefix="gnpc_"))
    (tmp / "GNPC").mkdir()
    (tmp / "GNPC" / "cohorts_strict").symlink_to(default_gnpc_dir())
    expr, meta = load_gnpc_cohort(cohort="first_encounter_csf", subgroup=subgroup,
                                  control_type="strict", data_dir=str(tmp))
    return prepare_gnpc_for_validation(expr, meta)


def load():
    with quiet():
        loader = CSFDataLoader()
        loader.load_adni_data()
        loader.load_washu_data()
        c = prepare_validation_cohorts(loader.datasets, calculate_mediator_pc1=True)
        typical = {"ADNI": c["ADNI_typical"]["combined"], "Knight-ADRC": c["WashU_typical"]["combined"],
                   "GNPC": gnpc("control")}
        amyloid = {"ADNI": c["ADNI_amyloid"]["combined"], "Knight-ADRC": c["WashU_amyloid"]["combined"],
                   "GNPC": gnpc("ad")}
    g = amyloid["GNPC"]
    _set_pc1(g, PC1, [m for m in VALIDATED_MEDIATOR_SEQIDS if m in g.columns])
    return typical, amyloid


def batches(data, spec, is_amyloid):
    out = []
    for cohort, family, tests in spec:
        b = FDRBatch(df=data[cohort], cohort=cohort, fdr_group=family, is_amyloid=is_amyloid)
        for pid, y in tests:
            b.add(pid, x_var=FIB, y_var=y)
        with quiet():
            b.run()
        out.append(b.get_summary())
    with quiet():
        return recalculate_fdr_for_summary_table(pd.concat(out, ignore_index=True))


def mediator_pc1(data):
    out = []
    for cohort, outcomes in MEDIATOR:
        for y in outcomes:
            with quiet():
                _, table, _ = run_single_panel_analysis(df=data[cohort], cohort_name=cohort, y_var=y, x_var=PC1,
                                                        adjustment_vars=["Age", "Female"], is_amyloid=True,
                                                        save=False)
            plt.close("all")
            out.append(table)
    with quiet():
        return recalculate_fdr_for_summary_table(pd.concat(out, ignore_index=True))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--out", type=Path, default=SUPP, help="output folder (default Results/Tables/Supplementary)")
    out = ap.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    typical, amyloid = load()
    for name, table in ((ST12, batches(typical, TYPICAL, False)), (ST31, batches(amyloid, AMYLOID, True)),
                        (ST32, mediator_pc1(amyloid))):
        table.to_csv(out / name, index=False)
        print(f"{name.split(' -')[0]}: {len(table)} rows -> {out / name}")


if __name__ == "__main__":
    main()
