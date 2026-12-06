#!/usr/bin/env python
"""
Extended Data Figs 7 and 8: mediator and cell-type PC1 and fibrinogen associations, by cohort.

ED7: mediator PC1 vs NDG-S (discovery) and amyloid PET (ADNI), cell-type PC1 vs FA (ST26, ST30).
ED8: fibrinogen vs GAP43/NG36/SHANK3 in Knight-ADRC and ADNI amyloid(+) (ST31), mediator PC1
vs markers in GNPC amyloid(+) (ST32). Linear regression via helper_regression; PC1 via Run_PCA.
Each refit is checked against its table row; printed beta and P/Q come from the table.

Usage (from the repo root):
  python Analysis/scripts/python/extended_data_fig7_fig8.py [--only ED7|ED8]
"""
import os
os.environ["FIG_STYLE"] = "journal"   # before the helper imports

import argparse
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis" / "scripts" / "helpers" / "python"
for sub in ("", "general", "validation", "data_loading", "pathways", "mediation"):
    sys.path.insert(0, str(HELPERS / sub) if sub else str(HELPERS))

import font_config as fc                                     # noqa: E402
from font_config import format_stats_line, journal_panel_size  # noqa: E402
import data_loading as dl                                     # noqa: E402
from pca import Run_PCA                                       # noqa: E402
from helper_regression import (                               # noqa: E402
    create_comparisons, run_multiple_regressions, plot_regression,
)
from helper_validation_cohorts import prepare_validation_cohorts  # noqa: E402
from helper_gnpc_loading import load_gnpc_cohort, prepare_gnpc_for_validation  # noqa: E402
from validated_mediators import VALIDATED_MEDIATOR_SEQIDS     # noqa: E402

assert fc.STYLE == "journal", "font_config did not switch to the journal profile"
# Save each panel at exactly its slot size.
plt.rcParams["savefig.bbox"] = "standard"

OUT = REPO / "Results" / "Figures" / "Supplementary"
TABLES = REPO / "Results" / "Tables" / "Supplementary"
ST = {
    26: TABLES / "Supplementary Table 26 - Mediator PC1 Neurodegeneration Associations.csv",
    30: TABLES / "Supplementary Table 30 - Cell-Type PC1 FA Associations.csv",
    31: TABLES / "Supplementary Table 31 - Amyloid Positive Fibrinogen Associations.csv",
    32: TABLES / "Supplementary Table 32 - Mediator PC1 Amyloid-Positive Associations.csv",
}

# Slot sizes (mm). ED7: 120 x 162 mm page, 2 columns x 3 rows; ED8: 177 x 229 mm page,
# 4-column grid. Panels sit a little inside their slots to leave room for letters and gutters.
SLOT_MM = {7: (58.0, 52.0), 8: (42.0, 39.0)}
# Plot-frame margins (left, right, bottom, top, mm), the same for every panel of a figure.
# Top holds the two-line title.
MARGIN_MM = {7: (7.9, 1.3, 5.9, 5.2), 8: (7.6, 1.3, 6.0, 5.2)}

COV = ["Age", "Female"]
SLF = "FA Bilateral Superior Longitudinal Fasciculus"
PCR = "FA Bilateral Posterior Corona Radiata"
AMY = "Global Cortical Amyloid (Centiloids)"

# Cohort subtitles, as in the main figures
COHORT = {
    "ucsf": "(Aging Discovery Cohort SomaScan)",
    "adni_typ": "(ADNI Aging Validation Cohort SomaScan)",
    "knight_amy": "(Knight-ADRC Amyloid(+) Cohort SomaScan)",
    "adni_amy": "(ADNI Amyloid(+) Cohort SomaScan)",
    "gnpc_amy": "(GNPC Amyloid(+) Cohort SomaScan)",
}
COLOR = {"ucsf": "Discovery", "adni_typ": "Validation",
         "knight_amy": "Amyloid", "adni_amy": "Amyloid", "gnpc_amy": "Amyloid"}

# Plain-language variable names (sentence case) for titles and axes
NAME = {
    "Mediator PC1": "Mediator PC1", "Vascular PC1": "Vascular PC1",
    "Microglia PC1": "Microglia PC1", "Fibrinogen (RFU)": "Fibrinogen",
    "NDG-S": "NDG-S", AMY: "Amyloid PET, centiloids",
    SLF: "FA, bilateral SLF", PCR: "FA, bilateral PCR",
    "STMN1 (RFU)": "STMN1", "GAP43 (RFU)": "GAP43", "NG36 (RFU)": "NG36",   # SomaScan aptamer for NRGN
    "SHANK3 (RFU)": "SHANK3",
}

# (fig, file panel id, file description, cohort, x, y, table, table filter, label)
# ED8 A/B/D/E file ids carry a double space.
PANELS = [
    (7, "A", "Mediator PC1 vs NDG-S UCSF", "ucsf", "Mediator PC1", "NDG-S", 26, {"Center": "UCSF"}, "Q"),
    (7, "B", "Mediator PC1 vs Amyloid ADNI", "adni_typ", "Mediator PC1", AMY, 26, {"Center": "ADNI"}, "P"),
    (7, "C", "Vascular PC1 vs FA BL-SLF UCSF", "ucsf", "Vascular PC1", SLF, 30, {}, "Q"),
    (7, "D", "Vascular PC1 vs FA BL-PCR UCSF", "ucsf", "Vascular PC1", PCR, 30, {}, "Q"),
    (7, "E", "Microglia PC1 vs FA BL-SLF UCSF", "ucsf", "Microglia PC1", SLF, 30, {}, "Q"),
    (7, "F", "Microglia PC1 vs FA BL-PCR UCSF", "ucsf", "Microglia PC1", PCR, 30, {}, "Q"),
    (8, "A ", "GAP43 Knight-ADRC Amyloid+", "knight_amy", "Fibrinogen (RFU)", "GAP43 (RFU)", 31, {"cohort": "Knight-ADRC"}, "Q"),
    (8, "B ", "NRGN Knight-ADRC Amyloid+", "knight_amy", "Fibrinogen (RFU)", "NG36 (RFU)", 31, {"cohort": "Knight-ADRC"}, "Q"),
    (8, "C", "SHANK3 Knight-ADRC Amyloid+", "knight_amy", "Fibrinogen (RFU)", "SHANK3 (RFU)", 31, {"cohort": "Knight-ADRC"}, "Q"),
    (8, "D ", "GAP43 ADNI Amyloid+", "adni_amy", "Fibrinogen (RFU)", "GAP43 (RFU)", 31, {"cohort": "ADNI"}, "Q"),
    (8, "E ", "NRGN ADNI Amyloid+", "adni_amy", "Fibrinogen (RFU)", "NG36 (RFU)", 31, {"cohort": "ADNI"}, "Q"),
    (8, "F", "SHANK3 ADNI Amyloid+", "adni_amy", "Fibrinogen (RFU)", "SHANK3 (RFU)", 31, {"cohort": "ADNI"}, "Q"),
    (8, "G", "Mediator PC1 vs STMN1 GNPC Amyloid+", "gnpc_amy", "Mediator PC1", "STMN1 (RFU)", 32, {"Center": "GNPC"}, "Q"),
    (8, "H", "Mediator PC1 vs NDG-S GNPC Amyloid+", "gnpc_amy", "Mediator PC1", "NDG-S", 32, {"Center": "GNPC"}, "Q"),
    (8, "I", "Mediator PC1 vs GAP43 GNPC Amyloid+", "gnpc_amy", "Mediator PC1", "GAP43 (RFU)", 32, {"Center": "GNPC"}, "Q"),
    (8, "J", "Mediator PC1 vs NRGN GNPC Amyloid+", "gnpc_amy", "Mediator PC1", "NG36 (RFU)", 32, {"Center": "GNPC"}, "Q"),
    (8, "K", "Mediator PC1 vs SHANK3 GNPC Amyloid+", "gnpc_amy", "Mediator PC1", "SHANK3 (RFU)", 32, {"Center": "GNPC"}, "Q"),
]


# Data
def _set_pc1(df, col, cols):
    """Run_PCA on the complete rows of df[cols] and write PC1 into df[col] for those rows.
    Other rows keep their existing value (NaN if the column is new)."""
    data = df[cols].dropna()
    _, scores = Run_PCA(expr=data, meta=df.loc[data.index], hue_col="Female", close=True)
    plt.close("all")
    df.loc[scores.index, col] = scores["Dim1"]


def _bilateral(df, word_a, word_b, extra=None):
    cols = [c for c in df.columns if word_a in c.lower() and word_b in c.lower()
            and (extra is None or extra in c.lower())]
    left = [c for c in cols if ("left" in c.lower() or "_l_" in c.lower() or c.endswith("_L_fa.6")) and "fa" in c.lower()]
    right = [c for c in cols if ("right" in c.lower() or "_r_" in c.lower() or c.endswith("_R_fa.6")) and "fa" in c.lower()]
    return (df[left[0]] + df[right[0]]) / 2


def build_cohorts(need):
    datasets = dl.CSFDataLoader().load_all_datasets()
    out = {}

    if "ucsf" in need:  # discovery cohort: FA, cell-type and mediator PCs
        ucsf = datasets["ucsf"]["combined"]
        ucsf[SLF] = _bilateral(ucsf, "longitudinal", "fasciculus")
        ucsf[PCR] = _bilateral(ucsf, "corona", "radiata", extra="posterior")
        sd = pd.read_csv(REPO / "Data" / "Misc" / "Spreadsheet" / "somalogic_dictionary.csv")
        gene_to_seqids = sd.groupby("EntrezGeneSymbol")["SeqId"].apply(list).to_dict()
        de = pd.read_csv(REPO / "Results" / "scrnaseq" / "data" / "DE_results" /
                         "DE_results_all_cell_types_combined.csv")
        de = de[de["p_val_adj"] < 0.05]
        markers = {cl: [s for g in de.loc[de["cluster"] == cl, "gene"] for s in gene_to_seqids.get(g, [])]
                   for cl in np.unique(de["cluster"])}
        markers["Vascular"] = list(set(markers["Endothelial cells"]) | set(markers["Pericytes"])
                                   | set(markers["Smooth muscle cells"]))
        with open(REPO / "Results" / "mediation" / "Data" / "validated_mediators.pkl", "rb") as f:
            markers["Mediator"] = pickle.load(f)["seqids"]
        _set_pc1(ucsf, "Mediator PC1", markers["Mediator"])
        _set_pc1(ucsf, "Vascular PC1", [c for c in markers["Vascular"] if c in ucsf.columns])
        _set_pc1(ucsf, "Microglia PC1", [c for c in markers["Microglia and Macrophages"] if c in ucsf.columns])
        if "NDG-S" not in ucsf.columns:
            neuro = [c for c in ["SHANK3 (RFU)", "GAP43 (RFU)", "STMN1 (RFU)", "NG36 (RFU)"] if c in ucsf.columns] \
                or [c for c in ["13242-134", "15325-14", "17367-5", "18303-39"] if c in ucsf.columns]
            _set_pc1(ucsf, "NDG-S", neuro)
        out["ucsf"] = ucsf
        out["_mediators"] = markers["Mediator"]

    if need & {"adni_typ", "knight_amy", "adni_amy"}:  # ADNI and Knight-ADRC cohorts
        cohorts = prepare_validation_cohorts(datasets, calculate_mediator_pc1=True)
        cohorts["Knight-ADRC_typical"] = cohorts.pop("WashU_typical")
        cohorts["Knight-ADRC_amyloid"] = cohorts.pop("WashU_amyloid")
        adni_typ = cohorts["ADNI_typical"]["combined"]
        med = out.get("_mediators")
        if med is None:
            with open(REPO / "Results" / "mediation" / "Data" / "validated_mediators.pkl", "rb") as f:
                med = pickle.load(f)["seqids"]
        _set_pc1(adni_typ, "Mediator PC1", med)
        out["adni_typ"] = adni_typ
        out["knight_amy"] = cohorts["Knight-ADRC_amyloid"]["combined"]
        out["adni_amy"] = cohorts["ADNI_amyloid"]["combined"]

    if "gnpc_amy" in need:  # GNPC AD, strict controls, CSF
        expr, meta = load_gnpc_cohort(cohort="first_encounter_csf", subgroup="ad",
                                      control_type="strict", data_dir=str(REPO / "Data"))
        gnpc = prepare_gnpc_for_validation(expr, meta)
        avail = [m for m in VALIDATED_MEDIATOR_SEQIDS if m in gnpc.columns]
        _set_pc1(gnpc, "Mediator PC1", avail)
        out["gnpc_amy"] = gnpc
    return out


# Statistics from the supplementary tables
def table_row(num, x, y, filt):
    t = pd.read_csv(ST[num])
    m = (t["x_column"] == x) & (t["y_column"] == y)
    for k, v in filt.items():
        m &= t[k].astype(str).str.strip() == v
    rows = t[m]
    if len(rows) != 1:
        raise ValueError(f"ST{num}: {len(rows)} rows for {x} x {y} {filt}")
    return rows.iloc[0]


# Drawing
def _axis_label(var, logged):
    name = NAME.get(var, var)
    if name == "Fibrinogen":           # sentence case inside a label: 'log2 fibrinogen'
        name = "fibrinogen" if logged else name
    return fc.log_label(2, f" {name} (residuals)") if logged else f"{name} (residuals)"


def draw_panel(df, x, y, cohort, label_text, fig_no):
    res, _ = run_multiple_regressions(
        df, create_comparisons(x_vars=[x], y_vars=[y], adjustment_vars=COV, one_to_one=True))
    res = res[0]
    w, h = SLOT_MM[fig_no]
    fig, ax = fc.journal_axes(w, h, *MARGIN_MM[fig_no])
    plot_regression(df=df, results=res, ax=ax, plot_adjusted=True,
                    analysis=COLOR[cohort], scatter=True, point_size=3, alpha=0.6)

    # Restyle the helper's axes
    for t in list(ax.texts):          # helper's own stats box
        t.remove()
    L = fc.JOURNAL_LINES
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(L["axes"])
        ax.spines[s].set_color("black")
    ax.grid(False)
    ax.tick_params(axis="both", labelsize=fc.FONT_SIZES["tick"], width=L["ticks"],
                   length=L["tick_len"], pad=1.5)
    for line in ax.get_lines():
        line.set_linewidth(L["data"])
    for coll in ax.collections:
        if hasattr(coll, "get_offsets") and len(coll.get_offsets()):
            coll.set_linewidth(0.15)   # point edge
    plot_cols = [x, y] + COV
    d = df.dropna(subset=plot_cols)
    ax.set_xlabel(_axis_label(x, (d[x] > 0).all()), fontsize=fc.FONT_SIZES["axis_label"], labelpad=1.5)
    ax.set_ylabel(_axis_label(y, (d[y] > 0).all()), fontsize=fc.FONT_SIZES["axis_label"], labelpad=1.5)
    ax.set_title("")
    ax.text(0.03, 0.97, label_text, transform=ax.transAxes, va="top", ha="left",
            fontsize=fc.FONT_SIZES["stats"],
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=0.6))
    # Two-line title (plot title + cohort) centred on the panel so the cohort line fits the slot.
    fs, ls = fc.FONT_SIZES["title"], 1.15
    title_h_pt = fs * (1 + ls) + 3
    fig.text(0.5, 1 - 1.0 / (h / 25.4 * 72), f"{NAME.get(x, x)} × {NAME.get(y, y)}\n{COHORT[cohort]}",
             ha="center", va="top", fontsize=fs, linespacing=ls)
    assert title_h_pt / 72 * 25.4 <= MARGIN_MM[fig_no][3] + 0.1, "title taller than the top margin"
    return fig, res


def clipped_text(fig):
    """Overhang (mm per side) of drawn content beyond the slot edge."""
    r = fig.canvas.get_renderer()
    tb = fig.get_tightbbox(r)                       # inches
    w, h = fig.get_size_inches()
    over = {"left": -tb.x0, "bottom": -tb.y0, "right": tb.x1 - w, "top": tb.y1 - h}
    return {k: round(v * 25.4, 2) for k, v in over.items() if v * 25.4 > 0.05}


def save(fig, stem):
    bad = clipped_text(fig)
    if bad:
        raise RuntimeError(f"{stem}: text outside the panel: {bad}")
    for ext in ("svg", "pdf", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=600 if ext == "png" else None, bbox_inches=None)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--only", choices=["ED7", "ED8"])
    args = ap.parse_args()
    panels = [p for p in PANELS if args.only is None or f"ED{p[0]}" == args.only]
    data = build_cohorts({p[3] for p in panels})

    report = []
    for fig_no, pid, desc, cohort, x, y, tnum, filt, lab in panels:
        row = table_row(tnum, x, y, filt)
        beta, n = float(row["beta_x"]), int(row["n_complete"])
        stat = float(row["adj_p_value_x"]) if lab == "Q" else float(row["p_value_x"])
        fig, res = draw_panel(data[cohort], x, y, cohort, format_stats_line(beta, stat, p_label=lab), fig_no)
        # The refit must reproduce the table row
        if abs(res.beta_x - beta) > 5e-4 or res.n_complete != n:
            plt.close(fig)
            raise RuntimeError(f"ED{fig_no}{pid.strip()}: refit beta {res.beta_x:.4f} / N {res.n_complete} "
                               f"!= ST{tnum} beta {beta:.4f} / N {n}")
        stem = f"Extended Data Figure {fig_no} - {pid} - {desc}"
        save(fig, stem)
        report.append((f"ED{fig_no}{pid.strip().lower()}", tnum, lab, beta, stat, n, res.beta_x))
        print(f"  saved {stem}")

    print("\nPanel  Table  Label  beta (table)  P/Q (table)   N    beta (refit)")
    for p, t, lab, b, s, n, rb in report:
        print(f"{p:<6} ST{t:<4} {lab:<6} {b:>11.3f}   {s:<12.3g} {n:>4}  {rb:>10.3f}")


if __name__ == "__main__":
    main()
