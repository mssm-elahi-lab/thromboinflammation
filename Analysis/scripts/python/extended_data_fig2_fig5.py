#!/usr/bin/env python
"""
Extended Data Figs. 2 and 5: SomaScan technical reproducibility and immunoassay vs SomaScan.

Fig. 2 (a-d): Bland-Altman and replicate CV for duplicate CSF aliquots from two participants
(UCSF SomaScan 7k ADAT); CV% is the SD of the two replicates over their mean.
Fig. 5 (a-l): 12 immunoassay-SomaScan regressions (run_multiple_regressions, BH Q across the 12),
checked against Supplementary Table 11b before drawing. One file per panel at print size.
Usage: FIG_STYLE=journal python Analysis/scripts/python/extended_data_fig2_fig5.py [--only 2|5]
"""
import argparse
import contextlib
import importlib.util
import io
import os
import sys
import warnings
from pathlib import Path

os.environ["FIG_STYLE"] = "journal"   # before any helper imports font_config
warnings.filterwarnings("ignore")

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis" / "scripts" / "helpers" / "python"
sys.path[:0] = [str(HELPERS), str(HELPERS / "general"), str(HELPERS / "pathways"),
                str(HELPERS / "validation"), str(REPO / "Data" / "Scripts")]

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import seaborn as sns

import font_config as fc                                   # journal profile (FIG_STYLE)
from general.helper_regression import (run_multiple_regressions, color_dict,
                                       _create_adjusted_plot_data)

OUT = REPO / "Results" / "Figures" / "Supplementary"
ST11B = REPO / "Results" / "Tables" / "Supplementary" / "Supplementary Table 11 - UCSF_Validation_Results.csv"
UCSF_ADAT = REPO / "Data" / "Expr" / "Adat" / "CSF_Somalogic7k_Typical_UCSF_expr"   # no .adat suffix
CHECKER = Path(__file__).resolve().parent / "check_figure_style.py"
SEED = 42
FS = fc.FONT_SIZES
LW = fc.JOURNAL_LINES
COLOR = color_dict["Discovery"]["hex"]           # UCSF discovery cohort colour
REF_GREY = "0.6"
MM = 1 / 25.4

# Shared drawing helpers
def panel_axes(w_mm, h_mm, left=10.5, right=1.5, bottom=8.0, top=6.5):
    """Figure at print size with a fixed-margin axes box, so all panels share one plotting area."""
    fig = plt.figure(figsize=fc.journal_panel_size(w_mm, h_mm))
    ax = fig.add_axes([left / w_mm, bottom / h_mm,
                       1 - (left + right) / w_mm, 1 - (bottom + top) / h_mm])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=FS["tick"], pad=1.5)
    ax.xaxis.labelpad = 2
    ax.yaxis.labelpad = 2
    return fig, ax


def save(fig, stem):
    """SVG (editable text), PDF (TrueType) and PNG, at the exact figure size."""
    # font_config sets savefig.bbox='tight'; reset it so panels keep their print size.
    with plt.rc_context({"savefig.bbox": "standard"}):
        for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
            fig.savefig(OUT / f"{stem}.{ext}", **kw)
    plt.close(fig)
    print(f"  saved {stem}")
    return OUT / f"{stem}.svg"


def thousands(x, _):
    return f"{x:,.0f}".replace("-", "–")   # en dash for negatives (journal)


# Extended Data Fig. 2: technical reproducibility (duplicate CSF aliquots)
ED2_W, ED2_H = 89.5, 71.0
def _replicates():
    """elab_id pairs of the duplicate aliquots: Data/UCSF/replicate_pairs.csv (participant, patient_id, elab_id)."""
    import pandas as _pd
    rep = _pd.read_csv(REPO / "Data/UCSF/replicate_pairs.csv")
    return {int(k): tuple(int(x) for x in g["elab_id"]) for k, g in rep.groupby("participant")}


REPLICATES = _replicates()


def load_replicates():
    from adat_helper_functions import process_somalogic_data
    with contextlib.redirect_stdout(io.StringIO()):
        expr, _, _ = process_somalogic_data(str(UCSF_ADAT), filter_failed_cols=True,
                                            filter_failed_rows=True, filter_non_samples=True)
    out = {}
    for k, (a, b) in REPLICATES.items():
        d = pd.DataFrame({"s1": expr.loc[a].astype(float), "s2": expr.loc[b].astype(float)})
        d["mean"] = d[["s1", "s2"]].mean(axis=1)
        d["cv"] = d[["s1", "s2"]].std(axis=1, ddof=1) / d["mean"] * 100
        out[k] = d
    return out


def ed2_bland_altman(d, k):
    diff = d["s1"] - d["s2"]
    md, sd = diff.mean(), diff.std(ddof=0)                 # as in the notebook
    lo, hi = md - 1.96 * sd, md + 1.96 * sd
    fig, ax = panel_axes(ED2_W, ED2_H, left=12.5, bottom=7.0, top=4.5)
    ax.scatter(d["mean"], diff, s=1.2, color=COLOR, alpha=0.6, linewidths=0, rasterized=False)
    ax.axhline(0, color=REF_GREY, ls=":", lw=LW["axes"])
    ax.axhline(md, color="black", ls="-", lw=LW["data"],
               label=f"Mean difference ({thousands(md, None)} RFU)")
    ax.axhline(hi, color="black", ls="--", lw=LW["data"], label="95% limits of agreement")
    ax.axhline(lo, color="black", ls="--", lw=LW["data"])
    ax.xaxis.set_major_formatter(FuncFormatter(thousands))
    ax.yaxis.set_major_formatter(FuncFormatter(thousands))
    ax.set_xlabel("Mean of replicates (RFU)", fontsize=FS["axis_label"])
    ax.set_ylabel("Difference between replicates (RFU)", fontsize=FS["axis_label"])
    ax.set_title(f"Participant {k}: Bland–Altman", fontsize=FS["title"], pad=3)
    ax.legend(loc="upper right", fontsize=FS["legend"], frameon=False, handlelength=2.2)
    return fig, dict(mean_diff=md, loa_low=lo, loa_high=hi)


def ed2_cv_hist(d, k):
    cv = d["cv"]
    fig, ax = panel_axes(ED2_W, ED2_H, left=12.5, bottom=7.0, top=4.5)
    sns.histplot(cv, kde=True, bins=15, color=COLOR, ax=ax, linewidth=LW["hairline"],
                 line_kws={"linewidth": LW["data"]})
    ax.axvline(cv.mean(), color="black", ls="-", lw=LW["data"], label=f"Mean CV {cv.mean():.2f}%")
    ax.axvline(cv.median(), color="black", ls="--", lw=LW["data"], label=f"Median CV {cv.median():.2f}%")
    ax.axvline(20, color=REF_GREY, ls=":", lw=LW["data"], label="20% CV threshold")
    ax.yaxis.set_major_formatter(FuncFormatter(thousands))
    ax.set_xlabel("Replicate CV (%)", fontsize=FS["axis_label"])
    ax.set_ylabel("Aptamers (n)", fontsize=FS["axis_label"])   # one CV per SomaScan aptamer
    ax.set_title(f"Participant {k}: replicate CV", fontsize=FS["title"], pad=3)
    ax.legend(loc="upper right", fontsize=FS["legend"], frameon=False, handlelength=2.2)
    return fig, dict(mean_cv=cv.mean(), median_cv=cv.median(), pct_below_20=(cv < 20).mean() * 100,
                     n_proteins=len(cv))


def make_ed2():
    print("Extended Data Fig. 2")
    reps = load_replicates()
    svgs, stats = [], []
    # a, b = participant 1; c, d = participant 2
    for k, (la, lb) in {1: ("A", "B"), 2: ("C", "D")}.items():
        fig, s = ed2_bland_altman(reps[k], k)
        svgs.append(save(fig, f"Extended Data Figure 2 - {la} - Participant_{k}_Bland_Altman"))
        stats.append((la.lower(), f"participant {k} Bland-Altman", s))
        fig, s = ed2_cv_hist(reps[k], k)
        svgs.append(save(fig, f"Extended Data Figure 2 - {lb} - Participant_{k}_Replicate_CV"))
        stats.append((lb.lower(), f"participant {k} replicate CV", s))
    return svgs, stats


# Extended Data Fig. 5: immunoassay vs SomaScan (UCSF discovery cohort)
ED5_W, ED5_H = 59.0, 48.5
FIB = "Mean Fibrinogen (ng/mL)"
ADJ = ["Age", "Female"]
# (letter, x column, y column, adjustment, x label, y label, file stem)
ED5_SPEC = [
    ("A", FIB, "Fibrinogen (RFU)", [], "Fibrinogen ELISA", "Fibrinogen SomaScan", "Fibrinogen_ELISA_vs_SomaScan"),
    ("B", "Mean GAP43 (pg/mL)", "GAP43 (RFU)", [], "GAP43 immunoassay", "GAP43 SomaScan", "GAP43_Immunoassay_vs_SomaScan"),
    ("C", "Mean NG36 (pg/mL)", "NG36 (RFU)", [], "Neurogranin immunoassay", "NG36 SomaScan", "Neurogranin_Immunoassay_vs_SomaScan"),
    ("D", "Mean pTau (pg/mL)", "MAPT (RFU)", [], "pTau181 immunoassay", "MAPT SomaScan", "pTau_Immunoassay_vs_MAPT_SomaScan"),
    ("E", "Mean pTau (pg/mL)", "STMN1 (RFU)", [], "pTau181 immunoassay", "STMN1 SomaScan", "pTau_Immunoassay_vs_STMN1_SomaScan"),
    ("F", FIB, "STMN1 (RFU)", ADJ, "Fibrinogen ELISA", "STMN1 SomaScan", "Fibrinogen_vs_STMN1_SomaScan"),
    ("G", "Mean SNAP25 Total (pg/mL)", "SNAP25 (RFU)", [], "SNAP25 immunoassay", "SNAP25 SomaScan", "SNAP25_Immunoassay_vs_SomaScan"),
    ("H", "Mean SNAP25 Total (pg/mL)", "SHANK3 (RFU)", [], "SNAP25 immunoassay", "SHANK3 SomaScan", "SNAP25_Immunoassay_vs_SHANK3_SomaScan"),
    ("I", FIB, "SHANK3 (RFU)", ADJ, "Fibrinogen ELISA", "SHANK3 SomaScan", "Fibrinogen_vs_SHANK3_SomaScan"),
    ("J", FIB, "GAP43 (RFU)", ADJ, "Fibrinogen ELISA", "GAP43 SomaScan", "Fibrinogen_vs_GAP43_SomaScan"),
    ("K", FIB, "NG36 (RFU)", ADJ, "Fibrinogen ELISA", "NG36 SomaScan", "Fibrinogen_vs_NRGN_SomaScan"),
    ("L", FIB, "NDG-S", ADJ, "Fibrinogen ELISA", "NDG-S", "Fibrinogen_vs_NDG-S"),
]
UNITS = {FIB: "ng/mL"}


def load_ucsf():
    from data_loading.data_loading import CSFDataLoader
    from validation.helper_ucsf_validation import prepare_ucsf_for_validation
    with contextlib.redirect_stdout(io.StringIO()):
        u = CSFDataLoader().load_ucsf_data()["combined"]
        u, _ = prepare_ucsf_for_validation(u, u[[]])     # SomaScan renames + NDG-S (PCA)
    plt.close("all")
    return u


def ed5_axis_label(name, col, logged, adjusted, somascan):
    unit = "RFU" if somascan else UNITS.get(col, "pg/mL")
    if adjusted:
        return f"{name} residual" + (" (log₂)" if logged else "")
    return f"{name} (log₂ {unit})" if logged else name


def ed5_panel(u, res, beta, q, spec):
    L, xcol, ycol, adj, xname, yname, _ = spec
    d = u.dropna(subset=[xcol, ycol] + adj)
    x, y = d[xcol].astype(float), d[ycol].astype(float)
    xlog, ylog = (x > 0).all(), (y > 0).all()            # same rule as the helper
    x = np.log2(x) if xlog else x
    y = np.log2(y) if ylog else y
    if adj:
        x, y = _create_adjusted_plot_data(d, res, x, y)  # partial-regression residuals
    fig, ax = panel_axes(ED5_W, ED5_H, left=8.5, bottom=6.0, top=5.5)
    sns.regplot(x=x.values, y=y.values, ax=ax, color=COLOR, seed=SEED, truncate=False,
                scatter_kws=dict(s=4, alpha=0.75, edgecolors="white", linewidths=0.2),
                line_kws=dict(linewidth=LW["data"]))
    ax.set_xlabel(ed5_axis_label(xname, xcol, xlog, bool(adj), False), fontsize=FS["axis_label"])
    ax.set_ylabel(ed5_axis_label(yname, ycol, ylog, bool(adj), ycol != "NDG-S"), fontsize=FS["axis_label"])
    fc.journal_panel_title(ax, f"{xname} × {yname}")
    stat = "β"
    if not adj:   # one predictor: the standardized β equals Pearson's r
        r = np.corrcoef(x, y)[0, 1]
        assert abs(r - beta) < 1e-6, f"ED5 {L}: standardized beta {beta} is not Pearson r {r}"
        stat = "r"
    label = fc.format_stats_line(beta, q, p_label="Q", stat=stat)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    st = fc.journal_stats(ax, label)
    r_ = fig.canvas.get_renderer()
    box = st.get_window_extent(r_)
    pts = ax.transData.transform(np.column_stack([x.values, y.values]))
    under = sum(box.contains(*xy) for xy in pts)
    assert under == 0, f"ED5 {L}: {under} points under the statistics line"
    return fig, label


def make_ed5():
    print("Extended Data Fig. 5")
    u = load_ucsf()
    comps = [{"x_var": s[1], "y_var": s[2], "adjustment_vars": s[3]} for s in ED5_SPEC]
    with contextlib.redirect_stdout(io.StringIO()):
        results, rerun = run_multiple_regressions(u, comps)
    st = pd.read_csv(ST11B)
    if not (np.allclose(rerun["beta_x"], st["beta_x"], rtol=1e-6)
            and np.allclose(rerun["adj_p_value_x"], st["adj_p_value_x"], rtol=1e-6)
            and (rerun["x_column"].values == st["x_column"].values).all()
            and (rerun["y_column"].values == st["y_column"].values).all()):
        sys.exit("ED5: re-run regressions do not match Supplementary Table 11b; not drawing.")
    svgs, stats = [], []
    for spec, res, (_, row) in zip(ED5_SPEC, results, st.iterrows()):
        fig, label = ed5_panel(u, res, row["beta_x"], row["adj_p_value_x"], spec)
        svgs.append(save(fig, f"Extended Data Figure 5 - {spec[0]} - {spec[6]}"))
        stats.append((spec[0].lower(), label, row["beta_x"], row["adj_p_value_x"],
                      row["p_value_x"], int(row["n_complete"])))
    return svgs, stats


# Style check at print size
def check(svgs):
    spec = importlib.util.spec_from_file_location("check_figure_style", CHECKER)
    chk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(chk)
    import xml.etree.ElementTree as ET
    for f in svgs:
        root = ET.fromstring(Path(f).read_bytes())
        chk.PAGE_PT = chk.length_pt(root.get("width"))   # panel is already at print size
        chk.check(Path(f))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["2", "5"])
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    svgs = []
    if a.only in (None, "2"):
        s2, st2 = make_ed2()
        svgs += s2
        print("\nED2 statistics (descriptive):")
        for L, what, s in st2:
            print(f"  {L}  {what}: " + ", ".join(f"{k}={v:,.2f}" for k, v in s.items()))
    if a.only in (None, "5"):
        s5, st5 = make_ed5()
        svgs += s5
        print("\nED5 statistic labels vs Supplementary Table 11b (beta_x, adj_p_value_x = BH Q of 12):")
        for L, label, b, q, p, n in st5:
            plain = label.replace("$\\mathit{β}$", "β").replace("$\\mathit{Q}$", "Q").replace("$^{", "^").replace("}$", "")
            print(f"  {L}  {plain:<34}  table beta={b:.6f}  Q={q:.4g}  (raw P={p:.4g}, N={n})")
    print("\nStyle check at print size:")
    check(svgs)


if __name__ == "__main__":
    main()
