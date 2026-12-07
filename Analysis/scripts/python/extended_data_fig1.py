#!/usr/bin/env python
"""
Extended Data Fig. 1: CDR scores and amyloid measures in the UCSF Aging Discovery Cohort.

Reads the processed UCSF table through CSFDataLoader().load_ucsf_data() (N = 66).
Panels: a, CDR total score; b, CSF Abeta42/40 vs AV45 SUVR (Pearson r over measured scans);
c, measured and regression-estimated AV45 SUVR with the 1.32 cut-off.
Estimated AV45 values are the points on the single regression line used to fill missing scans.
Usage: FIG_STYLE=journal FIG_SIZE_STEP=up python Analysis/scripts/python/extended_data_fig1.py
"""
import contextlib
import io
import itertools
import os
import sys
import warnings
from pathlib import Path

os.environ["FIG_STYLE"] = "journal"
os.environ.setdefault("FIG_SIZE_STEP", "up")
warnings.filterwarnings("ignore")

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis" / "scripts" / "helpers" / "python"
sys.path[:0] = [str(HELPERS), str(HELPERS / "general"), str(HELPERS / "pathways")]

import numpy as np                                          # noqa: E402
import matplotlib                                           # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                             # noqa: E402
from matplotlib.ticker import MaxNLocator                   # noqa: E402
from scipy import stats                                     # noqa: E402

import font_config as fc                                    # noqa: E402
from general.helper_regression import color_dict           # noqa: E402

OUT = REPO / "Results" / "Figures" / "Supplementary"
FS, LW = fc.FONT_SIZES, fc.JOURNAL_LINES
COLOR = color_dict["Discovery"]["hex"]                      # Aging Discovery Cohort colour
LIGHT = "#d9d1e8"                                           # estimated values in c
CUTOFF = 1.32
W_MM, H_MM = 59.0, 52.0                                     # three panels on a 183 mm row
MARGINS = dict(left=12.5, right=2.0, bottom=9.5, top=5.0)
AB, AV45, CDR = "Aβ42/Aβ40", "av45_standardized_uptake_value_ratio", "clinical_dementia_rating_total"


def load():
    from data_loading.data_loading import CSFDataLoader
    with contextlib.redirect_stdout(io.StringIO()):
        return CSFDataLoader().load_ucsf_data()["combined"]


def estimated_mask(u):
    """Flag the AV45 values that lie on the regression line used to fill missing scans."""
    x, y = u[AB].to_numpy(float), u[AV45].to_numpy(float)
    best, line = np.zeros(len(x), bool), None
    for i, j in itertools.combinations(range(len(x)), 2):
        if x[i] == x[j]:
            continue
        b = (y[j] - y[i]) / (x[j] - x[i])
        on = np.abs(y - (y[i] + b * (x - x[i]))) < 1e-9
        if on.sum() > best.sum():
            best, line = on, (y[i] - b * x[i], b)
    scan = u["av45_amyloid_positive"].notna().to_numpy()
    assert best.sum() > 2 and (scan == ~best).all(), "ED1: estimated AV45 values do not match the scan flag"
    return best, line


def save(fig, stem):
    with plt.rc_context({"savefig.bbox": "standard"}):
        for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
            fig.savefig(OUT / f"{stem}.{ext}", **kw)
    plt.close(fig)
    print(f"  saved {stem}")


def main():
    u = load()
    est, (a0, b0) = estimated_mask(u)
    x, y = u[AB].to_numpy(float), u[AV45].to_numpy(float)
    n_meas, n_est = int((~est).sum()), int(est.sum())
    assert (y <= CUTOFF).all(), "ED1: an AV45 SUVR above the inclusion cut-off"
    print(f"ED1: N = {len(u)}; AV45 measured {n_meas}, estimated {n_est}")

    # a: CDR total score (discrete, so one bar per score)
    cdr = u[CDR].dropna()
    counts = cdr.value_counts().sort_index()
    fig, ax = fc.journal_axes(W_MM, H_MM, **MARGINS)
    ax.bar(range(len(counts)), counts.values, width=0.6, color=COLOR, edgecolor="none")
    ax.set_xticks(range(len(counts)), [f"{v:g}" for v in counts.index])
    ax.set_xlabel("CDR total score", fontsize=FS["axis_label"])
    ax.set_ylabel("Participants (n)", fontsize=FS["axis_label"])
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    fc.journal_panel_title(ax, f"Clinical Dementia Rating (N = {len(cdr)})")
    save(fig, "Extended Data Figure 1 - A - CDR_Distribution")

    # b: CSF Abeta42/40 vs AV45 SUVR; r over the measured scans only
    r, p = stats.pearsonr(x[~est], y[~est])
    fig, ax = fc.journal_axes(W_MM, H_MM, **MARGINS)
    xs = np.linspace(x.min(), x.max(), 50)
    ax.plot(xs, a0 + b0 * xs, color="black", lw=LW["data"], zorder=1)
    ax.scatter(x[~est], y[~est], s=7, color=COLOR, edgecolors="white", linewidths=0.2, zorder=3,
               label=f"Measured (n = {n_meas})")
    ax.scatter(x[est], y[est], s=7, facecolors="white", edgecolors=COLOR, linewidths=0.5, zorder=2,
               label=f"Estimated (n = {n_est})")
    ax.set_xlabel("CSF Aβ42/Aβ40", fontsize=FS["axis_label"])
    ax.set_ylabel("AV45 SUVR", fontsize=FS["axis_label"])
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.legend(loc="lower left", fontsize=FS["legend"], frameon=False, handletextpad=0.2, borderaxespad=0.3)
    fc.journal_stats(ax, fc.format_stats_line(r, p, p_label="P", stat="r") + f", N = {n_meas}")
    fc.journal_panel_title(ax, "CSF Aβ42/Aβ40 versus amyloid PET")
    save(fig, "Extended Data Figure 1 - B - Abeta_vs_AV45_SUVR")
    print(f"  b: Pearson r = {r:.3f}, P = {p:.3g} (measured, N = {n_meas})")

    # c: AV45 SUVR, measured and estimated stacked; inclusion cut-off
    fig, ax = fc.journal_axes(W_MM, H_MM, **MARGINS)
    bins = np.linspace(min(y.min(), 0.9), CUTOFF + 0.02, 14)
    ax.hist([y[~est], y[est]], bins=bins, stacked=True, color=[COLOR, LIGHT], edgecolor="white", linewidth=0.2,
            label=[f"Measured (n = {n_meas})", f"Estimated (n = {n_est})"])
    ax.axvline(CUTOFF, color="black", lw=LW["data"], ls=(0, (3, 2)))
    ax.annotate(f"{CUTOFF} cut-off", xy=(CUTOFF, ax.get_ylim()[1]), xytext=(-2.5, 0), textcoords="offset points",
                fontsize=FS["legend"], ha="right", va="top")   # clear of the dashed line
    ax.set_xlabel("AV45 SUVR", fontsize=FS["axis_label"])
    ax.set_ylabel("Participants (n)", fontsize=FS["axis_label"])
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.legend(loc="upper left", fontsize=FS["legend"], frameon=False, handlelength=1.0, borderaxespad=0.3)
    fc.journal_panel_title(ax, f"AV45 SUVR (N = {len(y)})")
    save(fig, "Extended Data Figure 1 - C - AV45_SUVR_Distribution")


if __name__ == "__main__":
    main()
