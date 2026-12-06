#!/usr/bin/env python
"""
Extended Data Fig. 6 a-k: CSF fibrinogen vs GAP43, NG36, SHANK3 and STMN1 in three typical-aging cohorts.

Cohorts: ADNI, GNPC and Knight-ADRC (validation loaders in Analysis/scripts/helpers/python).
Model: linear regression on log2 RFU adjusted for age and sex, BH within each cohort (FDRBatch);
panels show partial-regression residuals. Statistics come from Supplementary Table 12, and
the script stops if the refit does not reproduce that table. Panel l is drawn by the GNPC Rmd.

Usage (from the repo root):
  uv run -q --no-project --python 3.11 --with pandas --with numpy --with scipy --with statsmodels \
      --with seaborn --with matplotlib --with somadata --with scikit-learn \
      python -I Analysis/scripts/python/extended_data_fig6.py [--out DIR] [--gnpc-cohorts DIR]
"""
import argparse
import contextlib
import io
import os
import sys
import tempfile
from pathlib import Path

os.environ["FIG_STYLE"] = "journal"          # before any helper import

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis" / "scripts" / "helpers" / "python"
for sub in ("", "general", "validation", "data_loading", "pathways", "mediation"):
    sys.path.insert(0, str(HELPERS / sub))

import font_config as fc                                              # noqa: E402
from font_config import format_stats_line, journal_panel_size, journal_panel_title, journal_stats        # noqa: E402
from helper_regression import FDRBatch, plot_regression, color_dict  # noqa: E402
from helper_validation_cohorts import prepare_validation_cohorts     # noqa: E402
from helper_gnpc_loading import load_gnpc_cohort, prepare_gnpc_for_validation  # noqa: E402
from data_loading import CSFDataLoader                               # noqa: E402

assert fc.STYLE == "journal", "font_config journal profile did not switch on"

ST12 = REPO / "Results/Tables/Supplementary/Supplementary Table 12 - Typical Aging Fibrinogen Associations - Validation.csv"
OUT = REPO / "Results/Figures/Supplementary"
SLOT_MM = (43.0, 40.0)
FS = fc.JOURNAL_SIZES
LW = fc.JOURNAL_LINES
X = "Fibrinogen (RFU)"

# Cohort titles as in the main figures.
COHORT_TITLE = {
    "ADNI": "(ADNI Aging Validation Cohort SomaScan)",
    "GNPC": "(GNPC Aging Validation Cohort SomaScan)",
    "Knight-ADRC": "(WashU Knight-ADRC Aging Validation Cohort SomaScan)",
}
COHORT_SHORT = {k: v.strip("()").split(" Aging")[0].replace("WashU ", "") for k, v in COHORT_TITLE.items()}
# Panels label NRGN by its SomaScan aptamer, NG36; file names use 'NRGN'.
MARKER = {"GAP43 (RFU)": "GAP43", "NG36 (RFU)": "NG36", "SHANK3 (RFU)": "SHANK3", "STMN1 (RFU)": "STMN1"}

# The three FDR families, one per cohort. Each entry:
# (panel id, y variable, panel letter or None for main-figure tests, file description).
BATCHES = {
    "ADNI": ("Typical_ADNI", [
        ("A", "STMN1 (RFU)", None, None),
        ("B", "NDG-S", None, None),
        ("E", "Global Cortical Amyloid (Centiloids)", None, None),
        ("A ", "GAP43 (RFU)", "a", "GAP43 ADNI Typical"),
        ("D", "NG36 (RFU)", "d", "NRGN ADNI Typical"),
        ("G", "SHANK3 (RFU)", "g", "SHANK3 ADNI Typical"),
    ]),
    "GNPC": ("Typical_GNPC", [
        ("C", "NDG-S", None, None),
        ("B", "GAP43 (RFU)", "b", "GAP43 GNPC Typical"),
        ("E", "NG36 (RFU)", "e", "NRGN GNPC Typical"),
        ("H", "SHANK3 (RFU)", "h", "SHANK3 GNPC Typical"),
        ("J", "STMN1 (RFU)", "j", "STMN1 GNPC Typical"),
    ]),
    "Knight-ADRC": ("Typical_KnightADRC", [
        ("D", "NDG-S", None, None),
        ("C", "GAP43 (RFU)", "c", "GAP43 Knight-ADRC Typical"),
        ("F", "NG36 (RFU)", "f", "NRGN Knight-ADRC Typical"),
        ("I", "SHANK3 (RFU)", "i", "SHANK3 Knight-ADRC Typical"),
        ("K", "STMN1 (RFU)", "k", "STMN1 Knight-ADRC Typical"),
    ]),
}


def file_stem(letter, desc):
    # Panel a's file name has a double space.
    sep = "  - " if letter == "a" else " - "
    return f"Extended Data Figure 6 - {letter.upper()}{sep}{desc}"


@contextlib.contextmanager
def quiet():
    """Silence the helpers' printed output."""
    with contextlib.redirect_stdout(io.StringIO()):
        yield


def load_cohorts(gnpc_cohorts_dir):
    with quiet():
        loader = CSFDataLoader()
        loader.load_adni_data()
        loader.load_washu_data()
        cohorts = prepare_validation_cohorts(loader.datasets)
    cohorts["Knight-ADRC_typical"] = cohorts.pop("WashU_typical")
    # load_gnpc_cohort reads <data_dir>/GNPC/cohorts_strict/...; point that at the GNPC cohorts.
    tmp = Path(tempfile.mkdtemp(prefix="ed6_gnpc_"))
    (tmp / "GNPC").mkdir()
    (tmp / "GNPC" / "cohorts_strict").symlink_to(gnpc_cohorts_dir)
    with quiet():
        expr, meta = load_gnpc_cohort(cohort="first_encounter_csf", subgroup="control",
                                      control_type="strict", data_dir=str(tmp))
        cohorts["GNPC_typical"] = {"combined": prepare_gnpc_for_validation(expr, meta)}
    return {"ADNI": cohorts["ADNI_typical"]["combined"],
            "GNPC": cohorts["GNPC_typical"]["combined"],
            "Knight-ADRC": cohorts["Knight-ADRC_typical"]["combined"]}


def default_gnpc_dir():
    """Local GNPC cohorts if present, else the sibling GNPC_Data_Processing repo."""
    local = REPO / "Data/GNPC/cohorts_strict"
    if (local / "first_encounter_csf/control").is_dir():
        return local
    return REPO.parent / "GNPC_Data_Processing/data/thromboinflammation_cohorts"


def run_batches(data):
    """Fit the FDR families; return the panels by letter and the combined summary."""
    panels, refit = {}, []
    for cohort, (group, entries) in BATCHES.items():
        b = FDRBatch(df=data[cohort], cohort=cohort, fdr_group=group, is_amyloid=False)
        for pid, y, letter, desc in entries:
            b.add(pid, x_var=X, y_var=y)
        with quiet():
            b.run()
        s = b.get_summary()
        refit.append(s)
        for pid, y, letter, desc in entries:
            if letter:
                panels[letter] = (b, pid, desc, cohort, y)
    return panels, pd.concat(refit, ignore_index=True)


def check_against_table(refit, st12):
    """Stop unless the refit reproduces Supplementary Table 12 for every test."""
    key = ["cohort", "y_column"]
    m = refit.merge(st12, on=key, suffixes=("_fit", "_tab"), validate="one_to_one")
    assert len(m) == len(st12) == 16, f"ST12 rows matched: {len(m)} of {len(st12)}"
    for col, tol in (("n_complete", 0), ("beta_x", 1e-6), ("p_value_x", 1e-8), ("adj_p_value_x", 1e-8)):
        diff = (m[f"{col}_fit"] - m[f"{col}_tab"]).abs().max()
        assert diff <= tol, f"refit differs from ST12 in {col} by {diff}"
    print(f"refit reproduces ST12 for all {len(m)} tests (N, beta, P, Q)")


def wrapped_title(fig, x, y_top, s, size, max_w_pt):
    """Centred title, split into two lines if wider than max_w_pt. Returns the number of lines."""
    r = fig.canvas.get_renderer()
    t = fig.text(x, y_top, s, fontsize=size, ha="center", va="top", linespacing=1.1)
    if t.get_window_extent(r).width * 72 / fig.dpi <= max_w_pt:
        return 1
    words = s.split(" ")
    cut = min(range(1, len(words)), key=lambda i: abs(len(" ".join(words[:i])) - len(" ".join(words[i:]))))
    t.set_text(" ".join(words[:cut]) + "\n" + " ".join(words[cut:]))
    assert t.get_window_extent(r).width * 72 / fig.dpi <= max_w_pt, f"title too wide: {s}"
    return 2


def assert_inside(fig, name):
    """Stop if any artist lies outside the panel slot."""
    r = fig.canvas.get_renderer()
    bb = fig.get_tightbbox(r)          # inches
    w, h = fig.get_size_inches()
    tol = 0.2 / 72
    assert bb.x0 >= -tol and bb.y0 >= -tol and bb.x1 <= w + tol and bb.y1 <= h + tol, \
        f"{name}: drawing exceeds the {SLOT_MM[0]:.0f} x {SLOT_MM[1]:.0f} mm slot: {bb}"


def draw_panel(batch, pid, cohort, y, row):
    entry = batch.entries[pid]
    res = entry.result
    fig = plt.figure(figsize=journal_panel_size(*SLOT_MM))
    ax = fig.add_axes([0.20, 0.145, 0.76, 0.76])
    # Partial-regression scatter, fit line and 95% CI.
    plot_regression(df=batch.df, results=res, ax=ax, plot_adjusted=True,
                    analysis=entry.analysis_type, scatter=True, point_size=2.5, alpha=0.55)

    # Restyle what the helper hardcodes.
    for t in list(ax.texts):          # helper's own stats box (per-call label)
        t.remove()
    ax.grid(False)
    ax.set_title("")
    for ln in ax.lines:
        ln.set_linewidth(LW["data"])
    for coll in ax.collections:
        if hasattr(coll, "get_sizes") and len(coll.get_sizes()):
            coll.set_linewidths(0.15)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(LW["axes"])
        ax.spines[side].set_color("black")
    ax.tick_params(axis="both", labelsize=FS["tick"], width=LW["ticks"], length=LW["tick_len"], pad=1.5)
    ax.locator_params(nbins=5)

    marker = MARKER[y]
    ax.set_xlabel("CSF fibrinogen (log$_2$ RFU, residual)", fontsize=FS["axis_label"], labelpad=1.5)
    ax.set_ylabel(f"CSF {marker} (log$_2$ RFU, residual)", fontsize=FS["axis_label"], labelpad=1.5)

    # Statistics from Supplementary Table 12 (Q = BH within the cohort).
    label = format_stats_line(row["beta_x"], row["adj_p_value_x"], p_label="Q")
    stat = journal_stats(ax, label)
    r = fig.canvas.get_renderer()
    bb = stat.get_window_extent(r)
    pts = np.vstack([c.get_offsets() for c in ax.collections if len(c.get_offsets())])
    under = sum(bb.contains(*xy) for xy in ax.transData.transform(pts))
    assert under == 0, f"{under} data points under the statistics label"

    journal_panel_title(ax, f"Fibrinogen × {marker} ({COHORT_SHORT[cohort]})")
    return fig, label, 1


def save(fig, stem, out):
    assert_inside(fig, stem)
    for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
        # Save at exactly the slot size (font_config defaults to a tight box).
        with plt.rc_context({"savefig.bbox": "standard"}):
            fig.savefig(out / f"{stem}.{ext}", **kw)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--gnpc-cohorts", type=Path, default=None)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    arial = font_manager.findfont("Arial", fallback_to_default=False)
    print(f"Arial: {Path(arial).name}")

    gnpc_dir = a.gnpc_cohorts or default_gnpc_dir()
    data = load_cohorts(gnpc_dir)
    print("cohort N:", {k: len(v) for k, v in data.items()})

    panels, refit = run_batches(data)
    st12 = pd.read_csv(ST12)
    check_against_table(refit, st12)
    st12 = st12.set_index(["cohort", "y_column"])

    report = []
    for letter in sorted(panels):
        batch, pid, desc, cohort, y = panels[letter]
        row = st12.loc[(cohort, y)]
        fig, label, n_lines = draw_panel(batch, pid, cohort, y, row)
        stem = file_stem(letter, desc)
        save(fig, stem, a.out)
        report.append((letter, cohort, MARKER[y], int(row["n_complete"]), row["beta_x"],
                       row["p_value_x"], row["adj_p_value_x"], label, n_lines))
        print(f"saved {stem}.{{svg,pdf,png}}")

    print("\npanel | cohort | marker | N | ST12 beta | ST12 P | ST12 Q | label drawn | subtitle lines")
    for r in report:
        print(f"{r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]:.6f} | {r[5]:.4g} | {r[6]:.4g} | {r[7]} | {r[8]}")


if __name__ == "__main__":
    main()
