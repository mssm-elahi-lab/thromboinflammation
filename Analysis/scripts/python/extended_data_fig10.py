#!/usr/bin/env python
# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["numpy>=2", "pandas>=2.2", "matplotlib", "seaborn", "openpyxl"]
# ///
"""
Extended Data Fig. 10: percent mediation and SomaScan aptamer counts for the validated mediators.

Reads Supplementary Table 20 (percent mediation per cohort, SeqIds) and the SomaScan 7k SeqId-gene menu.
Panels: a, percent mediation heatmap (53 mediators x 4 cohorts); b, aptamers per gene among the
validated mediators; c, all platform aptamers for the same genes (AnalyzeSOMAmerCounts).
Descriptive only; panel b is checked against Supplementary Table 20.
Usage: uv run Analysis/scripts/python/extended_data_fig10.py [--out DIR]
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
HELPERS = REPO / "Analysis/scripts/helpers/python"
os.environ["FIG_STYLE"] = "journal"
os.environ.setdefault("FIG_SIZE_STEP", "up")       # one size step up, as ED2-ED4
sys.path.insert(0, str(HELPERS / "general"))
sys.path.insert(0, str(HELPERS / "mediation"))
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from font_config import JOURNAL_SIZES as J, JOURNAL_LINES as LW, use_journal_style  # noqa: E402
from helper_somamer_counts import AnalyzeSOMAmerCounts  # noqa: E402

use_journal_style()
plt.rcParams.update({"svg.fonttype": "none", "axes.titlepad": 2, "axes.labelpad": 1.5,
                     "xtick.major.pad": 1.5, "ytick.major.pad": 1.5})

ST20 = REPO / "Results/Tables/Supplementary/Supplementary Table 20 - Comprehensive Mediation Results.xlsx"
DICT = REPO / "Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl"
SOMAMER_NO = {"20064-24": "1", "3435-53": "2"}   # FN1's two SOMAmers, numbered as in Fig. 4a: FN1 (1), FN1 (2)
COHORTS = {  # ST20 column prefix -> tick label (cohort names as in the main figures)
    "Discovery": "Aging\nDiscovery",
    "Validation-WashU": "Knight-ADRC\nvalidation",
    "Validation-ADNI": "ADNI\nvalidation",
    "Validation-GNPC-Strict": "GNPC\nvalidation",
}
GREEN = "#00c697"  # the producer's colour (white-to-green scale, matching the R min-max heatmap)
STEM = "Extended Data Figure 10 - {} - {}"


def mm(w, h):
    return (w / 25.4, h / 25.4)


def save(fig, out, name):
    for ext, kw in (("svg", {}), ("png", {"dpi": 600})):
        fig.savefig(out / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.02, **kw)
    plt.close(fig)
    print(f"  saved {name}")


def panel_a(st20, out):
    cols = [f"{c}_Percent_Mediation" for c in COHORTS]
    d = st20[["SOMAmer_SeqId", "Gene"] + cols].copy()
    dup = d["Gene"].duplicated(keep=False)
    assert set(d.loc[dup, "SOMAmer_SeqId"].astype(str)) == set(SOMAMER_NO), "duplicated genes changed - stop"
    d["label"] = np.where(dup, d["Gene"] + " (" + d["SOMAmer_SeqId"].astype(str).map(SOMAMER_NO) + ")", d["Gene"])
    d = d.sort_values(cols[0], ascending=True)          # sorted by the discovery cohort
    mat = d.set_index("label")[cols].to_numpy(float)
    n = len(d)

    fig = plt.figure(figsize=mm(88, 156))
    ax = fig.add_axes([0.24, 0.02, 0.50, 0.90])
    cmap = LinearSegmentedColormap.from_list("white_green", ["white", GREEN], N=100)
    im = ax.pcolormesh(mat, cmap=cmap, vmin=0, vmax=100, edgecolors="lightgray", linewidth=LW["hairline"])
    ax.set_xlim(0, mat.shape[1]); ax.set_ylim(0, n)
    ax.set_xticks(np.arange(mat.shape[1]) + 0.5, list(COHORTS.values()))
    ax.set_yticks(np.arange(n) + 0.5, d["label"])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.xaxis.set_ticks_position("top")
    ax.set_ylabel("Validated mediator (gene)")
    ax.set_title(f"Percent mediation, fibrinogen → neurodegeneration\n"
                 f"({n} validated mediators, {d['Gene'].nunique()} proteins)", pad=14)
    cax = fig.add_axes([0.82, 0.70, 0.03, 0.15])
    cb = fig.colorbar(im, cax=cax, ticks=[0, 50, 100])
    cb.solids.set_rasterized(False)  # keep the whole panel vector
    cb.outline.set_linewidth(LW["axes"])
    cb.ax.tick_params(length=1.5, width=LW["ticks"])
    cb.set_label("Percent mediated (%)", fontsize=J["tick"], labelpad=2)
    save(fig, out, STEM.format("A", "Percent Mediation Heatmap"))
    return d, cols


def panel_bar(summary, title, out, letter):
    fig, ax = plt.subplots(figsize=mm(88, 52))
    x = summary["SOMAmers_Per_Gene"].astype(str)
    bars = ax.bar(x, summary["Number_of_Genes"], color=GREEN, edgecolor="black",
                  linewidth=LW["axes"], width=0.6)
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height(), f"{int(b.get_height())}",
                ha="center", va="bottom", fontsize=J["stats"])
    ax.set_xlabel("SomaScan aptamers per gene")
    ax.set_ylabel("Number of genes")
    ax.set_title(title)
    ax.set_ylim(0, summary["Number_of_Genes"].max() * 1.15)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(pad=0.2)
    save(fig, out, STEM.format(letter, "SOMAmer Distribution"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=REPO / "Results/Figures/Supplementary")
    out = ap.parse_args().out
    out.mkdir(parents=True, exist_ok=True)

    st20 = pd.read_excel(ST20)
    dic = pd.read_pickle(DICT)
    seqid_to_target = dict(zip(dic["SeqId"], dic["EntrezGeneSymbol"]))
    seqids = st20["SOMAmer_SeqId"].tolist()
    assert len(seqids) == 53 and st20["Gene"].nunique() == 52, "ST20 mediator list changed - stop"

    d, cols = panel_a(st20, out)

    tab_v, sum_v = AnalyzeSOMAmerCounts(seqids, seqid_to_target, use_all_somamers=False)
    tab_a, sum_a = AnalyzeSOMAmerCounts(seqids, seqid_to_target, use_all_somamers=True)
    # b must agree with ST20's own per-gene count
    st_sum = st20.groupby("Gene")["SOMAmers_Per_Gene"].first().value_counts().sort_index()
    assert dict(zip(sum_v["SOMAmers_Per_Gene"], sum_v["Number_of_Genes"])) == st_sum.to_dict(), \
        "panel b counts disagree with Supplementary Table 20"
    panel_bar(sum_v, f"Validated mediators: {len(tab_v)} aptamers, {tab_v['Gene_Name'].nunique()} genes",
              out, "B")
    panel_bar(sum_a, f"All SomaScan aptamers for the {tab_a['Gene_Name'].nunique()} genes (n = {len(tab_a)})",
              out, "C")

    print("Labels vs tables:")
    print(f"  a: {len(d)} mediators, {d['Gene'].nunique()} proteins (ST20 rows 53, genes 52); "
          + "; ".join(f"{c.split('_')[0]} median {d[c].median():.1f}%" for c in cols))
    print(f"  b: {dict(zip(sum_v['SOMAmers_Per_Gene'], sum_v['Number_of_Genes']))} (ST20 {st_sum.to_dict()})")
    print(f"  c: {dict(zip(sum_a['SOMAmers_Per_Gene'], sum_a['Number_of_Genes']))}, {len(tab_a)} aptamers")


if __name__ == "__main__":
    main()
