#!/usr/bin/env python
# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = ["numpy>=2,<2.1", "pandas>=2.2", "matplotlib", "seaborn", "scipy", "networkx", "PyWGCNA", "somadata"]
# ///
"""
Extended Data Fig. 3: WPCNA of the discovery CSF proteome and cross-cohort module preservation.

Re-runs the discovery WGCNA (PyWGCNA, signed, power 15, minModuleSize 5) on the UCSF SomaScan
7k table and checks it gives 69 modules with a 116-protein thromboinflammatory module.
Panels: soft threshold, module sizes, dendrogram, module eigengene correlation and preservation
(Supplementary Table 6); module-trait, co-expression and Jaccard panels are also drawn.
Usage: python extended_data_fig3.py --repo /path/to/thromboinflammation --out OUTDIR
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import seaborn as sns
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr
import networkx as nx
import PyWGCNA

# Typography (pt at composite scale ~1)
import os
import sys
os.environ["FIG_STYLE"] = "journal"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "helpers" / "python" / "general"))
from font_config import JOURNAL_SIZES, JOURNAL_LINES, use_journal_style  # noqa: E402

use_journal_style()
J = JOURNAL_SIZES
FS = dict(tick=J["tick"], label=J["axis_label"], title=J["title"], annot=J["stats"],
          legend=J["legend"], gene=J["tick"])
LW = JOURNAL_LINES
HL = 0.8  # highlight outline (thromboinflammatory module), pt
plt.rcParams.update({
    "svg.fonttype": "none",
    "axes.titlepad": 2,
    "axes.labelpad": 1.5,
    "xtick.major.pad": 1.5,
    "ytick.major.pad": 1.5,
    "legend.handlelength": 1.2,
    "legend.borderaxespad": 0.2,
})
PAGE_W = 519  # pt, Nature double-column width (183 mm)

FIBRINOGEN_SEQID = "4907-56"
TRAITS = {"age": "Age", "sex": "Female", "csf_fibrinogen_ng_ml_imputed": "Fibrinogen"}
COHORT_LABEL = {"Knight_ADRC": "Knight-ADRC", "ADNI": "ADNI", "GNPC": "GNPC",
                "SOMAscan_Precise": "UCSF"}
COHORT_COLOR = {"SOMAscan_Precise": "lightcoral", "Knight_ADRC": "lightblue",
                "ADNI": "lightgreen", "GNPC": "lightyellow"}
PT = 1 / 72.0  # inches per pt
MINUS = "\u2013"  # negative tick values take the journal's en dash; exponents keep the true minus


def pt(w, h):
    return (w * PT, h * PT)


def mm(w, h):
    return (w / 25.4, h / 25.4)


def color_strip(ax, colors):
    """Module colour strip as vector rectangles, one per run of equal colour."""
    start = 0
    for i in range(1, len(colors) + 1):
        if i == len(colors) or colors[i] != colors[start]:
            ax.add_patch(Rectangle((start, 0), i - start, 1, facecolor=colors[start], lw=0))
            start = i
    ax.set_xlim(0, len(colors)); ax.set_ylim(0, 1)


def vector_cbar(cb):
    cb.solids.set_rasterized(False)
    cb.outline.set_linewidth(LW["axes"])


def minus_ticks(cax, ticks, axis="y"):
    """Colour-bar ticks with MINUS for negative values."""
    lab = [f"{t:g}".replace("-", MINUS) for t in ticks]
    if axis == "y":
        cax.set_yticks(ticks, lab)
    else:
        cax.set_xticks(ticks, lab)


def save(fig, out, name):
    fig.savefig(out / f"{name}.svg", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(out / f"{name}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"  saved {name}")


# Discovery WGCNA
def run_discovery_wgcna(expr_pkl, dict_pkl, workdir):
    expr = pd.read_pickle(expr_pkl)
    soma = pd.read_pickle(dict_pkl).reset_index(drop=True)
    gene_expr = expr.reindex(sorted(expr.columns), axis=1)
    gene_expr.index.name = "elab_id"
    soma = soma[soma["SeqId"].isin(gene_expr.columns)]
    gene_meta = soma.sort_values("SeqId").set_index("SeqId")
    gene_meta["gene_name"] = gene_meta["EntrezGeneSymbol"]
    w = PyWGCNA.WGCNA(name="SOMAscan_Precise", species="homo sapiens", geneExp=gene_expr,
                      outputPath=str(workdir) + "/", TPMcutoff=0, minModuleSize=5,
                      MEDissThres=0.00000001, networkType="signed",
                      powers=list(range(15, 27)), save=False)
    w.preprocess(show=False)
    w.findModules()
    w.updateGeneInfo(gene_meta)
    return w


# Panels
def panel_a(w, out):
    sft = w.sft.copy()
    sel = w.power
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=mm(92, 40))
    ax1.scatter(sft["Power"], sft["SFT.R.sq"], s=6, c="steelblue", edgecolors="black", linewidth=0.25)
    ax1.axhline(0.85, color="red", ls="--", lw=LW["data"], alpha=0.7, label="R² = 0.85 threshold")
    r = sft.loc[sft["Power"] == sel]
    ax1.scatter(r["Power"], r["SFT.R.sq"], c="red", s=25, marker="*", zorder=5, label=f"Selected (β = {sel})")
    ax1.set_ylim(0, 1)
    ax1.set_xlabel("Soft-threshold power")
    ax1.set_ylabel("Scale-free topology fit (R²)")
    ax1.set_title("Scale-free topology fit")
    ax1.legend(loc="lower right", frameon=False)
    ax2.scatter(sft["Power"], sft["mean(k)"], s=6, c="steelblue", edgecolors="black", linewidth=0.25)
    ax2.scatter(r["Power"], r["mean(k)"], c="red", s=25, marker="*", zorder=5)
    ax2.set_xlabel("Soft-threshold power")
    ax2.set_ylabel("Mean connectivity")
    ax2.set_title("Mean connectivity")
    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xticks(sft["Power"].values[::2])
    fig.tight_layout(pad=0.2, w_pad=1.0)
    save(fig, out, "Extended Data Figure 3 - A - Soft_Power_Threshold")


def panel_b(w, module, out):
    counts = w.datExpr.var["moduleColors"].value_counts().sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=mm(83, 40))
    colors = ["#808080" if m == "grey" else m for m in counts.index]
    bars = ax.bar(range(len(counts)), counts.values, color=colors, edgecolor="black", linewidth=LW["hairline"])
    idx = list(counts.index).index(module)
    bars[idx].set_edgecolor("red")
    bars[idx].set_linewidth(HL)
    ax.annotate(f"Thromboinflammatory module\n({counts[module]} proteins)",
                xy=(idx, counts[module]), xytext=(idx + 5, counts[module] + counts.max() * 0.3),
                fontsize=FS["annot"], ha="left", va="bottom",
                arrowprops=dict(arrowstyle="->", color="red", lw=LW["data"]))
    ax.set_xlabel("Module (ranked by size)", labelpad=2.5)   # no tick labels: keep the title off the axis
    ax.set_ylabel("Number of proteins")
    ax.set_title(f"Module size distribution (N = {len(counts)} modules)")
    ax.set_xticks([])
    ax.set_xlim(-1, len(counts))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(pad=0.2)
    save(fig, out, "Extended Data Figure 3 - B - Module_Size_Distribution")


def panel_c(w, expr_df, module, out):
    corr = expr_df.corr()
    link = linkage(squareform((1 - corr).values, checks=False), method="average")
    module_colors = w.datExpr.var["moduleColors"].values
    fig = plt.figure(figsize=mm(183, 44))
    ax = fig.add_axes([0.05, 0.30, 0.94, 0.60])
    d = dendrogram(link, no_labels=True, ax=ax, color_threshold=0,
                   above_threshold_color="C0")
    leaf_order = d["leaves"]
    for coll in ax.collections:
        coll.set_linewidth(LW["hairline"])
    ax.set_title("Protein dendrogram with module assignments (hierarchical clustering of "
                 f"{len(leaf_order):,} proteins)")
    ax.set_ylabel("Distance (1 − correlation)")
    ax.set_xticks([])
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    n = counts = (module_colors == module).sum()
    ax.set_ylim(0, ax.get_ylim()[1] * 1.22)   # headroom: the label sits above the dendrogram, not on it
    ax.text(0.01, 0.97, f"Thromboinflammatory module ({n} proteins)",
            transform=ax.transAxes, fontsize=FS["annot"], va="top",
            bbox=dict(boxstyle="round,pad=0.3", facecolor=module, alpha=0.5, lw=0))
    # module colour strip as a single image (keeps the SVG small)
    ax2 = fig.add_axes([0.05, 0.17, 0.94, 0.08])
    color_strip(ax2, ["#808080" if module_colors[i] == "grey" else module_colors[i] for i in leaf_order])
    ax2.set_yticks([])
    ax2.set_xticks([])
    for s in ax2.spines.values():
        s.set_visible(False)
    ax2.set_ylabel("Module", rotation=0, ha="right", va="center", fontsize=FS["label"])
    fig.text(0.52, 0.04, "Proteins (ordered by hierarchical clustering)", ha="center",
             fontsize=FS["label"])
    save(fig, out, "Extended Data Figure 3 - C - Protein_Dendrogram")
    return leaf_order


def module_trait_corr(w, meta):
    MEs = w.MEs.copy()
    MEs.index = MEs.index.astype(str)
    traits = meta.set_index("elab_id")[list(TRAITS)].rename(columns=TRAITS)
    traits.index = traits.index.astype(str)
    common = MEs.index.intersection(traits.index)
    MEs, traits = MEs.loc[common], traits.loc[common]
    corr = pd.DataFrame(index=MEs.columns, columns=traits.columns, dtype=float)
    pval = corr.copy()
    for me in MEs.columns:
        for t in traits.columns:
            x, y = MEs[me].values.astype(float), traits[t].values.astype(float)
            m = ~(np.isnan(x) | np.isnan(y))
            r, p = pearsonr(x[m], y[m])
            corr.loc[me, t], pval.loc[me, t] = r, p
    corr = corr.sort_values("Fibrinogen", ascending=False)
    return corr, pval.loc[corr.index]


def panel_d(w, meta, module, out):
    corr, pval = module_trait_corr(w, meta)
    mat = corr.T  # traits x modules
    cols = [c.replace("ME", "") for c in mat.columns]
    fig = plt.figure(figsize=mm(183, 31))
    ax = fig.add_axes([0.075, 0.36, 0.86, 0.50])
    sns.heatmap(mat, cmap="RdBu_r", center=0, vmin=-0.5, vmax=0.5, cbar=False, ax=ax,
                linewidths=LW["hairline"], linecolor="white", xticklabels=False)
    ax.set_yticklabels(mat.index, rotation=0, fontsize=FS["tick"])
    ax.tick_params(length=0)
    ax.set_ylabel("")
    # significance marks
    for j, me in enumerate(mat.columns):
        for i, t in enumerate(mat.index):
            p = pval.loc[me, t]
            star = "**" if p < 0.01 else ("*" if p < 0.05 else "")
            if star:
                ax.text(j + 0.5, i + 0.55, star, ha="center", va="center", fontsize=FS["annot"],
                        color="white" if abs(mat.loc[t, me]) > 0.3 else "black")
    j = list(mat.columns).index(f"ME{module}")
    ax.add_patch(Rectangle((j, 0), 1, mat.shape[0], fill=False, edgecolor="red", lw=HL, clip_on=False))
    ax.set_title("Module–trait relationships (Pearson r; * P < 0.05, ** P < 0.01; red box = thromboinflammatory module)",
                 fontsize=FS["title"])
    # module colour strip
    ax2 = fig.add_axes([0.075, 0.22, 0.86, 0.10])
    color_strip(ax2, ["#808080" if c == "grey" else c for c in cols])
    ax2.set_xticks([]); ax2.set_yticks([])
    for sp in ax2.spines.values():
        sp.set_visible(False)
    ax2.set_ylabel("Module", rotation=0, ha="right", va="center", fontsize=FS["tick"])
    fig.text(0.505, 0.03, "Module eigengenes, ordered by fibrinogen correlation (colour = module; see key in e)",
             ha="center", fontsize=FS["label"])
    cax = fig.add_axes([0.945, 0.36, 0.012, 0.50])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=matplotlib.colors.Normalize(-0.5, 0.5), cmap="RdBu_r"), cax=cax)
    cb.set_label("r", fontsize=FS["tick"], labelpad=1)
    cb.ax.tick_params(labelsize=FS["tick"], length=1.5)
    minus_ticks(cb.ax, [-0.5, 0, 0.5])
    vector_cbar(cb)
    save(fig, out, "Extended Data Figure 3 - D - Module_Trait_Relationships")
    return corr, pval


def panel_key(w, module, out):
    """Unlabelled module colour key (colour swatch, module name, size) placed beside panel e."""
    counts = w.datExpr.var["moduleColors"].value_counts().sort_values(ascending=False)
    n = len(counts)
    per_col = int(np.ceil(n / 2))
    fig, ax = plt.subplots(figsize=mm(72, 80))
    ax.set_xlim(0, 2); ax.set_ylim(per_col + 0.5, -2.2)
    ax.axis("off")
    ax.text(0, -1.5, "Module colour key (name, number of proteins)", fontsize=FS["title"], va="center")
    for i, (mod, sz) in enumerate(counts.items()):
        col, row = divmod(i, per_col)
        x = col * 1.0
        ax.add_patch(Rectangle((x, row - 0.35), 0.13, 0.7, facecolor="#808080" if mod == "grey" else mod,
                               edgecolor="red" if mod == module else "black", lw=HL if mod == module else LW["hairline"]))
        ax.text(x + 0.17, row, f"{mod} ({sz})", va="center", fontsize=FS["annot"],
                fontweight="bold" if mod == module else "normal", color="red" if mod == module else "black")
    save(fig, out, "Extended Data Figure 3 - E2 - Module_Colour_Key")


def panel_e(w, module, out):
    MEs = w.MEs.copy()
    me_corr = MEs.corr()
    cols = [c.replace("ME", "") for c in me_corr.index]
    strip = pd.Series(["#808080" if c == "grey" else c for c in cols], index=me_corr.index)
    g = sns.clustermap(me_corr, cmap="RdBu_r", center=0, vmin=-1, vmax=1, figsize=mm(87, 80),
                       dendrogram_ratio=(0.09, 0.10), colors_ratio=0.035,
                       row_colors=strip, col_colors=strip,
                       cbar_pos=(0.015, 0.875, 0.015, 0.10),   # top-left corner, above the row dendrogram
                       xticklabels=False, yticklabels=False)
    g.ax_heatmap.tick_params(length=0)
    g.ax_heatmap.set_xlabel("Module eigengene (colour strip = module; see key)", fontsize=FS["label"])
    g.ax_heatmap.set_ylabel("")
    g.ax_row_colors.set_xticks([])
    g.ax_col_colors.set_yticks([])
    order = g.dendrogram_row.reordered_ind
    idx = order.index(list(me_corr.index).index(f"ME{module}"))
    n = len(order)
    g.ax_heatmap.add_patch(Rectangle((0, idx), n, 1, fill=False, edgecolor="red", lw=HL, clip_on=False))
    g.ax_heatmap.add_patch(Rectangle((idx, 0), 1, n, fill=False, edgecolor="red", lw=HL, clip_on=False))
    g.ax_heatmap.annotate("Thromboinflammatory\nmodule", xy=(n, idx + 0.5),
                          xytext=(n + 1.0, idx + 0.5), textcoords="data", fontsize=FS["annot"],
                          va="center", ha="left", annotation_clip=False, color="red",
                          arrowprops=dict(arrowstyle="-", color="red", lw=LW["data"]))
    g.cax.set_title("r", fontsize=FS["tick"], pad=1.5)
    g.cax.tick_params(labelsize=FS["tick"], length=1.5)
    minus_ticks(g.cax, [-1, 0, 1])
    vector_cbar(g.ax_heatmap.collections[0].colorbar)
    g.fig.suptitle(f"Module eigengene correlation ({n} modules)",
                   fontsize=FS["title"], y=1.0)
    g.fig.savefig(out / "Extended Data Figure 3 - E - Module_Eigengene_Heatmap.svg", bbox_inches="tight", pad_inches=0.02)
    g.fig.savefig(out / "Extended Data Figure 3 - E - Module_Eigengene_Heatmap.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(g.fig)
    print("  saved Extended Data Figure 3 - E - Module_Eigengene_Heatmap")
    return me_corr


def panel_f(w, expr_df, module, out):
    var = w.datExpr.var
    prots = var.index[var["moduleColors"] == module].tolist()
    mcorr = expr_df[prots].corr()
    names = var.loc[prots, "EntrezGeneSymbol"].fillna("Unknown").astype(str).values
    g = sns.clustermap(mcorr, cmap="RdBu_r", center=0, vmin=-1, vmax=1, figsize=mm(136, 136),
                       dendrogram_ratio=(0.03, 0.08), cbar_pos=(1.20, 0.55, 0.025, 0.2),
                       xticklabels=False, yticklabels=False)
    g.ax_row_dendrogram.set_visible(False)
    g.ax_heatmap.tick_params(length=0)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")
    order = g.dendrogram_row.reordered_ind
    n = len(order)
    # gene labels alternate left / right so 116 names fit at a legible size
    for pos, i in enumerate(order):
        name = names[i]
        is_fib = "FG" in name and any(x in name for x in ("FGA", "FGB", "FGG"))
        kw = dict(fontsize=FS["gene"], va="center", clip_on=False,
                  color="red" if is_fib else "black", fontweight="bold" if is_fib else "normal")
        if pos % 2 == 0:
            g.ax_heatmap.text(-0.7, pos + 0.5, name, ha="right", **kw)
        else:
            g.ax_heatmap.text(n + 0.7, pos + 0.5, name, ha="left", **kw)
    g.cax.set_title("r", fontsize=FS["tick"], pad=1.5)
    g.cax.tick_params(labelsize=FS["tick"], length=1.5)
    minus_ticks(g.cax, [-1, 0, 1])
    vector_cbar(g.ax_heatmap.collections[0].colorbar)
    g.fig.suptitle(f"Thromboinflammatory module co-expression ({n} proteins)",
                   fontsize=FS["title"], y=1.0)
    g.fig.text(0.5, -0.005, "Proteins (ordered by hierarchical clustering; fibrinogen chains in red)",
               ha="center", fontsize=FS["label"])
    g.fig.savefig(out / "Extended Data Figure 3 - F - Thromboinflammatory_Module_Heatmap.svg", bbox_inches="tight")
    g.fig.savefig(out / "Extended Data Figure 3 - F - Thromboinflammatory_Module_Heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(g.fig)
    print("  saved Extended Data Figure 3 - F - Thromboinflammatory_Module_Heatmap")


def panel_g(pres, out):
    """Module preservation per validation cohort, with each bar's value (Supplementary Table 6)."""
    fig, ax = plt.subplots(figsize=mm(72, 62))
    x = np.arange(len(pres))
    wd = 0.36
    bars = [(-wd / 2, "Fibrinogen_Module_Membership", "Fibrinogen module membership", "indianred"),
            (wd / 2, "Coexpression_Preservation", "Co-expression preservation", "steelblue")]
    for dx, col, label, colour in bars:
        ax.bar(x + dx, pres[col], wd, label=label, color=colour, edgecolor="black", linewidth=LW["axes"])
        for i, v in enumerate(pres[col]):
            ax.annotate(f"{v:.3f}", xy=(i + dx, v + 0.015), ha="center", va="bottom", fontsize=FS["annot"])
    for i, n in enumerate(pres["N_Samples"]):
        ax.annotate(f"N = {n}", xy=(i, 0.03), ha="center", fontsize=FS["annot"], color="white")
    ax.set_xticks(x)
    ax.set_xticklabels([COHORT_LABEL.get(c, c) for c in pres["Cohort"]])
    ax.set_xlabel("Validation cohort")
    ax.set_ylabel("Preservation score")
    ax.set_title("Thromboinflammatory module\npreservation across cohorts")
    ax.legend(loc="upper center", frameon=False, ncol=1, bbox_to_anchor=(0.5, 1.0), fontsize=FS["legend"])
    ax.set_ylim(0, 1.25)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(pad=0.2)
    save(fig, out, "Extended Data Figure 3 - G - Cross_Cohort_Preservation")


def best_matches(comp, disc_module, k=5):
    row = f"SOMAscan_Precise:{disc_module}"
    J, F, P = comp.jaccard_similarity, comp.fraction, comp.P_value
    recs = []
    for coh in ["Knight_ADRC", "ADNI", "GNPC"]:
        cols = [c for c in J.columns if c.startswith(coh + ":")]
        top = J.loc[row, cols].sort_values(ascending=False).head(k)
        for rank, (col, j) in enumerate(top.items(), 1):
            mod = col.split(":")[1]
            size = int((comp.geneModules[coh]["moduleColors"] == mod).sum())
            recs.append(dict(Cohort=coh, Rank=rank, Module=mod, Jaccard=float(j),
                             Fraction=float(F.loc[row, col]), P=float(P.loc[row, col]),
                             N_module=size, N_samples=None))
    return pd.DataFrame(recs)


def panel_g1(bm, disc_module, out):
    fig, ax = plt.subplots(figsize=pt(178, 150))
    G = nx.Graph()
    center = f"UCSF\n{disc_module}"
    G.add_node(center, color=COHORT_COLOR["SOMAscan_Precise"])
    top3 = bm[bm["Rank"] <= 3]
    for _, r in top3.iterrows():
        node = f"{COHORT_LABEL[r['Cohort']]}\n{r['Module']}"
        G.add_node(node, color=COHORT_COLOR[r["Cohort"]])
        G.add_edge(center, node, weight=r["Jaccard"])
    others = [n for n in G.nodes if n != center]
    pos = {center: (0, 0)}
    for i, n in enumerate(others):
        ang = 2 * np.pi * i / len(others) + np.pi / 2
        pos[n] = (np.cos(ang), np.sin(ang))
    widths = [G[u][v]["weight"] * 60 for u, v in G.edges]
    nx.draw_networkx_edges(G, pos, ax=ax, width=widths, edge_color="gray")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=[330 if n == center else 240 for n in G.nodes],
                           node_color=[G.nodes[n]["color"] for n in G.nodes], edgecolors="black", linewidths=0.6)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=5.3)
    nx.draw_networkx_edge_labels(G, pos, ax=ax, edge_labels={(u, v): f"{G[u][v]['weight']:.3f}" for u, v in G.edges},
                                 font_size=5, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.8))
    ax.set_xlim(-1.45, 1.45)
    ax.set_ylim(-1.35, 1.35)
    ax.set_axis_off()
    ax.set_title("Jaccard similarity network\n(top-3 matching modules per cohort)", fontsize=FS["title"])
    save(fig, out, "Extended Data Figure 3 - G1 - Jaccard_Similarity_Network")


def panel_g2(bm, out):
    """Jaccard similarity of the thromboinflammatory module with its top-5 matches in each validation cohort."""
    order = ["Knight_ADRC", "ADNI", "GNPC"]
    d = bm.copy()
    d["c"] = d["Cohort"].map({c: i for i, c in enumerate(order)})
    d = d.sort_values(["c", "Rank"], ascending=[True, True]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=pt(200, 150))
    y = np.arange(len(d))[::-1]
    ax.barh(y, d["Jaccard"], color=[COHORT_COLOR[c] for c in d["Cohort"]], edgecolor="black", linewidth=0.4, height=0.75)
    for yi, (_, r) in zip(y, d.iterrows()):
        ax.text(r["Jaccard"] + 0.0015, yi, f"{r['Jaccard']:.3f}", va="center", fontsize=FS["annot"])
    ax.set_yticks(y)
    ax.set_yticklabels([f"{COHORT_LABEL[r['Cohort']]}: {r['Module']}" for _, r in d.iterrows()], fontsize=FS["annot"])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Jaccard similarity with thromboinflammatory module")
    ax.set_xlim(0, d["Jaccard"].max() * 1.35)
    ax.set_title("Best-matching validation modules\n(top 5 per cohort)")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, out, "Extended Data Figure 3 - G2 - Heatmap_Comparison")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[3])
    ap.add_argument("--expr", type=Path)
    ap.add_argument("--meta", type=Path)
    ap.add_argument("--dict", dest="dict_", type=Path)
    ap.add_argument("--comparison", type=Path)
    ap.add_argument("--table6", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    R = a.repo
    expr_pkl = a.expr or R / "Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_processed.pkl"
    meta_pkl = a.meta or R / "Data/Meta/Pickle/CSF_Somalogic7k_Typical_UCSF_meta_processed.pkl"
    dict_pkl = a.dict_ or R / "Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_columns.pkl"
    comp_p = a.comparison or R / "Results/wpcna/cross_cohort_comparison.p"
    table6 = a.table6 or R / "Results/Tables/Supplementary/Supplementary Table 6 - cross_cohort_preservation.csv"
    out = a.out
    out.mkdir(parents=True, exist_ok=True)

    print("Running discovery WGCNA ...")
    w = run_discovery_wgcna(expr_pkl, dict_pkl, out / "_wgcna_tmp")
    var = w.datExpr.var
    module = var.loc[FIBRINOGEN_SEQID, "moduleColors"]
    n_mod = (var["moduleColors"] == module).sum()
    print(f"  {var['moduleColors'].nunique()} modules; fibrinogen module = {module} ({n_mod} proteins); power = {w.power}")
    assert var["moduleColors"].nunique() == 69 and n_mod == 116, "module structure changed - stop"

    expr_df = pd.DataFrame(w.datExpr.X, index=w.datExpr.obs.index, columns=var.index)
    meta = pd.read_pickle(meta_pkl)
    pres = pd.read_csv(table6)
    comp = PyWGCNA.readComparison(str(comp_p))
    bm = best_matches(comp, module, k=5)

    print("Drawing panels ...")
    panel_a(w, out)
    panel_b(w, module, out)
    panel_c(w, expr_df, module, out)
    panel_d(w, meta, module, out)
    panel_e(w, module, out)
    panel_key(w, module, out)
    panel_f(w, expr_df, module, out)
    panel_g(pres, out)
    panel_g1(bm, module, out)
    panel_g2(bm, out)
    bm.to_csv(out / "Extended_Data_Fig_3_G1-G4_best_matching_modules.csv", index=False)
    print("Done.")


if __name__ == "__main__":
    main()
