"""Build the Supplementary Tables workbook (Results/Tables/Supplementary_Tables.xlsx).

One sheet per table (lettered sheets where a table has parts) and an Index. Values come unchanged from
Results/Tables/Supplementary and the ADNI tables; columns get readable names, P and Q are rounded to three
significant figures and β to three decimals. Tables 1 and 2 are formatted tables kept as a workbook
(Supplementary Tables 1, 2 and 22.xlsx) and are copied in as they are; its ST22 sheet is a superseded placeholder
and is skipped (ST22 is built from Supplementary Table 22 - Network Annotation.csv).
Usage (repo root): python Analysis/scripts/python/build_supplementary_tables.py
"""
import math, re
from pathlib import Path
import pandas as pd
from copy import copy
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

S = Path("Results/Tables/Supplementary")
OUT = Path("Results/Tables/Supplementary_Tables.xlsx")
FORMATTED = S / "Supplementary Tables 1, 2 and 22.xlsx"
FORMATTED_TITLES = {1: "Demographics of typical aging and amyloid cohorts", 2: "Analysis subset demographics",
                    22: "Functional network annotation of mediator protein networks"}
OUT.parent.mkdir(parents=True, exist_ok=True)

def sig3(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return x
    if not math.isfinite(x) or x == 0: return x
    return float(f"{x:.3g}")

REG = {  # regression tables written by helper_regression.py
    "x_column": "Exposure", "y_column": "Outcome", "cohort": "Cohort", "Center": "Cohort", "Cohort_Type": "Group",
    "n_complete": "N", "beta_x": "β", "std_error": "SE", "p_value_x": "P", "adj_p_value_x": "Q", "r_squared": "R²",
    "prop_female": "Female (%)", "beta_Age": "β (age)", "p_value_Age": "P (age)", "beta_Female": "β (female sex)",
    "p_value_Female": "P (female sex)", "fdr_group": "BH family", "N": "N",
}
DROP = {"adjustment_vars", "adj_p_value_Age", "adj_p_value_Female", "panel_id"}
GENERIC = {"p-value": "P", "p_value": "P", "P_value": "P", "Pvalue": "P", "P-value": "P", "p (base)": "P (base)",
           "p (+APOE)": "P (+APOE)", "p (+TotalProtein)": "P (+total protein)", "p (Fib)": "P (fibrinogen)",
           "p (interaction)": "P (interaction)", "FDR q": "Q", "Adjusted P-value": "Q", "p_fdr": "Q", "p_val": "P",
           "p_val_adj": "P (Bonferroni)", "p_value_nominal": "P", "p_value_fdr": "Q", "n": "N", "N_samples": "N",
           "Beta (std)": "β (standardized)", "Beta": "β", "Estimate": "Estimate", "kME_pvalue": "P (kME)",
           "Global_Adjusted_Pvalue": "Q (all libraries)", "Library_Adjusted_Pvalue": "Q (within library)",
           "Pearson_r": "r", "rho": "ρ", "n_cases": "N (cases)", "OR_lower": "OR (95% CI lower)", "OR_upper": "OR (95% CI upper)", "Fibrinogen_MM_Pvalue": "P (fibrinogen MM)", "N_Samples": "N", "Fibrinogen_Module_Membership": "Fibrinogen module membership", "R_squared": "R²", "Clogg p": "P (Clogg)", "p_tukey": "P (Tukey)", "p_base": "P (base)",
           "p_adj": "P (adjusted model)", "p_fdr_base": "Q (base)", "p_fdr_adj": "Q (adjusted model)", "clogg_p": "P (Clogg)"}
PQ = re.compile(r"^(P|Q)\b")

def tidy(d):
    d = d.copy()
    d = d[[c for c in d.columns if c not in DROP]]
    d = d.rename(columns={c: REG.get(c, GENERIC.get(c, c.replace("_", " "))) for c in d.columns})
    for c in d.columns[d.columns.duplicated()].unique():  # e.g. n and N both -> N: coalesce, keep one
        merged = d.loc[:, d.columns == c].bfill(axis=1).iloc[:, 0]
        d = d.loc[:, d.columns != c].assign(**{c: merged})
    for c in d.columns:
        if PQ.match(str(c)):
            d[c] = d[c].map(sig3)
        elif str(c).startswith("β"):
            d[c] = pd.to_numeric(d[c], errors="coerce").round(3).where(pd.to_numeric(d[c], errors="coerce").notna(), d[c])
        elif c == "Female (%)":
            d[c] = (pd.to_numeric(d[c], errors="coerce") * 100).round(1)
    return d

def adj_note(path):
    d = pd.read_csv(path) if str(path).endswith(".csv") else None
    if d is not None and "adjustment_vars" in d:
        v = sorted(set(d["adjustment_vars"].dropna().astype(str)))
        return "Adjusted for " + "; ".join(re.sub(r"[\[\]']", "", x).replace("Female", "sex").replace("Age", "age") for x in v) + "."
    return ""

f = lambda n, stem: next(S.glob(f"Supplementary Table {n} - {stem}*"))
csv = lambda n, stem: pd.read_csv(next(S.glob(f"Supplementary Table {n} - {stem}*.csv")), low_memory=False)
xl = lambda n, stem, sh=0: pd.read_excel(next(S.glob(f"Supplementary Table {n} - {stem}*.xlsx")), sheet_name=sh)

T = []  # (sheet, number, title, dataframe, note)
def add(sheet, n, title, d, note=""):
    T.append((sheet, n, title, tidy(d), note))

add("ST3", 3, "WPCNA parameters", csv(3, "WPCNA_parameters"))
add("ST4", 4, "Module summary", csv(4, "module_summary"))
add("ST5", 5, "Thromboinflammatory module proteins with kME", csv(5, "module_proteins"))
add("ST6", 6, "Cross-cohort module preservation", csv(6, "cross_cohort_preservation"))
add("ST7", 7, "WPCNA dendrogram", xl(7, "Dendrogram"))
add("ST8", 8, "Module eigengene clinical correlations", csv(8, "ME_clinical"))
mod = pd.read_excel("Results/pathways/Data/Fibrinogen Module/Pathways_Aggregated_and_Processed.xlsx")
mod = mod[["Gene_set", "Cleaned Term", "Thematic Group", "P-value", "Adjusted P-value", "Odds Ratio", "Combined Score", "Genes"]]
add("ST9a", 9, "Thromboinflammatory module (116 proteins): top enriched GO Biological Process terms shown in Fig. 2c (Enrichr)",
    mod.rename(columns={"Gene_set": "Library", "Cleaned Term": "Term"}),
    "P is the Enrichr unadjusted P reported in Fig. 2c; Q is Benjamini–Hochberg within the library.")
add("ST9b", 9, "Pathway enrichment of the thromboinflammatory module (Enrichr)", csv(9, "pathway_enrichment"),
    "P, unadjusted Enrichr P. Q (all libraries) and Q (within library), Benjamini–Hochberg.")
add("ST10", 10, "Discovery (UCSF) fibrinogen–neurodegeneration associations, targeted immunoassay", csv(10, "Discovery"), adj_note(f(10, "Discovery (UCSF) - ELISA.csv")))
add("ST11a", 11, "Cross-platform concordance, SOMAscan vs immunoassay", csv(11, "Cross-Platform"))
add("ST11b", 11, "UCSF validation of SOMAscan surrogates", csv(11, "UCSF_Validation"), adj_note(f(11, "UCSF_Validation_Results.csv")))
add("ST12", 12, "Typical-aging fibrinogen–neurodegeneration associations, validation cohorts", csv(12, "Typical"), adj_note(f(12, "Typical Aging Fibrinogen Associations - Validation.csv")))
for n, stem, title in [(13, "Plasma", "Plasma fibrinogen and CSF neurodegeneration markers"), (14, "Total Protein", "Adjustment for total CSF protein"),
                       (15, "CSF Plasma", "CSF/plasma ratio normalization"), (16, "Mass Spec", "Mass-spectrometry replication (GNPC)"),
                       (17, "APOE e4 Fibrinogen Association", "APOE ε4 carrier status and fibrinogen"), (18, "APOE e4 Attenuation", "APOE ε4 as covariate"),
                       (19, "APOE e4 Fibrinogen Interaction", "APOE ε4 × fibrinogen interaction")]:
    add(f"ST{n}", n, title, csv(n, stem))
add("ST20", 20, "Mediation results for all validated mediators", xl(20, "Comprehensive"))
s21 = xl(21, "Mediator Cluster", None)
a21 = s21["Cluster Assignments"].copy()
a21["SeqID"] = a21["SeqID"].astype(str).str.replace("seq_", "").str.replace("_", "-")
a21["Gene"] = a21["Gene"].astype(str).str.replace(r"_\d+$", "", regex=True)
# Mediator direction and effect size, matched on SeqID (FN1 has two SOMAmers)
dirs = pd.read_csv("Results/pathways/data/Mediator_Directions_by_SeqID.csv").set_index("seqid")
a21["Direction"] = a21["SeqID"].map(dirs["Direction"])
a21["Effect_Size"] = a21["SeqID"].map(dirs["ranking_metric"])
assert a21["Direction"].notna().all()
summ = s21["Cluster Summary"].set_index("Cluster_Num")
g = a21.groupby("Cluster_Num")
summ["N_Total"] = g.size()
summ["N_Positive"] = g["Direction"].apply(lambda d: (d == "Positive").sum())
summ["N_Negative"] = g["Direction"].apply(lambda d: (d == "Negative").sum())
summ["Mean_Effect"] = g["Effect_Size"].mean()
summ["Positive_Proteins"] = g.apply(lambda d: ", ".join(d.loc[d.Direction == "Positive", "Gene"]))
summ["Negative_Proteins"] = g.apply(lambda d: ", ".join(d.loc[d.Direction == "Negative", "Gene"]))
add("ST21a", 21, "Mediator clusters: summary", summ.reset_index())
add("ST21b", 21, "Mediator clusters: assignments (53 SOMAmers, 52 genes)", a21, "FN1 is measured by two SOMAmers (3435-53, 20064-24).")
add("ST21c", 21, "Mediator clusters: cross-cohort agreement", s21["Cross-Cohort Validation"])
# ST22: the two mediator networks (proteins with three or more edges), as annotated in the September editorial
# supplement; each protein's SOMAmer, direction and ST21 cluster are added from ST21b.
n22 = pd.read_csv(S / "Supplementary Table 22 - Network Annotation.csv")
add("ST22a", 22, "Mediator networks: summary", n22)
p22 = (n22.assign(Gene=n22["Proteins"].str.split(", ")).explode("Gene")[["Network", "Assignment", "Gene"]]
       .merge(a21[["Gene", "SeqID", "Cluster_Num", "Direction"]], on="Gene", how="left", validate="one_to_many"))
assert p22["SeqID"].notna().all(), "network protein not among the ST21 mediators"
add("ST22b", 22, "Mediator networks: proteins, with their ST21 cluster", p22.rename(columns={"Cluster_Num": "ST21 cluster"}),
    "FN1 is measured by two SOMAmers (3435-53, 20064-24). ST21 cluster numbers as in ST21b.")
s23 = xl(23, "Pathway", None)
add("ST23a", 23, "Pathway enrichment, positively associated mediators", s23["Positive Mediators"], "P, unadjusted Enrichr P; Q, Benjamini–Hochberg.")
add("ST23b", 23, "Pathway enrichment, negatively associated mediators", s23["Negative Mediators"], "P, unadjusted Enrichr P; Q, Benjamini–Hochberg.")
s24 = xl(24, "Cell Type", None)
add("ST24a", 24, "Mediator expression by cell type (differential expression)", s24["DE_Results_All"], "P (Bonferroni), Seurat FindMarkers adjusted P.")
add("ST24b", 24, "Mediator cell-type summary", s24["Gene_Summary"])
add("ST24c", 24, "Hypergeometric enrichment of mediators by cell type", s24[[k for k in s24 if k.startswith("Hypergeometric")][0]])
add("ST25", 25, "Mediator PC1 loadings", csv(25, "Mediator PC1 Loadings"))
for n, stem, title in [(26, "Mediator PC1 Neuro", "Mediator PC1 and neurodegeneration markers"), (27, "Mediator PC1 FA", "Mediator PC1 and white-matter FA"),
                       (28, "WMH", "Mediator PC1 and white-matter hyperintensity volume"), (29, "FreeSurfer", "Mediator PC1 and FreeSurfer regional volumes"),
                       (30, "Cell-Type", "Cell-type PC1 and white-matter FA"), (31, "Amyloid Positive Fib", "Amyloid-positive fibrinogen–neurodegeneration associations"),
                       (32, "Mediator PC1 Amyloid", "Amyloid-positive Mediator PC1 associations")]:
    p = next(S.glob(f"Supplementary Table {n} - {stem}*.csv"))
    add(f"ST{n}", n, title, pd.read_csv(p), adj_note(p))
add("ST33a", 33, "ADNI longitudinal rates (tau PET, amyloid PET)", csv(33, "ADNI Longitudinal"))
add("ST33b", 33, "ADNI CSF pTau rate", csv(33, "ADNI pTau"))
add("ST33c", 33, "ADNI tau PET baseline, amyloid-positive (Fig. 6k)", pd.read_csv("Results/ADNI/Tables/Table_2_TAU_Regression_FullModel.csv"))
add("ST33d", 33, "ADNI ADAS-13, amyloid-positive (Fig. 6m)", pd.read_csv("Results/ADNI/Tables/Table_5a_ADAS13_LM.csv"))
add("ST33e", 33, "ADNI mediation: fibrinogen → tau PET → cognition (covariates: age, sex, time to tau PET, education; 1,000 bootstrap simulations)",
    pd.read_csv("Results/ADNI/Tables/Table_6_Mediation.csv"))  # written by ADNI_Fibrinogen_Imaging_Analysis.Rmd (table-mediation)
s34 = csv(34, "GNPC Clinical")
for k, (an, d) in enumerate(s34.groupby("Analysis", sort=False)):
    add(f"ST34{'abcdefgh'[k]}", 34, f"GNPC clinical associations: {an}", d.dropna(axis=1, how="all"))
add("ST35", 35, "GNPC vascular comorbidity and fibrinogen", csv(35, "GNPC Vascular"))

# ---------- write ----------
wb = Workbook(); ix = wb.active; ix.title = "Index"
ix.append(["Sheet", "Supplementary Table", "Title", "Rows", "Note"])
for c in ix[1]: c.font = Font(bold=True)
italic = re.compile(r"^(P|Q|N|R²|r)\b")
for sheet, n, title, d, note in T:
    ix.append([sheet, n, title, len(d), note])
    ws = wb.create_sheet(sheet)
    ws.append([f"Supplementary Table {n}. {title}"]); ws["A1"].font = Font(bold=True, size=12)
    if note:
        ws.append([note]); ws["A2"].font = Font(italic=False, color="555555")
    ws.append([])
    hr = ws.max_row + 1
    ws.append([str(c) for c in d.columns])
    for c in ws[hr]:
        c.font = Font(bold=True, italic=bool(italic.match(str(c.value))))
        c.fill = PatternFill("solid", fgColor="EEF1F5"); c.alignment = Alignment(wrap_text=True, vertical="top")
    for row in d.itertuples(index=False):
        ws.append([None if (isinstance(v, float) and math.isnan(v)) else v for v in row])
    for j, c in enumerate(d.columns, 1):
        ws.column_dimensions[get_column_letter(j)].width = min(40, max(9, len(str(c)) + 2))
    ws.freeze_panes = ws.cell(hr + 1, 1)
fmt = load_workbook(FORMATTED)
for name in fmt.sheetnames:
    n = int(name[2:])
    if n == 22:   # superseded placeholder; ST22 is built above
        continue
    src = fmt[name]
    ws = wb.create_sheet(name, next((k for k, w in enumerate(wb.worksheets) if w.title != "Index"
                                     and int(re.match(r"ST(\d+)", w.title).group(1)) > n), len(wb.worksheets)))
    for row in src.iter_rows():
        for c in row:
            d = ws.cell(row=c.row, column=c.column, value=c.value)
            if c.has_style:
                d.font, d.fill, d.border = copy(c.font), copy(c.fill), copy(c.border)
                d.alignment, d.number_format = copy(c.alignment), c.number_format
    for rng in src.merged_cells.ranges:
        ws.merge_cells(str(rng))
    for k, dim in src.column_dimensions.items():
        ws.column_dimensions[k].width = dim.width
    rows_n = sum(1 for r in src.iter_rows(values_only=True) if sum(v is not None for v in r) >= 2) - 1
    ix.append([name, n, FORMATTED_TITLES[n], rows_n, ""])
rows = sorted(list(ix.iter_rows(min_row=2, values_only=True)), key=lambda r: (r[1], r[0] or ""))
ix.delete_rows(2, ix.max_row)
for r in rows: ix.append(list(r))
for col, w in zip("ABCDE", (9, 10, 70, 7, 80)): ix.column_dimensions[col].width = w
ix.append([]); ix.append(["Notation: β, regression coefficient (per the model in each note); P, two-sided P value; Q, Benjamini–Hochberg-adjusted P within the family stated; N, participants in the model. P and Q rounded to 3 significant figures."])
wb.save(OUT)
print("wrote", OUT, "sheets:", len(wb.sheetnames))
