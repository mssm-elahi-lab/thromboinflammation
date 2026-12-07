# CSF thromboinflammation and neurodegeneration in aging

Analysis code for:

> *Nature Neuroscience* (2026). https://doi.org/10.1038/s41593-026-02543-2

The code regenerates every statistic, figure panel and Supplementary Table in the paper from the cohort data.
No data are included: the cohorts are available on request (see [`Data/README.md`](Data/README.md)). With the
files in place, run the stages below in order.

## Layout

| Folder | What it holds |
|---|---|
| `Data/` | Empty skeleton. `Data/README.md` lists every input file, where it goes and how to request it. `Data/Scripts/` is the cohort preparation code (stage 1). |
| `gnpc_prep/` | GNPC processing: QC, CSF extraction, ComBat batch correction by contributor and cohort definitions (stage 1). |
| `Analysis/notebooks/` | Jupyter notebooks and R Markdown for the main analyses (stages 2–10). |
| `Analysis/gnpc/` | GNPC validation, disease-state and mass spectrometry analyses (stage 10). |
| `Analysis/scripts/python`, `Analysis/scripts/R` | Extended Data panels, figure assembly, Supplementary Tables (stages 6, 11, 12). |
| `Analysis/scripts/helpers/` | Shared Python and R functions used by the stages. |
| `Results/` | Created by the code. `Results/pathways/data/thematic_groups.py` is the curated pathway theme map read by stages 3 and 7. |
| `environment/` | Python and R package requirements. |

All paths are relative to the repository root. Notebooks run from their own folder. R code finds the root with
`here::here()` (the `.here` file); set `THROMBO_ROOT` to override it, and `GNPC_ROOT` to keep the GNPC
processing output elsewhere.

## Stages

Each stage reads only the data and the outputs of earlier stages. `./run_all.sh` runs them in order
(`./run_all.sh 4 6` runs stages 4 to 6).

| Stage | Code | Produces |
|---|---|---|
| 1. Cohort preparation | `Data/Scripts/UCSF - Data Alignment.ipynb`; `Data/Scripts/WashU - Data Preparation.ipynb`; `gnpc_prep/analysis/core_pipeline/01–04_*.Rmd`; `Analysis/scripts/python/export_data_for_R.py`; `Analysis/scripts/helpers/R/helper_demographics.R` | analysis tables under `Data/`; Supplementary Tables 1–2 |
| 2. Discovery | `Analysis/notebooks/fibrinogen/Fibrinogen Association - Analysis and Visualization - Discovery.ipynb`, `… - Surrogate.ipynb`, `… - Surrogate - Sensitivity.ipynb` | Fig. 2b, d–i; Supplementary Tables 10–11 |
| 3. WPCNA | `Analysis/notebooks/wpcna/WPCA_of_Fibrinogen.ipynb`, `WPCNA_Analysis_Clean.ipynb`; `Analysis/scripts/python/extended_data_fig3.py` | Fig. 2c; Extended Data Fig. 3; Supplementary Tables 3–9 |
| 4. Validation | `Analysis/notebooks/fibrinogen/Fibrinogen Association - Analysis and Visualization - Validation - ADNI, GNPC, and WashU.ipynb` | Fig. 3a–e |
| 5. Mediation | `Analysis/notebooks/mediation/Mediation - Analysis - Version with Functions.ipynb`, `Mediation - Visualization - Discovery.ipynb`, `Mediation - Visualization - Validation.ipynb` | Fig. 3g–i; validated mediator list; Supplementary Table 20 |
| 6. Cell types | `Analysis/scripts/R/Analysis - scRNAseq Heatmap - Walchli.R`; `Analysis/scripts/R/figure_4e.R`; `Analysis/scripts/R/extended_data_fig4.R` | Fig. 4e; Extended Data Fig. 4; Supplementary Table 24 (needs ~64 GB memory) |
| 7. Mediator biology | `Analysis/notebooks/pathways/*.ipynb`; `Analysis/scripts/python/export_mediator_directions_by_seqid.py`; `Analysis/notebooks/clustering/Mediator_Expression_Clustering.Rmd` | Fig. 4a (dendrogram and heatmap), 4c–d; Supplementary Tables 21, 23 |
| 8. Mediator PC1 | `Analysis/notebooks/clinical/Clinical Association - Discovery - Refactored.ipynb`; `Analysis/scripts/python/supplementary_tables_12_31_32.py` | Fig. 5a–e; Fig. 6a–j; Supplementary Tables 12, 25–32 |
| 9. ADNI imaging | `Analysis/notebooks/adni/ADNI_Fibrinogen_Imaging_Analysis.Rmd` | Fig. 6k–m; Extended Data Fig. 9 panels; Supplementary Table 33 |
| 10. GNPC | `Analysis/gnpc/GNPC_Validation_Analysis.Rmd`, `GNPC_Validation_Analysis_TotalProtein_v2.Rmd` | Fig. 6n–o; Supplementary Tables 13–14, 16, 18–19, 34–35 |
| 11. Extended Data | `Analysis/scripts/python/extended_data_fig*.py`; `Analysis/scripts/R/extended_data_r_panels.R` | Extended Data Figs. 1–10 panels |
| 12. Assembly | `Analysis/scripts/python/supplementary_tables_15_17_35.py`; `Analysis/scripts/python/assemble_extended_data_journal.py`; `Analysis/scripts/python/build_supplementary_tables.py` | Supplementary Tables 15, 17, 35; Extended Data Figs. 1–10; Supplementary Tables workbook |

Main-figure panels are assembled into the published figures in Illustrator; the schematic panels (Fig. 2a,
Fig. 3f) are drawn there. Fig. 2j (Extended Discovery Cohort) was analysed by a collaborator.

Two tables and one panel are not fully made by code:

- **Supplementary Tables 1 and 2** (demographics): `Analysis/scripts/helpers/R/helper_demographics.R` computes them and writes Word and PDF tables; the workbook copies were formatted by hand from that output.
- **Supplementary Table 22** (functional network annotation): the gene, SOMAmer and cluster columns come from stage 7. The networks came from the Gladstone Interactive Enrichment Analysis app (https://github.com/gladstone-institutes/Interactive-Enrichment-Analysis): over-representation analysis in clusterProfiler of the 52 validated mediator genes against all SomaScan-assayed proteins, with GO Biological Process (2025) terms, and enrichplot for term clustering. The same app session drew **Fig. 4b** (proteins with three or more edges). The established-cSVD-role column was curated from the literature.

The GNPC analyses run twice, with strict and loose control definitions (`CONTROL_TYPE` in each Rmd).

## Environment

- Python 3.11 with the packages in `environment/requirements.txt`. Notebooks need Jupyter (`nbconvert` runs them headless).
- R 4.5 with the packages in `environment/R-packages.txt`. `reticulate` reads the Python pickles, so R needs the Python environment above.
- Stage 6 uses Seurat and SeuratDisk on a machine with ~64 GB memory.
- `rsvg-convert` (librsvg) for the Extended Data composites.

Pathway enrichment queries Enrichr through `gseapy`, and the WPCNA protein network queries STRING, so stages 3 and 7
need internet access. Results can shift slightly as those libraries are updated.

## License

Code: MIT (see `LICENSE`). The data are governed by each cohort's data use agreement.
