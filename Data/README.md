# Data

No data are distributed with this repository. All cohort data are participant-level and are available on
request from each cohort under its own data use agreement (see the paper's Data availability statement).
Place the files at the paths below and the code runs unchanged. Every path is relative to the repository root.

| Cohort | Request access | Where the files go |
|---|---|---|
| UCSF Hillblom Aging Network (Aging Discovery Cohort) | https://memory.ucsf.edu/research-trials/professional/open-science | `Data/Expr/Adat/`, `Data/Misc/Spreadsheet/`, `Data/UCSF/` |
| Knight-ADRC (Washington University) | https://knightadrc.wustl.edu | `Data/Expr/Spreadsheet/CSF_Somalogic7k_AD_WashU_expr/`, `Data/Meta/Spreadsheet/` |
| ADNI | https://adni.loni.usc.edu | `Data/Expr/Spreadsheet/`, `Data/Meta/Spreadsheet/`, `Data/Misc/ADNI/` |
| GNPC (Global Neurodegeneration Proteomics Consortium) | through the consortium's data access process | `gnpc_prep/data/raw/` (see `gnpc_prep/README.md`) |
| Wälchli et al. human brain vascular atlas (public) | https://cells.ucsc.edu/brain-vasc/unsorted/adult-control/adult-control-brain-unsorted.rds | `Data/Misc/scRNAseq/` |

## Files by cohort

Stage 1 (`Data/Scripts/`) turns the files each cohort provides into the analysis tables the later stages read.
"Provided" files come from the cohort; "made" files are written by the stage named.

### UCSF (Aging Discovery Cohort, N = 66)

| Path | | Notes |
|---|---|---|
| `Data/Expr/Adat/CSF_Somalogic7k_Typical_UCSF_expr.adat` | provided | SomaScan 7k CSF ADAT |
| `Data/Misc/Spreadsheet/CSF_Somalogic7k_Typical_UCSF_master.xlsx`, `…_decoder.xlsx` | provided | clinical master and sample decoder |
| `Data/UCSF/raw/UCSF_CSF_Healthy_Box_January_9th.xlsx` | provided | specimen box manifest |
| `Data/UCSF/raw/UCSF - Plasma - Unknown/*.adat` | provided | plasma SomaScan ADAT used for sample alignment |
| `Data/UCSF/sample_dictionary_corrections.csv` | provided | record-level fixes to the sample dictionary: `step, PIDN, match_date, column, new_value` |
| `Data/UCSF/replicate_pairs.csv` | provided | duplicate CSF aliquots (Extended Data Fig. 2): `participant, patient_id, elab_id` |
| `Data/Expr/Pickle/CSF_Somalogic7k_Typical_UCSF_expr/CSF_Somalogic7k_Typical_UCSF_expr_processed.pkl`, `…_expr_columns.pkl` | made (stage 1) | expression matrix and SOMAmer annotation |
| `Data/Meta/Pickle/CSF_Somalogic7k_Typical_UCSF_meta_processed.pkl` | made (stage 1) | immunoassays, CDR, amyloid PET, MRI/DTI |
| `Data/Expr/Spreadsheet/CSF_Somalogic7k_Typical_UCSF_expr.csv`, `Data/Meta/Spreadsheet/CSF_Somalogic7k_Typical_UCSF_meta.csv` | made (stage 1, `export_data_for_R.py`) | for the R analyses |
| `Data/Misc/Demographics/CSF_Somalogic7k_Typical_UCSF_meta.csv` | made (stage 1) | Supplementary Table 1 |

The two `Data/UCSF/*.csv` files hold participant identifiers. They are supplied with the UCSF data, never committed.

### Knight-ADRC (Aging Validation and Amyloid(+) cohorts)

| Path | | Notes |
|---|---|---|
| `Data/Expr/Spreadsheet/CSF_Somalogic7k_AD_WashU_expr/CSF_Somalogic7k_AD_WashU_expr_{samples,columns,matrix_original}.xlsx` | provided | SomaScan 7k CSF |
| `Data/Meta/Spreadsheet/CSF_Somalogic7k_AD_WashU_meta_original.xlsx` | provided | clinical and biomarker data |
| `Data/Expr/Pickle/CSF_Somalogic7k_AD_WashU_expr_processed.pkl`, `Data/Meta/Pickle/CSF_Somalogic7k_AD_WashU_meta_processed.pkl` | made (stage 1) | split into typical aging and amyloid(+) by the loaders |
| `Data/Expr/Spreadsheet/CSF_Somalogic7k_Typical_WashU_expr.csv`, `Data/Meta/Spreadsheet/CSF_Somalogic7k_Typical_WashU_meta.csv`, `Data/Misc/Demographics/CSF_Somalogic7k_{Typical,Amyloid}_WashU_meta.csv` | made (stage 1) | |

### ADNI (Aging Validation and Amyloid(+) cohorts)

| Path | | Notes |
|---|---|---|
| `Data/Expr/Spreadsheet/CSF_Somalogic7k_ADNI_{Typical,Amyloid,Combined}_{expr,merged}.csv`, `Data/Meta/Spreadsheet/CSF_Somalogic7k_ADNI_{Typical,Amyloid,Combined}_meta.csv` | provided (from the ADNI SomaScan 7k CSF release) | |
| `Data/Misc/ADNI/UCBERKELEY_TAU_6MM_*.csv` | provided | tau PET |
| `Data/Misc/ADNI/ADSP_PHC_{FLAIR,T1_FS,BIOMARKER}_*.csv`, `ADSP_PHC_DTI_*.csv` | provided | ADSP-PHC harmonised imaging and biomarkers |
| `Data/Misc/ADNI/CSF_Somalogic7k_Typical_ADNI_amyloid_pet.csv`, `CSF_Somalogic7k_Typical_ADNI_AD_biomarkers.csv` | provided | amyloid PET and CSF biomarkers matched to the SomaScan samples |
| `Data/Misc/Demographics/CSF_Somalogic7k_{Typical,Amyloid}_ADNI_meta.csv` | made (stage 1) | |

### GNPC

GNPC files go in `gnpc_prep/data/raw/`. `gnpc_prep/` (stage 1) writes the cohorts to
`gnpc_prep/data/thromboinflammation_cohorts{,_loose}/`; `Data/GNPC/cohorts_strict` and `cohorts_loose` are links to them.
The clinical, genetics and mass spectrometry tables are also read from `Data/GNPC/raw/`
(`ClinicalV1_anonymized.csv`, `GeneticsV1_anonymized.csv`, `MassSpecV1_anonymized.csv`).

### Single-cell atlas

`Data/Misc/scRNAseq/walchli_object.h5Seurat`: the Wälchli et al. adult control brain object (link above) converted to
h5Seurat. The cell-type step (stage 6) needs about 64 GB of memory.

### Reference files

`Data/Misc/Spreadsheet/somalogic_dictionary.csv`: SomaScan 7k SeqId → gene symbol, UniProt and target name, built
from the ADAT annotation (the columns of `…_expr_columns.pkl`).
