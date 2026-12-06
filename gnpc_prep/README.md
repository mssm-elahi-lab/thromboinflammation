# GNPC processing

Turns the Global Neurodegeneration Proteomics Consortium (GNPC) V1 release into the cohorts the analyses use.

1. Request the GNPC V1 data through the consortium and place the files in `gnpc_prep/data/raw/`:
   `ClinicalV1_anonymized.csv`, `PersonMappingV1_anonymized.csv`, `SomalogicMetaV1_anonymized.csv`,
   `SomalogicAnalyteInfoV1_anonymized.csv`, `GeneticsV1_anonymized.csv`, `MassSpecV1_anonymized.csv` and the
   `Somalogic*V1_anonymized.csv` expression files.
2. Render the four steps in order from `gnpc_prep/analysis/core_pipeline/`:

| Step | Does |
|---|---|
| `01_process_gnpc_data.Rmd` | loads the SomaScan data, QC |
| `02_create_csf_datasets.Rmd` | CSF and plasma samples, matched pairs |
| `03_batch_correction.Rmd` | ComBat batch correction by contributor |
| `04_create_cohorts.Rmd` | disease-stratified cohorts with strict and loose control definitions |

The cohorts are written to `gnpc_prep/data/thromboinflammation_cohorts/` (strict) and
`…_cohorts_loose/`; `Data/GNPC/cohorts_strict`, `Data/GNPC/cohorts_loose` and `Data/GNPC/raw` link here.
`analysis/data_paths.R` (`load_cohort()`) reads them. Set `GNPC_ROOT` to keep this folder elsewhere.
