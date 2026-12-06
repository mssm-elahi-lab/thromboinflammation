import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from collections import Counter
import matplotlib.pyplot as plt
import seaborn as sns
from io import StringIO
import somadata

def process_somalogic_data(filepath, filter_failed_cols=True, filter_failed_rows=True, 
                          filter_non_samples=True, organism='Human'):
    """
    Process SomaLogic ADAT file and return expression matrix, column metadata, and sample metadata.
    """
    # Load the ADAT file
    adat = somadata.read_adat(f'{filepath}.adat')
    
    # Extract the expression matrix (features) and metadata matrix
    expr_matrix = adat.dropna(axis=1, how='all')  # Dropping any columns with all NaN values
    sample_meta = adat.index.to_frame(index=False)
    
    # Select only the columns where 'Organism' matches the specified organism
    organism_cols = [col for col in expr_matrix.columns if col[8] == organism]
    expr_matrix_filtered = expr_matrix[organism_cols]
    
    # Store column metadata
    column_meta = expr_matrix_filtered.columns.to_frame()
    
    # Keep only the 'SeqId' level in the columns' metadata
    expr_matrix_seqid = expr_matrix_filtered.copy()
    expr_matrix_seqid.columns = expr_matrix_seqid.columns.get_level_values('SeqId')
    
    # Set the index to 'SampleId' for both the metadata and expression matrix
    sample_meta.set_index('SampleId', inplace=True)
    expr_matrix_seqid = expr_matrix_seqid.reset_index().set_index('SampleId')
    
    # Drop columns from expr_matrix that are found in sample_meta to avoid duplication
    columns_to_drop = [col for col in expr_matrix_seqid.columns if col in sample_meta.columns]
    expr_matrix_seqid = expr_matrix_seqid.drop(columns=columns_to_drop, axis=1)
    
    # Filter columns that didn't pass qc
    if filter_failed_cols:
        # Only keep columns that passed QC
        columns_passed_check = column_meta[column_meta['ColCheck'] == 'PASS']['SeqId'].values
        expr_matrix_seqid = expr_matrix_seqid[columns_passed_check]
    else:
        # Keep all columns
        columns_passed_check = column_meta['SeqId'].values
        expr_matrix_seqid = expr_matrix_seqid[columns_passed_check]
    
    # Create a copy of sample_meta for filtering
    filtered_sample_meta = sample_meta.copy()
    
    # Filter rows that didn't pass QC
    if filter_failed_rows:
        filtered_sample_meta = filtered_sample_meta[filtered_sample_meta['RowCheck'] == 'PASS']
    
    # Filter non-sample rows (buffer, calibrator, qc)
    if filter_non_samples:
        filtered_sample_meta = filtered_sample_meta[filtered_sample_meta['SampleType'] == 'Sample']
    
    # Clean sample IDs and standardize format
    expr_matrix_final = expr_matrix_seqid.copy()
    expr_matrix_final.index = expr_matrix_final.index.astype(str).str.replace(' A', '').astype(int)
    expr_matrix_final = expr_matrix_final.reset_index().rename(columns={'SampleId': 'elab_id'}).set_index('elab_id')
    
    # Ensure filtered_sample_meta has the same index format
    filtered_sample_meta = filtered_sample_meta.reset_index()
    filtered_sample_meta['SampleId'] = filtered_sample_meta['SampleId'].astype(str).str.replace(' A', '').astype(int)
    filtered_sample_meta = filtered_sample_meta.rename(columns={'SampleId': 'elab_id'}).set_index('elab_id')
    
    # Align the expression matrix with the filtered metadata
    # Only keeping samples that exist in both
    common_samples = set(expr_matrix_final.index) & set(filtered_sample_meta.index)
    expr_matrix_final = expr_matrix_final.loc[list(common_samples)]
    filtered_sample_meta = filtered_sample_meta.loc[list(common_samples)]
    
    # Ensure the order of samples is the same in both dataframes
    expr_matrix_final = expr_matrix_final.sort_index()
    filtered_sample_meta = filtered_sample_meta.sort_index()
    
    return expr_matrix_final, column_meta, filtered_sample_meta

column_mapping_adat_helper = {
    # DEMOGRAPHIC AND CLINICAL VARIABLES
    'PIDN_dict': 'patient_id_dictionary',
    'PIDN_master': 'patient_id_master',
    'UnQID': 'unique_id',
    'age': 'age',
    'Gender': 'sex',
    'Educ': 'education_years',
    'Hand': 'handedness',
    'Race': 'race_code',
    'RaceText': 'race_description',
    'Deceased': 'deceased_flag',
    'OCCUP': 'occupation',
    'RETIR': 'retired_flag',
    'RETIRYEAR': 'retirement_year',
    'RETIRWHY': 'retirement_reason',
    'LANG1': 'primary_language',
    'LANG3': 'other_languages',
    'Biospecimen Collection Date': 'biospecimen_collection_date',
    'Biospecimen Collection Date Standardized': 'biospecimen_collection_date_standardized',
    'SortDate': 'sort_date',
    'CSF_drawDate_Standardized': 'csf_draw_date_standardized',
    'visit': 'visit_number',
    'gap': 'gap_between_visits',
    'totalgap': 'total_gap_since_baseline',
    'merge_key': 'merge_key',
    'merge_demographic_key': 'merge_demographic_key',
    
    # GENETIC INFORMATION
    'APOE4': 'apoe4_allele_count',
    'APOEgenegp': 'apoe_gene_group',
    'APOE': 'apoe_genotype',
    'APOEallele': 'apoe_allele',
    'APOEgene': 'apoe_gene',
    'ARTSbiomarker': 'arts_biomarker',
    'ABCA7': 'abca7_gene',
    'ACE_1': 'ace_gene_variant1',
    'ADRA2B': 'adra2b_gene',
    'APP_1': 'app_gene_variant1',
    'ATP2C2_1': 'atp2c2_gene_variant1',
    'ATP2C2_2': 'atp2c2_gene_variant2',
    'AVPR1A_RS1': 'avpr1a_rs1_gene',
    'BDNF': 'bdnf_gene',
    'BIN1': 'bin1_gene',
    'BRAF_V600E': 'braf_v600e_gene',
    'C2ORF3': 'c2orf3_gene',
    'C9orf72_1': 'c9orf72_gene_variant1',
    'CAMK2B_1': 'camk2b_gene_variant1',
    'CCR5': 'ccr5_gene',
    'CD2AP_1': 'cd2ap_gene_variant1',
    'chr9': 'chromosome9_variant',
    'chr9_rs3849942': 'chromosome9_rs3849942_variant',
    'CLU': 'clu_gene',
    'CMIP_1': 'cmip_gene_variant1',
    'CMIP_2': 'cmip_gene_variant2',
    'CNTNAP2_1': 'cntnap2_gene_variant1',
    'CNTNAP2_2': 'cntnap2_gene_variant2',
    'COMT': 'comt_gene',
    'CR1_1': 'cr1_gene_variant1',
    'CR1_3': 'cr1_gene_variant3',
    'CTNNA2_1': 'ctnna2_gene_variant1',
    'CTNNA2_2': 'ctnna2_gene_variant2',
    'CTNNA2_3': 'ctnna2_gene_variant3',
    'CUGBP2_1': 'cugbp2_gene_variant1',
    'CYP46A1_1': 'cyp46a1_gene_variant1',
    'DCDC2_1': 'dcdc2_gene_variant1',
    'DCDC2_2': 'dcdc2_gene_variant2',
    'DCDC2_3': 'dcdc2_gene_variant3',
    'Do.et.al_1': 'do_et_al_variant1',
    'DPF3': 'dpf3_gene',
    'DRD2': 'drd2_gene',
    'DRD4': 'drd4_gene',
    'DYX1_1': 'dyx1_gene_variant1',
    'DYX1_2': 'dyx1_gene_variant2',
    'EIF2AK3_1': 'eif2ak3_gene_variant1',
    'EXT2_1': 'ext2_gene_variant1',
    'EXT2_2': 'ext2_gene_variant2',
    'FAM47E_1': 'fam47e_gene_variant1',
    'FIG4_1': 'fig4_gene_variant1',
    'FIG4_2': 'fig4_gene_variant2',
    'FOXP2': 'foxp2_gene',
    'GRIN2A_1': 'grin2a_gene_variant1',
    'GRN_1': 'grn_gene_variant1',
    'GRN_2': 'grn_gene_variant2',
    'HFE': 'hfe_gene',
    'HSPA4_1': 'hspa4_gene_variant1',
    'HSPA8_1': 'hspa8_gene_variant1',
    'KCNQ_3': 'kcnq_gene_variant3',
    'KIAA0319': 'kiaa0319_gene',
    'KLOTHO_1': 'klotho_gene_variant1',
    'KLOTHO_2': 'klotho_gene_variant2',
    'KLOTHO_3': 'klotho_gene_variant3',
    'KLOTHO_4': 'klotho_gene_variant4',
    'KRAS_G13D': 'kras_g13d_gene',
    'LCMT1_1': 'lcmt1_gene_variant1',
    'LPR_1': 'lpr_gene_variant1',
    'LPR_2': 'lpr_gene_variant2',
    'LRRK2_1': 'lrrk2_gene_variant1',
    'LRRK2_15': 'lrrk2_gene_variant15',
    'LRRK2_2': 'lrrk2_gene_variant2',
    'LRRK2_3': 'lrrk2_gene_variant3',
    'MAP1B_1': 'map1b_gene_variant1',
    'MAP1B_2': 'map1b_gene_variant2',
    'MAP1B_3': 'map1b_gene_variant3',
    'MAPT': 'mapt_gene',
    'MAPT_2': 'mapt_gene_variant2',
    'MAPT_A152T': 'mapt_a152t_variant',
    'MAPT3_UTR_1': 'mapt3_utr_variant1',
    'MAPT3_UTR_2': 'mapt3_utr_variant2',
    'MAPT3_UTR_3': 'mapt3_utr_variant3',
    'MCCC1_1': 'mccc1_gene_variant1',
    'MOBP_1': 'mobp_gene_variant1',
    'MS4A6A': 'ms4a6a_gene',
    'Naj.et.al_1': 'naj_et_al_variant1',
    'Naj.et.al_2': 'naj_et_al_variant2',
    'Naj.et.al_3': 'naj_et_al_variant3',
    'Naj.et.al_4': 'naj_et_al_variant4',
    'NRG_2': 'nrg_gene_variant2',
    'OGT_1': 'ogt_gene_variant1',
    'OXTR': 'oxtr_gene',
    'PARK2': 'park2_gene',
    'PARK7_1': 'park7_gene_variant1',
    'PCDH11X': 'pcdh11x_gene',
    'PICALM': 'picalm_gene',
    'PLCG1_1': 'plcg1_gene_variant1',
    'PPP3CA_1': 'ppp3ca_gene_variant1',
    'PSEN1_1': 'psen1_gene_variant1',
    'PSEN2_1': 'psen2_gene_variant1',
    'RAI1_1': 'rai1_gene_variant1',
    'RIT2_1': 'rit2_gene_variant1',
    'rs5848': 'rs5848_variant',
    'SERT_LPR': 'sert_lpr_gene',
    'SERT_VNTR': 'sert_vntr_gene',
    'SLC41A1_1': 'slc41a1_gene_variant1',
    'SLC6A4_LPR': 'slc6a4_lpr_gene',
    'SNAP25': 'snap25_gene',
    'SNCA_1': 'snca_gene_variant1',
    'SNCAIP_1': 'sncaip_gene_variant1',
    'SNCAIP_2': 'sncaip_gene_variant2',
    'SNCAIP_3': 'sncaip_gene_variant3',
    'SOD1_1': 'sod1_gene_variant1',
    'SORL1_1': 'sorl1_gene_variant1',
    'SORL1_10': 'sorl1_gene_variant10',
    'SORL1_11': 'sorl1_gene_variant11',
    'SORL1_2': 'sorl1_gene_variant2',
    'SORL1_3': 'sorl1_gene_variant3',
    'SORL1_8': 'sorl1_gene_variant8',
    'SORL1_9': 'sorl1_gene_variant9',
    'SREBP1_1': 'srebp1_gene_variant1',
    'STX6_1': 'stx6_gene_variant1',
    'TAU.Haplotype': 'tau_haplotype',
    'TMEM106B': 'tmem106b_gene',
    'TMEM175_1': 'tmem175_gene_variant1',
    'TOMM40': 'tomm40_gene',
    'TPH1.S': 'tph1_s_gene',
    'TREM2': 'trem2_gene',
    'TTRAP': 'ttrap_gene',
    'USP14_1': 'usp14_gene_variant1',
    'VNTR_1': 'vntr_variant1',
    'VNTR_2': 'vntr_variant2',
    'Wijsman_1': 'wijsman_variant1',
    'Wijsman_2': 'wijsman_variant2',
    'WWC1': 'wwc1_gene',
    'X9p21_plasmatau': 'x9p21_plasma_tau',
    
    # CLINICAL DIAGNOSES AND IMPRESSIONS
    'DxEffDate': 'diagnosis_effective_date',
    'ClinSynBestEst': 'clinical_syndrome_best_estimate',
    'ClinSynSecEst': 'clinical_syndrome_secondary_estimate',
    'rdxacode': 'research_diagnosis_code_a',
    'rdxa': 'research_diagnosis_a',
    'cldx_normalWconcerns': 'clinical_diagnosis_normal_with_concerns_flag',
    'cldx_normalWconcernsText': 'clinical_diagnosis_normal_with_concerns_text',
    'ResDxA': 'research_diagnosis_a_text',
    'ResDxB': 'research_diagnosis_b_text',
    'fPredictedPath': 'predicted_pathology',
    'PrdVasc': 'predicted_vascular_component',
    'ConsMemImp': 'consensus_memory_impairment',
    'ConsExecImp': 'consensus_executive_impairment',
    'fDxEffDate': 'final_diagnosis_effective_date',
    'fClinSynBestEst': 'final_clinical_syndrome_best_estimate',
    'fClinSynSecEst': 'final_clinical_syndrome_secondary_estimate',
    'frdxacode': 'final_research_diagnosis_code_a',
    'frdxa': 'final_research_diagnosis_a',
    'fResDxA': 'final_research_diagnosis_a_text',
    'fResDxB': 'final_research_diagnosis_b_text',
    'fPrdVasc': 'final_predicted_vascular_component',
    'fConsMemImp': 'final_consensus_memory_impairment',
    'fConsExecImp': 'final_consensus_executive_impairment',
    'COGSTAT': 'cognitive_status',
    
    # MEDICAL HISTORY AND RISK FACTORS
    'CANCER': 'cancer_history',
    'CANCSITE': 'cancer_site',
    'DIABET': 'diabetes_history',
    'DIABTYPE': 'diabetes_type',
    'MYOINF': 'myocardial_infarction_history',
    'CONGHRT': 'congenital_heart_disease',
    'AFIBRILL': 'atrial_fibrillation',
    'HYPERT': 'hypertension',
    'ANGINA': 'angina',
    'HYPCHOL': 'hypercholesterolemia',
    'VB12DEF': 'vitamin_b12_deficiency',
    'THYDIS': 'thyroid_disease',
    'ARTH': 'arthritis',
    'ARTYPE': 'arthritis_type',
    'ARTUPEX': 'arthritis_upper_extremity',
    'ARTLOEX': 'arthritis_lower_extremity',
    'URINEINC': 'urinary_incontinence',
    'BOWLINC': 'bowel_incontinence',
    'SLEEPAP': 'sleep_apnea',
    'ANGIOCP': 'angioplasty_history',
    'ANGIOPCI': 'angioplasty_pci_history',
    'PACEMAKE': 'pacemaker',
    'HVALVE': 'heart_valve_procedure',
    'CVHATT': 'cardiovascular_attack',
    'CVBYPASS': 'cardiovascular_bypass',
    'CBSTROKE': 'cerebrovascular_stroke',
    'CBTIA': 'transient_ischemic_attack',
    'SEIZURES': 'seizures',
    'TRAUMBRF': 'traumatic_brain_injury_brief',
    'TBI': 'traumatic_brain_injury',
    'TBIBRIEF': 'traumatic_brain_injury_brief_description',
    'ALCOHOL': 'alcohol_use',
    'ALCOCCAS': 'alcohol_occasional_use',
    'ALCFREQ': 'alcohol_frequency',
    'DRINK1LIQ': 'alcoholic_drinks_per_day',
    'TOBAC30': 'tobacco_use_30_days',
    'SMOKYRS': 'smoking_years',
    'PACKSPER': 'packs_per_day',
    'QUITSMOK': 'quit_smoking_year',
    'SMOKE1': 'smoking_status',
    'DRUGS1': 'drug_use',
    'DRUGS2MARI': 'marijuana_use',
    'PTSD': 'post_traumatic_stress_disorder',
    'ANXIETY': 'anxiety_disorder',
    'AIDS': 'aids_diagnosis',
    'GLASSES': 'glasses_usage',
    
    # TRAUMATIC BRAIN INJURY INTERVIEW
    'TBI_interviewDate': 'tbi_interview_date',
    'amount_tbi_occur_int': 'amount_tbi_occurrences_interview',
    'tbi_occur_int': 'tbi_occurrence_interview',
    'tbi_first_int': 'tbi_first_interview',
    'tbi_last_int': 'tbi_last_interview',
    'tbi_beforeage15_int': 'tbi_before_age15_interview',
    'tbi_hosp_int': 'tbi_hospitalization_interview',
    'amount_tbi_loc_int': 'amount_tbi_loss_consciousness_interview',
    'tbi_loc_int': 'tbi_loss_consciousness_interview',
    'tbi_loc_first_int': 'tbi_loss_consciousness_first_interview',
    'tbi_loc_last_int': 'tbi_loss_consciousness_last_interview',
    'tbi_loc_beforeage15_int': 'tbi_loss_consciousness_before_age15_interview',
    'tbi_hosp_loc_int': 'tbi_hospitalization_loss_consciousness_interview',
    'amount_tbi_noloc_int': 'amount_tbi_no_loss_consciousness_interview',
    'tbi_noloc_int': 'tbi_no_loss_consciousness_interview',
    'tbi_noloc_first_int': 'tbi_no_loss_consciousness_first_interview',
    'tbi_noloc_last_int': 'tbi_no_loss_consciousness_last_interview',
    'tbi_noloc_beforeage15_int': 'tbi_no_loss_consciousness_before_age15_interview',
    'tbi_hosp_noloc_int': 'tbi_hospitalization_no_loss_consciousness_interview',
    'injury_group_int': 'injury_group_interview',
    'worst_tbi_int': 'worst_tbi_interview',
    'worst_lifetime_injury_int': 'worst_lifetime_injury_interview',
    
    # PHYSICAL MEASUREMENTS
    'physicalDate': 'physical_exam_date',
    'bmi': 'body_mass_index',
    'height': 'height_cm',
    'weight': 'weight_kg',
    'bpsys': 'blood_pressure_systolic',
    'bpdias': 'blood_pressure_diastolic',
    'hrate': 'heart_rate',
    'vascRiskScore': 'vascular_risk_score',
    
    # CLINICAL AND FUNCTIONAL SCALES
    'CDRDate': 'clinical_dementia_rating_date',
    'CDRTot': 'clinical_dementia_rating_total',
    'BoxScore': 'clinical_dementia_rating_box_score',
    'PSPOc': 'progressive_supranuclear_palsy_ocular',
    'PSPLimb': 'progressive_supranuclear_palsy_limb',
    'PSPGait': 'progressive_supranuclear_palsy_gait',
    'UPDRS': 'unified_parkinsons_disease_rating_scale',
    
    # NEUROPSYCHIATRIC INVENTORY
    'NPIQINF': 'neuropsychiatric_inventory_informant',
    'NPIQINFX': 'neuropsychiatric_inventory_informant_relationship',
    'DEL': 'neuropsychiatric_inventory_delusions',
    'HALL': 'neuropsychiatric_inventory_hallucinations',
    'AGIT': 'neuropsychiatric_inventory_agitation',
    'AGITSEV': 'neuropsychiatric_inventory_agitation_severity',
    'DEPD': 'neuropsychiatric_inventory_depression',
    'DEPDSEV': 'neuropsychiatric_inventory_depression_severity',
    'ANX': 'neuropsychiatric_inventory_anxiety',
    'ANXSEV': 'neuropsychiatric_inventory_anxiety_severity',
    'ELAT': 'neuropsychiatric_inventory_elation',
    'APA': 'neuropsychiatric_inventory_apathy',
    'APASEV': 'neuropsychiatric_inventory_apathy_severity',
    'DISN': 'neuropsychiatric_inventory_disinhibition',
    'IRR': 'neuropsychiatric_inventory_irritability',
    'IRRSEV': 'neuropsychiatric_inventory_irritability_severity',
    'MOT': 'neuropsychiatric_inventory_motor_disturbance',
    'MOTSEV': 'neuropsychiatric_inventory_motor_disturbance_severity',
    'NITE': 'neuropsychiatric_inventory_nighttime_behaviors',
    'NITESEV': 'neuropsychiatric_inventory_nighttime_behaviors_severity',
    'APP': 'neuropsychiatric_inventory_appetite',
    'APPSEV': 'neuropsychiatric_inventory_appetite_severity',
    
    # LABORATORY DATA COLLECTION INFO
    'CSF_dayDiff': 'csf_collection_days_difference',
    'CSF_DayDiff': 'csf_collection_days_difference_alt',
    'CSF_Date': 'csf_collection_date',
    'CSF_drawDate.x': 'csf_draw_date_x',
    'SpecType': 'specimen_type',
    'SpecID': 'specimen_id',
    'plasmaAvail_drawDate': 'plasma_available_draw_date',
    'plasmaAvail_dayDiff': 'plasma_available_day_difference',
    'QuanterixDate': 'quanterix_assay_date',
    'clinicalLabsDate': 'clinical_labs_date',
    'labnum': 'laboratory_number',
    
    # CSF BIOMARKERS
    'CSF Fibrinogen (ng/mL)': 'csf_fibrinogen_ng_ml',
    'Log[CSF Fibrinogen (ng/mL)]': 'log_csf_fibrinogen_ng_ml',
    'Residual CSF Fibrinogen (ng/mL)': 'residual_csf_fibrinogen_ng_ml',
    'High fibrinogen': 'high_fibrinogen_flag',
    'AB1.40..pg.mL..y': 'csf_abeta40_pg_ml',
    'AB1.42..pg.mL..y': 'csf_abeta42_pg_ml',
    'pTau...pg.mL..y': 'csf_ptau_pg_ml',
    'Log[pTau...pg.mL..y]': 'log_csf_ptau_pg_ml',
    'tTau...pg.mL..y': 'csf_ttau_pg_ml',
    'NG36..pg.mL..y': 'csf_ng36_pg_ml',
    'SYT1..pM.': 'csf_syt1_pm',
    'SNAP25long..pM.': 'csf_snap25_long_pm',
    'SNAP25tot..pM.': 'csf_snap25_total_pm',
    'GAP43..156.10000.pg.ml..CSF': 'csf_gap43_pg_ml',
    'NFL (pg/mL)': 'csf_nfl_pg_ml',
    'Log[NFL (pg/mL)]': 'log_csf_nfl_pg_ml',
    'YKL-40 ng/mL': 'csf_ykl40_ng_ml',
    'Log[YKL-40 ng/mL]': 'log_csf_ykl40_ng_ml',
    'Log[Fibrinogen]': 'log_fibrinogen',
    'Fibrinogen': 'fibrinogen',
    'fib_CV': 'fibrinogen_coefficient_variation',
    'CSF C3b': 'csf_c3b_concentration',
    'CSF_C3b_CV': 'csf_c3b_coefficient_variation',
    
    # QUANTERIX BIOMARKER MEASUREMENTS
    'TGFbetaDiscovery_quanterix': 'quanterix_tgf_beta_discovery',
    'TGFbeta_clean_quanterix': 'quanterix_tgf_beta_clean',
    'TGFbeta_clean2_quanterix': 'quanterix_tgf_beta_clean2',
    'TGFbetaDiscoverySD_quanterix': 'quanterix_tgf_beta_discovery_sd',
    'TGFbetaDiscoveryCV_quanterix': 'quanterix_tgf_beta_discovery_cv',
    'IP101.0_quanterix': 'quanterix_ip10',
    'IP10_CVadj_quanterix': 'quanterix_ip10_cv_adjusted',
    'IP10_clean_quanterix': 'quanterix_ip10_clean',
    'IP101.0SD_quanterix': 'quanterix_ip10_sd',
    'IP101.0CV_quanterix': 'quanterix_ip10_cv',
    'VEGF_quanterix': 'quanterix_vegf',
    'VEGF_clean_quanterix': 'quanterix_vegf_clean',
    'VEGF_clean2_quanterix': 'quanterix_vegf_clean2',
    'VEGFSD_quanterix': 'quanterix_vegf_sd',
    'VEGFCV_quanterix': 'quanterix_vegf_cv',
    'IL17A2.0_quanterix': 'quanterix_il17a',
    'IL17A_CVadj_quanterix': 'quanterix_il17a_cv_adjusted',
    'IL17A_clean_quanterix': 'quanterix_il17a_clean',
    'IL17A2.0SD_quanterix': 'quanterix_il17a_sd',
    'IL17A2.0CV_quanterix': 'quanterix_il17a_cv',
    'C3PA1.0IL6_quanterix': 'quanterix_il6',
    'IL6_CVadj_quanterix': 'quanterix_il6_cv_adjusted',
    'IL6_clean_quanterix': 'quanterix_il6_clean',
    'C3PA1.0IL6SD_quanterix': 'quanterix_il6_sd',
    'C3PA1.0IL6CV_quanterix': 'quanterix_il6_cv',
    'C3PA1.0IL10_quanterix': 'quanterix_il10',
    'IL10_CVadj_quanterix': 'quanterix_il10_cv_adjusted',
    'IL10_clean_quanterix': 'quanterix_il10_clean',
    'C3PA1.0IL10SD_quanterix': 'quanterix_il10_sd',
    'C3PA1.0IL10CV_quanterix': 'quanterix_il10_cv',
    'C3PA1.0TNFa_quanterix': 'quanterix_tnf_alpha',
    'TNFa_CVadj_quanterix': 'quanterix_tnf_alpha_cv_adjusted',
    'TNFa_clean_quanterix': 'quanterix_tnf_alpha_clean',
    'C3PA1.0TNFaSD_quanterix': 'quanterix_tnf_alpha_sd',
    'C3PA1.0TNFaCV_quanterix': 'quanterix_tnf_alpha_cv',
    'NFL_quanterix': 'quanterix_nfl',
    'NFL_clean_quanterix': 'quanterix_nfl_clean',
    'NFL_mednmlmciad_quanterix': 'quanterix_nfl_median_normal_mci_ad',
    'NFLSD_quanterix': 'quanterix_nfl_sd',
    'NFLCV_quanterix': 'quanterix_nfl_cv',
    'GFAP_quanterix': 'quanterix_gfap',
    'GFAP_clean_quanterix': 'quanterix_gfap_clean',
    'GFAP_tertiles_quanterix': 'quanterix_gfap_tertiles',
    'GFAPSD_quanterix': 'quanterix_gfap_sd',
    'GFAPCV_quanterix': 'quanterix_gfap_cv',
    'BDNFDiscovery_quanterix': 'quanterix_bdnf_discovery',
    'BDNF_clean_quanterix': 'quanterix_bdnf_clean',
    'BDNF_tertilesnmlmciad_quanterix': 'quanterix_bdnf_tertiles_normal_mci_ad',
    'BDNF_NFL_quanterix': 'quanterix_bdnf_nfl_ratio',
    'BDNF2NFL_quanterix': 'quanterix_bdnf_to_nfl_ratio2',
    'BDNF_clean2_quanterix': 'quanterix_bdnf_clean2',
    'BDNF_tertiles_quanterix': 'quanterix_bdnf_tertiles',
    'BDNFDiscoverySD_quanterix': 'quanterix_bdnf_discovery_sd',
    'BDNFDiscoveryCV_quanterix': 'quanterix_bdnf_discovery_cv',
    'IL1beta2.0_quanterix': 'quanterix_il1_beta',
    'IL1b_clean_quanterix': 'quanterix_il1_beta_clean',
    'IL1beta2.0SD_quanterix': 'quanterix_il1_beta_sd',
    'IL1beta2.0CV_quanterix': 'quanterix_il1_beta_cv',
    
    # MESOSCALE INFLAMMATION MARKERS
    'meso_specDate': 'mesoscale_specimen_date',
    'mesoID': 'mesoscale_id',
    'mesoBatch.x': 'mesoscale_batch_x',
    'mesoBatchDate.x': 'mesoscale_batch_date_x',
    'mesoPlate.x': 'mesoscale_plate_x',
    'ang_bfgf': 'mesoscale_angiogenesis_basic_fgf',
    'ang_bfgf_cv': 'mesoscale_angiogenesis_basic_fgf_cv',
    'ang_bfgf_clnCV': 'mesoscale_angiogenesis_basic_fgf_clean_cv',
    'ang_flt_1': 'mesoscale_angiogenesis_flt_1',
    'ang_flt_1_cv': 'mesoscale_angiogenesis_flt_1_cv',
    'ang_flt_1_clnCV': 'mesoscale_angiogenesis_flt_1_clean_cv',
    'ang_plgf': 'mesoscale_angiogenesis_placental_growth_factor',
    'ang_plgf_cv': 'mesoscale_angiogenesis_placental_growth_factor_cv',
    'ang_plgf_clnCV': 'mesoscale_angiogenesis_placental_growth_factor_clean_cv',
    'ang_tie_2': 'mesoscale_angiogenesis_tie_2',
    'ang_tie_2_cv': 'mesoscale_angiogenesis_tie_2_cv',
    'ang_tie_2_clnCV': 'mesoscale_angiogenesis_tie_2_clean_cv',
    'ang_vegf': 'mesoscale_angiogenesis_vegf',
    'ang_vegf_cv': 'mesoscale_angiogenesis_vegf_cv',
    'ang_vegf_clnCV': 'mesoscale_angiogenesis_vegf_clean_cv',
    'ang_vegf_c': 'mesoscale_angiogenesis_vegf_c',
    'ang_vegf_c_cv': 'mesoscale_angiogenesis_vegf_c_cv',
    'ang_vegf_c_clnCV': 'mesoscale_angiogenesis_vegf_c_clean_cv',
    'ang_vegf_d': 'mesoscale_angiogenesis_vegf_d',
    'ang_vegf_d_cv': 'mesoscale_angiogenesis_vegf_d_cv',
    'ang_vegf_d_clnCV': 'mesoscale_angiogenesis_vegf_d_clean_cv',
    'chem_eotaxin.x': 'mesoscale_chemokine_eotaxin_x',
    'chem_eotaxin.x_clnCV': 'mesoscale_chemokine_eotaxin_x_clean_cv',
    'chem_eotaxin.y': 'mesoscale_chemokine_eotaxin_y',
    'chem_eotaxin.y_clnCV': 'mesoscale_chemokine_eotaxin_y_clean_cv',
    'chem_eotaxin_cv.x': 'mesoscale_chemokine_eotaxin_cv_x',
    'chem_eotaxin_cv.y': 'mesoscale_chemokine_eotaxin_cv_y',
    'chem_eotaxin_3.x': 'mesoscale_chemokine_eotaxin_3_x',
    'chem_eotaxin_3.x_clnCV': 'mesoscale_chemokine_eotaxin_3_x_clean_cv',
    'chem_eotaxin_3.y': 'mesoscale_chemokine_eotaxin_3_y',
    'chem_eotaxin_3.y_clnCV': 'mesoscale_chemokine_eotaxin_3_y_clean_cv',
    'chem_eotaxin_3_cv.x': 'mesoscale_chemokine_eotaxin_3_cv_x',
    'chem_eotaxin_3_cv.y': 'mesoscale_chemokine_eotaxin_3_cv_y',
    'chem_ip_10.x': 'mesoscale_chemokine_ip_10_x',
    'chem_ip_10.x_clnCV': 'mesoscale_chemokine_ip_10_x_clean_cv',
    'chem_ip_10.y': 'mesoscale_chemokine_ip_10_y',
    'chem_ip_10.y_clnCV': 'mesoscale_chemokine_ip_10_y_clean_cv',
    'chem_ip_10_cv.x': 'mesoscale_chemokine_ip_10_cv_x',
    'chem_ip_10_cv.y': 'mesoscale_chemokine_ip_10_cv_y',
    'chem_mcp_1.x': 'mesoscale_chemokine_mcp_1_x',
    'chem_mcp_1.x_clnCV': 'mesoscale_chemokine_mcp_1_x_clean_cv',
    'chem_mcp_1.y': 'mesoscale_chemokine_mcp_1_y',
    'chem_mcp_1.y_clnCV': 'mesoscale_chemokine_mcp_1_y_clean_cv',
    'chem_mcp_1_cv.x': 'mesoscale_chemokine_mcp_1_cv_x',
    'chem_mcp_1_cv.y': 'mesoscale_chemokine_mcp_1_cv_y',
    'chem_mcp_4.x': 'mesoscale_chemokine_mcp_4_x',
    'chem_mcp_4.x_clnCV': 'mesoscale_chemokine_mcp_4_x_clean_cv',
    'chem_mcp_4.y': 'mesoscale_chemokine_mcp_4_y',
    'chem_mcp_4.y_clnCV': 'mesoscale_chemokine_mcp_4_y_clean_cv',
    'chem_mcp_4_cv.x': 'mesoscale_chemokine_mcp_4_cv_x',
    'chem_mcp_4_cv.y': 'mesoscale_chemokine_mcp_4_cv_y',
    'chem_mdc.x': 'mesoscale_chemokine_mdc_x',
    'chem_mdc.x_clnCV': 'mesoscale_chemokine_mdc_x_clean_cv',
    'chem_mdc.y': 'mesoscale_chemokine_mdc_y',
    'chem_mdc.y_clnCV': 'mesoscale_chemokine_mdc_y_clean_cv',
    'chem_mdc_cv.x': 'mesoscale_chemokine_mdc_cv_x',
    'chem_mdc_cv.y': 'mesoscale_chemokine_mdc_cv_y',
    'chem_mip_1alpha.x': 'mesoscale_chemokine_mip_1alpha_x',
    'chem_mip_1alpha.x_clnCV': 'mesoscale_chemokine_mip_1alpha_x_clean_cv',
    'chem_mip_1alpha.y': 'mesoscale_chemokine_mip_1alpha_y',
    'chem_mip_1alpha.y_clnCV': 'mesoscale_chemokine_mip_1alpha_y_clean_cv',
    'chem_mip_1alpha_cv.x': 'mesoscale_chemokine_mip_1alpha_cv_x',
    'chem_mip_1alpha_cv.y': 'mesoscale_chemokine_mip_1alpha_cv_y',
    'chem_mip_1beta.x': 'mesoscale_chemokine_mip_1beta_x',
    'chem_mip_1beta.x_clnCV': 'mesoscale_chemokine_mip_1beta_x_clean_cv',
    'chem_mip_1beta.y': 'mesoscale_chemokine_mip_1beta_y',
    'chem_mip_1beta.y_clnCV': 'mesoscale_chemokine_mip_1beta_y_clean_cv',
    'chem_mip_1beta_cv.x': 'mesoscale_chemokine_mip_1beta_cv_x',
    'chem_mip_1beta_cv.y': 'mesoscale_chemokine_mip_1beta_cv_y',
    'chem_tarc.x': 'mesoscale_chemokine_tarc_x',
    'chem_tarc.x_clnCV': 'mesoscale_chemokine_tarc_x_clean_cv',
    'chem_tarc.y': 'mesoscale_chemokine_tarc_y',
    'chem_tarc.y_clnCV': 'mesoscale_chemokine_tarc_y_clean_cv',
    'chem_tarc_cv.x': 'mesoscale_chemokine_tarc_cv_x',
    'chem_tarc_cv.y': 'mesoscale_chemokine_tarc_cv_y',
    'cyt_ifn_gamma.x': 'mesoscale_cytokine_ifn_gamma_x',
    'cyt_ifn_gamma.x_clnCV': 'mesoscale_cytokine_ifn_gamma_x_clean_cv',
    'cyt_ifn_gamma.y': 'mesoscale_cytokine_ifn_gamma_y',
    'cyt_ifn_gamma.y_clnCV': 'mesoscale_cytokine_ifn_gamma_y_clean_cv',
    'cyt_ifn_gamma_cv.x': 'mesoscale_cytokine_ifn_gamma_cv_x',
    'cyt_ifn_gamma_cv.y': 'mesoscale_cytokine_ifn_gamma_cv_y',
    'cyt_il_10.x': 'mesoscale_cytokine_il_10_x',
    'cyt_il_10.x_clnCV': 'mesoscale_cytokine_il_10_x_clean_cv',
    'cyt_il_10.y': 'mesoscale_cytokine_il_10_y',
    'cyt_il_10.y_clnCV': 'mesoscale_cytokine_il_10_y_clean_cv',
    'cyt_il_10_cv.x': 'mesoscale_cytokine_il_10_cv_x',
    'cyt_il_10_cv.y': 'mesoscale_cytokine_il_10_cv_y',
    'cyt_il_6.x': 'mesoscale_cytokine_il_6_x',
    'cyt_il_6.x_clnCV': 'mesoscale_cytokine_il_6_x_clean_cv',
    'cyt_il_6.y': 'mesoscale_cytokine_il_6_y',
    'cyt_il_6.y_clnCV': 'mesoscale_cytokine_il_6_y_clean_cv',
    'cyt_il_6_cv.x': 'mesoscale_cytokine_il_6_cv_x',
    'cyt_il_6_cv.y': 'mesoscale_cytokine_il_6_cv_y',
    'cyt_tnf_alph.x': 'mesoscale_cytokine_tnf_alpha_x',
    'cyt_tnf_alph.x_clnCV': 'mesoscale_cytokine_tnf_alpha_x_clean_cv',
    'cyt_tnf_alph.y': 'mesoscale_cytokine_tnf_alpha_y',
    'cyt_tnf_alph.y_clnCV': 'mesoscale_cytokine_tnf_alpha_y_clean_cv',
    'cyt_tnf_alph_cv.x': 'mesoscale_cytokine_tnf_alpha_cv_x',
    'cyt_tnf_alph_cv.y': 'mesoscale_cytokine_tnf_alpha_cv_y',
    'cyt_il_12p70.y': 'mesoscale_cytokine_il_12p70_y',
    'cyt_il_12p70_clnCV': 'mesoscale_cytokine_il_12p70_clean_cv',
    'cyt_il_12p70_cv.y': 'mesoscale_cytokine_il_12p70_cv_y',
    'cyt_il_13.y': 'mesoscale_cytokine_il_13_y',
    'cyt_il_13_clnCV': 'mesoscale_cytokine_il_13_clean_cv',
    'cyt_il_13_cv.y': 'mesoscale_cytokine_il_13_cv_y',
    'cyt_il_1beta.y': 'mesoscale_cytokine_il_1beta_y',
    'cyt_il_1beta_cv.y': 'mesoscale_cytokine_il_1beta_cv_y',
    'cyt_il_2.y': 'mesoscale_cytokine_il_2_y',
    'cyt_il_2_clnCV': 'mesoscale_cytokine_il_2_clean_cv',
    'cyt_il_2_cv.y': 'mesoscale_cytokine_il_2_cv_y',
    'cyt_il_4.y': 'mesoscale_cytokine_il_4_y',
    'cyt_il_4_clnCV': 'mesoscale_cytokine_il_4_clean_cv',
    'cyt_il_4_cv.y': 'mesoscale_cytokine_il_4_cv_y',
    'cyt_il_8.y': 'mesoscale_cytokine_il_8_y',
    'cyt_il_8_clnCV': 'mesoscale_cytokine_il_8_clean_cv',
    'cyt_il_8_cv.y': 'mesoscale_cytokine_il_8_cv_y',
    'il_8_p.y': 'mesoscale_il_8_p_y',
    'il_8_p_clnCV': 'mesoscale_il_8_p_clean_cv',
    'il_8_p_cv.y': 'mesoscale_il_8_p_cv_y',
    'vasc_crp': 'mesoscale_vascular_crp',
    'vasc_crp_cv': 'mesoscale_vascular_crp_cv',
    'vasc_crp_clnCV': 'mesoscale_vascular_crp_clean_cv',
    'vasc_icam_1': 'mesoscale_vascular_icam_1',
    'vasc_icam_1_cv': 'mesoscale_vascular_icam_1_cv',
    'vasc_icam_1_clnCV': 'mesoscale_vascular_icam_1_clean_cv',
    'vasc_saa': 'mesoscale_vascular_saa',
    'vasc_saa_cv': 'mesoscale_vascular_saa_cv',
    'vasc_saa_clnCV': 'mesoscale_vascular_saa_clean_cv',
    'vasc_vcam_1': 'mesoscale_vascular_vcam_1',
    'vasc_vcam_1_cv': 'mesoscale_vascular_vcam_1_cv',
    'vasc_vcam_1_clnCV': 'mesoscale_vascular_vcam_1_clean_cv',
    'mesoBatch.y': 'mesoscale_batch_y',
    'mesoBatch.y_clnCV': 'mesoscale_batch_y_clean_cv',
    'mesoBatchDate.y': 'mesoscale_batch_date_y',
    'mesoBatchDate.y_clnCV': 'mesoscale_batch_date_y_clean_cv',
    
    # BLOOD LABORATORY VALUES
    'homair': 'homeostatic_model_assessment_insulin_resistance',
    'Glucose..mg.dL': 'glucose_mg_dl',
    'Hemoglobin.A1C': 'hemoglobin_a1c_percent',
    'Insulin..uU.ml': 'insulin_uu_ml',
    'Total.Cholesterol.mg.dl': 'total_cholesterol_mg_dl',
    'Triglycerides': 'triglycerides_mg_dl',
    'HDL.mg.dL': 'hdl_cholesterol_mg_dl',
    'LDL.mg.dL': 'ldl_cholesterol_mg_dl',
    'hsCRP..mg.L': 'high_sensitivity_crp_mg_l',
    'CholesterolHDLRatio': 'cholesterol_hdl_ratio',
    'NonHDLCholesterol': 'non_hdl_cholesterol',
    
    # BRAIN IMAGING - MRI MEASURES
    # MRI volumetric measurements
    'MRIDate': 'mri_scan_date',
    'ScannerID': 'scanner_id',
    'SourceID': 'image_source_id',
    't1pipeline': 't1_processing_pipeline',
    'GMV_TIV_out': 'gray_matter_volume_to_total_intracranial_volume_ratio',
    'GMV': 'gray_matter_volume',
    'WMV': 'white_matter_volume',
    'CSF': 'cerebrospinal_fluid_volume',
    'TIV': 'total_intracranial_volume',
    'hippo_UCD': 'hippocampal_volume_ucd',
    'left_hippo_UCD': 'left_hippocampal_volume_ucd',
    'right_hippo_UCD': 'right_hippocampal_volume_ucd',
    'loghippo_UCD': 'log_hippocampal_volume_ucd',
    'logleft_hippo_UCD': 'log_left_hippocampal_volume_ucd',
    'logright_hippo_UCD': 'log_right_hippocampal_volume_ucd',
    'gmv_UCD': 'gray_matter_volume_ucd',
    'wmv_UCD': 'white_matter_volume_ucd',
    'csf_UCD': 'cerebrospinal_fluid_volume_ucd',
    'tiv_UCD': 'total_intracranial_volume_ucd',
    'loggmv_UCD': 'log_gray_matter_volume_ucd',
    'logwmv_UCD': 'log_white_matter_volume_ucd',
    'logcsf_UCD': 'log_cerebrospinal_fluid_volume_ucd',
    'logtiv_UCD': 'log_total_intracranial_volume_ucd',
    'Residual loggmv_UCD': 'residual_log_gray_matter_volume_ucd',
    'Residual logwmv_UCD': 'residual_log_white_matter_volume_ucd',
    'Residual loghippo_UCD': 'residual_log_hippocampal_volume_ucd',
    'Residual spatial': 'residual_spatial',
    'cerebrum_tcb_UCD': 'cerebrum_total_cerebral_blood_ucd',
    'cerebrum_tcc_UCD': 'cerebrum_total_cerebral_cortex_ucd',
    'cerebrum_tcv_UCD': 'cerebrum_total_cerebral_volume_ucd',
    'logcerebrum_tcb_UCD': 'log_cerebrum_total_cerebral_blood_ucd',
    'logcerebrum_tcc_UCD': 'log_cerebrum_total_cerebral_cortex_ucd',
    'logcerebrum_tcv_UCD': 'log_cerebrum_total_cerebral_volume_ucd',
    'GM_mm3': 'gray_matter_volume_mm3',
    'WM_mm3': 'white_matter_volume_mm3',
    'CSF_mm3': 'cerebrospinal_fluid_volume_mm3',
    'ICV_mm3': 'intracranial_volume_mm3',
    'TIV_prod4': 'total_intracranial_volume_prod4',
    
    # White matter hyperintensities
    'WMHpipeline': 'white_matter_hyperintensity_pipeline',
    'WMH_mm3': 'white_matter_hyperintensity_volume_mm3',
    'WMH_mL': 'white_matter_hyperintensity_volume_ml',
    'logWMH': 'log_white_matter_hyperintensity_volume',
    'wmh_UCD': 'white_matter_hyperintensity_ucd',
    'logwmh_UCD': 'log_white_matter_hyperintensity_ucd',
    
    # DTI measures global
    'meanFW_UCD': 'mean_free_water_ucd',
    'meanFA_UCD': 'mean_fractional_anisotropy_ucd',
    'Log[meanFA_UCD]': 'log_mean_fractional_anisotropy_ucd',
    'meanMD_UCD': 'mean_mean_diffusivity_ucd',
    'Log[meanMD_UCD]': 'log_mean_mean_diffusivity_ucd',
    'DTIv2_procPipeline': 'dti_v2_processing_pipeline',
    'DTIv6_procPipeline': 'dti_v6_processing_pipeline',
    'globalFA.2': 'global_fractional_anisotropy_v2',
    'globalMD.2': 'global_mean_diffusivity_v2',
    'globalAD.2': 'global_axial_diffusivity_v2',
    'globalRD.2': 'global_radial_diffusivity_v2',
    'globalFA.6': 'global_fractional_anisotropy_v6',
    'globalMD.6': 'global_mean_diffusivity_v6',
    'globalAD.6': 'global_axial_diffusivity_v6',
    'globalRD.6': 'global_radial_diffusivity_v6',
    
    # DTI measures for specific tracts (v2)
    'Anterior_corona_radiata_L_fa.2': 'dti_anterior_corona_radiata_left_fa_v2',
    'Anterior_corona_radiata_L_md.2': 'dti_anterior_corona_radiata_left_md_v2',
    'Anterior_corona_radiata_L_ad.2': 'dti_anterior_corona_radiata_left_ad_v2',
    'Anterior_corona_radiata_L_rd.2': 'dti_anterior_corona_radiata_left_rd_v2',
    'Anterior_corona_radiata_R_fa.2': 'dti_anterior_corona_radiata_right_fa_v2',
    'Anterior_corona_radiata_R_md.2': 'dti_anterior_corona_radiata_right_md_v2',
    'Anterior_corona_radiata_R_ad.2': 'dti_anterior_corona_radiata_right_ad_v2',
    'Anterior_corona_radiata_R_rd.2': 'dti_anterior_corona_radiata_right_rd_v2',
    'Anterior_limb_of_internal_capsule_L_fa.2': 'dti_anterior_limb_internal_capsule_left_fa_v2',
    'Anterior_limb_of_internal_capsule_L_md.2': 'dti_anterior_limb_internal_capsule_left_md_v2',
    'Anterior_limb_of_internal_capsule_L_ad.2': 'dti_anterior_limb_internal_capsule_left_ad_v2',
    'Anterior_limb_of_internal_capsule_L_rd.2': 'dti_anterior_limb_internal_capsule_left_rd_v2',
    'Anterior_limb_of_internal_capsule_R_fa.2': 'dti_anterior_limb_internal_capsule_right_fa_v2',
    'Anterior_limb_of_internal_capsule_R_md.2': 'dti_anterior_limb_internal_capsule_right_md_v2',
    'Anterior_limb_of_internal_capsule_R_ad.2': 'dti_anterior_limb_internal_capsule_right_ad_v2',
    'Anterior_limb_of_internal_capsule_R_rd.2': 'dti_anterior_limb_internal_capsule_right_rd_v2',
    'Body_of_corpus_callosum_fa.2': 'dti_body_corpus_callosum_fa_v2',
    'Body_of_corpus_callosum_md.2': 'dti_body_corpus_callosum_md_v2',
    'Body_of_corpus_callosum_ad.2': 'dti_body_corpus_callosum_ad_v2',
    'Body_of_corpus_callosum_rd.2': 'dti_body_corpus_callosum_rd_v2',
    'Cerebral_peduncle_L_fa.2': 'dti_cerebral_peduncle_left_fa_v2',
    'Cerebral_peduncle_L_md.2': 'dti_cerebral_peduncle_left_md_v2',
    'Cerebral_peduncle_L_ad.2': 'dti_cerebral_peduncle_left_ad_v2',
    'Cerebral_peduncle_L_rd.2': 'dti_cerebral_peduncle_left_rd_v2',
    'Cerebral_peduncle_R_fa.2': 'dti_cerebral_peduncle_right_fa_v2',
    'Cerebral_peduncle_R_md.2': 'dti_cerebral_peduncle_right_md_v2',
    'Cerebral_peduncle_R_ad.2': 'dti_cerebral_peduncle_right_ad_v2',
    'Cerebral_peduncle_R_rd.2': 'dti_cerebral_peduncle_right_rd_v2',
    'Cingulum_cingulate_gyrus_L_fa.2': 'dti_cingulum_cingulate_gyrus_left_fa_v2',
    'Cingulum_cingulate_gyrus_L_md.2': 'dti_cingulum_cingulate_gyrus_left_md_v2',
    'Cingulum_cingulate_gyrus_L_ad.2': 'dti_cingulum_cingulate_gyrus_left_ad_v2',
    'Cingulum_cingulate_gyrus_L_rd.2': 'dti_cingulum_cingulate_gyrus_left_rd_v2',
    'Cingulum_cingulate_gyrus_R_fa.2': 'dti_cingulum_cingulate_gyrus_right_fa_v2',
    'Cingulum_cingulate_gyrus_R_md.2': 'dti_cingulum_cingulate_gyrus_right_md_v2',
    'Cingulum_cingulate_gyrus_R_ad.2': 'dti_cingulum_cingulate_gyrus_right_ad_v2',
    'Cingulum_cingulate_gyrus_R_rd.2': 'dti_cingulum_cingulate_gyrus_right_rd_v2',
    'Cingulum_hippocampus_L_fa.2': 'dti_cingulum_hippocampus_left_fa_v2',
    'Cingulum_hippocampus_L_md.2': 'dti_cingulum_hippocampus_left_md_v2',
    'Cingulum_hippocampus_L_ad.2': 'dti_cingulum_hippocampus_left_ad_v2',
    'Cingulum_hippocampus_L_rd.2': 'dti_cingulum_hippocampus_left_rd_v2',
    'Cingulum_hippocampus_R_fa.2': 'dti_cingulum_hippocampus_right_fa_v2',
    'Cingulum_hippocampus_R_md.2': 'dti_cingulum_hippocampus_right_md_v2',
    'Cingulum_hippocampus_R_ad.2': 'dti_cingulum_hippocampus_right_ad_v2',
    'Cingulum_hippocampus_R_rd.2': 'dti_cingulum_hippocampus_right_rd_v2',
    'Corticospinal_tract_L_fa.2': 'dti_corticospinal_tract_left_fa_v2',
    'Corticospinal_tract_L_md.2': 'dti_corticospinal_tract_left_md_v2',
    'Corticospinal_tract_L_ad.2': 'dti_corticospinal_tract_left_ad_v2',
    'Corticospinal_tract_L_rd.2': 'dti_corticospinal_tract_left_rd_v2',
    'Corticospinal_tract_R_fa.2': 'dti_corticospinal_tract_right_fa_v2',
    'Corticospinal_tract_R_md.2': 'dti_corticospinal_tract_right_md_v2',
    'Corticospinal_tract_R_ad.2': 'dti_corticospinal_tract_right_ad_v2',
    'Corticospinal_tract_R_rd.2': 'dti_corticospinal_tract_right_rd_v2',
    'External_capsule_L_fa.2': 'dti_external_capsule_left_fa_v2',
    'External_capsule_L_md.2': 'dti_external_capsule_left_md_v2',
    'External_capsule_L_ad.2': 'dti_external_capsule_left_ad_v2',
    'External_capsule_L_rd.2': 'dti_external_capsule_left_rd_v2',
    'External_capsule_R_fa.2': 'dti_external_capsule_right_fa_v2',
    'External_capsule_R_md.2': 'dti_external_capsule_right_md_v2',
    'External_capsule_R_ad.2': 'dti_external_capsule_right_ad_v2',
    'External_capsule_R_rd.2': 'dti_external_capsule_right_rd_v2',
    'Fornix_column_and_body_of_fornix_fa.2': 'dti_fornix_column_body_fa_v2',
    'Fornix_column_and_body_of_fornix_md.2': 'dti_fornix_column_body_md_v2',
    'Fornix_column_and_body_of_fornix_ad.2': 'dti_fornix_column_body_ad_v2',
    'Fornix_column_and_body_of_fornix_rd.2': 'dti_fornix_column_body_rd_v2',
    'Fornix__Stria_terminalis_L_fa.2': 'dti_fornix_stria_terminalis_left_fa_v2',
    'Fornix__Stria_terminalis_L_md.2': 'dti_fornix_stria_terminalis_left_md_v2',
    'Fornix__Stria_terminalis_L_ad.2': 'dti_fornix_stria_terminalis_left_ad_v2',
    'Fornix__Stria_terminalis_L_rd.2': 'dti_fornix_stria_terminalis_left_rd_v2',
    'Fornix__Stria_terminalis_R_fa.2': 'dti_fornix_stria_terminalis_right_fa_v2',
    'Fornix__Stria_terminalis_R_md.2': 'dti_fornix_stria_terminalis_right_md_v2',
    'Fornix__Stria_terminalis_R_ad.2': 'dti_fornix_stria_terminalis_right_ad_v2',
    'Fornix__Stria_terminalis_R_rd.2': 'dti_fornix_stria_terminalis_right_rd_v2',
    'Genu_of_corpus_callosum_fa.2': 'dti_genu_corpus_callosum_fa_v2',
    'Genu_of_corpus_callosum_md.2': 'dti_genu_corpus_callosum_md_v2',
    'Genu_of_corpus_callosum_ad.2': 'dti_genu_corpus_callosum_ad_v2',
    'Genu_of_corpus_callosum_rd.2': 'dti_genu_corpus_callosum_rd_v2',
    'Inferior_cerebellar_peduncle_L_fa.2': 'dti_inferior_cerebellar_peduncle_left_fa_v2',
    'Inferior_cerebellar_peduncle_L_md.2': 'dti_inferior_cerebellar_peduncle_left_md_v2',
    'Inferior_cerebellar_peduncle_L_ad.2': 'dti_inferior_cerebellar_peduncle_left_ad_v2',
    'Inferior_cerebellar_peduncle_L_rd.2': 'dti_inferior_cerebellar_peduncle_left_rd_v2',
    'Inferior_cerebellar_peduncle_R___fa.2': 'dti_inferior_cerebellar_peduncle_right_fa_v2',
    'Inferior_cerebellar_peduncle_R___md.2': 'dti_inferior_cerebellar_peduncle_right_md_v2',
    'Inferior_cerebellar_peduncle_R___ad.2': 'dti_inferior_cerebellar_peduncle_right_ad_v2',
    'Inferior_cerebellar_peduncle_R___rd.2': 'dti_inferior_cerebellar_peduncle_right_rd_v2',
    'Medial_lemniscus_L_fa.2': 'dti_medial_lemniscus_left_fa_v2',
    'Medial_lemniscus_L_md.2': 'dti_medial_lemniscus_left_md_v2',
    'Medial_lemniscus_L_ad.2': 'dti_medial_lemniscus_left_ad_v2',
    'Medial_lemniscus_L_rd.2': 'dti_medial_lemniscus_left_rd_v2',
    'Medial_lemniscus_R_fa.2': 'dti_medial_lemniscus_right_fa_v2',
    'Medial_lemniscus_R_md.2': 'dti_medial_lemniscus_right_md_v2',
    'Medial_lemniscus_R_ad.2': 'dti_medial_lemniscus_right_ad_v2',
    'Medial_lemniscus_R_rd.2': 'dti_medial_lemniscus_right_rd_v2',
    'Middle_cerebellar_peduncle_fa.2': 'dti_middle_cerebellar_peduncle_fa_v2',
    'Middle_cerebellar_peduncle_md.2': 'dti_middle_cerebellar_peduncle_md_v2',
    'Middle_cerebellar_peduncle_ad.2': 'dti_middle_cerebellar_peduncle_ad_v2',
    'Middle_cerebellar_peduncle_rd.2': 'dti_middle_cerebellar_peduncle_rd_v2',
    'Pontine_crossing_tract_fa.2': 'dti_pontine_crossing_tract_fa_v2',
    'Pontine_crossing_tract_md.2': 'dti_pontine_crossing_tract_md_v2',
    'Pontine_crossing_tract_ad.2': 'dti_pontine_crossing_tract_ad_v2',
    'Pontine_crossing_tract_rd.2': 'dti_pontine_crossing_tract_rd_v2',
    'Posterior_corona_radiata_L_fa.2': 'dti_posterior_corona_radiata_left_fa_v2',
    'Posterior_corona_radiata_L_md.2': 'dti_posterior_corona_radiata_left_md_v2',
    'Posterior_corona_radiata_L_ad.2': 'dti_posterior_corona_radiata_left_ad_v2',
    'Posterior_corona_radiata_L_rd.2': 'dti_posterior_corona_radiata_left_rd_v2',
    'Posterior_corona_radiata_R_fa.2': 'dti_posterior_corona_radiata_right_fa_v2',
    'Posterior_corona_radiata_R_md.2': 'dti_posterior_corona_radiata_right_md_v2',
    'Posterior_corona_radiata_R_ad.2': 'dti_posterior_corona_radiata_right_ad_v2',
    'Posterior_corona_radiata_R_rd.2': 'dti_posterior_corona_radiata_right_rd_v2',
    'Posterior_limb_of_internal_capsule_L_fa.2': 'dti_posterior_limb_internal_capsule_left_fa_v2',
    'Posterior_limb_of_internal_capsule_L_md.2': 'dti_posterior_limb_internal_capsule_left_md_v2',
    'Posterior_limb_of_internal_capsule_L_ad.2': 'dti_posterior_limb_internal_capsule_left_ad_v2',
    'Posterior_limb_of_internal_capsule_L_rd.2': 'dti_posterior_limb_internal_capsule_left_rd_v2',
    'Posterior_limb_of_internal_capsule_R_fa.2': 'dti_posterior_limb_internal_capsule_right_fa_v2',
    'Posterior_limb_of_internal_capsule_R_md.2': 'dti_posterior_limb_internal_capsule_right_md_v2',
    'Posterior_limb_of_internal_capsule_R_ad.2': 'dti_posterior_limb_internal_capsule_right_ad_v2',
    'Posterior_limb_of_internal_capsule_R_rd.2': 'dti_posterior_limb_internal_capsule_right_rd_v2',
    'Posterior_thalamic_radiation_L_fa.2': 'dti_posterior_thalamic_radiation_left_fa_v2',
    'Posterior_thalamic_radiation_L_md.2': 'dti_posterior_thalamic_radiation_left_md_v2',
    'Posterior_thalamic_radiation_L_ad.2': 'dti_posterior_thalamic_radiation_left_ad_v2',
    'Posterior_thalamic_radiation_L_rd.2': 'dti_posterior_thalamic_radiation_left_rd_v2',
    'Posterior_thalamic_radiation_R_fa.2': 'dti_posterior_thalamic_radiation_right_fa_v2',
    'Posterior_thalamic_radiation_R_md.2': 'dti_posterior_thalamic_radiation_right_md_v2',
    'Posterior_thalamic_radiation_R_ad.2': 'dti_posterior_thalamic_radiation_right_ad_v2',
    'Posterior_thalamic_radiation_R_rd.2': 'dti_posterior_thalamic_radiation_right_rd_v2',
    'Retrolenticular_part_of_internal_capsule_L_fa.2': 'dti_retrolenticular_internal_capsule_left_fa_v2',
    'Retrolenticular_part_of_internal_capsule_L_md.2': 'dti_retrolenticular_internal_capsule_left_md_v2',
    'Retrolenticular_part_of_internal_capsule_L_ad.2': 'dti_retrolenticular_internal_capsule_left_ad_v2',
    'Retrolenticular_part_of_internal_capsule_L_rd.2': 'dti_retrolenticular_internal_capsule_left_rd_v2',
    'Retrolenticular_part_of_internal_capsule_R_fa.2': 'dti_retrolenticular_internal_capsule_right_fa_v2',
    'Retrolenticular_part_of_internal_capsule_R_md.2': 'dti_retrolenticular_internal_capsule_right_md_v2',
    'Retrolenticular_part_of_internal_capsule_R_ad.2': 'dti_retrolenticular_internal_capsule_right_ad_v2',
    'Retrolenticular_part_of_internal_capsule_R_rd.2': 'dti_retrolenticular_internal_capsule_right_rd_v2',
    'Sagittal_stratum_L_fa.2': 'dti_sagittal_stratum_left_fa_v2',
    'Sagittal_stratum_L_md.2': 'dti_sagittal_stratum_left_md_v2',
    'Sagittal_stratum_L_ad.2': 'dti_sagittal_stratum_left_ad_v2',
    'Sagittal_stratum_L_rd.2': 'dti_sagittal_stratum_left_rd_v2',
    'Sagittal_stratum_R_fa.2': 'dti_sagittal_stratum_right_fa_v2',
    'Sagittal_stratum_R_md.2': 'dti_sagittal_stratum_right_md_v2',
    'Sagittal_stratum_R_ad.2': 'dti_sagittal_stratum_right_ad_v2',
    'Sagittal_stratum_R_rd.2': 'dti_sagittal_stratum_right_rd_v2',
    'Splenium_of_corpus_callosum_fa.2': 'dti_splenium_corpus_callosum_fa_v2',
    'Splenium_of_corpus_callosum_md.2': 'dti_splenium_corpus_callosum_md_v2',
    'Splenium_of_corpus_callosum_ad.2': 'dti_splenium_corpus_callosum_ad_v2',
    'Splenium_of_corpus_callosum_rd.2': 'dti_splenium_corpus_callosum_rd_v2',
    'Superior_cerebellar_peduncle_L_fa.2': 'dti_superior_cerebellar_peduncle_left_fa_v2',
    'Superior_cerebellar_peduncle_L_md.2': 'dti_superior_cerebellar_peduncle_left_md_v2',
    'Superior_cerebellar_peduncle_L_ad.2': 'dti_superior_cerebellar_peduncle_left_ad_v2',
    'Superior_cerebellar_peduncle_L_rd.2': 'dti_superior_cerebellar_peduncle_left_rd_v2',
    'Superior_cerebellar_peduncle_R_fa.2': 'dti_superior_cerebellar_peduncle_right_fa_v2',
    'Superior_cerebellar_peduncle_R_md.2': 'dti_superior_cerebellar_peduncle_right_md_v2',
    'Superior_cerebellar_peduncle_R_ad.2': 'dti_superior_cerebellar_peduncle_right_ad_v2',
    'Superior_cerebellar_peduncle_R_rd.2': 'dti_superior_cerebellar_peduncle_right_rd_v2',
    'Superior_corona_radiata_L_fa.2': 'dti_superior_corona_radiata_left_fa_v2',
    'Superior_corona_radiata_L_md.2': 'dti_superior_corona_radiata_left_md_v2',
    'Superior_corona_radiata_L_ad.2': 'dti_superior_corona_radiata_left_ad_v2',
    'Superior_corona_radiata_L_rd.2': 'dti_superior_corona_radiata_left_rd_v2',
    'Superior_corona_radiata_R_fa.2': 'dti_superior_corona_radiata_right_fa_v2',
    'Superior_corona_radiata_R_md.2': 'dti_superior_corona_radiata_right_md_v2',
    'Superior_corona_radiata_R_ad.2': 'dti_superior_corona_radiata_right_ad_v2',
    'Superior_corona_radiata_R_rd.2': 'dti_superior_corona_radiata_right_rd_v2',
    'Superior_fronto.occipital_fasciculus_L_fa.2': 'dti_superior_fronto_occipital_fasciculus_left_fa_v2',
    'Superior_fronto.occipital_fasciculus_L_md.2': 'dti_superior_fronto_occipital_fasciculus_left_md_v2',
    'Superior_fronto.occipital_fasciculus_L_ad.2': 'dti_superior_fronto_occipital_fasciculus_left_ad_v2',
    'Superior_fronto.occipital_fasciculus_L_rd.2': 'dti_superior_fronto_occipital_fasciculus_left_rd_v2',
    'Superior_fronto.occipital_fasciculus_R_fa.2': 'dti_superior_fronto_occipital_fasciculus_right_fa_v2',
    'Superior_fronto.occipital_fasciculus_R_md.2': 'dti_superior_fronto_occipital_fasciculus_right_md_v2',
    'Superior_fronto.occipital_fasciculus_R_ad.2': 'dti_superior_fronto_occipital_fasciculus_right_ad_v2',
    'Superior_fronto.occipital_fasciculus_R_rd.2': 'dti_superior_fronto_occipital_fasciculus_right_rd_v2',
    'Superior_longitudinal_fasciculus_L_fa.2': 'dti_superior_longitudinal_fasciculus_left_fa_v2',
    'Superior_longitudinal_fasciculus_L_md.2': 'dti_superior_longitudinal_fasciculus_left_md_v2',
    'Superior_longitudinal_fasciculus_L_ad.2': 'dti_superior_longitudinal_fasciculus_left_ad_v2',
    'Superior_longitudinal_fasciculus_L_rd.2': 'dti_superior_longitudinal_fasciculus_left_rd_v2',
    'Superior_longitudinal_fasciculus_R_fa.2': 'dti_superior_longitudinal_fasciculus_right_fa_v2',
    'Superior_longitudinal_fasciculus_R_md.2': 'dti_superior_longitudinal_fasciculus_right_md_v2',
    'Superior_longitudinal_fasciculus_R_ad.2': 'dti_superior_longitudinal_fasciculus_right_ad_v2',
    'Superior_longitudinal_fasciculus_R_rd.2': 'dti_superior_longitudinal_fasciculus_right_rd_v2',
    'Tapetum_L_fa.2': 'dti_tapetum_left_fa_v2',
    'Tapetum_L_md.2': 'dti_tapetum_left_md_v2',
    'Tapetum_L_ad.2': 'dti_tapetum_left_ad_v2',
    'Tapetum_L_rd.2': 'dti_tapetum_left_rd_v2',
    'Tapetum_R_fa.2': 'dti_tapetum_right_fa_v2',
    'Tapetum_R_md.2': 'dti_tapetum_right_md_v2',
    'Tapetum_R_ad.2': 'dti_tapetum_right_ad_v2',
    'Tapetum_R_rd.2': 'dti_tapetum_right_rd_v2',
    'Uncinate_fasciculus_L_fa.2': 'dti_uncinate_fasciculus_left_fa_v2',
    'Uncinate_fasciculus_L_md.2': 'dti_uncinate_fasciculus_left_md_v2',
    'Uncinate_fasciculus_L_ad.2': 'dti_uncinate_fasciculus_left_ad_v2',
    'Uncinate_fasciculus_L_rd.2': 'dti_uncinate_fasciculus_left_rd_v2',
    'Uncinate_fasciculus_R_fa.2': 'dti_uncinate_fasciculus_right_fa_v2',
    'Uncinate_fasciculus_R_md.2': 'dti_uncinate_fasciculus_right_md_v2',
    'Uncinate_fasciculus_R_ad.2': 'dti_uncinate_fasciculus_right_ad_v2',
    'Uncinate_fasciculus_R_rd.2': 'dti_uncinate_fasciculus_right_rd_v2',
    
    # DTI measures for specific tracts (v6) - similar pattern
    'Anterior_corona_radiata_L_fa.6': 'dti_anterior_corona_radiata_left_fa_v6',
    'Anterior_corona_radiata_L_md.6': 'dti_anterior_corona_radiata_left_md_v6',
    'Anterior_corona_radiata_L_ad.6': 'dti_anterior_corona_radiata_left_ad_v6',
    'Anterior_corona_radiata_L_rd.6': 'dti_anterior_corona_radiata_left_rd_v6',
    'Anterior_corona_radiata_R_fa.6': 'dti_anterior_corona_radiata_right_fa_v6',
    'Anterior_corona_radiata_R_md.6': 'dti_anterior_corona_radiata_right_md_v6',
    'Anterior_corona_radiata_R_ad.6': 'dti_anterior_corona_radiata_right_ad_v6',
    'Anterior_corona_radiata_R_rd.6': 'dti_anterior_corona_radiata_right_rd_v6',
    
    # Continuing with the same pattern for all DTI v6 measures...
    # (For brevity I'm not listing all the rest of the v6 mappings, which would follow the same pattern as v2)
    
    # ASL measures
    'asl_prod4_50QC': 'arterial_spin_labeling_prod4_50_quality_control',
    'Delta_t_aslprod4_50': 'delta_t_arterial_spin_labeling_prod4_50',
    'Fazekas_Dx_aslprod4_50': 'fazekas_diagnosis_arterial_spin_labeling_prod4_50',
    'Fazeka_PVWM_aslprod4_50': 'fazekas_periventricular_white_matter_asl_prod4_50',
    'Fazeka_DWM_aslprod4_50': 'fazekas_deep_white_matter_asl_prod4_50',
    'InMask_aslprod4_50': 'in_mask_arterial_spin_labeling_prod4_50',
    'Label': 'label',
    'L_Accumbens_area_aslprod4_50': 'left_accumbens_area_asl_prod4_50',
    'L_Amygdala_aslprod4_50': 'left_amygdala_asl_prod4_50',
    'L_Caudate_aslprod4_50': 'left_caudate_asl_prod4_50',
    'L_Hippocampus_aslprod4_50': 'left_hippocampus_asl_prod4_50',
    'L_Inf_Lat_Vent_aslprod4_50': 'left_inferior_lateral_ventricle_asl_prod4_50',
    'L_Lat_Vent_aslprod4_50': 'left_lateral_ventricle_asl_prod4_50',
    'L_Pallidum_aslprod4_50': 'left_pallidum_asl_prod4_50',
    'L_Putamen_aslprod4_50': 'left_putamen_asl_prod4_50',
    'L_Thalamus_Proper_aslprod4_50': 'left_thalamus_proper_asl_prod4_50',
    'L_VentralDC_aslprod4_50': 'left_ventral_dc_asl_prod4_50',
    'L_choroid_plexus_aslprod4_50': 'left_choroid_plexus_asl_prod4_50',
    'L_vessel_aslprod4_50': 'left_vessel_asl_prod4_50',
    'R_Accumbens_area_aslprod4_50': 'right_accumbens_area_asl_prod4_50',
    'R_Amygdala_aslprod4_50': 'right_amygdala_asl_prod4_50',
    'R_Caudate_aslprod4_50': 'right_caudate_asl_prod4_50',
    'R_Cerebellum_Cortex_aslprod4_50': 'right_cerebellum_cortex_asl_prod4_50',
    'R_Cerebellum_WM_aslprod4_50': 'right_cerebellum_white_matter_asl_prod4_50',
    'R_Hippocampus_aslprod4_50': 'right_hippocampus_asl_prod4_50',
    'R_Inf_Lat_Vent_aslprod4_50': 'right_inferior_lateral_ventricle_asl_prod4_50',
    'R_Lat_Vent_aslprod4_50': 'right_lateral_ventricle_asl_prod4_50',
    'R_Pallidum_aslprod4_50': 'right_pallidum_asl_prod4_50',
    'R_Putamen_aslprod4_50': 'right_putamen_asl_prod4_50',
    'R_Thalamus_Proper_aslprod4_50': 'right_thalamus_proper_asl_prod4_50',
    'R_VentralDC_aslprod4_50': 'right_ventral_dc_asl_prod4_50',
    'R_choroid_plexus_aslprod4_50': 'right_choroid_plexus_asl_prod4_50',
    'R_vessel_aslprod4_50': 'right_vessel_asl_prod4_50',
    'X3rd_Vent_aslprod4_50': 'third_ventricle_asl_prod4_50',
    'X4th_Vent_aslprod4_50': 'fourth_ventricle_asl_prod4_50',
    'Brain_Stem_aslprod4_50': 'brain_stem_asl_prod4_50',
    'CSF_aslprod4_50': 'csf_asl_prod4_50',
    'WM_hypointensities_aslprod4_50': 'white_matter_hypointensities_asl_prod4_50',
    'Optic_Chiasm_aslprod4_50': 'optic_chiasm_asl_prod4_50',
    
    # FreeSurfer cortical measures
    'lh_bankssts': 'left_hemisphere_banks_superior_temporal_sulcus',
    'lh_caudalanteriorcingulate': 'left_hemisphere_caudal_anterior_cingulate',
    'lh_caudalmiddlefrontal': 'left_hemisphere_caudal_middle_frontal',
    'lh_cuneus': 'left_hemisphere_cuneus',
    'lh_entorhinal': 'left_hemisphere_entorhinal',
    'lh_frontalpole': 'left_hemisphere_frontal_pole',
    'lh_fusiform': 'left_hemisphere_fusiform',
    'lh_inferiorparietal': 'left_hemisphere_inferior_parietal',
    'lh_inferiortemporal': 'left_hemisphere_inferior_temporal',
    'lh_insula': 'left_hemisphere_insula',
    'lh_isthmuscingulate': 'left_hemisphere_isthmus_cingulate',
    'lh_lateraloccipital': 'left_hemisphere_lateral_occipital',
    'lh_lateralorbitofrontal': 'left_hemisphere_lateral_orbitofrontal',
    'lh_lingual': 'left_hemisphere_lingual',
    'lh_medialorbitofrontal': 'left_hemisphere_medial_orbitofrontal',
    'lh_middletemporal': 'left_hemisphere_middle_temporal',
    'lh_paracentral': 'left_hemisphere_paracentral',
    'lh_parahippocampal': 'left_hemisphere_parahippocampal',
    'lh_parsopercularis': 'left_hemisphere_pars_opercularis',
    'lh_parsorbitalis': 'left_hemisphere_pars_orbitalis',
    # FreeSurfer cortical measures (continued)
    'lh_parstriangularis': 'left_hemisphere_pars_triangularis',
    'lh_pericalcarine': 'left_hemisphere_pericalcarine',
    'lh_postcentral': 'left_hemisphere_postcentral',
    'lh_posteriorcingulate': 'left_hemisphere_posterior_cingulate',
    'lh_precentral': 'left_hemisphere_precentral',
    'lh_precuneus': 'left_hemisphere_precuneus',
    'lh_rostralanteriorcingulate': 'left_hemisphere_rostral_anterior_cingulate',
    'lh_rostralmiddlefrontal': 'left_hemisphere_rostral_middle_frontal',
    'lh_superiorfrontal': 'left_hemisphere_superior_frontal',
    'lh_superiorparietal': 'left_hemisphere_superior_parietal',
    'lh_superiortemporal': 'left_hemisphere_superior_temporal',
    'lh_supramarginal': 'left_hemisphere_supramarginal',
    'lh_temporalpole': 'left_hemisphere_temporal_pole',
    'lh_transversetemporal': 'left_hemisphere_transverse_temporal',
    'rh_bankssts': 'right_hemisphere_banks_superior_temporal_sulcus',
    'rh_caudalanteriorcingulate': 'right_hemisphere_caudal_anterior_cingulate',
    'rh_caudalmiddlefrontal': 'right_hemisphere_caudal_middle_frontal',
    'rh_cuneus': 'right_hemisphere_cuneus',
    'rh_entorhinal': 'right_hemisphere_entorhinal',
    'rh_frontalpole': 'right_hemisphere_frontal_pole',
    'rh_fusiform': 'right_hemisphere_fusiform',
    'rh_inferiorparietal': 'right_hemisphere_inferior_parietal',
    'rh_inferiortemporal': 'right_hemisphere_inferior_temporal',
    'rh_insula': 'right_hemisphere_insula',
    'rh_isthmuscingulate': 'right_hemisphere_isthmus_cingulate',
    'rh_lateraloccipital': 'right_hemisphere_lateral_occipital',
    'rh_lateralorbitofrontal': 'right_hemisphere_lateral_orbitofrontal',
    'rh_lingual': 'right_hemisphere_lingual',
    'rh_medialorbitofrontal': 'right_hemisphere_medial_orbitofrontal',
    'rh_middletemporal': 'right_hemisphere_middle_temporal',
    'rh_paracentral': 'right_hemisphere_paracentral',
    'rh_parahippocampal': 'right_hemisphere_parahippocampal',
    'rh_parsopercularis': 'right_hemisphere_pars_opercularis',
    'rh_parsorbitalis': 'right_hemisphere_pars_orbitalis',
    'rh_parstriangularis': 'right_hemisphere_pars_triangularis',
    'rh_pericalcarine': 'right_hemisphere_pericalcarine',
    'rh_postcentral': 'right_hemisphere_postcentral',
    'rh_posteriorcingulate': 'right_hemisphere_posterior_cingulate',
    'rh_precentral': 'right_hemisphere_precentral',
    'rh_precuneus': 'right_hemisphere_precuneus',
    'rh_rostralanteriorcingulate': 'right_hemisphere_rostral_anterior_cingulate',
    'rh_rostralmiddlefrontal': 'right_hemisphere_rostral_middle_frontal',
    'rh_superiorfrontal': 'right_hemisphere_superior_frontal',
    'rh_superiorparietal': 'right_hemisphere_superior_parietal',
    'rh_superiortemporal': 'right_hemisphere_superior_temporal',
    'rh_supramarginal': 'right_hemisphere_supramarginal',
    'rh_temporalpole': 'right_hemisphere_temporal_pole',
    'rh_transversetemporal': 'right_hemisphere_transverse_temporal',
    
    # FreeSurfer cortical measures in ASL space
    'lh_bankssts_aslprod4_50': 'left_hemisphere_banks_sts_asl_prod4_50',
    'lh_caudalantcingul_aslprod4_50': 'left_hemisphere_caudal_anterior_cingulate_asl_prod4_50',
    'lh_caudalmidfront_aslprod4_50': 'left_hemisphere_caudal_middle_frontal_asl_prod4_50',
    'lh_cuneus_aslprod4_50': 'left_hemisphere_cuneus_asl_prod4_50',
    'lh_entorhinal_aslprod4_50': 'left_hemisphere_entorhinal_asl_prod4_50',
    'lh_frontpole_aslprod4_50': 'left_hemisphere_frontal_pole_asl_prod4_50',
    'lh_fusiform_aslprod4_50': 'left_hemisphere_fusiform_asl_prod4_50',
    'lh_inferiorparietal_aslprod4_50': 'left_hemisphere_inferior_parietal_asl_prod4_50',
    'lh_inferiortemp_aslprod4_50': 'left_hemisphere_inferior_temporal_asl_prod4_50',
    'lh_insula_aslprod4_50': 'left_hemisphere_insula_asl_prod4_50',
    'lh_isthmuscingul_aslprod4_50': 'left_hemisphere_isthmus_cingulate_asl_prod4_50',
    'lh_Latoccipital_aslprod4_50': 'left_hemisphere_lateral_occipital_asl_prod4_50',
    'lh_Latorbitofront_aslprod4_50': 'left_hemisphere_lateral_orbitofrontal_asl_prod4_50',
    'lh_lingual_aslprod4_50': 'left_hemisphere_lingual_asl_prod4_50',
    'lh_medorbitofront_aslprod4_50': 'left_hemisphere_medial_orbitofrontal_asl_prod4_50',
    'lh_midtemp_aslprod4_50': 'left_hemisphere_middle_temporal_asl_prod4_50',
    'lh_paracentral_aslprod4_50': 'left_hemisphere_paracentral_asl_prod4_50',
    'lh_parahippocampal_aslprod4_50': 'left_hemisphere_parahippocampal_asl_prod4_50',
    
    # Regional connectivity measures
    'DMN_volume': 'default_mode_network_volume',
    'Executive_networkVolume': 'executive_network_volume',
    'Salience_networkVolume': 'salience_network_volume',
    'Subcortical_networkVolume': 'subcortical_network_volume',
    'Hippocampal_networkVolume': 'hippocampal_network_volume',
    'DAN_networkVolume': 'dorsal_attention_network_volume',
    'sum_disp_rsmfri': 'sum_displacement_resting_state_mri',
    'intra_dmn_fc': 'intra_default_mode_network_functional_connectivity',
    'intra_exec_fc': 'intra_executive_network_functional_connectivity',
    'intra_salience_fc': 'intra_salience_network_functional_connectivity',
    'intra_subcortical_fc': 'intra_subcortical_network_functional_connectivity',
    'intra_DAN_fc': 'intra_dorsal_attention_network_functional_connectivity',
    'intra_hippocampus_fc': 'intra_hippocampus_functional_connectivity',
    'inter_SN_subcort_fc': 'inter_salience_subcortical_network_connectivity',
    'inter_dmn_subcort_fc': 'inter_default_mode_subcortical_network_connectivity',
    'inter_exec_subcort_fc': 'inter_executive_subcortical_network_connectivity',
    'inter_dmn_SN_fc': 'inter_default_mode_salience_network_connectivity',
    'inter_Exec_SN_fc': 'inter_executive_salience_network_connectivity',
    'inter_Exec_DMN_fc': 'inter_executive_default_mode_network_connectivity',
    'inter_dmn_hippo_fc': 'inter_default_mode_hippocampus_connectivity',
    'inter_antDMN_hc_fc': 'inter_anterior_default_mode_hippocampus_connectivity',
    'inter_postDMN_hc_fc': 'inter_posterior_default_mode_hippocampus_connectivity',
    'inter_ant_post_dmn_fc': 'inter_anterior_posterior_default_mode_connectivity',
    'thalamus_DMN_fc': 'thalamus_default_mode_network_connectivity',
    'thalamus_postDMN_fc': 'thalamus_posterior_default_mode_connectivity',
    'thalamus_antDMN_fc': 'thalamus_anterior_default_mode_connectivity',
    'ge_nothresh_fc': 'global_efficiency_no_threshold_functional_connectivity',
    'modularity_nothresh_fc': 'modularity_no_threshold_functional_connectivity',
    'small_worldness_nothresh_fc': 'small_worldness_no_threshold_functional_connectivity',
    'assortativity_nothresh_fc': 'assortativity_no_threshold_functional_connectivity',
    
    # PET imaging
    'PETDate': 'pet_scan_date',
    'PETDayDiff': 'pet_scan_day_difference',
    'PETScannerID': 'pet_scanner_id',
    'pet_scan_type': 'pet_scan_type',
    'amyloid_pet_status': 'amyloid_pet_status',
    'av45_suvr': 'av45_standardized_uptake_value_ratio',
    'av45_amyloid_positive': 'av45_amyloid_positive',
    'pib_suvr': 'pib_standardized_uptake_value_ratio',
    'pib_amyloid_positive': 'pib_amyloid_positive',
    'pet_visual_read': 'pet_visual_read',
    'subject_id': 'subject_id',
    
    # COGNITIVE TEST SCORES
    # Global cognitive measures
    'neuropsychDate': 'neuropsychological_testing_date',
    'z_globalCogCompos': 'z_score_global_cognitive_composite',
    'z_globalBrainCompos': 'z_score_global_brain_composite',
    'bsexzBrainDiscrep': 'benson_simple_executive_brain_discrepancy',
    'memoryzBrainDiscrep': 'memory_brain_discrepancy',
    'spatialBrainDiscrep': 'spatial_brain_discrepancy',
    'globalCogBrainDiscrep': 'global_cognitive_brain_discrepancy',
    
    # Domain-specific z-scores
    'memoryzscore': 'z_score_memory',
    'bsexzscore': 'z_score_benson_simple_executive',
    'verbal': 'verbal_score',
    'spatial': 'spatial_score',
    'executive_composite': 'executive_composite_score',
    'executive_se': 'executive_standard_error',
    'fluency_factor': 'fluency_factor_score',
    'fluency_se': 'fluency_standard_error',
    'cog_control_factor': 'cognitive_control_factor_score',
    'cog_control_se': 'cognitive_control_standard_error',
    'working_memory_factor': 'working_memory_factor_score',
    'working_memory_se': 'working_memory_standard_error',
    'executive_composite_tbct': 'executive_composite_tbct_score',
    'executive_se_tbct': 'executive_standard_error_tbct',
    'fluency_factor_tbct': 'fluency_factor_tbct_score',
    'fluency_se_tbct': 'fluency_standard_error_tbct',
    'cog_control_factor_tbct': 'cognitive_control_factor_tbct_score',
    'cog_control_se_tbct': 'cognitive_control_standard_error_tbct',
    'working_memory_factor_tbct': 'working_memory_factor_tbct_score',
    'working_memory_se_tbct': 'working_memory_standard_error_tbct',
    
    # General cognitive tests
    'MMSETot': 'mini_mental_state_exam_total',
    'PENTAGON': 'pentagon_drawing_score',
    'MOCATOTS': 'montreal_cognitive_assessment_total',
    'FormVer': 'form_version',
    'BOSTON': 'boston_naming_test_score',
    'MTTime': 'movement_time_seconds',
    'Log[MTTime]': 'log_movement_time_seconds',
    'MTCorr': 'movement_time_correct_responses',
    'MTError': 'movement_time_errors',
    'mtratio': 'movement_time_ratio',
    'mtln': 'movement_time_natural_log',
    'MTTimez': 'movement_time_z_score',
    
    # Digit span and fluency tests
    'DIGIF': 'digit_span_forward',
    'DIGIB': 'digit_span_backward',
    'DigitFW': 'digit_span_forward',
    'DigitBW': 'digit_span_backward',
    'DigitFW_longit': 'digit_span_forward_longitudinal',
    'DigitBW_longit': 'digit_span_backward_longitudinal',
    'DigitBWz': 'digit_span_backward_z_score',
    'DIGFORCT': 'digit_span_forward_correct',
    'DIGBACCT': 'digit_span_backward_correct',
    'DFCorr': 'design_fluency_correct',
    'DFCorrz': 'design_fluency_correct_z_score',
    'DFEmpC': 'design_fluency_empty_correct',
    'DFSwchC': 'design_fluency_switch_correct',
    'DFSwchR': 'design_fluency_switch_ratio',
    'DFSwRV': 'design_fluency_switch_ratio_value',
    'vfCorr': 'verbal_fluency_correct',
    'VEG': 'vegetable_naming_score',
    
    # Trail Making Test
    'TRAILA': 'trail_making_test_a_score',
    'TRAILALI': 'trail_making_test_a_lines',
    'TRAILB': 'trail_making_test_b_score',
    'TRAILBLI': 'trail_making_test_b_lines',

    # Memory tests
    'ModRey': 'modified_rey_osterrieth_figure',
    'Rey10m': 'rey_osterrieth_10_minute_delay',
    'ReyRecg': 'rey_osterrieth_recognition',
    'ModReyB': 'modified_rey_osterrieth_figure_b',
    'ReyB10m': 'rey_osterrieth_b_10_minute_delay',
    'MEMUNITS': 'memory_units',
    'MEMTIME': 'memory_time',
    'HCorr': 'h_correct',
    'immrecall': 'immediate_recall_score',
    'bensonrecall': 'benson_recall_score',
    'immrecallz': 'immediate_recall_z_score',
    'bensonrecallz': 'benson_recall_z_score',
    
    # California Verbal Learning Test
    'CVForm': 'california_verbal_learning_test_form',
    'CV2Form': 'california_verbal_learning_test_2_form',
    'CV2T1C': 'cvlt2_trial1_correct',
    'CV2T2C': 'cvlt2_trial2_correct',
    'CV2T3C': 'cvlt2_trial3_correct',
    'CV2T4C': 'cvlt2_trial4_correct',
    'CV2T5C': 'cvlt2_trial5_correct',
    'CV2TbC': 'cvlt2_trial_b_correct',
    'CV2SFRC': 'cvlt2_short_free_recall_correct',
    'CV2LFRC': 'cvlt2_long_free_recall_correct',
    'CV2LFRI': 'cvlt2_long_free_recall_intrusions',
    'CV2Hit': 'cvlt2_hits',
    'CV2bR': 'cvlt2_b_recognition',
    'CV2bU': 'cvlt2_b_unique',
    'CV2NP': 'cvlt2_new_positive',
    'CV2NU': 'cvlt2_new_unique',
    'cv2phit': 'cvlt2_proportion_hits',
    'cv2pfp': 'cvlt2_proportion_false_positives',
    'cv2zhit': 'cvlt2_z_score_hits',
    'cv2zfp': 'cvlt2_z_score_false_positives',
    'cv2dprime': 'cvlt2_d_prime',
    'cv2bias': 'cvlt2_bias',
    'CV2LFRCz': 'cvlt2_long_free_recall_correct_z_score',
    'cv2dprimez': 'cvlt2_d_prime_z_score',
    'cv2fptot': 'cvlt2_false_positives_total',
    
    # Rey Auditory Verbal Learning Test
    'Recog': 'recognition_score',
    'RecogCorrAgeMean': 'recognition_correct_age_mean',
    'RecogCorrAgeSD': 'recognition_correct_age_sd',
    'RecogSMEAgeMean': 'recognition_semantic_error_age_mean',
    'RecogSMEAgeSD': 'recognition_semantic_error_age_sd',
    'RecogIntAgeMean': 'recognition_intrusion_age_mean',
    'RecogIntAgeSD': 'recognition_intrusion_age_sd',
    'RecogDPrimeAgeMean': 'recognition_d_prime_age_mean',
    'RecogDPrimeAgeSD': 'recognition_d_prime_age_sd',
    'ZAgeRecogCorr': 'z_score_age_recognition_correct',
    'ZAgeRecogSME': 'z_score_age_recognition_semantic_error',
    'ZAgeRecogInt': 'z_score_age_recognition_intrusion',
    'ZAgeRecogDPrime': 'z_score_age_recognition_d_prime',
    'Recog_FirstTP': 'recognition_first_true_positive',
    'Recog_FPs': 'recognition_false_positives',
    'Recog_phit': 'recognition_proportion_hits',
    'Recog_pfp': 'recognition_proportion_false_positives',
    'Recog_zhit': 'recognition_z_score_hits',
    'Recog_zfp': 'recognition_z_score_false_positives',
    'Recog_dprime': 'recognition_d_prime',
    'Recog_favbias': 'recognition_favorite_bias',
    
    # Brain Health Assessment
    'BHADate': 'brain_health_assessment_date',
    'BHADayDiff': 'brain_health_assessment_day_difference',
    'BHADayDiffLastVisit': 'brain_health_assessment_day_diff_last_visit',
    'BHADayDiffSinceBaseline': 'brain_health_assessment_day_diff_baseline',
    'MatchCorrect': 'bha_match_correct',
    'MatchError': 'bha_match_error',
    'MatchCorrAgeMean': 'match_correct_age_mean',
    'MatchCorrAgeSD': 'match_correct_age_sd',
    'MatchErrorAgeMean': 'match_error_age_mean',
    'MatchErrorAgeSD': 'match_error_age_sd',
    'ZAgeMatchCorr': 'z_score_age_match_correct',
    'ZAgeMatchError': 'z_score_age_match_error',
    'FavoritesRecall1': 'bha_favorites_recall1',
    'FavoritesRecall2': 'bha_favorites_recall2',
    'FavoritesDelay': 'bha_favorites_delay',
    'FavoritesTotal': 'bha_favorites_total',
    'FavoritesRecog_Correct': 'bha_favorites_recognition_correct',
    'FavoritesRecog_SME': 'bha_favorites_recognition_semantic_error',
    'FavoritesRecog_I': 'bha_favorites_recognition_intrusion',
    'FavR1AgeMean': 'favorites_recall1_age_mean',
    'FavR1AgeSD': 'favorites_recall1_age_sd',
    'FavR2AgeMean': 'favorites_recall2_age_mean',
    'FavR2AgeSD': 'favorites_recall2_age_sd',
    'FavDelayAgeMean': 'favorites_delay_age_mean',
    'FavDelayAgeSD': 'favorites_delay_age_sd',
    'FavTotAgeMean': 'favorites_total_age_mean',
    'FavTotAgeSD': 'favorites_total_age_sd',
    'ZAgeFavR1': 'z_score_age_favorites_recall1',
    'ZAgeFavR2': 'z_score_age_favorites_recall2',
    'ZAgeFavDelay': 'z_score_age_favorites_delay',
    'ZAgeFavTotal': 'z_score_age_favorites_total',
    
    # Line and dot perception tasks
    'LineLength': 'bha_line_length',
    'LLCatchTrial': 'line_length_catch_trial',
    'LineOrientation': 'bha_line_orientation',
    'LOCatchTrial': 'line_orientation_catch_trial',
    'LLAgeMean': 'line_length_age_mean',
    'LLAgeSD': 'line_length_age_sd',
    'ZAgeLL': 'z_score_age_line_length',
    'LOAgeMean': 'line_orientation_age_mean',
    'LOAgeSD': 'line_orientation_age_sd',
    'ZLAgeLO': 'z_score_age_line_orientation',
    'JoLO': 'judgment_of_line_orientation',
    
    # Processing speed and executive function
    'procSpeedDate': 'processing_speed_date',
    'procspeedvisit': 'processing_speed_visit',
    'psgap': 'processing_speed_gap',
    'pstotalgap': 'processing_speed_total_gap',
    'nb1_score': 'n_back1_score',
    'nb2_score': 'n_back2_score',
    'flanker_score': 'flanker_score',
    'vf1_corr': 'verbal_fluency1_correct',
    'cf1_corr': 'category_fluency1_correct',
    'shift_score': 'set_shifting_score',
    'ef_con_cnt': 'executive_function_congruent_count',
    'ef_con_med': 'executive_function_congruent_median',
    'ef_inc_cnt': 'executive_function_incongruent_count',
    'ef_inc_med': 'executive_function_incongruent_median',
    'ef_inc_r_cnt': 'executive_function_incongruent_ratio_count',
    'ef_inc_r_med': 'executive_function_incongruent_ratio_median',
    'DotCount_Total_tbct': 'dot_count_total_tbct',
    'Flanker_Congr_Median_tbct': 'flanker_congruent_median_tbct',
    'Flanker_Incongr_Median_tbct': 'flanker_incongruent_median_tbct',
    'Flanker_Score_tbct': 'flanker_score_tbct',
    'SetShift_Shift_Score_tbct': 'set_shift_score_tbct',
    'flankerinc2': 'flanker_incongruent2',
    'flankerinc2_tbct': 'flanker_incongruent2_tbct',
    'flkincacc': 'flanker_incongruent_accuracy',
    'flkincacc_tbct': 'flanker_incongruent_accuracy_tbct',
    'flkincaccscore': 'flanker_incongruent_accuracy_score',
    'flkincaccscore_tbct': 'flanker_incongruent_accuracy_score_tbct',
    'flkinclog': 'flanker_incongruent_log',
    'flkinclog_tbct': 'flanker_incongruent_log_tbct',
    'flkincrtscore': 'flanker_incongruent_rt_score',
    'flkincrtscore_tbct': 'flanker_incongruent_rt_score_tbct',
    'flkincstem': 'flanker_incongruent_stem',
    'flkincstem_tbct': 'flanker_incongruent_stem_tbct',
    'shiftacc': 'shift_accuracy',
    'shiftaccscore': 'shift_accuracy_score',
    'shiftrtscore': 'shift_rt_score',
    'shiftscore': 'shift_score',
    'shftlog': 'shift_log',
    'shftstem': 'shift_stem',
    
    # N-back task
    'NB1C': 'n_back1_correct',
    'NB1SMC': 'n_back1_semantic_correct',
    'NB1S1C': 'n_back1_session1_correct',
    'NB1S2C': 'n_back1_session2_correct',
    'NB1S3C': 'n_back1_session3_correct',
    'NB1S4C': 'n_back1_session4_correct',
    'NB2C': 'n_back2_correct',
    'NB2SMC': 'n_back2_semantic_correct',
    'NB2S1C': 'n_back2_session1_correct',
    'NB2S2C': 'n_back2_session2_correct',
    'NB2S3C': 'n_back2_session3_correct',
    'NB2S4C': 'n_back2_session4_correct',
    'nb1Hits': 'n_back1_hits',
    'nb1TotalNo': 'n_back1_total_no',
    'nb1FalseAlarms': 'n_back1_false_alarms',
    'nb1ZFA': 'n_back1_z_score_false_alarms',
    'nb1ZHIT': 'n_back1_z_score_hits',
    'nb1dprime': 'n_back1_d_prime',
    'nb2hits': 'n_back2_hits',
    'nb2TotalNo': 'n_back2_total_no',
    'nb2FalseAlarms': 'n_back2_false_alarms',
    'nb2ZFA': 'n_back2_z_score_false_alarms',
    'nb2ZHIT': 'n_back2_z_score_hits',
    'nb2dprime': 'n_back2_d_prime',
    'nb2bias': 'n_back2_bias',
    
    # Pattern separation task
    'PSepTotTrial': 'pattern_separation_total_trials',
    'PSepTotCorr': 'pattern_separation_total_correct',
    'PSepSet': 'pattern_separation_set',
    'PSepPerCorrect': 'pattern_separation_percent_correct',
    'PSepOldTarg': 'pattern_separation_old_target',
    'PSepSimTarg': 'pattern_separation_similar_target',
    'PSepNewTarg': 'pattern_separation_new_target',
    'PSepOldLure': 'pattern_separation_old_lure',
    'PSepSimLure': 'pattern_separation_similar_lure',
    'PSepNewLure': 'pattern_separation_new_lure',
    'PSepOldFoil': 'pattern_separation_old_foil',
    'PSepSimFoil': 'pattern_separation_similar_foil',
    'PSepNewFoil': 'pattern_separation_new_foil',
    'PSepBias': 'pattern_separation_bias',
    
    # Naming and language tests
    'DCorr': 'design_correct',
    'dcorrz': 'design_correct_z_score',
    'ANCorr': 'animals_naming_correct',
    'BNTCorr': 'boston_naming_test_correct',
    'ZAgeAnimalsC': 'z_score_age_animals_correct',
    'AnimalsCAgeMean': 'animals_correct_age_mean',
    'AnimalsCAgeSD': 'animals_correct_age_sd',
    'StrpCNCor': 'stroop_congruent_correct',
    'StrpCor': 'stroop_incongruent_correct',
    'StrpCorz': 'stroop_incongruent_correct_z_score',
    
    # Visual-spatial processing
    'NumbLoc': 'number_location_correct',
    'ShpC..shape_corr': 'shape_correct',
    'ShpM..shape_median': 'shape_median',
    'ColC..color_corr': 'color_correct',
    'ColM..color_median': 'color_median',
    'AllShftCshift_corr': 'all_shift_correct',
    'AllShftEshift_errors': 'all_shift_errors',
    'AllShftMshift_median': 'all_shift_median',
    'ShftC..shifted_corr': 'shift_correct',
    'ShftM..shifted_median': 'shift_median',
    'NoShftC..nonshifted_corr': 'non_shift_correct',
    'NoShftM..nonshifted_median': 'non_shift_median',
    
    # Visual attention assessments
    'dot_acc': 'dot_accuracy',
    'dot_cnt': 'dot_count',
    'dot_med': 'dot_median',
    'dot_total_comp': 'dot_total_composite',
    'dotz': 'dot_z_score',
    'anim_yes_cnt': 'animal_yes_count',
    'anim_yes_acc': 'animal_yes_accuracy',
    'anim_yes_med': 'animal_yes_median',
    'anim_no_acc': 'animal_no_accuracy',
    'anim_no_med': 'animal_no_median',
    'animyesz': 'animal_yes_z_score',
    'animnoz': 'animal_no_z_score',
    'animz': 'animal_z_score',
    
    # Fisherman memory test
    'fisherman_tot1': 'fisherman_total_1',
    'fisherman_tot2': 'fisherman_total_2',
    'fisherman_tot3': 'fisherman_total_3',
    'fisherman_tot4': 'fisherman_total_4',
    'fisherman_tot5': 'fisherman_total_5',
    'fisherman_tot30min': 'fisherman_total_30min',
    'fisherman_totweek': 'fisherman_total_week',
    
    # Line discrimination tests
    'lines_10_cnt': 'lines_10_count',
    'lines_10_acc': 'lines_10_accuracy',
    'lines_10_med': 'lines_10_median',
    'lines_20_cnt': 'lines_20_count',
    'lines_20_acc': 'lines_20_accuracy',
    'lines_20_med': 'lines_20_median',
    'line10z': 'line_10_z_score',
    'line20z': 'line_20_z_score',
    'linez': 'line_z_score',
    
    # Matching tasks
    'match_cnt': 'match_count',
    'match_acc': 'match_accuracy',
    'match_med': 'match_median',
    'match1z': 'match1_z_score',
    'match2_L1_cnt': 'match2_level1_count',
    'match2_L1_acc': 'match2_level1_accuracy',
    'match2_L1_med': 'match2_level1_median',
    'match2_L2_cnt': 'match2_level2_count',
    'match2_L2_acc': 'match2_level2_accuracy',
    'match2_L2_med': 'match2_level2_median',
    'match2_L3_cnt': 'match2_level3_count',
    'match2_L3_acc': 'match2_level3_accuracy',
    'match2_L3_med': 'match2_level3_median',
    'match21z': 'match2_level1_z_score',
    'match22z': 'match2_level2_z_score',
    'match23z': 'match2_level3_z_score',
    'match2z': 'match2_z_score',
    
    # Rhyme tests
    'rhyme_yes_cnt': 'rhyme_yes_count',
    'rhyme_yes_acc': 'rhyme_yes_accuracy',
    'rhyme_yes_med': 'rhyme_yes_median',
    'rhyme_no_cnt': 'rhyme_no_count',
    'rhyme_no_acc': 'rhyme_no_accuracy',
    'rhyme_no_med': 'rhyme_no_median',
    'rhymeyesz': 'rhyme_yes_z_score',
    'rhymenoz': 'rhyme_no_z_score',
    'rhymez': 'rhyme_z_score',
    
    # Search tests
    'search_16N_cnt': 'search_16_no_count',
    'search_16N_acc': 'search_16_no_accuracy',
    'search_16N_med': 'search_16_no_median',
    'search_16Y_cnt': 'search_16_yes_count',
    'search_16Y_acc': 'search_16_yes_accuracy',
    'search_16Y_med': 'search_16_yes_median',
    'search_24N_cnt': 'search_24_no_count',
    'search_24N_acc': 'search_24_no_accuracy',
    'search_24N_med': 'search_24_no_median',
    'search_24Y_cnt': 'search_24_yes_count',
    'search_24Y_acc': 'search_24_yes_accuracy',
    'search_24Y_med': 'search_24_yes_median',
    'search16nz': 'search_16_no_z_score',
    'search16yz': 'search_16_yes_z_score',
    'search24nz': 'search_24_no_z_score',
    'search24yz': 'search_24_yes_z_score',
    'searchz': 'search_z_score',
    
    # Word recognition tests
    'word_yes_cnt': 'word_yes_count',
    'word_yes_acc': 'word_yes_accuracy',
    'word_yes_med': 'word_yes_median',
    'word_yes_std': 'word_yes_std',
    'word_no_cnt': 'word_no_count',
    'word_no_acc': 'word_no_accuracy',
    'word_no_med': 'word_no_median',
    'wordyesz': 'word_yes_z_score',
    'wordnoz': 'word_no_z_score',
    'wordz': 'word_z_score',
    
    # Other cognitive measures
    'T1Corr': 'test1_correct',
    'T2Corr': 'test2_correct',
    'T3Corr': 'test3_correct',
    'T4Corr': 'test4_correct',
    'TrCoTot': 'trail_correct_total',
    'Corr30': 'correct_30',
    'Corr10': 'correct_10',
    'CorrLong': 'correct_long',
    'nl_l1l2_cnt': 'nl_level1_level2_count',
    'nl_l1l2_med': 'nl_level1_level2_median',
    'nl_l3_cnt': 'nl_level3_count',
    'nl_l3_med': 'nl_level3_median',
    'rlm_score': 'reinforcement_learning_model_score',
    'RNTiteration': 'random_number_test_iteration',
    'RNTCorrect': 'random_number_test_correct',
    'RNTSelfCorrected': 'random_number_test_self_corrected',
    'RNTIncorrect': 'random_number_test_incorrect',
    'RNTSkipped': 'random_number_test_skipped',
    'RNTObjectsSeen': 'random_number_test_objects_seen',
    
    # Psychosocial measures
    'GDSTot': 'geriatric_depression_scale_total',
    'PSSDate': 'perceived_stress_scale_date',
    'PSSTotal': 'perceived_stress_scale_total',
    'pssUpset': 'perceived_stress_scale_upset',
    'pssControl': 'perceived_stress_scale_control',
    'pssNervous': 'perceived_stress_scale_nervous',
    'pssCope': 'perceived_stress_scale_cope',
    'pssAngered': 'perceived_stress_scale_angered',
    'pssDifficulties': 'perceived_stress_scale_difficulties',
    'pssConfidentRev': 'perceived_stress_scale_confident_reversed',
    'pssGoingYourWayRev': 'perceived_stress_scale_going_your_way_reversed',
    'pssIrrRev': 'perceived_stress_scale_irritations_reversed',
    'pssOnTopRev': 'perceived_stress_scale_on_top_reversed',
    
    # Grit scale
    'GritQDate': 'grit_scale_date',
    'grit_distract': 'grit_gets_distracted',
    'grit_setbacks': 'grit_setbacks_dont_discourage',
    'grit_lostInt': 'grit_loses_interest',
    'grit_hardWork': 'grit_hard_worker',
    'grit_alterGoals': 'grit_alters_goals',
    'grit_troubleFocus': 'grit_trouble_focusing',
    'grit_finishAll': 'grit_finishes_everything',
    'grit_diligent': 'grit_diligent',
    'grit_gritScore': 'grit_total_score',
    'grit_consistInt': 'grit_consistency_of_interest',
    'grit_persevEff': 'grit_perseverance_of_effort',
    
    # Anxiety measures
    'Gad7QDate': 'generalized_anxiety_disorder_7_date',
    'GAD7score': 'generalized_anxiety_disorder_7_score',
    'nervous_g7': 'generalized_anxiety_disorder_7_nervous',
    'worry_g7': 'generalized_anxiety_disorder_7_worry',
    'worrymult_g7': 'generalized_anxiety_disorder_7_worry_multiple',
    'relax_g7': 'generalized_anxiety_disorder_7_relax',
    'restless_g7': 'generalized_anxiety_disorder_7_restless',
    'annoyed_g7': 'generalized_anxiety_disorder_7_annoyed',
    'afraid_g7': 'generalized_anxiety_disorder_7_afraid',
    
    # Everyday cognition questionnaire
    'eCogDate': 'everyday_cognition_questionnaire_date',
    'ecScore': 'everyday_cognition_total_score',
    'ecMemScore': 'everyday_cognition_memory_score',
    'ecLangScore': 'everyday_cognition_language_score',
    'ecVisScore': 'everyday_cognition_visuospatial_score',
    'ecPlanScore': 'everyday_cognition_planning_score',
    'ecOrgScore': 'everyday_cognition_organization_score',
    'ecAttnScore': 'everyday_cognition_attention_score',
    'ecOtherScore': 'everyday_cognition_other_score',
    'ecConcern': 'everyday_cognition_concern_level',
    
    # Behavioral health survey
    'BHS': 'behavioral_health_survey',
    'BHSDCDate': 'behavioral_health_survey_date',
    'BHS_SUM_BHS': 'behavioral_health_survey_total_score',
    'BHS_BIN_BHS': 'behavioral_health_survey_binary',
    'BHS_Delirium': 'behavioral_health_survey_delirium_score',
    'ECOG12_average': 'everyday_cognition_12_average',
    'ECOG12_BIN': 'everyday_cognition_12_binary',
    'WHATISYOURRELATIONSHIPTOTHEPATIENTi.e.Youarethepatients...Select_BHS': 'bhs_relationship_to_patient',
    'OtherText_BHS': 'bhs_other_text',
    'Havetherebeenanychangesinthepatientsmemoryorthinkingskills_BHS': 'bhs_memory_thinking_changes',
    'Doesthepatienthavedifficultydoingsomethingthattheyusedtodoeasily_BHS': 'bhs_difficulty_doing_previous_tasks',
    'Triporfallmoreoften_BHS': 'bhs_trip_fall_more_often',
    'Seemunembarrasedafterdoingsomethingothersthinkisrude_BHS': 'bhs_seem_unembarrassed_rude',
    'Seemtoseeorhearthingsthatarenotthere_BHS': 'bhs_hallucinations',
    'Speakslowerbecauseitshardforthemtogetwordsout_BHS': 'bhs_speak_slower',
    'Havetroublemovingtheireyesorawideeyedstare_BHS': 'bhs_eye_movement_trouble',
    'Seemstrangelyunconcernedduringamajorlifeevente.g.jobchangeorilln_BHS': 'bhs_unconcerned_major_event',
    'Failtounderstandwordstheyusedtoknowe.g.SpatulaIdontknowwhatthati_BHS': 'bhs_fail_understand_words',
    'GetconfusedbythelanguagewhilereadingorwatchingTV_BHS': 'bhs_confused_language',
    'Actoutdreamswhileasleepforexamplepunchingflailingarmsintheairmak_BHS': 'bhs_act_out_dreams',
    'Rememberingwhereshehasplacedobjects_BHS': 'bhs_remember_object_placement',
    'Rememberingthecurrentdateordayoftheweek_BHS': 'bhs_remember_date',
    'Communicatingthoughtsinaconversation_BHS': 'bhs_communicate_thoughts',
    'Understandingspokendirectionsorinstructions_BHS': 'bhs_understand_directions',
    'Readingamapandhelpingwithdirectionswhensomeoneelseisdriving_BHS': 'bhs_read_map',
    'Findinghisherwayaroundahouseorbuildingthatshehasvisitedmanytimes_BHS': 'bhs_finding_way',
    'Anticipatingweatherchangesandplanningaccordingly_BHS': 'bhs_anticipate_weather',
    'Thinkingahead_BHS': 'bhs_thinking_ahead',
    'Keepinglivingandworkspaceorganized_BHS': 'bhs_keeping_organized',
    'Balancingthecheckbookorbankaccountwithouterror_BHS': 'bhs_balancing_checkbook',
    'Doingtwothingsatonce_BHS': 'bhs_multitasking',
    'Cookingorworkingandtalkingatthesametime_BHS': 'bhs_cooking_working_talking',
    
    # Mindfulness measure
    'maasQDate': 'mindful_attention_awareness_scale_date',
    'maasQ_notAwareEmotion': 'maas_not_aware_emotion',
    'maasQ_breakAndSpill': 'maas_break_and_spill',
    'maasQ_hardStayFocus': 'maas_hard_stay_focus',
    'maasQ_walkWithoutAttn': 'maas_walk_without_attention',
    'maasQ_notNoticeDiscomf': 'maas_not_notice_discomfort',
    'maasQ_forgetName': 'maas_forget_name',
    'maasQ_runOnAuto': 'maas_run_on_auto',
    'maasQ_rushThroughActivities': 'maas_rush_through_activities',
    'maasQ_focusGoalNotPresent': 'maas_focus_goal_not_present',
    'maasQ_tasksOnAuto': 'maas_tasks_on_auto',
    'maasQ_hearNotListen': 'maas_hear_not_listen',
    'maasQ_driveOnAuto': 'maas_drive_on_auto',
    'maasQ_focusFuturePast': 'maas_focus_future_past',
    'maasQ_notPayAttn': 'maas_not_pay_attention',
    'maasQ_snackWithoutAttn': 'maas_snack_without_attention',
    'maas_mindfulnessScore': 'maas_mindfulness_score',
    
    # Diet questionnaire
    'DietQDate': 'diet_questionnaire_date',
    'DietQ_dayDiff': 'diet_questionnaire_day_difference',
    'dietQ_onDiet': 'diet_on_diet',
    'dietQ_timeOnDiet': 'diet_time_on_diet',
    'dietQ_lowCarb': 'diet_low_carb',
    'dietQ_glutenFree': 'diet_gluten_free',
    'dietQ_dairy': 'diet_dairy_consumption',
    'dietQ_organic': 'diet_organic_consumption',
    'dietQ_timeOrganic': 'diet_time_organic',
    'dietQ_homeCook': 'diet_home_cooking',
    'dietQ_countCalories': 'diet_count_calories',
    'dietQ_caloriesPerDay': 'diet_calories_per_day',
    'dietQ_dailyFast': 'diet_daily_fast',
    'dietQ_eatAfter8pm': 'diet_eat_after_8pm',
    'dietQ_extendedFast': 'diet_extended_fast',
    'dietQ_alcoholPerWk': 'diet_alcohol_per_week',
    'dietQ_bingeDrink': 'diet_binge_drink',
    'dietQ_teenBingeDrink': 'diet_teen_binge_drink',
    'dietQ_leafyGreens': 'diet_leafy_greens',
    'dietQ_vegetables': 'diet_vegetables',
    'dietQ_berries': 'diet_berries',
    'dietQ_nuts': 'diet_nuts',
    'dietQ_oliveOil': 'diet_olive_oil',
    'dietQ_butter': 'diet_butter',
    'dietQ_cheese': 'diet_cheese',
    'dietQ_wholeGrains': 'diet_whole_grains',
    'dietQ_fish': 'diet_fish',
    'dietQ_beans': 'diet_beans',
    'dietQ_poultry': 'diet_poultry',
    'dietQ_redMeat': 'diet_red_meat',
    'dietQ_fastFood': 'diet_fast_food',
    'dietQ_sweets': 'diet_sweets',
    'dietQ_redWine': 'diet_red_wine',
    'dietQ_dietRepresents': 'diet_represents',
    'dietQ_dietDuration': 'diet_duration',
    'dietQ_childDiet': 'diet_childhood_diet',
    'dietQ_20s30sDiet': 'diet_20s_30s_diet',
    'dietQ_vitamins': 'diet_vitamins',
    'diet_mindScore': 'diet_mind_score',
    
    # Physical activity and vascular risk
    'PaseDate': 'physical_activity_scale_elderly_date',
    'PaseTotal': 'physical_activity_scale_elderly_total',
    'gait_Leisure_Avg': 'gait_leisure_average',
    'gait_Speed_Avg': 'gait_speed_average',
    'fr_bp_un': 'framingham_blood_pressure_untreated',
    'fr_bp_tr': 'framingham_blood_pressure_treated',
    'fr_diabetes': 'framingham_diabetes',
    'fr_smoke': 'framingham_smoking',
    'fr_cardio': 'framingham_cardiovascular_disease',
    'fr_fibrill': 'framingham_atrial_fibrillation',
    'fr_hyper': 'framingham_hypertension',
    'fr_points': 'framingham_points',
    
    # Sleep measures
    'SLEEP1': 'sleep_quality',
    'SleepQDate': 'sleep_quality_questionnaire_date',
    'ISItotal': 'insomnia_severity_index_total',
    'ISIdx': 'insomnia_severity_index_diagnosis',
    'ESStotal': 'epworth_sleepiness_scale_total',
    'MEQmorningness': 'morningness_eveningness_questionnaire_morningness',
    'MEQscore': 'morningness_eveningness_questionnaire_score',
    'Berlin_apneaRisk': 'berlin_questionnaire_apnea_risk',
    'PSQIDate': 'pittsburgh_sleep_quality_index_date',
    'psqi_PSQItot': 'pittsburgh_sleep_quality_index_total',
    'psqi_totBinary': 'pittsburgh_sleep_quality_index_binary',
    'psqi_Durat': 'psqi_duration',
    'psqi_Disturb': 'psqi_disturbance',
    'psqi_Laten': 'psqi_latency',
    'psqi_daydys': 'psqi_day_dysfunction',
    'psqi_hse': 'psqi_habitual_sleep_efficiency',
    'psqi_slpqual': 'psqi_sleep_quality',
    'psqi_meds': 'psqi_medications',
    
    # Zeo sleep measures
    'ZeoDate': 'zeo_date',
    'Zeo_dayDiff': 'zeo_day_difference',
    'zeo_TotGYONightsMinusFirstNight': 'zeo_total_good_yours_only_nights_minus_first',
    'zeo_AvgRSPer': 'zeo_average_rem_sleep_percent',
    'zeo_SDRSPer': 'zeo_standard_deviation_rem_sleep_percent',
    'zeo_AvgDSPer': 'zeo_average_deep_sleep_percent',
    'zeo_SDDSPer': 'zeo_standard_deviation_deep_sleep_percent',
    'zeo_AvgLSPer': 'zeo_average_light_sleep_percent',
    'zeo_SDLSPer': 'zeo_standard_deviation_light_sleep_percent',
    'zeo_AvgWASOPer': 'zeo_average_wake_after_sleep_onset_percent',
    'zeo_SDWASOPer': 'zeo_standard_deviation_wake_after_sleep_onset_percent',
    'zeo_AvgRSMins': 'zeo_average_rem_sleep_minutes',
    'zeo_SDRSMins': 'zeo_standard_deviation_rem_sleep_minutes',
    'zeo_AvgDSMins': 'zeo_average_deep_sleep_minutes',
    'zeo_SDDSMins': 'zeo_standard_deviation_deep_sleep_minutes',
    'zeo_AvgLSMins': 'zeo_average_light_sleep_minutes',
    'zeo_SDLSMins': 'zeo_standard_deviation_light_sleep_minutes',
    'zeo_AvgWasoMin': 'zeo_average_wake_after_sleep_onset_minutes',
    'zeo_SDWasoMin': 'zeo_standard_deviation_wake_after_sleep_onset_minutes',
    'zeo_AvgWkCt': 'zeo_average_wake_count',
    'zeo_SDWkCt': 'zeo_standard_deviation_wake_count',
    'zeo_AvgSlpOnset': 'zeo_average_sleep_onset',
    'zeo_SDSlpOnset': 'zeo_standard_deviation_sleep_onset',
    'zeo_AvgSE': 'zeo_average_sleep_efficiency',
    'zeo_SDSE': 'zeo_standard_deviation_sleep_efficiency',
    'zeo_TSTAvg': 'zeo_total_sleep_time_average',
    'zeo_TSTSD': 'zeo_total_sleep_time_standard_deviation',
    
    # Fitbit data
    'Fitbit_LastActivityDay': 'fitbit_last_activity_day',
    'Fitbit_DayDiff': 'fitbit_days_difference',
    'Fitbit_days.monitored': 'fitbit_days_monitored',
    'Fitbit_avg_daily_steps': 'fitbit_average_daily_steps',
    'Fitbit_avg_daily_distance': 'fitbit_average_daily_distance',
    'Fitbit_avg_daily.calories.burned': 'fitbit_average_daily_calories_burned',
    
    # Special variable types and other measures
    'adk': 'adenylate_kinase',
    'Adamts1': 'adamts1_protein',
    'BVALS_UCD': 'bvals_ucd',
    'MELT': 'melt_temperature',
    'MELT 2': 'melt_temperature_alternative',
    'MELT 3': 'melt_temperature_third',
    'Label': 'label',
    'Obi1': 'obi1',
    'Ovos': 'ovos',
    'cysH': 'cysteine_synthase_h',
    'env': 'envelope_protein',
    'GFP': 'green_fluorescent_protein',
    'GFP 2': 'green_fluorescent_protein_alternative',
    'GFP 3': 'green_fluorescent_protein_third',
    'magainins': 'magainins_peptide',
    'magainins 2': 'magainins_peptide_alternative',
    'magainins 3': 'magainins_peptide_third',
    'mdh': 'malate_dehydrogenase',
    'mdh 2': 'malate_dehydrogenase_alternative',
    'mdh 3': 'malate_dehydrogenase_third',
    'nodH': 'nodulation_h_protein',
    'rev': 'reverse_transcriptase',
    'VOLprocessed_UCD': 'volume_processed_ucd',
    'SizeVOL_UCD': 'size_volume_ucd',
    'SizeBVAL_UCD': 'size_bval_ucd',
    'NbBVAL_UCD': 'number_bval_ucd',
    'Elab ID': 'elab_id',
    'EducGroup': 'education_group',
    'Timeminutes': 'time_minutes',
    'casBooksYr': 'cognitive_activities_books_per_year',
    'casMagsYr': 'cognitive_activities_magazines_per_year',
    'casPaperYr': 'cognitive_activities_papers_per_year',
    'casGamesYr': 'cognitive_activities_games_per_year',
    'casWriteYr': 'cognitive_activities_writing_per_year',
    'casTotPts': 'cognitive_activities_total_points',
    'casScore': 'cognitive_activities_score',
    'lcaBksYr': 'lifetime_cognitive_activities_books_per_year',
    'lcaTotal': 'lifetime_cognitive_activities_total'
}


# GNPC DATA LOADING FUNCTIONS

# Legacy GNPC datasets (old format in Expr/Meta Spreadsheet directories)
GNPC_DATASETS_LEGACY = {
    'csf_first_encounter': 'CSF_Somalogic7k_GNPC_FirstEncounter',
    'csf_longitudinal': 'CSF_Somalogic7k_GNPC_Longitudinal',
    'plasma_first_encounter': 'CSF_Somalogic7k_GNPC_Plasma_FirstEncounter',
    'plasma_longitudinal': 'CSF_Somalogic7k_GNPC_Plasma_Longitudinal',
    'matched_csf': 'CSF_Somalogic7k_GNPC_Matched_CSF',
    'matched_plasma': 'CSF_Somalogic7k_GNPC_Matched_Plasma',
    'csf_plasma_ratio': 'CSF_Somalogic7k_GNPC_CSF_Plasma_Ratio',
}

# New GNPC cohort structure (symlinked from GNPC_Data_Processing)
# Format: Data/GNPC/cohorts_{control_type}/{cohort}/{subgroup}/
GNPC_COHORTS = {
    'first_encounter_csf': 'first_encounter_csf',
    'first_encounter_plasma': 'first_encounter_plasma',
    'longitudinal_csf': 'longitudinal_csf',
    'longitudinal_plasma': 'longitudinal_plasma',
    'csf_plasma_ratio': 'csf_plasma_ratio',
}

GNPC_SUBGROUPS = ['all', 'control', 'ad', 'mci', 'pd', 'ftd']

# Keep backward compatibility
GNPC_DATASETS = GNPC_DATASETS_LEGACY


def load_gnpc_data(dataset_name, data_dir=None, load_merged=False):
    """
    Load GNPC (Global Neurodegeneration Proteomics Consortium) data.
    """
    import os
    
    if dataset_name not in GNPC_DATASETS:
        available = ', '.join(GNPC_DATASETS.keys())
        raise ValueError(f"Unknown dataset: {dataset_name}. Available: {available}")
    
    base_name = GNPC_DATASETS[dataset_name]
    
    # Set default data directory
    if data_dir is None:
        # Assume we're in the thromboinflammation project
        script_dir = os.path.dirname(os.path.abspath(__file__))
        data_dir = os.path.dirname(script_dir)  # Go up to Data/
    
    expr_dir = os.path.join(data_dir, 'Expr', 'Spreadsheet')
    meta_dir = os.path.join(data_dir, 'Meta', 'Spreadsheet')
    
    if load_merged:
        merged_path = os.path.join(expr_dir, f"{base_name}_merged.csv")
        if not os.path.exists(merged_path):
            raise FileNotFoundError(f"Merged file not found: {merged_path}")
        return pd.read_csv(merged_path)
    else:
        expr_path = os.path.join(expr_dir, f"{base_name}_expr.csv")
        meta_path = os.path.join(meta_dir, f"{base_name}_meta.csv")
        
        if not os.path.exists(expr_path):
            raise FileNotFoundError(f"Expression file not found: {expr_path}")
        if not os.path.exists(meta_path):
            raise FileNotFoundError(f"Metadata file not found: {meta_path}")
        
        expr_df = pd.read_csv(expr_path)
        meta_df = pd.read_csv(meta_path)
        
        return expr_df, meta_df


def load_gnpc_cohort(cohort, subgroup='all', control_type='strict', data_dir=None, load_merged=False):
    """
    Load GNPC cohort data from the new structure (symlinked from GNPC_Data_Processing).
    
    This function loads data from the thromboinflammation cohort structure which includes
    precomputed metrics like diagnosis, total_protein, and expression PCs.
    """
    import os
    
    if cohort not in GNPC_COHORTS:
        available = ', '.join(GNPC_COHORTS.keys())
        raise ValueError(f"Unknown cohort: {cohort}. Available: {available}")
    
    if subgroup not in GNPC_SUBGROUPS:
        available = ', '.join(GNPC_SUBGROUPS)
        raise ValueError(f"Unknown subgroup: {subgroup}. Available: {available}")
    
    if control_type not in ['strict', 'loose']:
        raise ValueError(f"control_type must be 'strict' or 'loose', got: {control_type}")
    
    # Set default data directory
    if data_dir is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        data_dir = os.path.dirname(script_dir)  # Go up to Data/
    
    # Build path to cohort data
    cohort_base = f"cohorts_{control_type}"
    cohort_dir = os.path.join(data_dir, 'GNPC', cohort_base, cohort, subgroup)
    
    if not os.path.exists(cohort_dir):
        raise FileNotFoundError(f"Cohort directory not found: {cohort_dir}")
    
    # File naming convention: {cohort}_{subgroup}_expr.csv, {cohort}_{subgroup}_meta.csv
    base_name = f"{cohort}_{subgroup}"
    
    if load_merged:
        merged_path = os.path.join(cohort_dir, f"{base_name}_merged.csv")
        if not os.path.exists(merged_path):
            raise FileNotFoundError(f"Merged file not found: {merged_path}")
        return pd.read_csv(merged_path)
    else:
        expr_path = os.path.join(cohort_dir, f"{base_name}_expr.csv")
        meta_path = os.path.join(cohort_dir, f"{base_name}_meta.csv")
        
        if not os.path.exists(expr_path):
            raise FileNotFoundError(f"Expression file not found: {expr_path}")
        if not os.path.exists(meta_path):
            raise FileNotFoundError(f"Metadata file not found: {meta_path}")
        
        expr_df = pd.read_csv(expr_path)
        meta_df = pd.read_csv(meta_path)
        
        return expr_df, meta_df


def load_all_gnpc_cohorts(control_type='strict', data_dir=None):
    """
    Load all available GNPC cohorts for a given control type.
    """
    cohorts = {}
    for cohort_name in GNPC_COHORTS.keys():
        cohorts[cohort_name] = {}
        for subgroup in GNPC_SUBGROUPS:
            try:
                cohorts[cohort_name][subgroup] = load_gnpc_cohort(
                    cohort_name, subgroup=subgroup, control_type=control_type, data_dir=data_dir
                )
            except FileNotFoundError:
                pass  # Subgroup may not exist for all cohorts
    return cohorts


def list_gnpc_cohorts(control_type='strict', data_dir=None):
    """
    List available GNPC cohorts and their subgroups.
    """
    import os
    
    if data_dir is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
        data_dir = os.path.dirname(script_dir)
    
    available = {}
    cohort_base = f"cohorts_{control_type}"
    gnpc_dir = os.path.join(data_dir, 'GNPC', cohort_base)
    
    if not os.path.exists(gnpc_dir):
        return available
    
    for cohort_name in GNPC_COHORTS.keys():
        cohort_dir = os.path.join(gnpc_dir, cohort_name)
        if os.path.exists(cohort_dir):
            subgroups = []
            for subgroup in GNPC_SUBGROUPS:
                subgroup_dir = os.path.join(cohort_dir, subgroup)
                if os.path.exists(subgroup_dir):
                    # Check if files exist
                    meta_file = os.path.join(subgroup_dir, f"{cohort_name}_{subgroup}_meta.csv")
                    if os.path.exists(meta_file):
                        subgroups.append(subgroup)
            if subgroups:
                available[cohort_name] = subgroups
    
    return available


def load_all_gnpc_datasets(data_dir=None):
    """
    Load all available GNPC datasets (legacy function for backward compatibility).
    """
    datasets = {}
    for name in GNPC_DATASETS.keys():
        try:
            datasets[name] = load_gnpc_data(name, data_dir=data_dir)
        except FileNotFoundError as e:
            print(f"Warning: Could not load {name}: {e}")
    return datasets


def get_gnpc_protein_ids(expr_df):
    """
    Extract protein IDs from a GNPC expression dataframe.
    """
    return [col for col in expr_df.columns if col != 'sample_id']


def gnpc_to_seqid(protein_id):
    """
    Convert GNPC protein ID format to SeqId format.
    """
    return 'seq.' + protein_id.replace('-', '.')


def seqid_to_gnpc(seq_id):
    """
    Convert SeqId format to GNPC protein ID format.
    """
    return seq_id.replace('seq.', '').replace('.', '-')