# Building the input tables

`run_prepare.m` builds every table of `data/` from two kinds of sources:
- the ADNI and NACC files: diagnosis and demographics, cognitive composites, amyloid PET and WMH;
- the outputs of the disease progression models (DPM): transition ages and NACC longitudinal tables.

No tau PET is used, in either cohort.

1. Download the source files into a folder outside the repository, for example `../data_raw/`.
2. Edit `prepare_config.m`: set the folder, the file names and the NACC route.
3. Run `run_prepare` from the root of the repository.
4. Check the sample sizes printed by `check_prepared_data`.

None of the files written here may be uploaded to GitHub (see `.gitignore`).

## ADNI

Each source can be given as the CSV file downloaded from LONI or as the `.mat`/`.xlsx` copy used by the original scripts. The reader is chosen by the file extension. A wildcard (`ADNIMERGE*.csv`) picks the most recent download.

| Source | LONI (Study Data) | Columns used |
|---|---|---|
| `P.ADNI.merge` | ADNIMERGE | `RID`, `M`, `EXAMDATE`, `DX`, `DX_bl`, `AGE`, `PTGENDER`, `APOE4`, `PTEDUCAT`, `CDRSB_bl` |
| `P.ADNI.uw` | Neuropsychological → UW neuropsych summary scores (`UWNPSYCHSUM_*.csv`) | `RID`, `VISCODE`, `ADNI_MEM`, `ADNI_EF`, `ADNI_EF2`, `ADNI_LAN`, `ADNI_VS` |
| `P.ADNI.petBaseline`, `petKinematics`, `petCentiloids` | Imaging → PET image analysis → UC Berkeley amyloid 6 mm (`UCBERKELEY_AMY_6MM_*.csv`) | `RID`, `VISCODE2`, `AMYLOID_STATUS`, `CENTILOIDS` |
| `P.ADNI.wmh` | Imaging → MR image analysis → UC Davis white matter hyperintensity volumes (`UCD_WMH_*.csv`) | `RID`, `VISCODE`, `EXAMDATE`, `TOTAL_WMH` |

`adni_prepare.m` reproduces the pipeline of the original scripts (`prepare_ADNI_Amyloid` with `getDataADNIMERGE_v1_3b`). The functions that assign conversion and onset (`convertTime_*`) and resolve duplicated WMH visits are in `adni_aux/`, unchanged.

With LONI files, the visit month of the PET table comes from `VISCODE2`, and repeated (participant, month) rows keep the first scan. The original MATLAB table already had the month. If the counts differ from the paper, try `P.ADNI.petVisitCol = 'VISCODE'` or a QC filter (`P.ADNI.petQC`).

## NACC

**`'author'`** reads the derived tables of the original scripts. These produced the published numbers:
- `NACC_260306.mat`: all visits with the derived columns;
- `NACC_260324.mat`: Centiloids at the synthetic baseline;
- `NACC_260224.mat`: visits used to assign a diagnosis to each PET;
- `Imaging_PET/NACC_ADSP_PHC_Amyloid_Simple_2024.csv`.

**`'raw'`** rebuilds the same columns from the files NACC sends to the investigator:

| Source | Content | Columns (configurable in `P.NACC.raw.cols`) |
|---|---|---|
| `P.NACC.raw.uds` | UDS, one row per visit (about 1000 columns) | `NACCID`, `NACCVNUM`, `NACCAGE`, `VISITYR/MO/DAY`, `BIRTHYR/MO`, `FORMVER`, `NACCUDSD`, `SEX`, `NACCNE4S`, `EDUC`, `CDRSUM`, `AMYLPET` |
| `P.NACC.raw.cognition` | ADSP-PHC harmonized cognition | `NACCID`, `NACCVNUM` (or an age column), `PHC_MEM`, `PHC_EXF`, `PHC_LAN` |
| `P.NACC.raw.pet` | ADSP-PHC amyloid PET | `NACCID`, `PHC_Age_PET`, `PHC_CENTILOIDS` |
| `P.NACC.raw.wmh` | ADSP-PHC MRI (WMH) | `NACCID`, `PHC_Age_MRI`, `PHC_WMHVOL_Harmonized` |

The raw route builds the derived columns as follows:
- **Age.** Decimal age comes from the visit and birth dates.
- **Imaging and cognition.** Each PET, MRI or cognition record without a visit number is assigned to the closest visit of the same participant, if within 0.6 years.
- **Synthetic baselines.** `AMYLPET_bl`, `WMH_bl` and `CENTILOIDS_bl` are the first valid value.
- **Follow-up.** `CensureTime` is the time from the first to the last visit.
- **Conversion** follows `P.NACC.raw.convertRule`:
  - `'transition'` (default): CU converts if the last diagnosis is MCI or dementia, and MCI converts if it is dementia; MCI participants whose last diagnosis is normal are removed, as in ADNI.
  - `'firstLast'`: any change between the first and the last diagnosis.

The script that built `NACC_260306.mat` is not part of this repository. The raw route is therefore a reconstruction, and its sample sizes must be compared with the paper.

## Disease progression models (experiments 3–4)

Experiments 3–4 place each visit on the disease-time axis `t* = age − τ̂`. Here τ̂ is the age at which the DPM (10 Leaspy models) places the clinical event of the participant. `dpm_prepare.m` converts the outputs of the DPM pipeline (folder `P.DPM.dir`, originally `../data/historia_natural`).

| Source (`P.DPM`) | Output | Content |
|---|---|---|
| `age_onset_leaspy578_preAD.mat` | `tau/tau_ADNI_CU2MCI.csv` | ID, `tau_1`…`tau_10` |
| `age_onset_leaspy_MCI2AD_7_8.mat` | `tau/tau_ADNI_MCI2Dem.csv` | ID, `tau_1`…`tau_10` |
| `age_onset_NACC_CU2MCI_2_3_4_13.mat` | `tau/tau_NACC_CU2MCI.csv` | ID, `tau_1`…`tau_10` |
| `age_onset_NACC_MCI2Dem_1_2_3_13.mat` | `tau/tau_NACC_MCI2Dem.csv` | ID, `tau_1`…`tau_10` |
| `nacc_long_NACC_CU2MCI_2_3_4_13.mat` | `NACC_CU2MCI.csv` | NACC kinematic visit table |
| `nacc_long_NACC_MCI2Dem_1_2_3_13.mat` | `NACC_MCI2Dem.csv` | NACC kinematic visit table |

The `tau` names are those read by `load_cohort` of the methodological repository (τ̂). Instead of the `.mat` files, a Leaspy CSV is accepted: wide (ID and one column per model) or long (ID, model, age).

The ADNI kinematic tables (`ADNI_CU2MCI.csv`, `ADNI_MCI2Dem.csv`) are written by `adni_prepare.m` from the ADNI sources, with the groups of the kinematics:
- CU→MCI: CN, SMC and stable MCI;
- MCI→dementia: MCI and AD.

The transition-age files hold one derived value per participant ID. Do not publish them until you have checked that both Data Use Agreements allow it.

`check_prepared_data` prints the participants of each clinical group and how many of them have a transition age.

## Files

| File | Role |
|---|---|
| `run_prepare.m` | entry point |
| `prepare_config.m` | source files and options |
| `adni_prepare.m` | ADNI baseline, density and kinematic tables |
| `nacc_prepare.m` | NACC baseline and density tables (`'author'` or `'raw'`) |
| `dpm_prepare.m` | transition ages of ADNI and NACC (CU→MCI, MCI→dementia) and NACC kinematic tables |
| `check_prepared_data.m` | columns, sample sizes against the paper, transition ages of each participant |
| `read_source.m`, `first_valid_by_subject.m`, `match_by_age.m` | helpers |
| `adni_aux/` | functions of the original ADNI scripts, unchanged |
