# Input data

The ADNI and NACC data are not distributed with this repository: their Data Use Agreements do not allow it. This folder holds the input tables on the machine where the experiments are run. `*.csv` files here are ignored by git.

`prepare/run_prepare.m` builds every table from the ADNI and NACC source files (see `prepare/README.md`). `run_all('demo')` writes synthetic tables with the same layout to `data/demo/`.

Synthetic baseline: the first valid value of each marker for each participant (columns ending in `_bl`).

## Kinematics (experiments 3-4)

These are the visit tables `<COHORT>_<TRANSITION>.csv` of the methodological repository, plus the transition ages `tau/tau_<COHORT>_<TRANSITION>.csv`. See its [`data/README.md`](https://github.com/cplatero/disease-time-trajectories/blob/main/data/README.md).

- **Visit tables:** one row per visit, with columns `ID`, `AGE_visit`, `ClinGroup`, `MEM`, `EF`, `CENTILOIDS`, `WMH`, `A_bl`, `CENTILOIDS_bl`, `WMH_bl` and `onset_age_clin`.
- **Transition ages:** one row per participant, `ID` and `tau_1`…`tau_10`. Each value is the transition age (τ̂, years) estimated by one of the 10 models of the disease progression model. They are not tau PET, which is not used in this work.

`prepare/run_prepare.m` builds them from the outputs of the DPM pipeline (`dpm_prepare.m`) and, for the ADNI visit tables, from the ADNI sources (`adni_prepare.m`).

## ADNI baseline tables (experiments 1, 2, 5, 6, 7)

`ADNI_PET_amyloid.csv`, with one row per visit:
- the baseline groups CU (CN, SMC) and MCI (EMCI, LMCI);
- only visits with a diagnosis;
- MCI participants whose last diagnosis is CN are removed.

`ADNI_PET_amyloid_long.csv` is the same table restricted to participants with follow-up time > 0. `ADNI_WMH.csv` and `ADNI_WMH_long.csv` are copies with the names read by Table 1.

| Column | Meaning |
|---|---|
| `RID`, `M` | participant and visit month |
| `DX_bl`, `DX` | diagnosis at baseline and at the visit (ADNIMERGE) |
| `AGE`, `PTGENDER`, `APOE4`, `PTEDUCAT`, `CDRSB_bl` | ADNIMERGE (age at baseline) |
| `ADNI_MEM`, `ADNI_EF`, `ADNI_EF2`, `ADNI_LAN`, `ADNI_VS` | UW composite scores |
| `AMYLOID_STATUS`, `CENTILOIDS` | UC Berkeley amyloid PET at the visit |
| `AMYLOID_STATUS_bl`, `CENTILOIDS_bl` | synthetic baseline |
| `TOTAL_WMH`, `WMH_bl` | UC Davis WMH volume (ml) at the visit and synthetic baseline |
| `Convert` | 1 if the participant reaches the next stage during follow-up |
| `ConvertTime` | month of the first visit with the new diagnosis (last visit if no conversion) |
| `onset` | months from the transition (from the last visit if no conversion) |
| `stMCI` | baseline block: 0 CN, 1 MCI, 2 AD, −1 SMC |
| `ExportGroup` | 1 CU, 2 MCI |

## NACC baseline table (experiments 1, 2, 5, 6, 7)

`NACC_amyloid_WMH.csv` has one row per visit of every participant, without filters. The analyses select UDS-3 (`FORMVER` 3), age ≥ 60, the baseline diagnosis and follow-up time > 0. The regression uses every participant with Centiloids and WMH.

| Column | Meaning |
|---|---|
| `NACCID`, `NACCVNUM` | participant and visit number |
| `FORMVER`, `NACCAGE`, `NACCUDSD` | UDS form version, age, diagnosis (1 normal, 2 impaired-not-MCI, 3 MCI, 4 dementia) |
| `NACCUDSD_bl` | diagnosis at the first visit |
| `SEX`, `NACCNE4S`, `EDUC`, `CDRSUM` | UDS (`NACCNE4S` 9 = unknown) |
| `PHC_MEM`, `PHC_EXF`, `PHC_LAN` | ADSP-PHC harmonized composites |
| `AMYLPET`, `AMYLPET_bl` | UDS abnormally elevated amyloid on PET (0/1) and synthetic baseline |
| `PHC_CENTILOIDS`, `CENTILOIDS_bl` | ADSP-PHC Centiloids at the visit and at the first PET |
| `PHC_WMHVOL_Harmonized`, `WMH_bl` | ADSP-PHC harmonized WMH volume (ml) and synthetic baseline |
| `CONVERT`, `ConvertTime` | conversion and years from the first visit to the first visit with the new diagnosis |
| `CensureTime` | years from the first to the last visit |

## Distributions (experiment 8)

There is one row per participant: `ID`, `GROUP` (CU, MCI, Dementia) and a value and status pair.

| File | Value, status | Participants |
|---|---|---|
| `ADNI_density_amyloid.csv` | `CENTILOIDS`, `A_STATUS` | CU and MCI of Table 2 (PET); dementia: `DX_bl` AD, ≥ 2 visits |
| `ADNI_density_wmh.csv` | `WMH_ML`, `V_STATUS` (≥ 10 ml) | CU and MCI of Table 2 (WMH); dementia as above |
| `NACC_density_amyloid.csv` | `CENTILOIDS`, `A_STATUS` (> 20 CL) | every participant with an ADSP-PHC Centiloid; first PET, diagnosis at the closest visit (≤ 0.6 years) |
| `NACC_density_wmh.csv` | `WMH_ML`, `V_STATUS` (≥ 10 ml) | CU and MCI of Table 2 (WMH); dementia: baseline diagnosis 4, ≥ 2 visits |
