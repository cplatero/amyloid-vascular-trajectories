# Amyloid pathology and vascular burden along a model-derived disease timeline

MATLAB code of the paper

> C. Platero, for the Alzheimer's Disease Neuroimaging Initiative. *Amyloid pathology and vascular burden along a model-derived disease timeline: accumulation, cognitive expression and conversion risk in ADNI and NACC.* Submitted to *Neurobiology of Aging*.

The paper compares amyloid (A+/A−) and vascular (V+/V−, white matter hyperintensities) subgroups in ADNI and NACC. It uses four complementary analyses:

1. **Trajectories on disease time.** Each visit is placed at `t* = age − τ̂ᵢ`, where `τ̂ᵢ` is the transition age estimated by a disease progression model (DPM). V+ and V− curves are compared within each amyloid stratum. The comparison uses subject-weighted local-linear smoothing (sw-LOESS), a subject-level permutation test and a simulation-calibrated p-value.
2. **Cross-sectional comparisons** at the synthetic baseline, plus linear models with an A × V term.
3. **Survival analysis.** Kaplan–Meier conversion and log-rank tests.
4. **Distributions.** Centiloid and WMH distributions by clinical stage, compared between cohorts.

The trajectory framework is that of the methodological paper. Its code is **not copied** here: it is called from the repository [cplatero/disease-time-trajectories](https://github.com/cplatero/disease-time-trajectories), which must be cloned next to this one.

## Quick start (no data needed)

```bash
git clone https://github.com/cplatero/disease-time-trajectories.git
git clone https://github.com/cplatero/amyloid-vascular-trajectories.git
```

```matlab
cd amyloid-vascular-trajectories
setup
run_all('demo')          % every experiment on synthetic data
```

`run_all('demo')` writes synthetic cohorts to `data/demo/`. They have the layout of the real tables, but their numbers have no clinical meaning. Results go to `results/demo/`.

## Requirements

- MATLAB R2020a or later, with the Statistics and Machine Learning Toolbox (`fitlm`, `ranksum`, `crosstab`, `ksdensity`, `ecdf`, `prctile`).
- The repository [disease-time-trajectories](https://github.com/cplatero/disease-time-trajectories), in the same parent folder. Otherwise, set `C.DTT_DIR` in `config.m`.

## Paper items and experiments

Each experiment is a function in `experiments/`. It writes to `results/<mode>/<experiment>/`, together with a `log.txt` of the console output. `run_all(mode)` runs them in order, and `run_all(mode, k)` runs only experiment `k`.

| # | Experiment | Paper items | Main outputs |
|---|---|---|---|
| 1 | `exp1_status_stability` | Table 1 | `table1_status_stability.tex/.csv` |
| 2 | `exp2_subpopulations` | Table 2 | `table2_subpopulations.csv` (LaTeX body in `log.txt`) |
| 3 | `exp3_kinematics_tests` | Table 3; Tables S2, S5, S6–S7 | `table3_AxV_p_pcal.tex/.csv`, `tableS2_main_effects.tex`, `tableS5_bw_AxV.tex`, `tableS6_slopes_ADNI.tex`, `tableS7_slopes_NACC.tex`, `bw_sensitivity_<C>_ll.csv`, `sim_out_<C>/sim_results.csv` |
| 4 | `exp4_kinematics_figures` | Figs. 1–2; Tables S3–S4 | `fig/HN_<C>_<CU2MCI\|MCI2Dem>_AxV.png`, `metrics_AxV_<C>.tex` |
| 5 | `exp5_cross_sectional` | Tables 4–5; Tables S8–S12 | `table4_summary_AV.tex`, `table5_summary_AxV.tex`, `tableS8…S12_*.csv` and `_rows.tex` |
| 6 | `exp6_regression` | Tables S13–S16; Holm correction and minimum detectable effect | `tableS13_reg_ADNI_CU.tex` … `tableS16_reg_NACC_MCI.tex`, `regression_AxV_terms.csv` |
| 7 | `exp7_survival` | Fig. 3; Tables S17–S18 | `fig3_KM_<CU2MCI\|MCI2Dem>.png`, `tableS17_KM.tex`, `tableS18_KM_AxV.tex`, `survival_KM*.csv` |
| 8 | `exp8_distributions` | Figs. 4–5; Table 6 | `fig_density_amyloid_ADNI_vs_NACC.png`, `fig_density_wmh_ADNI_vs_NACC.png`, `*_density_similarity_ADNI_vs_NACC.csv` |

`<C>` is the cohort, ADNI or NACC. Table S1 (amyloid measure and sample of each analysis) is descriptive and has no code. Table S2 reproduces the main effects of the methodological paper so that the clinical paper is self-contained.

Experiment 4 uses the outputs of experiment 3. The others are independent. With the paper settings (`'real'`), experiment 3 takes about two hours per cohort (1000 permutations, 500 calibrated replicates, four comparisons). The other experiments take minutes. If experiments 3–4 of the methodological repository have already been run with `ANALYSES = {'A','V','AxV_A+','AxV_A-'}`, set `C.REUSE_DTT_RESULTS` in `config.m` to copy their outputs instead.

## Running on ADNI and NACC

The ADNI and NACC data cannot be redistributed. Researchers with access can rebuild every input table.

1. Request access to [ADNI](https://adni.loni.usc.edu/) and [NACC](https://naccdata.org/), including the ADSP-PHC harmonized measures of NACC.
2. Download the source files listed in [`prepare/README.md`](prepare/README.md):
   - **ADNI:** CSV files from LONI (ADNIMERGE, UC Berkeley amyloid PET, UW neuropsychological summary scores, UC Davis WMH).
   - **NACC:** the UDS table of all visits and the ADSP-PHC files (cognition, amyloid PET, WMH).
   - No tau PET data are used.
3. Edit `prepare/prepare_config.m` and run `prepare/run_prepare.m`. It writes the tables of [`data/README.md`](data/README.md) and compares the sample sizes with those of the paper (`check_prepared_data`).
4. `run_prepare` also converts the outputs of the disease progression models, which experiments 3–4 need (`P.DPM`). These are the transition ages of each participant in ADNI and NACC, for CU→MCI and MCI→dementia (`data/tau/`), and the NACC longitudinal tables. See [Platero & Bengoa (2025)](https://doi.org/10.1016/j.cmpb.2025.109162).
5. Run `run_all('real')`.

`config.m` holds the paths and thresholds:
- A+ is Centiloids > 20 in NACC kinematics and in the distributions; elsewhere it is the binary status of each cohort.
- V+ is WMH > 10 ml.
- Bandwidth is 3 years.
- It also sets the numbers of permutations and replicates, and the transition-age error used by the calibration.

## Repository structure

```
config.m             paths and settings ('real' or 'demo')
setup.m              adds the folders to the MATLAB path
run_all.m            runs the eight experiments in order
experiments/         one function per group of tables and figures
src/
  baseline/          synthetic-baseline tables: status stability, subpopulations,
                     profiles by A and V status, V within each amyloid stratum
  kinematics/        A x V trajectory figures (plot_kinematics_AxV) and LaTeX tables
  regression/        linear models with an A x V term
  survival/          Kaplan-Meier conversion, bootstrap CI and log-rank test
  density/           kernel densities and ADNI-NACC similarity metrics
  make_demo_baseline.m   synthetic baseline tables
prepare/             builds data/ from the ADNI and NACC source files
data/                input tables (not versioned; see data/README.md)
results/             outputs, one folder per mode and experiment
```

## Reproducibility notes

- Every random procedure has a fixed seed:
  - permutations and calibrated replicates: 2026;
  - bootstrap of the Kaplan–Meier conversion: 2026;
  - bootstrap and permutations of the OVL: 0.
- In `'real'` mode each experiment prints the sample sizes next to those of the paper.
- The numbers of the paper were obtained from the author's MATLAB copies of the ADNI tables and from derived NACC tables. The LONI and raw NACC routes of `prepare/` rebuild the same tables, and their sample sizes must be checked with `check_prepared_data`.

## Citation

If you use this code, please cite the paper above and the methodological paper:

> C. Platero. *Comparing subgroup trajectories on a model-estimated disease time: subject-weighted local-linear smoothing and simulation-calibrated permutation tests.* Submitted to *Computer Methods and Programs in Biomedicine*.

## Acknowledgements

Data used in the preparation of this work were obtained from the Alzheimer's Disease Neuroimaging Initiative (ADNI) database (adni.loni.usc.edu) and from the National Alzheimer's Coordinating Center (NACC). The investigators within ADNI and NACC contributed to the design and implementation of these resources and/or provided data, but did not participate in the analysis or the writing of this work.

## Authorship and licence

Carlos Platero (Universidad Politécnica de Madrid), with the collaboration of Claude (Anthropic). Released under the MIT licence (see `LICENSE`).
