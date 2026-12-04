# camcan_meglongrest_specparamlme_2027

Research code for the updated CamCAN longitudinal resting-state MEG paper, covering source-level spectral parametrisation and linear mixed-effects (LME) analyses, with sensor-level, ECG and empty-room robustness analyses.

## Status

The repository contains preprocessing and spectral-analysis code inherited from the 2026 repository, imported source-analysis scripts, and residualised sex-interaction models for source, sensor, ECG and empty-room data. The repository is organised into nine numbered stages, from preprocessing through manuscript figures and tables. Shared participant/age helpers and a separate analysis of age effects on head position, movement and total intracranial volume (TIV) are also included.

The scripts retain settings and imports from the working analysis directories. Some helper modules and relocated paths still need integration before this is a standalone, reproducible pipeline; see [Environment and execution](#environment-and-execution). Full analysis-pipeline execution has not been validated for this checkout. Selected figure and table generation has been checked against saved results; see the per-output validation notes in [the workflow](docs/workflow.md).

[Provenance](docs/provenance.md) and [layout changes](docs/methods_layout_changes.md) record the initial migration. Their descriptions of pending source imports and earlier paths are historical; the layout and entry points below describe the current checkout. The initial generic application scaffold is preserved in `docs/archive/initial_scaffold/`.

## Directory structure

```text
scripts/
├── 01_preprocessing_sensors/            # Sensor and empty-room preprocessing
│   ├── emptyroom/
│   │   └── mnebids/
│   │       └── config_emptyroom.py
│   └── meg/
│       ├── mnebids/
│       │   └── config_rest.py
│       ├── custom_bad_epochs.py
│       ├── custom_icaartifacts_schmidt.py
│       ├── custom_icastep.py
│       ├── custom_remove_allbutecg04.py
│       └── custom_remove_icaartifacts.py
├── 02_preprocessing_sources/            # Anatomy/forward setup and epoch rejection
│   ├── prep_bem_forward/
│   │   ├── config_camcanmeg_rest.py
│   │   └── send_pipeline_jobs.py
│   └── bad_epochs_stier_4s.py
├── 03_power_spectra/                    # Sensor, ECG, empty-room and parcel spectra
│   ├── lcmv_parcels_psd/                # ENIGMA-MEG source reconstruction and parcel PSDs
│   │   ├── enigma_rest/
│   │   │   ├── __init__.py
│   │   │   └── rest_process.py          # Adapted ENIGMA-MEG implementation
│   │   ├── README.md
│   │   └── run_enigma_rest.py           # LCMV/parcel-PSD launcher
│   ├── psd_ecg.py
│   ├── psd_emptyroom.py
│   └── psd_rest.py
├── 04_spectral_parameterisation/        # Spectral fits and shared Finley settings
│   ├── ecg/
│   │   ├── specparam_ecg.py
│   │   └── specparam_ecg_logrelpow.py
│   ├── emptyroom/
│   │   ├── specparam_emptyroom.py
│   │   └── specparam_emptyroom_logdiffaper.py
│   ├── sens/
│   │   ├── specparam_components.py
│   │   └── specparam_rest.py
│   ├── sources/
│   │   └── fooof_on_parcels_rest.py
│   └── aperiodic_fitting_params_finley.json
├── 05_prepare_analysis_data/            # Demographics, covariates and group tables
│   ├── covariates/                      # Head-position/movement generation and assembly
│   │   ├── headcenter_createtsv.py      # Raw/untransformed head-centre extraction
│   │   ├── headcenter_test_createtsv.py # Single-recording diagnostic
│   │   ├── headmov_createtsv.py         # Head-movement summaries
│   │   └── meglong_covariates_createtsv.py # Final covariate-table assembly
│   ├── sens/
│   │   ├── specparam_ecg_grouptsv.py
│   │   ├── specparam_ecg_relpow_grouptsv.py
│   │   ├── specparam_emptyroom_grouptsv.py
│   │   └── specparam_rest_grouptsv.py
│   ├── sources/
│   │   └── rest_band_tables.py
│   └── prepare_demographics.py
├── 06_statistical_analyses/             # Omnibus, averaged-response and control models
│   ├── covariates/
│   │   └── meglong_covariates_LME_age_updated.py
│   ├── sens/
│   │   ├── omnibus/                     # Sensor-wise omnibus tests and correction
│   │   │   └── new_lmeF_perm_topo.py
│   │   └── sensoravg/                   # Sensor-average, ECG and empty-room models
│   │       ├── new_lme_sexint_perm_ecg_resid.py
│   │       ├── new_lme_sexint_perm_emptyroom_resid.py
│   │       └── new_lme_sexint_perm_topoavg_resid.py
│   ├── source/
│   │   ├── omnibus/                     # Parcel-wise omnibus tests and correction
│   │   │   └── lmeF_perm_parcels_rest.py
│   │   └── parcelsavg/                  # Basic and extended parcel-average models
│   │       ├── new_lme_sexint_1cov_perm_parcelsavg_resid.py
│   │       ├── new_lme_sexint_allcov_perm_parcelsavg_resid.py
│   │       └── new_lme_sexint_perm_parcelsavg_resid.py
│   └── sleepiness.py
├── 07_prepare_source_data/              # Manuscript figure/table source-data exporters
│   ├── figures/
│   │   ├── supplementary/
│   │   │   ├── prepare_figure_s02_source_data.py
│   │   │   ├── prepare_figure_s03_source_data.py
│   │   │   ├── prepare_figure_s04_source_data.py
│   │   │   ├── prepare_figure_s05_source_data.py
│   │   │   ├── prepare_figure_s06_source_data.py
│   │   │   ├── prepare_figure_s07_source_data.py
│   │   │   ├── prepare_figure_s08_source_data.py
│   │   │   └── prepare_figure_s09_source_data.py
│   │   ├── prepare_figure_02_03_source_data.py
│   │   └── prepare_figure_04_source_data.py
│   └── tables/
│       ├── supplementary/
│       │   ├── prepare_table_s02_source_data.py
│       │   ├── prepare_table_s03_source_data.py
│       │   ├── prepare_table_s04_source_data.py
│       │   ├── prepare_table_s05_source_data.py
│       │   ├── prepare_table_s06_source_data.py
│       │   ├── prepare_table_s07_source_data.py
│       │   ├── prepare_table_s08_source_data.py
│       │   ├── prepare_table_s09_source_data.py
│       │   ├── prepare_table_s10_source_data.py
│       │   ├── prepare_table_s11_source_data.py
│       │   ├── prepare_table_s12_source_data.py
│       │   ├── prepare_table_s13_source_data.py
│       │   ├── prepare_table_s14_source_data.py
│       │   └── prepare_table_s15_source_data.py
│       └── prepare_table_02_03_04_source_data.py
├── 08_figures/                          # Main and supplementary figures
│   ├── supplementary/
│   │   ├── figure_s02.py
│   │   ├── figure_s03.py
│   │   ├── figure_s04.py
│   │   ├── figure_s05.py
│   │   ├── figure_s06.py
│   │   ├── figure_s07.py
│   │   ├── figure_s08.py
│   │   └── figure_s09.py
│   ├── figure_01.py
│   ├── figure_02.py
│   ├── figure_03.py
│   └── figure_04.py
├── 09_tables/                           # Main and supplementary tables
│   ├── supplementary/
│   │   ├── table_s02.py
│   │   ├── table_s03.py
│   │   ├── table_s04.py
│   │   ├── table_s05.py
│   │   ├── table_s06.py
│   │   ├── table_s07.py
│   │   ├── table_s08.py
│   │   ├── table_s09.py
│   │   ├── table_s10.py
│   │   ├── table_s11.py
│   │   ├── table_s12.py
│   │   ├── table_s13.py
│   │   ├── table_s14.py
│   │   └── table_s15.py
│   ├── table_01.py
│   ├── table_02.py
│   ├── table_03.py
│   ├── table_04.py
│   └── table_style.py
└── common/                              # Shared participant, parcel and epoch helpers
    ├── __init__.py
    ├── dataset.py
    ├── parcels.py
    └── rest_epoch_config.py
data/
├── common/                          # Participant/arm, age and covariate inputs
│   ├── meglong_rest_subjects.tsv
│   ├── meglong_rest_age.tsv
│   └── meglong_covariates.tsv
├── analysis_ready/
│   └── demographics.tsv
├── figure_source_data/
│   ├── figures_02_03_total_parcel_power.tsv
│   ├── figures_02_03_periodic_parcel_power.tsv
│   ├── figure_04_parcel_statistics.tsv
│   ├── figure_04_parcel_averages.tsv
│   ├── figure_04_age_effect_statistics.tsv
│   └── supplementary/              # Figure S02–S09 source data
│       ├── figure_s02_p2_source_data.csv
│       ├── figure_s02_p5_source_data.csv
│       ├── figure_s03_r_squared_source_data.csv
│       ├── figure_s03_theta_band_power_source_data.csv
│       ├── figure_s03_theta_peak_freq_source_data.csv
│       ├── figure_s04_barplot_summary_fixed.tsv
│       ├── figure_s04_barplot_summary_knee.tsv
│       ├── figure_s04_individual_values_fixed.tsv
│       ├── figure_s04_individual_values_knee.tsv
│       ├── figure_s04_lme_results_combined_grad.tsv
│       ├── figure_s04_topography_means_fixed.tsv
│       ├── figure_s04_topography_means_knee.tsv
│       ├── figure_s05_p2_source_data.csv
│       ├── figure_s05_p5_source_data.csv
│       ├── figure_s06_source_data_grad.tsv
│       ├── figure_s06_source_data_parcels.tsv
│       ├── figure_s07_source_data.tsv
│       ├── figure_s08_age_effect_statistics.tsv
│       ├── figure_s08_bar_summaries.tsv
│       ├── figure_s08_sensor_averages.tsv
│       ├── figure_s08_sensor_statistics.tsv
│       ├── figure_s09_age_effect_statistics.tsv
│       ├── figure_s09_parcel_averages.tsv
│       └── figure_s09_parcel_statistics.tsv
├── fieldtrip/
│   └── template/
│       └── layout/
│           └── neuromag306mag.lay    # Sensor topography layout
├── freesurfer_files/
│   └── fsaverage/
│       ├── surf/                    # lh/rh inflated surfaces and curvature
│       └── label/                   # lh/rh aparc_sub annotations
└── tables_source_data/              # Main and supplementary statistics
    ├── table_02_exponent_basic.tsv
    ├── table_02_exponent_emptyroom.tsv
    ├── table_02_exponent_cardiac.tsv
    ├── table_02_exponent_sixcovariate.tsv
    ├── table_03_alpha_power_basic.tsv
    ├── table_03_alpha_power_emptyroom.tsv
    ├── table_03_alpha_power_cardiac.tsv
    ├── table_03_alpha_power_sixcovariate.tsv
    ├── table_03_alpha_frequency_basic.tsv
    ├── table_03_alpha_frequency_emptyroom.tsv
    ├── table_03_alpha_frequency_cardiac.tsv
    ├── table_03_alpha_frequency_sixcovariate.tsv
    ├── table_04_beta_power_basic.tsv
    ├── table_04_beta_power_emptyroom.tsv
    ├── table_04_beta_power_cardiac.tsv
    ├── table_04_beta_power_sixcovariate.tsv
    ├── table_04_beta_frequency_basic.tsv
    ├── table_04_beta_frequency_emptyroom.tsv
    ├── table_04_beta_frequency_cardiac.tsv
    ├── table_04_beta_frequency_sixcovariate.tsv
    └── supplementary/              # Table S02–S15 source data
        ├── table_s02_source_data.tsv
        ├── table_s03_source_data.tsv
        ├── table_s04_source_data.tsv
        ├── table_s05_source_data.tsv
        ├── table_s06_source_data.tsv
        ├── table_s07_source_data.tsv
        ├── table_s08_source_data.tsv
        ├── table_s09_source_data.tsv
        ├── table_s10_source_data.tsv
        ├── table_s11_source_data.tsv
        ├── table_s12_source_data.tsv
        ├── table_s13_source_data.tsv
        ├── table_s14_source_data.tsv
        └── table_s15_source_data.tsv
results/
├── statistical_results/             # Statistical exports; populated when run
├── figures/
│   ├── Figure_01.png
│   ├── Figure_02.png
│   ├── Figure_03.png
│   ├── Figure_04.png
│   └── supplementary/
│       ├── Figure_S02.png
│       ├── Figure_S03.png
│       ├── Figure_S04.png
│       ├── Figure_S05.png
│       ├── Figure_S06.png
│       ├── Figure_S07.png
│       ├── Figure_S08.png
│       └── Figure_S09.png
└── tables/
    ├── Table_01.{tsv,png}
    ├── Table_02.{tsv,png}
    ├── Table_03.{tsv,png}
    ├── Table_04.{tsv,png}
    └── supplementary/
        ├── Table_S02.{tsv,png}
        ├── Table_S03.{tsv,png}
        ├── Table_S04.{tsv,png}
        ├── Table_S05.{tsv,png}
        ├── Table_S06.{tsv,png}
        ├── Table_S07.{tsv,png}
        ├── Table_S08.{tsv,png}
        ├── Table_S09.{tsv,png}
        ├── Table_S10.{tsv,png}
        ├── Table_S11.{tsv,png}
        ├── Table_S12.{tsv,png}
        ├── Table_S13.{tsv,png}
        ├── Table_S14.{tsv,png}
        └── Table_S15.{tsv,png}
config/                              # Placeholder only; contains .gitkeep
docs/                                # Workflow, data dictionary and migration records
├── workflow.md
├── data_dictionary.md
├── provenance.md
├── methods_layout_changes.md
└── archive/initial_scaffold/         # Historical generic application scaffold
environment.yml                      # Historical sensor preprocessing/head covariates
environment_pymer4.yml               # Main environment for most analyses
environment_enigmameg.yml            # ENIGMA-MEG source-processing environment
```

`{tsv,png}` denotes two same-basename output files. The tree includes local
generated outputs. Manuscript figure PNGs and table PNG/TSV files are included
in Git; other result files remain ignored except directory placeholders.
Supplementary figures span S02–S09 and supplementary tables span S02–S15.


Preprocessing and spectral fitting are separated by recording type. Sensor, ECG and empty-room group-table construction is under `scripts/05_prepare_analysis_data/sens/`. Their direct statistical controls are currently located alongside the sensor-average analyses in `scripts/06_statistical_analyses/sens/sensoravg/`. Correction routines remain embedded in analysis scripts; `scripts/common/` contains participant/age, parcel and rest-epoch helpers.

## Methods-to-code guide

| Methods section | Main step | Current entry points |
| --- | --- | --- |
| 2.3 | MEG preprocessing | [scripts/01_preprocessing_sensors/meg/](scripts/01_preprocessing_sensors/meg/) |
| 2.4 | ECG preprocessing and PSD | [psd_ecg.py](scripts/03_power_spectra/psd_ecg.py) |
| 2.5 | Empty-room preprocessing and PSD | [configuration](scripts/01_preprocessing_sensors/emptyroom/mnebids/config_emptyroom.py), [psd_emptyroom.py](scripts/03_power_spectra/psd_emptyroom.py) |
| 2.6 | Anatomy, BEM and forward modelling | [scripts/02_preprocessing_sources/prep_bem_forward/](scripts/02_preprocessing_sources/prep_bem_forward/) |
| 2.6 | LCMV reconstruction and parcel spectra | [scripts/03_power_spectra/lcmv_parcels_psd/](scripts/03_power_spectra/lcmv_parcels_psd/) |
| 2.7 | Spectral parametrisation | [source](scripts/04_spectral_parameterisation/sources/), [sensor](scripts/04_spectral_parameterisation/sens/), [ECG](scripts/04_spectral_parameterisation/ecg/), [empty-room](scripts/04_spectral_parameterisation/emptyroom/) |
| 2.8 | Parcel tables and omnibus tests | [rest_band_tables.py](scripts/05_prepare_analysis_data/sources/rest_band_tables.py), [source omnibus](scripts/06_statistical_analyses/source/omnibus/) |
| 2.8 | Parcel-average basic and extended LMEs | [scripts/06_statistical_analyses/source/parcelsavg/](scripts/06_statistical_analyses/source/parcelsavg/) |
| 2.8 | Sensor omnibus and averaged/control models | [sensor omnibus](scripts/06_statistical_analyses/sens/omnibus/), [sensor-average and controls](scripts/06_statistical_analyses/sens/sensoravg/) |
| Supplementary covariate analysis | Age effects on head position, movement and TIV | [meglong_covariates_LME_age_updated.py](scripts/06_statistical_analyses/covariates/meglong_covariates_LME_age_updated.py) |
| 2.9 | Other controls | Per-script interpolation, peak, cohort and ICA-selection settings; no dedicated control-wrapper directory |
| 2.10 | Multiple-comparison correction | TFCE and max-T implementations within the statistical scripts; covariate-age corrections within their own script |

### Preprocessing and spectra

Start MEG preprocessing with [config_rest.py](scripts/01_preprocessing_sensors/meg/mnebids/config_rest.py). The custom scripts in [scripts/01_preprocessing_sensors/meg/](scripts/01_preprocessing_sensors/meg/) cover transient/muscle artefact detection, ICA fitting, ocular/cardiac component identification and component removal. The cardiac-component-only control uses `custom_remove_allbutecg04.py`. Review branch-specific head-position transformation and filtering settings before processing source or sensor data.

[psd_rest.py](scripts/03_power_spectra/psd_rest.py) estimates sensor spectra. ECG filtering, resampling and PSD estimation are combined in [psd_ecg.py](scripts/03_power_spectra/psd_ecg.py). Empty-room recordings use their [MNE-BIDS configuration](scripts/01_preprocessing_sensors/emptyroom/mnebids/config_emptyroom.py) and [PSD script](scripts/03_power_spectra/psd_emptyroom.py). Their spectral-parametrisation folders contain fitting and noise-covariate scripts; group tables are assembled in [scripts/05_prepare_analysis_data/sens/](scripts/05_prepare_analysis_data/sens/).

### Source workflow

Running the LCMV reconstruction and parcel-PSD stage in
[`lcmv_parcels_psd`](scripts/03_power_spectra/lcmv_parcels_psd/README.md)
requires the ENIGMA-MEG pipeline to be installed in the active Python
environment. The included `enigma_rest` code adapts that installation and
imports its `enigmeg` package; it does not include the pipeline itself. Use
the compatible modified ENIGMA-MEG installation used for these analyses.
Activate that environment before running `run_enigma_rest.py`, including
when submitting cluster jobs.

Follow these source-analysis steps across stages 02–06 after configuring paths and supplying the required preprocessing/anatomical derivatives:

1. [prep_bem_forward](scripts/02_preprocessing_sources/prep_bem_forward/) contains `config_camcanmeg_rest.py` and `send_pipeline_jobs.py`. The launcher submits selected MNE-BIDS-Pipeline steps to SLURM; its current active step is forward modelling, with a restricted participant/session selection. Existing FreeSurfer reconstructions are required; a standalone `recon-all` launcher is not included.
2. [run_enigma_rest.py](scripts/03_power_spectra/lcmv_parcels_psd/run_enigma_rest.py) uses [RestProcess](scripts/03_power_spectra/lcmv_parcels_psd/enigma_rest/rest_process.py) to reuse preprocessed MEG, empty-room data, forward solutions and epoch selections for LCMV reconstruction and parcel PSD estimation. It supports local processing or resource-limited SLURM submission, with session/arm-specific paths.
3. [fooof_on_parcels_rest.py](scripts/04_spectral_parameterisation/sources/fooof_on_parcels_rest.py) fits parcel spectra and writes fitted parameters and frequency-band tables. Settings select the fitting profile, interpolation and band definitions; processing supports local/cluster execution.
4. [rest_band_tables.py](scripts/05_prepare_analysis_data/sources/rest_band_tables.py) combines session/arm outputs into dataset-by-parcel tables. [lmeF_perm_parcels_rest.py](scripts/06_statistical_analyses/source/omnibus/lmeF_perm_parcels_rest.py) performs parcel-wise age/sex omnibus testing and spatial permutation correction. The scripts in [parcelsavg](scripts/06_statistical_analyses/source/parcelsavg/) then select parcels using corrected statistics and fit averaged-response models.

The parcel-average entry points are:

| Script | Model |
| --- | --- |
| [new_lme_sexint_perm_parcelsavg_resid.py](scripts/06_statistical_analyses/source/parcelsavg/new_lme_sexint_perm_parcelsavg_resid.py) | Basic age/sex model with residualised sex interactions |
| [new_lme_sexint_1cov_perm_parcelsavg_resid.py](scripts/06_statistical_analyses/source/parcelsavg/new_lme_sexint_1cov_perm_parcelsavg_resid.py) | Adds the selected empty-room or ECG covariate |
| [new_lme_sexint_allcov_perm_parcelsavg_resid.py](scripts/06_statistical_analyses/source/parcelsavg/new_lme_sexint_allcov_perm_parcelsavg_resid.py) | Includes sex, head x/y/z, head movement and TIV |

### Sensor, ECG and empty-room models

[new_lmeF_perm_topo.py](scripts/06_statistical_analyses/sens/omnibus/new_lmeF_perm_topo.py) provides the sensor-wise omnibus stage. [new_lme_sexint_perm_topoavg_resid.py](scripts/06_statistical_analyses/sens/sensoravg/new_lme_sexint_perm_topoavg_resid.py) selects and averages sensors and fits the residualised sex-interaction model. Its current `ICSELECTION` is `allbutecg04` for the cardiac-component-only control, and its selection-statistics path omits that ICA tag to reuse the corresponding clean-data omnibus selection. Set this option explicitly for the intended analysis.

The added [ECG model](scripts/06_statistical_analyses/sens/sensoravg/new_lme_sexint_perm_ecg_resid.py) and [empty-room model](scripts/06_statistical_analyses/sens/sensoravg/new_lme_sexint_perm_emptyroom_resid.py) fit direct spectral-parameter controls. They retain complete two-session samples, centre age factors, load sex from `meglong_covariates.tsv`, and residualise the three sex interactions against the `A0 * dA + sex` baseline using unweighted OLS. Models use a participant random intercept, REML and Type III ANOVA, and save model inputs, projection metadata and separate residualised outputs.

Residualisation changes predictors and the interpretation of baseline coefficients while preserving the full model column space. The scripts note that raw-outcome block permutations do not preserve other nonzero effects; coefficient-specific inference under those alternatives requires validation.

### Covariate-age analysis

Head-position and movement inputs are generated by
`headcenter_createtsv.py` and `headmov_createtsv.py` in
`scripts/05_prepare_analysis_data/covariates/`. They read external BIDS data
and save intermediate TSVs to the Git-ignored `data/derivatives/covariates/`.
`meglong_covariates_createtsv.py` reads those intermediates to assemble the
common covariate table. See [the covariate preparation workflow](docs/workflow.md#prepare-the-common-covariates-table)
for commands that save a review copy without replacing the existing table.

[meglong_covariates_LME_age_updated.py](scripts/06_statistical_analyses/covariates/meglong_covariates_LME_age_updated.py) joins `meglong_covariates.tsv` to `meglong_rest_age.tsv`. It fits head x/y/z and movement using centred `A0 * dA` predictors and a participant random intercept. Time-invariant TIV is tested against baseline age by OLS with one observation per participant. These models do not include sex.

BH-FDR, Bonferroni and Holm corrections are applied separately for each effect: five covariates for `A0`, and four each for `dA` and `A0:dA`. The script writes individual coefficient tables and the 13-row summary `meglong_covariates_LME_age_results.tsv`.

From the repository root, with the required environment available:

```bash
python scripts/06_statistical_analyses/covariates/meglong_covariates_LME_age_updated.py \
  --data-dir data/common \
  --output-dir results/tables/supplementary/covariate_age
```

Supplying both paths avoids the local `mcgdirs` default and keeps generated tables outside the tracked input-data directory.

### Multiple comparisons and control settings

The omnibus scripts implement shared two-session block randomisations and TFCE correction across spatial locations and configured parameters. Averaged-response scripts use maximum absolute t-statistics across eligible parameters separately for each effect, with 10,000 permutations configured in the principal scripts. Selection thresholds, minimum complete-subject counts, parameter lists and correction families are defined within each script.

Verify these settings against the final manuscript before reproduction. The earlier Methods description has conflicting 10/11-parameter correction counts, and the current source omnibus and averaged scripts also have different configured parameter lists. The code's active lists determine the actual family. Additional controls use per-script switches, including interpolation, exclusion of peaks in the interpolated interval, cohort selection and ICA-component selection; dedicated wrappers for all manuscript controls are not included.

## Data and results

Common participant/arm definitions, phase-specific ages and covariates are in
[data/common/](data/common/). [scripts/common/dataset.py](scripts/common/dataset.py)
provides participant loading, baseline/change-age factors, a source-specific
exclusion and baseline-age tertile groups. Some inherited analysis imports still
need updating to use this shared helper.

Prepared demographics are in `data/analysis_ready/demographics.tsv`. Numerical
inputs for Figures 2–4 are in [data/figure_source_data/](data/figure_source_data/),
and Figure 4 template surfaces/annotations are under
[data/freesurfer_files/fsaverage/](data/freesurfer_files/fsaverage/).
The `data/tables_source_data/` directory contains unchanged corrected-statistics
TSVs for Tables 2–4, named by table number and parameter. Copy them with
[prepare_table_02_03_04_source_data.py](scripts/07_prepare_source_data/tables/prepare_table_02_03_04_source_data.py).
Supplementary exporters under
[scripts/07_prepare_source_data/figures/supplementary/](scripts/07_prepare_source_data/figures/supplementary/)
and [scripts/07_prepare_source_data/tables/supplementary/](scripts/07_prepare_source_data/tables/supplementary/)
prepare the S02–S09 figure and S02–S15 table source files in the corresponding
`data/*_source_data/supplementary/` directories. Figure S08 exports four TSVs;
Figure S09 exports three and reads the residualised basic-model analysis for
its bars and full-precision annotations. Table S02–S15 each has one combined
source TSV. All table scripts save a formatted TSV and a 300-dpi PNG using
[table_style.py](scripts/09_tables/table_style.py). See the workflow and data
dictionary for each output's parameters, models and saved correction columns.

Raw BIDS datasets, existing anatomical reconstructions and other supplied
upstream derivatives are external inputs. Processing performed by the data
providers is outside the scope of this code repository. Availability and
provenance of those inputs should be checked against the accompanying data
release; this repository does not guarantee their inclusion in a future release.

Raw recordings and large derivatives remain external. Local `data/raw/` and
`data/derivatives/` are ignored. Generated figures belong in `results/figures/`,
tables in `results/tables/`, with supplementary outputs in each directory's
`supplementary/` subfolder. `results/statistical_results/` is reserved for
statistical exports and is the default parent directory for sleepiness results;
its outputs are generated on execution. Git includes manuscript figure PNGs and table PNG/TSV files in the main and
supplementary results folders. Other generated results remain ignored except
`.gitkeep` placeholders. Many inherited scripts still write to external
statistics/derivative directories, so configure their paths explicitly.

### Manuscript figures and tables

| Output | Entry point | Repository inputs |
| --- | --- | --- |
| `Figure_01.png` | [figure_01.py](scripts/08_figures/figure_01.py) | `data/analysis_ready/demographics.tsv` |
| `Figure_02.png` | [figure_02.py](scripts/08_figures/figure_02.py) | Figures 2/3 spectral TSVs and `data/common/meglong_rest_age.tsv` |
| `Figure_03.png` | [figure_03.py](scripts/08_figures/figure_03.py) | Same inputs, using Figure 2's shared loader |
| `Figure_04.png` | [figure_04.py](scripts/08_figures/figure_04.py) | Figure 4 TSVs and repository fsaverage assets |
| `Table_01.tsv`, `Table_01.png` | [table_01.py](scripts/09_tables/table_01.py) | `data/analysis_ready/demographics.tsv` |
| `Table_02.tsv`, `Table_02.png` | [table_02.py](scripts/09_tables/table_02.py) | Four `table_02_exponent_{model}.tsv` source files |
| `Table_03.tsv`, `Table_03.png` | [table_03.py](scripts/09_tables/table_03.py) | Eight alpha power/frequency source files |
| `Table_04.tsv`, `Table_04.png` | [table_04.py](scripts/09_tables/table_04.py) | Eight beta power/frequency source files |
| `Figure_S02.png`–`Figure_S09.png` | [supplementary figure scripts](scripts/08_figures/supplementary/) | [Supplementary figure source data](data/figure_source_data/supplementary/); S09 also uses shared fsaverage assets |
| `Table_S02.{tsv,png}`–`Table_S15.{tsv,png}` | [supplementary table scripts](scripts/09_tables/supplementary/) | [Supplementary table source data](data/tables_source_data/supplementary/) |

Prepare demographics with
[prepare_demographics.py](scripts/05_prepare_analysis_data/prepare_demographics.py).
Prepare spectral source data with
[prepare_figure_02_03_source_data.py](scripts/07_prepare_source_data/figures/prepare_figure_02_03_source_data.py),
and Figure 4 statistics/template assets with
[prepare_figure_04_source_data.py](scripts/07_prepare_source_data/figures/prepare_figure_04_source_data.py).
These preparation scripts read external BIDS/analysis derivatives using their
configured paths. Figure scripts read the prepared repository inputs and save
at 300 dpi. Figures 4, S08 and S09 use temporary panel images and retain only their combined PNGs.
The historical Figure R1 scripts and Figure 1 notebook are no longer included.
See [workflow instructions](docs/workflow.md) and the
[data dictionary](docs/data_dictionary.md) for commands, schemas and transformations;
older filename references in historical descriptions should be checked against
this directory map.


**Note — brain rendering in the VS Code terminal:** For Figures 04 and S09,
activate the analysis Python environment and run the following commands from
this repository's root (`camcan_meglongrest_specparamlme_2027/`), after preparing
the source data and fsaverage assets:

```sh
env MNE_3D_BACKEND=pyvistaqt PYVISTA_OFF_SCREEN=true QT_QPA_PLATFORM=xcb xvfb-run -a python scripts/08_figures/figure_04.py
env MNE_3D_BACKEND=pyvistaqt PYVISTA_OFF_SCREEN=true QT_QPA_PLATFORM=xcb xvfb-run -a python scripts/08_figures/supplementary/figure_s09.py
```

The `env` prefix works in both Bash and csh/tcsh terminals and avoids the
`MNE_3D_BACKEND=pyvistaqt: Command not found` error from Bash-style assignments
in csh/tcsh. These commands use the active environment's `python`, the PyVistaQt
backend and an Xvfb virtual display; `xvfb-run` must be available.

## Environment and execution

**Historical preprocessing and head covariates:** Sensor-level preprocessing
and computation of the head-position and head-movement covariates used in the
reported analyses were performed with the environment from the previous code
repository, preserved here as [environment.yml](environment.yml). Use that
historical environment when reproducing these steps; the newer
`environment_pymer4.yml` and `environment_enigmameg.yml` exports describe
separate analysis environments.

The historical snapshot specifies MNE 1.9.0. MNE 1.12.1 uses a different
sphere-fitting algorithm, so the same head-centre function call can produce
different coordinates with the same recording. In a check of one recording,
reproducing the MNE 1.9.0 fitting method with SciPy 1.15.2 recovered the saved
sphere radius and head/device coordinates exactly. Keep the historical fitting
method and dependency versions when reproducing the saved head-position
covariates; do not replace them with results from the newer default fit.

Use [environment_pymer4.yml](environment_pymer4.yml) as the common environment for most analyses, including the R/pymer4 statistical models. It also includes MNE-BIDS-Pipeline. Create and activate it with:

```bash
conda env create -n maite_pymer4 -f environment_pymer4.yml
conda activate maite_pymer4
```

Use [environment_enigmameg.yml](environment_enigmameg.yml) for the ENIGMA-MEG LCMV reconstruction and parcel-PSD stage in `scripts/03_power_spectra/lcmv_parcels_psd/`:

```bash
conda env create -n enigma_meg -f environment_enigmameg.yml
conda activate enigma_meg
```

These files record the exported environments; full pipeline execution has not been validated for this checkout.

Source processing additionally relies on MNE-BIDS-Pipeline, FreeSurfer and the modified ENIGMA-MEG installation. Figure 4 rendering also requires nibabel, MNE and a working 3D backend/display configuration. Statistical models use R/pymer4, and the covariate-age analysis also uses statsmodels. Confirm compatible versions, including the specparam API used by the source-fitting script, before execution. Cluster launchers require the local SLURM/module setup.

Before running the imported workflows:

- Configure data/derivative roots, participant/session selections, processing switches and resource limits in each script. `config/` is currently empty and is not read by the scripts.
- Supply the external `maipy.mcgdirs` configuration. Some scripts still insert paths derived from the old directory layout or use hard-coded working-directory paths.
- Shared helpers are included in `scripts/common/`. STIER rejection, ENIGMA rest processing, parcel-table construction and source omnibus analysis import the repository helpers through `common`. Some other inherited scripts still use `source.dataset` and require integration.
- Check relocated file references and profile-specific settings. The source-fitting script's current Finley JSON reference matches `scripts/04_spectral_parameterisation/aperiodic_fitting_params_finley.json`; other inherited paths still require review.

The README describes available code and its current organisation. Full workflow validation, remaining figure/table mappings, manuscript citation, data-access instructions and a license remain to be completed.
